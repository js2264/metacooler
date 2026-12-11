"""The ``/markers`` group: the marker genes found on a map's contigs.

A tool that finds the marker genes of a map's contigs -- metaTOR's
``markers``, which finds them as miComplete finds those of a bin -- stores
them here (:func:`write_markers`): the markers of each marker set it scored
with, and their weights; the markers found on each contig, and how many
copies; and how the genes of each contig were called. ``metacooler markers
add`` stores those of tables (:func:`read_marker_tables`).
:class:`metacooler.MetaCooler` reads them back (``markers``, a
:class:`Markers`), and computes from them the quality of every genome, every
cluster of a round and any group of contigs (``genome_stats``,
``cluster_stats``, ``group_stats``; :mod:`metacooler.stats`). See
``docs/format.md#markers`` for the layout.

The markers are of the contigs, one by one, whatever genome they are in: a
writer that changes the assignment keeps them as they are, and one that moves
the contigs to other rows renumbers them (:func:`carry_markers`). The group
records the digest of the contigs it names, so that markers kept as they
were by a writer that knows nothing of them, while it renamed or moved the
contigs, are not shown rather than named wrong (:mod:`metacooler.io.unmatched`).
"""

from __future__ import annotations

import hashlib
import json
import logging
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import TYPE_CHECKING

import h5py
import numpy as np
import pandas as pd

from metacooler.io._utils import (
    append_history,
    read_metadata,
    read_user_table,
    write_column,
    write_metadata,
)
from metacooler.io.links import _map_group, _tool_of
from metacooler.io.unmatched import dropped_unmatched
from metacooler.schema import (
    LINK_END_CONTIGS,
    MARKER_CONTIGS,
    MARKER_DIGESTS,
    MARKER_FORMULAS,
    MARKER_HITS,
    MARKER_TABLE,
    MARKERS_GROUP,
    MetaCoolerFormatError,
    _check_markers,
    _check_markers_structure,
    _decode_table_group,
    changed_ends,
    is_metacooler,
    link_end_digest,
    link_end_names,
    map_digests,
    markers_attributes,
    validate,
)

if TYPE_CHECKING:
    from metacooler.api import MetaCooler

logger = logging.getLogger("metacooler")

#: Where :func:`write_markers` builds the new group before it replaces
#: ``/markers``.
_SCRATCH = ".markers-scratch"

#: How to find the markers again, as the warnings say.
_REFIND = "Find them again with the tool that found them"

#: The columns of the tables :func:`write_markers` takes, and of those
#: :class:`Markers` gives: the markers of each set, the markers found on each
#: contig, and how the genes of each contig were called.
SET_COLUMNS = ("set", "marker", "weight")
HIT_COLUMNS = ("contig", "set", "marker", "count")
GENE_COLUMNS = ("contig", "n_genes", "called_in")


@dataclass(frozen=True)
class Markers:
    """The marker genes found on a map's contigs (see docs/format.md#markers).

    Attributes:
        sets: One row per marker of each set: ``set`` (its name), ``marker``
            and ``weight``; the sets in the order a tie keeps them, each one's
            markers in its order.
        hits: One row per marker found on a contig: ``contig``, ``set``,
            ``marker`` and ``count`` (the copies kept; ``0`` for a marker seen
            whose every copy was dropped), by contig in the map's order.
        contigs: One row per contig of the map: ``contig``, ``n_genes`` (the
            genes called on it, ``-1`` unknown) and ``called_in`` (the batch
            its genes were called in, shared by the contigs called together as
            one genome; ``-1`` for one called alone, or unknown).
        formulas: How each set makes a quality, by set name: ``micomplete``.
        parameters: How the markers were found (by convention ``tool`` and
            ``version``).
    """

    sets: pd.DataFrame
    hits: pd.DataFrame
    contigs: pd.DataFrame
    formulas: dict[str, str]
    parameters: dict


@dataclass(frozen=True)
class _Stored:
    """A ``/markers`` group in memory, as it is stored."""

    #: ``@sets``: each set's name and formula, in order.
    sets: list[dict]
    parameters: dict
    #: ``table/``: the set (an entry of *sets*), name and weight of each
    #: marker.
    marker_set: np.ndarray
    marker_name: np.ndarray
    weight: np.ndarray
    #: ``hits/``, sorted by (contig, marker).
    contig: np.ndarray
    marker: np.ndarray
    count: np.ndarray
    #: ``contigs/``, one row per contig of the map.
    n_genes: np.ndarray
    called_in: np.ndarray
    #: ``@digests``: the digest of the contigs the hits name.
    digests: dict[str, str] = field(default_factory=dict)

    @property
    def set_names(self) -> list[str]:
        return [str(entry["name"]) for entry in self.sets]


def _write_group(group: h5py.Group, stored: _Stored) -> None:
    """Write *stored* into the empty *group* (see docs/format.md#markers)."""
    group.attrs["sets"] = json.dumps(stored.sets)
    group.attrs["parameters"] = json.dumps(stored.parameters, sort_keys=True)
    group.attrs["digests"] = json.dumps(stored.digests, sort_keys=True)
    table = group.create_group(MARKER_TABLE, track_order=True)
    write_column(table, "set", stored.marker_set, np.int32)
    write_column(table, "name", stored.marker_name)
    write_column(table, "weight", stored.weight, np.float64)
    hits = group.create_group(MARKER_HITS, track_order=True)
    write_column(hits, "contig_id", stored.contig, np.int32)
    write_column(hits, "marker_id", stored.marker, np.int32)
    write_column(hits, "count", stored.count, np.int32)
    contigs = group.create_group(MARKER_CONTIGS, track_order=True)
    write_column(contigs, "n_genes", stored.n_genes, np.int32)
    write_column(contigs, "called_in", stored.called_in, np.int32)


def _read_group(group: h5py.Group) -> _Stored:
    """Read a stored ``/markers`` group."""
    attributes = markers_attributes(group)
    table = _decode_table_group(group[MARKER_TABLE])
    hits = group[MARKER_HITS]
    contigs = group[MARKER_CONTIGS]
    return _Stored(
        sets=attributes.sets,
        parameters=attributes.parameters,
        marker_set=table["set"].to_numpy(np.int64),
        marker_name=table["name"].to_numpy(dtype=object),
        weight=table["weight"].to_numpy(np.float64),
        contig=np.asarray(hits["contig_id"][()], dtype=np.int64),
        marker=np.asarray(hits["marker_id"][()], dtype=np.int64),
        count=np.asarray(hits["count"][()], dtype=np.int64),
        n_genes=np.asarray(contigs["n_genes"][()], dtype=np.int64),
        called_in=np.asarray(contigs["called_in"][()], dtype=np.int64),
        digests=attributes.digests,
    )


def read_markers(grp: h5py.Group, contig_names: np.ndarray | None = None) -> Markers:
    """The markers of a map, named (see :class:`Markers`).

    Args:
        grp: The map's group, which holds ``/markers``.
        contig_names: The map's contig names, by row, as ``str``; read from
            *grp* without.
    """
    stored = _read_group(grp[MARKERS_GROUP])
    if contig_names is None:
        contig_names = link_end_names(grp, LINK_END_CONTIGS)
    contig_names = np.asarray(contig_names, dtype=object)
    set_names = np.array(stored.set_names, dtype=object)
    sets = pd.DataFrame(
        {
            "set": set_names[stored.marker_set],
            "marker": stored.marker_name,
            "weight": stored.weight,
        }
    )
    hits = pd.DataFrame(
        {
            "contig": contig_names[stored.contig],
            "set": set_names[stored.marker_set[stored.marker]],
            "marker": stored.marker_name[stored.marker],
            "count": stored.count,
        }
    )
    contigs = pd.DataFrame(
        {
            "contig": contig_names,
            "n_genes": stored.n_genes,
            "called_in": stored.called_in,
        }
    )
    return Markers(
        sets=sets,
        hits=hits,
        contigs=contigs,
        formulas={str(entry["name"]): str(entry["formula"]) for entry in stored.sets},
        parameters=stored.parameters,
    )


def stored_markers(grp: h5py.Group) -> _Stored:
    """The ``/markers`` of a map as they are stored, by row: what
    :mod:`metacooler.stats` computes from."""
    return _read_group(grp[MARKERS_GROUP])


# ----------------------------------------------------------------------
# Writing
# ----------------------------------------------------------------------
def _required(frame: pd.DataFrame, columns: Sequence[str], what: str) -> None:
    """Refuse *frame* if it lacks one of *columns*."""
    missing = [column for column in columns if column not in frame.columns]
    if missing:
        raise ValueError(f"{what} lacks the column(s) {', '.join(missing)}.")


def _whole_numbers(
    values: pd.Series, what: str, *, lowest: int, default: int | None = None
) -> np.ndarray:
    """*values* as int64, each a whole number of *lowest* or more; an empty
    value is *default*, refused without one."""
    text = values.astype(str).str.strip()
    empty = (text == "") | values.isna().to_numpy()
    if default is not None:
        text = text.mask(empty, str(default))
    numbers = pd.to_numeric(text, errors="coerce").to_numpy(np.float64)
    bad = ~np.isfinite(numbers) | (numbers != np.round(numbers)) | (numbers < lowest)
    if bad.any():
        raise ValueError(
            f"{what} must be a whole number, {lowest} or more: got "
            f"{values.iloc[int(np.argmax(bad))]!r}."
        )
    return numbers.astype(np.int64)


def _names(values: pd.Series, what: str) -> pd.Series:
    """*values* as names: text, stripped, none empty."""
    names = values.astype(str).str.strip()
    if (names == "").any() or values.isna().any():
        raise ValueError(f"{what} needs a name on every row.")
    return names


def _as_sets(sets: pd.DataFrame) -> tuple[list[str], pd.DataFrame]:
    """The marker sets given, checked: their names in order, and one row per
    marker (``set``, ``marker``, ``weight``), a set's consecutive."""
    _required(sets, ("set", "marker"), "The table of the marker sets")
    frame = pd.DataFrame(
        {
            "set": _names(sets["set"], "The table of the marker sets"),
            "marker": _names(sets["marker"], "The table of the marker sets"),
        }
    )
    if "weight" in sets.columns:
        weights = pd.to_numeric(sets["weight"], errors="coerce").to_numpy(np.float64)
    else:
        weights = np.ones(len(frame))
    bad = ~(np.isfinite(weights) & (weights > 0))
    if bad.any():
        raise ValueError(
            "A marker's weight must be a number greater than 0: got "
            f"{sets['weight'].iloc[int(np.argmax(bad))]!r} for "
            f"{frame['marker'].iloc[int(np.argmax(bad))]!r}."
        )
    frame["weight"] = weights
    if frame.empty:
        raise ValueError("The table of the marker sets lists no marker.")
    repeated = frame.duplicated(["set", "marker"])
    if repeated.any():
        row = frame[repeated].iloc[0]
        raise ValueError(
            f"The marker {row['marker']!r} is listed twice in the set {row['set']!r}."
        )
    names = list(dict.fromkeys(frame["set"]))
    order = frame["set"].map({name: i for i, name in enumerate(names)})
    frame = frame.assign(_set=order).sort_values("_set", kind="stable")
    return names, frame.drop(columns="_set").reset_index(drop=True)


def _as_stored(
    sets: pd.DataFrame,
    hits: pd.DataFrame,
    genes: pd.DataFrame | None,
    contig_names: np.ndarray,
    parameters: dict,
    formula: str,
) -> _Stored:
    """The group to write, from the tables given, checked."""
    if formula not in MARKER_FORMULAS:
        raise ValueError(
            f"formula must be one of {', '.join(MARKER_FORMULAS)}, got {formula!r}."
        )
    names, markers = _as_sets(sets)
    contig_index = pd.Index(np.asarray(contig_names, dtype=object))
    marker_index = pd.MultiIndex.from_arrays([markers["set"], markers["marker"]])
    _required(hits, ("contig", "set", "marker"), "The table of the hits")
    hit_contig = _names(hits["contig"], "The table of the hits")
    contig = contig_index.get_indexer(hit_contig)
    if np.any(contig < 0):
        unknown = list(dict.fromkeys(hit_contig[contig < 0]))
        raise ValueError(
            f"{len(unknown)} contig(s) of the hits are not contigs of the map: "
            f"{', '.join(map(repr, unknown[:5]))}."
        )
    hit_set = _names(hits["set"], "The table of the hits")
    hit_marker = _names(hits["marker"], "The table of the hits")
    marker = marker_index.get_indexer(pd.MultiIndex.from_arrays([hit_set, hit_marker]))
    if np.any(marker < 0):
        absent = list(
            dict.fromkeys(
                f"{s}:{m}"
                for s, m in zip(
                    hit_set[marker < 0], hit_marker[marker < 0], strict=True
                )
            )
        )
        raise ValueError(
            f"{len(absent)} hit(s) name a marker of no set given (set:marker): "
            f"{', '.join(map(repr, absent[:5]))}."
        )
    count = (
        _whole_numbers(hits["count"], "A hit's count", lowest=0, default=1)
        if "count" in hits.columns
        else np.ones(len(hits), dtype=np.int64)
    )
    found = pd.DataFrame({"contig": contig, "marker": marker, "count": count})
    if found.duplicated(["contig", "marker"]).any():
        row = found[found.duplicated(["contig", "marker"])].iloc[0]
        raise ValueError(
            f"The marker {markers['marker'].iloc[row['marker']]!r} is listed twice "
            f"on the contig {contig_index[row['contig']]!r}: give its count once."
        )
    found = found.sort_values(["contig", "marker"], kind="stable")
    n_contigs = len(contig_index)
    n_genes = np.full(n_contigs, -1, dtype=np.int64)
    called_in = np.full(n_contigs, -1, dtype=np.int64)
    if genes is not None:
        _required(genes, ("contig",), "The table of the genes")
        rows = contig_index.get_indexer(
            _names(genes["contig"], "The table of the genes")
        )
        if np.any(rows < 0):
            raise ValueError(
                "A contig of the table of the genes is not a contig of the map: "
                f"{genes['contig'].iloc[int(np.argmax(rows < 0))]!r}."
            )
        if len(np.unique(rows)) != len(rows):
            raise ValueError("A contig is listed twice in the table of the genes.")
        for column, out in (("n_genes", n_genes), ("called_in", called_in)):
            if column in genes.columns:
                out[rows] = _whole_numbers(
                    genes[column], f"The genes table's {column}", lowest=-1, default=-1
                )
    set_of = {name: i for i, name in enumerate(names)}
    return _Stored(
        sets=[{"name": name, "formula": formula} for name in names],
        parameters=parameters,
        marker_set=markers["set"].map(set_of).to_numpy(np.int64),
        marker_name=markers["marker"].to_numpy(dtype=object),
        weight=markers["weight"].to_numpy(np.float64),
        contig=found["contig"].to_numpy(np.int64),
        marker=found["marker"].to_numpy(np.int64),
        count=found["count"].to_numpy(np.int64),
        n_genes=n_genes,
        called_in=called_in,
    )


def write_markers(
    uri: str | Path,
    sets: pd.DataFrame,
    hits: pd.DataFrame,
    *,
    genes: pd.DataFrame | None = None,
    formula: str = "micomplete",
    parameters: Mapping[str, object] | None = None,
    commands: Sequence[str] = (),
    source: MetaCooler | None = None,
) -> None:
    """Store the marker genes found on a map's contigs, in place.

    They replace the map's markers, if any. The map is checked in full first,
    under its lock, and the markers are written to a staged copy of the map,
    checked, and the copy, validated in full, replaces the map (see
    :mod:`metacooler.io.staging`): a failure leaves the map as it was.

    Args:
        uri: A ``.metacool`` path, or an entry of an ``.mmetacool``
            (``file.mmetacool::entries/<name>``).
        sets: Every marker of each marker set the contigs were searched for:
            ``set``, ``marker`` and, optional, ``weight`` (a number greater
            than 0; 1 without); the sets in the order a tie keeps them (the
            first is the one a group's quality falls back on), each one's
            markers in its order, a marker once in a set.
        hits: The markers found on the contigs: ``contig`` (a contig of the
            map), ``set``, ``marker`` (a marker of *sets*) and, optional,
            ``count`` (the copies kept, 1 by default; 0 for a marker seen whose
            every copy was dropped, which weighs in the weighted completeness
            alone), a marker once on a contig.
        genes: How the genes of the contigs were called, optional: ``contig``
            and, optional, ``n_genes`` (how many genes were called on it) and
            ``called_in`` (a number shared by the contigs whose genes were
            called together, as one genome: a group of exactly those contigs
            has the quality the tool found; ``-1`` for a contig called alone).
            Unknown (``-1``) for a contig it does not list.
        formula: How the markers of a group make its quality: ``micomplete``,
            miComplete's numbers (:mod:`metacooler.stats`).
        parameters: How the markers were found, stored as JSON (the group's
            ``parameters`` attribute); by convention ``tool`` (the command
            that finds them, which the warnings name) and ``version``.
        commands: Command lines to append to ``metadata["commands"]``.
        source: The map they were found from, as opened for it: refused
            (``MapChangedError``) if its file changed since.

    Raises:
        ValueError: If a table is not what the description above says.
    """
    from metacooler.api import MetaCooler
    from metacooler.io.staging import in_session, lock, staged_inplace

    try:
        stored_parameters = json.loads(
            json.dumps(dict(parameters or {}), default=str, allow_nan=False)
        )
    except (TypeError, ValueError) as exc:
        raise ValueError(f"parameters must be JSON: {exc}") from exc
    path, key = _map_group(uri)
    with lock(path):
        try:
            mc = MetaCooler(uri)
            if not in_session(uri):
                validate(uri)
        except MetaCoolerFormatError as exc:
            _hint_broken_markers(uri, exc)
            raise
        with mc.open() as grp:
            contig_names = link_end_names(grp, LINK_END_CONTIGS)
        built = _as_stored(sets, hits, genes, contig_names, stored_parameters, formula)
        planned = [mc] if source is None else [mc, source]
        with (
            staged_inplace(uri, planned=planned, touches=()) as staged,
            h5py.File(staged, "r+") as f,
        ):
            grp = f[key] if key else f
            if _SCRATCH in grp:
                del grp[_SCRATCH]
            try:
                node = grp.create_group(_SCRATCH, track_order=True)
                _write_group(
                    node, replace(built, digests=map_digests(grp, MARKER_DIGESTS))
                )
                # Checked before it replaces the map's, with errors that
                # name it.
                _check_markers_structure(node)
                _check_markers(node, len(contig_names))
                if MARKERS_GROUP in grp:
                    del grp[MARKERS_GROUP]
                grp.move(_SCRATCH, MARKERS_GROUP)
            finally:
                # A failure leaves no scratch group in the map written.
                if _SCRATCH in grp:
                    del grp[_SCRATCH]
            if commands:
                metadata = read_metadata(grp)
                append_history(metadata, "commands", commands)
                write_metadata(grp, metadata)
    logger.info(
        "Wrote %d marker hit(s) on %d contig(s), in %d marker set(s), to %s",
        len(built.contig),
        len(np.unique(built.contig)),
        len(built.sets),
        uri,
    )


def describe_marker_sets(source: MetaCooler | str | Path) -> list[dict[str, object]]:
    """Describe the marker sets of a map: their markers, the contigs they
    were found on, and the genomes whose quality each gives.
    ``metacooler markers list`` prints them.

    Args:
        source: ``file.metacool``, ``file.mmetacool::entries/<name>``, or an
            open ``MetaCooler``.

    Returns:
        One dict per set, in the order a tie keeps them: ``name``;
        ``formula``; ``n_markers``; ``n_contigs``, the contigs one of its
        markers was found on; ``n_genomes``, the genomes whose quality it
        gives (``marker_set``, of ``MetaCooler.genome_stats``), of those with
        a marker present, ``__unbinned__`` none; and ``tool``, ``version`` and
        ``parameters``, how the markers were found, the same for every set.
        Empty when the map has no ``/markers``.
    """
    from metacooler.api import MetaCooler
    from metacooler.qc import UNBINNED_GENOME

    mc = source if isinstance(source, MetaCooler) else MetaCooler(source)
    markers = mc.markers
    if markers is None:
        return []
    names = list(dict.fromkeys(markers.sets["set"].astype(str)))
    n_markers = markers.sets["set"].astype(str).value_counts()
    hits = markers.hits.drop_duplicates(["set", "contig"])
    n_contigs = hits["set"].astype(str).value_counts()
    stats = mc.genome_stats()
    scored = (stats["genome"] != UNBINNED_GENOME) & (stats["present_markers"] > 0)
    n_genomes = stats.loc[scored, "marker_set"].astype(str).value_counts()
    parameters = dict(markers.parameters)
    return [
        {
            "name": name,
            "formula": markers.formulas.get(name),
            "n_markers": int(n_markers.get(name, 0)),
            "n_contigs": int(n_contigs.get(name, 0)),
            "n_genomes": int(n_genomes.get(name, 0)),
            "tool": parameters.get("tool"),
            "version": parameters.get("version"),
            "parameters": parameters,
        }
        for name in names
    ]


def drop_markers(uri: str | Path) -> bool:
    """Remove the marker genes of a map, in place.

    Through a staged copy of the map, under its lock (see
    :mod:`metacooler.io.staging`); a map without them is not written.

    Args:
        uri: A ``.metacool`` path, or an ``.mmetacool`` entry URI.

    Returns:
        Whether the map had them.

    Raises:
        KeyError: If *uri* is a ``.mmetacool`` collection or names no entry
            of one, as :class:`~metacooler.api.MetaCooler` raises.
        ValueError: If *uri* is not a ``.metacool`` map (a plain cooler).
    """
    from metacooler.api import MetaCooler
    from metacooler.io.staging import lock, staged_inplace

    path, key = _map_group(uri)
    with lock(path):
        # Resolves the URI without checking the map: drop_markers is what
        # removes markers that keep it from validating.
        mc = MetaCooler(uri, validate=False)
        if not is_metacooler(uri):
            raise ValueError(
                f"{uri} is not a .metacool map: its 'markers' group, if any, is "
                "not metacooler's, and is left alone."
            )
        with mc.open() as grp:
            if MARKERS_GROUP not in grp:
                return False
        with (
            staged_inplace(uri, planned=mc, touches=()) as staged,
            h5py.File(staged, "r+") as f,
        ):
            grp = f[key] if key else f
            del grp[MARKERS_GROUP]
    return True


def _hint_broken_markers(uri: str | Path, error: MetaCoolerFormatError) -> None:
    """Name ``drop_markers`` when the markers of the map fail the check."""
    path, key = _map_group(uri)
    with h5py.File(path, "r") as f:
        grp = f[key] if key else f
        node = grp.get(MARKERS_GROUP)
        if node is None:
            return
        try:
            if not isinstance(node, h5py.Group):
                raise MetaCoolerFormatError("/markers is not a group")
            n_contigs = len(grp["contigs"]["name"])
            _check_markers_structure(node)
            # Markers that no longer match the map are not refused.
            if not changed_ends(grp, markers_attributes(node).digests):
                _check_markers(node, n_contigs)
        except MetaCoolerFormatError:
            pass
        except (KeyError, ValueError, OSError):
            # Without the contigs the markers name, the error is the map's:
            # no hint.
            return
        else:
            return
    raise MetaCoolerFormatError(
        f"{error}. The /markers group of {uri} fails the check: "
        f"drop_markers({str(uri)!r}) removes it."
    ) from error


# ----------------------------------------------------------------------
# What the writers carry, renumber or drop
# ----------------------------------------------------------------------
def warn_markers_not_carried(uri: str | Path, output: str | Path, why: str) -> None:
    """Say that the markers of *uri* are not in *output*, and why."""
    logger.warning(
        "The marker genes of the contigs of %s are not carried to %s: %s. %s.",
        uri,
        output,
        why,
        _REFIND,
    )


def carry_markers(
    source: h5py.Group,
    target: h5py.Group,
    *,
    contig_map: np.ndarray | None = None,
) -> bool:
    """Carry a map's markers into a map made from it, of its contigs.

    The markers are of the contigs, whatever genome they are in: carried as
    they are, their contigs renumbered when *contig_map* moves them. They are
    dropped, with a warning, when they no longer match the source (see
    :mod:`metacooler.io.unmatched`), or when *target* has not the source's
    contigs, each in one row. The new map's contigs must be written already.

    Args:
        source: The source map's group (the file root for a ``.metacool``).
        target: The new map's group, which must not hold ``/markers``.
        contig_map: The row in *target* of each source contig; ``None`` for
            the same contigs, row for row.

    Returns:
        Whether *target* holds markers.

    Raises:
        MetaCoolerFormatError: If the markers of the source cannot be read.
    """
    node = source.get(MARKERS_GROUP)
    if not isinstance(node, h5py.Group):
        return False
    stored = _read_group(node)
    if dropped_unmatched(source, MARKERS_GROUP, stored.digests):
        return False
    n_source, n_target = len(stored.n_genes), len(target["contigs"]["name"])
    move = None if contig_map is None else np.asarray(contig_map, dtype=np.int64)
    if move is None:
        same = stored.digests[LINK_END_CONTIGS] == link_end_digest(
            target, LINK_END_CONTIGS
        )
    else:
        same = len(move) == n_source == n_target and np.array_equal(
            np.sort(move), np.arange(n_target)
        )
    if not same:
        logger.warning(
            "Dropped the marker genes of the contigs: the map written does not "
            "have the contigs they were found on, each in one row. %s%s.",
            _REFIND,
            _tool_of(stored.parameters),
        )
        return False
    if move is not None:
        contig = move[stored.contig]
        order = np.lexsort((stored.marker, contig))
        n_genes = np.empty(n_target, dtype=np.int64)
        called_in = np.empty(n_target, dtype=np.int64)
        n_genes[move] = stored.n_genes
        called_in[move] = stored.called_in
        stored = replace(
            stored,
            contig=contig[order],
            marker=stored.marker[order],
            count=stored.count[order],
            n_genes=n_genes,
            called_in=called_in,
        )
    _write_group(
        target.create_group(MARKERS_GROUP, track_order=True),
        replace(stored, digests=map_digests(target, MARKER_DIGESTS)),
    )
    return True


def markers_digest(grp: h5py.Group) -> str:
    """A digest of the markers of a map, of their values, to compare two
    maps' (``merge``): empty for a map without them."""
    node = grp.get(MARKERS_GROUP)
    if not isinstance(node, h5py.Group):
        return ""
    stored = _read_group(node)
    digest = hashlib.sha256()
    attributes = {
        "sets": stored.sets,
        "parameters": stored.parameters,
        "digests": stored.digests,
        "names": [str(name) for name in stored.marker_name],
    }
    digest.update(json.dumps(attributes, sort_keys=True).encode())
    for values in (
        stored.marker_set,
        stored.weight,
        stored.contig,
        stored.marker,
        stored.count,
        stored.n_genes,
        stored.called_in,
    ):
        digest.update(np.ascontiguousarray(values).tobytes())
    return digest.hexdigest()


# ----------------------------------------------------------------------
# The tables of ``metacooler markers add``
# ----------------------------------------------------------------------
def read_marker_tables(
    sets: str | Path, hits: str | Path, genes: str | Path | None = None
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame | None]:
    """Read the tables ``metacooler markers add`` takes: tab-separated, each
    with a header line naming its columns (see :func:`write_markers`).

    Args:
        sets: The markers of each set: ``set``, ``marker`` and, optional,
            ``weight``.
        hits: The markers found on the contigs: ``contig``, ``set``,
            ``marker`` and, optional, ``count``.
        genes: How the genes of the contigs were called, optional:
            ``contig`` and, optional, ``n_genes`` and ``called_in``.

    Returns:
        The three tables, the third ``None`` without *genes*.

    Raises:
        ValueError: If a table cannot be read as one.
    """
    return (
        read_user_table(sets, kind="Marker sets table"),
        read_user_table(hits, kind="Marker hits table"),
        None if genes is None else read_user_table(genes, kind="Genes table"),
    )
