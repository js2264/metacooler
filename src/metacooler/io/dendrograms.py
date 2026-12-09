"""The ``/dendrograms`` group: hierarchical clusterings of a map's units.

The genomes of a map, and the contigs of each genome, clustered from the
contacts between them (:mod:`metacooler.dendrogram`): ``metacooler
dendrogram`` computes them (:func:`metacooler.compute_dendrograms`) and stores
them here (:func:`write_dendrograms`); :class:`metacooler.MetaCooler` reads
them back (``dendrograms``, ``dendrogram``). See
``docs/format.md#dendrograms`` for the layout.

A dendrogram is *derived data*, as a weight is: the group's ``depends_on``
attribute names what it was computed from -- ``pixels``, ``genome_id`` (the
assignment), ``bins/<weight>`` (the weight its contacts were balanced with),
``contigs/<column>`` -- and a writer that changes one of them drops the group
(:func:`drop_stale_dendrograms`), while one that only moves the genomes or the
contigs to other rows carries it, renumbered (:func:`carry_dendrograms`).
"""

from __future__ import annotations

import json
import logging
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import TYPE_CHECKING

import h5py
import numpy as np
import pandas as pd

from metacooler.dendrogram import DENDROGRAM_LEVELS, Dendrogram, in_drawing_order
from metacooler.io._utils import (
    append_history,
    read_metadata,
    write_column,
    write_metadata,
)
from metacooler.io.unmatched import dropped_unmatched
from metacooler.schema import (
    DENDROGRAM_DIGESTS,
    DENDROGRAMS_GROUP,
    NO_GENOME,
    MetaCoolerFormatError,
    _check_dendrograms,
    _check_dendrograms_structure,
    changed_ends,
    dendrogram_attributes,
    is_metacooler,
    linkage_problem,
    map_digests,
    recorded_digests,
    validate,
)
from metacooler.uri import parse_uri

if TYPE_CHECKING:
    from metacooler.api import MetaCooler

logger = logging.getLogger("metacooler")

#: Where :func:`write_dendrograms` builds the new group before swapping it in.
_SCRATCH = ".dendrograms-scratch"

#: The ``depends_on`` entries of the contacts and of the assignment, which
#: every dendrogram computed from a map has.
DEPENDS_ON_PIXELS = "pixels"
DEPENDS_ON_ASSIGNMENT = "genome_id"
#: Prefixes of the ``depends_on`` entries naming a ``/contigs`` column or a
#: weight column of ``/bins``.
CONTIG_COLUMN_PREFIX = "contigs/"
WEIGHT_PREFIX = "bins/"

#: How to compute them again, as the warnings say.
_RECOMPUTE = "Compute them again with 'metacooler dendrogram'."


@dataclass(frozen=True)
class _Stored:
    """A ``/dendrograms`` group in memory, by rows, as it is stored."""

    parameters: dict
    depends_on: list[str]
    #: ``table/genome``: the genome row of each dendrogram of contigs,
    #: :data:`~metacooler.schema.NO_GENOME` for the dendrogram of the genomes.
    genome: np.ndarray
    n_leaves: np.ndarray
    #: ``leaves/unit``, dendrogram after dendrogram, each left to right.
    unit: np.ndarray
    #: ``merges/``: ``left``, ``right``, ``height``, ``size``, one row per
    #: merge, dendrogram after dendrogram.
    merges: np.ndarray
    #: The digests of the contigs and the genomes whose rows they name
    #: (:func:`~metacooler.schema.map_digests`); none in a group that
    #: metacooler 0.6 or earlier wrote.
    digests: dict[str, str] = field(default_factory=dict)

    @property
    def leaf_offset(self) -> np.ndarray:
        return _offsets(self.n_leaves)

    @property
    def merge_offset(self) -> np.ndarray:
        return _offsets(self.n_leaves - 1)


def _offsets(counts: np.ndarray) -> np.ndarray:
    """The CSR offsets of *counts*: one more entry, from 0."""
    offsets = np.zeros(len(counts) + 1, dtype=np.int64)
    offsets[1:] = np.cumsum(counts)
    return offsets


def _write_group(group: h5py.Group, stored: _Stored) -> None:
    """Write *stored* into the empty *group* (see docs/format.md#dendrograms)."""
    group.attrs["parameters"] = json.dumps(stored.parameters, sort_keys=True)
    group.attrs["depends_on"] = np.array(stored.depends_on, dtype=h5py.string_dtype())
    if stored.digests:
        group.attrs["digests"] = json.dumps(stored.digests, sort_keys=True)
    owners = np.arange(len(stored.genome))
    table = group.create_group("table", track_order=True)
    levels = np.where(stored.genome == NO_GENOME, "genome", "contig")
    write_column(table, "level", levels)
    write_column(table, "genome", stored.genome, np.int32)
    write_column(table, "n_leaves", stored.n_leaves, np.int32)
    leaves = group.create_group("leaves", track_order=True)
    write_column(leaves, "dendrogram_id", np.repeat(owners, stored.n_leaves), np.int32)
    write_column(leaves, "unit", stored.unit, np.int32)
    merges = group.create_group("merges", track_order=True)
    write_column(
        merges, "dendrogram_id", np.repeat(owners, stored.n_leaves - 1), np.int32
    )
    write_column(merges, "left", stored.merges[:, 0], np.int32)
    write_column(merges, "right", stored.merges[:, 1], np.int32)
    write_column(merges, "height", stored.merges[:, 2], np.float64)
    write_column(merges, "size", stored.merges[:, 3], np.int32)
    indexes = group.create_group("indexes", track_order=True)
    write_column(indexes, "leaf_offset", stored.leaf_offset, np.int64)
    write_column(indexes, "merge_offset", stored.merge_offset, np.int64)


def _read_group(group: h5py.Group) -> _Stored:
    """Read a stored ``/dendrograms`` group, by rows."""
    parameters, depends = dendrogram_attributes(group)
    merges = group["merges"]
    return _Stored(
        parameters=parameters,
        depends_on=depends,
        genome=np.asarray(group["table"]["genome"][()]).astype(np.int64),
        n_leaves=np.asarray(group["table"]["n_leaves"][()]).astype(np.int64),
        unit=np.asarray(group["leaves"]["unit"][()]).astype(np.int64),
        merges=np.column_stack(
            [
                np.asarray(merges[column][()]).astype(np.float64)
                for column in ("left", "right", "height", "size")
            ]
        ).reshape(-1, 4),
        digests=recorded_digests(group, f"/{DENDROGRAMS_GROUP}", DENDROGRAM_DIGESTS),
    )


def read_dendrograms(
    group: h5py.Group,
    genome_names: np.ndarray,
    contig_names: np.ndarray,
    rows: Iterable[int] | None = None,
) -> list[Dendrogram]:
    """The dendrograms of a stored ``/dendrograms`` group, named.

    Args:
        group: The group.
        genome_names: ``/genomes/name``, as text.
        contig_names: ``/contigs/name``, as text.
        rows: The rows of ``table/`` to read (default: every one), each read
            alone: a genome's dendrogram is read without the others'.

    Returns:
        One :class:`~metacooler.dendrogram.Dendrogram` per row, in the order
        of *rows*.
    """
    table, leaves, merges = group["table"], group["leaves"], group["merges"]
    genome = np.asarray(table["genome"][()]).astype(np.int64)
    leaf_offset = np.asarray(group["indexes"]["leaf_offset"][()]).astype(np.int64)
    merge_offset = np.asarray(group["indexes"]["merge_offset"][()]).astype(np.int64)
    out = []
    for row in range(len(genome)) if rows is None else rows:
        lo, hi = int(leaf_offset[row]), int(leaf_offset[row + 1])
        units = np.asarray(leaves["unit"][lo:hi]).astype(np.int64)
        mlo, mhi = int(merge_offset[row]), int(merge_offset[row + 1])
        linkage = np.column_stack(
            [
                np.asarray(merges[column][mlo:mhi]).astype(np.float64)
                for column in ("left", "right", "height", "size")
            ]
        ).reshape(-1, 4)
        of_genomes = genome[row] == NO_GENOME
        names = genome_names if of_genomes else contig_names
        out.append(
            Dendrogram(
                level="genome" if of_genomes else "contig",
                genome=None if of_genomes else str(genome_names[genome[row]]),
                leaves=tuple(str(name) for name in names[units]),
                linkage=linkage,
            )
        )
    return out


def _check_depends(
    depends_on: str | Iterable[str],
    contig_columns: Iterable[str],
    weights: Iterable[str],
) -> list[str]:
    """The ``depends_on`` entries of dendrograms about to be stored, checked.

    An entry is ``pixels``, ``genome_id``, ``contigs/<column>`` naming a
    column of ``/contigs``, or ``bins/<weight>`` naming a weight column of
    ``/bins``: a typo would leave dendrograms no edit can make stale.

    Raises:
        ValueError: If an entry is none of these.
    """
    if isinstance(depends_on, str):
        depends_on = [depends_on]
    entries = list(dict.fromkeys(str(entry) for entry in depends_on))
    named = (
        (CONTIG_COLUMN_PREFIX, {c for c in contig_columns if c != "genome_id"}),
        (WEIGHT_PREFIX, set(weights)),
    )

    def known(entry: str) -> bool:
        if entry in (DEPENDS_ON_PIXELS, DEPENDS_ON_ASSIGNMENT):
            return True
        return any(
            entry.startswith(prefix) and entry[len(prefix) :] in names
            for prefix, names in named
        )

    bad = [entry for entry in entries if not known(entry)]
    if bad:
        raise ValueError(
            "depends_on entries must be 'pixels', 'genome_id', "
            "'contigs/<column>' naming a /contigs column or 'bins/<weight>' "
            f"naming a weight column; got {', '.join(repr(b) for b in bad)}."
        )
    return entries


def _as_stored(
    dendrograms: Sequence[Dendrogram],
    genome_names: np.ndarray,
    contig_names: np.ndarray,
    parameters: dict,
    depends_on: list[str],
) -> _Stored:
    """*dendrograms*, by rows of the map, as :func:`_write_group` writes them.

    A dendrogram whose leaves are not in the order it is drawn is put in it.

    Raises:
        ValueError: On an unknown level, genome or leaf, a linkage that is
            not one of its leaves, or two dendrograms of the genomes or of
            one genome.
    """
    from scipy.cluster.hierarchy import leaves_list

    genomes = pd.Index(genome_names)
    contigs = pd.Index(contig_names)
    rows, sizes, units, linkages = [], [], [], []
    for dendrogram in dendrograms:
        if dendrogram.level not in DENDROGRAM_LEVELS:
            raise ValueError(
                f"Unknown dendrogram level {dendrogram.level!r}: one of "
                f"{', '.join(DENDROGRAM_LEVELS)}."
            )
        of_genomes = dendrogram.level == "genome"
        if of_genomes:
            row = NO_GENOME
        else:
            row = int(genomes.get_indexer([dendrogram.genome])[0])
            if row < 0:
                raise ValueError(
                    f"The map has no genome {dendrogram.genome!r} for a dendrogram "
                    "of its contigs."
                )
        n = dendrogram.n_leaves
        linkage = np.asarray(dendrogram.linkage, dtype=np.float64)
        if n < 2 or linkage.shape != (n - 1, 4):
            raise ValueError(
                f"The dendrogram {dendrogram.name!r} has {n} leaves and a linkage "
                f"of shape {linkage.shape}: it needs two leaves or more and one "
                "merge fewer than leaves."
            )
        children = linkage[:, :2]
        problem = (
            None
            if np.array_equal(children, np.round(children))
            else (0, "merges nodes that are not whole numbers")
        ) or linkage_problem(
            np.array([n]),
            children[:, 0],
            children[:, 1],
            linkage[:, 2],
            linkage[:, 3],
            drawn=False,
        )
        if problem is not None:
            raise ValueError(
                f"The dendrogram {dendrogram.name!r} has no valid linkage: it "
                f"{problem[1]}."
            )
        found = (genomes if of_genomes else contigs).get_indexer(
            list(dendrogram.leaves)
        )
        if np.any(found < 0):
            missing = [
                name
                for name, at in zip(dendrogram.leaves, found, strict=True)
                if at < 0
            ]
            raise ValueError(
                f"The dendrogram {dendrogram.name!r} has leaves the map has no "
                f"{'genome' if of_genomes else 'contig'} of: "
                f"{', '.join(map(repr, missing[:5]))}"
                f"{' ...' if len(missing) > 5 else ''}."
            )
        order = leaves_list(linkage)
        if not np.array_equal(order, np.arange(n)):
            found = found[order]
            linkage = in_drawing_order(linkage, order)
        rows.append(row)
        sizes.append(n)
        units.append(found)
        linkages.append(linkage)
    genome = np.asarray(rows, dtype=np.int64)
    order = np.argsort(genome, kind="stable")
    twice = genome[order][1:][np.diff(genome[order]) == 0]
    if twice.size:
        which = (
            "the genomes"
            if twice[0] == NO_GENOME
            else f"the contigs of {genome_names[twice[0]]!r}"
        )
        raise ValueError(f"Got two dendrograms of {which}: a map keeps one.")
    return _Stored(
        parameters=parameters,
        depends_on=depends_on,
        genome=genome[order],
        n_leaves=np.asarray(sizes, dtype=np.int64)[order],
        unit=(
            np.concatenate([units[k] for k in order]).astype(np.int64)
            if units
            else np.zeros(0, dtype=np.int64)
        ),
        merges=(
            np.concatenate([linkages[k] for k in order])
            if linkages
            else np.zeros((0, 4), dtype=np.float64)
        ),
    )


def _map_group(uri: str | Path) -> tuple[Path, str]:
    """The file and the HDF5 group of the map *uri* addresses."""
    path, group = parse_uri(str(uri))
    return Path(path), group.strip("/")


def _names(node: h5py.Dataset) -> np.ndarray:
    """A name column, as text."""
    return np.array(
        [v.decode("utf-8") if isinstance(v, bytes) else str(v) for v in node[()]],
        dtype=object,
    )


def write_dendrograms(
    uri: str | Path,
    dendrograms: Sequence[Dendrogram],
    *,
    parameters: Mapping[str, object] | None = None,
    depends_on: str | Sequence[str] = (DEPENDS_ON_PIXELS, DEPENDS_ON_ASSIGNMENT),
    commands: Sequence[str] = (),
    source: MetaCooler | None = None,
) -> None:
    """Replace the dendrograms of a map, in place.

    The map keeps one run: its previous ``/dendrograms``, if any, is replaced
    whole. The map is checked in full first, under its lock, and the new group
    is written to a staged copy of the map, checked, and the copy, validated in
    full, replaces the map (see :mod:`metacooler.io.staging`): a failure leaves
    the map as it was.

    Args:
        uri: A ``.metacool`` path, or an entry of an ``.mmetacool``
            (``file.mmetacool::entries/<name>``).
        dendrograms: At most one dendrogram of the genomes and one of the
            contigs of each genome, their leaves named as the map names its
            genomes and contigs; in any order (they are stored by genome). A
            dendrogram whose leaves are not in the order it is drawn
            (scipy's ``leaves_list``) is put in it.
        parameters: How they were computed, stored as JSON (the group's
            ``parameters`` attribute).
        depends_on: What they were computed from: ``pixels``, ``genome_id``
            (the contig-to-genome assignment), ``bins/<weight>`` for the
            weight the contacts were balanced with, ``contigs/<column>`` for
            each ``/contigs`` column read. A writer that changes one drops
            them.
        commands: Command lines to append to ``metadata["commands"]``.
        source: The map they were computed from, as opened for it: refused
            (``MapChangedError``) if its file changed since.

    Raises:
        ValueError: If a dendrogram is not what the description above says,
            or a ``depends_on`` entry names nothing the map holds.
        MetaCoolerFormatError: If a dendrogram of a genome has a contig of
            another genome.
    """
    from metacooler.api import MetaCooler
    from metacooler.io.staging import (
        check_source_depends,
        in_session,
        lock,
        staged_inplace,
    )
    from metacooler.io.weights import weight_columns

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
            _hint_broken_dendrograms(uri, exc)
            raise
        with mc.open() as grp:
            entries = _check_depends(
                depends_on, grp["contigs"].keys(), weight_columns(grp["bins"])
            )
            genome_names = _names(grp["genomes"]["name"])
            contig_names = _names(grp["contigs"]["name"])
            genome_ids = np.asarray(grp["contigs"]["genome_id"][()]).astype(np.int64)
        built = _as_stored(
            dendrograms, genome_names, contig_names, stored_parameters, entries
        )
        judged = check_source_depends(uri, source, entries)
        planned = [mc] if source is None or judged else [mc, source]
        with (
            staged_inplace(uri, planned=planned, touches=()) as staged,
            h5py.File(staged, "r+") as f,
        ):
            grp = f[key] if key else f
            if _SCRATCH in grp:
                del grp[_SCRATCH]
            try:
                scratch = grp.create_group(_SCRATCH)
                _write_group(
                    scratch,
                    replace(built, digests=map_digests(grp, DENDROGRAM_DIGESTS)),
                )
                # Checked before it replaces the map's group, with errors that
                # name it.
                _check_dendrograms_structure(scratch)
                _check_dendrograms(scratch, genome_ids, len(genome_names))
            except BaseException:
                # A failure leaves no scratch group in the map written.
                if _SCRATCH in grp:
                    del grp[_SCRATCH]
                raise
            if DENDROGRAMS_GROUP in grp:
                del grp[DENDROGRAMS_GROUP]
            grp.move(_SCRATCH, DENDROGRAMS_GROUP)
            if commands:
                metadata = read_metadata(grp)
                append_history(metadata, "commands", commands)
                write_metadata(grp, metadata)
    logger.info("Wrote %d dendrogram(s) to %s", len(built.genome), uri)


def drop_dendrograms(uri: str | Path) -> bool:
    """Remove the dendrograms of a map, in place.

    Through a staged copy of the map, under its lock (see
    :mod:`metacooler.io.staging`); a map without dendrograms is not written.

    Args:
        uri: A ``.metacool`` path, or an ``.mmetacool`` entry URI.

    Returns:
        Whether the map had any.

    Raises:
        KeyError: If *uri* is a ``.mmetacool`` collection or names no entry
            of one, as :class:`~metacooler.api.MetaCooler` raises.
        ValueError: If *uri* is not a ``.metacool`` map (a plain cooler).
    """
    from metacooler.api import MetaCooler
    from metacooler.io.staging import lock, staged_inplace

    path, key = _map_group(uri)
    with lock(path):
        # Resolves the URI without checking the map: drop_dendrograms is what
        # removes a /dendrograms group that keeps it from opening.
        mc = MetaCooler(uri, validate=False)
        if not is_metacooler(uri):
            raise ValueError(
                f"{uri} is not a .metacool map: its 'dendrograms' group, if any, "
                "is not metacooler's, and is left alone."
            )
        with mc.open() as grp:
            if DENDROGRAMS_GROUP not in grp:
                return False
        with (
            staged_inplace(uri, planned=mc, touches=()) as staged,
            h5py.File(staged, "r+") as f,
        ):
            grp = f[key] if key else f
            del grp[DENDROGRAMS_GROUP]
    return True


def _hint_broken_dendrograms(uri: str | Path, error: MetaCoolerFormatError) -> None:
    """Name ``drop_dendrograms`` when the map's own ``/dendrograms`` fails the
    check, since writing new ones would replace it anyway."""
    path, key = _map_group(uri)
    with h5py.File(path, "r") as f:
        grp = f[key] if key else f
        node = grp.get(DENDROGRAMS_GROUP)
        genome_ids = grp.get("contigs/genome_id")
        names = grp.get("genomes/name")
        # Without the assignment, the group cannot be checked, and the error
        # is the map's: no hint.
        if (
            node is None
            or not isinstance(genome_ids, h5py.Dataset)
            or not isinstance(names, h5py.Dataset)
        ):
            return
        try:
            if not isinstance(node, h5py.Group):
                raise MetaCoolerFormatError("/dendrograms is not a group")
            _check_dendrograms_structure(node)
            # One that no longer matches the map is not refused.
            digests = recorded_digests(
                node, f"/{DENDROGRAMS_GROUP}", DENDROGRAM_DIGESTS
            )
            if not changed_ends(grp, digests):
                _check_dendrograms(
                    node, np.asarray(genome_ids[()]).astype(np.int64), len(names)
                )
        except MetaCoolerFormatError:
            raise MetaCoolerFormatError(
                f"{error}. The /dendrograms group of {uri} fails the check too: "
                f"drop_dendrograms({str(uri)!r}) removes it."
            ) from error


def stale_dendrograms(
    grp: h5py.Group,
    *,
    pixels: bool = False,
    assignment: bool = False,
    contig_columns: Iterable[str] = (),
    weights: Iterable[str] = (),
) -> list[str]:
    """What, of what a map's dendrograms depend on, an edit changes.

    Args:
        grp: The map's group.
        pixels: The edit changes the contacts.
        assignment: The edit changes the contig-to-genome assignment.
        contig_columns: ``/contigs`` columns the edit adds, replaces or drops.
        weights: Weight columns of ``/bins`` the edit replaces or drops.

    Returns:
        The ``depends_on`` entries of the map's dendrograms that the edit
        changes; none for a map without dendrograms. A group whose
        ``depends_on`` cannot be read is stale whatever the edit changes.
    """
    node = grp.get(DENDROGRAMS_GROUP)
    changed = {
        *([DEPENDS_ON_PIXELS] if pixels else []),
        *([DEPENDS_ON_ASSIGNMENT] if assignment else []),
        *(f"{CONTIG_COLUMN_PREFIX}{c}" for c in contig_columns),
        *(f"{WEIGHT_PREFIX}{w}" for w in weights),
    }
    if node is None or not changed:
        return []
    try:
        _, needs = dendrogram_attributes(node)
    except MetaCoolerFormatError:
        return sorted(changed)
    return [entry for entry in needs if entry in changed]


def _described(entries: Iterable[str]) -> str:
    """``depends_on`` entries, in words."""
    words = []
    for entry in entries:
        if entry == DEPENDS_ON_PIXELS:
            words.append("the contacts")
        elif entry == DEPENDS_ON_ASSIGNMENT:
            words.append("the contig-to-genome assignment")
        elif entry.startswith(WEIGHT_PREFIX):
            words.append(f"the weight /bins/{entry.removeprefix(WEIGHT_PREFIX)}")
        else:
            words.append(
                f"the column /contigs/{entry.removeprefix(CONTIG_COLUMN_PREFIX)}"
            )
    return ", ".join(words)


def warn_dropped_dendrograms(entries: Iterable[str]) -> None:
    """Say that a map's dendrograms were dropped, computed from *entries*
    (``depends_on`` entries), which an edit changed."""
    logger.warning(
        "Dropped the dendrograms: they were computed from %s, which this edit "
        "changed. %s",
        _described(entries),
        _RECOMPUTE,
    )


def drop_stale_dendrograms(
    grp: h5py.Group,
    *,
    pixels: bool = False,
    assignment: bool = False,
    contig_columns: Iterable[str] = (),
    weights: Iterable[str] = (),
) -> bool:
    """Delete a map's dendrograms when an edit changes what they depend on,
    and say so.

    Args:
        grp: The map's group, open for writing.
        pixels: The edit changes the contacts.
        assignment: The edit changes the contig-to-genome assignment.
        contig_columns: ``/contigs`` columns the edit adds, replaces or drops.
        weights: Weight columns of ``/bins`` the edit replaces or drops.

    Returns:
        Whether they were deleted.
    """
    stale = stale_dendrograms(
        grp,
        pixels=pixels,
        assignment=assignment,
        contig_columns=contig_columns,
        weights=weights,
    )
    if not stale:
        return False
    del grp[DENDROGRAMS_GROUP]
    warn_dropped_dendrograms(stale)
    return True


def warn_dendrograms_not_carried(uri: str | Path, output: str | Path, why: str) -> None:
    """Say that the dendrograms of *uri* are not in *output*, and why."""
    logger.warning(
        "The dendrograms of %s are not carried to %s: %s. %s",
        uri,
        output,
        why,
        _RECOMPUTE,
    )


def _gather(offsets: np.ndarray, order: np.ndarray) -> np.ndarray:
    """The rows of the dendrograms *order*, in that order, of a column whose
    dendrogram ``k`` holds rows ``offsets[k]:offsets[k + 1]``."""
    counts = np.diff(offsets)[order]
    before = _offsets(counts)[:-1]
    return np.repeat(offsets[:-1][order] - before, counts) + np.arange(
        int(counts.sum())
    )


def _renumbered(
    stored: _Stored,
    genome_map: np.ndarray | None,
    contig_map: np.ndarray | None,
) -> _Stored | None:
    """*stored* with its genomes and contigs moved to their new rows, and its
    dendrograms of contigs sorted again by genome; ``None`` if a genome or a
    contig of a dendrogram has no new row."""
    genome = stored.genome.copy()
    unit = stored.unit.copy()
    of_contigs = genome != NO_GENOME
    leaf_of_genomes = np.repeat(~of_contigs, stored.n_leaves)
    for move, rows in (
        (genome_map, [(genome, of_contigs), (unit, leaf_of_genomes)]),
        (contig_map, [(unit, ~leaf_of_genomes)]),
    ):
        if move is None:
            continue
        move = np.asarray(move, dtype=np.int64)
        for values, which in rows:
            moved = move[values[which]]
            if np.any(moved < 0):
                return None
            values[which] = moved
    order = np.argsort(genome, kind="stable")
    return _Stored(
        parameters=stored.parameters,
        depends_on=stored.depends_on,
        genome=genome[order],
        n_leaves=stored.n_leaves[order],
        unit=unit[_gather(stored.leaf_offset, order)],
        merges=stored.merges[_gather(stored.merge_offset, order)],
    )


def _of_named_genomes(parameters: Mapping[str, object]) -> bool:
    """Whether the dendrograms were computed of genomes selected by name
    alone (``compute_dendrograms(genomes=...)``): a genome made since is not
    one of them. Of all the genomes, or of contigs a selection or a filter
    picks, it could be."""
    return (
        parameters.get("genomes") is not None
        and parameters.get("contigs") is None
        and parameters.get("filters") is None
    )


def carry_held_dendrograms(
    source: h5py.Group,
    target: h5py.Group,
    *,
    genome_map: np.ndarray,
    genome_names: Sequence[str] | np.ndarray,
    contig_map: np.ndarray | None = None,
    new_genomes: Sequence[str] = (),
) -> bool:
    """Carry the dendrograms of a map that still hold after a reassignment
    into the map it writes, or keep them in place: that of the genomes when
    each of its genomes kept its contigs, and that of a genome's contigs when
    the genome kept them, renumbered. A distance between two units is of
    their contacts and of the hits of each in the whole map (see
    :func:`metacooler.dendrogram.contact_distances`), which the other genomes
    do not change. The dendrogram of all the genomes also goes when the
    reassignment makes a genome, which it would not place; one of genomes
    selected by name (``compute_dendrograms(genomes=...)``) stays. The others
    are dropped, with a warning naming them; carried to a new map, all are
    dropped when they no longer match the source (see
    :mod:`metacooler.io.unmatched`).

    Args:
        source: The source map's group (the file root for a ``.metacool``).
        target: The new map's group, which must not hold ``/dendrograms``;
            or *source* itself, to keep them in place.
        genome_map: The new row of each source genome that kept its contigs,
            renamed or not; ``-1`` for one whose contigs changed, or that is
            gone (see :func:`metacooler.io.links.held_genomes`).
        genome_names: The source genomes' names, for the warning.
        contig_map: The new row of each source contig, when they moved.
        new_genomes: The new map's genomes that hold contigs and that no
            source genome is with its contigs (made, or changed), but
            ``__unbinned__``: those a dendrogram of all the genomes would
            have to place.

    Returns:
        Whether any was carried.
    """
    if DENDROGRAMS_GROUP not in source:
        return False
    in_place = source == target
    node = source[DENDROGRAMS_GROUP]
    digests = recorded_digests(node, f"/{DENDROGRAMS_GROUP}", DENDROGRAM_DIGESTS)
    if not in_place and dropped_unmatched(source, DENDROGRAMS_GROUP, digests):
        return False
    stored = _read_group(node)
    genome_map = np.asarray(genome_map, dtype=np.int64)
    of_genomes = stored.genome == NO_GENOME
    held = np.ones(len(stored.genome), dtype=bool)
    held[~of_genomes] = genome_map[stored.genome[~of_genomes]] >= 0
    offsets = stored.leaf_offset
    # Of all the genomes (but __unbinned__), not of some named: a new genome
    # is one it lacks.
    unplaced = [] if _of_named_genomes(stored.parameters) else list(new_genomes)
    placed = np.zeros(len(held), dtype=bool)
    for row in np.flatnonzero(of_genomes):
        leaves = stored.unit[offsets[row] : offsets[row + 1]]
        placed[row] = bool(np.all(genome_map[leaves] >= 0))
        held[row] = placed[row] and not unplaced
    kept = np.flatnonzero(held)
    if in_place:
        del source[DENDROGRAMS_GROUP]
    if len(kept) < len(held):
        made = ", ".join(map(str, unplaced[:5])) + (
            ", ..." if len(unplaced) > 5 else ""
        )
        lost = [
            (
                f"the dendrogram of the genomes, which lacks the new genome(s) {made}"
                if placed[row]
                else "the dendrogram of the genomes"
            )
            if of_genomes[row]
            else f"that of the contigs of {genome_names[int(stored.genome[row])]}"
            for row in np.flatnonzero(~held)
        ]
        shown = ", ".join(lost[:10]) + (", ..." if len(lost) > 10 else "")
        logger.warning(
            "Dropped %d of the %d dendrogram(s), whose genomes' contigs changed: "
            "%s. %s",
            len(lost),
            len(held),
            shown,
            _RECOMPUTE,
        )
    if not len(kept):
        return False
    subset = _Stored(
        parameters=stored.parameters,
        depends_on=stored.depends_on,
        genome=stored.genome[kept],
        n_leaves=stored.n_leaves[kept],
        unit=stored.unit[_gather(offsets, kept)],
        merges=stored.merges[_gather(stored.merge_offset, kept)],
    )
    renumbered = _renumbered(subset, genome_map, contig_map)
    assert renumbered is not None  # each unit of those kept has a new row
    _write_group(
        target.create_group(DENDROGRAMS_GROUP),
        replace(renumbered, digests=map_digests(target, DENDROGRAM_DIGESTS)),
    )
    return True


def carry_dendrograms(
    source: h5py.Group,
    target: h5py.Group,
    *,
    genome_map: np.ndarray | None = None,
    contig_map: np.ndarray | None = None,
) -> bool:
    """Carry a map's ``/dendrograms`` into a map made from it, or renumber
    them in place.

    For a writer whose map has the source's contacts and assignment, the
    genomes or the contigs at most moved to other rows (a reassignment that
    moves no contig, a re-binning by contig). Carried to a new map, they are
    dropped, with a warning, when they no longer match the source (see
    :mod:`metacooler.io.unmatched`; a writer that renumbers a map in place
    drops them first); renumbered, they record the digests of the map
    written.

    Args:
        source: The source map's group (the file root for a ``.metacool``).
        target: The new map's group, which must not hold ``/dendrograms``;
            or *source* itself, to renumber its dendrograms in place.
        genome_map: The new row of each source genome, ``-1`` for none.
        contig_map: The new row of each source contig, ``-1`` for none.

    Returns:
        Whether the dendrograms were carried: ``False`` when the source has
        none, or a genome or a contig of one has no new row (they are then
        not carried, nor kept in place, and a warning says so).
    """
    if DENDROGRAMS_GROUP not in source:
        return False
    in_place = source == target
    node = source[DENDROGRAMS_GROUP]
    digests = recorded_digests(node, f"/{DENDROGRAMS_GROUP}", DENDROGRAM_DIGESTS)
    if not in_place and dropped_unmatched(source, DENDROGRAMS_GROUP, digests):
        return False
    if genome_map is None and contig_map is None:
        if not in_place:
            source.copy(node, target, name=DENDROGRAMS_GROUP)
        return True
    renumbered = _renumbered(_read_group(node), genome_map, contig_map)
    if in_place:
        del source[DENDROGRAMS_GROUP]
    if renumbered is None:
        logger.warning(
            "Dropped the dendrograms: a genome or a contig of theirs is not in "
            "the map written. %s",
            _RECOMPUTE,
        )
        return False
    _write_group(
        target.create_group(DENDROGRAMS_GROUP),
        replace(renumbered, digests=map_digests(target, DENDROGRAM_DIGESTS)),
    )
    return True
