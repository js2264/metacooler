"""The ``/links`` group: sets of links between the units of a map.

A link joins two units of a map -- two genomes, a genome and a contig, a
cluster of a clustering round and a genome (metaTOR's mobile elements and the
genomes that host them) -- and carries what its tool found of it: a signal, a
share, a flag. A tool stores each of its sets of links here
(:func:`write_links`), one subgroup per set, the units named by their rows;
:class:`metacooler.MetaCooler` reads them back by name (``link_sets``,
``links``). See ``docs/format.md#links`` for the layout.

A link set is *derived data*, as a dendrogram is: its ``depends_on``
attribute names what it was found from -- ``pixels``, ``genome_id`` (the
assignment), ``contigs/<column>``, ``bins/<weight>`` and ``clusters/<round>``
-- and a writer that changes one of them drops the set
(:func:`drop_stale_links`), while one that only moves the units it links to
other rows carries it, renumbered (:func:`carry_links`). Its ``digests``
attribute records what its ids were rows of when it was written, so that a
set kept as it was by a writer that knows nothing of link sets, while it
moved the units, is not shown rather than naming other units
(:mod:`metacooler.io.unmatched`).

A reassignment keeps the links of a set found from the assignment that it
leaves true, and records the units the set then says nothing of, its
``unresolved`` units (:class:`Reassignment`, :func:`carry_links`).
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

from metacooler.io._utils import (
    append_history,
    read_metadata,
    write_column,
    write_metadata,
)
from metacooler.io.clusters import _first, _refuse_missing, refuse_unstorable
from metacooler.io.dendrograms import (
    CONTIG_COLUMN_PREFIX,
    DEPENDS_ON_ASSIGNMENT,
    DEPENDS_ON_PIXELS,
    WEIGHT_PREFIX,
)
from metacooler.io.dendrograms import _described as _described_entries
from metacooler.io.unmatched import dropped_unmatched
from metacooler.schema import (
    CLUSTERS_GROUP,
    LINK_END_CONTIGS,
    LINK_END_GENOMES,
    LINK_ROUND_PREFIX,
    LINK_TABLE_COLUMNS,
    LINK_UNRESOLVED,
    LINKS_GROUP,
    MetaCoolerFormatError,
    _check_link_set,
    _check_link_set_structure,
    _decode_table_group,
    _is_link_end,
    changed_ends,
    cluster_rounds,
    implied_link_depends,
    is_metacooler,
    link_end_digest,
    link_end_names,
    link_end_round,
    link_end_size,
    link_end_words,
    link_set_attributes,
    round_clusters,
    validate,
)
from metacooler.uri import parse_uri

if TYPE_CHECKING:
    from metacooler.api import MetaCooler

logger = logging.getLogger("metacooler")

#: Where :func:`write_links` builds the new set before moving it into
#: ``/links``.
_SCRATCH = ".links-scratch"

#: How to find the links of a set again, as the warnings say.
_REFIND = "Find them again with the tool that wrote them"


@dataclass(frozen=True)
class _Set:
    """A link set in memory, by row ids, as it is stored."""

    name: str
    ends: tuple[str, str]
    directed: bool
    parameters: dict
    depends_on: list[str]
    digests: dict[str, str]
    #: ``table/source`` and ``table/target``: rows of the two ends.
    source: np.ndarray
    target: np.ndarray
    #: The tool's own columns, in order, one row per link.
    columns: pd.DataFrame
    #: ``unresolved``: the units of the source end (of the one end of an
    #: undirected set) whose links an edit dropped, ascending; none for a
    #: whole set.
    unresolved: np.ndarray = field(default_factory=lambda: np.zeros(0, np.int64))


def _write_set(group: h5py.Group, stored: _Set) -> None:
    """Write *stored* into the empty *group* (see docs/format.md#links)."""
    text = h5py.string_dtype()
    group.attrs["ends"] = np.array(stored.ends, dtype=text)
    group.attrs["directed"] = np.bool_(stored.directed)
    group.attrs["depends_on"] = np.array(stored.depends_on, dtype=text)
    group.attrs["parameters"] = json.dumps(stored.parameters, sort_keys=True)
    group.attrs["digests"] = json.dumps(stored.digests, sort_keys=True)
    table = group.create_group("table", track_order=True)
    write_column(table, "source", stored.source, np.int32)
    write_column(table, "target", stored.target, np.int32)
    for column in stored.columns.columns:
        write_column(table, str(column), _stored_values(stored.columns[column]))
    if len(stored.unresolved):
        write_column(group, LINK_UNRESOLVED, stored.unresolved, np.int32)


def _stored_values(values: pd.Series) -> np.ndarray:
    """A column of a links table as HDF5 stores it: a nullable boolean,
    integer or float column as its NumPy type (missing floats as ``NaN``),
    not as objects, which would be stored as text."""
    dtype = values.dtype
    numpy_dtype = getattr(dtype, "numpy_dtype", None)
    if isinstance(dtype, pd.api.extensions.ExtensionDtype) and numpy_dtype is not None:
        if dtype.kind == "f":
            return values.to_numpy(dtype=numpy_dtype, na_value=np.nan)
        if dtype.kind in "biu":
            return values.to_numpy(dtype=numpy_dtype)
    return values.to_numpy()


def _read_set(group: h5py.Group) -> _Set:
    """Read a stored link set, by row ids."""
    attributes = link_set_attributes(group)
    table = _decode_table_group(group["table"])
    return _Set(
        name=group.name.rsplit("/", 1)[-1],
        ends=attributes.ends,
        directed=attributes.directed,
        parameters=attributes.parameters,
        depends_on=attributes.depends_on,
        digests=attributes.digests,
        source=table["source"].to_numpy(np.int64),
        target=table["target"].to_numpy(np.int64),
        columns=table.drop(columns=list(LINK_TABLE_COLUMNS)),
        unresolved=(
            np.asarray(group[LINK_UNRESOLVED][()]).astype(np.int64)
            if LINK_UNRESOLVED in group
            else np.zeros(0, np.int64)
        ),
    )


def _read_group(group: h5py.Group) -> list[_Set]:
    """Read every set of a stored ``/links`` group."""
    return [_read_set(group[name]) for name in group]


def _write_group(group: h5py.Group, sets: Sequence[_Set]) -> None:
    """Write *sets* into the empty ``/links`` *group*, one subgroup each."""
    for stored in sets:
        _write_set(group.create_group(stored.name), stored)


def _map_group(uri: str | Path) -> tuple[Path, str]:
    """The file and the HDF5 group of the map *uri* addresses."""
    path, group = parse_uri(str(uri))
    return Path(path), group.strip("/")


def _round_names(grp: h5py.Group) -> list[str]:
    """The names of the clustering rounds of a map (none without
    ``/clusters``)."""
    clusters = grp.get(CLUSTERS_GROUP)
    if not isinstance(clusters, h5py.Group):
        return []
    return [entry["name"] for entry in cluster_rounds(clusters)]


def _check_name(name: object) -> str:
    """The name of a link set, checked: a name of an HDF5 group of its own."""
    if (
        not isinstance(name, str)
        or not name
        or not name.isascii()
        or "/" in name
        or name.startswith(".")
    ):
        raise ValueError(
            "A link set's name must be non-empty ASCII, without '/', and not "
            f"start with '.': got {name!r}."
        )
    return name


def _check_ends(ends: Sequence[str], directed: bool, rounds: Sequence[str]) -> tuple:
    """The ends of a link set, checked against the map's rounds.

    Raises:
        ValueError: If there are not two ends, an end is none of ``genomes``,
            ``contigs`` and ``clusters/<round>`` naming a round of the map, or
            an undirected set has two different ends.
    """
    if isinstance(ends, str) or len(ends) != 2:
        raise ValueError(
            "ends are two: what the sources of the links are, and what their "
            f"targets are; got {ends!r}."
        )
    ends = (str(ends[0]), str(ends[1]))
    for end in ends:
        if not _is_link_end(end):
            raise ValueError(
                "Each end of a link set is 'genomes', 'contigs' or "
                f"'clusters/<round>': got {end!r}."
            )
        round = link_end_round(end)
        if round is not None and round not in rounds:
            raise ValueError(
                f"The map has no clustering round {round!r}; its rounds: "
                f"{', '.join(rounds) or 'none'}."
            )
    if not directed and ends[0] != ends[1]:
        raise ValueError(
            "An undirected link set joins units of one kind: its two ends must "
            f"be the same, got {ends[0]!r} and {ends[1]!r}."
        )
    return ends


def _check_depends(
    depends_on: str | Iterable[str],
    contig_columns: Iterable[str],
    weights: Iterable[str],
    rounds: Iterable[str],
) -> list[str]:
    """The ``depends_on`` entries of a link set about to be stored, checked.

    An entry is ``pixels``, ``genome_id``, ``contigs/<column>`` naming a
    column of ``/contigs``, ``bins/<weight>`` naming a weight column of
    ``/bins``, or ``clusters/<round>`` naming a clustering round: a typo would
    leave a set no edit can make stale.

    Raises:
        ValueError: If an entry is none of these.
    """
    if isinstance(depends_on, str):
        depends_on = [depends_on]
    entries = list(dict.fromkeys(str(entry) for entry in depends_on))
    named = (
        (CONTIG_COLUMN_PREFIX, {c for c in contig_columns if c != "genome_id"}),
        (WEIGHT_PREFIX, set(weights)),
        (LINK_ROUND_PREFIX, set(rounds)),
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
            "'contigs/<column>' naming a /contigs column, 'bins/<weight>' "
            "naming a weight column or 'clusters/<round>' naming a clustering "
            f"round; got {', '.join(repr(b) for b in bad)}."
        )
    return entries


def _sorted_links(
    source: np.ndarray, target: np.ndarray, directed: bool, width: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The links in stored order: an undirected link from its lower end, then
    sorted by ``(source, target)``.

    Args:
        source: The source row of each link.
        target: The target row of each link.
        directed: Whether the links are directed.
        width: Rows of the target end.

    Returns:
        ``(source, target, order)``: the rows, sorted, and the position of
        each stored link among those given.
    """
    if not directed:
        low = np.minimum(source, target)
        target = np.maximum(source, target)
        source = low
    key = source * max(width, 1) + target
    order = np.argsort(key, kind="stable")
    return source[order], target[order], order


def _as_set(
    name: str,
    links: pd.DataFrame,
    ends: tuple[str, str],
    directed: bool,
    parameters: dict,
    depends_on: list[str],
    grp: h5py.Group,
) -> _Set:
    """*links*, by rows of the map *grp*, as :func:`_write_set` writes them.

    Raises:
        ValueError: If *links* has no ``source`` or ``target`` column, a
            value of either is missing or is not a unit of its end, a column
            of its own cannot be stored, or a link is given twice (in either
            direction, for an undirected set).
    """
    for column in LINK_TABLE_COLUMNS:
        if column not in links.columns:
            raise ValueError(
                "The links table needs a 'source' and a 'target' column: the "
                "names of the two units each link joins."
            )
    extra = [c for c in links.columns if c not in LINK_TABLE_COLUMNS]
    refuse_unstorable(links, extra)
    _refuse_missing(links, "links", LINK_TABLE_COLUMNS)
    frame = links.reset_index(drop=True)
    rows = []
    for column, end in zip(LINK_TABLE_COLUMNS, ends, strict=True):
        given = frame[column].astype(str).to_numpy()
        found = pd.Index(link_end_names(grp, end)).get_indexer(given)
        if np.any(found < 0):
            missing = sorted(set(given[found < 0]))
            raise ValueError(
                f"Links whose {column} is not one of {link_end_words(end)} of the "
                f"map: {_first(missing)}."
            )
        rows.append(found.astype(np.int64))
    source, target, order = _sorted_links(
        rows[0], rows[1], directed, link_end_size(grp, ends[1])
    )
    twice = np.flatnonzero((source[1:] == source[:-1]) & (target[1:] == target[:-1]))
    if twice.size:
        first = order[int(twice[0])]
        raise ValueError(
            f"{twice.size} link(s) given more than once"
            f"{'' if directed else ', in either direction'}, e.g. "
            f"{frame['source'].iloc[first]} - {frame['target'].iloc[first]}."
        )
    return _Set(
        name=name,
        ends=ends,
        directed=directed,
        parameters=parameters,
        depends_on=depends_on,
        digests={end: link_end_digest(grp, end) for end in dict.fromkeys(ends)},
        source=source,
        target=target,
        columns=frame[extra].iloc[order].reset_index(drop=True),
    )


def write_links(
    uri: str | Path,
    name: str,
    links: pd.DataFrame,
    *,
    ends: Sequence[str],
    directed: bool = True,
    parameters: Mapping[str, object] | None = None,
    depends_on: str | Sequence[str] = (),
    commands: Sequence[str] = (),
    source: MetaCooler | None = None,
) -> None:
    """Store a set of links between the units of a map, in place.

    The set *name* replaces the map's set of that name, if any; the map's
    other sets are left as they are. The map is checked in full first, under
    its lock, and the set is written to a staged copy of the map, checked,
    and the copy, validated in full, replaces the map (see
    :mod:`metacooler.io.staging`): a failure leaves the map as it was.

    Args:
        uri: A ``.metacool`` path, or an entry of an ``.mmetacool``
            (``file.mmetacool::entries/<name>``).
        name: The set's name: non-empty ASCII, without ``/``, not starting
            with ``.``.
        links: One row per link: ``source`` and ``target``, the names of the
            two units it joins, as the map names them (a genome, a contig, a
            cluster of the round), and any other column, stored as given (a
            signal, a share, a flag), in any order: they are stored sorted by
            ``(source, target)``.
        ends: What the sources and the targets are, each ``genomes``,
            ``contigs`` or ``clusters/<round>`` (the clusters of a clustering
            round of the map, ``/clusters``).
        directed: Whether a link goes from its source to its target. An
            undirected set links units of one kind, and stores each link once,
            from the lower of its two rows.
        parameters: How the links were found, stored as JSON (the set's
            ``parameters`` attribute); by convention ``tool`` (the command
            that finds them, which the warnings name) and ``version``.
        depends_on: What they were found from: ``pixels``, ``genome_id``
            (the contig-to-genome assignment), ``bins/<weight>`` for a
            weight the contacts were balanced with, ``contigs/<column>`` for
            each ``/contigs`` column read, ``clusters/<round>`` for each round
            read. What the ends are made of is added: ``genome_id`` for the
            genomes, ``clusters/<round>`` for a round. A writer that changes
            one drops the set.
        commands: Command lines to append to ``metadata["commands"]``.
        source: The map they were found from, as opened for it: refused
            (``MapChangedError``) if its file changed since.

    Raises:
        ValueError: If *name*, *ends* or a link is not what the description
            above says, or a ``depends_on`` entry names nothing the map holds.
    """
    from metacooler.api import MetaCooler
    from metacooler.io.staging import (
        check_source_depends,
        in_session,
        lock,
        staged_inplace,
    )
    from metacooler.io.weights import weight_columns

    _check_name(name)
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
            _hint_broken_links(uri, exc)
            raise
        with mc.open() as grp:
            rounds = _round_names(grp)
            checked_ends = _check_ends(ends, bool(directed), rounds)
            entries = _check_depends(
                depends_on, grp["contigs"].keys(), weight_columns(grp["bins"]), rounds
            )
            entries += [
                entry
                for entry in implied_link_depends(checked_ends)
                if entry not in entries
            ]
            built = _as_set(
                name,
                links,
                checked_ends,
                bool(directed),
                stored_parameters,
                entries,
                grp,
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
                node = grp.create_group(_SCRATCH).create_group(name)
                _write_set(node, built)
                # Checked before it replaces the map's set, with errors that
                # name it.
                _check_link_set_structure(node, name)
                _check_link_set(node, name, grp, {})
                links_group = grp.require_group(LINKS_GROUP)
                if name in links_group:
                    del links_group[name]
                grp.move(f"{_SCRATCH}/{name}", f"{LINKS_GROUP}/{name}")
            finally:
                # A failure leaves no scratch group in the map written.
                if _SCRATCH in grp:
                    del grp[_SCRATCH]
            if commands:
                metadata = read_metadata(grp)
                append_history(metadata, "commands", commands)
                write_metadata(grp, metadata)
    logger.info("Wrote %d link(s) of the set %r to %s", len(built.source), name, uri)


def drop_links(uri: str | Path, name: str | None = None) -> bool:
    """Remove a link set of a map, or all of them, in place.

    Through a staged copy of the map, under its lock (see
    :mod:`metacooler.io.staging`); a map without the set is not written.

    Args:
        uri: A ``.metacool`` path, or an ``.mmetacool`` entry URI.
        name: The set to remove; ``None`` for every set (the ``/links``
            group).

    Returns:
        Whether the map had it (with ``None``: any).

    Raises:
        KeyError: If *uri* is a ``.mmetacool`` collection or names no entry
            of one, as :class:`~metacooler.api.MetaCooler` raises.
        ValueError: If *uri* is not a ``.metacool`` map (a plain cooler).
    """
    from metacooler.api import MetaCooler
    from metacooler.io.staging import lock, staged_inplace

    path, key = _map_group(uri)
    with lock(path):
        # Resolves the URI without checking the map: drop_links is what
        # removes a set that keeps it from validating.
        mc = MetaCooler(uri, validate=False)
        if not is_metacooler(uri):
            raise ValueError(
                f"{uri} is not a .metacool map: its 'links' group, if any, is "
                "not metacooler's, and is left alone."
            )
        with mc.open() as grp:
            node = grp.get(LINKS_GROUP)
            if node is None or (
                name is not None
                and (not isinstance(node, h5py.Group) or name not in node)
            ):
                return False
        with (
            staged_inplace(uri, planned=mc, touches=()) as staged,
            h5py.File(staged, "r+") as f,
        ):
            grp = f[key] if key else f
            if name is None or set(grp[LINKS_GROUP]) == {name}:
                del grp[LINKS_GROUP]
            else:
                del grp[LINKS_GROUP][name]
    return True


def _broken_sets(grp: h5py.Group) -> list[str]:
    """The link sets of a map that fail the check, or ``["*"]`` when
    ``/links`` itself does (not a group). A set that no longer matches the
    map is not checked further, as :func:`metacooler.schema.validate` does
    not."""
    node = grp.get(LINKS_GROUP)
    if node is None:
        return []
    if not isinstance(node, h5py.Group):
        return ["*"]
    broken = []
    cache: dict[str, str] = {}
    for name in node:
        try:
            if not isinstance(node[name], h5py.Group):
                raise MetaCoolerFormatError(f"/links/{name} is not a group")
            _check_link_set_structure(node[name], name)
            digests = link_set_attributes(node[name]).digests
            if not changed_ends(grp, digests, cache):
                _check_link_set(node[name], name, grp, {})
        except MetaCoolerFormatError:
            broken.append(name)
    return broken


def _hint_broken_links(uri: str | Path, error: MetaCoolerFormatError) -> None:
    """Name ``drop_links`` when a link set of the map fails the check."""
    path, key = _map_group(uri)
    with h5py.File(path, "r") as f:
        grp = f[key] if key else f
        try:
            broken = _broken_sets(grp)
        except (KeyError, MetaCoolerFormatError, ValueError, OSError):
            # Without the tables the sets name, the error is the map's: no
            # hint.
            return
    if not broken:
        return
    remedy = (
        f"drop_links({str(uri)!r}) removes them"
        if broken == ["*"] or len(broken) > 1
        else f"drop_links({str(uri)!r}, {broken[0]!r}) removes it"
    )
    which = "group" if broken == ["*"] else f"set(s) {', '.join(broken)}"
    raise MetaCoolerFormatError(
        f"{error}. The /links {which} of {uri} fail(s) the check: {remedy}."
    ) from error


def stale_links(
    grp: h5py.Group,
    *,
    pixels: bool = False,
    assignment: bool = False,
    contig_columns: Iterable[str] = (),
    weights: Iterable[str] = (),
    rounds: Iterable[str] = (),
) -> dict[str, list[str]]:
    """What, of what each link set of a map depends on, an edit changes.

    Args:
        grp: The map's group.
        pixels: The edit changes the contacts.
        assignment: The edit changes the contig-to-genome assignment.
        contig_columns: ``/contigs`` columns the edit adds, replaces or drops.
        weights: Weight columns of ``/bins`` the edit replaces or drops.
        rounds: Clustering rounds the edit changes or drops.

    Returns:
        The sets the edit makes stale, each with the ``depends_on`` entries
        it changes; none for a map without link sets. A set whose attributes
        cannot be read is stale whatever the edit changes.
    """
    node = grp.get(LINKS_GROUP)
    changed = {
        *([DEPENDS_ON_PIXELS] if pixels else []),
        *([DEPENDS_ON_ASSIGNMENT] if assignment else []),
        *(f"{CONTIG_COLUMN_PREFIX}{c}" for c in contig_columns),
        *(f"{WEIGHT_PREFIX}{w}" for w in weights),
        *(f"{LINK_ROUND_PREFIX}{r}" for r in rounds),
    }
    if not isinstance(node, h5py.Group) or not changed:
        return {}
    stale = {}
    for name in node:
        try:
            needs = link_set_attributes(node[name]).depends_on
        except MetaCoolerFormatError:
            stale[name] = sorted(changed)
            continue
        hit = [entry for entry in needs if entry in changed]
        if hit:
            stale[name] = hit
    return stale


def _described(entries: Iterable[str]) -> str:
    """``depends_on`` entries, in words."""
    words = []
    for entry in entries:
        round = link_end_round(entry)
        if round is not None:
            words.append(f"the clustering round {round!r}")
        else:
            words.append(_described_entries([entry]))
    return ", ".join(words)


def _tool_of(parameters: Mapping[str, object] | None) -> str:
    """The tool that wrote a link set, as its parameters name it, for a
    warning: `` (TOOL)`` or nothing."""
    tool = (parameters or {}).get("tool")
    return f" ({tool})" if isinstance(tool, str) and tool else ""


def warn_dropped_links(
    name: str, entries: Iterable[str], parameters: Mapping[str, object] | None
) -> None:
    """Say that the link set *name* was dropped, found from *entries*
    (``depends_on`` entries), which an edit changed."""
    logger.warning(
        "Dropped the link set %r: it was found from %s, which this edit changed. %s%s.",
        name,
        _described(entries),
        _REFIND,
        _tool_of(parameters),
    )


def _parameters_of(node: h5py.Group) -> dict | None:
    """The parameters of a stored link set, or ``None`` if unreadable."""
    try:
        return link_set_attributes(node).parameters
    except MetaCoolerFormatError:
        return None


def drop_stale_links(
    grp: h5py.Group,
    *,
    pixels: bool = False,
    assignment: bool = False,
    contig_columns: Iterable[str] = (),
    weights: Iterable[str] = (),
    rounds: Iterable[str] = (),
) -> list[str]:
    """Delete the link sets of a map that an edit makes stale, and say so.

    Args:
        grp: The map's group, open for writing.
        pixels: The edit changes the contacts.
        assignment: The edit changes the contig-to-genome assignment.
        contig_columns: ``/contigs`` columns the edit adds, replaces or drops.
        weights: Weight columns of ``/bins`` the edit replaces or drops.
        rounds: Clustering rounds the edit changes or drops.

    Returns:
        The names of the sets deleted; ``/links`` goes with its last set.
    """
    stale = stale_links(
        grp,
        pixels=pixels,
        assignment=assignment,
        contig_columns=contig_columns,
        weights=weights,
        rounds=rounds,
    )
    if not stale:
        return []
    node = grp[LINKS_GROUP]
    for name, entries in stale.items():
        parameters = _parameters_of(node[name])
        del node[name]
        warn_dropped_links(name, entries, parameters)
    if not len(node):
        del grp[LINKS_GROUP]
    return list(stale)


def warn_links_not_carried(
    uri: str | Path, output: str | Path, names: Sequence[str], why: str
) -> None:
    """Say that the link sets *names* of *uri* are not in *output*, and why."""
    if names:
        logger.warning(
            "The link set(s) %s of %s are not carried to %s: %s. %s.",
            ", ".join(map(repr, names)),
            uri,
            output,
            why,
            _REFIND,
        )


def _renumbered(
    stored: _Set,
    maps: Mapping[str, np.ndarray],
    target: h5py.Group,
) -> _Set | None:
    """*stored* with the units of its ends moved to their rows in the map
    *target* (by *maps*, from end to the new row of each old one: an end
    without a map keeps its rows), sorted again, and its digests those of
    *target*; ``None`` if a unit of a link has no new row, or an end without
    a map is not what it was (its digest is not *target*'s)."""
    digests = {end: link_end_digest(target, end) for end in stored.digests}
    if any(end not in maps and digests[end] != stored.digests[end] for end in digests):
        return None
    rows = []
    for values, end in zip((stored.source, stored.target), stored.ends, strict=True):
        move = maps.get(end)
        if move is None:
            rows.append(values)
            continue
        moved = np.asarray(move, dtype=np.int64)[values]
        if np.any(moved < 0):
            return None
        rows.append(moved)
    source, target_rows, order = _sorted_links(
        rows[0], rows[1], stored.directed, link_end_size(target, stored.ends[1])
    )
    # The units the set says nothing of, at their new rows: one the map
    # written does not have is gone, and so is what the set did not say.
    unresolved = stored.unresolved
    move = maps.get(stored.ends[0])
    if move is not None and len(unresolved):
        moved = np.asarray(move, dtype=np.int64)[unresolved]
        unresolved = np.unique(moved[moved >= 0])
    return _Set(
        name=stored.name,
        ends=stored.ends,
        directed=stored.directed,
        parameters=stored.parameters,
        depends_on=stored.depends_on,
        digests=digests,
        source=source,
        target=target_rows,
        columns=stored.columns.iloc[order].reset_index(drop=True),
        unresolved=unresolved,
    )


@dataclass(frozen=True)
class Reassignment:
    """What a reassignment changed, as :func:`carry_links` needs it to keep
    the links of a set found from the assignment that still hold.

    A genome *changed* when its contigs did: one that kept them, renamed or
    not, did not. A unit of a link set is *touched* when it holds a contig of
    a genome that changed; a source of a set found from the contacts (either
    unit, of an undirected set), also when it holds a contig in contact with
    one, or with a member of a cluster of the set that holds one
    (:attr:`near`).

    Attributes:
        genome_map: The new row of each source genome that kept its contigs;
            ``-1`` for one that changed, or is gone.
        n_genomes: The new map's genomes: those that are no row of
            *genome_map* are new, or changed.
        old_genome: The source genome of each source contig, by row.
        near: Per source contig: touched, for a set found from the contacts
            (:func:`touched_contigs`, :func:`contigs_in_contact`); ``None``
            when not measured, which drops such a set.
    """

    genome_map: np.ndarray
    n_genomes: int
    old_genome: np.ndarray
    near: np.ndarray | None = None

    @property
    def changed(self) -> np.ndarray:
        """Per source contig: in a genome that changed."""
        return np.asarray(self.genome_map, dtype=np.int64)[self.old_genome] < 0

    @property
    def new_genomes(self) -> np.ndarray:
        """The rows of the new map's genomes that are no source genome's
        (new, or changed)."""
        image = np.zeros(self.n_genomes, dtype=bool)
        held = np.asarray(self.genome_map, dtype=np.int64)
        image[held[held >= 0]] = True
        return np.flatnonzero(~image)


def held_genomes(
    old_genome: np.ndarray,
    new_genome: np.ndarray,
    n_old: int,
    n_new: int,
    unbinned: tuple[int, int] = (-1, -1),
) -> np.ndarray:
    """The new row of each genome that kept its contigs, after a
    reassignment; ``-1`` for one whose contigs changed, or that is gone.
    ``__unbinned__`` is no genome: it keeps its contigs as ``__unbinned__``
    only, and no genome keeps them as it -- the unbinned contigs made a
    genome, or a genome went to ``__unbinned__``, whole.

    Args:
        old_genome: The source genome of each contig, by row.
        new_genome: The new genome of each contig, by row, in the same order.
        n_old: The source map's genomes.
        n_new: The new map's genomes.
        unbinned: The row of ``__unbinned__`` in the source map and in the new
            one; ``-1`` where it has none.
    """
    old_genome = np.asarray(old_genome, dtype=np.int64)
    new_genome = np.asarray(new_genome, dtype=np.int64)
    lowest = np.full(n_old, n_new, dtype=np.int64)
    highest = np.full(n_old, -1, dtype=np.int64)
    np.minimum.at(lowest, old_genome, new_genome)
    np.maximum.at(highest, old_genome, new_genome)
    old_sizes = np.bincount(old_genome, minlength=n_old)
    new_sizes = np.bincount(new_genome, minlength=n_new)
    # All of a genome's contigs in one new genome, which holds no other.
    held = (lowest == highest) & (old_sizes > 0)
    held[held] &= new_sizes[lowest[held]] == old_sizes[held]
    held &= (np.arange(n_old) == unbinned[0]) == (lowest == unbinned[1])
    return np.where(held, lowest, -1)


def contact_sets(grp: h5py.Group) -> list[str]:
    """The link sets of a map found from its contacts and its assignment
    that hold a link: a reassignment that changes a genome keeps their links
    as far as the contacts of its contigs allow (see :func:`carry_links`)."""
    node = grp.get(LINKS_GROUP)
    if not isinstance(node, h5py.Group):
        return []
    found = []
    for name in node:
        # Read by a map that opened, which checks their attributes.
        needs = link_set_attributes(node[name]).depends_on
        if (
            DEPENDS_ON_PIXELS in needs
            and DEPENDS_ON_ASSIGNMENT in needs
            and len(node[name]["table"]["source"])
        ):
            found.append(name)
    return found


def touched_contigs(
    grp: h5py.Group, names: Iterable[str], changed: np.ndarray
) -> np.ndarray:
    """The contigs whose contacts may count otherwise in the link sets
    *names* of a map after a reassignment: those of the genomes that changed
    (*changed*, a mask over the contigs), and the members of each cluster of
    an end of one of the sets that holds one."""
    out = np.asarray(changed, dtype=bool).copy()
    node = grp[LINKS_GROUP]
    for name in names:
        for end in link_set_attributes(node[name]).ends:
            round = link_end_round(end)
            if round is None:
                continue
            clusters, cluster, contig = round_clusters(grp, round)
            hit = np.zeros(len(clusters), dtype=bool)
            hit[cluster[changed[contig]]] = True
            out[contig[hit[cluster]]] = True
    return out


def contigs_in_contact(grp: h5py.Group, of: np.ndarray, chunksize: int) -> np.ndarray:
    """The contigs of a map in *of* (a mask over its contigs), and those in
    contact with one of them: one pass over the pixels, *chunksize* at a
    time."""
    marked_contigs = np.asarray(of, dtype=bool)
    near = marked_contigs.copy()
    if not near.any():
        return near
    chrom_offset = np.asarray(grp["indexes"]["chrom_offset"][()]).astype(np.int64)
    contig_of_bin = np.repeat(
        np.arange(len(near), dtype=np.int64), np.diff(chrom_offset)
    )
    marked = marked_contigs[contig_of_bin]
    first, second = grp["pixels"]["bin1_id"], grp["pixels"]["bin2_id"]
    for lo in range(0, len(first), max(int(chunksize), 1)):
        bin1 = np.asarray(first[lo : lo + chunksize]).astype(np.int64)
        bin2 = np.asarray(second[lo : lo + chunksize]).astype(np.int64)
        near[contig_of_bin[bin2[marked[bin1]]]] = True
        near[contig_of_bin[bin1[marked[bin2]]]] = True
    return near


def _touched_units(
    grp: h5py.Group, end: str, change: Reassignment, contacts: bool
) -> np.ndarray:
    """Which units of an end of a link set of the source map *grp* a
    reassignment touches (see :class:`Reassignment`), by source row."""
    of = change.near if contacts else change.changed
    assert of is not None  # measured for a set found from the contacts
    if end == LINK_END_GENOMES:
        n_old = len(change.genome_map)
        out = np.asarray(change.genome_map, dtype=np.int64) < 0
        holding = np.bincount(change.old_genome[of], minlength=n_old)[:n_old] > 0
        return out | holding
    if end == LINK_END_CONTIGS:
        return of.copy()
    round = link_end_round(end)
    assert round is not None  # a checked end
    clusters, cluster, contig = round_clusters(grp, round)
    out = np.zeros(len(clusters), dtype=bool)
    out[cluster[of[contig]]] = True
    return out


def _held_links(grp: h5py.Group, stored: _Set, change: Reassignment) -> _Set | None:
    """The links of *stored*, a set found from the assignment of the source
    map *grp*, that a reassignment leaves true, and the units it then says
    nothing of, by source rows (see :func:`carry_links`); ``None`` when it
    leaves none, said."""
    contacts = DEPENDS_ON_PIXELS in stored.depends_on
    if contacts and change.near is None:
        warn_dropped_links(stored.name, [DEPENDS_ON_ASSIGNMENT], stored.parameters)
        return None
    # A link of a directed set says something of its source's contacts, not
    # of its target's: a target is touched by its own contigs only. The one
    # end of an undirected set is a source and a target both.
    of_sources = _touched_units(grp, stored.ends[0], change, contacts)
    of_targets = (
        _touched_units(grp, stored.ends[1], change, False)
        if stored.directed
        else of_sources
    )
    if not contacts and of_targets.any():
        # A unit it did not touch may now be linked to one it touched, or
        # no longer: without the contacts, nothing bounds which.
        warn_dropped_links(stored.name, [DEPENDS_ON_ASSIGNMENT], stored.parameters)
        return None
    lost = of_sources[stored.source] | of_targets[stored.target]
    unresolved = of_sources.copy()
    unresolved[stored.source[lost]] = True
    if not stored.directed:
        unresolved[stored.target[lost]] = True
    unresolved[stored.unresolved] = True
    if lost.all():
        warn_dropped_links(stored.name, [DEPENDS_ON_ASSIGNMENT], stored.parameters)
        return None
    kept = ~lost
    return _Set(
        name=stored.name,
        ends=stored.ends,
        directed=stored.directed,
        parameters=stored.parameters,
        depends_on=stored.depends_on,
        digests=stored.digests,
        source=stored.source[kept],
        target=stored.target[kept],
        columns=stored.columns[kept].reset_index(drop=True),
        unresolved=np.flatnonzero(unresolved),
    )


def _warn_held(held: _Set, before: _Set, target: h5py.Group, contacts: bool) -> None:
    """Say what a reassignment kept of the set *before*, now *held* in the
    map *target*: some of its links, or all of them and fewer units it says
    something of."""
    if len(held.source) == len(before.source) and len(held.unresolved) <= len(
        before.unresolved
    ):
        return
    end = held.ends[0]
    names = link_end_names(target, end)[held.unresolved]
    logger.warning(
        "Kept %d of the %d link(s) of the set %r, which still hold: the others "
        "join units whose contigs changed genome%s. It now says nothing of "
        "%d of %s: %s (MetaCooler.link_sets[%r]['unresolved']). %s%s.",
        len(held.source),
        len(before.source),
        held.name,
        ", or in contact with them" if contacts else "",
        len(names),
        link_end_words(end),
        _first([str(name) for name in names]),
        held.name,
        _REFIND,
        _tool_of(held.parameters),
    )


def carry_links(
    source: h5py.Group,
    target: h5py.Group,
    *,
    genome_map: np.ndarray | None = None,
    contig_map: np.ndarray | None = None,
    cluster_maps: Mapping[str, np.ndarray] | None = None,
    pixels: bool = False,
    assignment: bool = False,
    contig_columns: Iterable[str] = (),
    weights: Iterable[str] = (),
    rounds: Iterable[str] = (),
    change: Reassignment | None = None,
) -> list[str]:
    """Carry a map's link sets into a map made from it, or renumber them in
    place.

    A set that the writer makes stale -- it changes what the set depends on
    (*pixels*, *assignment*, ...: as :func:`stale_links` takes them) -- is
    dropped, and so is one that links a unit the new map does not have, or,
    carried to a new map, one that no longer matches the source
    (:mod:`metacooler.io.unmatched`; a writer that renumbers a map in place
    drops those first); each with a warning. Every other set is carried, its
    units moved to their new rows, and its digests those of the new map. The
    new map's genomes, contigs and clusters must be written already.

    A reassignment (*change*) keeps the links of a set found from the
    assignment that still hold. A link says something of its two units --
    the contigs each holds, the genomes those are in -- and, for a set found
    from the contacts, of its source's contacts (a share of them, say): it
    holds when the reassignment touches neither unit (see
    :class:`Reassignment`), nor, for a set found from the contacts, its
    source (either unit, of an undirected set). The set then says nothing of
    the units of its source end the reassignment touched, nor of those that
    lost a link -- new genomes included --, which it records as
    ``unresolved``, with a warning. A set not found from the contacts, whose
    targets it touched, is dropped: a source may now be linked to one of
    them, or no longer, and nothing bounds which; so is a set left without a
    link.

    Args:
        source: The source map's group (the file root for a ``.metacool``).
        target: The new map's group, which must not hold ``/links``; or
            *source* itself, to renumber its sets in place.
        genome_map: The new row of each source genome, ``-1`` for none.
        contig_map: The new row of each source contig, ``-1`` for none.
        cluster_maps: For a round, the new number of each of its source
            clusters within the round, ``-1`` for none.
        pixels: The writer changes the contacts.
        assignment: The writer changes the contig-to-genome assignment.
        contig_columns: ``/contigs`` columns the writer changes.
        weights: Weight columns the writer changes, or does not carry.
        rounds: Clustering rounds the writer changes, or does not carry.
        change: The reassignment the writer makes (instead of *assignment*
            and *genome_map*), which keeps the links that still hold.

    Returns:
        The names of the sets carried.

    Raises:
        MetaCoolerFormatError: If a set of the source cannot be read.
    """
    node = source.get(LINKS_GROUP)
    if not isinstance(node, h5py.Group):
        return []
    stale = stale_links(
        source,
        pixels=pixels,
        assignment=assignment,
        contig_columns=contig_columns,
        weights=weights,
        rounds=rounds,
    )
    maps: dict[str, np.ndarray] = {
        f"{LINK_ROUND_PREFIX}{round}": move
        for round, move in (cluster_maps or {}).items()
    }
    if genome_map is not None:
        maps[LINK_END_GENOMES] = genome_map
    if change is not None:
        maps[LINK_END_GENOMES] = change.genome_map
    if contig_map is not None:
        maps[LINK_END_CONTIGS] = contig_map
    kept = []
    cache: dict[str, str] = {}
    for name in node:
        if name in stale:
            warn_dropped_links(name, stale[name], _parameters_of(node[name]))
            continue
        stored = _read_set(node[name])
        if source != target and dropped_unmatched(
            source, f"{LINKS_GROUP}/{name}", stored.digests, cache
        ):
            continue
        before = stored
        reassigned = change is not None and DEPENDS_ON_ASSIGNMENT in stored.depends_on
        if reassigned:
            assert change is not None  # for the type checker
            held = _held_links(source, stored, change)
            if held is None:
                continue
            stored = held
        renumbered = _renumbered(stored, maps, target)
        if renumbered is None:
            logger.warning(
                "Dropped the link set %r: the map written does not have the "
                "units it links. %s%s.",
                name,
                _REFIND,
                _tool_of(stored.parameters),
            )
            continue
        if reassigned:
            assert change is not None  # for the type checker
            if renumbered.ends[0] == LINK_END_GENOMES:
                # The new genomes, and those that changed: the set says
                # nothing of them.
                renumbered = replace(
                    renumbered,
                    unresolved=np.union1d(renumbered.unresolved, change.new_genomes),
                )
            _warn_held(
                renumbered, before, target, DEPENDS_ON_PIXELS in before.depends_on
            )
        kept.append(renumbered)
    if source == target:
        del source[LINKS_GROUP]
    if kept:
        _write_group(target.create_group(LINKS_GROUP), kept)
    return [stored.name for stored in kept]


def links_digest(grp: h5py.Group, names: Iterable[str]) -> str:
    """A digest of the link sets *names* of a map, of their values, to compare
    two maps' (``merge``)."""
    import hashlib

    digest = hashlib.sha256()
    node = grp.get(LINKS_GROUP)
    for name in sorted(names):
        stored = _read_set(node[name])
        attributes = {
            "name": stored.name,
            "ends": list(stored.ends),
            "directed": stored.directed,
            "parameters": stored.parameters,
            "depends_on": stored.depends_on,
            "digests": stored.digests,
        }
        digest.update(json.dumps(attributes, sort_keys=True).encode())
        for ids in (stored.source, stored.target):
            digest.update(np.asarray(ids, dtype=np.int64).tobytes())
        if len(stored.unresolved):
            unresolved = np.asarray(stored.unresolved, dtype=np.int64).tobytes()
            digest.update(b"unresolved:" + unresolved)
        for column in stored.columns.columns:
            values = json.dumps(stored.columns[column].tolist(), default=str)
            digest.update(f"{column}:{values}".encode())
    return digest.hexdigest()


def contact_free_sets(grp: h5py.Group, weights: Iterable[str]) -> list[str]:
    """The link sets of a map found from neither its contacts nor one of
    *weights*: those a map that sums other contacts may keep (``merge``)."""
    node = grp.get(LINKS_GROUP)
    if not isinstance(node, h5py.Group):
        return []
    stale = stale_links(grp, pixels=True, weights=weights)
    return [name for name in node if name not in stale]


def linked_rounds(grp: h5py.Group) -> list[str]:
    """The clustering rounds the link sets of a map depend on (by their ends
    or their ``depends_on``)."""
    node = grp.get(LINKS_GROUP)
    if not isinstance(node, h5py.Group):
        return []
    rounds: dict[str, None] = {}
    for name in node:
        try:
            needs = link_set_attributes(node[name]).depends_on
        except MetaCoolerFormatError:
            continue
        for entry in needs:
            round = link_end_round(entry)
            if round is not None:
                rounds[round] = None
    return list(rounds)


def follow_clusters(
    grp: h5py.Group,
    before: Mapping[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
    held: Sequence[str],
) -> None:
    """Keep, renumber or drop the link sets of a map whose ``/clusters`` was
    just replaced, in place.

    A round the sets depend on is the same when the new ``/clusters`` holds
    it with the same clusters, by name, each with the same contigs: the sets
    are kept, the clusters renumbered if they moved within the round.
    Otherwise the sets that depend on the round are dropped, with a warning.

    Args:
        grp: The map's group, open for writing, its new ``/clusters`` written.
        before: Each round the sets depend on, as :func:`round_clusters` read
            it from the old ``/clusters``.
        held: The names of the old ``/clusters``' rounds.
    """
    now = _round_names(grp)
    changed, maps = [], {}
    for round, (names, cluster, contig) in before.items():
        if round not in held or round not in now:
            changed.append(round)
            continue
        new_names, new_cluster, new_contig = round_clusters(grp, round)
        move = pd.Index(new_names).get_indexer(names)
        if len(new_names) != len(names) or np.any(move < 0):
            changed.append(round)
            continue
        moved = move[cluster]
        old = np.lexsort((contig, moved))
        new = np.lexsort((new_contig, new_cluster))
        if not (
            np.array_equal(moved[old], new_cluster[new])
            and np.array_equal(contig[old], new_contig[new])
        ):
            changed.append(round)
        elif not np.array_equal(move, np.arange(len(move))):
            maps[round] = move
    if changed or maps:
        carry_links(grp, grp, cluster_maps=maps, rounds=changed)


#: Default ``links add --columns``: the columns of a links table that name the
#: source and the target of each link, as ``dump -t links`` writes them.
LINKS_FORMAT_DEFAULT = "source,target"


def read_links_table(
    path: str | Path, fmt: str = LINKS_FORMAT_DEFAULT, name: str | None = None
) -> pd.DataFrame:
    """A table of links, as :func:`write_links` takes it: its source and
    target columns (*fmt*, ``SOURCE,TARGET[,noheader]``, each a 1-based
    position or a header name) renamed ``source`` and ``target``, every other
    column kept. A table ``dump -t links`` wrote names the set of each link
    (``set``): of one set, it is read whole; of several, the links of the set
    *name*.

    Raises:
        ValueError: If the table is not what the description above says.
    """
    from metacooler.io.clusters import _keyed_table
    from metacooler.io.create import _coerce_numeric_columns

    table = _keyed_table(
        path, fmt, keys=("source", "target"), option="--columns", kind="Links table"
    )
    if "set" in table.columns:
        sets = table["set"].astype(str)
        names = list(dict.fromkeys(sets))
        if len(names) > 1:
            if name not in names:
                raise ValueError(
                    f"The links table {path} holds the links of {len(names)} sets "
                    f"({_first(names)}), none called {name!r}: give those of one."
                )
            table = table[(sets == name).to_numpy()]
        table = table.drop(columns="set").reset_index(drop=True)
    # Typed as every user table is: a column of numbers is stored as one.
    _coerce_numeric_columns(
        table, [c for c in table.columns if c not in LINK_TABLE_COLUMNS]
    )
    return table
