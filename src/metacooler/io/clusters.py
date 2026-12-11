"""The ``/clusters`` group: the clustering rounds that led to a map's genomes.

A tool that groups contigs into genomes writes the rounds of its latest run
here (:func:`write_clusters`): metaTOR's overlapping, recursive and final
clusters, say. Next to them, the curation rounds
(:data:`~metacooler.schema.CURATION_KEY`): one per ``reassign``, which records
the genomes it made (:func:`record_genomes`), and those added from a table;
the tool's next run keeps them. ``/genomes`` and ``/contigs/genome_id`` keep
the current assignment; which round it is, if one is, is computed on read
(:func:`genome_round`). :class:`metacooler.MetaCooler` reads the rounds back
(``cluster_rounds``, ``clusters``, ``cluster_members``, ``genome_round``), and
the writers that make a map from a map carry them (:func:`copy_clusters`). See
``docs/format.md#clusters`` for the layout.
"""

from __future__ import annotations

import json
import logging
import re
from collections import Counter
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from dataclasses import replace as with_fields
from pathlib import Path
from typing import TYPE_CHECKING

import h5py
import numpy as np
import pandas as pd

from metacooler.io._utils import write_column
from metacooler.io.unmatched import drop_unmatched, dropped_unmatched
from metacooler.schema import (
    CLUSTER_DIGESTS,
    CLUSTER_RESERVED_COLUMNS,
    CLUSTER_TABLE_COLUMNS,
    CLUSTERS_GROUP,
    LINKS_GROUP,
    MetaCoolerFormatError,
    _check_clusters,
    _check_clusters_structure,
    _decode_table_group,
    _stored_names,
    changed_ends,
    cluster_rounds,
    is_curation,
    is_metacooler,
    map_digests,
    recorded_digests,
    round_clusters,
    validate,
)
from metacooler.uri import parse_uri

if TYPE_CHECKING:
    from metacooler.api import MetaCooler

logger = logging.getLogger("metacooler")

#: Where :func:`write_clusters` builds the new group before swapping it in.
_SCRATCH = ".clusters-scratch"


@dataclass(frozen=True)
class _Clusters:
    """A ``/clusters`` group in memory, by row ids, as it is stored."""

    rounds: list[dict]
    #: ``table/``: ``round``, ``name``, ``parent``, ``n_contigs``, ``length``,
    #: then the tool's own columns.
    table: pd.DataFrame
    cluster_id: np.ndarray
    contig_id: np.ndarray
    #: Rows of the map's ``/contigs``, which ``contig_offset`` spans.
    n_contigs: int
    #: The digest of the contigs whose rows ``contig_id`` names
    #: (:func:`~metacooler.schema.map_digests`); none in a group that
    #: metacooler 0.6 or earlier wrote.
    digests: dict[str, str] = field(default_factory=dict)


def _rounds(rounds: Sequence[str | Mapping[str, object]]) -> list[dict]:
    """The rounds as stored: one dict per round, each with a ``name``."""
    out = []
    for item in rounds:
        if not isinstance(item, (str, Mapping)):
            raise ValueError(
                "Every round is a name, or a mapping with a name and what its "
                f"tool stores with it: got {item!r}."
            )
        entry = {"name": item} if isinstance(item, str) else dict(item)
        name = entry.get("name")
        if not isinstance(name, str) or not name:
            raise ValueError(
                f"Every round needs a name, a non-empty string: got {item!r}."
            )
        if not name.isascii():
            raise ValueError(f"Round names must be ASCII: {name!r}.")
        out.append(entry)
    names = [str(entry["name"]) for entry in out]
    repeated = sorted({name for name in names if names.count(name) > 1})
    if repeated:
        raise ValueError(f"Round names must be unique: {', '.join(repeated)}.")
    try:
        json.dumps(out)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"The rounds must be JSON-serialisable: {exc}") from exc
    return out


def _first(values: Sequence[object], n: int = 5) -> str:
    """The first *n* of *values*, for an error message."""
    shown = ", ".join(str(value) for value in list(values)[:n])
    return shown + (", ..." if len(values) > n else "")


def _build(
    rounds: Sequence[str | Mapping[str, object]],
    clusters: pd.DataFrame,
    members: pd.DataFrame,
    contig_names: np.ndarray,
    contig_lengths: np.ndarray,
) -> _Clusters:
    """Resolve the frames :func:`write_clusters` takes to the stored row ids."""
    stored_rounds = _rounds(rounds)
    round_index = {entry["name"]: i for i, entry in enumerate(stored_rounds)}

    for column in ("round", "name"):
        if column not in clusters.columns:
            raise ValueError(f"The clusters table needs a {column!r} column.")
    has_parent = {"parent", "parent_round"} & set(clusters.columns)
    if has_parent and has_parent != {"parent", "parent_round"}:
        raise ValueError(
            "A cluster's parent is given by two columns, 'parent_round' and "
            "'parent': the round and the name of the cluster it was split from."
        )
    reserved = {"n_contigs", "length", *CLUSTER_RESERVED_COLUMNS}
    extra = [
        c
        for c in clusters.columns
        if c not in {"round", "name", "parent", "parent_round"}
    ]
    if reserved & set(extra):
        raise ValueError(
            "These names are metacooler's in a clusters table, and cannot be "
            "given: n_contigs, length and genome are computed (from the "
            "members, and the map's genomes), and dump calls a cluster's name "
            f"cluster. Rename: {', '.join(sorted(reserved & set(extra)))}."
        )
    refuse_unstorable(clusters, extra)

    _refuse_missing(clusters, "clusters", ("round", "name"))
    frame = clusters.reset_index(drop=True)
    round_names = frame["round"].astype(str)
    unknown = sorted(set(round_names) - set(round_index))
    if unknown:
        raise ValueError(f"Clusters of undeclared rounds: {_first(unknown)}.")
    names = frame["name"].astype(str)
    if not all(name.isascii() and name for name in names):
        raise ValueError("Cluster names must be non-empty ASCII strings.")
    # Rows come round by round, in the order of the rounds; a round's clusters
    # keep the order they were given in.
    order = np.argsort(round_names.map(round_index).to_numpy(), kind="stable")
    frame = frame.iloc[order].reset_index(drop=True)
    round_names = round_names.iloc[order].reset_index(drop=True)
    names = names.iloc[order].reset_index(drop=True)
    keys = list(zip(round_names, names, strict=True))
    row = {key: i for i, key in enumerate(keys)}
    if len(row) != len(keys):
        repeated = sorted(k for k, n in Counter(keys).items() if n > 1)
        raise ValueError(
            "Cluster names must be unique within their round: "
            f"{_first([f'{r}/{n}' for r, n in repeated])}."
        )
    round_ids = round_names.map(round_index).to_numpy(np.int32)

    parents = np.full(len(frame), -1, dtype=np.int32)
    if has_parent:
        for i, (parent_round, parent) in enumerate(
            zip(frame["parent_round"], frame["parent"], strict=True)
        ):
            if _missing(parent_round) and _missing(parent):
                continue
            if _missing(parent_round) or _missing(parent):
                raise ValueError(
                    f"Cluster {keys[i][0]}/{keys[i][1]} gives a parent with "
                    "only one of 'parent_round' and 'parent': a parent needs "
                    "both, and a cluster without one neither."
                )
            key = (str(parent_round), str(parent))
            if key not in row:
                raise ValueError(
                    f"Cluster {keys[i][0]}/{keys[i][1]} names a parent that is not "
                    f"a cluster: {key[0]}/{key[1]}.{_numbers_hint(frame)}"
                )
            if round_index[key[0]] >= round_ids[i]:
                raise ValueError(
                    f"Cluster {keys[i][0]}/{keys[i][1]}: its parent, "
                    f"{key[0]}/{key[1]}, must be of an earlier round."
                )
            parents[i] = row[key]

    for column in ("round", "cluster", "contig"):
        if column not in members.columns:
            raise ValueError(f"The members table needs a {column!r} column.")
    _refuse_missing(members, "members", ("round", "cluster", "contig"))
    member_keys = list(
        zip(members["round"].astype(str), members["cluster"].astype(str), strict=True)
    )
    unknown_clusters = sorted({key for key in member_keys if key not in row})
    if unknown_clusters:
        raise ValueError(
            "Members of clusters that are not in the clusters table: "
            f"{_first([f'{r}/{n}' for r, n in unknown_clusters])}."
        )
    cluster_ids = np.fromiter(
        (row[key] for key in member_keys), dtype=np.int64, count=len(member_keys)
    )
    contig_index = pd.Index(contig_names)
    contig_ids = contig_index.get_indexer(members["contig"].astype(str))
    if np.any(contig_ids < 0):
        missing = sorted(set(members["contig"].astype(str)[contig_ids < 0]))
        raise ValueError(f"Members that are not contigs of the map: {_first(missing)}.")
    key = cluster_ids * max(len(contig_names), 1) + contig_ids
    repeated = np.flatnonzero(pd.Series(key).duplicated().to_numpy())
    if repeated.size:
        first = int(repeated[0])
        raise ValueError(
            f"{repeated.size} membership(s) given more than once, e.g. contig "
            f"{contig_names[contig_ids[first]]} of cluster "
            f"{member_keys[first][0]}/{member_keys[first][1]}."
        )
    table = pd.DataFrame(
        {
            "round": round_ids,
            "name": names.to_numpy(),
            "parent": parents,
        }
    )
    for column in extra:
        table[column] = frame[column].to_numpy()
    return _sorted(stored_rounds, table, cluster_ids, contig_ids, contig_lengths)


def refuse_unstorable(table: pd.DataFrame, columns: Sequence[object]) -> None:
    """Refuse the *columns* of *table* that a table group of the map cannot
    hold as given: a name HDF5 would nest or that is no name, values stored
    as neither numbers nor text, or missing values in a nullable boolean or
    integer column, which HDF5 stores in neither.

    Raises:
        ValueError: Naming the columns, and what to do with them.
    """
    unnamed = [repr(str(c)) for c in columns if str(c) in ("", ".") or "/" in str(c)]
    if unnamed:
        raise ValueError(
            "Column names must be HDF5 dataset names: not empty, not '.', and "
            f"without '/' (HDF5 nests them): {', '.join(unnamed)}."
        )
    unstored = [
        f"{c} ({table[c].dtype})"
        for c in columns
        if table[c].dtype.kind in "mMc"
        or isinstance(
            table[c].dtype, (pd.CategoricalDtype, pd.PeriodDtype, pd.IntervalDtype)
        )
    ]
    if unstored:
        raise ValueError(
            "Columns are stored as numbers or as text: convert these (to text, "
            f"say) first: {', '.join(unstored)}."
        )
    gaps = [
        f"{c} ({table[c].dtype})"
        for c in columns
        if isinstance(table[c].dtype, pd.api.extensions.ExtensionDtype)
        and table[c].dtype.kind in "biu"
        and table[c].isna().any()
    ]
    if gaps:
        raise ValueError(
            "Nullable boolean or integer columns hold missing values, which "
            "HDF5 stores in neither: fill them, or convert the columns to "
            f"floats or text: {', '.join(gaps)}."
        )


def _missing(value: object) -> bool:
    """Whether *value* says "no parent": a missing value (``None``, ``NaN``,
    ``pd.NA``, ``NaT``) or an empty string."""
    if isinstance(value, str):
        return value == ""
    return bool(pd.isna(value))


def _refuse_missing(table: pd.DataFrame, what: str, columns: Sequence[str]) -> None:
    """Refuse a missing value in a key column of *table*, which ``astype(str)``
    would otherwise turn into a name (``"nan"``, ``"None"``)."""
    for column in columns:
        values = table[column]
        missing = values.isna().to_numpy(bool, copy=True)
        missing[~missing] = values[~missing].eq("").to_numpy(bool)
        if missing.any():
            rows = np.flatnonzero(missing)
            raise ValueError(
                f"The {what} table has {len(rows)} row(s) without a {column!r}, "
                f"e.g. row {int(rows[0])}: every row needs one."
            )


def _numbers_hint(frame: pd.DataFrame) -> str:
    """A hint for parents read as numbers: ``read_csv`` makes ``1.0`` of a
    cluster called ``1`` in a column that also holds missing values."""
    if any(frame[c].dtype.kind in "fiu" for c in ("parent_round", "parent")):
        return (
            " The parent columns hold numbers: read them as text (for "
            "pandas.read_csv, dtype=str), as cluster and round names are."
        )
    return ""


def _sorted(
    rounds: list[dict],
    table: pd.DataFrame,
    cluster_ids: np.ndarray,
    contig_ids: np.ndarray,
    contig_lengths: np.ndarray,
) -> _Clusters:
    """The members sorted, each pair once, and the derived columns set."""
    n_clusters = len(table)
    n_contigs = len(contig_lengths)
    key = cluster_ids.astype(np.int64) * max(n_contigs, 1) + contig_ids.astype(np.int64)
    order = np.argsort(key, kind="stable")
    key = key[order]
    if np.any(np.diff(key) == 0):
        repeated = key[1:][np.diff(key) == 0]
        raise ValueError(
            f"{len(repeated)} membership(s) given more than once, e.g. contig "
            f"{int(repeated[0] % max(n_contigs, 1))} of cluster row "
            f"{int(repeated[0] // max(n_contigs, 1))}."
        )
    cluster_ids = cluster_ids[order].astype(np.int32)
    contig_ids = contig_ids[order].astype(np.int32)
    derived = pd.DataFrame(
        {
            "n_contigs": np.bincount(cluster_ids, minlength=n_clusters).astype(
                np.int32
            ),
            "length": np.bincount(
                cluster_ids,
                weights=contig_lengths[contig_ids].astype(np.float64),
                minlength=n_clusters,
            ).astype(np.int64),
        }
    )
    head = table[["round", "name", "parent"]].reset_index(drop=True)
    rest = table.drop(
        columns=["round", "name", "parent", "n_contigs", "length"], errors="ignore"
    ).reset_index(drop=True)
    table = pd.concat([head, derived, rest], axis=1)
    return _Clusters(rounds, table, cluster_ids, contig_ids, n_contigs)


def _write_group(group: h5py.Group, clusters: _Clusters) -> None:
    """Write *clusters* into the empty *group* (see docs/format.md#clusters)."""
    group.attrs["rounds"] = json.dumps(clusters.rounds)
    if clusters.digests:
        group.attrs["digests"] = json.dumps(clusters.digests, sort_keys=True)
    table = group.create_group("table", track_order=True)
    dtypes = {"round": np.int32, "parent": np.int32, "n_contigs": np.int32}
    for column in clusters.table.columns:
        write_column(
            table, str(column), clusters.table[column].to_numpy(), dtypes.get(column)
        )
    members = group.create_group("members", track_order=True)
    write_column(members, "cluster_id", clusters.cluster_id, np.int32)
    write_column(members, "contig_id", clusters.contig_id, np.int32)
    indexes = group.create_group("indexes", track_order=True)
    # The members of each cluster: their rows, which come in cluster order.
    offsets = np.zeros(len(clusters.table) + 1, dtype=np.int64)
    offsets[1:] = np.cumsum(
        np.bincount(clusters.cluster_id, minlength=len(clusters.table))
    )
    write_column(indexes, "cluster_offset", offsets, np.int64)
    # The clusters of each contig: the members transposed, by contig, then by
    # cluster -- so round by round, as the clusters are numbered.
    offsets = np.zeros(clusters.n_contigs + 1, dtype=np.int64)
    offsets[1:] = np.cumsum(
        np.bincount(clusters.contig_id, minlength=clusters.n_contigs)
    )
    write_column(indexes, "contig_offset", offsets, np.int64)
    by_contig = clusters.cluster_id[np.argsort(clusters.contig_id, kind="stable")]
    write_column(indexes, "contig_clusters", by_contig, np.int32)


def _read_group(group: h5py.Group) -> _Clusters:
    """Read a stored ``/clusters`` group, by row ids."""
    return _Clusters(
        cluster_rounds(group),
        _decode_table_group(group["table"]),
        np.asarray(group["members"]["cluster_id"][()]).astype(np.int32),
        np.asarray(group["members"]["contig_id"][()]).astype(np.int32),
        len(group["indexes"]["contig_offset"]) - 1,
        recorded_digests(group, f"/{CLUSTERS_GROUP}", CLUSTER_DIGESTS),
    )


def _map_group(uri: str | Path) -> tuple[Path, str]:
    """The file and the HDF5 group of the map *uri* addresses."""
    path, group = parse_uri(str(uri))
    return Path(path), group.strip("/")


def write_clusters(
    uri: str | Path,
    rounds: Sequence[str | Mapping[str, object]],
    clusters: pd.DataFrame,
    members: pd.DataFrame,
    *,
    replace: bool = True,
) -> None:
    """Write clustering rounds into a map, in place.

    By default the rounds are a tool's run, which replaces the map's rounds
    but its curation rounds (:data:`~metacooler.schema.CURATION_KEY`: those
    ``reassign`` recorded, those added from a table), which the run does not
    name: they are kept, first, as they were. With ``replace=False`` the
    rounds are added to the map's, after them; a round of the same name is
    replaced. Mark a round a curation round (``"curation": True`` in its
    mapping) for a run to keep it.

    ``/genomes`` and ``/contigs`` are left alone; to make a round the map's
    genomes, reassign the contigs to it
    (``metacooler.reassign(uri, round=...)``).
    The map is checked in full first, under its lock, and the new group is
    written to a staged copy of the map, checked, and the copy, validated in
    full, replaces the map (see :mod:`metacooler.io.staging`): a failure
    leaves the map as it was, and the map does not grow with the groups it
    replaces.

    Args:
        uri: A ``.metacool`` path, or an entry of an ``.mmetacool``
            (``file.mmetacool::entries/<name>``).
        rounds: The rounds, in the order they were made: a name each, or a
            mapping with a ``name`` and any JSON-serialisable keys (by
            convention ``tool``, ``version``, ``parameters`` and ``date``).
        clusters: One row per cluster: ``round`` (a round's name) and
            ``name`` (unique within its round), optionally ``parent_round`` and
            ``parent`` (the round and name of the cluster it was split from,
            of an earlier round -- one the map keeps, too --; empty for none),
            and any other column, stored as given (completeness,
            contamination, ...). A column only some rounds have is missing in
            the others: text there is empty, whole numbers become decimals.
        members: One row per membership: ``round``, ``cluster`` (its name)
            and ``contig`` (a contig name of the map). A contig may be a
            member of several clusters.
        replace: Replace the map's rounds but its curation rounds (default),
            or add to them.

    A kept round whose clusters were split from those of a round that goes
    loses their parents, with a warning: they would name other clusters. The
    map's link sets that depend on a round (``/links``; see
    :func:`metacooler.write_links`) are kept when the new group holds the
    round with the same clusters, by name, each with the same contigs --
    renumbered if they moved within the round --, and dropped otherwise, with
    a warning.

    Raises:
        ValueError: If a round, a cluster, a parent or a member is not what
            the description above says, or a column of *clusters* is one
            metacooler computes (``n_contigs``, ``length``).
    """
    from metacooler.api import MetaCooler
    from metacooler.io.staging import in_session, lock, staged_inplace

    new = _rounds(rounds)
    path, key = _map_group(uri)
    with lock(path):
        # The map is checked in full before anything is written, so that the
        # new group, itself checked before the swap, is the only change -- but
        # in an edit session, which validates once, when it ends.
        try:
            mc = MetaCooler(uri)
            if not in_session(uri):
                validate(uri)
        except MetaCoolerFormatError as exc:
            _hint_broken_clusters(uri, exc)
            raise
        keep = (lambda entry: True) if not replace else is_curation
        named = {entry["name"] for entry in new}
        held = mc.cluster_rounds
        # In an edit session, a link set found from a map read before this
        # write is refused if it depends on one of these rounds: those that
        # go or are written anew.
        touched = [
            f"clusters/{name}"
            for name in dict.fromkeys(
                [
                    *(
                        entry["name"]
                        for entry in held
                        if entry["name"] in named or not keep(entry)
                    ),
                    *named,
                ]
            )
        ]
        with (
            staged_inplace(uri, planned=mc, touches=touched) as staged,
            h5py.File(staged, "r+") as f,
        ):
            grp = f[key] if key else f
            built = _rewrite_rounds(grp, new, clusters, members, keep)
    n_kept = 0 if built is None else len(built.rounds) - len(new)
    n_written = (
        0
        if built is None
        else int(np.count_nonzero(built.table["round"].to_numpy() >= n_kept))
    )
    logger.info(
        "Wrote %d cluster(s) in %d round(s) to %s%s",
        n_written,
        len(new),
        uri,
        f", next to the {n_kept} round(s) it kept" if n_kept else "",
    )


def drop_clusters(uri: str | Path, rounds: Sequence[str] | None = None) -> bool:
    """Remove clustering rounds of a map, in place: all of them, or *rounds*.

    Through a staged copy of the map, under its lock (see
    :mod:`metacooler.io.staging`); a map without the rounds is not written.
    The link sets that depend on a round removed go with it, with a warning,
    and so do the parents of the clusters split from its clusters.

    Args:
        uri: A ``.metacool`` path, or an ``.mmetacool`` entry URI.
        rounds: The names of the rounds to remove; ``None`` for every one,
            curation rounds included, and the whole group.

    Returns:
        Whether the map had any of them.

    Raises:
        KeyError: If *uri* is a ``.mmetacool`` collection or names no entry
            of one, as :class:`~metacooler.api.MetaCooler` raises; or a name
            of *rounds* is no round of the map.
        ValueError: If *uri* is not a ``.metacool`` map (a plain cooler).
    """
    from metacooler.api import MetaCooler
    from metacooler.io.links import drop_stale_links, linked_rounds
    from metacooler.io.staging import lock, staged_inplace

    path, key = _map_group(uri)
    with lock(path):
        # Resolves the URI without checking the map: drop_clusters is what
        # removes a /clusters group that keeps it from opening.
        mc = MetaCooler(uri, validate=False)
        if not is_metacooler(uri):
            raise ValueError(
                f"{uri} is not a .metacool map: its 'clusters' group, if any, is "
                "not metacooler's, and is left alone."
            )
        with mc.open() as grp:
            if CLUSTERS_GROUP not in grp:
                if rounds:
                    raise KeyError(
                        f"{uri} has no clustering rounds: none of "
                        f"{', '.join(map(repr, rounds))} is one."
                    )
                return False
            if rounds is None:
                # Every round the link sets name, whether /clusters holds it
                # or not.
                gone = linked_rounds(grp)
            else:
                held = [entry["name"] for entry in cluster_rounds(grp[CLUSTERS_GROUP])]
                unknown = [name for name in rounds if name not in held]
                if unknown:
                    raise KeyError(
                        f"Not clustering rounds of {uri}: "
                        f"{', '.join(map(repr, unknown))}; its rounds: "
                        f"{', '.join(held) or 'none'}."
                    )
                gone = list(dict.fromkeys(rounds))
            if rounds is not None and not gone:
                return False
        # Through a staged copy, validated in full, which replaces the map.
        with (
            staged_inplace(
                uri, planned=mc, touches=[f"clusters/{name}" for name in gone]
            ) as staged,
            h5py.File(staged, "r+") as f,
        ):
            grp = f[key] if key else f
            if rounds is None:
                drop_stale_links(grp, rounds=gone)
                del grp[CLUSTERS_GROUP]
            else:
                dropped = set(gone)
                _rewrite_rounds(
                    grp, [], None, None, lambda entry: entry["name"] not in dropped
                )
    return True


def record_genomes(grp: h5py.Group, entry: Mapping[str, object]) -> None:
    """Record the genomes of a map as a clustering round, in place: one
    cluster per genome, named after it, with its contigs; ``__unbinned__`` is
    none. ``reassign`` records so the genomes it made, as a curation round.

    The map's other rounds are kept as they are, but one of the same name,
    which this one replaces (see :func:`write_clusters`).

    Args:
        grp: The map's group, open for writing, its genomes and contigs
            written.
        entry: The round's mapping: its ``name``, and what is stored with it.
    """
    from metacooler.qc import UNBINNED_GENOME

    genomes = _stored_names(grp["genomes"]["name"])
    genome_ids = np.asarray(grp["contigs"]["genome_id"][()]).astype(np.int64)
    contig_names = _stored_names(grp["contigs"]["name"])
    held = np.bincount(genome_ids, minlength=len(genomes)) > 0
    held &= genomes != UNBINNED_GENOME
    binned = held[genome_ids]
    name = str(entry["name"])
    clusters = pd.DataFrame({"round": name, "name": genomes[held]})
    members = pd.DataFrame(
        {
            "round": name,
            "cluster": genomes[genome_ids[binned]],
            "contig": contig_names[binned],
        }
    )
    _rewrite_rounds(grp, [entry], clusters, members, lambda stored: True)


def genome_round(grp: h5py.Group) -> str | None:
    """The clustering round of a map whose clusters are its genomes, if one
    is: the last that holds one cluster per genome with contigs
    (``__unbinned__`` is none), with exactly its contigs, whatever its name.

    Computed on read, from ``/contigs/genome_id``, never stored: it follows a
    ``reassign``, whatever made it.

    Args:
        grp: The map's group, its ``/clusters`` matching the map.

    Returns:
        The round's name; ``None`` for none.
    """
    from metacooler.qc import unbinned_genome_id

    node = grp.get(CLUSTERS_GROUP)
    if not isinstance(node, h5py.Group):
        return None
    rounds = cluster_rounds(node)
    genome_ids = np.asarray(grp["contigs"]["genome_id"][()]).astype(np.int64)
    names = _stored_names(grp["genomes"]["name"])
    sizes = np.bincount(genome_ids, minlength=len(names))
    unbinned = unbinned_genome_id(names)
    if unbinned is not None:
        # No cluster is __unbinned__: none has as many contigs as it has, 0.
        sizes[unbinned] = 0
    n_genomes = int(np.count_nonzero(sizes))
    if not n_genomes:
        return None
    round_of = np.asarray(node["table"]["round"][()]).astype(np.int64)
    offsets = np.asarray(node["indexes"]["cluster_offset"][()]).astype(np.int64)
    contig_ids = np.asarray(node["members"]["contig_id"][()]).astype(np.int64)
    for index in reversed(range(len(rounds))):
        rows = np.flatnonzero(round_of == index)
        if len(rows) != n_genomes:
            continue
        counts = offsets[rows + 1] - offsets[rows]
        if not counts.all():
            continue
        # A round's clusters are consecutive rows, and so are their members.
        lo = offsets[rows[0]]
        of_members = genome_ids[contig_ids[lo : offsets[rows[-1] + 1]]]
        starts = offsets[rows] - lo
        lowest = np.minimum.reduceat(of_members, starts)
        highest = np.maximum.reduceat(of_members, starts)
        # A cluster's members are distinct contigs: as many as its genome
        # holds, all of it, it is the genome.
        if (
            np.array_equal(lowest, highest)
            and np.array_equal(counts, sizes[lowest])
            and len(np.unique(lowest)) == n_genomes
        ):
            return str(rounds[index]["name"])
    return None


def describe_rounds(source: MetaCooler | str | Path) -> list[dict[str, object]]:
    """Describe the clustering rounds of a map: what each stores, and what
    its clusters hold. ``metacooler clusters list`` prints them.

    One read of the memberships, whatever the number of rounds.

    Args:
        source: ``file.metacool``, ``file.mmetacool::entries/<name>``, or an
            open ``MetaCooler``.

    Returns:
        One dict per round, in the order they were made: ``name``; ``tool``,
        ``version`` and ``date``, as stored (``None`` for none); ``curation``,
        whether it is a curation round; ``genomes``, whether its clusters are
        the map's genomes (``MetaCooler.genome_round``); ``n_clusters``;
        ``n_contigs``, the contigs in one of its clusters at least, and
        ``length``, their total length in bp; and ``stored``, the round as
        ``@rounds`` holds it, ``parameters`` included. Empty when the map has
        no ``/clusters``.
    """
    from metacooler.api import MetaCooler

    mc = source if isinstance(source, MetaCooler) else MetaCooler(source)
    rounds = mc.cluster_rounds
    if not rounds:
        return []
    with mc.open() as grp:
        node = grp[CLUSTERS_GROUP]
        round_of = np.asarray(node["table"]["round"][()]).astype(np.int64)
        offsets = np.asarray(node["indexes"]["cluster_offset"][()]).astype(np.int64)
        contig_ids = np.asarray(node["members"]["contig_id"][()]).astype(np.int64)
        lengths = np.asarray(grp["contigs"]["length"][()]).astype(np.int64)
    n_rounds, n_contigs = len(rounds), len(lengths)
    n_clusters = np.bincount(round_of, minlength=n_rounds)
    # Each (round, contig) once: a contig in two clusters of a round is one
    # of its contigs.
    pairs = np.unique(np.repeat(round_of, np.diff(offsets)) * n_contigs + contig_ids)
    held_round, held_contig = np.divmod(pairs, n_contigs)
    held = np.bincount(held_round, minlength=n_rounds)
    length = np.bincount(
        held_round, weights=lengths[held_contig], minlength=n_rounds
    ).astype(np.int64)
    genomes = mc.genome_round
    return [
        {
            "name": str(entry["name"]),
            "tool": entry.get("tool"),
            "version": entry.get("version"),
            "date": entry.get("date"),
            "curation": is_curation(entry),
            "genomes": entry["name"] == genomes,
            "n_clusters": int(n_clusters[index]),
            "n_contigs": int(held[index]),
            "length": int(length[index]),
            "stored": dict(entry),
        }
        for index, entry in enumerate(rounds)
    ]


#: How ``reassign`` names the curation rounds it records: ``curation_<k>``.
_CURATION_NAME = re.compile(r"curation_(\d+)")


def next_curation_name(rounds: Sequence[Mapping[str, object]]) -> str:
    """The name ``reassign`` records its next curation round under:
    ``curation_<k>``, *k* one more than the last it recorded among *rounds*
    (the map's), so that the names follow the order of the curation."""
    numbers = [
        int(match.group(1))
        for entry in rounds
        if (match := _CURATION_NAME.fullmatch(str(entry.get("name", ""))))
    ]
    return f"curation_{max(numbers, default=0) + 1}"


def _rewrite_rounds(
    grp: h5py.Group,
    rounds: Sequence[Mapping[str, object]],
    clusters: pd.DataFrame | None,
    members: pd.DataFrame | None,
    keep: Callable[[Mapping[str, object]], bool],
) -> _Clusters | None:
    """Write *rounds* into the map *grp*, open for writing, next to its rounds
    that *keep* holds and *rounds* does not name: those first, as they were.

    The ``/clusters`` group is built anew, checked, and swapped in; a map left
    with no round has none. A ``/clusters`` that no longer matches the map
    goes first, with a warning, as do the link sets that no longer do; then
    the link sets that depend on a round follow it (see
    :func:`metacooler.io.links.follow_clusters`).

    Args:
        grp: The map's group, open for writing.
        rounds: The new rounds' mappings, checked (:func:`_rounds`).
        clusters: Their clusters, as :func:`write_clusters` takes them;
            ``None`` with no new round.
        members: Their members, likewise.
        keep: Which of the map's rounds to keep, by its mapping.

    Returns:
        The group written; ``None`` when no round is left.
    """
    from metacooler.io.links import follow_clusters, linked_rounds

    rounds = _rounds(rounds)
    named = {entry["name"] for entry in rounds}
    # What no longer matches the map goes, rather than be kept as if it did.
    drop_unmatched(grp, [CLUSTERS_GROUP, LINKS_GROUP])
    contig_names = _stored_names(grp["contigs"]["name"])
    contig_lengths = np.asarray(grp["contigs"]["length"][()]).astype(np.int64)
    stored = _read_group(grp[CLUSTERS_GROUP]) if CLUSTERS_GROUP in grp else None
    held = [str(entry["name"]) for entry in stored.rounds] if stored else []
    kept = [
        str(entry["name"])
        for entry in (stored.rounds if stored else [])
        if entry["name"] not in named and keep(entry)
    ]
    entries: list[dict] = []
    kept_clusters = kept_members = None
    if stored is not None and kept:
        entries, kept_clusters, kept_members = _kept_frames(stored, kept, contig_names)
    # The rounds the link sets depend on, as they were.
    before = {name: round_clusters(grp, name) for name in linked_rounds(grp)}
    every = [*entries, *rounds]
    if not every:
        if CLUSTERS_GROUP in grp:
            del grp[CLUSTERS_GROUP]
        follow_clusters(grp, before, held)
        return None
    built = _build(
        every,
        _stack(kept_clusters, clusters),
        _stack(kept_members, members),
        contig_names,
        contig_lengths,
    )
    if _SCRATCH in grp:
        del grp[_SCRATCH]
    try:
        scratch = grp.create_group(_SCRATCH)
        _write_group(
            scratch, with_fields(built, digests=map_digests(grp, CLUSTER_DIGESTS))
        )
        # Checked before it replaces the map's group, with errors that name it.
        _check_clusters_structure(scratch, len(contig_lengths))
        _check_clusters(scratch, len(contig_lengths), contig_lengths)
    except BaseException:
        # A failure leaves no scratch group in the map written.
        if _SCRATCH in grp:
            del grp[_SCRATCH]
        raise
    if CLUSTERS_GROUP in grp:
        del grp[CLUSTERS_GROUP]
    grp.move(_SCRATCH, CLUSTERS_GROUP)
    follow_clusters(grp, before, held)
    return built


def _kept_frames(
    stored: _Clusters, kept: Sequence[str], contig_names: np.ndarray
) -> tuple[list[dict], pd.DataFrame, pd.DataFrame]:
    """The rounds *kept* of a stored ``/clusters``, as :func:`_build` takes
    them: their mappings, their clusters and their members, by name.

    A parent in a round that is not kept is left out, with a warning: the
    cluster it names goes.
    """
    names = [str(entry["name"]) for entry in stored.rounds]
    ids = np.asarray([names.index(name) for name in kept], dtype=np.int64)
    round_names = np.asarray(names, dtype=object)
    table = stored.table
    round_of = table["round"].to_numpy(np.int64)
    cluster_names = table["name"].astype(str).to_numpy(dtype=object)
    rows = np.flatnonzero(np.isin(round_of, ids))
    parents = table["parent"].to_numpy(np.int64)[rows]
    has = parents >= 0
    lost = np.zeros(len(rows), dtype=bool)
    lost[has] = ~np.isin(round_of[parents[has]], ids)
    if lost.any():
        pairs = sorted(
            {
                (str(round_names[round_of[row]]), str(round_names[round_of[parent]]))
                for row, parent in zip(rows[lost], parents[lost], strict=True)
            }
        )
        logger.warning(
            "Left out the parents of %d cluster(s), of round(s) that are kept, "
            "split from clusters of round(s) that go: %s.",
            int(lost.sum()),
            ", ".join(f"{child} from {parent}" for child, parent in pairs),
        )
        has &= ~lost
    parent_round = np.full(len(rows), "", dtype=object)
    parent = np.full(len(rows), "", dtype=object)
    parent_round[has] = round_names[round_of[parents[has]]]
    parent[has] = cluster_names[parents[has]]
    clusters = pd.concat(
        [
            pd.DataFrame(
                {
                    "round": round_names[round_of[rows]],
                    "name": cluster_names[rows],
                    "parent_round": parent_round,
                    "parent": parent,
                }
            ),
            table.drop(columns=list(CLUSTER_TABLE_COLUMNS))
            .iloc[rows]
            .reset_index(drop=True),
        ],
        axis=1,
    )
    member = np.isin(round_of[stored.cluster_id], ids)
    cluster_ids = stored.cluster_id[member]
    members = pd.DataFrame(
        {
            "round": round_names[round_of[cluster_ids]],
            "cluster": cluster_names[cluster_ids],
            "contig": np.asarray(contig_names, dtype=object)[stored.contig_id[member]],
        }
    )
    return [dict(stored.rounds[i]) for i in ids], clusters, members


def _stack(kept: pd.DataFrame | None, given: pd.DataFrame | None) -> pd.DataFrame:
    """The rows of *kept*, then those of *given*: a column of one alone is
    missing in the other's rows (text there is written empty)."""
    if kept is not None and given is not None and len(given):
        return pd.concat([kept, given.reset_index(drop=True)], ignore_index=True)
    frame = kept if kept is not None else given
    assert frame is not None  # a round is written: it has its frames
    return frame


#: Default ``--clusters-format``: the column of a clusters table that names
#: the clusters.
CLUSTERS_FORMAT_DEFAULT = "cluster"
#: Default ``--members-format``: the columns of a members table that name the
#: cluster and the contig of each membership, as ``dump -t members`` writes
#: them.
MEMBERS_FORMAT_DEFAULT = "cluster,contig"


def _keyed_table(
    path: str | Path, fmt: str, *, keys: Sequence[str], option: str, kind: str
) -> pd.DataFrame:
    """A user's table, its key columns (*fmt*, in the grammar of
    :mod:`metacooler.io.colspec`) renamed *keys*, every other column kept."""
    from metacooler.io._utils import read_user_table, rename_key_columns
    from metacooler.io.colspec import parse_column_spec, resolve_column_spec

    spec = parse_column_spec(fmt, keys=keys, option=option)
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"{kind} not found: {path}")
    if path.stat().st_size == 0:
        raise ValueError(f"{kind} is empty: {path}")
    table = read_user_table(path, kind=kind, header=spec.header)
    columns = resolve_column_spec(
        spec, list(table.columns), kind=kind, path=path, keys=keys
    )
    if any(column is None for column in columns):
        raise ValueError(f"{option} names every column of a {kind.lower()}: not NA.")
    renamed = {
        int(column): key
        for column, key in zip(columns, keys, strict=True)
        if column is not None
    }
    return rename_key_columns(table, renamed, kind=kind)


#: The leading columns of a clusters table ``dump -t clusters -H`` wrote.
_DUMPED_CLUSTERS = ("round", "cluster", "parent_round")


def _of_round(
    table: pd.DataFrame, round: str, path: str | Path, what: str
) -> pd.DataFrame:
    """The rows of a table ``dump`` wrote (*what*: ``members`` or
    ``clusters``) of one round: all of them, of one round; of several, those
    of *round*. Without its ``round`` column.

    Raises:
        ValueError: If the table holds several rounds, none called *round*.
    """
    if "round" not in table.columns:
        return table
    rounds = table["round"].astype(str)
    names = list(dict.fromkeys(rounds))
    if len(names) > 1:
        if round not in names:
            raise ValueError(
                f"The {what} table {path} holds the {what} of {len(names)} rounds "
                f"({_first(names)}), none called {round!r}: give those of one."
            )
        table = table[(rounds == round).to_numpy()]
    return table.drop(columns="round").reset_index(drop=True)


def _without_computed(table: pd.DataFrame, path: str | Path) -> pd.DataFrame:
    """A clusters table without what metacooler computes of the clusters:
    their ``n_contigs``, ``length`` and ``genome``, and the statistics of a
    table ``dump -t clusters`` wrote."""
    from metacooler.schema import CLUSTER_GENOME_COLUMN
    from metacooler.stats import LENGTH_COLUMNS, MARKER_COLUMNS

    computed = {"n_contigs", "length", CLUSTER_GENOME_COLUMN}
    if tuple(str(c) for c in table.columns[:3]) == _DUMPED_CLUSTERS:
        computed |= {*LENGTH_COLUMNS, *MARKER_COLUMNS}
    dropped = [c for c in table.columns if str(c) in computed]
    if dropped:
        logger.info(
            "The clusters table %s holds what metacooler computes of the "
            "clusters, which is not read: %s.",
            path,
            ", ".join(map(str, dropped)),
        )
    return table.drop(columns=dropped)


def read_round(
    round: str,
    *,
    contigs: str | Path | None = None,
    contigs_format: str = "contigs",
    members: str | Path | None = None,
    members_format: str = MEMBERS_FORMAT_DEFAULT,
    clusters: str | Path | None = None,
    clusters_format: str = CLUSTERS_FORMAT_DEFAULT,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """One clustering round read from tables, as :func:`write_clusters` takes
    it: its clusters, and its members.

    The members come from a contig-to-cluster table (*contigs*: each contig
    in one cluster, read as ``reassign`` reads one, a contig given no cluster
    -- ``NA``, ``-1``, ... -- in none) or from a members table (*members*: one
    row per membership, a contig in as many clusters as it is listed with;
    ``dump -t members`` writes one, of every round: of several, the rows of
    the round named *round* are read). A clusters table (*clusters*) gives the
    clusters' own columns -- completeness, contamination, ..., and
    ``parent_round`` and ``parent`` for the cluster each was split from --,
    one row per cluster, by name: one it names without a member is kept,
    empty, and one it does not name has no values.

    Args:
        round: The round's name.
        contigs: A contig-to-cluster table.
        contigs_format: Its two columns, as ``reassign --contigs-format``
            reads them (aliases included).
        members: A members table, instead of *contigs*.
        members_format: Its cluster and contig columns
            (``CLUSTER,CONTIG[,noheader]``).
        clusters: A clusters table.
        clusters_format: Its column of the clusters' names.

    Returns:
        ``(clusters, members)``: one row per cluster (``round``, ``name``,
        then the columns of *clusters*), in the order the tables name them;
        one row per membership (``round``, ``cluster``, ``contig``).

    Raises:
        ValueError: If neither or both of *contigs* and *members* are given,
            or a table is not what the description above says.
    """
    from metacooler.io.create import _coerce_numeric_columns, _parse_contig_map
    from metacooler.qc import UNBINNED_GENOME

    if (contigs is None) == (members is None):
        raise ValueError(
            "A round's members are a contig-to-cluster table (contigs) or a "
            "members table (members), and not both."
        )
    if contigs is not None:
        # As reassign reads it: a contig given no cluster (NA, -1, ...) is in
        # __unbinned__, here in none.
        mapping, _ = _parse_contig_map(contigs, contigs_format)
        pairs = [
            (cluster, contig)
            for contig, cluster in mapping.items()
            if cluster != UNBINNED_GENOME
        ]
        member_table = pd.DataFrame(pairs, columns=["cluster", "contig"])
    else:
        assert members is not None  # one of the two, checked above
        member_table = _keyed_table(
            members,
            members_format,
            keys=("cluster", "contig"),
            option="--members-format",
            kind="Members table",
        )
        member_table = _of_round(member_table, round, members, "members")
        member_table = member_table[["cluster", "contig"]]
    member_table = member_table.astype({"cluster": str, "contig": str})
    names = list(dict.fromkeys(member_table["cluster"]))
    extra = None
    if clusters is not None:
        extra = _keyed_table(
            clusters,
            clusters_format,
            keys=("cluster",),
            option="--clusters-format",
            kind="Clusters table",
        )
        # What dump computed goes first, while the table is still a dump.
        extra = _of_round(
            _without_computed(extra, clusters), round, clusters, "clusters"
        )
        extra["cluster"] = extra["cluster"].astype(str)
        # Typed as every user table is: a column of numbers is stored as one.
        _coerce_numeric_columns(
            extra,
            [
                c
                for c in extra.columns
                if c not in ("cluster", "parent_round", "parent")
            ],
        )
        repeated = sorted(set(extra.loc[extra["cluster"].duplicated(), "cluster"]))
        if repeated:
            raise ValueError(
                f"The clusters table {clusters} names {len(repeated)} cluster(s) "
                f"more than once: {_first(repeated)}."
            )
        names = list(dict.fromkeys([*names, *extra["cluster"]]))
    table = pd.DataFrame({"round": round, "name": pd.Series(names, dtype=object)})
    if extra is not None:
        table = table.merge(
            extra.rename(columns={"cluster": "name"}), on="name", how="left"
        )
    member_table.insert(0, "round", round)
    return table, member_table.reset_index(drop=True)


def _hint_broken_clusters(uri: str | Path, error: MetaCoolerFormatError) -> None:
    """Name ``drop_clusters`` when the map's own ``/clusters`` fails the check,
    since writing new rounds would replace it anyway."""
    path, key = _map_group(uri)
    with h5py.File(path, "r") as f:
        grp = f[key] if key else f
        node = grp.get(CLUSTERS_GROUP)
        lengths = grp.get("contigs/length")
        # Without /contigs/length, the group cannot be checked, and the error
        # is the map's: no hint.
        if node is None or not isinstance(lengths, h5py.Dataset):
            return
        lengths = np.asarray(lengths[()]).astype(np.int64)
        try:
            if not isinstance(node, h5py.Group):
                raise MetaCoolerFormatError("/clusters is not a group")
            _check_clusters_structure(node, len(lengths))
            # One that no longer matches the map is not refused.
            digests = recorded_digests(node, f"/{CLUSTERS_GROUP}", CLUSTER_DIGESTS)
            if not changed_ends(grp, digests):
                _check_clusters(node, len(lengths), lengths)
        except MetaCoolerFormatError:
            raise MetaCoolerFormatError(
                f"{error}. The /clusters group of {uri} fails the check too: "
                f"drop_clusters({str(uri)!r}) removes it."
            ) from error


def copy_clusters(
    source: h5py.Group,
    target: h5py.Group,
    contig_map: np.ndarray | None = None,
    contig_lengths: np.ndarray | None = None,
) -> bool:
    """Carry a map's ``/clusters`` into the map a writer makes from it.

    A group that no longer matches the source (its digests are not the
    source's: see :mod:`metacooler.io.unmatched`) is not carried, with a
    warning.

    Args:
        source: The source map's group (the file root for a ``.metacool``).
        target: The new map's group, which must not hold ``/clusters`` yet;
            its contigs written already.
        contig_map: The new row of each source contig, when the writer moved
            them (``reassign`` re-grouping the contigs), the group written
            anew with the digest of the new contigs. ``None`` copies the
            group as stored.
        contig_lengths: The new map's ``/contigs/length``; required with
            *contig_map*.

    Returns:
        Whether the clusters were carried.
    """
    if CLUSTERS_GROUP not in source:
        return False
    node = source[CLUSTERS_GROUP]
    digests = recorded_digests(node, f"/{CLUSTERS_GROUP}", CLUSTER_DIGESTS)
    if dropped_unmatched(source, CLUSTERS_GROUP, digests):
        return False
    if contig_map is None:
        source.copy(node, target, name=CLUSTERS_GROUP)
        return True
    if contig_lengths is None:
        raise ValueError(
            "copy_clusters needs the new contig lengths with a contig map."
        )
    stored = _read_group(node)
    remapped = _sorted(
        stored.rounds,
        stored.table,
        stored.cluster_id,
        np.asarray(contig_map, dtype=np.int64)[stored.contig_id],
        np.asarray(contig_lengths, dtype=np.int64),
    )
    _write_group(
        target.create_group(CLUSTERS_GROUP),
        with_fields(remapped, digests=map_digests(target, CLUSTER_DIGESTS)),
    )
    return True


def clusters_digest(group: h5py.Group) -> str | None:
    """A digest of a map's ``/clusters``, to compare two maps' (``merge``).

    Returns:
        ``None`` for a map without clusters.
    """
    import hashlib

    if CLUSTERS_GROUP not in group:
        return None
    # Of the values, not of how they are stored: text of fixed or variable
    # length, integers of any width, columns in any order.
    stored = _read_group(group[CLUSTERS_GROUP])
    digest = hashlib.sha256(json.dumps(stored.rounds, sort_keys=True).encode())
    for column in sorted(stored.table.columns, key=str):
        values = json.dumps(stored.table[column].tolist(), default=str)
        digest.update(f"{column}:{values}".encode())
    for ids in (stored.cluster_id, stored.contig_id):
        digest.update(np.asarray(ids, dtype=np.int64).tobytes())
    return digest.hexdigest()
