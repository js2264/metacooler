"""HDF5 format constants, dtypes, and validators for metacooler."""

from __future__ import annotations

import json
import logging
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path
from typing import Any, Literal, NamedTuple

import h5py
import numpy as np
import pandas as pd

logger = logging.getLogger("metacooler")

METACOOLER_FORMAT = "HDF5::MetaCooler"
METACOOLER_FORMAT_VERSION = 1
METACOOLER_FORMAT_URL = "https://github.com/js2264/metacooler"
MMETACOOLER_FORMAT = "HDF5::MMetaCooler"
MMETACOOLER_FORMAT_VERSION = 1
# These two mirror ``cooler.create._constants.MAGIC`` / ``.URL``.  They are
# vendored as literals rather than imported: that module is private, so an
# upstream refactor (rename, relocation, lazy submodule) would otherwise break
# every metacooler import.  The values are part of the on-disk cooler format
# and therefore cannot change without a format version bump.
COOLER_FORMAT: Literal["HDF5::Cooler"] = "HDF5::Cooler"
COOLER_FORMAT_URL: Literal["https://github.com/open2c/cooler"] = (
    "https://github.com/open2c/cooler"
)

# Dense matrix size guard: refuse to allocate matrices larger than this
DENSE_MATRIX_BIN_LIMIT = 50_000

# Rows sampled from each probed window of the pixel table (see ``validate``).
PIXEL_SAMPLE_SIZE = 1000

# Storage modes understood by the validator.  metacooler only ever writes
# ``symmetric-upper``; ``square`` is accepted (cooler writes it) but disables
# the upper-triangle check, which is meaningless for a full matrix.
STORAGE_MODES = frozenset({"symmetric-upper", "square"})

# ``contig-ordering`` values that lay contigs out grouped by ascending
# ``genome_id``.  Only for these is ``indexes/genome_offset`` a meaningful
# offset array (see ``validate``).
GENOME_GROUPED_ORDERINGS = frozenset({"genome-then-length", "genome-then-alpha"})

# ``contig-ordering`` value for a file whose row order is inherited from an
# earlier layout and is no longer described by any creation strategy.  Written
# by ``reassign --layout keep`` when the new assignment breaks genome grouping:
# keeping ``genome-then-alpha`` there would claim an invariant the file no
# longer has (and ``validate`` below would refuse the file for it), while
# ``alpha``/``fasta`` would claim a different one it never had.
CUSTOM_ORDERING = "custom"

# The ``--layout`` vocabulary of ``reassign``: the two orderings it can lay a
# file out with, plus the two policy words that choose between re-ordering and
# leaving the rows alone.  Here rather than in ``io.reassign`` so the CLI can
# build its ``click.Choice`` at import time without pulling the io layer (and
# with it cooler and pyfaidx) into every ``metacooler --help``.
Layout = Literal["auto", "keep", "genome-then-alpha", "genome-then-length"]
LAYOUT_CHOICES: tuple[str, ...] = (
    "auto",
    "keep",
    "genome-then-alpha",
    "genome-then-length",
)
# The subset of ``io.create._build_contig_order`` strategies a reassignment can
# use: ``fasta`` and ``cool`` are creation-time orders that need a source file
# to read them from, so they are not on offer.
ContigOrderStrategy = Literal["genome-then-alpha", "genome-then-length"]

# Column dtypes for metacooler-specific tables.
# ``n_bins`` is deliberately absent from GENOMES_DTYPE: the column is inserted
# into the genomes table by ``io.create._compute_all_offsets`` *after* the
# dtype cast in ``_build_genomes_table``, so declaring it here had no effect.
GENOMES_DTYPE = {
    "name": "object",
    "length": "i8",
    "n_contigs": "i4",
}

CONTIGS_DTYPE = {
    "name": "object",
    "length": "i4",
    "genome_id": "i4",
}

#: The reserved ``/genomes`` column holding the fingerprint of each genome's
#: contigs (see :mod:`metacooler.fingerprints` and
#: docs/format.md#fingerprints).
GENOME_FINGERPRINT = "fingerprint"

#: The ``/genomes`` attribute of a column that is a *label* of its genomes,
#: which no change of their contigs makes wrong; every other column a tool or
#: a user adds is a *result*, computed from the genome's contigs (see
#: docs/format.md#results-and-labels).
LABEL_ATTR = "label"

#: The ``/contigs`` attribute of a column whose values metacooler aggregates
#: per genome and per cluster, on read (see docs/format.md#aggregates): a list
#: of :data:`AGGREGATE_KINDS`.
AGGREGATE_ATTR = "aggregate"
#: How a column is aggregated: ``mean``, the mean of a group's contigs
#: weighted by their lengths (a GC content, a depth); ``sum``, their sum (a
#: count of sites); ``share``, besides one of those, the group's share of the
#: map's total, in percent -- of length times value for a mean (a depth's
#: share is the group's relative abundance), of the value for a sum.
AGGREGATE_KINDS = ("mean", "sum", "share")
#: The suffix of the column of a ``share``.
AGGREGATE_SHARE_SUFFIX = "_share"


def aggregate_names(column: str, kinds: Sequence[str]) -> list[str]:
    """The columns an aggregate of *column* computes: *column* (its mean or
    its sum), then ``<column>_share`` for a share."""
    share = AGGREGATE_KINDS[2] in kinds
    return [column, *([f"{column}{AGGREGATE_SHARE_SUFFIX}"] if share else [])]


def check_aggregates(
    aggregates: Mapping[str, Sequence[object]],
) -> dict[str, list[str]]:
    """Aggregates of ``/contigs`` columns, checked: each one of ``mean`` and
    ``sum``, and ``share`` or not; of a column that is not one of
    metacooler's own; computing columns that no other statistic of a group,
    nor another aggregate, is named as.

    Args:
        aggregates: The kinds of each column, by name.

    Returns:
        The kinds of each column, in the order of :data:`AGGREGATE_KINDS`.

    Raises:
        ValueError: Naming what is not so.
    """
    from metacooler.stats import LENGTH_COLUMNS, MARKER_COLUMNS

    out: dict[str, list[str]] = {}
    for column, given in aggregates.items():
        kinds = [str(kind) for kind in given]
        unknown = [kind for kind in kinds if kind not in AGGREGATE_KINDS]
        if unknown:
            raise ValueError(
                f"Contig column {column!r}: {', '.join(map(repr, unknown))} is no "
                f"aggregate; they are {', '.join(AGGREGATE_KINDS)}."
            )
        base = [kind for kind in AGGREGATE_KINDS[:2] if kind in kinds]
        if len(base) != 1:
            raise ValueError(
                f"Contig column {column!r} is aggregated as its mean or its sum, "
                f"one of the two (and its share, or not): got {kinds or 'none'}."
            )
        if column in reserved_columns("contigs"):
            raise ValueError(
                f"Contig column {column!r} is metacooler's own: it aggregates "
                "none of its columns."
            )
        out[column] = [
            *base,
            *([AGGREGATE_KINDS[2]] if AGGREGATE_KINDS[2] in kinds else []),
        ]
    names = [
        name for column, kinds in out.items() for name in aggregate_names(column, kinds)
    ]
    statistics = {*LENGTH_COLUMNS, *MARKER_COLUMNS}
    clash = sorted(
        {name for name in names if name in statistics or names.count(name) > 1}
    )
    if clash:
        raise ValueError(
            f"The aggregates of the contig columns would compute {', '.join(map(repr, clash))}, "
            "named as another statistic of a group: rename the column."
        )
    return out


def contig_aggregates(contigs: h5py.Group) -> dict[str, list[str]]:
    """The aggregates of a ``/contigs`` group: the kinds of each column that
    has some, in table order.

    Raises:
        MetaCoolerFormatError: If one is not what :func:`check_aggregates`
            says, or is of a column that does not hold numbers.
    """
    found: dict[str, list[str]] = {}
    for name, column in contigs.items():
        if not isinstance(column, h5py.Dataset) or AGGREGATE_ATTR not in column.attrs:
            continue
        path = f"/contigs/{name}"
        found[name] = _text_list_attr(column, AGGREGATE_ATTR, path)
        if column.dtype.kind not in "biuf":
            raise MetaCoolerFormatError(
                f"{path} attrs[{AGGREGATE_ATTR!r}] aggregates a column that does "
                f"not hold numbers ({column.dtype})"
            )
    try:
        return check_aggregates(found)
    except ValueError as exc:
        raise MetaCoolerFormatError(
            f"/contigs attrs[{AGGREGATE_ATTR!r}]: {exc}"
        ) from exc


def reserved_columns(table: str) -> tuple[str, ...]:
    """The columns metacooler keeps of a table, in the order every table of a
    map lists them, before any other: ``/genomes``' sizes, fingerprint and QC
    columns, ``/contigs``' name, length, genome and QC columns.

    Args:
        table: ``"genomes"`` or ``"contigs"``.
    """
    from metacooler.qc import QC_CONTIG_COLUMNS, QC_GENOME_COLUMNS

    if table == "genomes":
        return (
            "name",
            "length",
            "n_contigs",
            "n_bins",
            GENOME_FINGERPRINT,
            *QC_GENOME_COLUMNS,
        )
    if table == "contigs":
        return ("name", "length", "genome_id", *QC_CONTIG_COLUMNS)
    raise ValueError(f"table must be 'genomes' or 'contigs', got {table!r}.")


def ordered_columns(table: str, columns: Iterable[object]) -> list[str]:
    """*columns* of a table in the order a map lists them: metacooler's own
    first, in the order of :func:`reserved_columns`, then the others as given.

    Args:
        table: ``"genomes"`` or ``"contigs"``.
        columns: The table's columns (a data frame's ``columns`` will do).
    """
    held = [str(column) for column in columns]
    reserved = [column for column in reserved_columns(table) if column in held]
    first = set(reserved)
    return [*reserved, *(column for column in held if column not in first)]


# On-disk dtype *kinds* the core columns must have, as ``numpy.dtype.kind``
# characters.  Deliberately a kind and not an exact dtype: a legitimately
# written file may hold ``length`` as int32 or int64 (``from_cool`` copies the
# source width) and ``name`` as fixed-length bytes or a vlen str, and rejecting
# either would fail files metacooler itself wrote.  What is *not* legitimate is
# a float bin coordinate or a string offset, which is what this catches.
CORE_COLUMN_KINDS: dict[str, str] = {
    "genomes/name": "SOU",
    "genomes/length": "iu",
    "genomes/n_contigs": "iu",
    "genomes/n_bins": "iu",
    "contigs/name": "SOU",
    "contigs/length": "iu",
    "contigs/genome_id": "iu",
    "bins/chrom": "iu",
    "bins/start": "iu",
    "bins/end": "iu",
    "pixels/bin1_id": "iu",
    "pixels/bin2_id": "iu",
    "pixels/count": "iuf",
    "indexes/chrom_offset": "iu",
    "indexes/bin1_offset": "iu",
    "indexes/genome_offset": "iu",
}

# Pixel rows read per iteration by the ``--deep`` scan.
DEEP_PIXEL_CHUNK = 1_000_000

# Rows (pixels, or pairs on the ``create`` path) handled per chunk by every
# streaming operation.  High on purpose: any writer that hands cooler an
# unordered chunk stream pays a fresh ``cooler.create`` call *per chunk* plus
# one per merge pass, and that call's cost scales with contig count -- on a
# metagenome it dominates everything else (see CLAUDE.md).  Chunk count, not
# chunk size, is what makes a metagenomic run intractable, so the default
# favours few large chunks.  The cost is peak memory: roughly 24 bytes per
# buffered pixel, so ~1.2 GB at this size.  Lower it on a memory-capped host.
DEFAULT_CHUNKSIZE = 50_000_000

#: How many entries each provenance list of a map's ``metadata`` attribute
#: keeps -- ``commands``, ``reassign`` and ``annotate`` (docs/format.md#history):
#: a run appends its entry, the oldest going once there are more.  Unbounded,
#: a map updated in place run after run grew with every run.  At least 11:
#: metaTOR stores its network with two ``annotate`` entries a run, and its
#: tests read the eleven of six runs.
HISTORY_LENGTH = 16

# How many offending values to name per column when refusing non-ASCII text.
_MAX_REPORTED_NON_ASCII = 5


class MetaCoolerFormatError(ValueError):
    """Raised when a file does not conform to the metacooler format."""


def _attr(node: h5py.Group, key: str) -> object:
    """Return an HDF5 attribute, decoding byte strings to ``str``.

    Args:
        node: HDF5 file or group carrying the attribute.
        key: Attribute name.

    Returns:
        The attribute value, or ``None`` if it is absent.
    """
    value = node.attrs.get(key)
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return value


def _int_attr(node: h5py.Group, key: str) -> int | None:
    """Return an integer-valued HDF5 attribute, or ``None`` if unset.

    ``bin-size`` is written as the string ``"null"`` for variable-width bins,
    so string sentinels are treated as "absent" rather than as an error.

    Args:
        node: HDF5 file or group carrying the attribute.
        key: Attribute name.

    Returns:
        The attribute as an ``int``, or ``None`` if absent or explicitly null.

    Raises:
        MetaCoolerFormatError: If the attribute is present but not an integer.
    """
    value = _attr(node, key)
    if value is None:
        return None
    if isinstance(value, str):
        if value.strip().lower() in ("", "null", "none", "nan"):
            return None
        try:
            return int(value)
        except ValueError:
            raise MetaCoolerFormatError(
                f"attrs[{key!r}] must be an integer, got {value!r}"
            ) from None
    if isinstance(value, (bool, np.bool_)):
        raise MetaCoolerFormatError(f"attrs[{key!r}] must be an integer, got {value!r}")
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)) and float(value).is_integer():
        return int(value)
    raise MetaCoolerFormatError(f"attrs[{key!r}] must be an integer, got {value!r}")


def _table_length(group: h5py.Group, name: str) -> int:
    """Return the shared row count of an HDF5 table group.

    Every dataset under a table group is a column of the same table, so all of
    them must have the same length.  Without this check a truncated column
    (e.g. a ``/pixels/count`` that is shorter than ``/pixels/bin1_id``) passes
    validation and silently mis-pairs counts with coordinates.

    Only dataset *shapes* are read, so the cost is O(n_columns).

    Args:
        group: HDF5 group holding one dataset per column.
        name: Group name, used in the error message.

    Returns:
        The common column length, or ``0`` if the group holds no datasets.

    Raises:
        MetaCoolerFormatError: If two columns have different lengths.
    """
    for key in group:
        if not isinstance(group[key], h5py.Dataset):
            # A column name containing '/' becomes a nested group when written,
            # and cooler -- which reads every member of /chroms, i.e. /contigs,
            # as a column -- then fails with an AttributeError on open.
            raise MetaCoolerFormatError(
                f"/{name}/{key} is a group, not a column; every member of a "
                "table group must be a dataset (a column name containing '/' "
                "is written as a nested group)"
            )
    lengths = {key: len(group[key]) for key in group if group[key].ndim > 0}
    if not lengths:
        return 0
    if len(set(lengths.values())) > 1:
        detail = ", ".join(f"{k}={v}" for k, v in sorted(lengths.items()))
        raise MetaCoolerFormatError(
            f"/{name} columns have unequal lengths ({detail}); every column of a "
            "table must have one row per record"
        )
    return next(iter(lengths.values()))


def _check_offset_array(
    values: np.ndarray, name: str, expected_len: int, total: int
) -> None:
    """Validate the universal invariants of a CSR-style offset array.

    An offset array must have exactly ``expected_len`` entries, start at 0, end
    at *total*, and never decrease.  ``bin1_offset`` in particular is the most
    load-bearing index in the format — every range query walks it — yet it was
    previously only checked at its two endpoints.  ``np.diff`` makes the full
    check O(len(values)).

    Args:
        values: The offset array, as int64.
        name: Dataset name, used in error messages.
        expected_len: Required number of entries.
        total: Required value of the final entry.

    Raises:
        MetaCoolerFormatError: If any invariant is violated.
    """
    if len(values) != expected_len:
        raise MetaCoolerFormatError(f"{name} length ({len(values)}) != {expected_len}")
    if len(values) == 0:
        return
    if int(values[0]) != 0 or int(values[-1]) != total:
        raise MetaCoolerFormatError(
            f"{name} endpoints ({int(values[0])}, {int(values[-1])}) "
            f"do not bracket the table (0, {total})"
        )
    deltas = np.diff(values)
    if np.any(deltas < 0):
        bad = int(np.argmax(deltas < 0))
        raise MetaCoolerFormatError(
            f"{name} is not non-decreasing: {name}[{bad}]={int(values[bad])} > "
            f"{name}[{bad + 1}]={int(values[bad + 1])}"
        )


def _check_offset_ends(
    ds: h5py.Dataset, name: str, expected_len: int, total: int
) -> None:
    """The O(1) part of :func:`_check_offset_array`: length and both endpoints.

    Reads two elements, not the array, so it is what an open can afford on a
    file whose ``bin1_offset`` has millions of entries.

    Raises:
        MetaCoolerFormatError: If the length or an endpoint is wrong.
    """
    if len(ds) != expected_len:
        raise MetaCoolerFormatError(f"{name} length ({len(ds)}) != {expected_len}")
    if len(ds) == 0:
        return
    first, last = int(ds[0]), int(ds[len(ds) - 1])
    if first != 0 or last != total:
        raise MetaCoolerFormatError(
            f"{name} endpoints ({first}, {last}) do not bracket the table (0, {total})"
        )


#: The optional group of the clustering rounds (see docs/format.md#clusters),
#: the columns metacooler requires in each of its two tables, and its indexes:
#: the members of each cluster (``cluster_offset``), and the clusters of each
#: contig (``contig_offset`` into ``contig_clusters``).
CLUSTERS_GROUP = "clusters"
CLUSTER_TABLE_COLUMNS = ("round", "name", "parent", "n_contigs", "length")
CLUSTER_MEMBER_COLUMNS = ("cluster_id", "contig_id")
CLUSTER_INDEXES = ("cluster_offset", "contig_offset", "contig_clusters")
#: The column ``MetaCooler.clusters`` computes from the map's genomes, after
#: ``round``, ``name``, ``parent_round``, ``parent``, ``n_contigs`` and
#: ``length``: never stored.
CLUSTER_GENOME_COLUMN = "genome"
CLUSTER_VIEW_GENOME_POSITION = 6
#: How ``dump -t clusters`` names a cluster's ``name``: ``cluster``, as
#: ``dump -t members`` does.
CLUSTER_DUMP_KEYS = {"name": "cluster"}
#: Names no tool column of ``/clusters/table`` may take: the columns
#: ``MetaCooler.clusters`` computes (the genome, and the parent's round), and
#: the key ``dump`` names a cluster by.
CLUSTER_RESERVED_COLUMNS = (CLUSTER_GENOME_COLUMN, "parent_round", "cluster")
#: The key of a round's entry (``/clusters`` ``rounds``) that marks a curation
#: round, ``true``: one the user made or brought rather than a tool's run --
#: ``metacooler reassign`` records one per reassignment, ``metacooler clusters
#: add`` adds one from a table. A tool that writes its run's rounds
#: (``write_clusters``) keeps them.
CURATION_KEY = "curation"


def is_curation(entry: Mapping[str, object]) -> bool:
    """Whether the round *entry* (of ``/clusters`` ``rounds``) is a curation
    round (:data:`CURATION_KEY`)."""
    return entry.get(CURATION_KEY) is True


def cluster_rounds(clusters: h5py.Group) -> list[dict]:
    """The ``@rounds`` attribute of a ``/clusters`` group, checked.

    Args:
        clusters: The ``/clusters`` group.

    Returns:
        One dict per round, in order, each with a ``name``.

    Raises:
        MetaCoolerFormatError: If the attribute is missing, is not a JSON list
            of objects, or a round's name is missing, empty, repeated or not
            ASCII.
    """
    raw = clusters.attrs.get("rounds")
    if raw is None:
        raise MetaCoolerFormatError("/clusters has no 'rounds' attribute")
    if isinstance(raw, bytes):
        raw = raw.decode("utf-8")
    try:
        rounds = json.loads(raw)
    except (TypeError, ValueError) as exc:
        raise MetaCoolerFormatError(
            f"/clusters attrs['rounds'] is not JSON: {exc}"
        ) from exc
    if not isinstance(rounds, list) or not all(
        isinstance(r, dict) and isinstance(r.get("name"), str) and r["name"]
        for r in rounds
    ):
        raise MetaCoolerFormatError(
            "/clusters attrs['rounds'] must be a list of objects, each with a "
            "non-empty 'name'"
        )
    names = [r["name"] for r in rounds]
    if len(set(names)) != len(names):
        raise MetaCoolerFormatError("/clusters round names are not unique")
    if not all(name.isascii() for name in names):
        raise MetaCoolerFormatError("/clusters round names must be ASCII")
    return rounds


def _check_clusters_structure(clusters: h5py.Group, n_contigs: int) -> None:
    """The O(n_columns) checks of a ``/clusters`` group (see :func:`validate`).

    Args:
        clusters: The ``/clusters`` group.
        n_contigs: Rows of ``/contigs``.

    A group that records the digests of the contigs (:func:`recorded_digests`)
    and indexes another number of them is not refused: it no longer matches
    the map (:func:`unmatched_groups`).

    Raises:
        MetaCoolerFormatError: If a table, a column or an index is missing,
            the columns of a table have unequal lengths, ``cluster_offset``
            does not bracket the members or ``contig_offset`` the contigs'
            clusters, ``contig_clusters`` is not as long as the members, or
            ``digests`` is malformed.
    """
    cluster_rounds(clusters)
    recorded_digests(clusters, f"/{CLUSTERS_GROUP}", CLUSTER_DIGESTS)
    table = clusters.get("table")
    for name in CLUSTER_RESERVED_COLUMNS:
        if isinstance(table, h5py.Group) and name in table:
            raise MetaCoolerFormatError(
                f"/clusters/table/{name} is reserved: genome and parent_round "
                "are computed when the map is read, and cluster is the name "
                "dump gives a cluster's name, so none of them is stored"
            )
    lengths = {}
    for table, columns in (
        ("table", CLUSTER_TABLE_COLUMNS),
        ("members", CLUSTER_MEMBER_COLUMNS),
    ):
        if not isinstance(clusters.get(table), h5py.Group):
            raise MetaCoolerFormatError(f"Missing group: /clusters/{table}")
        for column in columns:
            if column not in clusters[table]:
                raise MetaCoolerFormatError(
                    f"Missing column in /clusters/{table}: {column}"
                )
        lengths[table] = _table_length(clusters[table], f"clusters/{table}")
    indexes = clusters.get("indexes")
    for name in CLUSTER_INDEXES:
        if not isinstance(indexes, h5py.Group) or name not in indexes:
            raise MetaCoolerFormatError(f"Missing index: /clusters/indexes/{name}")
    assert isinstance(indexes, h5py.Group)  # each index was found in it
    _check_offset_ends(
        indexes["cluster_offset"],
        "cluster_offset",
        lengths["table"] + 1,
        lengths["members"],
    )
    if len(indexes["contig_clusters"]) != lengths["members"]:
        raise MetaCoolerFormatError(
            f"/clusters/indexes/contig_clusters has {len(indexes['contig_clusters'])} "
            f"rows, not one per member ({lengths['members']})"
        )
    if len(indexes["contig_offset"]) != n_contigs + 1 and recorded_digests(
        clusters, f"/{CLUSTERS_GROUP}", CLUSTER_DIGESTS
    ):
        # Written for other contigs: its digest says it no longer matches the
        # map, which does not show it (unmatched_groups).
        return
    _check_offset_ends(
        indexes["contig_offset"], "contig_offset", n_contigs + 1, lengths["members"]
    )


def _check_clusters(
    clusters: h5py.Group, n_contigs: int, contig_lengths: np.ndarray
) -> None:
    """The full check of a ``/clusters`` group (see docs/format.md#clusters).

    Args:
        clusters: The ``/clusters`` group, structurally checked already.
        n_contigs: Rows of ``/contigs``.
        contig_lengths: ``/contigs/length``, as int64.

    Raises:
        MetaCoolerFormatError: If a round index, a parent, a cluster id or a
            contig id is out of range; the rows are not grouped by round in
            the order of ``@rounds``; a name repeats within its round or is not
            ASCII; a parent is not of an earlier round; the members are not
            strictly sorted by ``(cluster_id, contig_id)``; ``cluster_offset``,
            ``n_contigs`` or ``length`` does not match the members; or
            ``contig_offset`` and ``contig_clusters`` are not the members
            ordered by contig.
    """
    n_rounds = len(cluster_rounds(clusters))
    table, members = clusters["table"], clusters["members"]
    for group, columns in (
        (table, ("round", "parent", "n_contigs", "length")),
        (members, CLUSTER_MEMBER_COLUMNS),
        (clusters["indexes"], CLUSTER_INDEXES),
    ):
        for column in columns:
            if group[column].dtype.kind not in "iu":
                raise MetaCoolerFormatError(
                    f"{group.name}/{column} must hold integers, not "
                    f"{group[column].dtype}"
                )
    if table["name"].dtype.kind not in "SO" or (
        table["name"].dtype.kind == "O"
        and h5py.check_string_dtype(table["name"].dtype) is None
    ):
        raise MetaCoolerFormatError(
            f"/clusters/table/name must hold text, not {table['name'].dtype}"
        )
    rounds = np.asarray(table["round"][()]).astype(np.int64)
    n_clusters = len(rounds)
    if n_clusters and (np.min(rounds) < 0 or np.max(rounds) >= n_rounds):
        raise MetaCoolerFormatError(
            f"/clusters/table/round values out of range [0, {n_rounds})"
        )
    if np.any(np.diff(rounds) < 0):
        raise MetaCoolerFormatError(
            "/clusters/table rows are not grouped by round, in the order of "
            "attrs['rounds']"
        )
    names = [
        name.decode("utf-8", "replace") if isinstance(name, bytes) else str(name)
        for name in table["name"][()]
    ]
    if not all(name and name.isascii() for name in names):
        raise MetaCoolerFormatError(
            "/clusters/table/name must be non-empty ASCII strings"
        )
    if len(set(zip(rounds.tolist(), names, strict=True))) != n_clusters:
        raise MetaCoolerFormatError(
            "/clusters/table names are not unique within their round"
        )
    parents = np.asarray(table["parent"][()]).astype(np.int64)
    if n_clusters and (np.min(parents) < -1 or np.max(parents) >= n_clusters):
        raise MetaCoolerFormatError(
            f"/clusters/table/parent values out of range [-1, {n_clusters})"
        )
    has_parent = parents >= 0
    if np.any(rounds[parents[has_parent]] >= rounds[has_parent]):
        raise MetaCoolerFormatError(
            "/clusters/table/parent must be a cluster of an earlier round"
        )

    cluster_ids = np.asarray(members["cluster_id"][()]).astype(np.int64)
    contig_ids = np.asarray(members["contig_id"][()]).astype(np.int64)
    n_members = len(cluster_ids)
    if n_members:
        if np.min(cluster_ids) < 0 or np.max(cluster_ids) >= n_clusters:
            raise MetaCoolerFormatError(
                f"/clusters/members/cluster_id values out of range [0, {n_clusters})"
            )
        if np.min(contig_ids) < 0 or np.max(contig_ids) >= n_contigs:
            raise MetaCoolerFormatError(
                f"/clusters/members/contig_id values out of range [0, {n_contigs})"
            )
        key = cluster_ids * n_contigs + contig_ids
        if np.any(np.diff(key) <= 0):
            raise MetaCoolerFormatError(
                "/clusters/members are not sorted by (cluster_id, contig_id), or "
                "a (cluster_id, contig_id) pair is repeated"
            )
    offsets = np.asarray(clusters["indexes"]["cluster_offset"][()]).astype(np.int64)
    _check_offset_array(offsets, "cluster_offset", n_clusters + 1, n_members)
    counts = np.bincount(cluster_ids, minlength=n_clusters)
    expected = np.zeros(n_clusters + 1, dtype=np.int64)
    expected[1:] = np.cumsum(counts)
    if not np.array_equal(offsets, expected):
        raise MetaCoolerFormatError(
            "/clusters/indexes/cluster_offset is inconsistent with the members"
        )
    if not np.array_equal(np.asarray(table["n_contigs"][()]).astype(np.int64), counts):
        raise MetaCoolerFormatError(
            "/clusters/table/n_contigs does not match the members"
        )
    lengths = np.bincount(
        cluster_ids,
        weights=contig_lengths[contig_ids].astype(np.float64),
        minlength=n_clusters,
    ).astype(np.int64)
    if not np.array_equal(np.asarray(table["length"][()]).astype(np.int64), lengths):
        raise MetaCoolerFormatError(
            "/clusters/table/length does not match the lengths of the members"
        )
    # The members transposed: the clusters of each contig, in cluster order
    # (a stable sort of the members, which are in cluster order already).
    contig_offset = np.asarray(clusters["indexes"]["contig_offset"][()]).astype(
        np.int64
    )
    _check_offset_array(contig_offset, "contig_offset", n_contigs + 1, n_members)
    expected = np.zeros(n_contigs + 1, dtype=np.int64)
    expected[1:] = np.cumsum(np.bincount(contig_ids, minlength=n_contigs))
    if not np.array_equal(contig_offset, expected):
        raise MetaCoolerFormatError(
            "/clusters/indexes/contig_offset is inconsistent with the members"
        )
    by_contig = cluster_ids[np.argsort(contig_ids, kind="stable")]
    stored = np.asarray(clusters["indexes"]["contig_clusters"][()]).astype(np.int64)
    if not np.array_equal(stored, by_contig):
        raise MetaCoolerFormatError(
            "/clusters/indexes/contig_clusters is not the members' cluster ids "
            "ordered by contig, then cluster"
        )


#: The optional group of a map's dendrograms (see docs/format.md#dendrograms):
#: the hierarchical clusterings of its genomes and of each genome's contigs,
#: the columns of its three tables, and its two indexes: the leaves
#: (``leaf_offset``) and the merges (``merge_offset``) of each dendrogram.
DENDROGRAMS_GROUP = "dendrograms"
DENDROGRAM_TABLE_COLUMNS = ("level", "genome", "n_leaves")
DENDROGRAM_LEAF_COLUMNS = ("dendrogram_id", "unit")
DENDROGRAM_MERGE_COLUMNS = ("dendrogram_id", "left", "right", "height", "size")
DENDROGRAM_INDEXES = ("leaf_offset", "merge_offset")
#: ``table/genome`` of the dendrogram of the genomes, whose leaves are no
#: genome's contigs.
NO_GENOME = -1


def dendrogram_attributes(group: h5py.Group) -> tuple[dict, list[str]]:
    """The ``@parameters`` and ``@depends_on`` of a ``/dendrograms`` group.

    Args:
        group: The ``/dendrograms`` group.

    Returns:
        The parameters of the run that computed the dendrograms (a dict), and
        what they were computed from: ``pixels``, ``genome_id``,
        ``contigs/<column>`` and ``bins/<weight>`` entries.

    Raises:
        MetaCoolerFormatError: If either attribute is missing, the parameters
            are not a JSON object, or ``depends_on`` is not a list of text.
    """
    raw = _attr(group, "parameters")
    if raw is None:
        raise MetaCoolerFormatError("/dendrograms has no 'parameters' attribute")
    try:
        parameters = json.loads(str(raw))
    except ValueError as exc:
        raise MetaCoolerFormatError(
            f"/dendrograms attrs['parameters'] is not JSON: {exc}"
        ) from exc
    if not isinstance(parameters, dict):
        raise MetaCoolerFormatError(
            "/dendrograms attrs['parameters'] must be a JSON object"
        )
    depends = group.attrs.get("depends_on")
    if depends is None:
        raise MetaCoolerFormatError("/dendrograms has no 'depends_on' attribute")
    if isinstance(depends, (str, bytes)):
        depends = [depends]
    entries = [
        value.decode("utf-8") if isinstance(value, bytes) else value
        for value in np.atleast_1d(np.asarray(depends, dtype=object)).tolist()
    ]
    if not all(isinstance(value, str) and value for value in entries):
        raise MetaCoolerFormatError(
            "/dendrograms attrs['depends_on'] must be a list of non-empty text"
        )
    return parameters, entries


def _check_dendrograms_structure(group: h5py.Group) -> None:
    """The O(n_columns) checks of a ``/dendrograms`` group (see :func:`validate`).

    Args:
        group: The ``/dendrograms`` group.

    Raises:
        MetaCoolerFormatError: If an attribute, a table, a column or an index
            is missing, ``digests`` is malformed, the columns of a table have
            unequal lengths, or an index is not one entry longer than the
            table of dendrograms and does not bracket its own table.
    """
    dendrogram_attributes(group)
    recorded_digests(group, f"/{DENDROGRAMS_GROUP}", DENDROGRAM_DIGESTS)
    lengths = {}
    for table, columns in (
        ("table", DENDROGRAM_TABLE_COLUMNS),
        ("leaves", DENDROGRAM_LEAF_COLUMNS),
        ("merges", DENDROGRAM_MERGE_COLUMNS),
    ):
        if not isinstance(group.get(table), h5py.Group):
            raise MetaCoolerFormatError(f"Missing group: /dendrograms/{table}")
        for column in columns:
            if column not in group[table]:
                raise MetaCoolerFormatError(
                    f"Missing column in /dendrograms/{table}: {column}"
                )
        lengths[table] = _table_length(group[table], f"dendrograms/{table}")
    indexes = group.get("indexes")
    for name in DENDROGRAM_INDEXES:
        if not isinstance(indexes, h5py.Group) or name not in indexes:
            raise MetaCoolerFormatError(f"Missing index: /dendrograms/indexes/{name}")
    assert isinstance(indexes, h5py.Group)  # each index was found in it
    for name, table in (("leaf_offset", "leaves"), ("merge_offset", "merges")):
        _check_offset_ends(indexes[name], name, lengths["table"] + 1, lengths[table])


def _check_dendrograms(
    group: h5py.Group, genome_ids: np.ndarray, n_genomes: int
) -> None:
    """The full check of a ``/dendrograms`` group (see docs/format.md#dendrograms).

    The merges of each dendrogram must be a linkage of its leaves, monotone,
    its leaves stored in the order it is drawn (:func:`linkage_problem`).

    Args:
        group: The ``/dendrograms`` group, structurally checked already.
        genome_ids: ``/contigs/genome_id``, as int64.
        n_genomes: Rows of ``/genomes``.

    Raises:
        MetaCoolerFormatError: If a column is not of its type; a level is
            neither ``genome`` nor ``contig``, or comes with the wrong
            ``genome``; there is more than one dendrogram of the genomes, it
            is not the first, or the dendrograms of contigs are not in
            ascending genome order, each genome once; a dendrogram has fewer
            than two leaves; an index does not match ``n_leaves``; a row is
            filed under another dendrogram than its index says; a leaf is not
            a row of ``/genomes`` (or ``/contigs``, of the dendrogram's
            genome) or is repeated; or the merges of a dendrogram are not a
            valid, monotone linkage of its leaves in the stored order.
    """
    table, leaves, merges = group["table"], group["leaves"], group["merges"]
    integers = (
        (table, ("genome", "n_leaves")),
        (leaves, DENDROGRAM_LEAF_COLUMNS),
        (merges, ("dendrogram_id", "left", "right", "size")),
        (group["indexes"], DENDROGRAM_INDEXES),
    )
    for node, columns in integers:
        for column in columns:
            if node[column].dtype.kind not in "iu":
                raise MetaCoolerFormatError(
                    f"{node.name}/{column} must hold integers, not {node[column].dtype}"
                )
    if merges["height"].dtype.kind != "f":
        raise MetaCoolerFormatError(
            f"/dendrograms/merges/height must hold floats, not {merges['height'].dtype}"
        )
    levels = [
        value.decode("utf-8", "replace") if isinstance(value, bytes) else str(value)
        for value in table["level"][()]
    ]
    unknown = sorted(set(levels) - {"genome", "contig"})
    if unknown:
        raise MetaCoolerFormatError(
            f"/dendrograms/table/level must be 'genome' or 'contig', got {unknown[0]!r}"
        )
    is_genome = np.array([level == "genome" for level in levels], dtype=bool)
    genomes = np.asarray(table["genome"][()]).astype(np.int64)
    n_dendrograms = len(levels)
    if np.count_nonzero(is_genome) > 1 or (is_genome.any() and not is_genome[0]):
        raise MetaCoolerFormatError(
            "/dendrograms holds one dendrogram of the genomes at most, as its first row"
        )
    if np.any(genomes[is_genome] != NO_GENOME):
        raise MetaCoolerFormatError(
            f"/dendrograms/table/genome is {NO_GENOME} for the dendrogram of the "
            "genomes"
        )
    of_contigs = genomes[~is_genome]
    if of_contigs.size and (np.min(of_contigs) < 0 or np.max(of_contigs) >= n_genomes):
        raise MetaCoolerFormatError(
            f"/dendrograms/table/genome values out of range [0, {n_genomes})"
        )
    if np.any(np.diff(of_contigs) <= 0):
        raise MetaCoolerFormatError(
            "/dendrograms holds the dendrograms of contigs in ascending genome "
            "order, one per genome at most"
        )
    sizes = np.asarray(table["n_leaves"][()]).astype(np.int64)
    if np.any(sizes < 2):
        raise MetaCoolerFormatError(
            "/dendrograms/table/n_leaves must be at least 2: a dendrogram has two "
            "leaves or more"
        )
    indexes = group["indexes"]
    leaf_offset = np.asarray(indexes["leaf_offset"][()]).astype(np.int64)
    merge_offset = np.asarray(indexes["merge_offset"][()]).astype(np.int64)
    for name, offsets, counts in (
        ("leaf_offset", leaf_offset, sizes),
        ("merge_offset", merge_offset, sizes - 1),
    ):
        expected = np.zeros(n_dendrograms + 1, dtype=np.int64)
        expected[1:] = np.cumsum(counts)
        if not np.array_equal(offsets, expected):
            raise MetaCoolerFormatError(
                f"/dendrograms/indexes/{name} is inconsistent with table/n_leaves"
            )
    owners = np.arange(n_dendrograms, dtype=np.int64)
    for node, offsets, counts in (
        (leaves, leaf_offset, sizes),
        (merges, merge_offset, sizes - 1),
    ):
        stored = np.asarray(node["dendrogram_id"][()]).astype(np.int64)
        if not np.array_equal(stored, np.repeat(owners, counts)):
            raise MetaCoolerFormatError(
                f"{node.name}/dendrogram_id does not match the dendrograms' rows "
                f"({offsets[-1]} expected, dendrogram by dendrogram)"
            )
    units = np.asarray(leaves["unit"][()]).astype(np.int64)
    n_contigs = len(genome_ids)
    whose = np.repeat(owners, sizes)
    leaf_is_genome = is_genome[whose]
    bounds = np.where(leaf_is_genome, n_genomes, n_contigs)
    if units.size and (np.min(units) < 0 or np.any(units >= bounds)):
        raise MetaCoolerFormatError(
            "/dendrograms/leaves/unit values out of range: a row of /genomes in "
            "the dendrogram of the genomes, of /contigs in a genome's"
        )
    contig_leaf = ~leaf_is_genome
    if np.any(genome_ids[units[contig_leaf]] != genomes[whose[contig_leaf]]):
        raise MetaCoolerFormatError(
            "/dendrograms holds a dendrogram of a genome with a contig of another "
            "genome: dendrograms are computed from the contig-to-genome "
            "assignment, and a reassignment drops them"
        )
    key = whose * (max(n_genomes, n_contigs) + 1) + units
    if _has_duplicates(key):
        raise MetaCoolerFormatError(
            "/dendrograms/leaves repeats a unit within a dendrogram"
        )
    left, right, size = (
        np.asarray(merges[column][()]).astype(np.int64)
        for column in ("left", "right", "size")
    )
    height = np.asarray(merges["height"][()]).astype(np.float64)
    problem = linkage_problem(sizes, left, right, height, size)
    if problem is not None:
        row, what = problem
        name = "of the genomes" if is_genome[row] else f"of genome {genomes[row]}"
        raise MetaCoolerFormatError(f"/dendrograms: the dendrogram {name} {what}")


def linkage_problem(
    n_leaves: np.ndarray,
    left: np.ndarray,
    right: np.ndarray,
    height: np.ndarray,
    size: np.ndarray,
    *,
    drawn: bool = True,
) -> tuple[int, str] | None:
    """What is wrong, if anything, with the merges of a run of dendrograms.

    Each dendrogram's merges must be a linkage of its leaves as scipy draws
    one (``Z``, its leaves numbered ``0`` to ``n - 1`` and the merge of row
    ``r`` numbered ``n + r``), checked in a few passes over every merge of
    every dendrogram at once: each merge joins two nodes made before it, no
    node is merged twice, each merge holds as many leaves as its two children
    and is no lower than either, and -- unless *drawn* is false -- the leaves
    are numbered in the order the dendrogram is drawn (each merge's left
    child's leaves just before its right child's: ``leaves_list(Z)`` is
    ``0, 1, ..., n - 1``). scipy's ``is_valid_linkage`` checks less: nothing
    of a dendrogram of two leaves, and no size.

    Args:
        n_leaves: The leaves of each dendrogram, two or more.
        left: The left child of each merge, dendrogram after dendrogram, a
            node of its own dendrogram.
        right: The right child of each merge.
        height: The height of each merge.
        size: How many leaves each merge holds.
        drawn: Check that the leaves are in drawing order.

    Returns:
        ``(dendrogram, what)``: the first dendrogram found wrong, and what is
        wrong with it, completing "the dendrogram ..."; ``None`` when nothing
        is.
    """
    n_leaves = np.asarray(n_leaves, dtype=np.int64)
    n_merges = n_leaves - 1
    merge_offset = np.zeros(len(n_leaves) + 1, dtype=np.int64)
    merge_offset[1:] = np.cumsum(n_merges)
    owner = np.repeat(np.arange(len(n_leaves)), n_merges)
    n = n_leaves[owner]
    row = np.arange(len(owner)) - merge_offset[owner]
    children = np.stack([left, right]).astype(np.int64)

    def first(bad: np.ndarray) -> int:
        return int(owner[np.flatnonzero(bad)[0]])

    bad = ((children < 0) | (children >= n + row)).any(axis=0)
    if bad.any():
        return first(bad), "merges a node it does not have, or before it is made"
    # Every node but the root once, as a number unique to its dendrogram.
    node_offset = np.zeros(len(n_leaves) + 1, dtype=np.int64)
    node_offset[1:] = np.cumsum(2 * n_leaves - 1)
    nodes = node_offset[owner] + children
    order = np.argsort(nodes, axis=None, kind="stable")
    flat = nodes.ravel()[order]
    twice = np.flatnonzero(flat[1:] == flat[:-1])
    if twice.size:
        # A position of the flattened (2, merges) array: its merge is the column.
        return int(owner[order[twice[0]] % len(owner)]), "merges a node twice"
    is_leaf = children < n
    merge_row = np.where(is_leaf, 0, merge_offset[owner] + children - n)
    child_size = np.where(is_leaf, 1, np.asarray(size, dtype=np.int64)[merge_row])
    bad = np.asarray(size, dtype=np.int64) != child_size.sum(axis=0)
    if bad.any():
        return first(bad), "has a merge that does not hold its children's leaves"
    height = np.asarray(height, dtype=np.float64)
    bad = ~np.isfinite(height) | (height < 0)
    if bad.any():
        return first(bad), "has a merge of no finite, positive height"
    child_height = np.where(is_leaf, 0.0, height[merge_row])
    bad = height < child_height.max(axis=0)
    if bad.any():
        return first(bad), "has a merge lower than one of its children"
    if not drawn or not len(owner):
        return None
    # The leftmost leaf under every node, by pointer jumping: each merge
    # points at its left child, each leaf at itself, and the pointers are
    # followed until they stand still -- a pass per doubling of the depth.
    pointer = np.arange(node_offset[-1])
    pointer[node_offset[owner] + n + row] = nodes[0]
    while True:
        jumped = pointer[pointer]
        if np.array_equal(jumped, pointer):
            break
        pointer = jumped
    leftmost = pointer - np.repeat(node_offset[:-1], 2 * n_leaves - 1)
    lo = leftmost[nodes]
    bad = lo[1] != lo[0] + child_size[0]
    if bad.any():
        return first(bad), (
            "is not stored in the order it is drawn (each merge's left child's "
            "leaves, then its right child's)"
        )
    return None


#: The optional group of a map's link sets (see docs/format.md#links): one
#: subgroup per set, each a table of links between units of the map -- its
#: genomes, its contigs, or the clusters of one clustering round -- and the
#: columns metacooler requires in each set's table.
LINKS_GROUP = "links"
LINK_TABLE_COLUMNS = ("source", "target")
#: The optional dataset of a link set that lists the units of its source
#: end (of its one end, undirected) whose links an edit dropped: the set
#: says nothing of them (see docs/format.md#links).
LINK_UNRESOLVED = "unresolved"
#: The ends of a link set: what the ids of ``table/source`` and
#: ``table/target`` are rows of.  A round's clusters are numbered within the
#: round, from 0, in the order ``/clusters/table`` holds them.
LINK_END_GENOMES = "genomes"
LINK_END_CONTIGS = "contigs"
#: The prefix of an end, and of a ``depends_on`` entry, naming a clustering
#: round: ``clusters/<round>``.
LINK_ROUND_PREFIX = "clusters/"


class LinkSetAttributes(NamedTuple):
    """The attributes of a link set, checked (see :func:`link_set_attributes`)."""

    #: What the ids of ``table/source`` and ``table/target`` are rows of, each
    #: ``genomes``, ``contigs`` or ``clusters/<round>``.
    ends: tuple[str, str]
    #: Whether a link goes from its source to its target; an undirected set
    #: stores each link once, its source no greater than its target.
    directed: bool
    #: What the links were found from, as a dendrogram's ``depends_on`` says
    #: it, and ``clusters/<round>`` entries.
    depends_on: list[str]
    #: How they were found: a JSON object.
    parameters: dict
    #: For each end, the digest of what its ids were rows of when the set was
    #: written (:func:`link_end_digest`).
    digests: dict[str, str]


def link_end_round(end: str) -> str | None:
    """The round an end of a link set names (``clusters/<round>``), or ``None``
    for the genomes or the contigs."""
    if end.startswith(LINK_ROUND_PREFIX):
        return end[len(LINK_ROUND_PREFIX) :]
    return None


def _is_link_end(end: object) -> bool:
    """Whether *end* names what an end of a link set may be rows of."""
    if not isinstance(end, str):
        return False
    return end in (LINK_END_GENOMES, LINK_END_CONTIGS) or bool(link_end_round(end))


def implied_link_depends(ends: Sequence[str]) -> list[str]:
    """The ``depends_on`` entries the ends of a link set imply: ``genome_id``
    for the genomes, whose rows the assignment makes, and ``clusters/<round>``
    for the clusters of a round."""
    implied = []
    for end in ends:
        entry = "genome_id" if end == LINK_END_GENOMES else end
        if end != LINK_END_CONTIGS and entry not in implied:
            implied.append(entry)
    return implied


def _link_set_path(group: h5py.Group) -> str:
    """A link set's path in its map, for an error message."""
    return f"/{LINKS_GROUP}/{group.name.rsplit('/', 1)[-1]}"


def _json_object_attr(group: h5py.Group, key: str, path: str) -> dict:
    """A JSON object stored as a text attribute of *group*, checked."""
    raw = _attr(group, key)
    if raw is None:
        raise MetaCoolerFormatError(f"{path} has no {key!r} attribute")
    try:
        value = json.loads(str(raw))
    except ValueError as exc:
        raise MetaCoolerFormatError(
            f"{path} attrs[{key!r}] is not JSON: {exc}"
        ) from exc
    if not isinstance(value, dict):
        raise MetaCoolerFormatError(f"{path} attrs[{key!r}] must be a JSON object")
    return value


def _text_list_attr(group: h5py.Group, key: str, path: str) -> list:
    """A list-of-text attribute of *group*, decoded (not checked further)."""
    raw = group.attrs.get(key)
    if raw is None:
        raise MetaCoolerFormatError(f"{path} has no {key!r} attribute")
    if isinstance(raw, (str, bytes)):
        raw = [raw]
    return [
        value.decode("utf-8") if isinstance(value, bytes) else value
        for value in np.atleast_1d(np.asarray(raw, dtype=object)).tolist()
    ]


def _check_genome_columns(group: h5py.Group) -> None:
    """The columns of ``/genomes`` that say what they are (see
    docs/format.md#results-and-labels and docs/format.md#fingerprints): a
    ``label`` attribute is a boolean, and the ``fingerprint`` column holds
    unsigned 64-bit integers.

    Args:
        group: ``/genomes``.

    Raises:
        MetaCoolerFormatError: If a column's ``label`` is not a boolean, or
            ``fingerprint`` is not ``uint64``.
    """
    for name, column in group.items():
        if LABEL_ATTR not in column.attrs:
            continue
        value = np.asarray(column.attrs[LABEL_ATTR])
        if (
            value.size != 1
            or value.dtype.kind not in "biu"
            or value.item()
            not in (
                0,
                1,
            )
        ):
            raise MetaCoolerFormatError(
                f"/genomes/{name} attrs[{LABEL_ATTR!r}] must be a boolean, got "
                f"{column.attrs[LABEL_ATTR]!r}"
            )
    if GENOME_FINGERPRINT in group:
        dtype = group[GENOME_FINGERPRINT].dtype
        if dtype != np.uint64:
            raise MetaCoolerFormatError(
                f"/genomes/{GENOME_FINGERPRINT} must hold uint64 values, got {dtype}"
            )


def link_set_attributes(group: h5py.Group) -> LinkSetAttributes:
    """The attributes of a link set, a subgroup of ``/links``, checked.

    Args:
        group: The set's group.

    Returns:
        Its ends, whether it is directed, what it depends on, its parameters
        and its digests.

    Raises:
        MetaCoolerFormatError: If an attribute is missing or is not what
            docs/format.md#links says: two ends, each ``genomes``,
            ``contigs`` or ``clusters/<round>``, the same two for an
            undirected set; a boolean ``directed``; a ``depends_on`` list of
            text naming at least what the ends imply (``genome_id``,
            ``clusters/<round>``); JSON ``parameters``; and JSON ``digests``,
            a non-empty text for each end and nothing else.
    """
    path = _link_set_path(group)
    ends = _text_list_attr(group, "ends", path)
    if len(ends) != 2 or not all(_is_link_end(end) for end in ends):
        raise MetaCoolerFormatError(
            f"{path} attrs['ends'] must be two of 'genomes', 'contigs' and "
            f"'clusters/<round>', got {ends!r}"
        )
    directed = group.attrs.get("directed")
    if not isinstance(directed, (bool, np.bool_)):
        raise MetaCoolerFormatError(
            f"{path} attrs['directed'] must be a boolean, got {directed!r}"
        )
    if not directed and ends[0] != ends[1]:
        raise MetaCoolerFormatError(
            f"{path} is undirected, so its two ends must be the same: got "
            f"{ends[0]!r} and {ends[1]!r}"
        )
    depends = _text_list_attr(group, "depends_on", path)
    if not all(isinstance(value, str) and value for value in depends):
        raise MetaCoolerFormatError(
            f"{path} attrs['depends_on'] must be a list of non-empty text"
        )
    missing = [entry for entry in implied_link_depends(ends) if entry not in depends]
    if missing:
        raise MetaCoolerFormatError(
            f"{path} attrs['depends_on'] must name what its ends are made of: "
            f"it lacks {', '.join(map(repr, missing))}"
        )
    parameters = _json_object_attr(group, "parameters", path)
    digests = _json_object_attr(group, "digests", path)
    if set(digests) != set(ends) or not all(
        isinstance(value, str) and value for value in digests.values()
    ):
        raise MetaCoolerFormatError(
            f"{path} attrs['digests'] must hold a non-empty text for each of its "
            f"ends ({', '.join(dict.fromkeys(ends))}) and nothing else, got "
            f"the keys {sorted(digests)}"
        )
    return LinkSetAttributes(
        ends=(ends[0], ends[1]),
        directed=bool(directed),
        depends_on=depends,
        parameters=parameters,
        digests={str(key): str(value) for key, value in digests.items()},
    )


def _stored_names(node: h5py.Dataset) -> np.ndarray:
    """A name column, as an array of ``str``."""
    return np.asarray(_decode_text(node[()]), dtype=str)


def _round_rows(grp: h5py.Group, round: str) -> np.ndarray:
    """The rows of ``/clusters/table`` of the round *round* (none if the map
    has no such round)."""
    clusters = grp.get(CLUSTERS_GROUP)
    if not isinstance(clusters, h5py.Group):
        return np.zeros(0, dtype=np.int64)
    names = [entry["name"] for entry in cluster_rounds(clusters)]
    if round not in names:
        return np.zeros(0, dtype=np.int64)
    rounds = np.asarray(clusters["table"]["round"][()]).astype(np.int64)
    return np.flatnonzero(rounds == names.index(round))


def round_clusters(
    grp: h5py.Group, round: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The clusters of one round of a map, numbered within the round.

    Args:
        grp: The map's group.
        round: The round's name.

    Returns:
        ``(names, cluster, contig)``: the names of the round's clusters, in
        the order of ``/clusters/table``; and its members, as the cluster's
        number within the round and the contig's row of ``/contigs``, in the
        order of ``/clusters/members``.  Empty for a round the map does not
        hold.
    """
    rows = _round_rows(grp, round)
    if not rows.size:
        none = np.zeros(0, dtype=np.int64)
        return np.zeros(0, dtype=str), none, none
    clusters = grp[CLUSTERS_GROUP]
    names = _stored_names(clusters["table"]["name"])[rows]
    offsets = clusters["indexes"]["cluster_offset"]
    # A round's clusters are consecutive rows, and so are their members.
    lo, hi = int(offsets[int(rows[0])]), int(offsets[int(rows[-1]) + 1])
    members = clusters["members"]
    cluster = np.asarray(members["cluster_id"][lo:hi]).astype(np.int64) - rows[0]
    contig = np.asarray(members["contig_id"][lo:hi]).astype(np.int64)
    return names, cluster, contig


def link_end_names(grp: h5py.Group, end: str) -> np.ndarray:
    """The names of the units an end of a link set numbers, by id: the
    genomes, the contigs, or the clusters of a round of the map *grp*."""
    if end == LINK_END_GENOMES:
        return _stored_names(grp["genomes"]["name"])
    if end == LINK_END_CONTIGS:
        return _stored_names(grp["contigs"]["name"])
    round = link_end_round(end)
    if round is None:
        raise ValueError(f"Not an end of a link set: {end!r}")
    return round_clusters(grp, round)[0]


def link_end_size(grp: h5py.Group, end: str) -> int:
    """How many units an end of a link set numbers, in the map *grp*."""
    if end in (LINK_END_GENOMES, LINK_END_CONTIGS):
        return len(grp[end]["name"])
    round = link_end_round(end)
    if round is None:
        raise ValueError(f"Not an end of a link set: {end!r}")
    return len(_round_rows(grp, round))


def link_end_words(end: str) -> str:
    """An end of a link set, in words."""
    round = link_end_round(end)
    return f"the clusters of the round {round!r}" if round else f"the {end}"


def _nul_ended(names: np.ndarray) -> bytes:
    """*names*, each followed by a NUL byte, as UTF-8 (no name holds a NUL)."""
    if not len(names):
        return b""
    return ("\0".join(np.asarray(names, dtype=str).tolist()) + "\0").encode()


def link_end_digest(grp: h5py.Group, end: str) -> str:
    """The digest of what the ids of an end of a link set are rows of.

    The SHA-256, in hexadecimal, of the end's name and a NUL, the number of
    names below (as little-endian 64-bit integers), then:

    - ``genomes``: the name of each genome, in row order; the name of each
      contig, by name; and the genome row of each contig, by contig name
      (64-bit integers).  The genomes and their contigs: the same whatever
      the order of the contigs, another one once a genome is renamed, moves
      to another row, or a contig changes genome.
    - ``contigs``: the name of each contig, in row order.
    - ``clusters/<round>``: the name of each cluster of the round, in row
      order; the contig name of each member of the round, by cluster, then
      contig name; and the cluster of each, by its number within the round.

    Each name ends with a NUL, which no name holds.

    Args:
        grp: The map's group.
        end: ``genomes``, ``contigs`` or ``clusters/<round>``.

    Returns:
        The digest, in hexadecimal.
    """
    import hashlib

    contig_names = _stored_names(grp["contigs"]["name"])
    tail = b""
    if end == LINK_END_CONTIGS:
        fields = [contig_names]
    elif end == LINK_END_GENOMES:
        genome_ids = np.asarray(grp["contigs"]["genome_id"][()]).astype("<i8")
        order = np.argsort(contig_names, kind="stable")
        fields = [_stored_names(grp["genomes"]["name"]), contig_names[order]]
        tail = genome_ids[order].tobytes()
    else:
        round = link_end_round(end)
        if round is None:
            raise ValueError(f"Not an end of a link set: {end!r}")
        names, cluster, contig = round_clusters(grp, round)
        member_names = contig_names[contig]
        order = np.lexsort((member_names, cluster))
        fields = [names, member_names[order]]
        tail = cluster[order].astype("<i8").tobytes()
    digest = hashlib.sha256(end.encode() + b"\0")
    digest.update(np.array([len(field) for field in fields], dtype="<i8").tobytes())
    for field in fields:
        digest.update(_nul_ended(field))
    digest.update(tail)
    return digest.hexdigest()


def _check_link_set_structure(node: h5py.Group, name: str) -> None:
    """The O(n_columns) checks of one link set (see :func:`validate`).

    A set that links a round the map no longer holds is not refused: it no
    longer matches the map (:func:`unmatched_groups`).

    Args:
        node: The set's group.
        name: The set's name.

    Raises:
        MetaCoolerFormatError: If the set's name is not ASCII; an attribute
            is not what :func:`link_set_attributes` checks; or its table or a
            required column is missing, or its columns have unequal lengths.
    """
    path = f"/{LINKS_GROUP}/{name}"
    if not name.isascii():
        raise MetaCoolerFormatError(f"/links set names must be ASCII, got {name!r}")
    link_set_attributes(node)
    table = node.get("table")
    if not isinstance(table, h5py.Group):
        raise MetaCoolerFormatError(f"Missing group: {path}/table")
    for column in LINK_TABLE_COLUMNS:
        if column not in table:
            raise MetaCoolerFormatError(f"Missing column in {path}/table: {column}")
    _table_length(table, f"{LINKS_GROUP}/{name}/table")
    unresolved = node.get(LINK_UNRESOLVED)
    if unresolved is not None and (
        not isinstance(unresolved, h5py.Dataset) or unresolved.ndim != 1
    ):
        raise MetaCoolerFormatError(
            f"{path}/{LINK_UNRESOLVED} must be a one-dimensional dataset"
        )


def _check_links_structure(links: h5py.Group) -> None:
    """The O(n_columns) checks of a ``/links`` group (see :func:`validate`):
    every member is a link set (:func:`_check_link_set_structure`).

    Raises:
        MetaCoolerFormatError: If a member is not a group, or a set fails.
    """
    for name in links:
        node = links[name]
        if not isinstance(node, h5py.Group):
            raise MetaCoolerFormatError(
                f"/{LINKS_GROUP}/{name} is not a group: every member of /links "
                "is a link set"
            )
        _check_link_set_structure(node, name)


def _check_link_set(
    node: h5py.Group,
    name: str,
    grp: h5py.Group,
    sizes: dict[str, int],
) -> None:
    """The full check of one link set (see docs/format.md#links) that still
    matches the map (:func:`unmatched_groups`).

    Args:
        node: The set's group, structurally checked already.
        name: The set's name.
        grp: The map's group, whose genomes, contigs and clusters the links
            name.
        sizes: The units of each end, as :func:`link_end_size` counts them,
            filled as they are counted (shared by the sets of a map).

    Raises:
        MetaCoolerFormatError: If an id column does not hold integers, or an
            id is not a row of its end; the links are not sorted by
            ``(source, target)``, each pair once; an undirected set holds a
            link whose source is greater than its target; or its
            ``unresolved`` units are not rows of its source end, ascending,
            each once.
    """
    path = f"/{LINKS_GROUP}/{name}"
    attributes = link_set_attributes(node)
    table = node["table"]
    ids = {}
    for column, end in zip(LINK_TABLE_COLUMNS, attributes.ends, strict=True):
        if table[column].dtype.kind not in "iu":
            raise MetaCoolerFormatError(
                f"{path}/table/{column} must hold integers, not {table[column].dtype}"
            )
        if end not in sizes:
            sizes[end] = link_end_size(grp, end)
        values = np.asarray(table[column][()]).astype(np.int64)
        if values.size and (np.min(values) < 0 or np.max(values) >= sizes[end]):
            raise MetaCoolerFormatError(
                f"{path}/table/{column} values out of range [0, {sizes[end]}): "
                f"each is a row of {link_end_words(end)}"
            )
        ids[column] = values
    source, target = ids["source"], ids["target"]
    if not attributes.directed and np.any(source > target):
        raise MetaCoolerFormatError(
            f"{path} is undirected: each link is stored once, its source no "
            "greater than its target"
        )
    key = source * max(sizes[attributes.ends[1]], 1) + target
    if np.any(np.diff(key) <= 0):
        raise MetaCoolerFormatError(
            f"{path}/table is not sorted by (source, target), or a (source, "
            "target) pair is repeated"
        )
    if LINK_UNRESOLVED in node:
        unresolved = node[LINK_UNRESOLVED]
        if unresolved.dtype.kind not in "iu":
            raise MetaCoolerFormatError(
                f"{path}/{LINK_UNRESOLVED} must hold integers, not {unresolved.dtype}"
            )
        rows = np.asarray(unresolved[()]).astype(np.int64)
        end = attributes.ends[0]
        if rows.size and (np.min(rows) < 0 or np.max(rows) >= sizes[end]):
            raise MetaCoolerFormatError(
                f"{path}/{LINK_UNRESOLVED} values out of range [0, {sizes[end]}): "
                f"each is a row of {link_end_words(end)}"
            )
        if np.any(np.diff(rows) <= 0):
            raise MetaCoolerFormatError(
                f"{path}/{LINK_UNRESOLVED} is not sorted, or a unit is repeated"
            )


def _check_links(
    links: h5py.Group, grp: h5py.Group, unmatched: Mapping[str, object]
) -> None:
    """The full check of a ``/links`` group (see docs/format.md#links): of
    every set that still matches the map (:func:`_check_link_set`).

    Args:
        links: The ``/links`` group, structurally checked already.
        grp: The map's group.
        unmatched: What no longer matches the map, by path
            (:func:`unmatched_groups`): those sets are not checked.
    """
    sizes: dict[str, int] = {}
    for name in links:
        if f"{LINKS_GROUP}/{name}" not in unmatched:
            _check_link_set(links[name], name, grp, sizes)


#: The optional group of a map's scaffolds (see docs/format.md#scaffolds):
#: the scaffolds of its genomes, each pieces of the contigs of one genome, in
#: order along it, with the gaps between them.
SCAFFOLDS_GROUP = "scaffolds"
#: Its tables: one row per scaffold, one per piece of a contig, and, optional,
#: one per genome the tool reports on; and the columns of each.
SCAFFOLD_SEQUENCES = "sequences"
SCAFFOLD_PIECES = "pieces"
SCAFFOLD_GENOMES = "genomes"
SCAFFOLD_SEQUENCE_COLUMNS = ("name", "genome_id", "circular")
SCAFFOLD_PIECE_COLUMNS = (
    "scaffold_id",
    "contig_id",
    "start",
    "end",
    "orientation",
    "gap",
)
SCAFFOLD_GENOME_KEY = "genome_id"
#: What the ids of the group are rows of, whose digests it records
#: (:func:`link_end_digest`).
SCAFFOLD_DIGESTS = (LINK_END_CONTIGS, LINK_END_GENOMES)
#: The orientation of a piece: as the assembly holds it, reverse-complemented,
#: or unknown.
SCAFFOLD_ORIENTATIONS = (1, -1, 0)


class ScaffoldsAttributes(NamedTuple):
    """The attributes of ``/scaffolds``, checked (see
    :func:`scaffolds_attributes`)."""

    #: What the scaffolds were found from, as a weight's ``depends_on`` says
    #: it: ``genome_id`` always.
    depends_on: list[str]
    #: How they were found: a JSON object.
    parameters: dict
    #: The digest of ``contigs`` and of ``genomes`` when the scaffolds were
    #: written (:func:`link_end_digest`).
    digests: dict[str, str]


def scaffolds_attributes(group: h5py.Group) -> ScaffoldsAttributes:
    """The attributes of a ``/scaffolds`` group, checked.

    Args:
        group: The group.

    Returns:
        What the scaffolds depend on, their parameters and their digests.

    Raises:
        MetaCoolerFormatError: If an attribute is missing or is not what
            docs/format.md#scaffolds says: a ``depends_on`` list of non-empty
            text that names ``genome_id``; JSON ``parameters``; and JSON
            ``digests``, a non-empty text for ``contigs`` and for ``genomes``
            and nothing else.
    """
    path = f"/{SCAFFOLDS_GROUP}"
    depends = _text_list_attr(group, "depends_on", path)
    if not all(isinstance(value, str) and value for value in depends):
        raise MetaCoolerFormatError(
            f"{path} attrs['depends_on'] must be a list of non-empty text"
        )
    if "genome_id" not in depends:
        raise MetaCoolerFormatError(
            f"{path} attrs['depends_on'] must name genome_id: a scaffold joins "
            f"contigs of one genome; got {depends!r}"
        )
    parameters = _json_object_attr(group, "parameters", path)
    digests = _json_object_attr(group, "digests", path)
    if set(digests) != set(SCAFFOLD_DIGESTS) or not all(
        isinstance(value, str) and value for value in digests.values()
    ):
        raise MetaCoolerFormatError(
            f"{path} attrs['digests'] must hold a non-empty text for contigs and "
            f"for genomes, and nothing else, got the keys {sorted(digests)}"
        )
    return ScaffoldsAttributes(
        depends_on=depends,
        parameters=parameters,
        digests={str(key): str(value) for key, value in digests.items()},
    )


def _scaffold_tables(group: h5py.Group) -> dict[str, tuple[str, ...]]:
    """The tables a ``/scaffolds`` group holds, each with the columns it must
    have: ``genomes`` only when the group has it."""
    tables = {
        SCAFFOLD_SEQUENCES: SCAFFOLD_SEQUENCE_COLUMNS,
        SCAFFOLD_PIECES: SCAFFOLD_PIECE_COLUMNS,
    }
    if SCAFFOLD_GENOMES in group:
        tables[SCAFFOLD_GENOMES] = (SCAFFOLD_GENOME_KEY,)
    return tables


def _check_scaffolds_structure(group: h5py.Group) -> None:
    """The O(n_columns) checks of a ``/scaffolds`` group (see :func:`validate`).

    Raises:
        MetaCoolerFormatError: If an attribute is not what
            :func:`scaffolds_attributes` checks; the group holds anything but
            its tables, ``sequences`` and ``pieces`` and, optional,
            ``genomes``; a table is not a group, lacks a column, or holds
            columns of unequal lengths; or ``sequences`` or ``pieces`` holds a
            column of its own.
    """
    path = f"/{SCAFFOLDS_GROUP}"
    scaffolds_attributes(group)
    tables = _scaffold_tables(group)
    for name in group:
        if name not in tables:
            raise MetaCoolerFormatError(
                f"{path}/{name} is none of the tables of {path}: "
                f"{SCAFFOLD_SEQUENCES}, {SCAFFOLD_PIECES} and {SCAFFOLD_GENOMES}"
            )
    for name, columns in tables.items():
        table = group.get(name)
        if not isinstance(table, h5py.Group):
            raise MetaCoolerFormatError(f"Missing group: {path}/{name}")
        for column in columns:
            if column not in table:
                raise MetaCoolerFormatError(
                    f"Missing column in {path}/{name}: {column}"
                )
        if name != SCAFFOLD_GENOMES:
            extra = [column for column in table if column not in columns]
            if extra:
                raise MetaCoolerFormatError(
                    f"{path}/{name} holds columns that are none of its own "
                    f"({', '.join(columns)}): {', '.join(extra)}"
                )
        _table_length(table, f"{SCAFFOLDS_GROUP}/{name}")


def _integers(table: h5py.Group, column: str, path: str) -> np.ndarray:
    """A column of integers of a table of ``/scaffolds``, as ``int64``.

    Raises:
        MetaCoolerFormatError: If it does not hold integers.
    """
    node = table[column]
    if node.dtype.kind not in "iu":
        raise MetaCoolerFormatError(
            f"{path}/{column} must hold integers, not {node.dtype}"
        )
    return np.asarray(node[()]).astype(np.int64)


def _first_row(mask: np.ndarray) -> int:
    """The first row *mask* marks."""
    return int(np.argmax(mask))


def _check_scaffold_names(table: h5py.Group, path: str) -> None:
    """The names of the scaffolds, checked: text, non-empty ASCII without
    whitespace or control characters, each once.

    Raises:
        MetaCoolerFormatError: If a name is not.
    """
    node = table["name"]
    if not _is_text_dtype(node.dtype):
        raise MetaCoolerFormatError(f"{path}/name must hold text, not {node.dtype}")
    raw = np.asarray(node[()])
    foreign = non_ascii_values(raw)
    if foreign:
        raise MetaCoolerFormatError(
            f"{path}/name must hold ASCII names, got {foreign[0]!r}"
        )
    if _has_duplicates(raw):
        raise MetaCoolerFormatError(f"{path}/name: the scaffolds' names are not unique")
    names = np.asarray(_decode_text(raw)).astype(str)
    bad = _blank_or_spaced(names)
    if bad.any():
        raise MetaCoolerFormatError(
            f"{path}/name must hold non-empty names without whitespace, got "
            f"{str(names[_first_row(bad)])!r}"
        )


def _blank_or_spaced(names: np.ndarray) -> np.ndarray:
    """Which of *names* (text, ASCII) are empty, or hold whitespace or another
    control character: one pass over their code points."""
    if not names.size:
        return np.zeros(0, dtype=bool)
    names = np.asarray(names, dtype=str)  # NumPy makes it 1 wide at least
    width = names.dtype.itemsize // 4
    codes = np.ascontiguousarray(names).view(np.uint32).reshape(len(names), width)
    control = ((codes > 0) & (codes <= 0x20)) | (codes == 0x7F)
    return control.any(axis=1) | (codes[:, 0] == 0)


def _check_scaffolds(group: h5py.Group, grp: h5py.Group) -> None:
    """The full check of a ``/scaffolds`` group (see docs/format.md#scaffolds)
    that still matches the map (:func:`unmatched_groups`).

    Args:
        group: The group, structurally checked already.
        grp: The map's group, whose genomes and contigs the scaffolds name.

    Raises:
        MetaCoolerFormatError: If a column is not of its type; a name is
            repeated, empty, not ASCII or holds whitespace; a genome or a
            contig is not a row of its table; the scaffolds are not sorted by
            genome; a scaffold has no piece, or the pieces are not sorted by
            scaffold; an orientation is none of ``1``, ``-1`` and ``0``; a
            piece lies outside its contig, is of a contig of another genome
            than its scaffold's, or overlaps another piece of its contig; a
            gap is negative, or the first of a scaffold is not ``0``; the
            genomes of ``genomes`` are not sorted, each once.
    """
    path = f"/{SCAFFOLDS_GROUP}"
    n_genomes = len(grp["genomes"]["name"])
    contig_genome = np.asarray(grp["contigs"]["genome_id"][()]).astype(np.int64)
    contig_length = np.asarray(grp["contigs"]["length"][()]).astype(np.int64)

    sequences = group[SCAFFOLD_SEQUENCES]
    where = f"{path}/{SCAFFOLD_SEQUENCES}"
    _check_scaffold_names(sequences, where)
    genome = _integers(sequences, "genome_id", where)
    if genome.size and (genome.min() < 0 or genome.max() >= n_genomes):
        raise MetaCoolerFormatError(
            f"{where}/genome_id values out of range [0, {n_genomes}): each is a "
            "row of /genomes"
        )
    if np.any(np.diff(genome) < 0):
        raise MetaCoolerFormatError(f"{where} is not sorted by genome_id")
    if sequences["circular"].dtype.kind != "b":
        raise MetaCoolerFormatError(
            f"{where}/circular must hold booleans, not {sequences['circular'].dtype}"
        )

    pieces = group[SCAFFOLD_PIECES]
    where = f"{path}/{SCAFFOLD_PIECES}"
    scaffold = _integers(pieces, "scaffold_id", where)
    if scaffold.size and (scaffold.min() < 0 or scaffold.max() >= len(genome)):
        raise MetaCoolerFormatError(
            f"{where}/scaffold_id values out of range [0, {len(genome)}): each is "
            f"a row of {path}/{SCAFFOLD_SEQUENCES}"
        )
    if np.any(np.diff(scaffold) < 0):
        raise MetaCoolerFormatError(f"{where} is not sorted by scaffold_id")
    empty = np.bincount(scaffold, minlength=len(genome)) == 0
    if empty.any():
        raise MetaCoolerFormatError(
            f"{path}/{SCAFFOLD_SEQUENCES} row {_first_row(empty)} is a scaffold of "
            "no piece: every scaffold has one or more"
        )
    contig = _integers(pieces, "contig_id", where)
    if contig.size and (contig.min() < 0 or contig.max() >= len(contig_length)):
        raise MetaCoolerFormatError(
            f"{where}/contig_id values out of range [0, {len(contig_length)}): each "
            "is a row of /contigs"
        )
    start = _integers(pieces, "start", where)
    end = _integers(pieces, "end", where)
    outside = (start < 0) | (end <= start) | (end > contig_length[contig])
    if outside.any():
        row = _first_row(outside)
        raise MetaCoolerFormatError(
            f"{where} row {row} lies outside its contig: [{int(start[row])}, "
            f"{int(end[row])}) of a contig of {int(contig_length[contig[row]])} bp "
            "(0 <= start < end <= its length)"
        )
    orientation = _integers(pieces, "orientation", where)
    unknown = ~np.isin(orientation, SCAFFOLD_ORIENTATIONS)
    if unknown.any():
        raise MetaCoolerFormatError(
            f"{where}/orientation must be 1, -1 or 0 (unknown), got "
            f"{int(orientation[_first_row(unknown)])}"
        )
    gap = _integers(pieces, "gap", where)
    if np.any(gap < 0):
        raise MetaCoolerFormatError(f"{where}/gap must be 0 or more")
    first = np.r_[True, scaffold[1:] != scaffold[:-1]][: scaffold.size]
    if np.any(gap[first] != 0):
        raise MetaCoolerFormatError(
            f"{where}/gap must be 0 for the first piece of each scaffold, which "
            "follows no other"
        )
    other = contig_genome[contig] != genome[scaffold]
    if other.any():
        row = _first_row(other)
        raise MetaCoolerFormatError(
            f"{where} row {row} is a piece of a contig of another genome than its "
            "scaffold's: a scaffold joins contigs of one genome"
        )
    order = np.lexsort((start, contig))
    overlaps = (contig[order][1:] == contig[order][:-1]) & (
        start[order][1:] < end[order][:-1]
    )
    if overlaps.any():
        row = int(order[1:][_first_row(overlaps)])
        raise MetaCoolerFormatError(
            f"{where} row {row} overlaps another piece of its contig: a base of a "
            "contig is in one piece at most"
        )

    if SCAFFOLD_GENOMES in group:
        where = f"{path}/{SCAFFOLD_GENOMES}"
        rows = _integers(group[SCAFFOLD_GENOMES], SCAFFOLD_GENOME_KEY, where)
        if rows.size and (rows.min() < 0 or rows.max() >= n_genomes):
            raise MetaCoolerFormatError(
                f"{where}/genome_id values out of range [0, {n_genomes}): each is "
                "a row of /genomes"
            )
        if np.any(np.diff(rows) <= 0):
            raise MetaCoolerFormatError(
                f"{where} is not sorted by genome_id, or repeats a genome"
            )


# ----------------------------------------------------------------------
# /markers (see docs/format.md#markers)
# ----------------------------------------------------------------------
#: The optional group of the marker genes found on a map's contigs (see
#: docs/format.md#markers): the markers of each marker set, the markers found
#: on each contig, and how the genes of each contig were called.
MARKERS_GROUP = "markers"
#: Its tables: one row per marker of a set, one per marker found on a contig,
#: and one per contig of the map; and the columns of each.
MARKER_TABLE = "table"
MARKER_HITS = "hits"
MARKER_CONTIGS = "contigs"
MARKER_TABLE_COLUMNS = ("set", "name", "weight")
MARKER_HIT_COLUMNS = ("contig_id", "marker_id", "count")
MARKER_CONTIG_COLUMNS = ("n_genes", "called_in")
#: What the ids of the group are rows of, whose digest it records
#: (:func:`link_end_digest`).
MARKER_DIGESTS = (LINK_END_CONTIGS,)
#: How the markers of a group of contigs make its quality (see
#: :mod:`metacooler.stats`): ``micomplete``, miComplete's completeness,
#: redundancy and their weighted forms.
MARKER_FORMULAS = ("micomplete",)


class MarkersAttributes(NamedTuple):
    """The attributes of ``/markers``, checked (see :func:`markers_attributes`)."""

    #: The marker sets, in the order a tie keeps them: each a dict with its
    #: ``name`` and its ``formula``.
    sets: list[dict]
    #: How the markers were found: a JSON object.
    parameters: dict
    #: The digest of the contigs when the markers were written
    #: (:func:`link_end_digest`).
    digests: dict[str, str]


def markers_attributes(group: h5py.Group) -> MarkersAttributes:
    """The attributes of a ``/markers`` group, checked.

    Args:
        group: The group.

    Returns:
        Its marker sets, parameters and digests.

    Raises:
        MetaCoolerFormatError: If an attribute is missing or is not what
            docs/format.md#markers says: ``sets``, a JSON list of one or more
            objects, each with a ``name`` (non-empty text, each once) and a
            ``formula`` (one of :data:`MARKER_FORMULAS`), and nothing else;
            JSON ``parameters``; and JSON ``digests``, a non-empty text for
            ``contigs`` and nothing else.
    """
    path = f"/{MARKERS_GROUP}"
    raw = _attr(group, "sets")
    if raw is None:
        raise MetaCoolerFormatError(f"{path} has no 'sets' attribute")
    try:
        sets = json.loads(str(raw))
    except ValueError as exc:
        raise MetaCoolerFormatError(f"{path} attrs['sets'] is not JSON: {exc}") from exc
    if (
        not isinstance(sets, list)
        or not sets
        or not all(
            isinstance(entry, dict)
            and set(entry) == {"name", "formula"}
            and isinstance(entry["name"], str)
            and entry["name"]
            and entry["formula"] in MARKER_FORMULAS
            for entry in sets
        )
    ):
        raise MetaCoolerFormatError(
            f"{path} attrs['sets'] must be a JSON list of one or more objects, "
            "each with a 'name' (non-empty text) and a 'formula' (one of "
            f"{', '.join(MARKER_FORMULAS)}), and nothing else"
        )
    names = [entry["name"] for entry in sets]
    if len(set(names)) != len(names):
        raise MetaCoolerFormatError(f"{path} attrs['sets'] names a set twice")
    parameters = _json_object_attr(group, "parameters", path)
    digests = recorded_digests(group, path, MARKER_DIGESTS)
    if not digests:
        raise MetaCoolerFormatError(f"{path} has no 'digests' attribute")
    return MarkersAttributes(sets=sets, parameters=parameters, digests=digests)


#: The tables of ``/markers``, each with its columns.
_MARKER_TABLES = {
    MARKER_TABLE: MARKER_TABLE_COLUMNS,
    MARKER_HITS: MARKER_HIT_COLUMNS,
    MARKER_CONTIGS: MARKER_CONTIG_COLUMNS,
}
#: The index of the hits of each contig that development versions of the
#: format wrote, which nothing read: ignored where a map holds it, and left
#: out by a write of the markers.
_MARKER_LEFTOVER = "indexes"


def _check_markers_structure(group: h5py.Group) -> None:
    """The O(n_columns) checks of a ``/markers`` group (see :func:`validate`).

    A group whose tables of the contigs are not the map's size no longer
    matches the map (its digest says so, see :func:`unmatched_groups`): it is
    not refused. An ``indexes`` group, which development versions of the
    format wrote and nothing read, is ignored.

    Raises:
        MetaCoolerFormatError: If an attribute is not what
            :func:`markers_attributes` checks; the group holds anything but
            its tables (``table``, ``hits`` and ``contigs``); or a table is not
            a group, lacks a column, holds one of no table of the format, or
            columns of unequal lengths.
    """
    path = f"/{MARKERS_GROUP}"
    markers_attributes(group)
    for name in group:
        if name not in (*_MARKER_TABLES, _MARKER_LEFTOVER):
            raise MetaCoolerFormatError(
                f"{path}/{name} is none of the members of {path}: "
                f"{', '.join(_MARKER_TABLES)}"
            )
    for name, columns in _MARKER_TABLES.items():
        table = group.get(name)
        if not isinstance(table, h5py.Group):
            raise MetaCoolerFormatError(f"Missing group: {path}/{name}")
        for column in columns:
            if column not in table:
                raise MetaCoolerFormatError(
                    f"Missing column in {path}/{name}: {column}"
                )
        extra = [column for column in table if column not in columns]
        if extra:
            raise MetaCoolerFormatError(
                f"{path}/{name} holds columns that are none of its own "
                f"({', '.join(columns)}): {', '.join(extra)}"
            )
        _table_length(table, f"{MARKERS_GROUP}/{name}")


def _check_markers(group: h5py.Group, n_contigs: int) -> None:
    """The full check of a ``/markers`` group (see docs/format.md#markers),
    once its structure is (:func:`_check_markers_structure`).

    Raises:
        MetaCoolerFormatError: If a column is not of its type; the markers
            are not sorted by set, a set has no marker, or a set names a
            marker twice; a weight is not finite and greater than 0; a hit is
            of no contig or no marker, its count negative, or the hits are not
            sorted by ``(contig_id, marker_id)``, each pair once; or a
            ``n_genes`` or ``called_in`` is below ``-1``.
    """
    path = f"/{MARKERS_GROUP}"
    attributes = markers_attributes(group)
    n_sets = len(attributes.sets)
    table = group[MARKER_TABLE]
    where = f"{path}/{MARKER_TABLE}"
    owner = _integers(table, "set", where)
    if owner.size and (owner.min() < 0 or owner.max() >= n_sets):
        raise MetaCoolerFormatError(
            f"{where}/set values out of range [0, {n_sets}): each is an entry of "
            f"{path} attrs['sets']"
        )
    if np.any(np.diff(owner) < 0):
        raise MetaCoolerFormatError(
            f"{where} is not sorted by set: a set's markers are consecutive"
        )
    empty = np.bincount(owner, minlength=n_sets) == 0
    if empty.any():
        raise MetaCoolerFormatError(
            f"The marker set {attributes.sets[_first_row(empty)]['name']!r} of "
            f"{path} has no marker in {where}"
        )
    if not _is_text_dtype(table["name"].dtype):
        raise MetaCoolerFormatError(f"{where}/name must hold text")
    names = _stored_names(table["name"])
    if np.any(names == ""):
        raise MetaCoolerFormatError(f"{where}/name holds an empty name")
    if pd.DataFrame({"set": owner, "name": names}).duplicated().any():
        raise MetaCoolerFormatError(f"{where} names a marker twice in a set")
    if table["weight"].dtype.kind != "f":
        raise MetaCoolerFormatError(f"{where}/weight must hold floats")
    weights = np.asarray(table["weight"][()], dtype=np.float64)
    if not np.all(np.isfinite(weights) & (weights > 0)):
        raise MetaCoolerFormatError(f"{where}/weight must be finite and greater than 0")

    hits = group[MARKER_HITS]
    where = f"{path}/{MARKER_HITS}"
    contig = _integers(hits, "contig_id", where)
    marker = _integers(hits, "marker_id", where)
    count = _integers(hits, "count", where)
    if contig.size and (contig.min() < 0 or contig.max() >= n_contigs):
        raise MetaCoolerFormatError(
            f"{where}/contig_id values out of range [0, {n_contigs}): each is a "
            "row of /contigs"
        )
    if marker.size and (marker.min() < 0 or marker.max() >= len(owner)):
        raise MetaCoolerFormatError(
            f"{where}/marker_id values out of range [0, {len(owner)}): each is a "
            f"row of {path}/{MARKER_TABLE}"
        )
    if np.any(count < 0):
        raise MetaCoolerFormatError(f"{where}/count must be 0 or more")
    key = contig * max(len(owner), 1) + marker
    if np.any(np.diff(key) <= 0):
        raise MetaCoolerFormatError(
            f"{where} is not sorted by (contig_id, marker_id), or repeats a pair"
        )

    contigs = group[MARKER_CONTIGS]
    where = f"{path}/{MARKER_CONTIGS}"
    for column in MARKER_CONTIG_COLUMNS:
        if np.any(_integers(contigs, column, where) < -1):
            raise MetaCoolerFormatError(
                f"{where}/{column} must be -1 (unknown) or more"
            )


# ----------------------------------------------------------------------
# /taxonomy (see docs/format.md#taxonomy)
# ----------------------------------------------------------------------
#: The optional group of the lineages of a map's genomes (see
#: docs/format.md#taxonomy): one per genome classified, with the tool that
#: found it.
TAXONOMY_GROUP = "taxonomy"
#: Its table: one row per genome classified.
TAXONOMY_TABLE = "table"
#: The ranks of a lineage, from the broadest: a column of the table each.
TAXONOMY_RANKS = (
    "domain",
    "realm",
    "kingdom",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
)
#: The columns of the table.
TAXONOMY_TABLE_COLUMNS = ("genome_id", "source", "fingerprint", *TAXONOMY_RANKS)
#: The keys of each entry of the group's ``sources`` attribute.
TAXONOMY_SOURCE_KEYS = ("tool", "version", "database")


def taxonomy_sources(group: h5py.Group) -> list[dict]:
    """The ``sources`` attribute of a ``/taxonomy`` group, checked.

    Args:
        group: The group.

    Returns:
        Each source: a dict of its ``tool``, ``version`` and ``database``.

    Raises:
        MetaCoolerFormatError: If the attribute is missing, or is not a JSON
            list of one or more objects, each with a ``tool`` (non-empty
            text), a ``version`` and a ``database`` (text, maybe empty), and
            nothing else, no two alike.
    """
    path = f"/{TAXONOMY_GROUP}"
    raw = _attr(group, "sources")
    if raw is None:
        raise MetaCoolerFormatError(f"{path} has no 'sources' attribute")
    try:
        sources = json.loads(str(raw))
    except ValueError as exc:
        raise MetaCoolerFormatError(
            f"{path} attrs['sources'] is not JSON: {exc}"
        ) from exc
    if (
        not isinstance(sources, list)
        or not sources
        or not all(
            isinstance(entry, dict)
            and set(entry) == set(TAXONOMY_SOURCE_KEYS)
            and all(isinstance(entry[key], str) for key in TAXONOMY_SOURCE_KEYS)
            and entry["tool"]
            for entry in sources
        )
    ):
        raise MetaCoolerFormatError(
            f"{path} attrs['sources'] must be a JSON list of one or more objects, "
            "each with a 'tool' (non-empty text), a 'version' and a 'database' "
            "(text, maybe empty), and nothing else"
        )
    keys = [tuple(entry[key] for key in TAXONOMY_SOURCE_KEYS) for entry in sources]
    if len(set(keys)) != len(keys):
        raise MetaCoolerFormatError(f"{path} attrs['sources'] lists a source twice")
    return sources


def _check_taxonomy_structure(group: h5py.Group) -> None:
    """The O(n_columns) checks of a ``/taxonomy`` group (see :func:`validate`).

    Raises:
        MetaCoolerFormatError: If its ``sources`` attribute is not what
            :func:`taxonomy_sources` checks; the group holds anything but its
            table; or the table is not a group, lacks a column, holds one of
            no table of the format, or columns of unequal lengths.
    """
    path = f"/{TAXONOMY_GROUP}"
    taxonomy_sources(group)
    for name in group:
        if name != TAXONOMY_TABLE:
            raise MetaCoolerFormatError(
                f"{path}/{name} is none of the members of {path}: {TAXONOMY_TABLE}"
            )
    table = group.get(TAXONOMY_TABLE)
    if not isinstance(table, h5py.Group):
        raise MetaCoolerFormatError(f"Missing group: {path}/{TAXONOMY_TABLE}")
    for column in TAXONOMY_TABLE_COLUMNS:
        if column not in table:
            raise MetaCoolerFormatError(
                f"Missing column in {path}/{TAXONOMY_TABLE}: {column}"
            )
    extra = [column for column in table if column not in TAXONOMY_TABLE_COLUMNS]
    if extra:
        raise MetaCoolerFormatError(
            f"{path}/{TAXONOMY_TABLE} holds columns that are none of its own "
            f"({', '.join(TAXONOMY_TABLE_COLUMNS)}): {', '.join(extra)}"
        )
    _table_length(table, f"{TAXONOMY_GROUP}/{TAXONOMY_TABLE}")


def _check_taxonomy(group: h5py.Group) -> None:
    """The full check of a ``/taxonomy`` group (see docs/format.md#taxonomy),
    once its structure is (:func:`_check_taxonomy_structure`).

    A row of a genome the map no longer has, or whose contigs changed since
    its lineage was found, is not refused: readers do not show it.

    Raises:
        MetaCoolerFormatError: If a column is not of its type; a genome id is
            negative, or the rows are not sorted by genome, each once; a
            source is not an entry of the ``sources`` attribute, or an entry
            is the source of no row; a taxon is not ASCII; or a row has no
            taxon at all.
    """
    path = f"/{TAXONOMY_GROUP}"
    sources = taxonomy_sources(group)
    table = group[TAXONOMY_TABLE]
    where = f"{path}/{TAXONOMY_TABLE}"
    genome = _integers(table, "genome_id", where)
    if genome.size and genome.min() < 0:
        raise MetaCoolerFormatError(
            f"{where}/genome_id values must be 0 or more: each is a row of /genomes"
        )
    if np.any(np.diff(genome) <= 0):
        raise MetaCoolerFormatError(
            f"{where} is not sorted by genome_id, or repeats a genome"
        )
    source = _integers(table, "source", where)
    if source.size and (source.min() < 0 or source.max() >= len(sources)):
        raise MetaCoolerFormatError(
            f"{where}/source values out of range [0, {len(sources)}): each is an "
            f"entry of {path} attrs['sources']"
        )
    unused = np.bincount(source, minlength=len(sources)) == 0
    if unused.any():
        raise MetaCoolerFormatError(
            f"The source {sources[_first_row(unused)]['tool']!r} of {path} is the "
            f"source of no row of {where}"
        )
    if table["fingerprint"].dtype != np.uint64:
        raise MetaCoolerFormatError(
            f"{where}/fingerprint must hold uint64, not {table['fingerprint'].dtype}"
        )
    classified = np.zeros(len(genome), dtype=bool)
    for rank in TAXONOMY_RANKS:
        node = table[rank]
        if not _is_text_dtype(node.dtype):
            raise MetaCoolerFormatError(
                f"{where}/{rank} must hold text, not {node.dtype}"
            )
        raw = np.asarray(node[()])
        foreign = non_ascii_values(raw)
        if foreign:
            raise MetaCoolerFormatError(
                f"{where}/{rank} must hold ASCII names, got {foreign[0]!r}"
            )
        classified |= np.char.str_len(np.asarray(_decode_text(raw), dtype=str)) > 0
    if not classified.all():
        raise MetaCoolerFormatError(
            f"{where} holds a row of no taxon: a genome the tool did not classify "
            "has no row"
        )


# ----------------------------------------------------------------------
# /sequences (see docs/format.md#sequences)
# ----------------------------------------------------------------------
#: The optional group of the sequences of a map's contigs (see
#: docs/format.md#sequences): the length and the md5 of each contig and,
#: unless the map holds those digests alone, its bases, four to a byte.
SEQUENCES_GROUP = "sequences"
#: Its table of the contigs, one row per contig of the map: the columns of
#: every such table, and the one of a group that holds the bases.
SEQUENCE_CONTIGS = "contigs"
SEQUENCE_CONTIG_COLUMNS = ("length", "md5")
SEQUENCE_OFFSET = "offset"
#: What a group that holds the bases holds besides: the bases, packed, and
#: what their 2-bit code cannot say -- the runs of N, the runs of lower case,
#: and every other symbol -- each a table.
SEQUENCE_PACKED = "packed"
SEQUENCE_NBLOCKS = "nblocks"
SEQUENCE_MASKBLOCKS = "maskblocks"
SEQUENCE_EXCEPTIONS = "exceptions"
SEQUENCE_BLOCK_COLUMNS = ("start", "length")
SEQUENCE_EXCEPTION_COLUMNS = ("position", "symbol")
#: The base of each 2-bit code, by code, as UCSC's ``.2bit``: T=0, C=1, A=2,
#: G=3; a byte of ``packed`` holds four bases, the first in its high bits.
SEQUENCE_CODES = b"TCAG"
#: What the rows of the group are rows of, whose digest it records
#: (:func:`link_end_digest`).
SEQUENCE_DIGESTS = (LINK_END_CONTIGS,)


def sequence_symbols() -> np.ndarray:
    """Which bytes an exception of ``/sequences`` may hold, by byte value: the
    printable ASCII symbols (``!`` to ``~``) but the bases the code packs and
    ``N`` (``ACGTN``), a lower-case letter (the case is the mask's) and the
    ``>`` that starts a FASTA record."""
    allowed = np.zeros(256, dtype=bool)
    allowed[33:127] = True
    allowed[ord("a") : ord("z") + 1] = False
    for symbol in b"ACGTN>":
        allowed[symbol] = False
    return allowed


def has_sequence_bases(group: h5py.Group) -> bool:
    """Whether a ``/sequences`` group holds the bases of the contigs, not the
    digests of their sequences alone."""
    return SEQUENCE_PACKED in group


def _sequence_tables(group: h5py.Group) -> dict[str, tuple[str, ...]]:
    """The tables of a ``/sequences`` group, each with its columns: those of
    a group that holds the bases (:func:`has_sequence_bases`), or the digests
    alone."""
    if not has_sequence_bases(group):
        return {SEQUENCE_CONTIGS: SEQUENCE_CONTIG_COLUMNS}
    return {
        SEQUENCE_CONTIGS: (*SEQUENCE_CONTIG_COLUMNS, SEQUENCE_OFFSET),
        SEQUENCE_NBLOCKS: SEQUENCE_BLOCK_COLUMNS,
        SEQUENCE_MASKBLOCKS: SEQUENCE_BLOCK_COLUMNS,
        SEQUENCE_EXCEPTIONS: SEQUENCE_EXCEPTION_COLUMNS,
    }


def sequence_digests(group: h5py.Group) -> dict[str, str]:
    """The ``digests`` attribute of a ``/sequences`` group, checked.

    Raises:
        MetaCoolerFormatError: If it is missing, or is not a JSON object
            holding a non-empty text for ``contigs`` and nothing else.
    """
    path = f"/{SEQUENCES_GROUP}"
    digests = recorded_digests(group, path, SEQUENCE_DIGESTS)
    if not digests:
        raise MetaCoolerFormatError(f"{path} has no 'digests' attribute")
    return digests


def _check_sequences_structure(group: h5py.Group) -> None:
    """The O(n_columns) checks of a ``/sequences`` group (see :func:`validate`).

    A table of the contigs of another size than the map's no longer matches
    the map (its digest says so, see :func:`unmatched_groups`): it is not
    refused.

    Raises:
        MetaCoolerFormatError: If its ``digests`` attribute is not what
            :func:`sequence_digests` checks; it holds anything but its tables
            and ``packed`` (the tables of the bases go with ``packed``);
            ``packed`` is not a one-dimensional dataset; or a table is not a
            group, lacks a column, holds one of no table of the format, or
            columns of unequal lengths.
    """
    path = f"/{SEQUENCES_GROUP}"
    sequence_digests(group)
    tables = _sequence_tables(group)
    members = (*tables, SEQUENCE_PACKED) if has_sequence_bases(group) else (*tables,)
    for name in group:
        if name not in members:
            raise MetaCoolerFormatError(
                f"{path}/{name} is none of the members of {path}: "
                f"{', '.join(members)}"
                + (
                    ""
                    if has_sequence_bases(group)
                    else f" (the tables of the bases go with {path}/{SEQUENCE_PACKED})"
                )
            )
    if has_sequence_bases(group):
        packed = group[SEQUENCE_PACKED]
        if not isinstance(packed, h5py.Dataset) or packed.ndim != 1:
            raise MetaCoolerFormatError(
                f"{path}/{SEQUENCE_PACKED} must be a one-dimensional dataset"
            )
    for name, columns in tables.items():
        table = group.get(name)
        if not isinstance(table, h5py.Group):
            raise MetaCoolerFormatError(f"Missing group: {path}/{name}")
        for column in columns:
            if column not in table:
                raise MetaCoolerFormatError(
                    f"Missing column in {path}/{name}: {column}"
                )
        extra = [column for column in table if column not in columns]
        if extra:
            raise MetaCoolerFormatError(
                f"{path}/{name} holds columns that are none of its own "
                f"({', '.join(columns)}): {', '.join(extra)}"
            )
        _table_length(table, f"{SEQUENCES_GROUP}/{name}")


def _check_sequences(group: h5py.Group, contig_lengths: np.ndarray) -> None:
    """The full check of a ``/sequences`` group (see docs/format.md#sequences),
    once its structure is (:func:`_check_sequences_structure`).

    The digests are not computed again from the bases: ``metacooler check
    --deep`` does (:func:`metacooler.io.sequences.sequence_problems`).

    Args:
        group: The group.
        contig_lengths: ``/contigs/length``.

    Raises:
        MetaCoolerFormatError: If a column is not of its type; the table of
            the contigs has not one row per contig of the map, each with its
            length; an md5 is not 32 lower-case hexadecimal digits; the bases
            of a contig lie outside ``packed``; a run is empty or outside
            ``packed``, or the runs of a table are not sorted by start, each
            past the end of the one before; or an exception is outside
            ``packed`` or in a run of N, the exceptions are not sorted by
            position, each once, or one holds a symbol of none of
            :func:`sequence_symbols`.
    """
    path = f"/{SEQUENCES_GROUP}"
    table = group[SEQUENCE_CONTIGS]
    where = f"{path}/{SEQUENCE_CONTIGS}"
    lengths = _integers(table, "length", where)
    if len(lengths) != len(contig_lengths):
        raise MetaCoolerFormatError(
            f"{where} has {len(lengths)} row(s), not one per contig of /contigs "
            f"({len(contig_lengths)})"
        )
    differ = lengths != np.asarray(contig_lengths, dtype=np.int64)
    if differ.any():
        row = _first_row(differ)
        raise MetaCoolerFormatError(
            f"{where}/length of row {row} is {int(lengths[row])}, and the contig's "
            f"/contigs/length {int(contig_lengths[row])}: each is its contig's"
        )
    md5 = table["md5"]
    if md5.dtype.kind != "S" or md5.dtype.itemsize != 32:
        raise MetaCoolerFormatError(
            f"{where}/md5 must hold 32-byte text (S32), not {md5.dtype}"
        )
    digits = np.frombuffer(np.ascontiguousarray(md5[()]).tobytes(), dtype=np.uint8)
    hexadecimal = ((digits >= ord("0")) & (digits <= ord("9"))) | (
        (digits >= ord("a")) & (digits <= ord("f"))
    )
    if not hexadecimal.all():
        row = _first_row(~hexadecimal) // 32
        raise MetaCoolerFormatError(
            f"{where}/md5 of row {row} is not 32 lower-case hexadecimal digits"
        )
    if not has_sequence_bases(group):
        return
    packed = group[SEQUENCE_PACKED]
    if packed.dtype != np.uint8:
        raise MetaCoolerFormatError(
            f"{path}/{SEQUENCE_PACKED} must hold uint8, not {packed.dtype}"
        )
    n_bytes = len(packed)
    offset = _integers(table, SEQUENCE_OFFSET, where)
    outside = (offset < 0) | (offset + (lengths + 3) // 4 > n_bytes)
    if outside.any():
        row = _first_row(outside)
        raise MetaCoolerFormatError(
            f"The bases of row {row} of {where} lie outside {path}/"
            f"{SEQUENCE_PACKED}: from byte {int(offset[row])}, "
            f"{int((lengths[row] + 3) // 4)} byte(s), of {n_bytes}"
        )
    n_positions = 4 * n_bytes
    runs = {}
    for name in (SEQUENCE_NBLOCKS, SEQUENCE_MASKBLOCKS):
        blocks = group[name]
        where = f"{path}/{name}"
        start = _integers(blocks, "start", where)
        length = _integers(blocks, "length", where)
        if np.any(length < 1):
            raise MetaCoolerFormatError(f"{where}/length must be 1 or more")
        if start.size and (start.min() < 0 or (start + length).max() > n_positions):
            raise MetaCoolerFormatError(
                f"{where} holds a run outside {path}/{SEQUENCE_PACKED}: its "
                f"positions are in [0, {n_positions})"
            )
        if np.any(start[1:] < start[:-1] + length[:-1]):
            raise MetaCoolerFormatError(
                f"{where} is not sorted by start, or two of its runs overlap"
            )
        runs[name] = (start, length)
    exceptions = group[SEQUENCE_EXCEPTIONS]
    where = f"{path}/{SEQUENCE_EXCEPTIONS}"
    position = _integers(exceptions, "position", where)
    if position.size and (position.min() < 0 or position.max() >= n_positions):
        raise MetaCoolerFormatError(
            f"{where}/position values out of range [0, {n_positions})"
        )
    if np.any(np.diff(position) <= 0):
        raise MetaCoolerFormatError(
            f"{where} is not sorted by position, or repeats one"
        )
    symbol = exceptions["symbol"]
    if symbol.dtype.kind != "S" or symbol.dtype.itemsize != 1:
        raise MetaCoolerFormatError(
            f"{where}/symbol must hold one byte each (S1), not {symbol.dtype}"
        )
    values = np.frombuffer(np.ascontiguousarray(symbol[()]).tobytes(), np.uint8)
    wrong = ~sequence_symbols()[values]
    if wrong.any():
        raise MetaCoolerFormatError(
            f"{where}/symbol of row {_first_row(wrong)} is "
            f"{bytes(values[wrong][:1])!r}: a symbol is printable ASCII, but "
            "none of A, C, G, T, N, a lower-case letter or '>'"
        )
    start, length = runs[SEQUENCE_NBLOCKS]
    if start.size and position.size:
        # The run that starts last at or before each position, if any.
        run = np.maximum(np.searchsorted(start, position, side="right") - 1, 0)
        in_run = (position >= start[run]) & (position < start[run] + length[run])
        if in_run.any():
            raise MetaCoolerFormatError(
                f"Row {_first_row(in_run)} of {where} is in a run of N of "
                f"{path}/{SEQUENCE_NBLOCKS}: an N is no exception"
            )


#: What the ids of ``/clusters`` and ``/dendrograms`` are rows of, whose
#: digests (:func:`link_end_digest`) the groups record since metacooler 0.7.
CLUSTER_DIGESTS = (LINK_END_CONTIGS,)
DENDROGRAM_DIGESTS = (LINK_END_CONTIGS, LINK_END_GENOMES)
#: The groups that record the digests of what their ids are rows of, other
#: than the link sets, and which: ``/scaffolds``, ``/markers`` and
#: ``/sequences`` always, ``/clusters`` and ``/dendrograms`` when a writer
#: that knows them wrote them.
DIGESTED_GROUPS = {
    CLUSTERS_GROUP: CLUSTER_DIGESTS,
    DENDROGRAMS_GROUP: DENDROGRAM_DIGESTS,
    SCAFFOLDS_GROUP: SCAFFOLD_DIGESTS,
    MARKERS_GROUP: MARKER_DIGESTS,
    SEQUENCES_GROUP: SEQUENCE_DIGESTS,
}


def recorded_digests(
    node: h5py.Group, path: str, ends: Sequence[str]
) -> dict[str, str]:
    """The digests a group records (its ``digests`` attribute), checked.

    Args:
        node: The group.
        path: Its path, for an error message.
        ends: What its ids are rows of: the keys the attribute must hold.

    Returns:
        By end, the digest recorded; ``{}`` for a group that records none
        (one that metacooler 0.6 or earlier wrote).

    Raises:
        MetaCoolerFormatError: If the attribute is not a JSON object holding
            a non-empty text for each of *ends*, and nothing else.
    """
    if "digests" not in node.attrs:
        return {}
    digests = _json_object_attr(node, "digests", path)
    if set(digests) != set(ends) or not all(
        isinstance(value, str) and value for value in digests.values()
    ):
        raise MetaCoolerFormatError(
            f"{path} attrs['digests'] must hold a non-empty text for "
            f"{' and '.join(ends)}, and nothing else, got the keys {sorted(digests)}"
        )
    return {str(key): str(value) for key, value in digests.items()}


def map_digests(grp: h5py.Group, ends: Iterable[str]) -> dict[str, str]:
    """The digests of the map's units (:func:`link_end_digest`), by end: what
    a writer records in a group whose ids are rows of *ends*."""
    return {end: link_end_digest(grp, end) for end in dict.fromkeys(ends)}


def changed_ends(
    grp: h5py.Group, digests: Mapping[str, str], cache: dict[str, str] | None = None
) -> list[str]:
    """The ends among *digests* whose digest is no longer the map's: what
    changed since they were recorded.

    Args:
        grp: The map's group.
        digests: Digests recorded, by end.
        cache: Digests of the map computed already, by end, filled with those
            computed here.
    """
    cache = {} if cache is None else cache
    changed = []
    for end, value in digests.items():
        if end not in cache:
            cache[end] = link_end_digest(grp, end)
        if cache[end] != value:
            changed.append(end)
    return changed


def unmatched_groups(
    grp: h5py.Group, cache: dict[str, str] | None = None
) -> dict[str, list[str]]:
    """What a map holds that no longer matches its units: each link set, and
    ``/clusters``, ``/dendrograms``, ``/scaffolds``, ``/markers`` and
    ``/sequences``, whose digests are not the map's (see
    docs/format.md#digests).

    A writer that knows nothing of a group -- metacooler 0.6 or earlier,
    another tool -- may keep it as it was while it renames, moves or reorders
    the units its ids are rows of: its ids then name other units. Readers do
    not show such a group, with a warning; ``metacooler check`` names it; and
    the writers that renumber the groups they carry drop it, rather than make
    it look current.

    Args:
        grp: The map's group, structurally checked already.
        cache: Digests of the map computed already, by end, filled with those
            computed here.

    Returns:
        By path (``links/<name>``, ``clusters``, ...), the ends that changed,
        in the order their group names them. A group that records no digest
        is not checked. A link set of the clusters of a round is unmatched
        when ``/clusters`` is: the map does not show the round.
    """
    cache = {} if cache is None else cache
    groups: dict[str, list[str]] = {}
    for group_name, ends in DIGESTED_GROUPS.items():
        node = grp.get(group_name)
        if not isinstance(node, h5py.Group):
            continue
        changed = changed_ends(
            grp, recorded_digests(node, f"/{group_name}", ends), cache
        )
        if changed:
            groups[group_name] = changed
    out: dict[str, list[str]] = {}
    links = grp.get(LINKS_GROUP)
    if isinstance(links, h5py.Group):
        for name in links:
            digests = link_set_attributes(links[name]).digests
            changed = changed_ends(grp, digests, cache)
            if CLUSTERS_GROUP in groups:
                changed += [
                    end
                    for end in digests
                    if link_end_round(end) is not None and end not in changed
                ]
            if changed:
                out[f"{LINKS_GROUP}/{name}"] = changed
    return {**out, **groups}


def unmatched_words(unmatched: Mapping[str, Sequence[str]]) -> str:
    """What :func:`unmatched_groups` found, in words: ``/links/hosts (the
    genomes changed), /clusters (the contigs changed)``."""
    return ", ".join(
        f"/{path} ({' and '.join(link_end_words(end) for end in ends)} changed)"
        for path, ends in unmatched.items()
    )


def _has_duplicates(values: np.ndarray) -> bool:
    """Whether *values* repeats an entry: a sort and one adjacent comparison.

    Four times faster than ``len(np.unique(values)) != len(values)`` on two
    million fixed-width byte names, whose hash-based ``unique`` is the slow
    path in NumPy 2.
    """
    if len(values) < 2:
        return False
    ordered = np.sort(values)
    return bool((ordered[1:] == ordered[:-1]).any())


def _is_text_dtype(dtype: object) -> bool:
    """Return ``True`` for a dtype that can hold text (NumPy, h5py, or pandas)."""
    return getattr(dtype, "kind", "") in ("O", "S", "U") or str(dtype) == "string"


def non_ascii_values(values: object) -> list[str]:
    """Return the distinct values of *values* that are not pure ASCII, in order.

    Sized for the hot path: :func:`validate` calls this on every string column
    of ``/contigs`` on every ``MetaCooler`` construction, so an all-ASCII
    fixed-width byte column is settled by a single vectorised pass over the raw
    buffer and is never decoded value by value.  Only once a high byte turns up
    do we pay for the per-value decode needed to name the offenders.
    """
    arr = np.asarray(values)
    if arr.size == 0:
        return []
    if (
        arr.dtype.kind == "S"
        and arr.dtype.itemsize > 0
        and int(np.max(np.ascontiguousarray(arr).view(np.uint8))) < 0x80
    ):
        return []
    if arr.dtype.kind in ("O", "U") and _all_ascii_text(arr):
        return []
    out: list[str] = []
    seen: set[str] = set()
    for value in arr.tolist():
        if value is None:
            continue
        # "replace" rather than "strict": this runs to *report* bad text, so a
        # column that is not even valid UTF-8 must still produce a message.
        text = (
            value.decode("utf-8", "replace") if isinstance(value, bytes) else str(value)
        )
        if not text.isascii() and text not in seen:
            seen.add(text)
            out.append(text)
    return out


def _all_ascii_text(arr: np.ndarray) -> bool:
    """Vectorised "is every value plain ASCII" for a ``str``/``object`` column.

    As fixed-width UTF-32 (NumPy ``U``), a value is ASCII exactly when every
    code point is below 0x80, which one ``max`` over the buffer settles.  Bytes
    or mixed objects take the per-value path instead (``False`` here).
    """
    if arr.dtype.kind == "O":
        # Only text (or missing values, which the per-value path skips or
        # renders as ASCII anyway): str() of a bytes value is its ASCII repr.
        if not set(map(type, arr.tolist())) <= {str, type(None), float}:
            return False
        arr = arr.astype("U")
    return int(np.max(np.ascontiguousarray(arr).view(np.uint32))) < 0x80


def ascii_violations(genomes: Any, contigs: Any) -> list[tuple[str, str, list[str]]]:
    """Find text that would break cooler compatibility in the two name tables.

    *genomes* and *contigs* are anything that maps a column name to a sequence
    of values — an ``h5py.Group`` or a ``pandas.DataFrame`` both qualify — so
    the same rule serves the writers (which hold DataFrames) and
    :func:`validate` (which holds the on-disk groups).

    The two tables are checked to different depths on purpose:

    - **Every** string column of ``/contigs``, because ``/chroms`` is a soft
      link to it and cooler reads the whole group.
    - Only ``name`` in ``/genomes``, because cooler never sees that group; the
      names escape into cooler only as chrom names, when ``aggregate --level
      genome`` writes them into a ``.cool``.  An accented ``phylum`` column
      alongside them is metacooler-only metadata and stays legal.

    Returns:
        ``(group, column, offending values)`` triples, empty if the tables are
        clean.
    """

    def _column(table: Any, name: str) -> Any | None:
        try:
            column = table[name]
        except (KeyError, IndexError):
            return None
        return column if _is_text_dtype(getattr(column, "dtype", None)) else None

    found: list[tuple[str, str, list[str]]] = []
    for column_name in list(contigs):
        column = _column(contigs, str(column_name))
        if column is None:
            continue
        bad = non_ascii_values(column)
        if bad:
            found.append(("contigs", str(column_name), bad))
    name_column = _column(genomes, "name")
    if name_column is not None:
        bad = non_ascii_values(name_column)
        if bad:
            found.append(("genomes", "name", bad))
    return found


def format_ascii_violations(violations: list[tuple[str, str, list[str]]]) -> str:
    """Render :func:`ascii_violations` output as the body of an error message."""
    lines = []
    for group, column, values in violations:
        shown = ", ".join(repr(v) for v in values[:_MAX_REPORTED_NON_ASCII])
        extra = len(values) - _MAX_REPORTED_NON_ASCII
        if extra > 0:
            shown += f", ... (+{extra} more)"
        lines.append(f"  /{group}.{column}: {shown}")
    lines.append(
        "cooler decodes /chroms — a soft link to /contigs — as ASCII "
        '(`.astype("U")` in cooler/core/_tableops.py), so a non-ASCII byte in '
        "any /contigs column makes cooler.Cooler(), and therefore MetaCooler() "
        "which opens through it, raise UnicodeDecodeError on a file that is "
        "otherwise perfectly well formed. Genome names meet the same assumption "
        "on the way out, where `aggregate --level genome` writes them into a "
        ".cool as chrom names. Rename to ASCII, or drop the offending column."
    )
    return "\n".join(lines)


def is_metacooler(uri: str | Path) -> bool:
    """Return ``True`` if *uri* points to a valid ``.metacool`` file.

    Checks for the ``metacooler-format`` HDF5 attribute equal to
    ``HDF5::MetaCooler`` and the presence of the ``/genomes`` group.
    Note that ``cooler.fileops.is_cooler()`` will *also* return ``True``
    for a metacool file because of the soft-link ``chroms → contigs``
    and the ``format = "HDF5::Cooler"`` attribute.

    Accepts the same ``file::group`` URI syntax as :func:`validate`, so
    ``is_metacooler("reps.mmetacool::entries/rep1")`` tests the entry rather
    than the collection root.

    Args:
        uri: Path to the file to test, optionally followed by ``::group``.

    Returns:
        ``True`` if the target is a valid metacool file or entry, ``False``
        otherwise (including if the file does not exist or cannot be opened).
    """
    from metacooler.uri import parse_uri

    try:
        path, group_path = parse_uri(str(uri))
    except ValueError:
        return False
    if not path.exists():
        return False
    try:
        with h5py.File(path, "r") as froot:
            key = group_path.lstrip("/")
            if key and key not in froot:
                return False
            node = froot[key] if key else froot
            if not isinstance(node, h5py.Group):
                return False
            if _attr(node, "metacooler-format") != METACOOLER_FORMAT:
                return False
            return all(
                g in node for g in ("genomes", "contigs", "bins", "pixels", "indexes")
            )
    except Exception:
        return False


def validate(uri: str | Path, *, full: bool = True) -> None:
    """Validate that *uri* is a well-formed ``.metacool`` file.

    Performs a structural integrity check: required groups, columns,
    indexes, and cross-count consistency.

    Every check is O(n_bins) / O(n_contigs) at worst — the pixel table is
    never scanned end to end.  That is still seconds on a multi-million-contig
    metagenome, so ``MetaCooler()`` only runs the *structural* subset
    (``full=False``) on open; ``metacooler check`` (:func:`check`) and every
    writer run the whole thing.

    Args:
        uri: Path to the ``.metacool`` file, or a URI of the form
            ``file.mmetacool::entries/entry`` to validate a sub-group inside
            an mmetacool file.
        full: If ``False``, stop after the checks that cost O(n_columns)
            reads: format attributes, required groups and columns, equal
            column lengths, the ``/chroms`` link, the count attributes, and
            the length and endpoints of every offset index.  Those are what a
            reader needs before it can trust an index lookup; the O(n_bins)
            content checks (bin geometry, offset monotonicity, genome tables,
            names, pixel samples) are skipped.

    Raises:
        MetaCoolerFormatError: If any required group, dataset, or attribute
            is missing or malformed, or if the URI names a group that does
            not exist.
    """
    from metacooler.uri import parse_uri

    file_path, group_path = parse_uri(str(uri))
    if not file_path.exists():
        raise MetaCoolerFormatError(f"File not found: {file_path}")

    with h5py.File(file_path, "r") as _froot:
        # Resolve the group named by the URI.  A typo used to surface as a bare
        # h5py KeyError, contradicting the documented contract that every
        # failure of this function is a MetaCoolerFormatError.
        key = group_path.lstrip("/")
        if key:
            if key not in _froot:
                available = sorted(_froot.keys())
                raise MetaCoolerFormatError(
                    f"Group {group_path!r} not found in {file_path}. "
                    f"Top-level keys: {available[:20]}"
                )
            node = _froot[key]
            if not isinstance(node, h5py.Group):
                raise MetaCoolerFormatError(
                    f"{group_path!r} in {file_path} is a "
                    f"{type(node).__name__}, not an HDF5 group"
                )
            f = node
        else:
            f = _froot
        # --- format attributes ---
        fmt = f.attrs.get("format")
        if fmt != COOLER_FORMAT:
            raise MetaCoolerFormatError(
                f"Expected format='{COOLER_FORMAT}', got {fmt!r}"
            )

        mfmt = f.attrs.get("metacooler-format")
        if mfmt != METACOOLER_FORMAT:
            raise MetaCoolerFormatError(
                f"Expected metacooler-format='{METACOOLER_FORMAT}', got {mfmt!r}"
            )

        # --- required groups ---
        for grp in ("genomes", "contigs", "bins", "pixels", "indexes"):
            if grp not in f:
                raise MetaCoolerFormatError(f"Missing required group: /{grp}")

        # --- genomes table ---
        g = f["genomes"]
        for col in ("name", "length", "n_contigs", "n_bins"):
            if col not in g:
                raise MetaCoolerFormatError(f"Missing column in /genomes: {col}")

        # --- contigs table ---
        c = f["contigs"]
        for col in ("name", "length", "genome_id"):
            if col not in c:
                raise MetaCoolerFormatError(f"Missing column in /contigs: {col}")

        # --- bins table ---
        b = f["bins"]
        for col in ("chrom", "start", "end"):
            if col not in b:
                raise MetaCoolerFormatError(f"Missing column in /bins: {col}")

        # --- pixels table ---
        p = f["pixels"]
        for col in ("bin1_id", "bin2_id", "count"):
            if col not in p:
                raise MetaCoolerFormatError(f"Missing column in /pixels: {col}")

        # --- indexes ---
        idx = f["indexes"]
        for ds in ("chrom_offset", "bin1_offset"):
            if ds not in idx:
                raise MetaCoolerFormatError(f"Missing index dataset: /indexes/{ds}")

        # --- per-group column lengths must agree, then cross-check counts ---
        n_genomes = _table_length(g, "genomes")
        n_contigs = _table_length(c, "contigs")
        # --- the labels and the fingerprints of /genomes, the aggregates
        # of /contigs ---
        _check_genome_columns(g)
        contig_aggregates(c)
        n_bins = _table_length(b, "bins")
        n_pixels = _table_length(p, "pixels")
        if n_pixels == 0:
            logger.warning("Empty pixels table")
        if n_contigs == 0:
            raise MetaCoolerFormatError("/contigs table is empty")
        if n_genomes == 0:
            raise MetaCoolerFormatError("/genomes table is empty")

        # --- /chroms must be a soft link to /contigs (cooler compatibility) ---
        link = f.get("chroms", getlink=True)
        if not isinstance(link, h5py.SoftLink):
            raise MetaCoolerFormatError(
                "/chroms must be a soft link to /contigs for cooler compatibility"
            )
        # Resolve the link rather than compare its last path component: an
        # absolute "/contigs" is dangling once the map is copied into an
        # .mmetacool entry, and "/nowhere/contigs" or another entry's contigs
        # used to pass, after which MetaCooler() raised an AttributeError.
        target = f.get("chroms")
        if target is None or target != c:
            where = "resolves to nothing" if target is None else "resolves elsewhere"
            raise MetaCoolerFormatError(
                f"/chroms soft link must resolve to this map's /contigs, but "
                f"{link.path!r} {where}"
            )

        # --- attribute consistency ---
        # Every one of these is optional (docs/format.md allows a file written
        # by an older writer to omit them), but must agree with the tables when
        # present.  ``ngenomes`` used to be the only documented count with no
        # check, which made it silently drift from /genomes.
        for attr_name, actual, label in (
            ("nchroms", n_contigs, "len(/contigs)"),
            ("ngenomes", n_genomes, "len(/genomes)"),
            ("nbins", n_bins, "len(/bins)"),
            ("nnz", n_pixels, "len(/pixels)"),
        ):
            declared = _int_attr(f, attr_name)
            if declared is not None and declared != actual:
                raise MetaCoolerFormatError(
                    f"attrs[{attr_name!r}] ({declared}) != {label} ({actual})"
                )

        mfmt_version = _int_attr(f, "metacooler-format-version")
        if mfmt_version is not None and mfmt_version != METACOOLER_FORMAT_VERSION:
            raise MetaCoolerFormatError(
                f"attrs['metacooler-format-version'] is {mfmt_version}; this "
                f"metacooler only understands version {METACOOLER_FORMAT_VERSION}"
            )

        storage_mode = _attr(f, "storage-mode")
        if storage_mode is not None and storage_mode not in STORAGE_MODES:
            raise MetaCoolerFormatError(
                f"attrs['storage-mode'] must be one of {sorted(STORAGE_MODES)}, "
                f"got {storage_mode!r}"
            )
        # --- offset indexes: length and endpoints, read without the body ---
        for ds_name, expected_len, total in (
            ("chrom_offset", n_contigs + 1, n_bins),
            ("bin1_offset", n_bins + 1, n_pixels),
            ("genome_offset", n_genomes + 1, n_contigs),
        ):
            if ds_name not in idx:
                raise MetaCoolerFormatError(f"indexes/{ds_name} is missing")
            _check_offset_ends(idx[ds_name], ds_name, expected_len, total)

        clusters = f.get(CLUSTERS_GROUP)
        if clusters is not None:
            if not isinstance(clusters, h5py.Group):
                raise MetaCoolerFormatError("/clusters is not a group")
            _check_clusters_structure(clusters, n_contigs)

        dendrograms = f.get(DENDROGRAMS_GROUP)
        if dendrograms is not None:
            if not isinstance(dendrograms, h5py.Group):
                raise MetaCoolerFormatError("/dendrograms is not a group")
            _check_dendrograms_structure(dendrograms)

        links = f.get(LINKS_GROUP)
        if links is not None:
            if not isinstance(links, h5py.Group):
                raise MetaCoolerFormatError("/links is not a group")
            _check_links_structure(links)

        scaffolds = f.get(SCAFFOLDS_GROUP)
        if scaffolds is not None:
            if not isinstance(scaffolds, h5py.Group):
                raise MetaCoolerFormatError("/scaffolds is not a group")
            _check_scaffolds_structure(scaffolds)

        markers = f.get(MARKERS_GROUP)
        if markers is not None:
            if not isinstance(markers, h5py.Group):
                raise MetaCoolerFormatError("/markers is not a group")
            _check_markers_structure(markers)

        sequences = f.get(SEQUENCES_GROUP)
        if sequences is not None:
            if not isinstance(sequences, h5py.Group):
                raise MetaCoolerFormatError("/sequences is not a group")
            _check_sequences_structure(sequences)

        taxonomy = f.get(TAXONOMY_GROUP)
        if taxonomy is not None:
            if not isinstance(taxonomy, h5py.Group):
                raise MetaCoolerFormatError("/taxonomy is not a group")
            _check_taxonomy_structure(taxonomy)

        if not full:
            return

        if storage_mode == "square":
            logger.warning(
                "storage-mode='square': skipping the upper-triangle check "
                "(metacooler writes 'symmetric-upper')"
            )

        # --- name uniqueness ---
        if _has_duplicates(np.array(c["name"])):
            raise MetaCoolerFormatError("contig names are not unique")
        if _has_duplicates(np.array(g["name"])):
            raise MetaCoolerFormatError("genome names are not unique")

        # --- names must be ASCII (cooler compatibility) ---
        # Without this, a file with an accented contig name passes every other
        # check here and then raises UnicodeDecodeError the moment cooler opens
        # it — validate() vouching for a file that cannot be read.
        violations = ascii_violations(g, c)
        if violations:
            raise MetaCoolerFormatError(
                f"{file_path} holds names cooler cannot decode:\n"
                + format_ascii_violations(violations)
            )

        # --- contig lengths must be positive ---
        contig_lengths = np.array(c["length"]).astype(np.int64)
        if (contig_lengths <= 0).any():
            raise MetaCoolerFormatError("contig lengths must be positive (> 0)")

        # --- bins/chrom range and ordering ---
        bins_chrom = np.array(b["chrom"]).astype(np.int64)
        if n_bins > 0:
            if np.min(bins_chrom) < 0 or np.max(bins_chrom) >= n_contigs:
                raise MetaCoolerFormatError(
                    f"bins/chrom values out of range [0, {n_contigs})"
                )
            if np.any(np.diff(bins_chrom) < 0):
                raise MetaCoolerFormatError("bins are not sorted by contig (chrom)")

        # --- bins geometry ---
        # Fully vectorised, O(n_bins).  Without this an int32 overflow in a bin
        # tiler can write negative starts, or a stale /contigs/length can leave
        # bins hanging off the end of their contig, and the file still validates.
        bins_start = np.array(b["start"]).astype(np.int64)
        bins_end = np.array(b["end"]).astype(np.int64)
        if n_bins > 0:
            if (bins_start < 0).any():
                bad = int(np.argmax(bins_start < 0))
                raise MetaCoolerFormatError(
                    f"bins/start must be non-negative (bin {bad} starts at "
                    f"{int(bins_start[bad])}); this is the signature of an "
                    "integer overflow in the bin tiler"
                )
            empty_or_inverted = bins_start >= bins_end
            if empty_or_inverted.any():
                bad = int(np.argmax(empty_or_inverted))
                raise MetaCoolerFormatError(
                    f"bins must satisfy start < end (bin {bad}: "
                    f"start={int(bins_start[bad])}, end={int(bins_end[bad])})"
                )
            past_end = bins_end > contig_lengths[bins_chrom]
            if past_end.any():
                bad = int(np.argmax(past_end))
                raise MetaCoolerFormatError(
                    f"bin {bad} ends at {int(bins_end[bad])} but its contig "
                    f"({int(bins_chrom[bad])}) is only "
                    f"{int(contig_lengths[bins_chrom[bad]])} bp long"
                )
            same_contig = bins_chrom[1:] == bins_chrom[:-1]
            overlapping = same_contig & (bins_start[1:] < bins_end[:-1])
            if overlapping.any():
                bad = int(np.argmax(overlapping))
                raise MetaCoolerFormatError(
                    f"bins {bad} and {bad + 1} overlap or are out of order within "
                    f"contig {int(bins_chrom[bad])}: "
                    f"[{int(bins_start[bad])}, {int(bins_end[bad])}) then "
                    f"[{int(bins_start[bad + 1])}, {int(bins_end[bad + 1])})"
                )

        # --- bin-size must describe the bins it claims to describe ---
        bin_type = _attr(f, "bin-type")
        if bin_type is not None and bin_type not in ("fixed", "variable"):
            raise MetaCoolerFormatError(
                f"attrs['bin-type'] must be 'fixed' or 'variable', got {bin_type!r}"
            )
        bin_size = _int_attr(f, "bin-size")
        if bin_type == "fixed" and bin_size is None:
            raise MetaCoolerFormatError(
                "attrs['bin-type']='fixed' but attrs['bin-size'] is missing or null"
            )
        if bin_type == "variable" and bin_size is not None:
            logger.warning(
                "attrs['bin-type']='variable' but attrs['bin-size']=%d; "
                "downstream tools will disagree about the resolution",
                bin_size,
            )
        if bin_size is not None and bin_size <= 0:
            raise MetaCoolerFormatError(
                f"attrs['bin-size'] must be positive, got {bin_size}"
            )
        if bin_size is not None and n_bins > 0:
            # cooler's own rule (``cooler.util.get_binsize``): the last bin of
            # each contig may be short, every other bin is exactly binsize.
            is_last_in_contig = np.append(bins_chrom[1:] != bins_chrom[:-1], True)
            widths = bins_end - bins_start
            wrong = ~is_last_in_contig & (widths != bin_size)
            if wrong.any():
                bad = int(np.argmax(wrong))
                raise MetaCoolerFormatError(
                    f"attrs['bin-size'] is {bin_size} but bin {bad} is "
                    f"{int(widths[bad])} bp wide"
                )

        # --- index datasets: shape, endpoints and monotonicity ---
        chrom_offset = np.array(idx["chrom_offset"]).astype(np.int64)
        _check_offset_array(chrom_offset, "chrom_offset", n_contigs + 1, n_bins)
        bin1_offset = np.array(idx["bin1_offset"]).astype(np.int64)
        _check_offset_array(bin1_offset, "bin1_offset", n_bins + 1, n_pixels)
        genome_offset = np.array(idx["genome_offset"]).astype(np.int64)
        _check_offset_array(genome_offset, "genome_offset", n_genomes + 1, n_contigs)

        # --- contig genome_ids must be in range ---
        genome_ids = np.array(c["genome_id"]).astype(np.int64)
        if np.min(genome_ids) < 0 or np.max(genome_ids) >= n_genomes:
            raise MetaCoolerFormatError(
                f"genome_id values out of range [0, {n_genomes})"
            )

        # --- chrom_offset must be the bin-count CSR over the (sorted) bins ---
        expected_chrom = np.zeros(n_contigs + 1, dtype=np.int64)
        if n_bins > 0:
            expected_chrom[1:] = np.cumsum(np.bincount(bins_chrom, minlength=n_contigs))
        if not np.array_equal(chrom_offset, expected_chrom):
            raise MetaCoolerFormatError(
                "chrom_offset is inconsistent with the bins table"
            )

        genome_contig_counts = np.bincount(genome_ids, minlength=n_genomes)
        # genome_offset only *means* anything when the contigs are physically
        # laid out grouped by ascending genome_id: for `alpha`, `fasta` and
        # `cool` orderings the array is still written (docs/format.md:111
        # describes it unconditionally) but it cannot delimit a genome's contig
        # block, so only its shape/monotonicity — checked above — is validated.
        ordering = _attr(f, "contig-ordering")
        if ordering in GENOME_GROUPED_ORDERINGS:
            if np.any(np.diff(genome_ids) < 0):
                raise MetaCoolerFormatError(
                    f"contig-ordering={ordering!r} requires contigs grouped by "
                    "ascending genome_id, but the genome_id sequence is not "
                    "non-decreasing, so genome_offset does not match the physical "
                    "contig layout"
                )
            expected_genome = np.zeros(n_genomes + 1, dtype=np.int64)
            expected_genome[1:] = np.cumsum(genome_contig_counts)
            if not np.array_equal(genome_offset, expected_genome):
                raise MetaCoolerFormatError(
                    f"genome_offset {genome_offset.tolist()} is inconsistent with "
                    f"the contig genome_id counts; expected "
                    f"{expected_genome.tolist()}"
                )

        # --- genomes/n_contigs, n_bins and length must match reality ---
        if not np.array_equal(
            np.array(g["n_contigs"]).astype(np.int64), genome_contig_counts
        ):
            raise MetaCoolerFormatError(
                "genomes/n_contigs does not match the contigs table"
            )
        if n_bins > 0:
            genome_bin_counts = np.bincount(genome_ids[bins_chrom], minlength=n_genomes)
        else:
            genome_bin_counts = np.zeros(n_genomes, dtype=np.int64)
        if not np.array_equal(
            np.array(g["n_bins"]).astype(np.int64), genome_bin_counts
        ):
            raise MetaCoolerFormatError("genomes/n_bins does not match the bins table")
        genome_lengths = np.array(g["length"]).astype(np.int64)
        expected_lengths = np.bincount(
            genome_ids, weights=contig_lengths.astype(np.float64), minlength=n_genomes
        ).astype(np.int64)
        if not np.array_equal(genome_lengths, expected_lengths):
            bad = int(np.argmax(genome_lengths != expected_lengths))
            raise MetaCoolerFormatError(
                f"genomes/length does not match the contigs table: genome {bad} "
                f"declares {int(genome_lengths[bad])} bp but its contigs sum to "
                f"{int(expected_lengths[bad])} bp"
            )

        # --- the groups whose ids are rows of the map's units, when the map
        # has them: those that still match the map (a group kept as it was by
        # a writer that moved its units is not shown, not refused) ---
        unmatched = unmatched_groups(f)
        if clusters is not None and CLUSTERS_GROUP not in unmatched:
            _check_clusters(clusters, n_contigs, contig_lengths.astype(np.int64))
        if dendrograms is not None and DENDROGRAMS_GROUP not in unmatched:
            _check_dendrograms(dendrograms, genome_ids, n_genomes)
        if links is not None:
            _check_links(links, f, unmatched)
        if scaffolds is not None and SCAFFOLDS_GROUP not in unmatched:
            _check_scaffolds(scaffolds, f)
        if markers is not None and MARKERS_GROUP not in unmatched:
            _check_markers(markers, n_contigs)
        if sequences is not None and SEQUENCES_GROUP not in unmatched:
            _check_sequences(sequences, contig_lengths.astype(np.int64))
        if taxonomy is not None:
            _check_taxonomy(taxonomy)

        # --- pixel ordering, range, and upper-triangle ---
        # Global bin1_id ordering is proven by the monotonicity of bin1_offset
        # (checked above, O(n_bins)); a full pass over the pixel table would be
        # O(n_pixels) and this function runs on every file open.  What is left
        # is checked on three sampled windows — head, middle and tail — each of
        # which is additionally reconciled against bin1_offset, so an interior
        # scramble no longer slips through the way it did with head/tail-only
        # sampling.
        if n_pixels > 0:
            window = min(PIXEL_SAMPLE_SIZE, n_pixels)
            starts = sorted(
                {0, max(0, (n_pixels - window) // 2), max(0, n_pixels - window)}
            )
            for start in starts:
                stop = min(start + window, n_pixels)
                positions = np.arange(start, stop)
                b1 = np.array(p["bin1_id"][start:stop]).astype(np.int64)
                b2 = np.array(p["bin2_id"][start:stop]).astype(np.int64)
                if np.min(b1) < 0 or np.max(b2) >= n_bins:
                    raise MetaCoolerFormatError(
                        f"pixel bin ids out of range [0, {n_bins})"
                    )
                if storage_mode != "square" and np.any(b1 > b2):
                    raise MetaCoolerFormatError(
                        "pixels are not upper-triangular (bin1_id <= bin2_id)"
                    )
                # Strictly increasing: a repeated (bin1, bin2) pair is a
                # duplicate pixel, which cooler sums on some reads and not on
                # others, so the stored counts no longer define one matrix.
                if len(b1) > 1 and not np.all(
                    (b1[:-1] < b1[1:]) | ((b1[:-1] == b1[1:]) & (b2[:-1] < b2[1:]))
                ):
                    raise MetaCoolerFormatError(
                        "pixels are not sorted by (bin1_id, bin2_id), or a "
                        "(bin1_id, bin2_id) pair is repeated"
                    )
                # Each sampled row must live in the bin1_offset slot that claims
                # it; this ties the (cheap) index check to the actual pixels.
                owner = np.searchsorted(bin1_offset, positions, side="right") - 1
                if not np.array_equal(owner, b1):
                    bad = int(np.argmax(owner != b1))
                    raise MetaCoolerFormatError(
                        f"bin1_offset disagrees with pixels/bin1_id at row "
                        f"{start + bad}: the index places it in bin "
                        f"{int(owner[bad])}, the pixel says {int(b1[bad])}"
                    )


# ------------------------------------------------------------------
# MMetaCooler helpers
# ------------------------------------------------------------------


def is_mmetacooler(uri: str | Path) -> bool:
    """Return ``True`` if *uri* points to a valid ``.mmetacool`` file.

    Checks for the ``format`` attribute equal to ``HDF5::MMetaCooler`` and
    the presence of the top-level ``entries/`` group.

    Args:
        uri: Path to the file to test.

    Returns:
        ``True`` if the file is a valid mmetacool collection, ``False``
        otherwise (including if the file does not exist or cannot be
        opened).
    """
    path = Path(uri)
    if not path.exists():
        return False
    try:
        with h5py.File(path, "r") as f:
            fmt = f.attrs.get("format")
            if fmt != MMETACOOLER_FORMAT:
                return False
            return "entries" in f
    except Exception:
        return False


def validate_mmetacooler(uri: str | Path) -> None:
    """Validate that *uri* is a well-formed ``.mmetacool`` file.

    Checks top-level attributes and the ``entries/`` group, then runs the
    full :func:`validate` on every entry.  Entry failures are collected and
    reported together rather than stopping at the first one, so a
    multi-resolution file is diagnosed in a single pass.

    Args:
        uri: Path to the ``.mmetacool`` file to validate.

    Raises:
        MetaCoolerFormatError: If the structure is invalid, or if any entry
            is not a well-formed metacooler.
    """
    path = Path(uri)
    if not path.exists():
        raise MetaCoolerFormatError(f"File not found: {path}")

    errors: list[str] = []
    to_validate: list[str] = []

    with h5py.File(path, "r") as f:
        fmt = f.attrs.get("format")
        if fmt != MMETACOOLER_FORMAT:
            raise MetaCoolerFormatError(
                f"Expected format='{MMETACOOLER_FORMAT}', got {fmt!r}"
            )

        fv = f.attrs.get("format-version")
        if fv is None:
            raise MetaCoolerFormatError("Missing 'format-version' attribute.")

        if "entries" not in f:
            raise MetaCoolerFormatError("Missing required key: /entries")

        grp = f["entries"]
        for name in grp:
            entry = grp[name]
            # Each entry must have the core metacooler tables
            missing = [
                tbl
                for tbl in ("bins", "pixels", "contigs", "genomes", "indexes")
                if tbl not in entry
            ]
            if missing:
                errors.append(
                    f"Entry {name!r} missing required group: {', '.join(missing)}"
                )
            else:
                to_validate.append(name)

    # Run the per-entry validation with the collection closed: validate()
    # reopens the file itself.
    for name in to_validate:
        try:
            validate(f"{path}::entries/{name}")
        except MetaCoolerFormatError as exc:
            errors.append(f"Entry {name!r}: {exc}")

    if errors:
        raise MetaCoolerFormatError(
            f"{path} is not a well-formed .mmetacool file:\n  - "
            + "\n  - ".join(errors)
        )


def list_entry_names(uri: str | Path) -> list[str]:
    """Return the bare names of every entry in an ``.mmetacool`` file.

    Single implementation of the ``/entries`` scan.  The two public spellings
    differ only in their return convention and both derive from this:
    :func:`list_metacoolers` yields URI-ready group paths, while
    :func:`metacooler.io.mmetacool.list_entries` yields bare names.

    Args:
        uri: Path to the ``.mmetacool`` file.

    Returns:
        Entry names in HDF5 iteration order, or ``[]`` if the file has no
        ``entries`` group.
    """
    with h5py.File(Path(uri), "r") as f:
        if "entries" not in f:
            return []
        return list(f["entries"].keys())


def list_metacoolers(uri: str | Path) -> list[str]:
    """Return HDF5 group paths of all metacooler entries in an mmetacool file.

    Returns paths of the form ``/entries/<name>`` for each entry in the
    ``/entries`` group.

    Args:
        uri: Path to the ``.mmetacool`` file.

    Returns:
        List of HDF5 group paths (e.g. ``["/entries/sample1",
        "/entries/sample2"]``).  Returns an empty list if the file has no
        ``entries`` group.
    """
    return [f"/entries/{name}" for name in list_entry_names(uri)]


# ------------------------------------------------------------------
# Integrity report
# ------------------------------------------------------------------


class CheckResult(NamedTuple):
    """One line of a :func:`check` report.

    Attributes:
        name: Short name of the check (e.g. ``"structure"``).
        ok: Whether the check passed.
        detail: What was found — the reason on failure, the evidence on success.
    """

    name: str
    ok: bool
    detail: str


def _resolve_node(froot: h5py.File, group_path: str) -> h5py.Group:
    """Return the group named by a URI group path inside an open file."""
    key = group_path.lstrip("/")
    return froot[key] if key else froot


def _core_dtype_problems(path: Path, group_path: str) -> list[str]:
    """Report core columns whose on-disk dtype kind is unusable.

    :func:`validate` checks that the columns exist and that their *values* are
    consistent, but never looks at their storage type, so a ``bins/start``
    written as float64 or a ``genome_id`` written as a string passes it and then
    fails much later, inside cooler or numpy indexing.

    Args:
        path: Path to the HDF5 file.
        group_path: URI group path of the map to inspect (``"/"`` for a
            top-level ``.metacool``).

    Returns:
        One message per offending column; empty when every core column is
        stored in an acceptable type.
    """
    problems: list[str] = []
    with h5py.File(path, "r") as froot:
        node = _resolve_node(froot, group_path)
        for column, kinds in CORE_COLUMN_KINDS.items():
            if column not in node:
                continue  # absence is validate()'s business, not this check's
            dataset = node[column]
            if not isinstance(dataset, h5py.Dataset):
                problems.append(
                    f"/{column} is a {type(dataset).__name__}, not a table column"
                )
                continue
            if dataset.dtype.kind not in kinds:
                problems.append(
                    f"/{column} is {dataset.dtype} (kind {dataset.dtype.kind!r}); "
                    f"expected one of the kinds {list(kinds)}"
                )
    return problems


def _deep_pixel_problems(path: Path, group_path: str) -> list[str]:
    """Scan the *whole* pixel table and report every invariant it breaks.

    :func:`validate` samples three windows of the pixel table because it runs on
    every ``MetaCooler`` construction; this is the O(nnz) version behind
    ``check --deep``, and it additionally reconciles ``attrs['sum']`` with the
    counts actually stored — the one declared total nothing else checks.

    Args:
        path: Path to the HDF5 file.
        group_path: URI group path of the map to scan.

    Returns:
        At most one message per broken invariant, in the order encountered.
    """
    problems: list[str] = []
    with h5py.File(path, "r") as froot:
        node = _resolve_node(froot, group_path)
        pixels = node["pixels"]
        n_bins = _table_length(node["bins"], "bins")
        n_pixels = _table_length(pixels, "pixels")
        bin1_offset = np.array(node["indexes"]["bin1_offset"]).astype(np.int64)
        square = _attr(node, "storage-mode") == "square"
        integer_counts = np.issubdtype(pixels["count"].dtype, np.integer)

        reported: set[str] = set()

        def once(kind: str, message: str) -> None:
            """Record the first occurrence of each kind of breakage."""
            if kind not in reported:
                reported.add(kind)
                problems.append(message)

        # Only integer counts are totalled: attrs['sum'] is an integer contact
        # count, so there is nothing to reconcile a float weight column against.
        total = 0
        previous: tuple[int, int] | None = None
        for lo in range(0, n_pixels, DEEP_PIXEL_CHUNK):
            hi = min(lo + DEEP_PIXEL_CHUNK, n_pixels)
            b1 = np.array(pixels["bin1_id"][lo:hi]).astype(np.int64)
            b2 = np.array(pixels["bin2_id"][lo:hi]).astype(np.int64)
            if integer_counts:
                total += int(np.array(pixels["count"][lo:hi]).astype(np.int64).sum())

            if (
                np.min(b1) < 0
                or np.min(b2) < 0
                or np.max(b1) >= n_bins
                or np.max(b2) >= n_bins
            ):
                once("range", f"pixel bin ids out of range [0, {n_bins})")
            if not square and np.any(b1 > b2):
                bad = int(np.argmax(b1 > b2))
                once(
                    "triangle",
                    f"pixels are not upper-triangular (bin1_id <= bin2_id): row "
                    f"{lo + bad} is ({int(b1[bad])}, {int(b2[bad])})",
                )
            # Prepend the last row of the previous chunk so the ordering is
            # checked *across* chunk boundaries too, not just within them.
            j1 = np.concatenate(([previous[0]], b1)) if previous else b1
            j2 = np.concatenate(([previous[1]], b2)) if previous else b2
            ordered = (j1[:-1] < j1[1:]) | ((j1[:-1] == j1[1:]) & (j2[:-1] < j2[1:]))
            if len(j1) > 1 and not np.all(ordered):
                k = int(np.argmax(~ordered))  # compares rows k and k + 1 of j1/j2
                bad = k + (0 if previous else 1)
                if j1[k] == j1[k + 1] and j2[k] == j2[k + 1]:
                    message = (
                        f"pixels repeat the (bin1_id, bin2_id) pair of the row "
                        f"before at row {lo + bad} (a duplicate pixel)"
                    )
                else:
                    message = (
                        f"pixels are not sorted by (bin1_id, bin2_id) at row {lo + bad}"
                    )
                once("order", message)
            owner = np.searchsorted(bin1_offset, np.arange(lo, hi), side="right") - 1
            if not np.array_equal(owner, b1):
                bad = int(np.argmax(owner != b1))
                once(
                    "index",
                    f"bin1_offset disagrees with pixels/bin1_id at row {lo + bad}: "
                    f"the index places it in bin {int(owner[bad])}, the pixel says "
                    f"{int(b1[bad])}",
                )
            if hi > lo:
                previous = (int(b1[-1]), int(b2[-1]))

        declared = _int_attr(node, "sum") if integer_counts else None
        if declared is not None and declared != total:
            problems.append(
                f"attrs['sum'] ({declared}) != the sum of pixels/count ({total})"
            )
    return problems


def check(uri: str | Path, deep: bool = False) -> list[CheckResult]:
    """Check the integrity of a ``.metacool`` or ``.mmetacool`` file.

    This is the reporting front end to the validators: it runs
    :func:`validate` / :func:`validate_mmetacooler` and turns their
    all-or-nothing exception into one result row per check, so a caller sees
    every problem at once instead of only the first.  Two checks go beyond
    ``validate``, which is deliberately cheap because it runs on every file
    open: the on-disk dtypes of the core columns, and — under *deep* — a full
    scan of the pixel table.

    Checks are ordered cheapest first and stop early only when a later one
    could not be meaningful (an unreadable file, or one that is not a
    metacooler at all).  A collection is checked entry by entry.

    Args:
        uri: Path to the file, or a ``file.mmetacool::entries/entry`` URI.  A
            bare ``.mmetacool`` path checks every entry.
        deep: Also scan the whole pixel table (O(nnz)) rather than the three
            sampled windows ``validate`` uses, and reconcile ``attrs['sum']``
            with the stored counts; and, in a map that holds the bases of its
            contigs (``/sequences``), compute the md5 of each again.

    Returns:
        The report, one :class:`CheckResult` per check.  The file is sound iff
        every result has ``ok=True``; the function itself does not raise for a
        malformed file.
    """
    from metacooler.uri import parse_uri

    results: list[CheckResult] = []

    try:
        path, group_path = parse_uri(str(uri))
    except ValueError as exc:
        return [CheckResult("readable", False, str(exc))]
    if not path.exists():
        return [CheckResult("readable", False, f"File not found: {path}")]
    try:
        with h5py.File(path, "r") as froot:
            if group_path.lstrip("/") and group_path.lstrip("/") not in froot:
                return [
                    CheckResult(
                        "readable",
                        False,
                        f"Group {group_path!r} not found in {path}; top-level keys: "
                        f"{sorted(froot.keys())[:20]}",
                    )
                ]
    except OSError as exc:
        return [CheckResult("readable", False, f"Cannot open {path} as HDF5: {exc}")]
    results.append(CheckResult("readable", True, f"{path} opens as HDF5"))

    # --- what kind of file is this? ---
    collection = group_path == "/" and is_mmetacooler(path)
    if collection:
        entries = list_metacoolers(path)
        results.append(
            CheckResult(
                "format",
                True,
                f"{MMETACOOLER_FORMAT} collection with {len(entries)} "
                f"{'entry' if len(entries) == 1 else 'entries'}",
            )
        )
        targets = [(name.rsplit("/", 1)[-1], name) for name in entries]
    elif is_metacooler(uri):
        results.append(CheckResult("format", True, METACOOLER_FORMAT))
        targets = [("", group_path)]
    else:
        import cooler.fileops

        cooler_uri = str(path) if group_path == "/" else f"{path}::{group_path}"
        extra = (
            " It is a plain cooler file: convert it with `metacooler create cool`."
            if cooler.fileops.is_cooler(cooler_uri)
            else ""
        )
        results.append(
            CheckResult(
                "format",
                False,
                f"Not a metacool or mmetacool file: no {METACOOLER_FORMAT!r} "
                f"metacooler-format attribute with the expected groups.{extra}",
            )
        )
        return results

    # --- structure: the existing validators, reported instead of raised ---
    def _structure() -> str:
        if collection:
            validate_mmetacooler(path)
            return f"every entry conforms to {METACOOLER_FORMAT}"
        validate(uri)
        return "required groups, columns, indexes and counts are consistent"

    try:
        results.append(CheckResult("structure", True, _structure()))
    except (MetaCoolerFormatError, OSError, KeyError) as exc:
        results.append(CheckResult("structure", False, str(exc)))

    # --- per-map checks ---
    import cooler

    for label, target_group in targets:
        suffix = f" [{label}]" if label else ""
        problems = _core_dtype_problems(path, target_group)
        results.append(
            CheckResult(
                f"dtypes{suffix}",
                not problems,
                "; ".join(problems)
                if problems
                else f"{len(CORE_COLUMN_KINDS)} core columns are stored in usable types",
            )
        )

        target_uri = str(path) if target_group == "/" else f"{path}::{target_group}"
        try:
            clr = cooler.Cooler(target_uri)
            n_bins, _ = clr.shape
            results.append(
                CheckResult(
                    f"cooler-compat{suffix}",
                    True,
                    f"cooler.Cooler() opens it: {len(clr.chromnames)} chroms "
                    f"(= contigs), {n_bins} bins, {clr.info.get('nnz')} pixels",
                )
            )
        except Exception as exc:
            # Deliberately broad: *any* way in which cooler fails to open the
            # file breaks the dual-identity invariant, and the point of this
            # check is to report that rather than propagate it.
            results.append(
                CheckResult(
                    f"cooler-compat{suffix}",
                    False,
                    f"cooler.Cooler() cannot open it — the central metacooler "
                    f"invariant is broken: {type(exc).__name__}: {exc}",
                )
            )

        try:
            stale = _stale_genome_rows(path, target_group)
            unclassified = _stale_lineages(path, target_group)
        except (OSError, KeyError, ValueError, MetaCoolerFormatError) as exc:
            results.append(
                CheckResult(
                    f"genome rows{suffix}",
                    False,
                    f"/genomes and /taxonomy could not be checked against "
                    f"/contigs: {exc}",
                )
            )
        else:
            problems = []
            if stale:
                problems.append(
                    f"{len(stale)} genome(s) hold other contigs than their "
                    f"/genomes row was written for: {_quoted(stale)}. Readers do "
                    "not show their results and QC columns; compute them "
                    "again (docs/format.md#fingerprints)."
                )
            if unclassified:
                problems.append(
                    f"{len(unclassified)} /taxonomy row(s) describe other contigs "
                    "than their genome holds, or a genome the map no longer has: "
                    f"{_quoted(unclassified)}. Readers do not show them; classify "
                    "those genomes again (docs/format.md#taxonomy)."
                )
            results.append(
                CheckResult(
                    f"genome rows{suffix}",
                    not problems,
                    " ".join(problems)
                    if problems
                    else "every /genomes and /taxonomy row describes the contigs "
                    "its genome holds",
                )
            )

        try:
            unmatched = _unmatched_in(path, target_group)
        except (OSError, KeyError, ValueError, MetaCoolerFormatError) as exc:
            results.append(
                CheckResult(
                    f"group ids{suffix}",
                    False,
                    "the link sets, /clusters, /dendrograms, /scaffolds, /markers "
                    f"and /sequences could not be checked against the map's units: "
                    f"{exc}",
                )
            )
        else:
            results.append(
                CheckResult(
                    f"group ids{suffix}",
                    not unmatched,
                    f"{unmatched_words(unmatched)}: kept as they were while their "
                    "units changed, so their ids no longer name what they named. "
                    "Readers do not show them; write them again "
                    "(docs/format.md#digests)."
                    if unmatched
                    else "no link set, /clusters, /dendrograms, /scaffolds, "
                    "/markers or /sequences names units that changed since it was "
                    "written",
                )
            )

        if deep:
            from metacooler.io.sequences import sequence_problems

            try:
                problems = sequence_problems(path, target_group)
            except (OSError, KeyError, ValueError, MetaCoolerFormatError) as exc:
                problems = [f"the sequences could not be read: {exc}"]
            if problems is not None:
                results.append(
                    CheckResult(
                        f"sequences{suffix}",
                        not problems,
                        "; ".join(problems)
                        if problems
                        else "the bases of every contig have the md5 /sequences "
                        "records",
                    )
                )
            try:
                problems = _deep_pixel_problems(path, target_group)
            except (OSError, KeyError, ValueError, MetaCoolerFormatError) as exc:
                problems = [f"the pixel scan could not complete: {exc}"]
            results.append(
                CheckResult(
                    f"pixels{suffix}",
                    not problems,
                    "; ".join(problems)
                    if problems
                    else "every pixel is in range, upper-triangular, sorted, "
                    "indexed by bin1_offset, and summed by attrs['sum']",
                )
            )

    return results


def _stale_genome_rows(path: Path, group_path: str) -> list[str]:
    """The genomes of a map whose ``/genomes`` row was written for other
    contigs than they hold now (see
    :func:`metacooler.io.columns.check_genomes`), by name."""
    from metacooler.io.columns import check_genomes, label_columns

    with h5py.File(path, "r") as f:
        key = group_path.strip("/")
        grp = f[key] if key else f
        checked = check_genomes(
            _decode_table_group(grp["genomes"]),
            contig_names=grp["contigs"]["name"][()],
            genome_ids=grp["contigs"]["genome_id"][()],
            contig_lengths=grp["contigs"]["length"][()],
            contig_bins=np.diff(grp["indexes"]["chrom_offset"][()]),
            labels=label_columns(grp["genomes"]),
        )
    names = checked.table["name"].to_numpy(dtype=object)
    return [str(name) for name in names[checked.stale]]


def _stale_lineages(path: Path, group_path: str) -> list[str]:
    """The genomes of a map whose ``/taxonomy`` row describes other contigs
    than they hold now, by name (``#<id>`` for a genome the map no longer
    has); none without the group."""
    from metacooler.io.taxonomy import read_taxonomy

    with h5py.File(path, "r") as f:
        key = group_path.strip("/")
        grp = f[key] if key else f
        if not isinstance(grp.get(TAXONOMY_GROUP), h5py.Group):
            return []
        return read_taxonomy(grp)[1]


def _unmatched_in(path: Path, group_path: str) -> dict[str, list[str]]:
    """What a map holds that no longer matches its units
    (:func:`unmatched_groups`)."""
    with h5py.File(path, "r") as f:
        key = group_path.strip("/")
        return unmatched_groups(f[key] if key else f)


def _quoted(names: Sequence[str], most: int = 5) -> str:
    """The first *most* of *names*, quoted, and how many more there are."""
    shown = ", ".join(repr(name) for name in names[:most])
    return shown + (f" (+{len(names) - most} more)" if len(names) > most else "")


def read_table(uri: str | Path, group: str) -> pd.DataFrame:
    """Read an HDF5 table group as a pandas DataFrame.

    Matches cooler behaviour: fixed-length byte strings are decoded to
    unicode, and column order follows the HDF5 dataset creation order.

    Args:
        uri: Path to the HDF5 file.
        group: HDF5 group path containing the table datasets (e.g.
            ``"genomes"`` or ``"entries/sample1/contigs"``).

    Returns:
        DataFrame where each HDF5 dataset in *group* becomes a column.
        Byte-string columns are decoded to ``str``; all other dtypes are
        returned as-is.
    """
    path = Path(uri)
    with h5py.File(path, "r", track_order=True) as f:
        return _decode_table_group(f[group])


def _decode_text(data: np.ndarray) -> np.ndarray:
    """A column as stored, its text decoded to ``str`` (like cooler).

    Fixed-length bytes, or variable-length text that h5py reads as bytes, are
    decoded as UTF-8 explicitly: ``astype("U")`` decodes as ASCII and raises
    UnicodeDecodeError on any non-ASCII byte (e.g. a "é" in a name), which
    would break every read of a file that metacooler itself wrote. Any other
    column is returned as it is.
    """
    if data.dtype.kind == "S":
        return np.char.decode(data, "utf-8")
    if data.dtype == object and len(data) > 0 and isinstance(data[0], bytes):
        return np.array([x.decode("utf-8") for x in data])
    return data


def _decode_table_group(group: h5py.Group) -> pd.DataFrame:
    """The table an open HDF5 group holds, as :func:`read_table` returns it."""
    return pd.DataFrame({key: _decode_text(group[key][:]) for key in group})
