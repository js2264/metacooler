"""Results and labels: the columns tools and users add to ``/genomes``.

Besides the columns metacooler keeps (:func:`metacooler.schema.reserved_columns`:
the sizes, the fingerprint and the QC columns), ``/genomes`` holds what tools
and users add. Most of it is a *result*: a value computed from the genome's
contigs -- a completeness, a contamination, a classification -- which holds
only as long as the genome holds the same contigs. A column may instead be a
*label* (its HDF5 attribute ``label`` is true): what a user calls the genome
-- a sample, a colour, a note -- which no change of its contigs makes wrong.

The two differ once a genome's contigs change. A label is kept. A result is
blanked, for that genome alone: ``reassign`` writes the results of a genome
whose contigs it changes empty (:func:`blank_rows`), and a reader of a map
whose ``/genomes`` row was written for other contigs than the genome holds
now -- its fingerprint (:mod:`metacooler.fingerprints`) says so -- does not
show them (:func:`check_genomes`). A stale value is worse than no value:
nothing about it looks stale.

``/contigs`` has neither: its rows are the contigs, which no edit changes, and
what was measured of a contig holds of it whatever genome it is in.

``annotate --label`` marks the columns it names labels, and
:attr:`metacooler.MetaCooler.labels` reads them back. A ``/contigs`` column
may say how metacooler aggregates it per genome and per cluster, on read
(its ``aggregate`` attribute, see docs/format.md#aggregates):
``annotate --aggregate`` declares it, and the writers that rebuild
``/contigs`` declare it again (:func:`mark_aggregates`).
"""

from __future__ import annotations

import logging
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass

import h5py
import numpy as np
import pandas as pd

from metacooler.fingerprints import genome_fingerprints
from metacooler.qc import is_qc_column
from metacooler.schema import (
    AGGREGATE_ATTR,
    GENOME_FINGERPRINT,
    LABEL_ATTR,
    ordered_columns,
    reserved_columns,
)

logger = logging.getLogger("metacooler")

#: How many genome names a message lists.
_MAX_NAMED = 5


def is_own_genome_column(column: object) -> bool:
    """Whether metacooler keeps the ``/genomes`` column *column* itself: one
    of :func:`~metacooler.schema.reserved_columns`, or a ``qc_*`` column."""
    return column in reserved_columns("genomes") or is_qc_column("genomes", column)


def is_label(dataset: h5py.Dataset) -> bool:
    """Whether a ``/genomes`` column is a label: its ``label`` attribute is
    true."""
    value = dataset.attrs.get(LABEL_ATTR)
    if value is None or np.size(value) != 1:
        return False
    return bool(np.asarray(value).reshape(-1)[0])


def label_columns(genomes: h5py.Group) -> list[str]:
    """The labels of a ``/genomes`` group, in table order: its columns whose
    ``label`` attribute is true, but metacooler's own, which are neither."""
    return [
        name
        for name, node in genomes.items()
        if isinstance(node, h5py.Dataset)
        and not is_own_genome_column(name)
        and is_label(node)
    ]


def mark_labels(genomes: h5py.Group, names: Iterable[str]) -> None:
    """Make the columns *names* of a ``/genomes`` group labels: those it
    holds, metacooler's own aside."""
    for name in names:
        node = genomes.get(name)
        if isinstance(node, h5py.Dataset) and not is_own_genome_column(name):
            node.attrs[LABEL_ATTR] = True


def mark_aggregates(
    contigs: h5py.Group, aggregates: Mapping[str, Sequence[str]]
) -> None:
    """Declare the aggregates of the columns of a ``/contigs`` group (see
    docs/format.md#aggregates): of those it holds, an empty list removing a
    column's."""
    for name, kinds in aggregates.items():
        node = contigs.get(name)
        if not isinstance(node, h5py.Dataset):
            continue
        if kinds:
            node.attrs[AGGREGATE_ATTR] = np.array(
                list(kinds), dtype=h5py.string_dtype()
            )
        elif AGGREGATE_ATTR in node.attrs:
            del node.attrs[AGGREGATE_ATTR]


def result_columns(columns: Iterable[object], labels: Iterable[str]) -> list[str]:
    """The results among the columns of a ``/genomes`` table: those neither
    metacooler keeps nor the labels *labels* are, in table order."""
    held = set(labels)
    return [
        str(column)
        for column in columns
        if not is_own_genome_column(column) and column not in held
    ]


def blanked(values: object, rows: np.ndarray) -> np.ndarray:
    """*values*, a column, with the rows *rows* (positions, or a mask) empty:
    ``NaN`` for a number (an integer column becomes a float one, which can
    hold it), ``""`` for text, as a missing value is stored."""
    array = np.asarray(values)
    rows = np.asarray(rows)
    if not (rows.any() if rows.dtype == bool else rows.size):
        return array
    if array.dtype.kind in "iub":
        array = array.astype(np.float64)
    elif array.dtype.kind == "f":
        array = array.copy()
    else:
        array = array.astype(object)
    array[rows] = np.nan if array.dtype.kind == "f" else ""
    return array


def blank_rows(
    frame: pd.DataFrame, columns: Sequence[str], rows: np.ndarray
) -> pd.DataFrame:
    """A copy of *frame* with the columns *columns* empty in the rows *rows*
    (positions, or a mask), as :func:`blanked` empties them."""
    out = frame.copy()
    for column in columns:
        out[column] = blanked(out[column].to_numpy(), rows)
    return out


def with_fingerprints(
    genomes: pd.DataFrame, contig_names: object, genome_ids: object
) -> pd.DataFrame:
    """*genomes*, a ``/genomes`` table about to be written, with the
    fingerprint of each genome's contigs, and its columns in the order a map
    lists them (:func:`~metacooler.schema.ordered_columns`).

    Only for a table whose values describe the contigs *genome_ids* gives
    each genome: one a writer built for them, or read from the map with the
    results of a stale genome hidden (:func:`check_genomes`). A fingerprint
    written next to a value computed for other contigs would make it look
    true.

    Args:
        genomes: The table.
        contig_names: ``/contigs/name``.
        genome_ids: ``/contigs/genome_id``.
    """
    out = genomes.copy()
    out[GENOME_FINGERPRINT] = genome_fingerprints(
        np.asarray(contig_names), np.asarray(genome_ids), len(out)
    )
    return out[ordered_columns("genomes", out.columns)]


@dataclass(frozen=True)
class GenomeCheck:
    """A ``/genomes`` table checked against the contigs its genomes hold now
    (see :func:`check_genomes`).

    Attributes:
        table: The table as a reader shows it: its sizes counted from the
            contigs, its fingerprints those of the contigs, the results and
            QC columns of a stale genome empty, and its columns in the order
            a map lists them.
        stale: Which rows were written for other contigs than their genome
            holds: their fingerprint is not the fingerprint of the contigs
            (or, in a map that stores none, their contig or base count is not
            theirs).
        resized: Which rows store sizes (``length``, ``n_contigs``,
            ``n_bins``) other than the contigs count.
    """

    table: pd.DataFrame
    stale: np.ndarray
    resized: np.ndarray


def check_genomes(
    stored: pd.DataFrame,
    *,
    contig_names: object,
    genome_ids: object,
    contig_lengths: object,
    contig_bins: object,
    labels: Iterable[str] = (),
) -> GenomeCheck:
    """Check a ``/genomes`` table against the contigs ``/contigs`` gives each
    genome now.

    A row is stale when it was written for other contigs: its stored
    fingerprint is not the fingerprint of the genome's contigs, or, in a map
    that stores no fingerprint, its contig or base count is not theirs. Its
    results (:func:`result_columns`) and QC columns are emptied, its labels
    kept. Every size is counted from the contigs, whatever was stored.

    Args:
        stored: ``/genomes`` as stored.
        contig_names: ``/contigs/name``.
        genome_ids: ``/contigs/genome_id``.
        contig_lengths: ``/contigs/length``.
        contig_bins: How many bins each contig has (``diff`` of
            ``indexes/chrom_offset``).
        labels: The labels of the table (:func:`label_columns`).

    Returns:
        The table checked. A table that a genome id does not index, which
        validation refuses, is returned as stored, with nothing stale.
    """
    n = len(stored)
    ids: np.ndarray = np.asarray(genome_ids, dtype=np.int64)
    none = np.zeros(n, dtype=bool)
    if len(ids) and (ids.min() < 0 or ids.max() >= n):
        ordered = stored[ordered_columns("genomes", stored.columns)]
        return GenomeCheck(ordered, none, none)
    counted = {
        "length": _sums(ids, contig_lengths, n),
        "n_contigs": np.bincount(ids, minlength=n).astype(np.int64),
        "n_bins": _sums(ids, contig_bins, n),
    }
    resized = none.copy()
    for column, values in counted.items():
        if column in stored.columns:
            resized |= stored[column].to_numpy().astype(np.int64) != values
    computed = genome_fingerprints(np.asarray(contig_names), ids, n)
    if GENOME_FINGERPRINT in stored.columns:
        stale = stored[GENOME_FINGERPRINT].to_numpy().astype(np.uint64) != computed
    else:
        stale = none.copy()
        for column in ("length", "n_contigs"):
            if column in stored.columns:
                stale |= stored[column].to_numpy().astype(np.int64) != counted[column]
    table = stored.copy()
    if resized.any():
        for column, values in counted.items():
            if column in table.columns:
                table[column] = values.astype(table[column].dtype)
    if GENOME_FINGERPRINT in table.columns:
        table[GENOME_FINGERPRINT] = computed
    if stale.any():
        hidden = [
            *result_columns(table.columns, labels),
            *(c for c in table.columns if is_qc_column("genomes", c)),
        ]
        table = blank_rows(table, hidden, stale)
    ordered = table[ordered_columns("genomes", table.columns)]
    return GenomeCheck(ordered, stale, resized)


def refresh_genomes(grp: h5py.Group, *, fresh: Iterable[str] = ()) -> list[str]:
    """Write the ``/genomes`` of the map *grp* as a reader shows it
    (:func:`check_genomes`): its sizes counted from the contigs, the
    fingerprint of each genome's contigs, and the results and QC columns of a
    stale genome empty -- but for the columns *fresh*, which the writer has
    just computed from the contigs the genomes hold now.

    For a writer that edits ``/genomes`` where it is (``annotate``, ``qc
    --store``, ``merge``): the map it leaves has no stale row, so what it wrote
    is shown. A writer that builds the table from what a reader read
    (:func:`with_fingerprints`) needs none of it.

    Args:
        grp: The map's group, open for writing.
        fresh: Columns the writer has just computed: never emptied.

    Returns:
        The names of the stale genomes, whose results were emptied.
    """
    from metacooler.io._utils import order_table_group, write_column
    from metacooler.schema import _decode_table_group

    genomes = grp["genomes"]
    contigs = grp["contigs"]
    stored = _decode_table_group(genomes)
    checked = check_genomes(
        stored,
        contig_names=contigs["name"][()],
        genome_ids=contigs["genome_id"][()],
        contig_lengths=contigs["length"][()],
        contig_bins=np.diff(grp["indexes"]["chrom_offset"][()]),
        labels=label_columns(genomes),
    )
    keep = set(fresh)
    table = checked.table
    if GENOME_FINGERPRINT not in table.columns:
        table = with_fingerprints(table, contigs["name"][()], contigs["genome_id"][()])
    rewrite = [
        column
        for column in table.columns
        if column not in keep
        and (column not in stored.columns or not _same(stored[column], table[column]))
    ]
    for column in rewrite:
        attrs = dict(genomes[column].attrs) if column in genomes else {}
        if column in genomes:
            del genomes[column]
        dataset = write_column(genomes, column, table[column].to_numpy())
        for key, value in attrs.items():
            dataset.attrs[key] = value
    if rewrite:
        order_table_group(genomes, "genomes")
    stale = table["name"].to_numpy()[checked.stale].tolist()
    if stale:
        emptied = [
            column
            for column in result_columns(table.columns, label_columns(genomes))
            if column not in keep
        ]
        emptied += [
            c for c in table.columns if is_qc_column("genomes", c) and c not in keep
        ]
        if emptied:
            logger.warning(
                "Emptied the column(s) %s of %d genome(s) that hold other contigs "
                "than they were computed from: %s. Compute them again.",
                ", ".join(emptied),
                len(stale),
                named(stale),
            )
    return stale


def _same(a: pd.Series, b: pd.Series) -> bool:
    """Whether two columns hold the same values, a missing value equal to
    another."""
    left, right = a.to_numpy(), b.to_numpy()
    if left.dtype != right.dtype:
        return False
    return bool(pd.Series(left).equals(pd.Series(right)))


def _sums(ids: np.ndarray, values: object, n: int) -> np.ndarray:
    """The sum of *values* over each genome's contigs, in ``int64``: exact
    below 2**53, which no count of bases or bins reaches."""
    weights = np.asarray(values, dtype=np.float64)
    return np.rint(np.bincount(ids, weights=weights, minlength=n)).astype(np.int64)


def named(names: Sequence[object]) -> str:
    """The first few *names*, quoted, and how many more there are."""
    shown = ", ".join(repr(str(name)) for name in names[:_MAX_NAMED])
    if len(names) > _MAX_NAMED:
        shown += f" (+{len(names) - _MAX_NAMED} more)"
    return shown
