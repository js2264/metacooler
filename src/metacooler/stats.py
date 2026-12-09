"""Statistics of groups of contigs, from their lengths and from the marker
genes found on them: pure numpy and pandas.

A group is any set of a map's contigs: a genome, a cluster of a clustering
round, a set a curation makes. Its N50, L50, N90 and L90 come from the
lengths of its contigs (:func:`length_stats`). A marker gene is single-copy
in nearly every genome of a clade: found once, it says the genome holds that
part of its sequence; found twice, that it holds two (a contamination, or a
mix of strains). A map's ``/markers`` group (docs/format.md#markers) stores
the markers found on each contig, so that the markers of a group are those
of its contigs, summed, and its quality needs no gene to be found again
(:func:`marker_quality`): miComplete's completeness, redundancy and their
weighted forms, in each marker set, the set kept being the one with the
highest weighted completeness, the first of the map's sets on a tie.

A ``/contigs`` column a tool declares an aggregate of (a GC content, a
depth, a count of sites: see docs/format.md#aggregates) gives each group its
mean, weighted by length, or its sum, and its share of the map's total
(:func:`aggregate_stats`).

Every function takes the groups as their members: two arrays, the group and
the contig of each member (a contig may be in several groups, once in each),
and the number of groups; and returns one row per group.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np
import pandas as pd

#: The columns :func:`length_stats` computes, in order.
LENGTH_COLUMNS = ("n50", "l50", "n90", "l90")

#: The columns :func:`marker_quality` computes, in order.
QUALITY_COLUMNS = (
    "marker_set",
    "present_markers",
    "completeness",
    "redundancy",
    "weighted_completeness",
    "weighted_redundancy",
)

#: The columns :func:`marker_stats` computes, in order: the quality, the genes
#: called on the group's contigs, and whether the quality is the one its tool
#: found (:func:`markers_exact`).
MARKER_COLUMNS = (*QUALITY_COLUMNS, "n_genes", "markers_exact")

#: The digits miComplete rounds its numbers to.
_DIGITS = 4


def _members(
    group: np.ndarray, contig: np.ndarray, n_groups: int, n_contigs: int
) -> tuple[np.ndarray, np.ndarray]:
    """The members given, as int64, checked."""
    group = np.asarray(group, dtype=np.int64)
    contig = np.asarray(contig, dtype=np.int64)
    if group.shape != contig.shape:
        raise ValueError("The members need one group and one contig each.")
    if group.size and (group.min() < 0 or group.max() >= n_groups):
        raise ValueError(f"A member's group is not a group of [0, {n_groups}).")
    if contig.size and (contig.min() < 0 or contig.max() >= n_contigs):
        raise ValueError(f"A member's contig is not a contig of [0, {n_contigs}).")
    return group, contig


def aggregate_stats(
    group: np.ndarray,
    contig: np.ndarray,
    n_groups: int,
    lengths: np.ndarray,
    values: Mapping[str, np.ndarray],
    aggregates: Mapping[str, Sequence[str]],
) -> pd.DataFrame:
    """The aggregates of contig columns of each group of contigs.

    A ``mean`` is the mean of the group's contigs, weighted by their lengths;
    a ``sum``, their sum; a ``share``, the group's part of the map's total, in
    percent: of length times value for a mean, of the value for a sum. A
    contig without a value (``NaN``) counts for nothing, its length neither;
    a group without a value has none (``NaN``), nor has a share of a map whose
    total is not positive.

    Args:
        group: The group of each member.
        contig: The contig of each member.
        n_groups: How many groups there are.
        lengths: The length of each contig of the map.
        values: The values of each column aggregated, one per contig of the
            map.
        aggregates: The kinds of each column, as
            :func:`metacooler.schema.check_aggregates` gives them.

    Returns:
        One row per group: for each column, in order, the column (its mean
        or its sum), then ``<column>_share`` for a share; as float64.
    """
    from metacooler.schema import aggregate_names

    lengths = np.asarray(lengths, dtype=np.float64)
    group, contig = _members(group, contig, n_groups, len(lengths))
    out: dict[str, np.ndarray] = {}
    for column, kinds in aggregates.items():
        value = np.asarray(values[column], dtype=np.float64)
        known = ~np.isnan(value)
        if "mean" in kinds:
            mass = np.where(known, lengths * np.where(known, value, 0.0), 0.0)
            weight = np.where(known, lengths, 0.0)
        else:
            mass = np.where(known, value, 0.0)
            weight = known.astype(np.float64)
        total = np.bincount(group, weights=mass[contig], minlength=n_groups)
        held = (
            np.bincount(
                group, weights=known[contig].astype(np.float64), minlength=n_groups
            )
            > 0
        )
        names = aggregate_names(column, kinds)
        own = np.full(n_groups, np.nan)
        if "mean" in kinds:
            sizes = np.bincount(group, weights=weight[contig], minlength=n_groups)
            np.divide(total, sizes, out=own, where=held & (sizes > 0))
        else:
            own[held] = total[held]
        out[names[0]] = own
        if len(names) > 1:
            whole = float(mass.sum())
            share = np.full(n_groups, np.nan)
            if whole > 0:
                share[held] = 100.0 * total[held] / whole
            out[names[1]] = share
    return pd.DataFrame(out, index=pd.RangeIndex(n_groups))


def length_stats(
    group: np.ndarray, contig: np.ndarray, n_groups: int, lengths: np.ndarray
) -> pd.DataFrame:
    """The N50, L50, N90 and L90 of each group of contigs.

    The N50 of a group is the length of the contig at which its contigs, the
    longest first, reach half of its length; its L50, how many contigs that
    takes. N90 and L90 likewise, at 90%. A group of no contig has 0 for all
    four.

    Args:
        group: The group of each member.
        contig: The contig of each member.
        n_groups: How many groups there are.
        lengths: The length of each contig of the map.

    Returns:
        One row per group: :data:`LENGTH_COLUMNS`, as int64.
    """
    lengths = np.asarray(lengths, dtype=np.int64)
    group, contig = _members(group, contig, n_groups, len(lengths))
    length = lengths[contig]
    # The contigs of each group, the longest first.
    order = np.lexsort((-length, group))
    group, length = group[order], length[order]
    sizes = np.bincount(group, minlength=n_groups)
    starts = np.zeros(n_groups + 1, dtype=np.int64)
    starts[1:] = np.cumsum(sizes)
    totals = np.zeros(n_groups, dtype=np.int64)
    np.add.at(totals, group, length)
    running = np.cumsum(length)
    within = running - np.repeat(np.r_[0, running][starts[:-1]], sizes)
    rank = np.arange(len(group)) - np.repeat(starts[:-1], sizes)
    out = {column: np.zeros(n_groups, dtype=np.int64) for column in LENGTH_COLUMNS}
    held = np.flatnonzero(sizes)
    for numerator, denominator, n_column, l_column in (
        (1, 2, "n50", "l50"),
        (9, 10, "n90", "l90"),
    ):
        if not held.size:
            break
        # In integers: the contigs reach the fraction once
        # denominator * within >= numerator * total.
        reached = denominator * within >= numerator * totals[group]
        first = np.where(reached, rank, np.iinfo(np.int64).max)
        first = np.minimum.reduceat(first, starts[held])
        out[n_column][held] = length[starts[held] + first]
        out[l_column][held] = first + 1
    return pd.DataFrame(out)


def _hits_of(
    contig: np.ndarray, hit_contig: np.ndarray, n_contigs: int
) -> tuple[np.ndarray, np.ndarray]:
    """For each member (of the contig *contig*), the hits of its contig: the
    member of each, and the hit (an index of *hit_contig*)."""
    order = np.argsort(hit_contig, kind="stable")
    n_hits = np.bincount(hit_contig, minlength=n_contigs)
    offsets = np.zeros(n_contigs + 1, dtype=np.int64)
    offsets[1:] = np.cumsum(n_hits)
    per_member = n_hits[contig]
    member = np.repeat(np.arange(len(contig)), per_member)
    first = np.repeat(
        offsets[contig] - (np.cumsum(per_member) - per_member), per_member
    )
    return member, order[first + np.arange(len(member))]


def marker_quality(
    group: np.ndarray,
    contig: np.ndarray,
    n_groups: int,
    hits: pd.DataFrame,
    marker_set: np.ndarray,
    weights: np.ndarray,
    set_names: list[str],
    n_contigs: int,
) -> pd.DataFrame:
    """The quality of each group of contigs from the markers found on them,
    as miComplete computes that of a genome.

    In each marker set, with ``P`` the markers present in the group (a count
    of one or more, summed over its contigs) and ``N`` the markers of the
    set: the completeness is ``P / N``, the redundancy the sum of the counts
    of the present markers over ``P``. The weighted completeness ``WC`` is the
    sum of the weights of the markers seen (present, or found and every copy
    dropped: a hit of count 0), ``0.0001`` if it rounds to 0; the weighted
    redundancy is (the sum of the weights of the markers of more than one
    copy + ``WC``) / ``WC``. Each is rounded to 4 decimals as Python's
    ``round`` does, ``WC`` unrounded in the quotient, and the weights are
    summed in the set's order, as miComplete sums them. A group without a
    present marker has 0 for all four. The set kept is the one with the
    highest weighted completeness, the first on a tie.

    Args:
        group: The group of each member.
        contig: The contig of each member.
        n_groups: How many groups there are.
        hits: The markers found: ``contig_id`` (a contig of the map),
            ``marker_id`` (a marker: an entry of *marker_set*) and ``count``,
            each (contig, marker) once.
        marker_set: The set of each marker (an entry of *set_names*), a set's
            markers consecutive, in its order.
        weights: The weight of each marker, greater than 0.
        set_names: The names of the sets, one or more, in the order a tie
            keeps them.
        n_contigs: How many contigs the map has.

    Returns:
        One row per group: :data:`QUALITY_COLUMNS`.
    """
    group, contig = _members(group, contig, n_groups, n_contigs)
    marker_set = np.asarray(marker_set, dtype=np.int64)
    weights = np.asarray(weights, dtype=np.float64)
    n_sets, n_markers = len(set_names), max(len(marker_set), 1)
    member, hit = _hits_of(contig, hits["contig_id"].to_numpy(np.int64), n_contigs)
    marker = hits["marker_id"].to_numpy(np.int64)[hit]
    count = hits["count"].to_numpy(np.int64)[hit]
    # The markers of each group, its contigs' counts summed: one entry per
    # (group, marker) found, by group, then marker -- a set's in its order.
    key, where = np.unique(group[member] * n_markers + marker, return_inverse=True)
    summed = np.bincount(where, weights=count, minlength=len(key))
    found_group, found_marker = key // n_markers, key % n_markers
    cell = found_group * n_sets + marker_set[found_marker]
    size = n_groups * n_sets
    present = summed > 0
    n_present = np.bincount(cell, weights=present, minlength=size).astype(np.int64)
    copies = np.bincount(cell, weights=np.where(present, summed, 0), minlength=size)
    # Summed one weight after the other, in the order of the entries: the
    # set's, as miComplete sums them.
    seen = np.bincount(cell, weights=weights[found_marker], minlength=size)
    duplicated = np.bincount(
        cell, weights=np.where(summed > 1, weights[found_marker], 0.0), minlength=size
    )
    n_of_set = np.bincount(marker_set, minlength=n_sets)
    columns = {name: np.zeros(size, dtype=np.float64) for name in QUALITY_COLUMNS[2:]}
    cells = np.flatnonzero(n_present)
    p = n_present[cells].tolist()
    weight_seen = seen[cells].tolist()
    # Python's round, as miComplete rounds, not numpy's: each value alone.
    columns["completeness"][cells] = [
        round(a / b, _DIGITS)
        for a, b in zip(p, n_of_set[cells % n_sets].tolist(), strict=True)
    ]
    columns["redundancy"][cells] = [
        round(a / b, _DIGITS) for a, b in zip(copies[cells].tolist(), p, strict=True)
    ]
    columns["weighted_completeness"][cells] = [
        round(a, _DIGITS) or 0.0001 for a in weight_seen
    ]
    columns["weighted_redundancy"][cells] = [
        round((a + b) / b, _DIGITS)
        for a, b in zip(duplicated[cells].tolist(), weight_seen, strict=True)
    ]
    kept = np.argmax(columns["weighted_completeness"].reshape(n_groups, n_sets), axis=1)
    chosen = np.arange(n_groups) * n_sets + kept
    out = pd.DataFrame(
        {
            "marker_set": np.asarray(set_names, dtype=object)[kept],
            "present_markers": n_present[chosen],
        }
    )
    for name, values in columns.items():
        out[name] = values[chosen]
    return out


def markers_exact(
    group: np.ndarray, contig: np.ndarray, n_groups: int, called_in: np.ndarray
) -> np.ndarray:
    """Whether the quality of each group is the one its tool found: the genes
    of its contigs were called together, as one genome, with no other contig.

    Every contig of the group was called in one batch (``called_in``, ``-1``
    for a contig called alone or unknown), which holds no other contig.

    Args:
        group: The group of each member.
        contig: The contig of each member.
        n_groups: How many groups there are.
        called_in: The batch the genes of each contig of the map were called
            in.

    Returns:
        One boolean per group; ``False`` for a group of no contig.
    """
    called_in = np.asarray(called_in, dtype=np.int64)
    group, contig = _members(group, contig, n_groups, len(called_in))
    batch = called_in[contig]
    sizes = np.bincount(group, minlength=n_groups)
    lowest = np.full(n_groups, np.iinfo(np.int64).max, dtype=np.int64)
    highest = np.full(n_groups, -2, dtype=np.int64)
    np.minimum.at(lowest, group, batch)
    np.maximum.at(highest, group, batch)
    one = (sizes > 0) & (lowest == highest) & (lowest >= 0)
    held = called_in[called_in >= 0]
    in_batch = np.bincount(held, minlength=int(held.max()) + 1 if held.size else 0)
    exact = np.zeros(n_groups, dtype=bool)
    exact[one] = in_batch[lowest[one]] == sizes[one]
    return exact


def gene_counts(
    group: np.ndarray, contig: np.ndarray, n_groups: int, n_genes: np.ndarray
) -> np.ndarray:
    """The genes called on the contigs of each group: their sum, ``-1`` when a
    contig's is unknown (``-1``); ``0`` for a group of no contig."""
    n_genes = np.asarray(n_genes, dtype=np.int64)
    group, contig = _members(group, contig, n_groups, len(n_genes))
    genes = n_genes[contig]
    total = np.zeros(n_groups, dtype=np.int64)
    np.add.at(total, group, np.maximum(genes, 0))
    unknown = np.bincount(group, weights=genes < 0, minlength=n_groups) > 0
    return np.where(unknown, -1, total)


def marker_stats(
    group: np.ndarray,
    contig: np.ndarray,
    n_groups: int,
    hits: pd.DataFrame,
    marker_set: np.ndarray,
    weights: np.ndarray,
    set_names: list[str],
    n_genes: np.ndarray,
    called_in: np.ndarray,
) -> pd.DataFrame:
    """:func:`marker_quality`, :func:`gene_counts` and :func:`markers_exact`
    of each group, in one table: :data:`MARKER_COLUMNS`.

    Args:
        group: The group of each member.
        contig: The contig of each member.
        n_groups: How many groups there are.
        hits: The markers found (see :func:`marker_quality`).
        marker_set: The set of each marker.
        weights: The weight of each marker.
        set_names: The names of the sets.
        n_genes: The genes called on each contig of the map, ``-1`` unknown.
        called_in: The batch the genes of each contig were called in.
    """
    out = marker_quality(
        group,
        contig,
        n_groups,
        hits,
        marker_set,
        weights,
        set_names,
        n_contigs=len(n_genes),
    )
    out["n_genes"] = gene_counts(group, contig, n_groups, n_genes)
    out["markers_exact"] = markers_exact(group, contig, n_groups, called_in)
    return out
