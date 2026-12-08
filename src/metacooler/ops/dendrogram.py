"""Dendrograms of a map: its genomes, and the contigs of each genome.

``metacooler dendrogram`` (:func:`compute_dendrograms`) sums the map's contacts
by pair of contigs, once, and clusters them hierarchically at two levels
(:func:`metacooler.dendrogram.cluster`): the genomes, from the contacts
between them, and the contigs of each genome, from the contacts within it.
``__unbinned__`` is no genome, and its contigs are in no dendrogram, though
their contacts count in the hits of the contigs and genomes they touch. A
selection of contigs (``--genomes``/``--contigs``/``--filter``) is clustered as
the map's own would be, its genomes standing for their selected contigs: the
contigs left out are in no dendrogram either, and their contacts count in the
hits, as ``__unbinned__``'s do. The dendrograms are stored in the map's
``/dendrograms`` group (:func:`metacooler.io.dendrograms.write_dendrograms`),
which replaces the previous run's.
"""

from __future__ import annotations

import contextlib
import logging
from collections.abc import Sequence
from pathlib import Path

import numpy as np

from metacooler._version import __version__
from metacooler.api import MetaCooler
from metacooler.dendrogram import (
    DEFAULT_LINKAGE_METHOD,
    DEFAULT_MAX_LEAVES,
    DENDROGRAM_LEVELS,
    DISTANCE,
    LINKAGE_METHODS,
    OPTIMAL_ORDERING_MAX_LEAVES,
    Dendrogram,
    cluster,
    unit_hits,
)
from metacooler.io._utils import (
    CONTIG_KEY,
    GENOME_KEY,
    resolve_contig_selection,
    shown_names,
)
from metacooler.qc import unbinned_genome_id
from metacooler.schema import DEFAULT_CHUNKSIZE

logger = logging.getLogger("metacooler")


def _held_for_store(uri: str | Path, store: bool) -> contextlib.AbstractContextManager:
    """The map's lock when the dendrograms are to be stored (see
    :func:`metacooler.lock`), else nothing."""
    if not store:
        return contextlib.nullcontext()
    from metacooler.io.staging import lock, map_file

    return lock(map_file(uri))


def _shown(names: Sequence[str], n: int = 5) -> str:
    """The first *n* of *names*, quoted, and how many more."""
    shown = ", ".join(repr(name) for name in names[:n])
    return shown + (f" and {len(names) - n} more" if len(names) > n else "")


def _check(levels: Sequence[str], method: str, max_leaves: int) -> list[str]:
    """The levels asked for, checked with the other options.

    Raises:
        ValueError: On no level or an unknown one, an unknown *method*, or
            *max_leaves* below 2.
    """
    if isinstance(levels, str):
        levels = [levels]
    asked = list(dict.fromkeys(levels))
    unknown = [level for level in asked if level not in DENDROGRAM_LEVELS]
    if not asked or unknown:
        raise ValueError(
            f"levels must be among {', '.join(DENDROGRAM_LEVELS)}, got "
            f"{', '.join(map(repr, unknown)) or 'none'}."
        )
    if method not in LINKAGE_METHODS:
        raise ValueError(
            f"Unknown linkage method {method!r}: one of {', '.join(LINKAGE_METHODS)}."
        )
    if max_leaves < 2:
        raise ValueError(f"max_leaves must be at least 2, got {max_leaves}.")
    return [level for level in DENDROGRAM_LEVELS if level in asked]


def _filtered_contig_columns(
    mc: MetaCooler, filters: Sequence[str] | None
) -> list[str]:
    """The ``/contigs`` columns the ``contigs.*`` filters of *filters* read, as
    the map stores them: ``contigs.contig`` is ``name``, and ``genome`` and
    ``genome_id``, the assignment, are left out, as ``depends_on`` names it
    ``genome_id`` already."""
    from metacooler.filters import parse_filters

    stored = [str(column) for column in mc.contigs.columns]
    stored_as = {shown: name for name, shown in shown_names(stored, "contigs").items()}
    columns: list[str] = []
    for f in parse_filters(filters):
        if f.table != "contigs" or f.column in (GENOME_KEY, "genome_id"):
            continue
        column = "name" if f.column == CONTIG_KEY else stored_as.get(f.column, f.column)
        if column in stored and column not in columns:
            columns.append(column)
    return columns


def _contig_edges(
    mc: MetaCooler, balance: str | None, chunksize: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The map's contacts summed by pair of contigs: ``node1 <= node2``, as
    contig rows, and their sums (balanced with *balance*, if given)."""
    from metacooler.io.network import _aggregate_pairs
    from metacooler.io.weights import read_weights

    weights = read_weights(mc, balance) if balance is not None else None
    edges = _aggregate_pairs(
        mc._iter_pixels(chunksize=chunksize), mc._bin_contig_ids, "count", weights
    )
    if edges is None:
        empty = np.zeros(0, dtype=np.int64)
        return empty, empty, np.zeros(0, dtype=np.float64)
    return (
        edges["node1"].to_numpy(np.int64),
        edges["node2"].to_numpy(np.int64),
        edges["value"].to_numpy(np.float64),
    )


def compute_dendrograms(
    uri: str | Path,
    *,
    levels: Sequence[str] = DENDROGRAM_LEVELS,
    method: str = DEFAULT_LINKAGE_METHOD,
    balance: str | None = None,
    optimal_ordering: bool = True,
    max_leaves: int = DEFAULT_MAX_LEAVES,
    chunksize: int = DEFAULT_CHUNKSIZE,
    store: bool = True,
    commands: Sequence[str] = (),
    genomes: Sequence[str] | None = None,
    contigs: Sequence[str] | None = None,
    filters: Sequence[str] | None = None,
) -> list[Dendrogram]:
    """Cluster a map's genomes, and each genome's contigs, hierarchically.

    The distance between two genomes, or two contigs of a genome, is
    ``-log10`` of their normalized contact, ``C_ij / sqrt(H_i * H_j)``:
    their contacts divided by the geometric mean of their hits, the read
    ends their contacts in the whole map put on each (metaTOR's
    ``empirical_hit`` normalization). See :mod:`metacooler.dendrogram`.

    *genomes*, *contigs* and *filters* select contigs as ``dump`` does (names
    choose, filters narrow: see
    :func:`metacooler.io._utils.resolve_contig_selection`), and the
    dendrograms are then those of the selection: of the genomes with a
    selected contig, each standing for its selected contigs (their contacts
    with one another, their hits), and of the selected contigs of each
    genome. The hits are still the whole map's, so two genomes selected whole
    and in contact are as far apart as without a selection. The selection is
    stored in
    ``@parameters``, and a ``/contigs`` column a filter reads in
    ``@depends_on`` when the genomes are clustered, since their contacts are
    then those of the contigs it selects.

    Args:
        uri: ``file.metacool`` or ``file.mmetacool::entries/<name>``.
        levels: ``genome`` (the dendrogram of the genomes), ``contig`` (one
            dendrogram of the contigs of each genome with two or more), or
            both, the default.
        method: The linkage, one of
            :data:`~metacooler.dendrogram.LINKAGE_METHODS`.
        balance: Sum the contacts balanced with this weight column of
            ``/bins`` (each pixel times the weights of its two bins, pixels
            of masked bins left out) rather than the raw counts.
        optimal_ordering: Flip the branches so that neighbouring leaves are
            as close as the tree allows (scipy's
            ``optimal_leaf_ordering``), for dendrograms of
            :data:`~metacooler.dendrogram.OPTIMAL_ORDERING_MAX_LEAVES` leaves
            or fewer.
        max_leaves: A level or genome with more units gets no dendrogram (a
            warning names it): the distances of *n* units take
            ``4 * n * (n - 1)`` bytes.
        chunksize: Pixels read per chunk.
        store: Write the dendrograms into the map, in place, replacing those
            it holds.
        commands: Command lines to record in ``metadata["commands"]``.
        genomes: Cluster the contigs of these genomes.
        contigs: Cluster these contigs, on top of those of *genomes*.
        filters: ``--filter`` expressions (see :mod:`metacooler.filters`),
            which narrow the contigs the names chose, or, without a name,
            the whole map's.

    Returns:
        The dendrograms: the genomes' first, then each genome's contigs', in
        the map's genome order.

    Raises:
        ValueError: On an unknown level or method, or *max_leaves* below 2.
        KeyError: If *balance* names no weight column, or a name of
            *genomes* or *contigs* is not the map's.
        metacooler.filters.FilterError: If a filter is malformed, names a
            column the tables do not have, or keeps no contig.
    """
    asked = _check(levels, method, max_leaves)
    # Held from before the map is read to after the dendrograms are stored:
    # no other writer changes it meanwhile.
    with _held_for_store(uri, store):
        mc = MetaCooler(uri)
        selected = resolve_contig_selection(
            mc, genomes=genomes, contigs=contigs, filters=filters
        )
        genome_names = mc.genomes["name"].astype(str).to_numpy()
        contig_names = mc.contigs["name"].astype(str).to_numpy()
        contig_genome = np.asarray(mc._contig_genome_ids, dtype=np.int64)
        n_genomes, n_contigs = len(genome_names), len(contig_names)
        unbinned = unbinned_genome_id(genome_names)
        node1, node2, contacts = _contig_edges(mc, balance, chunksize)
        # The hits are the whole map's, the selection's or not.
        hits = unit_hits(node1, node2, contacts, n_contigs)
        chosen = np.ones(n_contigs, dtype=bool)
        if selected is not None:
            chosen[:] = False
            chosen[np.fromiter(selected, dtype=np.int64, count=len(selected))] = True
            pair = chosen[node1] & chosen[node2]
            node1, node2, contacts = node1[pair], node2[pair], contacts[pair]
        options = {"method": method, "optimal_ordering": optimal_ordering}
        dendrograms: list[Dendrogram] = []
        too_large: list[str] = []
        if "genome" in asked:
            # The genomes of the selection, each standing for its selected
            # contigs; __unbinned__ is none.
            in_genome = np.bincount(contig_genome[chosen], minlength=n_genomes) > 0
            if unbinned is not None:
                in_genome[unbinned] = False
            dendrogram = _genomes_dendrogram(
                genome_names,
                in_genome,
                contig_genome[node1],
                contig_genome[node2],
                contacts,
                np.bincount(
                    contig_genome[chosen], weights=hits[chosen], minlength=n_genomes
                ),
                max_leaves,
                too_large,
                options,
            )
            if dendrogram is not None:
                dendrograms.append(dendrogram)
        if "contig" in asked:
            dendrograms += _contig_dendrograms(
                genome_names,
                contig_names,
                contig_genome,
                chosen,
                unbinned,
                (node1, node2, contacts),
                hits,
                max_leaves,
                too_large,
                options,
            )
        if too_large:
            logger.warning(
                "No dendrogram of %s: more than %s leaves (max_leaves).",
                _shown(too_large),
                f"{max_leaves:,}",
            )
        if not dendrograms:
            logger.warning(
                "No dendrogram computed: a dendrogram needs two genomes, or a "
                "genome of two contigs or more, besides %s.",
                "__unbinned__",
            )
        logger.info(
            "Computed %d dendrogram(s) of %s",
            len(dendrograms),
            " and ".join(f"{level}s" for level in asked),
        )
        if store:
            from metacooler.io.dendrograms import (
                CONTIG_COLUMN_PREFIX,
                DEPENDS_ON_ASSIGNMENT,
                DEPENDS_ON_PIXELS,
                WEIGHT_PREFIX,
                write_dendrograms,
            )

            write_dendrograms(
                mc.uri,
                dendrograms,
                parameters={
                    "levels": asked,
                    "method": method,
                    "distance": DISTANCE,
                    "balance": balance,
                    "optimal_ordering": optimal_ordering,
                    "optimal_ordering_max_leaves": OPTIMAL_ORDERING_MAX_LEAVES,
                    "max_leaves": max_leaves,
                    "genomes": list(genomes) if genomes else None,
                    "contigs": list(contigs) if contigs else None,
                    "filters": list(filters) if filters else None,
                    "metacooler_version": __version__,
                },
                depends_on=[
                    DEPENDS_ON_PIXELS,
                    DEPENDS_ON_ASSIGNMENT,
                    *([f"{WEIGHT_PREFIX}{balance}"] if balance is not None else []),
                    # A genome stands for the contigs a filter selects.
                    *(
                        f"{CONTIG_COLUMN_PREFIX}{column}"
                        for column in (
                            _filtered_contig_columns(mc, filters)
                            if "genome" in asked
                            else []
                        )
                    ),
                ],
                commands=commands,
                source=mc,
            )
    return dendrograms


def _genomes_dendrogram(
    genome_names: np.ndarray,
    keep: np.ndarray,
    genome1: np.ndarray,
    genome2: np.ndarray,
    contacts: np.ndarray,
    hits: np.ndarray,
    max_leaves: int,
    too_large: list[str],
    options: dict,
) -> Dendrogram | None:
    """The dendrogram of the genomes of *keep* (``__unbinned__`` is never
    one), from the contacts of each pair of contigs (*genome1*, *genome2*:
    their genomes) and each genome's hits; ``None`` for fewer than two
    genomes or too many."""
    n = int(keep.sum())
    if n < 2:
        logger.info("No dendrogram of the genomes: %d genome(s) to cluster.", n)
        return None
    if n > max_leaves:
        too_large.append("the genomes")
        return None
    local = np.full(len(genome_names), -1, dtype=np.int64)
    local[keep] = np.arange(n)
    pair = (local[genome1] >= 0) & (local[genome2] >= 0)
    return cluster(
        genome_names[keep],
        local[genome1[pair]],
        local[genome2[pair]],
        contacts[pair],
        hits[keep],
        level="genome",
        **options,
    )


def _contig_dendrograms(
    genome_names: np.ndarray,
    contig_names: np.ndarray,
    contig_genome: np.ndarray,
    chosen: np.ndarray,
    unbinned: int | None,
    edges: tuple[np.ndarray, np.ndarray, np.ndarray],
    hits: np.ndarray,
    max_leaves: int,
    too_large: list[str],
    options: dict,
) -> list[Dendrogram]:
    """The dendrogram of the *chosen* contigs of each genome but
    ``__unbinned__`` with two of them or more, from the contacts between two
    contigs of the genome (*edges*, between chosen contigs only) and each
    contig's hits."""
    node1, node2, contacts = edges
    n_genomes = len(genome_names)
    # The chosen contigs of each genome, in map order, and each contig's place
    # among them: one sort, not a mask per genome.
    members_all = np.flatnonzero(chosen)
    genome_of = contig_genome[members_all]
    by_genome = members_all[np.argsort(genome_of, kind="stable")]
    counts = np.bincount(genome_of, minlength=n_genomes)
    starts = np.zeros(n_genomes + 1, dtype=np.int64)
    starts[1:] = np.cumsum(counts)
    place = np.full(len(contig_genome), -1, dtype=np.int64)
    place[by_genome] = np.arange(len(by_genome)) - np.repeat(starts[:-1], counts)
    # The pairs of two contigs of one genome, grouped by genome.
    genome = contig_genome[node1]
    within = (genome == contig_genome[node2]) & (node1 != node2)
    order = np.flatnonzero(within)[np.argsort(genome[within], kind="stable")]
    bounds = np.searchsorted(genome[order], np.arange(n_genomes + 1))
    out = []
    for g in np.flatnonzero(counts >= 2):
        if g == unbinned:
            continue
        if counts[g] > max_leaves:
            too_large.append(f"the contigs of {genome_names[g]!r}")
            continue
        members = by_genome[starts[g] : starts[g + 1]]
        pairs = order[bounds[g] : bounds[g + 1]]
        out.append(
            cluster(
                contig_names[members],
                place[node1[pairs]],
                place[node2[pairs]],
                contacts[pairs],
                hits[members],
                level="contig",
                genome=str(genome_names[g]),
                **options,
            )
        )
    return out
