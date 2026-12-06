"""Dendrograms -- the shared engine: contacts to distances to linkage trees.

Pure numpy and scipy.  A dendrogram is the tree an agglomerative clustering
makes of a set of *units* from the contacts between them: the genomes of a map,
or the contigs of one genome.  :mod:`metacooler.ops.dendrogram` sums a map's
contacts by unit pair and hands them here; :mod:`metacooler.io.dendrograms`
stores what comes back in the map's ``/dendrograms`` group
(docs/format.md#dendrograms), and :class:`metacooler.MetaCooler` reads it
back as :class:`Dendrogram`\\ s.

**The distance.**  Two units are as close as they are in contact, once their
abundance and length are taken out: the *normalized contact*

``s_ij = C_ij / sqrt(H_i * H_j)``

where ``C_ij`` sums the contacts between units ``i`` and ``j`` and ``H_i`` is
the *hits* of unit ``i``: the read ends its contacts put on it, with any unit
of the map (a contact within the unit counts twice).  That is metaTOR's
``empirical_hit`` normalization, of whole units: between two contigs, ``s_ij``
is the normalized contact of metaTOR's network.  It lies in ``[0, 1]``
(``C_ij`` is part of either unit's hits).  The distance is
``d_ij = -log10(s_ij)``: normalized contacts span orders of magnitude, and a
distance in decades keeps the merges of close units apart from those of
distant ones.  Two units without a contact are a decade past the weakest
contact of the dendrogram, since ``-log10(0)`` is no distance; a dendrogram
without any contact is flat, at height 1.

**The tree.**  scipy's :func:`~scipy.cluster.hierarchy.linkage` of those
distances (``average`` by default: UPGMA, the height of a merge the mean
distance between its two sides), then, up to
:data:`OPTIMAL_ORDERING_MAX_LEAVES` leaves, scipy's
:func:`~scipy.cluster.hierarchy.optimal_leaf_ordering`, which flips the
branches so that neighbouring leaves are as close as the tree allows -- what
makes the contigs of a genome come out in an order a contact map can be read
in.  Its cost grows as the cube of the leaves (1.4 s at 1,000, 70 s at 3,000).

**The layout.**  A :class:`Dendrogram` numbers its leaves in the order it is
drawn, left to right, so that its linkage matrix is scipy's (``Z``: one row
per merge, ``left``, ``right``, ``height``, ``size``; a child below ``n`` is a
leaf, ``n + i`` the merge of row ``i``) and
``scipy.cluster.hierarchy.leaves_list(Z)`` is ``0, 1, ..., n - 1``: every
merge covers a stretch of consecutive leaves, its left child's before its
right child's.
"""

from __future__ import annotations

import logging
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

logger = logging.getLogger("metacooler")

#: What a dendrogram's leaves are: the genomes of the map, or the contigs of
#: one of its genomes.
DENDROGRAM_LEVELS = ("genome", "contig")

#: The linkage methods on offer: those of :func:`scipy.cluster.hierarchy.linkage`
#: that take any dissimilarity and give monotone trees (``ward``, ``centroid``
#: and ``median`` assume Euclidean distances, and the last two can draw a merge
#: below its children).
LINKAGE_METHODS = ("average", "complete", "single", "weighted")
DEFAULT_LINKAGE_METHOD = "average"

#: What the distance is, as the parameters of a stored run name it.
DISTANCE = "-log10 normalized contact"

#: Above this many leaves, a dendrogram keeps the leaf order of its linkage:
#: optimal leaf ordering costs the cube of the leaves (1.4 s at 1,000 leaves,
#: 70 s at 3,000).
OPTIMAL_ORDERING_MAX_LEAVES = 1000

#: The most leaves a dendrogram is computed with: the distances of *n* units
#: hold ``n * (n - 1) / 2`` numbers, 100 MB at 5,000.  A genome with more
#: contigs gets none, and says so.
DEFAULT_MAX_LEAVES = 5000

#: The name of the dendrogram of the genomes, as :attr:`Dendrogram.name` and the
#: Newick export give it.
GENOMES_DENDROGRAM = "genomes"

#: Characters that make a Newick label quoted (with ``'``, a quote doubled).
_NEWICK_SPECIAL = frozenset("()[]':;, \t\n")


@dataclass(frozen=True, eq=False)
class Dendrogram:
    """One dendrogram: its leaves, left to right as drawn, and its merges.

    Attributes:
        level: ``genome``, a dendrogram of the map's genomes, or ``contig``, of
            the contigs of one genome.
        genome: The genome whose contigs the leaves are; ``None`` at the
            genome level.
        leaves: The names of the leaves, in the order they are drawn: leaf
            ``i`` of :attr:`linkage` is ``leaves[i]``.
        linkage: scipy's linkage matrix, ``float64``, one row per merge
            (``n_leaves - 1`` rows): the two children (a leaf below
            ``n_leaves``, the merge of row ``i`` as ``n_leaves + i``), the
            height of the merge and how many leaves it holds.  Leaves are
            numbered in drawing order, so ``leaves_list(linkage)`` is
            ``0, 1, ..., n_leaves - 1``.
    """

    level: str
    genome: str | None
    leaves: tuple[str, ...]
    linkage: np.ndarray

    @property
    def name(self) -> str:
        """``genomes`` at the genome level, else the genome's name."""
        return GENOMES_DENDROGRAM if self.genome is None else self.genome

    @property
    def n_leaves(self) -> int:
        """How many leaves the dendrogram has."""
        return len(self.leaves)

    @property
    def height(self) -> float:
        """The height of its last merge, the root; ``0`` for one leaf."""
        return float(self.linkage[-1, 2]) if len(self.linkage) else 0.0

    def to_newick(self) -> str:
        """The dendrogram as one line of Newick, root labelled with its name.

        Branch lengths are differences of heights (a leaf is at height 0), so
        a leaf is as far from the root as the root is high.  A label holding
        a character Newick reserves (``()[]':;,`` or a blank) is quoted.

        Returns:
            ``((c1:0.5,c2:0.5):1.2,c3:1.7)MAG_01;``, say.
        """
        n = self.n_leaves
        if n == 1:
            return f"{_newick_label(self.leaves[0])};"
        heights = np.concatenate([np.zeros(n), self.linkage[:, 2]])
        children = self.linkage[:, :2].astype(np.int64)
        # Depth first, with a stack rather than recursion: a chain of 5,000
        # contigs is deeper than Python recurses.  An entry is a node to write
        # (with the height of its parent, None for the root) or text.
        out: list[str] = []
        stack: list[tuple[int, float | None] | str] = [(2 * n - 2, None)]
        while stack:
            item = stack.pop()
            if isinstance(item, str):
                out.append(item)
                continue
            node, above = item
            length = (
                "" if above is None else f":{_newick_number(above - heights[node])}"
            )
            if node < n:
                out.append(_newick_label(self.leaves[node]) + length)
                continue
            left, right = (int(child) for child in children[node - n])
            out.append("(")
            stack += [")" + length, (right, heights[node]), ",", (left, heights[node])]
        return "".join(out) + f"{_newick_label(self.name)};"


def _newick_label(label: str) -> str:
    """A Newick label: as it is, or quoted when it holds a reserved character."""
    if label and not (set(label) & _NEWICK_SPECIAL):
        return label
    return "'" + label.replace("'", "''") + "'"


def _newick_number(value: float) -> str:
    """A branch length, to ten significant digits."""
    return format(float(max(value, 0.0)), ".10g")


def unit_hits(
    node1: np.ndarray, node2: np.ndarray, contacts: np.ndarray, n_units: int
) -> np.ndarray:
    """The hits of each unit: the read ends its contacts put on it.

    A contact between two units puts one end on each, and a contact within a
    unit both: metaTOR's ``Hit`` (``metator.network.contig_hits``), here of
    any unit.

    Args:
        node1: First unit of each pair of units in contact.
        node2: Second unit of each pair (``node1 == node2`` within a unit).
        contacts: The contacts of each pair, each pair once.
        n_units: Number of units.

    Returns:
        ``float64``, the hits of each unit, ``0`` for a unit in no contact.
    """
    contacts = np.asarray(contacts, dtype=np.float64)
    return np.bincount(
        np.asarray(node1, dtype=np.int64), weights=contacts, minlength=n_units
    ) + np.bincount(
        np.asarray(node2, dtype=np.int64), weights=contacts, minlength=n_units
    )


def contact_distances(
    node1: np.ndarray, node2: np.ndarray, contacts: np.ndarray, hits: np.ndarray
) -> np.ndarray:
    """The distances between units, condensed as :func:`scipy.spatial.distance.pdist` gives them.

    Built from the pairs in contact, never as a square matrix: the
    ``n * (n - 1) / 2`` distances are the only array of that size.

    Args:
        node1: First unit of each pair in contact, a position in *hits*.
        node2: Second unit of each pair; a pair within a unit is not read,
            and a pair given twice is summed.
        contacts: The contacts of each pair.
        hits: The hits of each unit in the map (:func:`unit_hits`).

    Returns:
        ``-log10`` of the normalized contacts of the pairs ``i < j``, in
        scipy's condensed order; a pair without a contact is a decade past
        the weakest contact, or ``1`` when no pair has one.
    """
    n = len(hits)
    hits = np.asarray(hits, dtype=np.float64)
    node1 = np.asarray(node1, dtype=np.int64)
    node2 = np.asarray(node2, dtype=np.int64)
    between = node1 != node2
    i = np.minimum(node1, node2)[between]
    j = np.maximum(node1, node2)[between]
    # The pair (i, j), i < j, is entry n*i - i*(i+1)/2 + j - i - 1 of the
    # condensed distances.
    entry, first, inverse = np.unique(
        n * i - i * (i + 1) // 2 + j - i - 1, return_index=True, return_inverse=True
    )
    summed = np.bincount(
        inverse,
        weights=np.asarray(contacts, dtype=np.float64)[between],
        minlength=len(entry),
    )
    scale = np.sqrt(hits[i[first]] * hits[j[first]])
    similar = np.zeros(len(entry), dtype=np.float64)
    np.divide(summed, scale, out=similar, where=scale > 0)
    # A contact cannot exceed either unit's hits; a balanced map's rounding can.
    np.clip(similar, 0.0, 1.0, out=similar)
    touching = similar > 0
    near = -np.log10(similar[touching])
    far = float(np.max(near)) + 1.0 if near.size else 1.0
    distances = np.full(n * (n - 1) // 2, far, dtype=np.float64)
    distances[entry[touching]] = near
    return distances


def cluster(
    names: Sequence[str] | np.ndarray,
    node1: np.ndarray,
    node2: np.ndarray,
    contacts: np.ndarray,
    hits: np.ndarray,
    *,
    level: str,
    genome: str | None = None,
    method: str = DEFAULT_LINKAGE_METHOD,
    optimal_ordering: bool = True,
) -> Dendrogram:
    """Cluster units hierarchically from the contacts between them.

    Args:
        names: The units' names, two or more.
        node1: First unit of each pair in contact: a position in *names*.
        node2: Second unit of each pair.
        contacts: The contacts of each pair.
        hits: The hits of each unit in the map (:func:`unit_hits`), in the
            order of *names*.
        level: ``genome`` or ``contig`` (:attr:`Dendrogram.level`).
        genome: The genome whose contigs the units are, at the contig level.
        method: A linkage method of :data:`LINKAGE_METHODS`.
        optimal_ordering: Order the leaves optimally, up to
            :data:`OPTIMAL_ORDERING_MAX_LEAVES` leaves.

    Returns:
        The :class:`Dendrogram`, its leaves in drawing order.

    Raises:
        ValueError: On fewer than two units, an unknown *method* or *level*,
            *hits* that do not match *names*, or a pair naming no unit.
    """
    from scipy.cluster.hierarchy import leaves_list, linkage, optimal_leaf_ordering

    n = len(names)
    if n < 2:
        raise ValueError(f"A dendrogram needs two units or more, got {n}.")
    if method not in LINKAGE_METHODS:
        raise ValueError(
            f"Unknown linkage method {method!r}: one of {', '.join(LINKAGE_METHODS)}."
        )
    if level not in DENDROGRAM_LEVELS:
        raise ValueError(
            f"Unknown level {level!r}: one of {', '.join(DENDROGRAM_LEVELS)}."
        )
    if np.shape(hits) != (n,):
        raise ValueError(f"Got {n} unit(s) and {np.size(hits)} hit count(s).")
    node1 = np.asarray(node1, dtype=np.int64)
    node2 = np.asarray(node2, dtype=np.int64)
    if not (len(node1) == len(node2) == len(contacts)):
        raise ValueError(
            f"Got {len(node1)} and {len(node2)} units for {len(contacts)} contact(s)."
        )
    if node1.size and (
        min(node1.min(), node2.min()) < 0 or max(node1.max(), node2.max()) >= n
    ):
        raise ValueError(f"A pair names a unit outside 0..{n - 1}.")
    distances = contact_distances(node1, node2, contacts, hits)
    z = linkage(distances, method=method)
    if optimal_ordering and 2 < n <= OPTIMAL_ORDERING_MAX_LEAVES:
        z = optimal_leaf_ordering(z, distances)
    order = leaves_list(z)
    return Dendrogram(
        level=level,
        genome=genome,
        leaves=tuple(str(names[k]) for k in order),
        linkage=in_drawing_order(z, order),
    )


def in_drawing_order(z: np.ndarray, order: np.ndarray) -> np.ndarray:
    """A linkage matrix with its leaves renumbered in drawing order.

    Args:
        z: scipy's linkage matrix.
        order: ``leaves_list(z)``: the leaves, left to right.

    Returns:
        A copy of *z* whose leaf ``i`` is ``order[i]``; the merges keep their
        rows, so ``n + i`` still names the merge of row ``i``.
    """
    z = np.array(z, dtype=np.float64)
    n = len(z) + 1
    position = np.empty(n, dtype=np.int64)
    position[np.asarray(order, dtype=np.int64)] = np.arange(n)
    children = z[:, :2].astype(np.int64)
    leaf = children < n
    children[leaf] = position[children[leaf]]
    z[:, :2] = children
    return z
