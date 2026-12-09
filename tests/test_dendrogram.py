"""Dendrograms: hierarchical clusterings of a map's genomes and of each
genome's contigs (docs/format.md#dendrograms).

``compute_dendrograms`` (``metacooler dendrogram``) computes them from the
map's contacts and stores them in ``/dendrograms``; ``MetaCooler`` reads them
back; ``validate`` checks them; and the writers that make a map from a map
carry them, renumbered, or drop them when what they were computed from
changed.
"""

from __future__ import annotations

import json
import logging
import shutil
from pathlib import Path
from typing import Any, cast

import h5py
import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner
from scipy.cluster.hierarchy import (
    cophenet,
    is_monotonic,
    is_valid_linkage,
    leaves_list,
    linkage,
    optimal_leaf_ordering,
)
from scipy.spatial.distance import squareform

import metacooler
from metacooler import dendrogram as engine
from metacooler.api import MetaCooler
from metacooler.cli.main import cli
from metacooler.dendrogram import (
    Dendrogram,
    cluster,
    contact_distances,
    in_drawing_order,
    unit_hits,
)
from metacooler.io import dendrograms as io_dendrograms
from metacooler.io.annotate import annotate
from metacooler.io.create import from_pairs
from metacooler.io.dendrograms import (
    carry_dendrograms,
    drop_dendrograms,
    drop_stale_dendrograms,
    stale_dendrograms,
    write_dendrograms,
)
from metacooler.io.merge import merge
from metacooler.io.network import network
from metacooler.io.reassign import _not_carried_by_regroup, reassign
from metacooler.io.weights import store_weights
from metacooler.ops.binnify import binnify
from metacooler.ops.dendrogram import compute_dendrograms
from metacooler.ops.normalize import normalize_ice
from metacooler.schema import Layout, MetaCoolerFormatError, validate

# Lengths in another order than the names: the two layouts of a genome's
# contigs, by length and by name, differ.
LENGTHS = {
    "a1": 2_000,
    "a2": 4_000,
    "a3": 3_000,
    "b1": 1_000,
    "b2": 3_000,
    "b3": 2_000,
    "c1": 2_000,
    "u1": 1_000,
}
ASSIGNMENT = {
    "a1": "MAG_A",
    "a2": "MAG_A",
    "a3": "MAG_A",
    "b1": "MAG_B",
    "b2": "MAG_B",
    "b3": "MAG_B",
    "c1": "MAG_C",
    "u1": "__unbinned__",
}


def _map(path: Path, binsize: int | None = None) -> Path:
    """A map whose contigs touch those of their genome more than the others'."""
    pairs = path.with_suffix(".pairs")
    rng = np.random.default_rng(7)
    names = list(LENGTHS)
    genome = np.array([ASSIGNMENT[n] for n in names])
    rows = []
    for i in range(3000):
        a = int(rng.integers(len(names)))
        same = np.flatnonzero(genome == genome[a])
        b = (
            int(rng.choice(same))
            if rng.random() < 0.8
            else int(rng.integers(len(names)))
        )
        ca, cb = names[a], names[b]
        rows.append(
            f"r{i}\t{ca}\t{rng.integers(1, LENGTHS[ca])}\t{cb}\t"
            f"{rng.integers(1, LENGTHS[cb])}\n"
        )
    pairs.write_text(
        "## pairs format v1.0\n"
        + "".join(f"#chromsize: {c} {n}\n" for c, n in LENGTHS.items())
        + "#columns: readID chrom1 pos1 chrom2 pos2\n"
        + "".join(rows)
    )
    bins = None
    if binsize is None:
        bins = pd.DataFrame(
            {"chrom": list(LENGTHS), "start": 0, "end": list(LENGTHS.values())}
        )
    from_pairs(
        path,
        bins=bins,
        binsize=binsize,
        pairs=pairs,
        contig_genome_map=ASSIGNMENT,
        ps=False,
    )
    return path


@pytest.fixture(scope="module")
def built(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A map with dendrograms, built once: tests copy it."""
    path = _map(tmp_path_factory.mktemp("dendrograms") / "map.metacool", 500)
    compute_dendrograms(path)
    return path


@pytest.fixture
def tree_map(built: Path, tmp_path: Path) -> Path:
    path = tmp_path / "map.metacool"
    shutil.copy(built, path)
    return path


#: No contact: an empty array of units.
_INT = np.zeros(0, dtype=np.int64)


def _tree(mc: MetaCooler, genome: str | None = None) -> Dendrogram:
    """The map's dendrogram of the genomes, or of *genome*'s contigs."""
    tree = mc.dendrogram(genome)
    assert tree is not None
    return tree


def _cophenetic(d: Dendrogram) -> dict[frozenset, float]:
    """The height at which each pair of leaves joins, by name."""
    distances = squareform(cophenet(d.linkage))
    n = d.n_leaves
    return {
        frozenset((d.leaves[i], d.leaves[j])): float(distances[i, j])
        for i in range(n)
        for j in range(i + 1, n)
    }


def _by_name(mc: MetaCooler) -> dict[str, dict[frozenset, float]]:
    return {d.name: _cophenetic(d) for d in mc.dendrograms}


def _same_trees(a: dict, b: dict) -> bool:
    """Two maps' dendrograms, by name, the same trees (heights to rounding)."""
    return a.keys() == b.keys() and all(a[k] == pytest.approx(b[k]) for k in a)


# ---------------------------------------------------------------------------
# The engine
# ---------------------------------------------------------------------------


def _dense_reference(m: np.ndarray) -> np.ndarray:
    """Distances computed the slow way, from a square matrix."""
    full = m + m.T  # a contact within a unit puts two read ends on it
    hits = full.sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        s = full / np.sqrt(np.outer(hits, hits))
    np.fill_diagonal(s, 0)
    d = -np.log10(np.where(s > 0, s, np.nan))
    upper = d[np.triu_indices(len(m), 1)]
    far = np.nanmax(upper) + 1 if np.isfinite(upper).any() else 1.0
    d = np.where(np.isnan(d), far, d)
    np.fill_diagonal(d, 0)
    return squareform(d)


def test_distances_are_those_of_the_dense_matrix():
    rng = np.random.default_rng(1)
    m = np.triu(rng.integers(0, 20, size=(7, 7)).astype(float))
    m[2, 5] = m[0, 6] = 0  # pairs without a contact
    i, j = np.nonzero(m)
    hits = unit_hits(i, j, m[i, j], 7)
    np.testing.assert_allclose(hits, (m + m.T).sum(axis=1))
    np.testing.assert_allclose(
        contact_distances(i, j, m[i, j], hits), _dense_reference(m)
    )


def test_distances_sum_a_pair_given_twice_in_either_order():
    rng = np.random.default_rng(2)
    m = np.triu(rng.integers(1, 9, size=(5, 5)).astype(float))
    i, j = np.nonzero(m)
    hits = unit_hits(i, j, m[i, j], 5)
    halves = m[i, j] / 2
    twice = contact_distances(np.r_[i, j], np.r_[j, i], np.r_[halves, halves], hits)
    np.testing.assert_allclose(twice, contact_distances(i, j, m[i, j], hits))


def test_units_without_contacts_are_a_decade_apart():
    assert contact_distances(_INT, _INT, np.zeros(0), np.zeros(3)).tolist() == [
        1.0,
        1.0,
        1.0,
    ]
    d = contact_distances(
        np.array([0]), np.array([1]), np.array([4.0]), np.array([8.0, 8.0, 0.0])
    )
    # 0 and 1: -log10(4 / 8); with 2, no contact: a decade further.
    np.testing.assert_allclose(d, [np.log10(2), np.log10(2) + 1, np.log10(2) + 1])


def test_a_balanced_contact_above_the_hits_is_clipped():
    d = contact_distances(
        np.array([0]), np.array([1]), np.array([10.0]), np.array([4.0, 4.0])
    )
    assert d.tolist() == [0.0]


def test_a_dendrogram_is_scipys_linkage_in_drawing_order():
    rng = np.random.default_rng(3)
    m = np.triu(rng.integers(0, 30, size=(9, 9)).astype(float))
    i, j = np.nonzero(m)
    names = [f"u{k}" for k in range(9)]
    hits = unit_hits(i, j, m[i, j], 9)
    d = cluster(names, i, j, m[i, j], hits, level="genome")
    assert d.level == "genome" and d.genome is None and d.name == "genomes"
    assert is_valid_linkage(d.linkage) and is_monotonic(d.linkage)
    assert leaves_list(d.linkage).tolist() == list(range(9))
    distances = contact_distances(i, j, m[i, j], hits)
    z = optimal_leaf_ordering(linkage(distances, "average"), distances)
    expected = [names[k] for k in leaves_list(z)]
    assert list(d.leaves) == expected
    np.testing.assert_allclose(d.linkage[:, 2], z[:, 2])
    assert d.height == pytest.approx(z[-1, 2])
    # The same tree: every pair joins at the same height.
    reference = Dendrogram("genome", None, tuple(names), z)
    assert _cophenetic(d) == pytest.approx(_cophenetic(reference))


def test_optimal_ordering_stops_at_its_bound(monkeypatch: pytest.MonkeyPatch):
    rng = np.random.default_rng(4)
    m = np.triu(rng.integers(0, 30, size=(6, 6)).astype(float))
    i, j = np.nonzero(m)
    hits = unit_hits(i, j, m[i, j], 6)
    names = [f"u{k}" for k in range(6)]
    plain = linkage(contact_distances(i, j, m[i, j], hits), "average")
    monkeypatch.setattr(engine, "OPTIMAL_ORDERING_MAX_LEAVES", 5)
    d = cluster(names, i, j, m[i, j], hits, level="contig", genome="g")
    assert list(d.leaves) == [names[k] for k in leaves_list(plain)]
    off = cluster(
        names, i, j, m[i, j], hits, level="contig", genome="g", optimal_ordering=False
    )
    assert off.leaves == d.leaves


@pytest.mark.parametrize("method", ["complete", "single", "weighted"])
def test_every_method_gives_a_monotone_tree(method: str):
    rng = np.random.default_rng(5)
    m = np.triu(rng.integers(0, 30, size=(6, 6)).astype(float))
    i, j = np.nonzero(m)
    hits = unit_hits(i, j, m[i, j], 6)
    d = cluster(list("abcdef"), i, j, m[i, j], hits, level="genome", method=method)
    assert is_monotonic(d.linkage)


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"names": ["a"]}, "two units or more"),
        ({"method": "ward"}, "Unknown linkage method 'ward'"),
        ({"level": "bin"}, "Unknown level 'bin'"),
        ({"hits": np.ones(2)}, "3 unit"),
        ({"node1": [0, 1]}, "for 1 contact"),
        ({"node2": [3]}, "outside 0..2"),
    ],
)
def test_cluster_refuses_what_it_cannot_draw(kwargs: dict, message: str):
    arguments: dict[str, Any] = {
        "names": ["a", "b", "c"],
        "node1": [0],
        "node2": [1],
        "contacts": [1.0],
        "hits": np.ones(3),
        "level": "genome",
    }
    arguments.update(kwargs)
    names = arguments.pop("names")
    node1 = arguments.pop("node1")
    node2 = arguments.pop("node2")
    contacts = arguments.pop("contacts")
    hits = arguments.pop("hits")
    with pytest.raises(ValueError, match=message):
        cluster(names, node1, node2, contacts, hits, **arguments)


def test_in_drawing_order_renumbers_the_leaves_only():
    z = np.array([[2.0, 0.0, 1.0, 2.0], [1.0, 3.0, 2.0, 3.0]])
    order = leaves_list(z)
    drawn = in_drawing_order(z, order)
    assert leaves_list(drawn).tolist() == [0, 1, 2]
    np.testing.assert_array_equal(drawn[:, 2:], z[:, 2:])
    assert drawn[1, 1] == 3  # a merge keeps its number


def test_newick():
    z = np.array([[0.0, 1.0, 0.5, 2.0], [3.0, 2.0, 1.25, 3.0]])
    d = Dendrogram("contig", "MAG 1", ("c1", "c(2)", "it's"), z)
    assert d.to_newick() == "((c1:0.5,'c(2)':0.5):0.75,'it''s':1.25)'MAG 1';"
    assert Dendrogram("genome", None, ("x",), np.zeros((0, 4))).to_newick() == "x;"
    assert Dendrogram("genome", None, ("x",), np.zeros((0, 4))).height == 0.0


def test_newick_of_a_chain_deeper_than_python_recurses():
    n = 3000
    z = np.array(
        [[0.0, 1.0, 1.0, 2.0]]
        + [
            [float(k + 1), float(n + k - 1), float(k + 1), float(k + 2)]
            for k in range(1, n - 1)
        ]
    )
    leaves = tuple(f"c{k}" for k in range(n))
    text = Dendrogram("contig", "g", leaves, z).to_newick()
    assert text.count("(") == text.count(")") == n - 1
    assert text.endswith(")g;")


# ---------------------------------------------------------------------------
# Computing and reading back
# ---------------------------------------------------------------------------


def test_dendrograms_are_stored_and_read_back(built: Path):
    validate(built, full=True)
    mc = MetaCooler(built)
    names = [d.name for d in mc.dendrograms]
    # The genomes', then each genome's of two contigs or more: MAG_C has one,
    # and __unbinned__ is no genome.
    assert names == ["genomes", "MAG_A", "MAG_B"]
    assert set(_tree(mc).leaves) == {"MAG_A", "MAG_B", "MAG_C"}
    assert set(_tree(mc, "MAG_A").leaves) == {"a1", "a2", "a3"}
    assert mc.dendrogram("MAG_C") is None
    assert mc.dendrogram("__unbinned__") is None
    with pytest.raises(KeyError, match="'nope' not found"):
        mc.dendrogram("nope")
    params = mc.dendrogram_parameters
    assert params is not None
    assert params["method"] == "average"
    assert params["levels"] == ["genome", "contig"]
    assert params["depends_on"] == ["pixels", "genome_id"]
    assert params["balance"] is None


def test_one_dendrogram_read_alone_is_the_one_read_with_the_others(built: Path):
    alone = MetaCooler(built).dendrogram("MAG_B")
    mc = MetaCooler(built)
    _ = mc.dendrograms
    together = mc.dendrogram("MAG_B")
    assert alone is not None and together is not None
    assert alone.leaves == together.leaves
    np.testing.assert_array_equal(alone.linkage, together.linkage)
    with pytest.raises(KeyError):
        mc.dendrogram("nope")
    assert mc.dendrogram("MAG_C") is None


def test_the_dendrograms_are_those_of_the_contact_network(built: Path):
    """Against the network metacooler exports, clustered by scipy here."""
    mc = MetaCooler(built)
    edges = network(built, level="contig", ids=True)
    assert edges is not None
    n1, n2 = edges["node1"].to_numpy(), edges["node2"].to_numpy()
    counts = edges["value"].to_numpy(float)
    contig_hits = unit_hits(n1, n2, counts, len(mc.contigs))
    names = mc.contigs["name"].to_numpy(dtype=object)
    genome = mc.contigs["genome_id"].to_numpy()
    for gname in ("MAG_A", "MAG_B"):
        gid = mc.genomes["name"].tolist().index(gname)
        members = np.flatnonzero(genome == gid)
        place = {int(c): k for k, c in enumerate(members)}
        keep = np.isin(n1, members) & np.isin(n2, members) & (n1 != n2)
        i = np.array([place[int(c)] for c in n1[keep]], dtype=int)
        j = np.array([place[int(c)] for c in n2[keep]], dtype=int)
        distances = contact_distances(i, j, counts[keep], contig_hits[members])
        z = linkage(distances, "average")
        expected = Dendrogram("contig", gname, tuple(names[members]), z)
        stored = mc.dendrogram(gname)
        assert stored is not None
        assert _cophenetic(stored) == pytest.approx(_cophenetic(expected))
    genome_edges = network(built, level="genome")
    assert genome_edges is not None
    binned = ["MAG_A", "MAG_B", "MAG_C"]
    pairs = genome_edges[
        genome_edges["node1"].isin(binned) & genome_edges["node2"].isin(binned)
    ]
    genome_hits = np.bincount(genome, weights=contig_hits, minlength=len(mc.genomes))
    order = {name: k for k, name in enumerate(binned)}
    distances = contact_distances(
        pairs["node1"].map(order).to_numpy(),
        pairs["node2"].map(order).to_numpy(),
        pairs["value"].to_numpy(float),
        genome_hits[[mc.genomes["name"].tolist().index(n) for n in binned]],
    )
    expected = Dendrogram("genome", None, tuple(binned), linkage(distances, "average"))
    assert _cophenetic(_tree(mc)) == pytest.approx(_cophenetic(expected))
    # The contigs of a genome are closer to one another than to another
    # genome's: the map was drawn so.
    assert _tree(mc).height > max(
        d.height for d in mc.dendrograms if d.level == "contig"
    )


@pytest.mark.parametrize(
    ("levels", "names"),
    [
        (["genome"], ["genomes"]),
        (["contig"], ["MAG_A", "MAG_B"]),
        ("genome", ["genomes"]),
    ],
)
def test_one_level(tree_map: Path, levels, names: list[str]):
    result = compute_dendrograms(tree_map, levels=levels)
    assert [d.name for d in result] == names
    assert [d.name for d in MetaCooler(tree_map).dendrograms] == names


def test_balanced_dendrograms_depend_on_their_weight(tree_map: Path):
    normalize_ice(tree_map, name="ice", min_nnz=0, mad_max=0)
    compute_dendrograms(tree_map, balance="ice", method="complete")
    params = MetaCooler(tree_map).dendrogram_parameters
    assert params is not None
    assert params["depends_on"] == ["pixels", "genome_id", "bins/ice"]
    assert params["balance"] == "ice" and params["method"] == "complete"
    validate(tree_map, full=True)


def test_computing_without_storing_leaves_the_map_alone(tree_map: Path):
    drop_dendrograms(tree_map)
    result = compute_dendrograms(tree_map, store=False)
    assert len(result) == 3
    assert MetaCooler(tree_map).dendrograms == []
    assert MetaCooler(tree_map).dendrogram() is None
    assert MetaCooler(tree_map).dendrogram_parameters is None


def test_too_many_leaves_are_left_out(tree_map: Path, caplog: pytest.LogCaptureFixture):
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        result = compute_dendrograms(tree_map, max_leaves=2)
    assert result == []
    assert "No dendrogram of 'the genomes', \"the contigs of 'MAG_A'\"" in caplog.text
    assert "No dendrogram computed" in caplog.text
    # The map keeps the run, empty, and still checks.
    assert MetaCooler(tree_map).dendrograms == []
    validate(tree_map, full=True)


def test_a_map_of_one_genome_has_no_dendrogram_of_the_genomes(tmp_path: Path):
    path = tmp_path / "one.metacool"
    pairs = tmp_path / "one.pairs"
    pairs.write_text(
        "## pairs format v1.0\n#chromsize: x 1000\n#chromsize: y 1000\n"
        "#columns: readID chrom1 pos1 chrom2 pos2\n"
        "r1\tx\t10\ty\t20\nr2\tx\t30\tx\t40\n"
    )
    from_pairs(
        path,
        bins=pd.DataFrame({"chrom": ["x", "y"], "start": 0, "end": 1000}),
        pairs=pairs,
        contig_genome_map={"x": "G", "y": "G"},
        ps=False,
    )
    result = compute_dendrograms(path)
    assert [d.name for d in result] == ["G"]


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"levels": ["bin"]}, "levels must be among"),
        ({"levels": []}, "levels must be among"),
        ({"method": "ward"}, "Unknown linkage method"),
        ({"max_leaves": 1}, "max_leaves must be at least 2"),
    ],
)
def test_compute_refuses_bad_options(built: Path, kwargs: dict, message: str):
    with pytest.raises(ValueError, match=message):
        compute_dendrograms(built, **kwargs)


def test_an_unknown_weight_is_refused(built: Path):
    with pytest.raises(KeyError, match="No weight column 'nope'"):
        compute_dendrograms(built, balance="nope", store=False)


def test_a_map_without_contacts(tmp_path: Path):
    path = tmp_path / "empty.metacool"
    pairs = tmp_path / "empty.pairs"
    pairs.write_text(
        "## pairs format v1.0\n#chromsize: x 1000\n#chromsize: y 1000\n"
        "#columns: readID chrom1 pos1 chrom2 pos2\n"
    )
    from_pairs(
        path,
        bins=pd.DataFrame({"chrom": ["x", "y"], "start": 0, "end": 1000}),
        pairs=pairs,
        contig_genome_map={"x": "G", "y": "H"},
        ps=False,
    )
    (d,) = compute_dendrograms(path, levels=["genome"])
    assert d.height == 1.0  # flat: no contact at all


def test_the_package_exports_the_dendrogram_api():
    assert metacooler.compute_dendrograms is compute_dendrograms
    assert metacooler.write_dendrograms is write_dendrograms
    assert metacooler.drop_dendrograms is drop_dendrograms
    assert metacooler.Dendrogram is Dendrogram


# ---------------------------------------------------------------------------
# Writing dendrograms made elsewhere
# ---------------------------------------------------------------------------


def _hand_made() -> list[Dendrogram]:
    """Two dendrograms of a tool's own, as scipy numbers their leaves."""
    z = np.array([[0.0, 2.0, 0.5, 2.0], [1.0, 3.0, 0.9, 3.0]])
    return [
        Dendrogram("contig", "MAG_B", ("b1", "b2", "b3"), z),
        Dendrogram("genome", None, ("MAG_A", "MAG_B", "MAG_C"), z),
    ]


def test_dendrograms_made_elsewhere_are_stored_in_drawing_order(tree_map: Path):
    write_dendrograms(
        tree_map,
        _hand_made(),
        parameters={"tool": "mine", "when": Path("today")},
        depends_on="pixels",
        commands=["mine --cluster"],
    )
    validate(tree_map, full=True)
    mc = MetaCooler(tree_map)
    assert [d.name for d in mc.dendrograms] == ["genomes", "MAG_B"]
    # leaves_list of the hand-made linkage is (1, 0, 2): b2, b1, b3.
    assert _tree(mc, "MAG_B").leaves == ("b2", "b1", "b3")
    assert leaves_list(_tree(mc, "MAG_B").linkage).tolist() == [0, 1, 2]
    assert mc.dendrogram_parameters == {
        "tool": "mine",
        "when": "today",
        "depends_on": ["pixels"],
    }
    assert mc.metadata["commands"][-1] == "mine --cluster"


@pytest.mark.parametrize(
    ("dendrograms", "message"),
    [
        (
            [Dendrogram("bin", None, ("a", "b"), np.zeros((1, 4)))],
            "Unknown dendrogram level",
        ),
        (
            [Dendrogram("contig", "MAG_Z", ("a1", "a2"), np.array([[0, 1, 1, 2.0]]))],
            "no genome 'MAG_Z'",
        ),
        (
            [Dendrogram("contig", "MAG_A", ("a1",), np.zeros((0, 4)))],
            "needs two leaves or more",
        ),
        (
            [Dendrogram("contig", "MAG_A", ("a1", "a2"), np.array([[0, 5, 1, 2.0]]))],
            "no valid linkage: it merges a node it does not have",
        ),
        (
            [Dendrogram("contig", "MAG_A", ("a1", "a2"), np.array([[0, 1, 1, 3.0]]))],
            "does not hold its children's leaves",
        ),
        (
            [Dendrogram("contig", "MAG_A", ("a1", "a2"), np.array([[0, 0.5, 1, 2.0]]))],
            "not whole numbers",
        ),
        (
            [Dendrogram("contig", "MAG_A", ("a1", "zz"), np.array([[0, 1, 1, 2.0]]))],
            "the map has no contig of: 'zz'",
        ),
        (
            [Dendrogram("genome", None, ("MAG_A", "x"), np.array([[0, 1, 1, 2.0]]))]
            * 2,
            "has leaves the map has no genome of",
        ),
        (
            [Dendrogram("genome", None, ("MAG_A", "MAG_B"), np.array([[0, 1, 1, 2.0]]))]
            * 2,
            "two dendrograms of the genomes",
        ),
        (
            [Dendrogram("contig", "MAG_A", ("a1", "a2"), np.array([[0, 1, 1, 2.0]]))]
            * 2,
            "two dendrograms of the contigs of 'MAG_A'",
        ),
        (
            [Dendrogram("contig", "MAG_A", ("a1", "b1"), np.array([[0, 1, 1, 2.0]]))],
            "a contig of another genome",
        ),
    ],
)
def test_dendrograms_that_are_not_the_maps_are_refused(
    tree_map: Path, dendrograms: list[Dendrogram], message: str
):
    before = _by_name(MetaCooler(tree_map))
    with pytest.raises(ValueError, match=message):
        write_dendrograms(tree_map, dendrograms)
    assert _by_name(MetaCooler(tree_map)) == before
    with h5py.File(tree_map, "r") as f:
        assert ".dendrograms-scratch" not in f


@pytest.mark.parametrize(
    ("depends_on", "message"),
    [
        (["coverage"], "'coverage'"),
        (["contigs/genome_id"], "'contigs/genome_id'"),
        (["bins/nope"], "'bins/nope'"),
        (["contigs/nope"], "'contigs/nope'"),
    ],
)
def test_depends_on_names_what_the_map_holds(
    tree_map: Path, depends_on: list[str], message: str
):
    with pytest.raises(ValueError, match=message):
        write_dendrograms(tree_map, _hand_made(), depends_on=depends_on)


@pytest.mark.parametrize(
    "parameters",
    # NaN would be written, and JSON.parse, which chromosomix reads it with,
    # refuses it; a key that is not a string is no JSON object's.
    [{"x": float("nan")}, {"x": {1j: 2}}],
)
def test_parameters_must_be_json(tree_map: Path, parameters: dict[str, object]):
    with pytest.raises(ValueError, match="parameters must be JSON"):
        write_dendrograms(tree_map, _hand_made(), parameters=parameters)


def test_no_dendrogram_is_an_empty_run(tree_map: Path):
    write_dendrograms(tree_map, [])
    validate(tree_map, full=True)
    assert MetaCooler(tree_map).dendrograms == []


def test_drop_dendrograms(tree_map: Path):
    assert drop_dendrograms(tree_map) is True
    assert drop_dendrograms(tree_map) is False
    assert MetaCooler(tree_map).dendrograms == []


def test_drop_dendrograms_leaves_a_plain_cooler_alone(tmp_path: Path):
    import cooler

    path = tmp_path / "plain.cool"
    cooler.create_cooler(
        str(path),
        pd.DataFrame({"chrom": ["x"], "start": [0], "end": [10]}),
        pd.DataFrame({"bin1_id": [0], "bin2_id": [0], "count": [1]}),
    )
    with pytest.raises(ValueError, match=r"not a \.metacool map"):
        drop_dendrograms(path)


def test_dendrograms_of_an_entry_of_a_collection(built: Path, tmp_path: Path):
    from metacooler.io.mmetacool import create_mmetacool

    collection = tmp_path / "maps.mmetacool"
    create_mmetacool(collection, {"one": built})
    uri = f"{collection}::entries/one"
    validate(uri, full=True)
    assert [d.name for d in MetaCooler(uri).dendrograms] == [
        "genomes",
        "MAG_A",
        "MAG_B",
    ]
    compute_dendrograms(uri, levels=["genome"])
    assert [d.name for d in MetaCooler(uri).dendrograms] == ["genomes"]
    assert drop_dendrograms(uri) is True


# ---------------------------------------------------------------------------
# The format: what validate refuses
# ---------------------------------------------------------------------------


def _corrupt(path: Path, edit) -> None:
    with h5py.File(path, "r+") as f:
        edit(f["dendrograms"])


def _replace(group: h5py.Group, column: str, values) -> None:
    del group[column]
    group.create_dataset(column, data=np.asarray(values))


def _set(column: str, index, value):
    def edit(g: h5py.Group) -> None:
        values = g[column][()]
        values[index] = value
        parent, name = column.rsplit("/", 1)
        _replace(g[parent], name, values)

    return edit


def _swap_first_merge(g: h5py.Group) -> None:
    """Swap the children of the first merge of the genomes' dendrogram, which
    joins two of its three leaves: the leaves are then out of drawing order."""
    left, right = g["merges/left"][()], g["merges/right"][()]
    assert max(left[0], right[0]) < 3
    left[0], right[0] = right[0], left[0]
    _replace(g["merges"], "left", left)
    _replace(g["merges"], "right", right)


CORRUPTIONS = {
    "no parameters": (lambda g: g.attrs.__delitem__("parameters"), "no 'parameters'"),
    "parameters not JSON": (
        lambda g: g.attrs.__setitem__("parameters", "{oops"),
        "is not JSON",
    ),
    "parameters not an object": (
        lambda g: g.attrs.__setitem__("parameters", "[1]"),
        "must be a JSON object",
    ),
    "no depends_on": (lambda g: g.attrs.__delitem__("depends_on"), "no 'depends_on'"),
    "depends_on empty text": (
        lambda g: g.attrs.__setitem__("depends_on", [b""]),
        "list of non-empty text",
    ),
    "no table": (lambda g: g.__delitem__("table"), "Missing group: /dendrograms/table"),
    "no column": (
        lambda g: g["merges"].__delitem__("height"),
        "Missing column in /dendrograms/merges: height",
    ),
    "no index": (
        lambda g: g["indexes"].__delitem__("merge_offset"),
        "Missing index: /dendrograms/indexes/merge_offset",
    ),
    "short index": (
        lambda g: _replace(g["indexes"], "leaf_offset", g["indexes/leaf_offset"][:-1]),
        "leaf_offset length",
    ),
    "float units": (
        lambda g: _replace(g["leaves"], "unit", g["leaves/unit"][()].astype(float)),
        "must hold integers",
    ),
    "integer heights": (
        lambda g: _replace(g["merges"], "height", g["merges/height"][()].astype(int)),
        "must hold floats",
    ),
    "unknown level": (_set("table/level", 0, b"bin"), "got 'bin'"),
    "genome level not first": (
        lambda g: (
            _replace(g["table"], "level", [b"contig", b"genome", b"contig"]),
            _replace(g["table"], "genome", [0, -1, 2]),
        ),
        "as its first row",
    ),
    "genome level with a genome": (_set("table/genome", 0, 1), "is -1 for the"),
    "genome out of range": (_set("table/genome", 2, 99), "out of range"),
    "genomes out of order": (
        lambda g: _replace(g["table"], "genome", [-1, 2, 1]),
        "ascending genome order",
    ),
    "one leaf": (_set("table/n_leaves", 1, 1), "at least 2"),
    "offsets off": (
        _set("indexes/leaf_offset", 1, 2),
        "leaf_offset is inconsistent",
    ),
    "leaf filed under another": (
        _set("leaves/dendrogram_id", 0, 1),
        "dendrogram_id does not match",
    ),
    "unit out of range": (_set("leaves/unit", 0, 99), "unit values out of range"),
    "unit repeated": (
        lambda g: _set("leaves/unit", 1, g["leaves/unit"][0])(g),
        "repeats a unit",
    ),
    "contig of another genome": (
        lambda g: _set("leaves/unit", 3, int(g["leaves/unit"][6]))(g),
        "a contig of another genome",
    ),
    "height not finite": (_set("merges/height", 0, np.inf), "no finite, positive"),
    "negative height": (_set("merges/height", 0, -1.0), "no finite, positive"),
    "merge made later": (_set("merges/left", 0, 9), "before it is made"),
    "node merged twice": (
        lambda g: _set("merges/right", 1, int(g["merges/left"][1]))(g),
        "merges a node twice",
    ),
    "size off": (_set("merges/size", 0, 5), "does not hold its children's leaves"),
    "not monotone": (_set("merges/height", 1, 0.0), "lower than one of its children"),
    "not in drawing order": (_swap_first_merge, "not stored in the order it is drawn"),
}


@pytest.mark.parametrize("name", list(CORRUPTIONS))
def test_validate_refuses_a_broken_dendrograms_group(tree_map: Path, name: str):
    edit, message = CORRUPTIONS[name]
    _corrupt(tree_map, edit)
    with pytest.raises(MetaCoolerFormatError, match=message):
        validate(tree_map, full=True)


def test_validate_refuses_dendrograms_that_are_not_a_group(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    with h5py.File(path, "r+") as f:
        f["dendrograms"] = np.zeros(3)
    with pytest.raises(MetaCoolerFormatError, match="/dendrograms is not a group"):
        validate(path)


def test_opening_a_map_checks_the_structure_only(tree_map: Path):
    _corrupt(tree_map, _set("merges/height", 1, 0.0))
    MetaCooler(tree_map)  # the structure holds
    _corrupt(tree_map, lambda g: g["indexes"].__delitem__("merge_offset"))
    with pytest.raises(MetaCoolerFormatError, match="Missing index"):
        MetaCooler(tree_map)


def test_a_broken_group_is_named_with_its_remedy(tree_map: Path):
    _corrupt(tree_map, _set("merges/height", 1, 0.0))
    with pytest.raises(MetaCoolerFormatError, match=r"drop_dendrograms\("):
        write_dendrograms(tree_map, _hand_made())
    assert drop_dendrograms(tree_map) is True
    validate(tree_map, full=True)
    write_dendrograms(tree_map, _hand_made())


def test_a_map_broken_elsewhere_gets_no_dendrograms_hint(tree_map: Path):
    with h5py.File(tree_map, "r+") as f:
        f.attrs["nbins"] = 1
    with pytest.raises(MetaCoolerFormatError) as error:
        write_dendrograms(tree_map, _hand_made())
    assert "drop_dendrograms" not in str(error.value)


def test_a_broken_group_without_an_assignment_gets_no_hint(tree_map: Path):
    with h5py.File(tree_map, "r+") as f:
        del f["contigs/genome_id"]
    with pytest.raises(MetaCoolerFormatError) as error:
        write_dendrograms(tree_map, _hand_made())
    assert "drop_dendrograms" not in str(error.value)


def test_a_dendrograms_dataset_gets_the_hint(tree_map: Path):
    with h5py.File(tree_map, "r+") as f:
        del f["dendrograms"]
        f["dendrograms"] = np.zeros(2)
    with pytest.raises(MetaCoolerFormatError, match="drop_dendrograms"):
        write_dendrograms(tree_map, _hand_made())


# ---------------------------------------------------------------------------
# The writers that make a map from a map carry them, or drop them
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("inplace", [False, True], ids=["new-file", "in-place"])
def test_a_relabelling_that_moves_no_contig_keeps_them(tree_map: Path, inplace: bool):
    before = _by_name(MetaCooler(tree_map))
    out = tree_map if inplace else tree_map.with_name("out.metacool")
    # The same assignment, the genomes ordered otherwise.
    reassign(
        tree_map, ASSIGNMENT, None if inplace else out, inplace=inplace, layout="keep"
    )
    assert _same_trees(_by_name(MetaCooler(out)), before)
    validate(out, full=True)


#: What a reassignment that moves a3 from MAG_A to MAG_B says it drops.
_BOTH_CHANGED = (
    "Dropped 3 of the 3 dendrogram(s), whose genomes' contigs changed: the "
    "dendrogram of the genomes, that of the contigs of MAG_A, that of the "
    "contigs of MAG_B. Compute them again with 'metacooler dendrogram'."
)


@pytest.mark.parametrize("inplace", [False, True], ids=["new-file", "in-place"])
def test_a_relabelling_that_moves_a_contig_drops_those_it_changes(
    tree_map: Path, inplace: bool, caplog: pytest.LogCaptureFixture
):
    out = tree_map if inplace else tree_map.with_name("out.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(
            tree_map,
            {**ASSIGNMENT, "a3": "MAG_B"},
            None if inplace else out,
            inplace=inplace,
            layout="keep",
        )
    assert MetaCooler(out).dendrograms == []
    assert _BOTH_CHANGED in caplog.text
    validate(out, full=True)


@pytest.mark.parametrize("layout", ["keep", "genome-then-alpha"])
def test_a_reassignment_keeps_those_of_the_genomes_that_keep_their_contigs(
    tree_map: Path, layout: str, caplog: pytest.LogCaptureFixture
):
    """u1 goes from __unbinned__ to MAG_C: the dendrogram of the genomes, of
    which MAG_C is a leaf, goes; those of the contigs of MAG_A and MAG_B,
    whose contigs and their contacts are as they were, stay."""
    before = _by_name(MetaCooler(tree_map))
    out = tree_map.with_name("out.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(tree_map, {"u1": "MAG_C"}, out, layout=cast("Layout", layout))
    after = _by_name(MetaCooler(out))
    assert sorted(after) == ["MAG_A", "MAG_B"]
    assert _same_trees(after, {name: before[name] for name in after})
    assert (
        "Dropped 1 of the 3 dendrogram(s), whose genomes' contigs changed: the "
        "dendrogram of the genomes." in caplog.text
    )
    validate(out, full=True)


def test_those_that_no_longer_match_are_not_carried(
    tree_map: Path, caplog: pytest.LogCaptureFixture
):
    """Moved by a writer that knows nothing of them: dropped, not kept."""
    with h5py.File(tree_map, "r+") as f:
        f["dendrograms"].attrs["digests"] = json.dumps(
            {"contigs": "0" * 64, "genomes": "0" * 64}
        )
    out = tree_map.with_name("out.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(tree_map, {"u1": "MAG_C"}, out, layout="genome-then-alpha")
    assert MetaCooler(out).dendrograms == []
    assert "Dropped /dendrograms" in caplog.text


def test_that_of_the_genomes_stays_when_its_genomes_do(tree_map: Path):
    """Of a selection of the genomes, the dendrogram of the genomes stays
    when a genome it leaves out changes."""
    compute_dendrograms(tree_map, genomes=["MAG_A", "MAG_B"])
    before = _by_name(MetaCooler(tree_map))
    reassign(tree_map, {"u1": "MAG_C"}, inplace=True, layout="keep")
    assert _same_trees(_by_name(MetaCooler(tree_map)), before)
    validate(tree_map, full=True)


@pytest.mark.parametrize("inplace", [False, True], ids=["new-file", "in-place"])
def test_a_genome_made_drops_that_of_all_the_genomes(
    tree_map: Path, inplace: bool, caplog: pytest.LogCaptureFixture
):
    """u1 goes from __unbinned__ to a new genome, MAG_D: each genome of the
    dendrogram of the genomes keeps its contigs, but it would not place
    MAG_D, so it goes; those of the contigs of MAG_A and MAG_B stay."""
    before = _by_name(MetaCooler(tree_map))
    out = tree_map if inplace else tree_map.with_name("out.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(
            tree_map,
            {"u1": "MAG_D"},
            None if inplace else out,
            inplace=inplace,
            layout="keep",
        )
    after = _by_name(MetaCooler(out))
    assert sorted(after) == ["MAG_A", "MAG_B"]
    assert _same_trees(after, {name: before[name] for name in after})
    assert (
        "Dropped 1 of the 3 dendrogram(s), whose genomes' contigs changed: the "
        "dendrogram of the genomes, which lacks the new genome(s) MAG_D."
    ) in caplog.text
    validate(out, full=True)


def test_that_of_genomes_named_stays_when_a_genome_is_made(tree_map: Path):
    """Of genomes selected by name, a genome made since is not one of them."""
    compute_dendrograms(tree_map, genomes=["MAG_A", "MAG_B"])
    before = _by_name(MetaCooler(tree_map))
    reassign(tree_map, {"u1": "MAG_D"}, inplace=True, layout="keep")
    assert _same_trees(_by_name(MetaCooler(tree_map)), before)
    validate(tree_map, full=True)


def test_a_renamed_genome_keeps_them_under_its_name(tree_map: Path):
    before = _by_name(MetaCooler(tree_map))
    reassign(
        tree_map,
        {c: "MAG_Z" if g == "MAG_A" else g for c, g in ASSIGNMENT.items()},
        inplace=True,
        layout="keep",
    )
    after = _by_name(MetaCooler(tree_map))
    assert sorted(after) == ["MAG_B", "MAG_Z", "genomes"]
    assert after["MAG_Z"] == pytest.approx(before["MAG_A"])
    renamed = {
        frozenset("MAG_Z" if g == "MAG_A" else g for g in pair): height
        for pair, height in before["genomes"].items()
    }
    assert after["genomes"] == pytest.approx(renamed)
    validate(tree_map, full=True)


def test_those_of_a_weight_the_reassignment_drops_go(
    tree_map: Path, caplog: pytest.LogCaptureFixture
):
    """Dendrograms balanced with a weight of the genomes go with the weight,
    whatever genome they are of."""
    normalize_ice(tree_map, name="ice", min_nnz=0, mad_max=0)
    compute_dendrograms(tree_map, balance="ice")
    out = tree_map.with_name("out.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(tree_map, {"u1": "MAG_C"}, out, layout="genome-then-alpha")
    assert MetaCooler(out).dendrograms == []
    assert "Dropped the dendrograms: they were computed from the weight" in (
        caplog.text
    )


def test_a_regrouping_renumbers_them(tree_map: Path):
    """The contigs and genomes move to other rows, the dendrograms with them."""
    reassign(tree_map, ASSIGNMENT, inplace=True, layout="genome-then-length")
    before = _by_name(MetaCooler(tree_map))
    out = tree_map.with_name("alpha.metacool")
    reassign(tree_map, ASSIGNMENT, out, layout="genome-then-alpha")
    mc = MetaCooler(out)
    assert mc.contigs["name"].tolist() != MetaCooler(tree_map).contigs["name"].tolist()
    assert _same_trees(_by_name(mc), before)
    validate(out, full=True)


def test_a_regrouping_that_moves_a_contig_drops_those_it_changes(
    tree_map: Path, caplog: pytest.LogCaptureFixture
):
    out = tree_map.with_name("out.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(
            tree_map, {**ASSIGNMENT, "a3": "MAG_B"}, out, layout="genome-then-alpha"
        )
    assert MetaCooler(out).dendrograms == []
    assert _BOTH_CHANGED in caplog.text
    validate(out, full=True)


def test_a_regrouping_names_what_it_would_not_carry(tree_map: Path):
    with h5py.File(tree_map, "r+") as f:
        f["dendrograms"].attrs["note"] = "mine"
    assert "the attribute 'note' of /dendrograms" in _not_carried_by_regroup(
        MetaCooler(tree_map)
    )


def test_an_annotation_keeps_them_unless_they_read_its_column(
    tree_map: Path, tmp_path: Path
):
    table = tmp_path / "gc.tsv"
    table.write_text(
        "contig_name\tgc\n"
        + "".join(f"{c}\t0.{k + 1}\n" for k, c in enumerate(LENGTHS))
    )
    before = _by_name(MetaCooler(tree_map))
    annotate(tree_map, contigs_table=table, inplace=True)
    assert _same_trees(_by_name(MetaCooler(tree_map)), before)
    # Dendrograms computed from that column go when it changes.
    write_dendrograms(
        tree_map, MetaCooler(tree_map).dendrograms, depends_on=["pixels", "contigs/gc"]
    )
    table.write_text(
        "contig_name\tgc\n"
        + "".join(f"{c}\t0.{k + 2}\n" for k, c in enumerate(LENGTHS))
    )
    annotate(tree_map, contigs_table=table, inplace=True, replace=True)
    assert MetaCooler(tree_map).dendrograms == []


def test_replacing_or_dropping_their_weight_drops_them(
    tree_map: Path, caplog: pytest.LogCaptureFixture
):
    normalize_ice(tree_map, name="ice", min_nnz=0, mad_max=0)
    n_bins = len(MetaCooler(tree_map).bins())
    store_weights(tree_map, "other", np.ones(n_bins), method="x", depends_on="pixels")
    compute_dendrograms(tree_map, balance="ice")
    # Another weight replaced: they stay.
    store_weights(
        tree_map, "other", np.ones(n_bins), method="x", depends_on="pixels", force=True
    )
    assert len(MetaCooler(tree_map).dendrograms) == 3
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        store_weights(
            tree_map,
            "ice",
            np.ones(n_bins),
            method="x",
            depends_on="pixels",
            force=True,
        )
    assert MetaCooler(tree_map).dendrograms == []
    assert "computed from the weight /bins/ice" in caplog.text


def test_a_weight_dropped_by_a_reassignment_takes_them(tree_map: Path):
    """Moving a contig drops a genome-scoped weight, and dendrograms balanced
    with it, by either rule."""
    normalize_ice(tree_map, name="ice", min_nnz=0, mad_max=0)
    compute_dendrograms(tree_map, balance="ice")
    reassign(tree_map, {**ASSIGNMENT, "a3": "MAG_B"}, inplace=True, layout="keep")
    assert MetaCooler(tree_map).dendrograms == []


def test_stale_dendrograms(tree_map: Path):
    with h5py.File(tree_map, "r") as f:
        assert stale_dendrograms(f) == []
        assert stale_dendrograms(f, pixels=True) == ["pixels"]
        assert stale_dendrograms(f, assignment=True) == ["genome_id"]
        assert stale_dendrograms(f, contig_columns=["gc"], weights=["ice"]) == []
    with h5py.File(tree_map, "r+") as f:
        f["dendrograms"].attrs["depends_on"] = [b""]  # unreadable: stale
        assert stale_dendrograms(f, weights=["ice"]) == ["bins/ice"]
        assert drop_stale_dendrograms(f) is False
        assert drop_stale_dendrograms(f, pixels=True) is True
        assert "dendrograms" not in f
        assert stale_dendrograms(f, pixels=True) == []


def test_carry_dendrograms(tree_map: Path, tmp_path: Path, caplog):
    out = tmp_path / "copy.h5"
    with h5py.File(tree_map, "r") as src, h5py.File(out, "w") as dst:
        assert carry_dendrograms(src, dst) is True
        assert "dendrograms" in dst
    with h5py.File(tree_map, "r+") as f:
        assert carry_dendrograms(f, f) is True  # nothing moves: left as it is
        n = len(f["contigs/name"])
        with caplog.at_level(logging.WARNING, logger="metacooler"):
            assert carry_dendrograms(f, f, contig_map=np.full(n, -1)) is False
        assert "dendrograms" not in f
        assert carry_dendrograms(f, f) is False
    assert "a genome or a contig of theirs is not in the map written" in caplog.text


def test_a_rebinning_by_contig_keeps_them(tree_map: Path, tmp_path: Path):
    out = tmp_path / "coarse.metacool"
    binnify(tree_map, out, 1_000)
    assert _by_name(MetaCooler(out)) == _by_name(MetaCooler(tree_map))
    validate(out, full=True)


def test_a_rebinning_drops_balanced_ones(
    tree_map: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    normalize_ice(tree_map, name="ice", min_nnz=0, mad_max=0)
    compute_dendrograms(tree_map, balance="ice")
    out = tmp_path / "coarse.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(tree_map, out, 1_000)
    assert MetaCooler(out).dendrograms == []
    assert "computed with the weight ice, which is not carried" in caplog.text


def test_a_rebinning_by_genome_drops_them(
    tree_map: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    out = tmp_path / "by-genome.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(tree_map, out, 1_000, level="genome")
    assert MetaCooler(out).dendrograms == []
    assert "binned by genome, it has none of its contigs" in caplog.text
    validate(out, full=True)


def test_a_merge_drops_them(tree_map: Path, caplog: pytest.LogCaptureFixture):
    replica = tree_map.with_name("replica.metacool")
    shutil.copy(tree_map, replica)
    drop_dendrograms(replica)
    out = tree_map.with_name("merged.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([replica, tree_map], out)
    assert MetaCooler(out).dendrograms == []
    assert "The dendrograms of the inputs are not carried" in caplog.text
    validate(out, full=True)


def test_a_merge_without_dendrograms_says_nothing(
    tree_map: Path, caplog: pytest.LogCaptureFixture
):
    drop_dendrograms(tree_map)
    replica = tree_map.with_name("replica.metacool")
    shutil.copy(tree_map, replica)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([tree_map, replica], tree_map.with_name("merged.metacool"))
    assert "dendrograms" not in caplog.text


# ---------------------------------------------------------------------------
# A selection: --genomes, --contigs, --filter
# ---------------------------------------------------------------------------


def _expected(mc: MetaCooler, chosen: list[str]) -> dict[str, Dendrogram]:
    """The dendrograms of the *chosen* contigs, by name, built here from the
    contig network: a genome stands for its chosen contigs, and the hits are
    the whole map's."""
    edges = network(mc.uri, level="contig", ids=True)
    assert edges is not None
    n1, n2 = edges["node1"].to_numpy(), edges["node2"].to_numpy()
    counts = edges["value"].to_numpy(float)
    contig_hits = unit_hits(n1, n2, counts, len(mc.contigs))
    names = mc.contigs["name"].to_numpy(dtype=object)
    genome = mc.contigs["genome_id"].to_numpy()
    genome_names = mc.genomes["name"].to_numpy(dtype=object)
    picked = np.isin(names, chosen)
    keep = picked[n1] & picked[n2]
    n1, n2, counts = n1[keep], n2[keep], counts[keep]
    out: dict[str, Dendrogram] = {}
    binned = [
        g
        for g in range(len(genome_names))
        if genome_names[g] != "__unbinned__" and (picked & (genome == g)).any()
    ]
    if len(binned) >= 2:
        order = np.full(len(genome_names), -1)
        order[binned] = np.arange(len(binned))
        g1, g2 = order[genome[n1]], order[genome[n2]]
        both = (g1 >= 0) & (g2 >= 0)
        hits = np.bincount(
            genome[picked], weights=contig_hits[picked], minlength=len(genome_names)
        )
        distances = contact_distances(g1[both], g2[both], counts[both], hits[binned])
        out["genomes"] = Dendrogram(
            "genome", None, tuple(genome_names[binned]), linkage(distances, "average")
        )
    for g in binned:
        members = np.flatnonzero(picked & (genome == g))
        if len(members) < 2:
            continue
        place = np.full(len(names), -1)
        place[members] = np.arange(len(members))
        inner = (place[n1] >= 0) & (place[n2] >= 0) & (n1 != n2)
        distances = contact_distances(
            place[n1[inner]], place[n2[inner]], counts[inner], contig_hits[members]
        )
        name = str(genome_names[g])
        out[name] = Dendrogram(
            "contig", name, tuple(names[members]), linkage(distances, "average")
        )
    return out


@pytest.mark.parametrize(
    ("selection", "chosen"),
    [
        ({"genomes": ["MAG_A", "MAG_B"]}, ["a1", "a2", "a3", "b1", "b2", "b3"]),
        (
            {"filters": ["contigs.length >= 2kb"]},
            ["a1", "a2", "a3", "b2", "b3", "c1"],
        ),
        (
            {"genomes": ["MAG_B", "MAG_C"], "contigs": ["a2", "a3"]},
            ["a2", "a3", "b1", "b2", "b3", "c1"],
        ),
        (
            {"filters": ["contigs.genome != MAG_C", "contigs.contig !~ 1$"]},
            ["a2", "a3", "b2", "b3"],
        ),
    ],
)
def test_a_selection_clusters_its_contigs(built: Path, selection, chosen):
    """Against the network, clustered by scipy here: each genome stands for
    its selected contigs, and the hits are the whole map's."""
    mc = MetaCooler(built)
    computed = compute_dendrograms(built, store=False, **selection)
    expected = _expected(mc, chosen)
    assert [d.name for d in computed] == list(expected)
    for d in computed:
        assert set(d.leaves) == set(expected[d.name].leaves)
        assert _cophenetic(d) == pytest.approx(_cophenetic(expected[d.name]))


def test_genomes_selected_whole_keep_their_contigs_dendrograms(built: Path):
    """Selected whole, a genome's contigs are clustered as without a
    selection: same leaves, same linkage, the hits being the whole map's."""
    every = {d.name: d for d in compute_dendrograms(built, store=False)}
    two = compute_dendrograms(built, store=False, genomes=["MAG_A", "MAG_B"])
    assert [d.name for d in two] == ["genomes", "MAG_A", "MAG_B"]
    assert set(two[0].leaves) == {"MAG_A", "MAG_B"}
    for d in two[1:]:
        assert d.leaves == every[d.name].leaves
        np.testing.assert_array_equal(d.linkage, every[d.name].linkage)


def test_a_selection_brings_a_genome_under_max_leaves(tree_map: Path):
    """MAG_B has three contigs, two of them of 2 kb or more."""
    assert compute_dendrograms(tree_map, max_leaves=2, store=False) == []
    kept = compute_dendrograms(
        tree_map, max_leaves=2, store=False, filters=["contigs.length >= 2kb"]
    )
    assert [d.name for d in kept] == ["MAG_B"]
    assert set(kept[0].leaves) == {"b2", "b3"}


def test_a_selection_is_stored_with_the_dendrograms(tree_map: Path):
    compute_dendrograms(
        tree_map,
        genomes=["MAG_A", "MAG_B"],
        contigs=["c1"],
        filters=["contigs.length >= 2kb", "genomes.n_contigs >= 1"],
    )
    mc = MetaCooler(tree_map)
    params = mc.dendrogram_parameters
    assert params is not None
    assert params["genomes"] == ["MAG_A", "MAG_B"]
    assert params["contigs"] == ["c1"]
    assert params["filters"] == ["contigs.length >= 2kb", "genomes.n_contigs >= 1"]
    # The genomes stand for the contigs the length filter selects.
    assert params["depends_on"] == ["pixels", "genome_id", "contigs/length"]
    validate(tree_map, full=True)
    compute_dendrograms(tree_map)
    params = MetaCooler(tree_map).dendrogram_parameters
    assert params is not None
    assert (params["genomes"], params["contigs"], params["filters"]) == (None,) * 3


@pytest.mark.parametrize(
    ("levels", "kept"),
    [(["genome", "contig"], False), (["contig"], True)],
)
def test_a_filtered_column_replaced_drops_the_genomes_dendrogram(
    tree_map: Path, tmp_path: Path, levels, kept: bool
):
    """A genome stands for the contigs a filter selects: replacing the
    column it reads drops the dendrograms, unless the genomes were not
    clustered, a contig filter then choosing leaves only."""
    table = tmp_path / "cov.tsv"
    table.write_text(
        "contig_name\tcov\n" + "".join(f"{c}\t{k + 1}\n" for k, c in enumerate(LENGTHS))
    )
    annotate(tree_map, contigs_table=table, inplace=True)
    compute_dendrograms(tree_map, levels=levels, filters=["contigs.cov > 1"])
    params = MetaCooler(tree_map).dendrogram_parameters
    assert params is not None
    assert ("contigs/cov" in params["depends_on"]) is not kept
    table.write_text(
        "contig_name\tcov\n" + "".join(f"{c}\t{k + 2}\n" for k, c in enumerate(LENGTHS))
    )
    annotate(tree_map, contigs_table=table, inplace=True, replace=True)
    assert bool(MetaCooler(tree_map).dendrograms) is kept


def test_a_genome_filter_or_a_genome_name_is_no_dependency(tree_map: Path):
    """A genome filter selects whole genomes: it chooses leaves, and changes
    no distance."""
    compute_dendrograms(
        tree_map, filters=["genomes.genome != MAG_C", "contigs.genome =~ MAG"]
    )
    params = MetaCooler(tree_map).dendrogram_parameters
    assert params is not None
    assert params["depends_on"] == ["pixels", "genome_id"]


def test_a_selection_of_unbinned_contigs_has_no_dendrogram(
    tree_map: Path, caplog: pytest.LogCaptureFixture
):
    with caplog.at_level(logging.INFO, logger="metacooler"):
        assert compute_dendrograms(tree_map, store=False, contigs=["u1", "c1"]) == []
    assert "No dendrogram of the genomes: 1 genome(s) to cluster" in caplog.text
    assert "No dendrogram computed" in caplog.text


@pytest.mark.parametrize(
    ("selection", "error", "message"),
    [
        ({"genomes": ["MAG_Z"]}, KeyError, r"MAG_Z"),
        ({"filters": ["contigs.length > 1Mb"]}, ValueError, r"Nothing passed"),
        ({"filters": ["contigs.colour == red"]}, ValueError, r"colour"),
    ],
)
def test_a_selection_of_nothing_stores_nothing(
    tree_map: Path, selection, error, message
):
    before = _by_name(MetaCooler(tree_map))
    with pytest.raises(error, match=message):
        compute_dendrograms(tree_map, **selection)
    assert _same_trees(_by_name(MetaCooler(tree_map)), before)


# ---------------------------------------------------------------------------
# The command line
# ---------------------------------------------------------------------------


def test_the_command_stores_them_and_writes_newick(tree_map: Path, tmp_path: Path):
    drop_dendrograms(tree_map)
    newick = tmp_path / "trees.nwk"
    result = CliRunner().invoke(
        cli,
        [
            "dendrogram",
            str(tree_map),
            "--level",
            "contig",
            "--method",
            "single",
            "--no-optimal-ordering",
            "--newick",
            str(newick),
            "-q",
        ],
    )
    assert result.exit_code == 0, result.output
    mc = MetaCooler(tree_map)
    assert [d.name for d in mc.dendrograms] == ["MAG_A", "MAG_B"]
    params = mc.dendrogram_parameters
    assert params is not None
    assert params["method"] == "single" and params["optimal_ordering"] is False
    lines = newick.read_text().splitlines()
    assert lines == [d.to_newick() for d in mc.dendrograms]
    assert "dendrogram" in mc.metadata["commands"][-1]
    # The Newick file is not replaced without --force.
    again = CliRunner().invoke(
        cli, ["dendrogram", str(tree_map), "--newick", str(newick)]
    )
    assert again.exit_code != 0
    assert "exists" in again.output
    forced = CliRunner().invoke(
        cli, ["dendrogram", str(tree_map), "--newick", str(newick), "-f", "-q"]
    )
    assert forced.exit_code == 0, forced.output
    assert len(newick.read_text().splitlines()) == 3


def test_the_command_clusters_a_selection(tree_map: Path, tmp_path: Path):
    result = CliRunner().invoke(
        cli,
        [
            "dendrogram",
            str(tree_map),
            "--genomes",
            "MAG_A,MAG_B",
            "--contigs",
            "c1",
            "--filter",
            "contigs.length >= 2kb",
            "-q",
        ],
    )
    assert result.exit_code == 0, result.output
    mc = MetaCooler(tree_map)
    expected = compute_dendrograms(
        tree_map,
        store=False,
        genomes=["MAG_A", "MAG_B"],
        contigs=["c1"],
        filters=["contigs.length >= 2kb"],
    )
    assert [d.name for d in mc.dendrograms] == [d.name for d in expected]
    for stored, computed in zip(mc.dendrograms, expected, strict=True):
        assert stored.leaves == computed.leaves
        np.testing.assert_allclose(stored.linkage, computed.linkage)
    params = mc.dendrogram_parameters
    assert params is not None
    assert params["filters"] == ["contigs.length >= 2kb"]
    bad = CliRunner().invoke(cli, ["dendrogram", str(tree_map), "--filter", "x"])
    assert bad.exit_code == 2
    assert "--filter" in bad.output


def test_the_tree_command_shows_the_group(tree_map: Path):
    result = CliRunner().invoke(cli, ["tree", str(tree_map)])
    assert result.exit_code == 0, result.output
    assert "dendrograms/" in result.output


def test_the_command_is_listed_with_the_editors():
    result = CliRunner().invoke(cli, ["--help"])
    assert "dendrogram" in result.output


def test_stored_parameters_are_json(tree_map: Path):
    with h5py.File(tree_map, "r") as f:
        parameters = json.loads(f["dendrograms"].attrs["parameters"])
    assert parameters["distance"] == "-log10 normalized contact"


def test_read_dendrograms_names_the_leaves(tree_map: Path):
    with h5py.File(tree_map, "r") as f:
        genomes = np.array(["__unbinned__", "MAG_A", "MAG_B", "MAG_C"], dtype=object)
        contigs = np.array(list(LENGTHS), dtype=object)
        stored = io_dendrograms.read_dendrograms(f["dendrograms"], genomes, contigs)
    assert [d.name for d in stored] == ["genomes", "MAG_A", "MAG_B"]


# ---------------------------------------------------------------------------
# The digests of the contigs and the genomes (docs/format.md#digests)
# ---------------------------------------------------------------------------


def _rename_genome(path: Path, old: str, new: str) -> None:
    """Rename a genome as a writer that knows nothing of /dendrograms does:
    its row keeps its contigs, and every other group is kept as it was."""
    with h5py.File(path, "r+") as f:
        names = [n.decode() for n in f["genomes/name"][()]]
        names[names.index(old)] = new
        del f["genomes/name"]
        f["genomes"].create_dataset("name", data=np.array(names, dtype="S"))


def test_the_dendrograms_record_the_digests_of_their_units(tree_map: Path):
    from metacooler.schema import link_end_digest

    with h5py.File(tree_map, "r") as f:
        assert json.loads(f["dendrograms"].attrs["digests"]) == {
            end: link_end_digest(f, end) for end in ("contigs", "genomes")
        }
    assert MetaCooler(tree_map).unmatched_groups == {}


def test_dendrograms_whose_genomes_changed_are_not_shown(
    tree_map: Path, caplog: pytest.LogCaptureFixture
):
    _rename_genome(tree_map, "MAG_A", "MAG_Z")
    validate(tree_map, full=True)  # not refused
    mc = MetaCooler(tree_map)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        assert mc.dendrograms == []
    assert mc.dendrogram() is None
    assert mc.dendrogram("MAG_Z") is None
    assert mc.dendrogram_parameters is None
    assert mc.unmatched_groups == {"dendrograms": ["genomes"]}
    assert "/dendrograms (the genomes changed)" in caplog.text


def test_dendrograms_without_digests_are_read_as_before(tree_map: Path):
    """metacooler 0.6 wrote no digests: the group is checked and shown."""
    with h5py.File(tree_map, "r+") as f:
        del f["dendrograms"].attrs["digests"]
    validate(tree_map, full=True)
    assert MetaCooler(tree_map).dendrograms


def test_a_malformed_dendrograms_digest_is_refused(tree_map: Path):
    with h5py.File(tree_map, "r+") as f:
        f["dendrograms"].attrs["digests"] = json.dumps({"contigs": "x"})
    with pytest.raises(MetaCoolerFormatError, match="must hold a non-empty text"):
        validate(tree_map, full=False)


@pytest.mark.parametrize("inplace", [False, True], ids=["new-file", "in-place"])
def test_a_writer_that_renumbers_drops_dendrograms_that_no_longer_match(
    tree_map: Path, inplace: bool, caplog: pytest.LogCaptureFixture
):
    _rename_genome(tree_map, "MAG_A", "MAG_Z")
    out = tree_map if inplace else tree_map.with_name("out.metacool")
    assignment = {
        contig: "MAG_Z" if genome == "MAG_A" else genome
        for contig, genome in ASSIGNMENT.items()
    }
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(
            tree_map,
            assignment,
            None if inplace else out,
            inplace=inplace,
            layout="genome-then-alpha",
        )
    assert "Dropped /dendrograms: the genomes changed" in caplog.text
    mc = MetaCooler(out)
    assert mc.dendrograms == [] and mc.unmatched_groups == {}


def test_a_rebinning_drops_dendrograms_that_no_longer_match(
    tree_map: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    _rename_genome(tree_map, "MAG_A", "MAG_Z")
    out = tmp_path / "coarse.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(tree_map, out, 1_000)
    assert "Dropped /dendrograms" in caplog.text
    assert MetaCooler(out).dendrograms == []


def test_a_renumbering_records_the_digests_of_the_map_written(tree_map: Path):
    from metacooler.schema import link_end_digest

    out = tree_map.with_name("out.metacool")
    reassign(tree_map, ASSIGNMENT, out, layout="genome-then-alpha")
    with h5py.File(out, "r") as f:
        assert json.loads(f["dendrograms"].attrs["digests"]) == {
            end: link_end_digest(f, end) for end in ("contigs", "genomes")
        }
    assert MetaCooler(out).dendrograms
