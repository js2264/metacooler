"""Marker genes: those found on a map's contigs (docs/format.md#markers), and
the statistics of groups of contigs computed from them
(docs/format.md#statistics).

A tool stores them with ``write_markers`` (``metacooler markers add`` those
that tables list); ``MetaCooler.markers`` reads them back, the contigs named,
but not those whose digest says the contigs changed; ``validate`` checks
them; ``genome_stats``, ``cluster_stats`` and ``group_stats`` compute the
quality of any group of contigs from them, as miComplete computes it, each
time they are read; and the writers that keep the contigs carry them.
"""

from __future__ import annotations

import json
import logging
import shutil
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pytest
from _cli_output import flat
from click.testing import CliRunner
from test_links import ASSIGNMENT, LENGTHS, _map

import metacooler
from metacooler.api import MetaCooler
from metacooler.cli.main import cli
from metacooler.filters import FilterError
from metacooler.io import markers as io_markers
from metacooler.io._utils import drop_dump_columns, resolve_contig_selection
from metacooler.io.annotate import annotate
from metacooler.io.markers import (
    HIT_COLUMNS,
    Markers,
    carry_markers,
    describe_marker_sets,
    drop_markers,
    markers_digest,
    read_marker_tables,
    read_markers,
    write_markers,
)
from metacooler.io.merge import merge
from metacooler.io.reassign import _not_carried_by_regroup, reassign
from metacooler.io.staging import MapChangedError
from metacooler.ops.binnify import binnify
from metacooler.ops.zoomify import zoomify
from metacooler.schema import MetaCoolerFormatError, check, validate
from metacooler.stats import (
    LENGTH_COLUMNS,
    MARKER_COLUMNS,
    gene_counts,
    length_stats,
    marker_quality,
    markers_exact,
)

#: Two marker sets: B of four markers, weighted; A of three, of weight 1.
SETS = pd.DataFrame(
    {
        "set": ["B", "B", "B", "B", "A", "A", "A"],
        "marker": ["b1", "b2", "b3", "b4", "a1", "a2", "a3"],
        "weight": [0.5, 0.25, 0.125, 0.125, 1.0, 1.0, 1.0],
    }
)
#: The markers found on the contigs: MAG_A has b1 to b3, b2 twice; MAG_B has
#: a1 to a3, a3 seen but dropped (count 0); u1 has b4.
HITS = pd.DataFrame(
    {
        "contig": ["a1", "a2", "a2", "a3", "b1", "b2", "b3", "u1", "a1"],
        "set": ["B", "B", "B", "B", "A", "A", "A", "B", "B"],
        "marker": ["b1", "b2", "b3", "b2", "a1", "a2", "a3", "b4", "b3"],
        "count": [1, 1, 1, 1, 1, 2, 0, 1, 1],
    }
)
#: MAG_A's contigs were called together, as one genome; MAG_B's were not.
GENES = pd.DataFrame(
    {
        "contig": ["a1", "a2", "a3", "b1", "b2", "b3", "c1"],
        "n_genes": [10, 20, 15, 5, 6, 7, 3],
        "called_in": [0, 0, 0, 1, 2, 2, -1],
    }
)
TOOL = {"tool": "metator markers", "version": "2.0"}


@pytest.fixture(scope="module")
def built(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A map with marker genes, built once: tests copy it."""
    path = _map(tmp_path_factory.mktemp("markers") / "map.metacool")
    write_markers(path, SETS, HITS, genes=GENES, parameters=TOOL)
    return path


@pytest.fixture
def marked(built: Path, tmp_path: Path) -> Path:
    path = tmp_path / "map.metacool"
    shutil.copy(built, path)
    return path


def _hits(path: Path | str) -> list[tuple]:
    """The markers of a map, by contig name, sorted."""
    markers = MetaCooler(path).markers
    assert markers is not None
    return sorted(markers.hits.itertuples(index=False, name=None))


def _stats(path: Path | str) -> dict[str, dict]:
    """The statistics of each genome of a map, by name."""
    stats = MetaCooler(path).genome_stats().set_index("genome")
    return stats.to_dict(orient="index")


# ---------------------------------------------------------------------------
# The arithmetic, against plain Python
# ---------------------------------------------------------------------------
def _reference_n(lengths: list[int], numerator: int, denominator: int):
    """The N and L of a group at numerator / denominator of its length."""
    if not lengths:
        return 0, 0
    total, running = sum(lengths), 0
    for rank, length in enumerate(sorted(lengths, reverse=True), start=1):
        running += length
        if denominator * running >= numerator * total:
            return length, rank
    raise AssertionError("unreachable")


def _reference_quality(counts: dict, markers: list[str], weights: list[float]):
    """miComplete's four numbers, as metaTOR's markers.marker_quality computes
    them."""
    weight = dict(zip(markers, weights, strict=True))
    present = [name for name in markers if counts.get(name, 0) > 0]
    if not present:
        return 0, 0.0, 0.0, 0.0, 0.0
    completeness = round(len(present) / len(markers), 4)
    redundancy = round(sum(counts[name] for name in present) / len(present), 4)
    seen = sum(weight[name] for name in markers if name in counts)
    duplicated = sum(weight[name] for name in present if counts[name] > 1)
    weighted_redundancy = round((duplicated + seen) / seen, 4)
    weighted_completeness = round(seen, 4) or 0.0001
    return (
        len(present),
        completeness,
        redundancy,
        weighted_completeness,
        weighted_redundancy,
    )


def test_length_stats_match_a_plain_count():
    rng = np.random.default_rng(7)
    lengths = rng.integers(1, 50_000, size=60)
    group = rng.integers(0, 9, size=120)
    contig = rng.integers(0, 60, size=120)
    pairs = sorted(set(zip(group.tolist(), contig.tolist(), strict=True)))
    group = np.array([g for g, _ in pairs])
    contig = np.array([c for _, c in pairs])
    out = length_stats(group, contig, 10, lengths)
    assert list(out.columns) == list(LENGTH_COLUMNS)
    for g in range(10):
        held = [int(lengths[c]) for c in contig[group == g]]
        assert (out.at[g, "n50"], out.at[g, "l50"]) == _reference_n(held, 1, 2)
        assert (out.at[g, "n90"], out.at[g, "l90"]) == _reference_n(held, 9, 10)


def test_length_stats_of_a_genome():
    # 4000 + 3000 = 7000 >= half of 9000; the 2000 makes 90 %.
    out = length_stats(
        np.array([0, 0, 0]), np.array([0, 1, 2]), 2, np.array([2000, 4000, 3000])
    )
    assert out.iloc[0].tolist() == [3000, 2, 2000, 3]
    assert out.iloc[1].tolist() == [0, 0, 0, 0]


def test_length_stats_of_groups_without_contigs():
    none = np.array([], dtype=np.int64)
    out = length_stats(none, none, 3, np.array([10, 20]))
    assert out.to_numpy().tolist() == [[0, 0, 0, 0]] * 3


def test_the_members_are_checked():
    with pytest.raises(ValueError, match="one group and one contig each"):
        length_stats(np.array([0, 1]), np.array([0]), 2, np.array([10, 20]))
    with pytest.raises(ValueError, match=r"not a group of \[0, 2\)"):
        length_stats(np.array([2]), np.array([0]), 2, np.array([10]))
    with pytest.raises(ValueError, match=r"not a contig of \[0, 1\)"):
        gene_counts(np.array([0]), np.array([3]), 1, np.array([5]))


def test_marker_quality_matches_micomplete_bit_for_bit():
    """Random groups, sets, weights and counts: every number is miComplete's,
    to the last bit, the set kept the one of the highest weighted
    completeness, the first on a tie."""
    rng = np.random.default_rng(11)
    n_contigs, n_groups = 40, 12
    set_sizes = [7, 11, 5]
    marker_set = np.repeat(np.arange(len(set_sizes)), set_sizes)
    weights = rng.choice([0.1, 0.2, 0.3, 1 / 3, 0.7, 1.0], size=len(marker_set))
    names = ["S0", "S1", "S2"]
    pairs = sorted(
        {
            (int(c), int(m))
            for c, m in zip(
                rng.integers(0, n_contigs, 90),
                rng.integers(0, len(marker_set), 90),
                strict=True,
            )
        }
    )
    hits = pd.DataFrame(
        {
            "contig_id": [c for c, _ in pairs],
            "marker_id": [m for _, m in pairs],
            "count": rng.choice([0, 1, 1, 1, 2, 3], size=len(pairs)),
        }
    )
    members = sorted(
        {
            (int(g), int(c))
            for g, c in zip(
                rng.integers(0, n_groups, 80),
                rng.integers(0, n_contigs, 80),
                strict=True,
            )
        }
    )
    group = np.array([g for g, _ in members])
    contig = np.array([c for _, c in members])
    out = marker_quality(
        group, contig, n_groups, hits, marker_set, weights, names, n_contigs
    )
    for g in range(n_groups):
        held = set(contig[group == g].tolist())
        found = hits[hits["contig_id"].isin(held)]
        best = None
        for s, name in enumerate(names):
            markers = np.flatnonzero(marker_set == s)
            counts: dict = {}
            for m, n in zip(found["marker_id"], found["count"], strict=True):
                if marker_set[m] == s:
                    counts[f"m{m}"] = counts.get(f"m{m}", 0) + int(n)
            quality = _reference_quality(
                counts, [f"m{m}" for m in markers], weights[markers].tolist()
            )
            if best is None or quality[3] > best[1][3]:
                best = (name, quality)
        assert best is not None
        row = out.iloc[g]
        assert row["marker_set"] == best[0]
        assert row["present_markers"] == best[1][0]
        assert row["completeness"] == best[1][1]
        assert row["redundancy"] == best[1][2]
        assert row["weighted_completeness"] == best[1][3]
        assert row["weighted_redundancy"] == best[1][4]


def test_a_group_without_a_present_marker_keeps_the_first_set():
    hits = pd.DataFrame({"contig_id": [0], "marker_id": [1], "count": [0]})
    pair = np.array([0, 1])
    out = marker_quality(pair, pair, 2, hits, pair, np.array([1.0, 1.0]), ["X", "Y"], 2)
    # A marker seen but dropped makes no quality: no marker is present.
    assert out["marker_set"].tolist() == ["X", "X"]
    assert out["completeness"].tolist() == [0.0, 0.0]
    assert out["present_markers"].tolist() == [0, 0]


def test_the_genes_and_whether_the_quality_is_the_tools():
    called_in = np.array([0, 0, 1, -1, 1])
    # Group 0: contigs 0 and 1, batch 0 whole; group 1: contig 2 of batch 1,
    # which holds contig 4 too; group 2: contig 3, called alone; group 3:
    # contigs 2 and 4, batch 1 whole; group 4: no contig.
    group = np.array([0, 0, 1, 2, 3, 3])
    contig = np.array([0, 1, 2, 3, 2, 4])
    exact = markers_exact(group, contig, 5, called_in)
    assert exact.tolist() == [True, False, False, True, False]
    genes = gene_counts(group, contig, 5, np.array([3, 4, 5, -1, 6]))
    assert genes.tolist() == [7, 5, -1, 11, 0]
    alone = markers_exact(np.array([0]), np.array([0]), 1, np.array([-1]))
    assert alone.tolist() == [False]


# ---------------------------------------------------------------------------
# Writing and reading
# ---------------------------------------------------------------------------
def test_the_markers_are_read_back_named(marked: Path):
    markers = MetaCooler(marked).markers
    assert isinstance(markers, Markers)
    assert markers.sets["set"].tolist() == ["B"] * 4 + ["A"] * 3
    assert markers.sets["weight"].tolist() == SETS["weight"].tolist()
    assert markers.formulas == {"B": "micomplete", "A": "micomplete"}
    assert markers.parameters == TOOL
    assert list(markers.hits.columns) == list(HIT_COLUMNS)
    expected = sorted(HITS.itertuples(index=False, name=None))
    assert _hits(marked) == expected
    # By contig, in the map's order.
    rows = {name: i for i, name in enumerate(MetaCooler(marked).contigs["name"])}
    order = [rows[name] for name in markers.hits["contig"]]
    assert order == sorted(order)
    genes = markers.contigs.set_index("contig")
    assert genes.loc["a2", "n_genes"] == 20 and genes.loc["u1", "n_genes"] == -1
    assert genes.loc["b2", "called_in"] == 2
    with h5py.File(marked, "r") as f:
        node = f["markers"]
        assert json.loads(node.attrs["sets"]) == [
            {"name": "B", "formula": "micomplete"},
            {"name": "A", "formula": "micomplete"},
        ]
        assert set(json.loads(node.attrs["digests"])) == {"contigs"}
        assert node["hits/count"].dtype == np.int32
        assert set(node) == {"table", "hits", "contigs"}
    validate(marked, full=True)


def test_the_markers_read_from_a_group(marked: Path):
    with h5py.File(marked, "r") as f:
        markers = read_markers(f)
    assert sorted(markers.hits.itertuples(index=False, name=None)) == sorted(
        HITS.itertuples(index=False, name=None)
    )


def test_the_genome_stats(marked: Path):
    stats = _stats(marked)
    assert list(MetaCooler(marked).genome_stats().columns) == [
        "genome",
        *LENGTH_COLUMNS,
        *MARKER_COLUMNS,
    ]
    mag_a = stats["MAG_A"]
    # b1, b2 (twice: a2 and a3), b3 (twice: a1 and a2) of B's four.
    assert mag_a["marker_set"] == "B"
    assert mag_a["present_markers"] == 3
    assert mag_a["completeness"] == 0.75
    assert mag_a["redundancy"] == round(5 / 3, 4)
    assert mag_a["weighted_completeness"] == 0.875
    assert mag_a["weighted_redundancy"] == round((0.25 + 0.125 + 0.875) / 0.875, 4)
    assert mag_a["n_genes"] == 45
    assert bool(mag_a["markers_exact"]) is True
    # 4000 + 3000 make half of 9000.
    assert (mag_a["n50"], mag_a["l50"]) == (3000, 2)
    mag_b = stats["MAG_B"]
    # a1 and a2 present (a2 twice), a3 seen but dropped: in A, whose weighted
    # completeness (3) beats B's (0).
    assert mag_b["marker_set"] == "A"
    assert mag_b["present_markers"] == 2
    assert mag_b["completeness"] == round(2 / 3, 4)
    assert mag_b["weighted_completeness"] == 3.0
    assert mag_b["weighted_redundancy"] == round(4 / 3, 4)
    assert bool(mag_b["markers_exact"]) is False
    mag_c = stats["MAG_C"]
    assert mag_c["present_markers"] == 0 and mag_c["marker_set"] == "B"
    assert mag_c["n_genes"] == 3
    # u1's genes are unknown.
    assert stats["__unbinned__"]["n_genes"] == -1


def test_a_map_without_markers_has_its_length_stats(tmp_path: Path):
    path = _map(tmp_path / "plain.metacool")
    mc = MetaCooler(path)
    assert mc.markers is None
    stats = mc.genome_stats()
    assert list(stats.columns) == ["genome", *LENGTH_COLUMNS]
    assert stats.set_index("genome").loc["MAG_A", "n50"] == 3000


def test_the_cluster_stats(marked: Path):
    mc = MetaCooler(marked)
    stats = mc.cluster_stats()
    assert stats[["round", "cluster"]].values.tolist() == [
        ["bins", "bin_1"],
        ["bins", "bin_2"],
        ["mge", "MGE_2"],
        ["mge", "MGE_1"],
    ]
    by_name = stats.set_index("cluster")
    genomes = mc.genome_stats().set_index("genome")
    # bin_1 is MAG_A's contigs, bin_2 MAG_B's.
    for cluster, genome in (("bin_1", "MAG_A"), ("bin_2", "MAG_B")):
        for column in (*LENGTH_COLUMNS, *MARKER_COLUMNS):
            assert by_name.loc[cluster, column] == genomes.loc[genome, column]
    mge = mc.cluster_stats("mge")
    assert mge["cluster"].tolist() == ["MGE_2", "MGE_1"]
    assert mge.index.tolist() == [2, 3]
    # MGE_1 holds c1 and u1, u1's b4 present.
    assert mge.set_index("cluster").loc["MGE_1", "present_markers"] == 1
    with pytest.raises(KeyError, match="not a clustering round"):
        mc.cluster_stats("nope")


def test_the_cluster_stats_of_a_map_without_clusters(tmp_path: Path):
    path = tmp_path / "bare.metacool"
    _map(path)
    metacooler.drop_clusters(path)
    stats = MetaCooler(path).cluster_stats()
    assert stats.empty and list(stats.columns) == ["round", "cluster"]


def test_the_stats_of_groups_of_ones_own(marked: Path):
    mc = MetaCooler(marked)
    stats = mc.group_stats(
        {
            "merged": ["a1", "a2", "a3", "b1", "b2", "b3"],
            "half": ["a1", "a1", "a2"],
            "none": [],
        }
    ).set_index("group")
    assert stats.index.tolist() == ["merged", "half", "none"]
    # B: b1, b2, b3 present, 0.875; A: a1, a2 present, a3 seen, 3.
    assert stats.loc["merged", "marker_set"] == "A"
    assert stats.loc["merged", "n_genes"] == 63
    # a1 once: b1, b3 (twice) and b2.
    assert stats.loc["half", "present_markers"] == 3
    assert stats.loc["half", "n_genes"] == 30
    assert bool(stats.loc["half", "markers_exact"]) is False
    assert stats.loc["none", "n50"] == 0
    with pytest.raises(KeyError, match="Not contigs of"):
        mc.group_stats({"x": ["a1", "zz"]})


def test_filters_read_the_statistics(marked: Path, tmp_path: Path):
    """``--filter`` reads the statistics ``dump`` prints, which the map does
    not store: the quality the markers make, and the N50s. A stored column
    of the same name is read instead, as ``dump`` shows it."""
    mc = MetaCooler(marked)
    stats = mc.genome_stats().set_index("genome")
    genome_of = mc.contigs["genome_id"].map(mc.genomes["name"])

    def kept(*filters: str) -> set[str]:
        selected = resolve_contig_selection(MetaCooler(marked), filters=list(filters))
        return {genome_of[i] for i in selected or ()}

    complete = set(stats.index[stats["completeness"] >= 0.75])
    assert complete and complete != set(stats.index)
    assert kept("genomes.completeness >= 0.75") == complete
    assert kept("genomes.n50 >= 3000") == set(stats.index[stats["n50"] >= 3000])
    result = CliRunner().invoke(
        cli,
        [
            "dump",
            "-t",
            "genomes",
            "--filter",
            "genomes.completeness >= 0.75",
            str(marked),
        ],
    )
    assert result.exit_code == 0, result.output
    rows = [line for line in result.output.splitlines() if "\t" in line]
    assert {row.split("\t")[0] for row in rows} == complete
    # A stored column of the name is read, not the statistic.
    table = tmp_path / "genomes.tsv"
    table.write_text("genome_name\tcompleteness\nMAG_A\t0\nMAG_B\t1\n")
    annotate(marked, genomes_table=table, inplace=True)
    assert kept("genomes.completeness >= 1") == {"MAG_B"}
    # Without markers, there is no quality to read.
    drop_markers(marked)
    with pytest.raises(FilterError, match="has no column 'redundancy'"):
        resolve_contig_selection(MetaCooler(marked), filters=["genomes.redundancy < 2"])


@pytest.mark.parametrize(
    ("sets", "hits", "genes", "message"),
    [
        (SETS.drop(columns="marker"), HITS, None, "lacks the column"),
        (SETS.assign(weight=0.0), HITS, None, "greater than 0"),
        (SETS.assign(weight="x"), HITS, None, "greater than 0"),
        (pd.concat([SETS, SETS.head(1)]), HITS, None, "listed twice in the set"),
        (SETS.head(0), HITS.head(0), None, "lists no marker"),
        (SETS.assign(set=[""] * 7), HITS, None, "needs a name on every row"),
        (SETS, HITS.assign(contig="zz"), None, "not contigs of the map"),
        (SETS, HITS.assign(marker="b9"), None, "a marker of no set given"),
        (SETS, pd.concat([HITS, HITS.head(1)]), None, "listed twice on the contig"),
        (SETS, HITS.assign(count=1.5), None, "whole number, 0 or more"),
        (SETS, HITS.assign(count=-1), None, "whole number, 0 or more"),
        (SETS, HITS.drop(columns="set"), None, "lacks the column"),
        (SETS, HITS, GENES.assign(contig="zz"), "not a contig of the map"),
        (SETS, HITS, pd.concat([GENES, GENES.head(1)]), "listed twice"),
        (SETS, HITS, GENES.assign(n_genes=-2), "-1 or more"),
        (SETS, HITS, GENES.drop(columns="contig"), "lacks the column"),
    ],
)
def test_tables_that_are_not_markers_are_refused(
    marked: Path, sets, hits, genes, message: str
):
    with pytest.raises(ValueError, match=message):
        write_markers(marked, sets, hits, genes=genes)
    # The map is as it was.
    assert _hits(marked) == sorted(HITS.itertuples(index=False, name=None))


def test_defaults_and_options_of_a_write(marked: Path):
    with pytest.raises(ValueError, match="formula must be one of"):
        write_markers(marked, SETS, HITS, formula="checkm")
    with pytest.raises(ValueError, match="parameters must be JSON"):
        write_markers(marked, SETS, HITS, parameters={"x": float("nan")})
    # Without weights, counts or genes: 1, 1 and unknown.
    write_markers(
        marked,
        SETS.drop(columns="weight"),
        HITS.drop(columns="count").head(3),
        commands=["tool --run"],
    )
    markers = MetaCooler(marked).markers
    assert markers is not None
    assert set(markers.sets["weight"]) == {1.0}
    assert markers.hits["count"].tolist() == [1, 1, 1]
    assert set(markers.contigs["n_genes"]) == {-1}
    assert MetaCooler(marked).metadata["commands"][-1] == "tool --run"
    validate(marked, full=True)


def test_a_write_refuses_a_source_that_changed(marked: Path):
    source = MetaCooler(marked)
    write_markers(marked, SETS, HITS)
    with pytest.raises(MapChangedError):
        write_markers(marked, SETS, HITS, source=source)


def test_drop_markers(marked: Path, tmp_path: Path):
    assert drop_markers(marked) is True
    assert MetaCooler(marked).markers is None
    assert drop_markers(marked) is False
    validate(marked, full=True)
    cool = tmp_path / "plain.cool"
    with h5py.File(marked, "r") as src, h5py.File(cool, "w") as dst:
        for key in ("bins", "pixels", "indexes", "chroms"):
            src.copy(src[key], dst, name=key)
        for key, value in src.attrs.items():
            if not key.startswith("metacooler"):
                dst.attrs[key] = value
    with pytest.raises((ValueError, KeyError, MetaCoolerFormatError)):
        drop_markers(cool)


# ---------------------------------------------------------------------------
# The format, checked
# ---------------------------------------------------------------------------
def _edit(path: Path, change) -> None:
    with h5py.File(path, "r+") as f:
        change(f["markers"])


def _replace(node: h5py.Group, name: str, values) -> None:
    attrs = dict(node[name].attrs)
    del node[name]
    node.create_dataset(name, data=values)
    for key, value in attrs.items():
        node[name].attrs[key] = value


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda g: g.attrs.__delitem__("sets"), "has no 'sets' attribute"),
        (lambda g: g.attrs.__setitem__("sets", "[x"), "is not JSON"),
        (lambda g: g.attrs.__setitem__("sets", "[]"), "one or more objects"),
        (
            lambda g: g.attrs.__setitem__(
                "sets", json.dumps([{"name": "B", "formula": "other"}] * 2)
            ),
            "one or more objects",
        ),
        (
            lambda g: g.attrs.__setitem__(
                "sets",
                json.dumps([{"name": "B", "formula": "micomplete"}] * 2),
            ),
            "names a set twice",
        ),
        (lambda g: g.attrs.__delitem__("digests"), "has no 'digests' attribute"),
        (
            lambda g: g.attrs.__setitem__("digests", json.dumps({"genomes": "x"})),
            "must hold a non-empty text for contigs",
        ),
        (lambda g: g.create_group("extra"), "is none of the members"),
        (lambda g: g.__delitem__("hits"), "Missing group: /markers/hits"),
        (lambda g: g["hits"].create_dataset("x", data=[0]), "none of its own"),
        (lambda g: g["table"].__delitem__("weight"), "Missing column"),
    ],
)
def test_a_group_of_another_structure_is_refused(marked: Path, change, message: str):
    _edit(marked, change)
    with pytest.raises(MetaCoolerFormatError, match=message):
        validate(marked, full=False)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda g: _replace(g["table"], "set", [0, 0, 0, 0, 1, 1, 5]), "out of range"),
        (lambda g: _replace(g["table"], "set", [1, 1, 1, 1, 0, 0, 0]), "not sorted"),
        (lambda g: _replace(g["table"], "set", [0] * 7), "has no marker"),
        (lambda g: _replace(g["table"], "name", [b"b1"] * 7), "names a marker twice"),
        (lambda g: _replace(g["table"], "name", [b""] * 7), "empty name"),
        (lambda g: _replace(g["table"], "name", np.arange(7)), "must hold text"),
        (lambda g: _replace(g["table"], "weight", [-1.0] * 7), "greater than 0"),
        (lambda g: _replace(g["table"], "weight", [1] * 7), "must hold floats"),
        (lambda g: _replace(g["table"], "set", [0.5] * 7), "must hold integers"),
        (lambda g: _replace(g["hits"], "contig_id", [99] * 9), "contig_id values"),
        (lambda g: _replace(g["hits"], "marker_id", [99] * 9), "marker_id values"),
        (lambda g: _replace(g["hits"], "count", [-1] * 9), "0 or more"),
        (lambda g: _replace(g["hits"], "marker_id", [0] * 9), "not sorted"),
        (lambda g: _replace(g["contigs"], "called_in", [-2] * 8), "-1 \\(unknown\\)"),
    ],
)
def test_a_group_that_breaks_the_format_is_refused(marked: Path, change, message: str):
    _edit(marked, change)
    validate(marked, full=False)
    with pytest.raises(MetaCoolerFormatError, match=message):
        validate(marked, full=True)


def test_an_index_that_development_versions_wrote_is_ignored(marked: Path):
    """Development versions of the format wrote ``indexes/contig_offset``, the
    hits of each contig, which nothing read: a map that holds it is read and
    checked as any other, whatever it holds, and a write of the markers
    leaves it out."""
    with h5py.File(marked, "r+") as f:
        f["markers"].create_group("indexes").create_dataset("contig_offset", data=[0])
    validate(marked, full=True)
    assert _stats(marked)["MAG_A"]["completeness"] == 0.75
    tree = CliRunner().invoke(cli, ["tree", str(marked)]).output
    assert "called_in" in tree.split("markers/")[1]
    assert "indexes/" not in tree.split("markers/")[1]
    write_markers(marked, SETS, HITS, genes=GENES, parameters=TOOL)
    with h5py.File(marked, "r") as f:
        assert set(f["markers"]) == {"table", "hits", "contigs"}


def test_a_writer_names_drop_markers_for_broken_markers(marked: Path):
    _edit(marked, lambda g: _replace(g["hits"], "count", [-1] * 9))
    with pytest.raises(MetaCoolerFormatError, match="drop_markers"):
        write_markers(marked, SETS, HITS)
    assert drop_markers(marked) is True
    write_markers(marked, SETS, HITS)
    validate(marked, full=True)


def test_a_failure_leaves_the_map_as_it_was(
    marked: Path, monkeypatch: pytest.MonkeyPatch
):
    def refuse(*_args, **_kwargs):
        raise MetaCoolerFormatError("refused")

    # A scratch group a crash left behind is not in the way.
    with h5py.File(marked, "r+") as f:
        f.create_group(".markers-scratch")
    monkeypatch.setattr(io_markers, "_check_markers", refuse)
    with pytest.raises(MetaCoolerFormatError, match="refused"):
        write_markers(marked, SETS, HITS.head(2))
    monkeypatch.undo()
    with h5py.File(marked, "r") as f:
        assert ".markers-scratch" in f  # the map was not written
    assert _hits(marked) == sorted(HITS.itertuples(index=False, name=None))
    write_markers(marked, SETS, HITS.head(2))
    with h5py.File(marked, "r") as f:
        assert ".markers-scratch" not in f
    assert len(_hits(marked)) == 2


def test_a_map_broken_elsewhere_without_markers_gets_no_hint(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    with h5py.File(path, "r+") as f:
        f.attrs["nbins"] = 1
    with pytest.raises(MetaCoolerFormatError) as error:
        write_markers(path, SETS, HITS)
    assert "drop_markers" not in str(error.value)


def test_a_map_without_its_tables_gets_no_markers_hint(marked: Path):
    with h5py.File(marked, "r+") as f:
        del f["contigs"]
    with pytest.raises(MetaCoolerFormatError) as error:
        write_markers(marked, SETS, HITS)
    assert "drop_markers" not in str(error.value)


def test_a_markers_dataset_gets_the_hint(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    with h5py.File(path, "r+") as f:
        f.create_dataset("markers", data=[1])
    with pytest.raises(MetaCoolerFormatError, match=r"drop_markers\(.*removes it"):
        write_markers(path, SETS, HITS)
    assert drop_markers(path) is True
    write_markers(path, SETS, HITS)
    validate(path, full=True)


def test_a_map_broken_elsewhere_gets_no_hint(marked: Path):
    with h5py.File(marked, "r+") as f:
        f["genomes/length"][0] += 1
    with pytest.raises(MetaCoolerFormatError) as error:
        write_markers(marked, SETS, HITS)
    assert "drop_markers" not in str(error.value)


def _unmatch(path: Path) -> None:
    """Record another digest of the contigs, as if another tool had renamed
    them."""
    _edit(
        path,
        lambda g: g.attrs.__setitem__("digests", json.dumps({"contigs": "0" * 64})),
    )


def test_markers_of_other_contigs_are_not_shown(
    marked: Path, caplog: pytest.LogCaptureFixture
):
    _unmatch(marked)
    validate(marked, full=True)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        mc = MetaCooler(marked)
        assert mc.markers is None
        assert list(mc.genome_stats().columns) == ["genome", *LENGTH_COLUMNS]
    assert "/markers (the contigs changed)" in caplog.text
    assert mc.unmatched_groups == {"markers": ["contigs"]}
    rows = {result.name: result for result in check(marked)}
    assert not rows["group ids"].ok
    assert "/markers" in rows["group ids"].detail


def test_markers_of_another_number_of_contigs_are_not_refused(marked: Path):
    """A group whose contigs table is not the map's size no longer matches the
    map: its digest says so, and it is not shown rather than refused."""
    with h5py.File(marked, "r+") as f:
        node = f["markers"]
        for name in ("n_genes", "called_in"):
            _replace(node["contigs"], name, [-1] * 3)
        node.attrs["digests"] = json.dumps({"contigs": "f" * 64})
    validate(marked, full=True)
    assert MetaCooler(marked).markers is None


def test_unmatched_markers_are_dropped_by_a_carrier(
    marked: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    _unmatch(marked)
    out = tmp_path / "coarse.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(marked, out, 1_000)
    with h5py.File(out, "r") as f:
        assert "markers" not in f
    assert "Dropped /markers" in caplog.text
    assert "(metator markers)" in caplog.text


# ---------------------------------------------------------------------------
# The writers keep the markers with the contigs
# ---------------------------------------------------------------------------
def test_a_reassignment_keeps_them_and_the_stats_follow(marked: Path):
    before = _hits(marked)
    reassign(marked, {**ASSIGNMENT, "a3": "MAG_B"}, inplace=True, layout="keep")
    assert _hits(marked) == before
    stats = _stats(marked)
    # MAG_A lost a3: b2 once, from a2.
    assert stats["MAG_A"]["redundancy"] == round(4 / 3, 4)
    assert bool(stats["MAG_A"]["markers_exact"]) is False
    assert stats["MAG_A"]["n_genes"] == 30
    validate(marked, full=True)


def test_a_regrouping_renumbers_them(marked: Path, tmp_path: Path):
    before = _hits(marked)
    stats = _stats(marked)
    out = tmp_path / "alpha.metacool"
    reassign(marked, ASSIGNMENT, out, layout="genome-then-alpha")
    names = MetaCooler(out).contigs["name"].tolist()
    assert names != MetaCooler(marked).contigs["name"].tolist()
    assert _hits(out) == before
    assert _stats(out) == stats
    markers = MetaCooler(out).markers
    assert markers is not None
    genes = markers.contigs.set_index("contig")
    assert genes.loc["a2", "n_genes"] == 20
    validate(out, full=True)


def test_a_regrouping_names_what_it_would_not_carry(marked: Path):
    with h5py.File(marked, "r+") as f:
        f["markers"].attrs["note"] = "mine"
    lost = _not_carried_by_regroup(MetaCooler(marked))
    assert "the attribute 'note' of /markers" in lost


def test_carry_markers_drops_those_of_other_contigs(
    marked: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    out = tmp_path / "alpha.metacool"
    reassign(marked, ASSIGNMENT, out, layout="genome-then-alpha")
    with h5py.File(out, "r+") as f:
        del f["markers"]
    with h5py.File(marked, "r") as src, h5py.File(out, "r+") as dst:
        with caplog.at_level(logging.WARNING, logger="metacooler"):
            # The contigs, moved, without a map of where they went.
            assert carry_markers(src, dst) is False
            # A map that is not one contig to one row.
            assert carry_markers(src, dst, contig_map=np.zeros(8, int)) is False
            assert carry_markers(src, dst, contig_map=np.arange(3)) is False
        assert "markers" not in dst
    assert "does not have the contigs they were found on" in caplog.text
    with h5py.File(out, "r") as f:
        assert carry_markers(f, f) is False


def test_an_annotation_keeps_them(marked: Path, tmp_path: Path):
    table = tmp_path / "depth.tsv"
    table.write_text("contig\tdepth\n" + "".join(f"{c}\t1.5\n" for c in LENGTHS))
    annotate(marked, contigs_table=table, inplace=True)
    assert _hits(marked) == sorted(HITS.itertuples(index=False, name=None))
    validate(marked, full=True)


def test_a_rebinning_by_contig_keeps_them(marked: Path, tmp_path: Path):
    out = tmp_path / "coarse.metacool"
    binnify(marked, out, 1_000)
    assert _hits(out) == _hits(marked)
    validate(out, full=True)


def test_a_rebinning_by_genome_drops_them(
    marked: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    out = tmp_path / "by-genome.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(marked, out, 1_000, level="genome")
    assert MetaCooler(out).markers is None
    assert "marker genes of the contigs of" in caplog.text
    assert "binned by genome, it has none of its contigs" in caplog.text
    validate(out, full=True)


def test_every_level_of_a_zoomified_map_keeps_them(marked: Path, tmp_path: Path):
    out = tmp_path / "multi.mmetacool"
    zoomify(marked, out, resolutions="500,1000")
    for level in ("500", "1000"):
        uri = f"{out}::entries/{level}"
        assert _hits(uri) == _hits(marked)
        validate(uri, full=True)


def test_a_merge_keeps_the_first_inputs(marked: Path, caplog: pytest.LogCaptureFixture):
    replica = marked.with_name("replica.metacool")
    shutil.copy(marked, replica)
    out = marked.with_name("merged.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([marked, replica], out)
    assert _hits(out) == _hits(marked)
    assert "other marker genes" not in caplog.text
    write_markers(replica, SETS, HITS.head(2))
    with h5py.File(marked, "r") as a, h5py.File(replica, "r") as b:
        assert markers_digest(a) != markers_digest(b)
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([marked, replica], out)
    assert "has other marker genes than" in caplog.text
    assert _hits(out) == _hits(marked)
    validate(out, full=True)
    with h5py.File(_map(marked.with_name("plain.metacool")), "r") as f:
        assert markers_digest(f) == ""


# ---------------------------------------------------------------------------
# dump and the command line
# ---------------------------------------------------------------------------
def _dump(path: Path, *args: str) -> pd.DataFrame:
    import io

    result = CliRunner().invoke(cli, ["dump", str(path), *args, "-H"])
    assert result.exit_code == 0, result.output
    return pd.read_csv(io.StringIO(result.output), sep="\t")


def test_dump_prints_the_markers_and_the_stats(marked: Path):
    markers = _dump(marked, "-t", "markers")
    assert list(markers.columns) == list(HIT_COLUMNS)
    assert len(markers) == len(HITS)
    assert set(_dump(marked, "-t", "markers", "--contigs", "b2")["marker"]) == {"a2"}
    genomes = _dump(marked, "-t", "genomes").set_index("genome")
    assert list(genomes.columns[-len(MARKER_COLUMNS) :]) == list(MARKER_COLUMNS)
    assert genomes.loc["MAG_A", "completeness"] == 0.75
    clusters = _dump(marked, "-t", "clusters").set_index("cluster")
    assert clusters.loc["bin_2", "marker_set"] == "A"
    selected = _dump(marked, "-t", "clusters", "--contigs", "c1")
    assert selected["cluster"].tolist() == ["MGE_1"]
    assert selected["present_markers"].tolist() == [1]


def test_a_stored_column_of_a_stats_name_is_shown(
    marked: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    table = tmp_path / "checkm.tsv"
    table.write_text("genome\tcompleteness\nMAG_A\t0.99\n")
    annotate(marked, genomes_table=table, inplace=True)
    from metacooler.io.dump import dump_table

    out = tmp_path / "genomes.tsv"
    with caplog.at_level(logging.INFO, logger="metacooler"):
        dump_table(marked, "genomes", header=True, out=out)
    genomes = pd.read_csv(out, sep="\t").set_index("genome")
    assert genomes.loc["MAG_A", "completeness"] == 0.99
    assert list(genomes.columns).count("completeness") == 1
    assert "the stored ones are shown" in caplog.text


def test_a_dump_read_back_drops_the_stats(marked: Path, tmp_path: Path):
    genomes = _dump(marked, "-t", "genomes")
    kept = drop_dump_columns(genomes, "genomes", kind="Genomes table", path="x")
    assert not set(kept.columns) & {*LENGTH_COLUMNS, *MARKER_COLUMNS}
    assert "genome" in kept.columns


def test_dump_all_writes_the_markers(marked: Path, tmp_path: Path):
    prefix = tmp_path / "all"
    result = CliRunner().invoke(
        cli, ["dump", str(marked), "-t", "all", "--prefix", str(prefix)]
    )
    assert result.exit_code == 0, result.output
    assert Path(f"{prefix}.markers.tsv").read_text().count("\n") == len(HITS)


def test_dump_of_a_map_without_markers(tmp_path: Path):
    path = _map(tmp_path / "plain.metacool")
    assert _dump(path, "-t", "markers").empty
    prefix = tmp_path / "all"
    result = CliRunner().invoke(
        cli, ["dump", str(path), "-t", "all", "--prefix", str(prefix)]
    )
    assert result.exit_code == 0, result.output
    assert not Path(f"{prefix}.markers.tsv").exists()


def test_markers_add_and_drop(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    sets, hits, genes = (tmp_path / f"{name}.tsv" for name in ("s", "h", "g"))
    SETS.to_csv(sets, sep="\t", index=False)
    HITS.to_csv(hits, sep="\t", index=False)
    GENES.to_csv(genes, sep="\t", index=False)
    runner = CliRunner()
    result = runner.invoke(
        cli,
        [
            "markers",
            "add",
            str(path),
            "--sets",
            str(sets),
            "--hits",
            str(hits),
            "--genes",
            str(genes),
            "--tool",
            "hmmsearch",
        ],
    )
    assert result.exit_code == 0, result.output
    mc = MetaCooler(path)
    assert mc.markers is not None and mc.markers.parameters == {"tool": "hmmsearch"}
    assert _stats(path)["MAG_A"]["completeness"] == 0.75
    assert "markers add" in mc.metadata["commands"][-1]
    result = runner.invoke(cli, ["markers", "drop", str(path)])
    assert result.exit_code == 0, result.output
    assert MetaCooler(path).markers is None
    result = runner.invoke(cli, ["markers", "drop", str(path)])
    assert result.exit_code == 0
    assert "holds no marker genes" in result.output


def test_markers_list(marked: Path):
    """One row per set, in the order a tie keeps them: its markers, the
    contigs they were found on, and the genomes whose quality it gives -- of
    those with a marker present, MAG_C none and __unbinned__ none; and the
    tool that found them."""
    runner = CliRunner()
    result = runner.invoke(
        cli, ["markers", "list", str(marked)], env={"COLUMNS": "200"}
    )
    assert result.exit_code == 0, result.output
    output = flat(result.output)
    for row in (
        "Marker sets: map.metacool",
        "Set ┃ Formula ┃ Markers ┃ Contigs ┃ Genomes ┃ Tool",
        "B micomplete 4 4 1 metator markers 2.0",
        "A micomplete 3 3 1 metator markers 2.0",
    ):
        assert row in output, output
    result = runner.invoke(cli, ["markers", "list", str(marked), "--json"])
    assert result.exit_code == 0, result.output
    listed = json.loads(result.output)
    assert listed == describe_marker_sets(marked)
    assert [entry["n_genomes"] for entry in listed] == [1, 1]
    assert listed[0]["parameters"] == TOOL
    assert runner.invoke(cli, ["markers", "drop", str(marked)]).exit_code == 0
    result = runner.invoke(cli, ["markers", "list", str(marked)])
    assert result.exit_code == 0, result.output
    assert "No marker genes in" in flat(result.output)
    assert "'metacooler markers add'" in flat(result.output)
    result = runner.invoke(cli, ["markers", "list", str(marked), "--json"])
    assert json.loads(result.output) == []


def test_tree_shows_them(marked: Path):
    result = CliRunner().invoke(cli, ["tree", str(marked)])
    assert result.exit_code == 0, result.output
    markers = result.output.split("markers/")[1]
    assert "called_in" in markers and "contig_offset" not in markers


def test_read_marker_tables(tmp_path: Path):
    sets, hits = tmp_path / "s.tsv", tmp_path / "h.tsv"
    SETS.to_csv(sets, sep="\t", index=False)
    HITS.to_csv(hits, sep="\t", index=False)
    read_sets, read_hits, genes = read_marker_tables(sets, hits)
    assert genes is None
    assert read_sets["marker"].tolist() == SETS["marker"].tolist()
    assert read_hits["count"].tolist() == [str(c) for c in HITS["count"]]
