"""Aggregates: per-genome and per-cluster values computed on read from the
columns of /contigs a tool declares (docs/format.md#aggregates)."""

from __future__ import annotations

import logging
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pytest
from _cli_output import flat
from click.testing import CliRunner
from test_links import ASSIGNMENT, LENGTHS, _map

from metacooler.api import MetaCooler
from metacooler.cli.main import cli
from metacooler.io.annotate import annotate
from metacooler.io.dump import computed_columns, dump_table
from metacooler.io.reassign import reassign
from metacooler.ops.binnify import binnify
from metacooler.schema import MetaCoolerFormatError, check_aggregates, validate
from metacooler.stats import aggregate_stats

#: A GC content and a depth for each contig; u1's depth is unknown.
GC = {
    "a1": 0.4,
    "a2": 0.5,
    "a3": 0.6,
    "b1": 0.3,
    "b2": 0.3,
    "b3": 0.3,
    "c1": 0.7,
    "u1": 0.5,
}
DEPTH = {
    "a1": 10.0,
    "a2": 20.0,
    "a3": 30.0,
    "b1": 5.0,
    "b2": 5.0,
    "b3": 5.0,
    "c1": 100.0,
    "u1": np.nan,
}


def _cell(value: float) -> str:
    """A value as a table writes it: an empty cell for a missing one."""
    return "" if np.isnan(value) else str(value)


@pytest.fixture(scope="module")
def built(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A map whose contigs have a GC content, a depth and a count of sites,
    built once: tests copy it."""
    path = _map(tmp_path_factory.mktemp("aggregates") / "map.metacool")
    table = path.with_name("contigs.tsv")
    table.write_text(
        "contig_name\tgc\tdepth\tsites\tnote\n"
        + "".join(
            f"{c}\t{GC[c]}\t{_cell(DEPTH[c])}\t{k + 1}\tx\n"
            for k, c in enumerate(LENGTHS)
        )
    )
    annotate(path, contigs_table=table, inplace=True)
    return path


@pytest.fixture
def mapped(built: Path, tmp_path: Path) -> Path:
    import shutil

    path = tmp_path / "map.metacool"
    shutil.copy(built, path)
    return path


def _expected_mean(values: dict[str, float], contigs: list[str]) -> float:
    known = [c for c in contigs if not np.isnan(values[c])]
    return sum(LENGTHS[c] * values[c] for c in known) / sum(LENGTHS[c] for c in known)


def _of(genome: str) -> list[str]:
    return [c for c, g in ASSIGNMENT.items() if g == genome]


# ---------------------------------------------------------------------------
# The statistics
# ---------------------------------------------------------------------------


def test_aggregate_stats():
    """Two groups and an empty one, of three contigs; the second contig's
    value unknown."""
    lengths = np.array([100, 300, 600])
    values = {"x": np.array([1.0, np.nan, 3.0])}
    out = aggregate_stats(
        np.array([0, 0, 1, 1]),
        np.array([0, 1, 1, 2]),
        3,
        lengths,
        {**values, "y": values["x"]},
        {"x": ["mean", "share"], "y": ["sum", "share"]},
    )
    assert list(out.columns) == ["x", "x_share", "y", "y_share"]
    # The mean, weighted by the lengths of the contigs with a value.
    assert out["x"].tolist()[:2] == [1.0, 3.0]
    whole = 100 * 1.0 + 600 * 3.0
    assert out["x_share"].tolist()[:2] == pytest.approx(
        [100 * 100 / whole, 100 * 1800 / whole]
    )
    assert out["y"].tolist()[:2] == [1.0, 3.0]
    assert out["y_share"].tolist()[:2] == pytest.approx([25.0, 75.0])
    # A group without a value has none.
    assert out.iloc[2].isna().all()


def test_a_share_of_no_total_is_none():
    out = aggregate_stats(
        np.array([0]),
        np.array([0]),
        1,
        np.array([10]),
        {"x": np.array([0.0])},
        {"x": ["sum", "share"]},
    )
    assert out["x"].tolist() == [0.0]
    assert np.isnan(out["x_share"].iloc[0])


@pytest.mark.parametrize(
    ("aggregates", "message"),
    [
        ({"gc": ["median"]}, "'median' is no aggregate"),
        ({"gc": ["mean", "sum"]}, "its mean or its sum, one of the two"),
        ({"gc": ["share"]}, "its mean or its sum, one of the two"),
        ({"length": ["sum"]}, "metacooler's own"),
        ({"n50": ["mean"]}, "would compute 'n50'"),
        ({"x": ["mean", "share"], "x_share": ["mean"]}, "would compute 'x_share'"),
    ],
)
def test_what_is_no_aggregate(aggregates: dict, message: str):
    with pytest.raises(ValueError, match=message):
        check_aggregates(aggregates)


def test_aggregates_in_their_order():
    assert check_aggregates({"depth": ["share", "mean"]}) == {
        "depth": ["mean", "share"]
    }


# ---------------------------------------------------------------------------
# Declared, and computed on read
# ---------------------------------------------------------------------------


def test_the_aggregates_of_the_genomes_and_the_clusters(mapped: Path):
    annotate(
        mapped,
        inplace=True,
        aggregates={
            "gc": ["mean"],
            "contigs.depth": ["mean", "share"],
            "sites": ["sum"],
        },
    )
    mc = MetaCooler(mapped)
    assert mc.aggregates == {
        "gc": ["mean"],
        "depth": ["mean", "share"],
        "sites": ["sum"],
    }
    stats = mc.genome_stats().set_index("genome")
    assert list(stats.columns[-4:]) == ["gc", "depth", "depth_share", "sites"]
    for genome in ("MAG_A", "MAG_B", "MAG_C"):
        assert stats.loc[genome, "gc"] == pytest.approx(_expected_mean(GC, _of(genome)))
        assert stats.loc[genome, "depth"] == pytest.approx(
            _expected_mean(DEPTH, _of(genome))
        )
    known = [c for c in LENGTHS if not np.isnan(DEPTH[c])]
    whole = sum(LENGTHS[c] * DEPTH[c] for c in known)
    mass_a = sum(LENGTHS[c] * DEPTH[c] for c in _of("MAG_A"))
    assert stats.loc["MAG_A", "depth_share"] == pytest.approx(100 * mass_a / whole)
    # __unbinned__ holds u1 alone, whose depth is unknown.
    assert np.isnan(stats.loc["__unbinned__", "depth"])
    assert stats.loc["MAG_C", "sites"] == list(LENGTHS).index("c1") + 1
    clusters = mc.cluster_stats("bins").set_index("cluster")
    assert clusters.loc["bin_1", "gc"] == pytest.approx(stats.loc["MAG_A", "gc"])
    groups = mc.group_stats({"a": ["a1", "c1"]}).set_index("group")
    assert groups.loc["a", "gc"] == pytest.approx(_expected_mean(GC, ["a1", "c1"]))
    validate(mapped, full=True)


def test_dump_filters_and_tree_read_them(mapped: Path, tmp_path: Path):
    annotate(mapped, inplace=True, aggregates={"gc": ["mean"]})
    out = tmp_path / "genomes.tsv"
    dump_table(
        str(mapped), "genomes", out=out, header=True, filters=["genomes.gc > 0.45"]
    )
    dumped = pd.read_csv(out, sep="\t")
    assert dumped["genome"].tolist() == ["__unbinned__", "MAG_A", "MAG_C"]
    assert "gc" in dumped.columns
    assert computed_columns(MetaCooler(mapped))["genomes"][-1] == "gc"


def test_a_stored_column_of_the_name_is_shown_instead(
    mapped: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    table = tmp_path / "genomes.tsv"
    table.write_text("genome_name\tgc\nMAG_A\t0.99\n")
    annotate(mapped, inplace=True, genomes_table=table, aggregates={"gc": ["mean"]})
    out = tmp_path / "genomes.tsv"
    with caplog.at_level(logging.INFO, logger="metacooler"):
        dump_table(str(mapped), "genomes", out=out, header=True, force=True)
    dumped = pd.read_csv(out, sep="\t").set_index("genome")
    assert dumped.loc["MAG_A", "gc"] == 0.99
    assert "the stored ones are shown" in caplog.text


def test_declared_with_the_column_and_removed(mapped: Path, tmp_path: Path):
    table = tmp_path / "cov.tsv"
    table.write_text(
        "contig_name\tcov\n" + "".join(f"{c}\t{k}\n" for k, c in enumerate(LENGTHS))
    )
    annotate(mapped, inplace=True, contigs_table=table, aggregates={"cov": ["sum"]})
    assert MetaCooler(mapped).aggregates == {"cov": ["sum"]}
    # New values keep it.
    table.write_text(
        "contig_name\tcov\n" + "".join(f"{c}\t{2 * k}\n" for k, c in enumerate(LENGTHS))
    )
    annotate(mapped, inplace=True, contigs_table=table, replace=True)
    assert MetaCooler(mapped).aggregates == {"cov": ["sum"]}
    annotate(mapped, inplace=True, aggregates={"cov": []})
    assert MetaCooler(mapped).aggregates == {}
    annotate(mapped, inplace=True, aggregates={"cov": ["sum"]})
    annotate(mapped, inplace=True, drop=["contigs.cov"])
    assert MetaCooler(mapped).aggregates == {}
    assert MetaCooler(mapped).metadata["annotate"][-3]["aggregates"] == {
        "contigs.cov": []
    }


def test_one_kind_given_alone(mapped: Path):
    annotate(mapped, inplace=True, aggregates={"sites": "sum"})
    assert MetaCooler(mapped).aggregates == {"sites": ["sum"]}


def test_mark_aggregates_leaves_out_what_is_no_column(mapped: Path):
    from metacooler.io.columns import mark_aggregates

    with h5py.File(mapped, "r+") as f:
        mark_aggregates(f["contigs"], {"nope": ["mean"], "gc": ["mean"]})
    assert MetaCooler(mapped).aggregates == {"gc": ["mean"]}


@pytest.mark.parametrize(
    ("aggregates", "message"),
    [
        ({"nope": ["mean"]}, "no such column of /contigs"),
        ({"note": ["mean"]}, "does not hold numbers"),
        ({"genomes.gc": ["mean"]}, "is a /genomes column"),
        ({"gc": ["mean"], "gc_share": ["mean"], "depth": ["mean"]}, None),
    ],
)
def test_what_annotate_refuses(mapped: Path, aggregates: dict, message: str | None):
    if message is None:
        # gc_share is no column: refused as one.
        message = "no such column of /contigs"
    with pytest.raises(ValueError, match=message):
        annotate(mapped, inplace=True, aggregates=aggregates)


def test_a_clash_with_the_maps_aggregates(mapped: Path, tmp_path: Path):
    table = tmp_path / "share.tsv"
    table.write_text(
        "contig_name\tdepth_share\n" + "".join(f"{c}\t1\n" for c in LENGTHS)
    )
    annotate(
        mapped, inplace=True, contigs_table=table, aggregates={"depth_share": ["mean"]}
    )
    with pytest.raises(ValueError, match="would compute 'depth_share'"):
        annotate(mapped, inplace=True, aggregates={"depth": ["mean", "share"]})


# ---------------------------------------------------------------------------
# The writers keep them; validate checks them
# ---------------------------------------------------------------------------


def test_the_writers_keep_them(
    mapped: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    annotate(
        mapped, inplace=True, aggregates={"gc": ["mean"], "depth": ["mean", "share"]}
    )
    # A re-grouping declares them again: it does not say it leaves them out,
    # and does it in place.
    from metacooler.io.reassign import _not_carried_by_regroup

    assert _not_carried_by_regroup(MetaCooler(mapped)) == []
    in_place = tmp_path / "in_place.metacool"
    import shutil

    shutil.copy(mapped, in_place)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(in_place, {"a3": "MAG_B"}, inplace=True, layout="genome-then-alpha")
    assert "without what it holds besides" not in caplog.text
    assert MetaCooler(in_place).aggregates == {
        "gc": ["mean"],
        "depth": ["mean", "share"],
    }
    relabelled = tmp_path / "relabelled.metacool"
    reassign(mapped, {"a3": "MAG_B"}, relabelled, layout="keep")
    regrouped = tmp_path / "regrouped.metacool"
    reassign(mapped, {"a3": "MAG_B"}, regrouped, layout="genome-then-alpha")
    coarse = tmp_path / "coarse.metacool"
    binnify(mapped, coarse, 1_000)
    for path in (relabelled, regrouped, coarse):
        mc = MetaCooler(path)
        assert mc.aggregates == {"gc": ["mean"], "depth": ["mean", "share"]}, path
        validate(path, full=True)
    stats = MetaCooler(regrouped).genome_stats().set_index("genome")
    assert stats.loc["MAG_B", "gc"] == pytest.approx(
        _expected_mean(GC, [*_of("MAG_B"), "a3"])
    )


@pytest.mark.parametrize(
    ("column", "value", "message"),
    [
        ("gc", ["median"], "'median' is no aggregate"),
        ("note", ["mean"], "does not hold numbers"),
        ("length", ["sum"], "metacooler's own"),
    ],
)
def test_validate_refuses_what_is_no_aggregate(
    mapped: Path, column: str, value: list, message: str
):
    with h5py.File(mapped, "r+") as f:
        f["contigs"][column].attrs["aggregate"] = np.array(
            value, dtype=h5py.string_dtype()
        )
    with pytest.raises(MetaCoolerFormatError, match=message):
        validate(mapped)


# ---------------------------------------------------------------------------
# The command line
# ---------------------------------------------------------------------------


def test_annotate_aggregate_from_the_cli(mapped: Path):
    runner = CliRunner()
    result = runner.invoke(
        cli,
        [
            "annotate",
            str(mapped),
            "--inplace",
            "--aggregate",
            "gc=mean",
            "--aggregate",
            "depth=mean,share",
        ],
    )
    assert result.exit_code == 0, result.output
    assert MetaCooler(mapped).aggregates == {"gc": ["mean"], "depth": ["mean", "share"]}
    result = runner.invoke(
        cli, ["annotate", str(mapped), "--inplace", "--aggregate", "gc=none"]
    )
    assert result.exit_code == 0, result.output
    assert MetaCooler(mapped).aggregates == {"depth": ["mean", "share"]}
    for bad in ("gc", "gc=", "=mean"):
        result = runner.invoke(
            cli, ["annotate", str(mapped), "--inplace", "--aggregate", bad]
        )
        assert result.exit_code != 0
        assert "give COLUMN=HOW" in flat(result.output)
