"""CLI tests for metacooler."""

from __future__ import annotations

import json
import shutil
import subprocess
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pytest
import yaml
from _cli_output import flat
from click.testing import CliRunner

from metacooler.cli.main import cli
from metacooler.schema import METACOOLER_FORMAT, METACOOLER_FORMAT_VERSION

DATA = Path(__file__).parent / "data"


@pytest.fixture
def runner():
    return CliRunner()


class TestCreate:
    def test_create_help(self, runner):
        result = runner.invoke(cli, ["create", "--help"])
        assert result.exit_code == 0
        assert "cool" in result.output
        assert "pairs" in result.output

    def test_create(self, tiny_metacooler):
        # tiny_metacooler fixture already runs create via create_metacooler
        assert tiny_metacooler.exists()


class TestDump:
    def test_dump_chroms(self, runner, tiny_metacooler):
        result = runner.invoke(cli, ["dump", "-t", "chroms", str(tiny_metacooler)])
        assert result.exit_code == 0
        lines = result.output.strip().split("\n")
        assert len(lines) == 4  # 4 contigs, no header

    def test_dump_bins(self, runner, tiny_metacooler):
        result = runner.invoke(cli, ["dump", "-t", "bins", str(tiny_metacooler)])
        assert result.exit_code == 0
        lines = result.output.strip().split("\n")
        assert len(lines) == 22  # 22 bins, no header

    def test_dump_pixels(self, runner, tiny_metacooler):
        result = runner.invoke(cli, ["dump", "-t", "pixels", str(tiny_metacooler)])
        assert result.exit_code == 0
        lines = result.output.strip().split("\n")
        assert len(lines) > 0

    def test_dump_genomes(self, runner, tiny_metacooler):
        result = runner.invoke(cli, ["dump", "-t", "genomes", str(tiny_metacooler)])
        assert result.exit_code == 0
        lines = result.output.strip().split("\n")
        assert len(lines) == 3  # 3 genomes, no header
        assert "__unbinned__" in result.output

    def test_dump_contigs(self, runner, tiny_metacooler):
        result = runner.invoke(cli, ["dump", "-t", "contigs", str(tiny_metacooler)])
        assert result.exit_code == 0
        lines = result.output.strip().split("\n")
        assert len(lines) == 4  # 4 contigs, no header

    def test_dump_header(self, runner, tiny_metacooler):
        result = runner.invoke(
            cli, ["dump", "-t", "genomes", "-H", str(tiny_metacooler)]
        )
        assert result.exit_code == 0
        lines = result.output.strip().split("\n")
        assert len(lines) == 4  # 3 genomes + header row

    def test_dump_matches_cooler_for_bins(self, runner, tiny_metacooler):
        mc = runner.invoke(cli, ["dump", "-t", "bins", str(tiny_metacooler)])
        cc = subprocess.run(
            ["cooler", "dump", "-t", "bins", str(tiny_metacooler)],
            capture_output=True,
            text=True,
        )
        assert mc.exit_code == 0
        assert cc.returncode == 0
        assert mc.output == cc.stdout

    def test_dump_matches_cooler_for_pixels(self, runner, tiny_metacooler):
        mc = runner.invoke(cli, ["dump", "-t", "pixels", str(tiny_metacooler)])
        cc = subprocess.run(
            ["cooler", "dump", "-t", "pixels", str(tiny_metacooler)],
            capture_output=True,
            text=True,
        )
        assert mc.exit_code == 0
        assert cc.returncode == 0
        assert mc.output == cc.stdout


class TestInfo:
    def test_info(self, runner, tiny_metacooler):
        result = runner.invoke(cli, ["info", str(tiny_metacooler)])
        assert result.exit_code == 0
        assert METACOOLER_FORMAT in result.output
        data = json.loads(result.output)
        assert data["format"] == METACOOLER_FORMAT
        assert data["format-version"] == METACOOLER_FORMAT_VERSION
        assert data["ngenomes"] == 3
        assert data["ncontigs"] == 4
        assert data["ordering"] == "genome-then-alpha"

    def test_info_table(self, runner, tiny_metacooler):
        result = runner.invoke(cli, ["info", "--table", str(tiny_metacooler)])
        assert result.exit_code == 0
        assert "Genomes" in result.output


class TestTree:
    def test_tree(self, runner, tiny_metacooler):
        result = runner.invoke(cli, ["tree", str(tiny_metacooler)])
        assert result.exit_code == 0
        assert "genomes/" in result.output
        assert "contigs/" in result.output


class TestAttrs:
    def test_attrs_root(self, runner, tiny_metacooler):
        result = runner.invoke(cli, ["attrs", str(tiny_metacooler)])
        assert result.exit_code == 0
        assert "format" in result.output
        assert "metacooler-format" in result.output

    def test_attrs_group(self, runner, tiny_metacooler):
        result = runner.invoke(cli, ["attrs", str(tiny_metacooler), "/genomes"])
        assert result.exit_code == 0

    def test_attrs_shows_the_writers_arrays_and_booleans_as_plain_yaml(
        self, runner, tmp_path
    ):
        # depends_on, covariates and coefficients are arrays, divisive_weights
        # a numpy boolean: each was a serialized numpy object.
        path = tmp_path / "map.metacool"
        shutil.copy(DATA / "assembly_1_rep1_1kb.metacool", path)
        for args in (["dendrogram", str(path)], ["normalize", "normcc", str(path)]):
            assert runner.invoke(cli, args).exit_code == 0
        result = runner.invoke(cli, ["attrs", str(path)])
        assert result.exit_code == 0, result.output
        assert "!!python" not in result.stdout
        tree = yaml.safe_load(result.stdout)
        assert tree["dendrograms"]["@attrs"]["depends_on"] == ["pixels", "genome_id"]
        weight = tree["bins"]["normcc"]["@attrs"]
        assert weight["depends_on"] == ["pixels"]
        assert weight["covariates"] == ["intercept", "log_length", "log_intra_contacts"]
        assert len(weight["coefficients"]) == 3
        assert all(isinstance(c, float) for c in weight["coefficients"])
        assert weight["divisive_weights"] is False

    def test_attrs_shows_any_attribute_as_plain_yaml(self, runner, tmp_path):
        path = tmp_path / "map.metacool"
        shutil.copy(DATA / "assembly_1_rep1_1kb.metacool", path)
        with h5py.File(path, "r+") as f:
            attrs = f["genomes"].attrs
            attrs["matrix"] = np.arange(4, dtype=np.int32).reshape(2, 2)
            attrs["names"] = np.array([b"a", b"null"])
            attrs["flag"] = np.bool_(True)
            attrs["empty"] = h5py.Empty("f8")
        result = runner.invoke(cli, ["attrs", str(path), "/genomes"])
        assert result.exit_code == 0, result.output
        shown = yaml.safe_load(result.stdout)["@attrs"]
        assert shown["matrix"] == [[0, 1], [2, 3]]
        # An array's strings are kept as they are, not read as JSON.
        assert shown["names"] == ["a", "null"]
        assert shown["flag"] is True
        assert shown["empty"].startswith("Empty")


class TestAggregate:
    def test_aggregate_contig(self, runner, tiny_metacooler, tmp_path):
        out = tmp_path / "agg.cool"
        result = runner.invoke(cli, ["aggregate", str(tiny_metacooler), "-o", str(out)])
        assert result.exit_code == 0
        assert out.exists()

    def test_aggregate_genome(self, runner, tiny_metacooler, tmp_path):
        out = tmp_path / "agg.cool"
        result = runner.invoke(
            cli,
            ["aggregate", "--level", "genome", str(tiny_metacooler), "-o", str(out)],
        )
        assert result.exit_code == 0
        assert out.exists()

    @pytest.mark.parametrize("level", ["contig", "genome"])
    def test_aggregate_a_selection_as_the_api_does(self, runner, tmp_path, level):
        import cooler

        from metacooler.ops.aggregate import aggregate

        source = DATA / "assembly_1_rep1_1kb.metacool"
        out = tmp_path / "cli.cool"
        result = runner.invoke(
            cli,
            [
                "aggregate",
                str(source),
                "--level",
                level,
                "--genomes",
                "MAG_02,MAG_09",
                "--contigs",
                "contig_1_010",
                "--filter",
                "contigs.length >= 10kb",
                "-o",
                str(out),
            ],
        )
        assert result.exit_code == 0, result.output
        api = tmp_path / "api.cool"
        aggregate(
            source,
            api,
            level=level,
            genomes=["MAG_02", "MAG_09"],
            contigs=["contig_1_010"],
            filters=["contigs.length >= 10kb"],
        )
        got, want = cooler.Cooler(str(out)), cooler.Cooler(str(api))
        for table in ("chroms", "pixels"):
            pd.testing.assert_frame_equal(
                pd.DataFrame(getattr(got, table)()[:]),
                pd.DataFrame(getattr(want, table)()[:]),
            )

    def test_aggregate_refuses_a_malformed_filter(
        self, runner, tiny_metacooler, tmp_path
    ):
        out = tmp_path / "agg.cool"
        result = runner.invoke(
            cli,
            ["aggregate", str(tiny_metacooler), "--filter", "length>1", "-o", str(out)],
        )
        assert result.exit_code == 2
        assert "--filter" in flat(result.output)
        assert not out.exists()


class TestShow:
    # NOTE: the metacool URI is a POSITIONAL argument to ``show``; ``-f`` is
    # ``--force``. Do not reintroduce ``-f <path>`` here.
    def test_show_genome(self, runner, tiny_metacooler, tmp_path):
        out = tmp_path / "show.png"
        result = runner.invoke(
            cli,
            [
                "show",
                "--level",
                "genome",
                "-o",
                str(out),
                "--dpi",
                "50",
                str(tiny_metacooler),
            ],
        )
        assert result.exit_code == 0, result.output
        assert out.exists()

    def test_show_contig(self, runner, tiny_metacooler, tmp_path):
        out = tmp_path / "show.png"
        result = runner.invoke(
            cli,
            [
                "show",
                "--level",
                "contig",
                "-o",
                str(out),
                "--dpi",
                "50",
                str(tiny_metacooler),
            ],
        )
        assert result.exit_code == 0, result.output
        assert out.exists()


class TestMerge:
    def test_merge(self, runner, tiny_metacooler, tmp_path):
        out = tmp_path / "merged.metacool"
        # A byte-identical replicate: merge refuses the *same* file twice.
        replica = tmp_path / "replica.metacool"
        shutil.copy(tiny_metacooler, replica)
        result = runner.invoke(
            cli, ["merge", "-o", str(out), str(tiny_metacooler), str(replica)]
        )
        assert result.exit_code == 0
        assert out.exists()


class TestExtract:
    def test_extract_help(self, runner):
        result = runner.invoke(cli, ["extract", "--help"])
        assert result.exit_code == 0
        assert "--genomes" in result.output

    def test_extract_unknown_genome(self, runner, tiny_metacooler, tmp_path):
        out = tmp_path / "unknown.cool"
        result = runner.invoke(
            cli,
            [
                "extract",
                str(tiny_metacooler),
                "--genomes",
                "NONEXISTENT",
                "-o",
                str(out),
            ],
        )
        assert result.exit_code != 0

    def test_extract_unbinned(self, runner, tiny_metacooler, tmp_path):
        out = tmp_path / "unbinned.cool"
        result = runner.invoke(
            cli,
            [
                "extract",
                str(tiny_metacooler),
                "--genomes",
                "__unbinned__",
                "-o",
                str(out),
            ],
        )
        assert result.exit_code == 0, result.output
        assert out.exists()
