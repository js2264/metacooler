"""``metacooler tree``: a map's tables as ``dump`` shows them -- ``/genomes``
without its fingerprint, which only metacooler reads, and the tables that
``dump`` extends ending with the columns it computes each time it reads the
map, starred and in italics (``io.dump.computed_columns``).
"""

from __future__ import annotations

import shutil
from pathlib import Path

import h5py
import pytest
from _cli_output import flat
from click.testing import CliRunner
from test_links import _map
from test_markers import GENES, HITS, SETS
from test_scaffolds import GENOMES, PIECES

from metacooler.api import MetaCooler
from metacooler.cli.main import cli
from metacooler.io.annotate import annotate
from metacooler.io.dump import computed_columns
from metacooler.io.markers import write_markers
from metacooler.io.mmetacool import create_mmetacool
from metacooler.io.scaffolds import write_scaffolds

LENGTHS = "n50, l50, n90, l90"
MARKERS = (
    "marker_set, present_markers, completeness, redundancy, "
    "weighted_completeness, weighted_redundancy, n_genes, markers_exact"
)


@pytest.fixture(scope="module")
def plain(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A map with clustering rounds, built once: tests copy it."""
    return _map(tmp_path_factory.mktemp("tree") / "plain.metacool")


@pytest.fixture(scope="module")
def full(plain: Path, tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The same map with marker genes and scaffolds, built once."""
    path = tmp_path_factory.mktemp("tree") / "full.metacool"
    shutil.copy(plain, path)
    write_markers(path, SETS, HITS, genes=GENES)
    write_scaffolds(path, PIECES, circular=["sA2"], genomes=GENOMES)
    return path


def _tree(path: Path | str) -> str:
    result = CliRunner().invoke(cli, ["tree", str(path)])
    assert result.exit_code == 0, result.output
    return flat(result.output)


def test_a_map_is_shown_as_dump_shows_it(full: Path):
    out = _tree(full)
    with h5py.File(full, "r") as f:
        assert "fingerprint" in f["genomes"]
    assert "fingerprint" not in out
    assert (
        f"qc_intra_genome_ratio (4, float64) └ * {LENGTHS}, {MARKERS} (computed on read) ├ contigs/"
        in out
    )
    assert f"* genome, {LENGTHS}, {MARKERS} (computed on read)" in out
    assert "circular (3, bool) └ * length, n_pieces (computed on read)" in out
    # The columns listed are those dump writes after the stored ones.
    header = CliRunner().invoke(cli, ["dump", "-t", "genomes", "--header", str(full)])
    assert header.output.splitlines()[0].endswith(
        "\t".join(f"{LENGTHS}, {MARKERS}".split(", "))
    )
    assert computed_columns(MetaCooler(str(full))) == {
        "genomes": f"{LENGTHS}, {MARKERS}".split(", "),
        "clusters/table": ["genome", *f"{LENGTHS}, {MARKERS}".split(", ")],
        "scaffolds/sequences": ["length", "n_pieces"],
    }


def test_a_map_without_markers_lists_its_length_statistics(plain: Path):
    out = _tree(plain)
    assert f"└ * {LENGTHS} (computed on read) ├ contigs/" in out
    assert f"* genome, {LENGTHS} (computed on read)" in out
    assert "marker_set" not in out and "n_pieces" not in out


def test_a_stored_column_named_as_a_statistic_is_not_listed(
    plain: Path, tmp_path: Path
):
    path = tmp_path / "map.metacool"
    shutil.copy(plain, path)
    table = tmp_path / "genomes.tsv"
    table.write_text("genome_name\tn50\nMAG_A\t1000\n")
    annotate(path, genomes_table=table, inplace=True)
    out = _tree(path)
    assert "n50 (4, " in out
    assert "* l50, n90, l90 (computed on read)" in out


def test_markers_that_are_not_shown_are_not_counted(full: Path, tmp_path: Path):
    path = tmp_path / "map.metacool"
    shutil.copy(full, path)
    with h5py.File(path, "r+") as f:
        f["markers"].attrs["digests"] = '{"contigs": "' + "0" * 64 + '"}'
    out = _tree(path)
    assert "markers/" in out and "marker_set" not in out
    assert f"└ * {LENGTHS} (computed on read) ├ contigs/" in out


def test_the_entries_of_a_collection(full: Path, tmp_path: Path):
    collection = tmp_path / "maps.mmetacool"
    create_mmetacool(collection, {"one": full})
    out = _tree(collection)
    assert "entries/" in out and "one/" in out
    assert "fingerprint" not in out
    assert f"* {LENGTHS}, {MARKERS} (computed on read)" in out
    assert "fingerprint" not in _tree(f"{collection}::entries/one")


def test_a_map_that_cannot_be_read_is_shown_without_them(plain: Path, tmp_path: Path):
    path = tmp_path / "map.metacool"
    shutil.copy(plain, path)
    with h5py.File(path, "r+") as f:
        del f["genomes/n_bins"]
    result = CliRunner().invoke(cli, ["tree", str(path)])
    assert result.exit_code == 0, result.output
    out = flat(result.output)
    assert "genomes/" in out and "(computed on read)" not in out
    assert "the columns computed on read are not listed" in out
