"""metacooler summary: what a map holds, a line for each part (docs/cli.md#summary)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest
from _cli_output import flat
from click.testing import CliRunner
from test_links import HOST_ENDS, HOSTS, LENGTHS, _map

from metacooler.api import MetaCooler
from metacooler.cli.main import cli
from metacooler.io.annotate import annotate
from metacooler.io.links import write_links
from metacooler.io.reassign import reassign
from metacooler.ops.dendrogram import compute_dendrograms
from metacooler.ops.summary import bp, count, summarize, summary_lines


@pytest.fixture(scope="module")
def built(tmp_path_factory: pytest.TempPathFactory) -> Path:
    return _map(tmp_path_factory.mktemp("summary") / "map.metacool")


@pytest.fixture
def mapped(built: Path, tmp_path: Path) -> Path:
    import shutil

    path = tmp_path / "map.metacool"
    shutil.copy(built, path)
    return path


def _lines(path: Path) -> dict[str, tuple[str, str]]:
    return {
        part: (mark, text)
        for part, mark, text in summary_lines(summarize(MetaCooler(path)))
    }


def test_the_units():
    assert bp(182_400_000) == "182.4 Mb"
    assert bp(12_345) == "12.3 kb"
    assert bp(999) == "999 bp"
    assert bp(2.5e9) == "2.5 Gb"
    assert count(512_300_000) == "512.3 M"
    assert count(34_210) == "34,210"
    assert count(3e9) == "3.0 G"


def test_a_map_of_little(mapped: Path):
    """A map with its rounds and nothing else: what it lacks names the
    command that adds it."""
    lines = _lines(mapped)
    total = sum(LENGTHS.values())
    assert lines["Assembly"][1].startswith(f"{bp(total)} in {len(LENGTHS)} contigs")
    assert lines["Genomes"][1].startswith("3 genomes")
    assert "unbinned: 1 contigs" in lines["Genomes"][1]
    assert lines["Clusters"] == ("✔", "2 round(s): bins, mge")
    assert lines["Links"] == ("✗", "metacooler links add, or a tool (metator host)")
    assert lines["Dendrograms"] == ("✗", "metacooler dendrogram")
    assert lines["Markers"][0] == "✗"
    assert lines["Taxonomy"] == ("✗", "metacooler taxonomy add")
    assert lines["Sequences"] == ("✗", "metacooler sequences add, or create --fasta")
    assert lines["Aggregates"] == ("✗", "metacooler annotate --aggregate")
    assert lines["Weights"] == ("✗", "metacooler normalize")
    assert lines["QC"][0] == "✔"
    assert "within contigs" in lines["QC"][1]


def test_a_map_of_more(mapped: Path, tmp_path: Path):
    reassign(mapped, {"a3": "MAG_B"}, inplace=True, layout="keep")
    write_links(
        mapped,
        "hosts",
        HOSTS,
        ends=HOST_ENDS,
        parameters={"tool": "metator host"},
        depends_on="pixels",
    )
    compute_dendrograms(mapped)
    table = tmp_path / "gc.tsv"
    table.write_text("contig_name\tgc\n" + "".join(f"{c}\t0.5\n" for c in LENGTHS))
    annotate(mapped, inplace=True, contigs_table=table, aggregates={"gc": ["mean"]})
    lines = _lines(mapped)
    assert lines["Genomes"][1].endswith("; the clusters of round curation_1")
    assert lines["Clusters"] == ("✔", "3 round(s): bins, mge, curation_1* (* curation)")
    assert lines["Links"] == ("✔", "hosts (3 links, clusters/mge → genomes)")
    assert lines["Dendrograms"] == (
        "✔",
        "of the genomes, of the contigs of 2 genome(s)",
    )
    assert lines["Aggregates"] == ("✔", "gc (mean)")


def test_markers_scaffolds_lineages_and_stale_genomes(mapped: Path):
    import h5py
    from test_markers import GENES, HITS, SETS
    from test_scaffolds import GENOMES, PIECES

    from metacooler.io.markers import write_markers
    from metacooler.io.scaffolds import write_scaffolds
    from metacooler.io.taxonomy import write_taxonomy

    write_markers(mapped, SETS, HITS, genes=GENES)
    write_scaffolds(mapped, PIECES, genomes=GENOMES)
    write_taxonomy(
        mapped,
        pd.DataFrame({"genome": ["MAG_A"], "domain": ["d__Bacteria"]}),
        tool="GTDB-Tk",
    )
    summary = summarize(MetaCooler(mapped))
    stats = MetaCooler(mapped).genome_stats().set_index("genome").drop("__unbinned__")
    excess = stats["redundancy"] - 1
    high = int(((stats["completeness"] >= 0.9) & (excess <= 0.05)).sum())
    medium = int(((stats["completeness"] >= 0.5) & (excess <= 0.1)).sum()) - high
    assert summary["markers"] == {
        "sets": list(dict.fromkeys(SETS["set"])),
        "high": high,
        "medium": medium,
    }
    lines = _lines(mapped)
    assert lines["Markers"][0] == "✔"
    assert f"{high} genome(s) ≥90% complete ≤5% redundant" in lines["Markers"][1]
    assert lines["Scaffolds"][0] == "✔"
    assert lines["Taxonomy"] == ("✔", "1 of 3 genomes (GTDB-Tk)")
    # A row written for other contigs than its genome holds.
    with h5py.File(mapped, "r+") as f:
        fingerprints = f["genomes"]["fingerprint"][()]
        # Of their type: NumPy 1 casts a uint64 xor a Python int to float.
        fingerprints[1] ^= fingerprints.dtype.type(1)
        f["genomes"]["fingerprint"][...] = fingerprints
    assert _lines(mapped)["Genomes"][1].endswith("; 1 written for other contigs")


def test_a_group_no_longer_shown(mapped: Path):
    import h5py

    with h5py.File(mapped, "r+") as f:
        f["clusters"].attrs["digests"] = json.dumps({"contigs": "0" * 64})
    lines = _lines(mapped)
    assert lines["Not shown"] == (
        "!",
        "/clusters: contigs changed since it was written",
    )
    assert lines["Clusters"][0] == "✗"


def test_summary_from_the_cli(mapped: Path):
    runner = CliRunner()
    result = runner.invoke(cli, ["summary", str(mapped)])
    assert result.exit_code == 0, result.output
    text = flat(result.output)
    for part in ("Assembly", "Contacts", "Genomes", "Clusters", "Links", "QC"):
        assert part in text
    assert "metacooler dendrogram" in text
    result = runner.invoke(cli, ["summary", str(mapped), "--json"])
    assert result.exit_code == 0, result.output
    summary = json.loads(result.output)
    assert summary["assembly"]["contigs"] == len(LENGTHS)
    assert summary["clusters"]["rounds"] == ["bins", "mge"]
    assert summary["links"] == {}
    assert summary["markers"] is None
    help_text = flat(runner.invoke(cli, ["--help"]).output)
    assert "summary" in help_text
