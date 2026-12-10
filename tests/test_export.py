"""``metacooler sequences export``: contigs, ranges, regions, scaffolds and
genomes, as FASTA or ``.2bit``.

A whole contig read from the assembly is copied byte for byte (as
``pyfastx``'s ``raw`` gives it), so a tool that wrote its FASTA files record
by record -- metaTOR's ``final_clusters/*.fa`` -- gets the same bytes from
here; every other record is ``>name``, then its bases, 80 to a line.
"""

from __future__ import annotations

import errno
import functools
import gzip
import io
import logging
import os
import shutil
import threading
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from _cli_output import flat
from click.testing import CliRunner
from test_sequences import _read_twobit

import metacooler
from metacooler.api import MetaCooler
from metacooler.cli.main import cli
from metacooler.filters import FilterError
from metacooler.io import assembly as assembly_module
from metacooler.io import export as export_module
from metacooler.io import sequences as sequences_module
from metacooler.io.clusters import write_clusters
from metacooler.io.create import from_pairs
from metacooler.io.export import LINE_WIDTH, export_sequences
from metacooler.io.mmetacool import create_mmetacool
from metacooler.io.scaffolds import write_scaffolds
from metacooler.io.sequences import write_sequences

LENGTHS = {"c1": 4000, "c2": 3000, "c3": 2000, "c4": 1000, "c5": 500}
ASSIGNMENT = {"c1": "MAG_A", "c2": "MAG_A", "c3": "MAG_B"}  # c4, c5: unbinned

# Each record of the assembly: its header line and the width of its sequence
# lines, all different, in another order than the map's (c1 ... c5).
LAYOUT = {
    "c3": (">c3 third contig, len=2000", 13),
    "c5": (">c5", 7),
    "c1": (">c1 desc one", 60),
    "xx": (">xx not in the map", 50),
    "c4": (">c4", 1000),
    "c2": (">c2", 70),
}
EXTRA_LENGTH = 300


def _sequences() -> dict[str, str]:
    rng = np.random.default_rng(7)
    lengths = {**LENGTHS, "xx": EXTRA_LENGTH}
    return {
        name: "".join(rng.choice(list("ACGTacgt"), size=n))
        for name, n in lengths.items()
    }


SEQUENCES = _sequences()


def _record(name: str, newline: str = "\n") -> str:
    header, width = LAYOUT[name]
    seq = SEQUENCES[name]
    lines = [seq[i : i + width] for i in range(0, len(seq), width)]
    return header + newline + "".join(line + newline for line in lines)


RAW = {name: _record(name) for name in LAYOUT}


def _write_assembly(path: Path, text: str | None = None) -> Path:
    path.write_text("".join(RAW.values()) if text is None else text)
    return path


def _map(path: Path, assignment: dict[str, str] | None = ASSIGNMENT) -> Path:
    pairs = path.with_suffix(".pairs")
    rng = np.random.default_rng(1)
    names = list(LENGTHS)
    rows = []
    for i in range(300):
        a, b = names[rng.integers(5)], names[rng.integers(5)]
        rows.append(
            f"r{i}\t{a}\t{rng.integers(1, LENGTHS[a])}\t{b}\t{rng.integers(1, LENGTHS[b])}\n"
        )
    pairs.write_text(
        "## pairs format v1.0\n"
        + "".join(f"#chromsize: {c} {n}\n" for c, n in LENGTHS.items())
        + "#columns: readID chrom1 pos1 chrom2 pos2\n"
        + "".join(rows)
    )
    bins = pd.DataFrame(
        {"chrom": list(LENGTHS), "start": 0, "end": list(LENGTHS.values())}
    )
    from_pairs(path, bins=bins, pairs=pairs, contig_genome_map=assignment, ps=False)
    return path


@pytest.fixture
def mapped(tmp_path: Path) -> tuple[Path, Path]:
    """A map of five contigs (MAG_A: c1, c2; MAG_B: c3; c4 and c5 in no
    genome), and its assembly, in another order, at other line widths."""
    work = tmp_path / "in"
    work.mkdir()
    return _map(work / "map.metacool"), _write_assembly(work / "assembly.fa")


@pytest.fixture
def clustered(mapped: tuple[Path, Path]) -> tuple[Path, Path]:
    """The map, with two rounds: overlapping (O1: c1 c2 c3, O2: c4) and final
    (F1: c2 c1, given in that order; F2: c3)."""
    path, assembly = mapped
    clusters = pd.DataFrame(
        {
            "round": ["overlapping", "overlapping", "final", "final"],
            "name": ["O1", "O2", "F1", "F2"],
            "completeness": [80.0, 5.0, 95.0, 50.0],
        }
    )
    members = pd.DataFrame(
        {
            "round": ["overlapping"] * 4 + ["final"] * 3,
            "cluster": ["O1", "O1", "O1", "O2", "F1", "F1", "F2"],
            "contig": ["c3", "c1", "c2", "c4", "c2", "c1", "c3"],
        }
    )
    write_clusters(path, ["overlapping", "final"], clusters, members)
    return path, assembly


@pytest.fixture(scope="module")
def built(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The map, storing the bases of its contigs and two scaffolds of MAG_A
    (sA: c2, then 5 N and c1 from 100 to 600 reverse-complemented; sB: c3
    from 0 to 1000), built once: tests copy it."""
    work = tmp_path_factory.mktemp("export")
    path = _map(work / "stored.metacool")
    write_sequences(path, _write_assembly(work / "assembly.fa"))
    pieces = pd.DataFrame(
        {
            "scaffold": ["sA", "sA", "sB"],
            "contig": ["c2", "c1", "c3"],
            "start": [0, 100, 0],
            "end": [3000, 600, 1000],
            "orientation": ["+", "-", "+"],
            "gap": [0, 5, 0],
        }
    )
    write_scaffolds(path, pieces)
    return path


@pytest.fixture
def stored(built: Path, tmp_path: Path) -> Path:
    """A copy of the map that stores its bases and two scaffolds."""
    return Path(shutil.copy(built, tmp_path / "stored.metacool"))


def _bases(*names: str) -> list[str]:
    return [SEQUENCES[name] for name in names]


def _wrapped(header: str, sequence: str) -> str:
    lines = [sequence[i : i + LINE_WIDTH] for i in range(0, len(sequence), LINE_WIDTH)]
    return header + "\n" + "".join(line + "\n" for line in lines)


def _reverse_complement(bases: str) -> str:
    pairs = dict(zip("ACGTNacgtn", "TGCANtgcan", strict=True))
    return "".join(pairs[base] for base in reversed(bases))


#: The bases of the scaffolds of the stored map.
SCAFFOLDS = {
    "sA": SEQUENCES["c2"] + "N" * 5 + _reverse_complement(SEQUENCES["c1"][100:600]),
    "sB": SEQUENCES["c3"][:1000],
}


def _split(path: Path | str, out: Path, **kwargs) -> dict[str, Path]:
    """Write a file per genome or cluster into *out*: each file of *out*,
    by name."""
    export_sequences(path, out, split=True, **kwargs)
    return {p.name.removesuffix(".fa"): p for p in sorted(out.iterdir())}


def _records(text: str) -> dict[str, str]:
    """The records of a FASTA text, by header line, their lines joined: 80
    wide but the last of each."""
    records: dict[str, list[str]] = {}
    for line in text.splitlines():
        if line.startswith(">"):
            current = records.setdefault(line[1:], [])
        else:
            current.append(line)
    for lines in records.values():
        assert all(len(line) == LINE_WIDTH for line in lines[:-1])
    return {header: "".join(lines) for header, lines in records.items()}


# ---------------------------------------------------------------------------
# Records as they are
# ---------------------------------------------------------------------------


def test_each_genome_gets_its_records_as_they_are(mapped, tmp_path):
    path, assembly = mapped
    out = tmp_path / "out"
    written = export_sequences(path, out, split=True, fasta=assembly)

    assert written == 3
    assert sorted(p.name for p in out.iterdir()) == ["MAG_A.fa", "MAG_B.fa"]
    # Byte for byte, in map order: header lines, line widths, descriptions.
    assert (out / "MAG_A.fa").read_text() == RAW["c1"] + RAW["c2"]
    assert (out / "MAG_B.fa").read_text() == RAW["c3"]


def test_every_contig_to_one_file_by_default(mapped, tmp_path):
    path, assembly = mapped
    out = tmp_path / "all.fa"
    assert export_sequences(path, out, fasta=assembly) == 5
    # In map order: the map holds __unbinned__ (c4, c5) first.
    assert out.read_text() == "".join(RAW[c] for c in ("c4", "c5", "c1", "c2", "c3"))


def test_nothing_is_written_next_to_the_assembly(mapped, tmp_path):
    path, assembly = mapped
    before = sorted(p.name for p in assembly.parent.iterdir())
    export_sequences(
        path, tmp_path / "out", split=True, layout="stitched", fasta=assembly
    )
    assert sorted(p.name for p in assembly.parent.iterdir()) == before


def test_a_gzip_assembly_gives_the_same_files(mapped, tmp_path):
    path, assembly = mapped
    plain = _split(path, tmp_path / "plain", unbinned=True, fasta=assembly)
    packed = assembly.with_name("assembly.fa.gz")
    packed.write_bytes(gzip.compress(assembly.read_bytes()))
    before = sorted(p.name for p in packed.parent.iterdir())
    from_gzip = _split(path, tmp_path / "gz", unbinned=True, fasta=packed)

    assert list(plain) == list(from_gzip) == ["MAG_A", "MAG_B", "__unbinned__"]
    for name in plain:
        assert from_gzip[name].read_bytes() == plain[name].read_bytes()
    assert sorted(p.name for p in packed.parent.iterdir()) == before


def test_records_keep_their_crlf_and_blank_lines(mapped, tmp_path):
    """A record runs from its '>' to the next one: blank lines and carriage
    returns included, as pyfastx's raw gives it."""
    path, _ = mapped
    odd = {name: _record(name) for name in LAYOUT}
    odd["c1"] = _record("c1", newline="\r\n")
    odd["c2"] = _record("c2") + "\n\n"
    assembly = _write_assembly(tmp_path / "odd.fa", "".join(odd.values()))
    export_sequences(path, tmp_path / "out", split=True, fasta=assembly)
    assert (tmp_path / "out" / "MAG_A.fa").read_bytes() == (
        odd["c1"] + odd["c2"]
    ).encode()

    # Stitched, the bases alone: no carriage return, no blank line.
    export_sequences(
        path,
        tmp_path / "stitched",
        split=True,
        layout="stitched",
        spacer=0,
        fasta=assembly,
    )
    expected = _wrapped(">MAG_A", "".join(_bases("c1", "c2")))
    assert (tmp_path / "stitched" / "MAG_A.fa").read_text() == expected


def test_the_last_record_gets_a_line_break(mapped, tmp_path):
    """An assembly that ends without a line break: its last record gets one,
    so the record written after it starts on its own line."""
    path, _ = mapped
    records = [RAW[name] for name in ("c3", "c5", "xx", "c4", "c2")]
    text = "".join(records) + RAW["c1"].rstrip("\n")
    assembly = _write_assembly(tmp_path / "noeol.fa", text)
    export_sequences(path, tmp_path / "out", split=True, fasta=assembly)
    assert (tmp_path / "out" / "MAG_A.fa").read_text() == RAW["c1"] + RAW["c2"]


def test_groups_are_written_in_the_order_given(mapped, tmp_path):
    path, assembly = mapped
    out = tmp_path / "out"
    written = _split(
        path, out, groups={"g2": ["c2", "c3", "c1"], "g1": ["c5"]}, fasta=assembly
    )
    assert list(written) == ["g1", "g2"]
    assert (out / "g2.fa").read_text() == RAW["c2"] + RAW["c3"] + RAW["c1"]
    assert (out / "g1.fa").read_text() == RAW["c5"]
    # In one file, in the order given too.
    one = tmp_path / "one.fa"
    export_sequences(
        path, one, groups={"g2": ["c2", "c3"], "g1": ["c5"]}, fasta=assembly
    )
    assert one.read_text() == RAW["c2"] + RAW["c3"] + RAW["c5"]


def test_groups_with_the_contigs_in_none(mapped, tmp_path):
    path, assembly = mapped
    written = _split(
        path, tmp_path / "out", groups={"g": ["c4"]}, unbinned=True, fasta=assembly
    )
    assert list(written) == ["__unbinned__", "g"]
    # In map order: the map holds __unbinned__ (c4, c5) first, then MAG_A, MAG_B.
    assert written["__unbinned__"].read_text() == "".join(
        RAW[name] for name in ("c5", "c1", "c2", "c3")
    )


# ---------------------------------------------------------------------------
# Stitched, one file, unbinned
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("spacer", [0, 7, 100])
def test_stitched_records(mapped, tmp_path, spacer):
    path, assembly = mapped
    out = tmp_path / "out"
    export_sequences(
        path, out, split=True, layout="stitched", spacer=spacer, fasta=assembly
    )
    joined = ("N" * spacer).join(_bases("c1", "c2"))
    assert (out / "MAG_A.fa").read_text() == _wrapped(">MAG_A", joined)
    assert (out / "MAG_B.fa").read_text() == _wrapped(">MAG_B", SEQUENCES["c3"])
    lines = (out / "MAG_A.fa").read_text().splitlines()[1:]
    assert {len(line) for line in lines[:-1]} == {LINE_WIDTH}


def test_unbinned_contigs_stay_as_they_are_when_stitched(mapped, tmp_path):
    path, assembly = mapped
    out = tmp_path / "out"
    written = _split(path, out, layout="stitched", unbinned=True, fasta=assembly)
    assert list(written) == ["MAG_A", "MAG_B", "__unbinned__"]
    assert (out / "__unbinned__.fa").read_text() == RAW["c4"] + RAW["c5"]


def test_one_file_names_each_record_after_its_genome(mapped, tmp_path):
    path, assembly = mapped
    out = tmp_path / "all.fa"
    written = export_sequences(path, out, prefix=True, unbinned=True, fasta=assembly)
    assert written == 5
    expected = "".join(
        f">{genome}|{RAW[contig][1:]}"
        for genome, contig in [
            ("MAG_A", "c1"),
            ("MAG_A", "c2"),
            ("MAG_B", "c3"),
            ("__unbinned__", "c4"),
            ("__unbinned__", "c5"),
        ]
    )
    assert out.read_text() == expected
    assert out.read_text().startswith(">MAG_A|c1 desc one\n")
    # Without the prefix, the records as they are.
    plain = tmp_path / "plain.fa"
    export_sequences(path, plain, unbinned=True, fasta=assembly)
    assert plain.read_text() == "".join(RAW[c] for c in ("c1", "c2", "c3", "c4", "c5"))


def test_one_file_stitched(mapped, tmp_path):
    """metaTOR's mges_binned.fa: one stitched record per cluster, 200 N."""
    path, assembly = mapped
    out = tmp_path / "all.fa"
    export_sequences(
        path,
        out,
        layout="stitched",
        spacer=200,
        unbinned=True,
        prefix=True,
        fasta=assembly,
    )
    stitched = _wrapped(">MAG_A", ("N" * 200).join(_bases("c1", "c2"))) + _wrapped(
        ">MAG_B", SEQUENCES["c3"]
    )
    expected = stitched + f">__unbinned__|{RAW['c4'][1:]}>__unbinned__|{RAW['c5'][1:]}"
    assert out.read_text() == expected
    export_sequences(
        path,
        out,
        layout="stitched",
        spacer=200,
        unbinned=True,
        fasta=assembly,
        force=True,
    )
    assert out.read_text() == stitched + RAW["c4"] + RAW["c5"]


# ---------------------------------------------------------------------------
# Selection
# ---------------------------------------------------------------------------


def test_genomes_by_name(mapped, tmp_path):
    path, assembly = mapped
    written = _split(path, tmp_path / "out", genomes=["MAG_B"], fasta=assembly)
    assert list(written) == ["MAG_B"]
    # Not by genome: the genome's contigs, to one file.
    one = tmp_path / "one.fa"
    export_sequences(path, one, genomes="MAG_A", fasta=assembly)
    assert one.read_text() == RAW["c1"] + RAW["c2"]


def test_genome_and_contig_filters(mapped, tmp_path, caplog):
    path, assembly = mapped
    written = _split(
        path, tmp_path / "a", filters=["genomes.length > 6kb"], fasta=assembly
    )
    assert list(written) == ["MAG_A"]

    with caplog.at_level(logging.INFO, logger="metacooler"):
        written = _split(
            path, tmp_path / "b", filters=["contigs.length > 3500"], fasta=assembly
        )
    assert list(written) == ["MAG_A"]
    assert written["MAG_A"].read_text() == RAW["c1"]
    assert "1 genome(s) have no contig left after --filter" in caplog.text
    # Not by genome: the contigs the filters keep, to one file.
    one = tmp_path / "one.fa"
    export_sequences(path, one, filters=["contigs.length < 1500"], fasta=assembly)
    assert one.read_text() == RAW["c4"] + RAW["c5"]


def test_unbinned_contigs_follow_the_contig_filters_only(mapped, tmp_path):
    path, assembly = mapped
    written = _split(
        path,
        tmp_path / "out",
        filters=["genomes.genome == MAG_B", "contigs.length >= 1000"],
        unbinned=True,
        fasta=assembly,
    )
    assert list(written) == ["MAG_B", "__unbinned__"]
    assert written["__unbinned__"].read_text() == RAW["c4"]


def test_a_filter_that_keeps_nothing_says_which(mapped, tmp_path):
    path, assembly = mapped
    with pytest.raises(FilterError, match="keeps nothing"):
        export_sequences(
            path,
            tmp_path / "out",
            split=True,
            filters=["genomes.length > 1Gb"],
            fasta=assembly,
        )
    with pytest.raises(FilterError, match="named by --genomes"):
        export_sequences(
            path,
            tmp_path / "out",
            split=True,
            genomes=["MAG_B"],
            filters=["contigs.length > 3kb"],
            fasta=assembly,
        )
    assert not (tmp_path / "out").exists()


def test_the_unbinned_contigs_are_asked_for_by_flag(mapped, tmp_path):
    path, assembly = mapped
    with pytest.raises(ValueError, match="__unbinned__ is no genome"):
        _split(path, tmp_path / "out", genomes=["__unbinned__"], fasta=assembly)
    with pytest.raises(KeyError, match="Not genomes of"):
        _split(path, tmp_path / "out", genomes=["MAG_Z"], fasta=assembly)
    # Not by genome, __unbinned__ names the contigs in none.
    one = tmp_path / "one.fa"
    export_sequences(path, one, genomes=["__unbinned__"], fasta=assembly)
    assert one.read_text() == RAW["c4"] + RAW["c5"]


def test_a_map_with_no_genome_yet(tmp_path):
    path = _map(tmp_path / "unbinned.metacool", assignment=None)
    assembly = _write_assembly(tmp_path / "assembly.fa")
    with pytest.raises(ValueError, match="has no genome to write"):
        _split(path, tmp_path / "out", fasta=assembly)
    written = _split(path, tmp_path / "out", unbinned=True, fasta=assembly)
    assert list(written) == ["__unbinned__"]
    every = "".join(RAW[name] for name in ("c1", "c2", "c3", "c4", "c5"))
    assert written["__unbinned__"].read_text() == every
    export_sequences(path, tmp_path / "all.fa", fasta=assembly)
    assert (tmp_path / "all.fa").read_text() == every


def test_a_map_with_every_contig_in_a_genome(tmp_path, caplog):
    every = {**ASSIGNMENT, "c4": "MAG_B", "c5": "MAG_B"}
    path = _map(tmp_path / "binned.metacool", assignment=every)
    assembly = _write_assembly(tmp_path / "assembly.fa")
    with caplog.at_level(logging.INFO, logger="metacooler"):
        written = _split(path, tmp_path / "out", unbinned=True, fasta=assembly)
    assert list(written) == ["MAG_A", "MAG_B"]
    assert "No contig is in no genome or cluster" in caplog.text


def test_the_clusters_of_a_round(clustered, tmp_path):
    path, assembly = clustered
    out = tmp_path / "out"
    written = _split(path, out, round="final", unbinned=True, fasta=assembly)
    assert list(written) == ["F1", "F2", "__unbinned__"]
    # In map order, not the order the members were given in.
    assert (out / "F1.fa").read_text() == RAW["c1"] + RAW["c2"]
    assert (out / "F2.fa").read_text() == RAW["c3"]
    assert (out / "__unbinned__.fa").read_text() == RAW["c4"] + RAW["c5"]
    # In one file, in the order of the round.
    one = tmp_path / "one.fa"
    export_sequences(path, one, round="final", fasta=assembly)
    assert one.read_text() == RAW["c1"] + RAW["c2"] + RAW["c3"]


def test_clusters_by_name_and_by_filter(clustered, tmp_path, caplog):
    path, assembly = clustered
    by_name = _split(
        path, tmp_path / "a", round="final", clusters=["F2"], fasta=assembly
    )
    assert list(by_name) == ["F2"]
    for expr in ["clusters.completeness >= 90", "clusters.n_contigs >= 2"]:
        kept = _split(
            path, tmp_path / expr[9:12], round="final", filters=[expr], fasta=assembly
        )
        assert list(kept) == ["F1"]
    with caplog.at_level(logging.INFO, logger="metacooler"):
        kept = _split(
            path,
            tmp_path / "c",
            round="final",
            filters=["contigs.length >= 2500"],
            fasta=assembly,
        )
    assert list(kept) == ["F1"]
    assert "1 cluster(s) of round 'final' have no contig left" in caplog.text
    with pytest.raises(FilterError, match="keeps nothing"):
        _split(
            path,
            tmp_path / "d",
            round="final",
            filters=["clusters.completeness > 99"],
            fasta=assembly,
        )


def test_filters_read_the_statistics_dump_prints(clustered, tmp_path):
    """A filter reads the statistics that ``dump`` ends a table with, which
    the map does not store: the N50 of each genome (MAG_A's 4000, MAG_B's
    2000) and of each cluster (F1's 4000, F2's 2000)."""
    path, assembly = clustered
    kept = _split(path, tmp_path / "g", filters=["genomes.n50 > 3000"], fasta=assembly)
    assert list(kept) == ["MAG_A"]
    kept = _split(
        path,
        tmp_path / "c",
        round="final",
        filters=["clusters.n50 >= 4000"],
        fasta=assembly,
    )
    assert list(kept) == ["F1"]


def test_a_round_refuses_what_it_does_not_read(clustered, tmp_path):
    path, assembly = clustered
    out = tmp_path / "o"
    with pytest.raises(FilterError, match=r"filter them with 'clusters.<column>'"):
        _split(path, out, round="final", filters=["genomes.length > 1"], fasta=assembly)
    with pytest.raises(FilterError, match="give the round"):
        _split(path, out, filters=["clusters.length > 1"], fasta=assembly)
    with pytest.raises(FilterError, match="only 'sequences export --round' reads"):
        export_sequences(path, out, filters=["clusters.length > 1"], fasta=assembly)
    with pytest.raises(KeyError, match="is not a clustering round"):
        _split(path, out, round="recursive", fasta=assembly)
    with pytest.raises(KeyError, match="Not clusters of round 'final'"):
        _split(path, out, round="final", clusters=["O1"], fasta=assembly)
    with pytest.raises(ValueError, match="give round too"):
        _split(path, out, clusters=["F1"], fasta=assembly)
    with pytest.raises(ValueError, match="name them with clusters"):
        _split(path, out, round="final", genomes=["MAG_A"], fasta=assembly)


def test_a_cluster_without_a_contig(mapped, tmp_path):
    path, assembly = mapped
    clusters = pd.DataFrame({"round": ["r", "r"], "name": ["empty", "full"]})
    members = pd.DataFrame({"round": ["r"], "cluster": ["full"], "contig": ["c1"]})
    write_clusters(path, ["r"], clusters, members)
    assert list(_split(path, tmp_path / "a", round="r", fasta=assembly)) == ["full"]
    with pytest.raises(ValueError, match="has no contig to write"):
        _split(path, tmp_path / "b", round="r", clusters=["empty"], fasta=assembly)


def test_groups_that_hold_every_contig(mapped, tmp_path, caplog):
    path, assembly = mapped
    with caplog.at_level(logging.INFO, logger="metacooler"):
        written = _split(
            path,
            tmp_path / "out",
            groups={"all": list(LENGTHS)},
            unbinned=True,
            fasta=assembly,
        )
    assert list(written) == ["all"]
    assert "No contig is in no genome or cluster" in caplog.text


def test_a_cluster_named_like_the_unbinned_contigs(mapped, tmp_path):
    path, assembly = mapped
    clusters = pd.DataFrame({"round": ["r"], "name": ["__unbinned__"]})
    members = pd.DataFrame(
        {"round": ["r"], "cluster": ["__unbinned__"], "contig": ["c1"]}
    )
    write_clusters(path, ["r"], clusters, members)
    assert list(_split(path, tmp_path / "a", round="r", fasta=assembly)) == [
        "__unbinned__"
    ]
    with pytest.raises(ValueError, match="rename it"):
        _split(path, tmp_path / "b", round="r", unbinned=True, fasta=assembly)


def test_an_entry_of_a_collection(mapped, tmp_path):
    path, assembly = mapped
    collection = tmp_path / "maps.mmetacool"
    create_mmetacool(collection, {"rep1": path})
    written = _split(f"{collection}::entries/rep1", tmp_path / "out", fasta=assembly)
    assert written["MAG_A"].read_text() == RAW["c1"] + RAW["c2"]


# ---------------------------------------------------------------------------
# Clusters that share contigs
# ---------------------------------------------------------------------------


@pytest.fixture
def shared(mapped: tuple[Path, Path]) -> tuple[Path, Path]:
    """The map, with a round whose clusters share c2: M1 (c1, c2), M2 (c2,
    c3)."""
    path, assembly = mapped
    clusters = pd.DataFrame({"round": ["mge", "mge"], "name": ["M1", "M2"]})
    members = pd.DataFrame(
        {
            "round": "mge",
            "cluster": ["M1", "M1", "M2", "M2"],
            "contig": ["c1", "c2", "c2", "c3"],
        }
    )
    write_clusters(path, ["mge"], clusters, members)
    return path, assembly


def test_clusters_that_share_contigs_name_their_records(shared, tmp_path):
    """One file cannot hold two records of one name: the records are named
    after their cluster too, or each cluster gets its file."""
    path, assembly = shared
    out = tmp_path / "all.fa"
    with pytest.raises(ValueError, match=r"1 contig\(s\) are in several clusters"):
        export_sequences(path, out, round="mge", fasta=assembly)
    assert not out.exists()
    export_sequences(path, out, round="mge", prefix=True, fasta=assembly)
    assert out.read_text() == (
        f">M1|{RAW['c1'][1:]}>M1|{RAW['c2'][1:]}>M2|{RAW['c2'][1:]}>M2|{RAW['c3'][1:]}"
    )
    written = _split(path, tmp_path / "split", round="mge", fasta=assembly)
    assert written["M2"].read_text() == RAW["c2"] + RAW["c3"]
    # Stitched, each is a record of its own name.
    export_sequences(
        path, out, round="mge", layout="stitched", spacer=0, fasta=assembly, force=True
    )
    assert _records(out.read_text()) == {
        "M1": "".join(_bases("c1", "c2")),
        "M2": "".join(_bases("c2", "c3")),
    }


# ---------------------------------------------------------------------------
# What --unbinned does not stand in for
# ---------------------------------------------------------------------------


def test_unbinned_alone_cannot_hide_an_empty_selection(mapped, tmp_path):
    """Names or genome filters that keep no genome are refused, --unbinned or
    not: writing __unbinned__.fa alone would pass for a selection."""
    path, assembly = mapped
    with pytest.raises(FilterError, match=r"genomes.length > 1Gb  ->  0 of"):
        _split(
            path,
            tmp_path / "a",
            filters=["genomes.length > 1Gb"],
            unbinned=True,
            fasta=assembly,
        )
    with pytest.raises(FilterError, match="1 genome\\(s\\) named by --genomes"):
        _split(
            path,
            tmp_path / "b",
            genomes=["MAG_B"],
            filters=["contigs.length > 3kb"],
            unbinned=True,
            fasta=assembly,
        )
    assert not (tmp_path / "a").exists() and not (tmp_path / "b").exists()


def test_unbinned_alone_cannot_hide_an_empty_round(clustered, tmp_path):
    path, assembly = clustered
    with pytest.raises(FilterError, match="1 cluster\\(s\\) named by --clusters"):
        _split(
            path,
            tmp_path / "a",
            round="final",
            clusters=["F2"],
            filters=["contigs.length >= 2500"],
            unbinned=True,
            fasta=assembly,
        )
    with pytest.raises(FilterError, match=r"clusters.completeness > 99"):
        _split(
            path,
            tmp_path / "b",
            round="final",
            filters=["clusters.completeness > 99"],
            unbinned=True,
            fasta=assembly,
        )


def test_the_unbinned_genome_is_asked_for_with_unbinned(mapped, tmp_path, caplog):
    path, assembly = mapped
    alone = ["genomes.genome == __unbinned__"]
    with pytest.raises(FilterError, match="write its contigs with --unbinned"):
        _split(path, tmp_path / "a", filters=alone, fasta=assembly)
    with caplog.at_level(logging.INFO, logger="metacooler"):
        written = _split(
            path, tmp_path / "b", filters=alone, unbinned=True, fasta=assembly
        )
    assert list(written) == ["__unbinned__"]
    assert "0 genome(s) and __unbinned__" in caplog.text
    with pytest.raises(FilterError, match="keeps nothing"):
        _split(
            path,
            tmp_path / "c",
            filters=[*alone, "contigs.length > 1Gb"],
            unbinned=True,
            fasta=assembly,
        )


def test_only_contig_filters_may_leave_the_unbinned_contigs_alone(mapped, tmp_path):
    path, assembly = mapped
    written = _split(
        path,
        tmp_path / "a",
        filters=["contigs.length < 600"],
        unbinned=True,
        fasta=assembly,
    )
    assert list(written) == ["__unbinned__"]
    assert written["__unbinned__"].read_text() == RAW["c5"]


def test_contig_filters_that_keep_nothing_of_a_round(clustered, tmp_path):
    path, assembly = clustered
    written = _split(
        path,
        tmp_path / "a",
        round="final",
        filters=["contigs.length < 1500"],
        unbinned=True,
        fasta=assembly,
    )
    assert list(written) == ["__unbinned__"]
    with pytest.raises(FilterError, match="keeps nothing"):
        _split(
            path,
            tmp_path / "b",
            round="final",
            filters=["contigs.length > 1Gb"],
            unbinned=True,
            fasta=assembly,
        )


def test_the_summary_counts_the_unbinned_contigs_apart(mapped, tmp_path, caplog):
    path, assembly = mapped
    with caplog.at_level(logging.INFO, logger="metacooler"):
        _split(path, tmp_path / "out", unbinned=True, fasta=assembly)
    assert "Wrote 5 record(s), 10,500 bp, of 2 genome(s) and __unbinned__" in (
        caplog.text
    )
    assert "(3 fasta file(s))" in caplog.text


def test_a_cluster_that_holds_no_contig_is_named(mapped, tmp_path, caplog):
    path, assembly = mapped
    clusters = pd.DataFrame({"round": ["r", "r"], "name": ["empty", "full"]})
    members = pd.DataFrame({"round": ["r"], "cluster": ["full"], "contig": ["c1"]})
    write_clusters(path, ["r"], clusters, members)
    with caplog.at_level(logging.INFO, logger="metacooler"):
        _split(path, tmp_path / "a", round="r", fasta=assembly)
    assert (
        "1 cluster(s) of round 'r' hold no contig: nothing is written of them (empty)"
        in caplog.text
    )
    assert "after --filter" not in caplog.text


# ---------------------------------------------------------------------------
# The order of a stitched record
# ---------------------------------------------------------------------------


def test_a_stitched_cluster_comes_longest_first(mapped, tmp_path):
    """A cluster across genomes (metaTOR's mge): the map holds c4 (in no
    genome) first, then c1 and c3; stitched, c1, c3, c4; as they are, in map
    order."""
    path, assembly = mapped
    clusters = pd.DataFrame({"round": ["mge"], "name": ["MGE_1"]})
    members = pd.DataFrame(
        {"round": "mge", "cluster": "MGE_1", "contig": ["c3", "c4", "c1"]}
    )
    write_clusters(path, ["mge"], clusters, members)
    stitched = _split(
        path, tmp_path / "s", round="mge", layout="stitched", spacer=3, fasta=assembly
    )
    assert stitched["MGE_1"].read_text() == _wrapped(
        ">MGE_1", "NNN".join(_bases("c1", "c3", "c4"))
    )
    raw = _split(path, tmp_path / "r", round="mge", fasta=assembly)
    assert raw["MGE_1"].read_text() == RAW["c4"] + RAW["c1"] + RAW["c3"]
    # A group keeps the order given, stitched too.
    given = _split(
        path,
        tmp_path / "g",
        groups={"g": ["c4", "c3"]},
        layout="stitched",
        fasta=assembly,
    )
    assert given["g"].read_text() == _wrapped(
        ">g", ("N" * 100).join(_bases("c4", "c3"))
    )


def test_stitched_contigs_of_one_length_keep_map_order(tmp_path):
    """In a map laid out genome-then-alpha (a, b, c, d), stitched: b and c
    (3 kb each, in map order), d, a; as they are: a, b, c, d."""
    lengths = {"a": 1000, "b": 3000, "c": 3000, "d": 2000}
    rng = np.random.default_rng(3)
    sequences = {
        n: "".join(rng.choice(list("ACGT"), size=k)) for n, k in lengths.items()
    }
    assembly = tmp_path / "abcd.fa"
    assembly.write_text("".join(f">{n}\n{q}\n" for n, q in sequences.items()))
    pairs = tmp_path / "abcd.pairs"
    pairs.write_text(
        "## pairs format v1.0\n"
        + "".join(f"#chromsize: {c} {n}\n" for c, n in lengths.items())
        + "#columns: readID chrom1 pos1 chrom2 pos2\nr0\ta\t1\tb\t1\n"
    )
    bins = pd.DataFrame(
        {"chrom": list(lengths), "start": 0, "end": list(lengths.values())}
    )
    path = tmp_path / "abcd.metacool"
    from_pairs(
        path,
        bins=bins,
        pairs=pairs,
        contig_genome_map=dict.fromkeys(lengths, "G"),
        contig_ordering="genome-then-alpha",
        ps=False,
    )
    stitched = _split(path, tmp_path / "s", layout="stitched", spacer=0, fasta=assembly)
    order = "".join(sequences[n] for n in "bcda")
    assert stitched["G"].read_text() == _wrapped(">G", order)
    raw = _split(path, tmp_path / "r", fasta=assembly)
    assert raw["G"].read_text() == "".join(f">{n}\n{sequences[n]}\n" for n in "abcd")


# ---------------------------------------------------------------------------
# Names and lengths as the map's creator reads them
# ---------------------------------------------------------------------------


def test_a_space_after_the_header_mark(mapped, tmp_path):
    path, _ = mapped
    text = "".join(raw for key, raw in RAW.items() if key != "c3")
    text += "> c3 spaced\n" + RAW["c3"].split("\n", 1)[1]
    assembly = _write_assembly(tmp_path / "spaced.fa", text)
    written = _split(path, tmp_path / "out", genomes=["MAG_B"], fasta=assembly)
    assert written["MAG_B"].read_text().startswith("> c3 spaced\n")


@pytest.mark.parametrize("counted", ["with", "without"])
def test_trailing_spaces_count_as_create_counted_them(tmp_path, counted):
    """pyfaidx, which create --fasta read the assembly with up to metacooler
    0.6.0, counts a trailing space as a base: a map made so holds the longer
    length; one made from the bases alone (create --fasta now), the shorter.
    Either is the map's contig, written whole; stitched, the bases alone. A
    range of it counts its bases: the map's must be their number."""
    bases = "ACGT" * 25  # 100 bp, in 4 lines of 25 and a space each
    text = ">s1\n" + "".join(bases[i : i + 25] + " \n" for i in range(0, 100, 25))
    assembly = tmp_path / "spaces.fa"
    assembly.write_text(text)
    length = 104 if counted == "with" else 100
    pairs = tmp_path / "s.pairs"
    pairs.write_text(
        f"## pairs format v1.0\n#chromsize: s1 {length}\n"
        "#columns: readID chrom1 pos1 chrom2 pos2\nr0\ts1\t1\ts1\t50\n"
    )
    path = tmp_path / "s.metacool"
    bins = pd.DataFrame({"chrom": ["s1"], "start": [0], "end": [length]})
    from_pairs(path, bins=bins, pairs=pairs, contig_genome_map={"s1": "G"}, ps=False)
    assert _split(path, tmp_path / "raw", fasta=assembly)["G"].read_text() == text
    stitched = _split(path, tmp_path / "st", layout="stitched", fasta=assembly)
    assert stitched["G"].read_text() == _wrapped(">G", bases)
    ranged = tmp_path / "range.fa"
    if counted == "without":
        export_sequences(path, ranged, contigs="s1:10-30", fasta=assembly)
        assert ranged.read_text() == _wrapped(">s1:10-30", bases[10:30])
    else:
        with pytest.raises(ValueError, match=r"s1 \(100 bases in the FASTA, 104"):
            export_sequences(path, ranged, contigs="s1:10-30", fasta=assembly)


# ---------------------------------------------------------------------------
# Compressed and piped assemblies
# ---------------------------------------------------------------------------


def _fifo(path: Path, data: bytes) -> threading.Thread:
    os.mkfifo(path)

    def feed():
        with open(path, "wb") as handle:
            handle.write(data)

    thread = threading.Thread(target=feed, daemon=True)
    thread.start()
    return thread


@pytest.mark.parametrize("compressed", [False, True], ids=["plain", "gzip"])
def test_a_piped_assembly(mapped, tmp_path, compressed):
    path, assembly = mapped
    data = assembly.read_bytes()
    feeder = _fifo(tmp_path / "pipe", gzip.compress(data) if compressed else data)
    scratch = tmp_path / "scratch"
    written = _split(path, tmp_path / "out", fasta=tmp_path / "pipe", temp_dir=scratch)
    feeder.join(timeout=10)
    assert written["MAG_A"].read_text() == RAW["c1"] + RAW["c2"]
    assert scratch.is_dir() and not list(scratch.iterdir())  # created, then emptied


@pytest.mark.parametrize("given", [True, False], ids=["temp-dir", "system"])
def test_a_copy_that_cannot_be_written_names_where(
    mapped, tmp_path, monkeypatch, given
):
    """The copy fails the command, with a message that says where it was
    written and what to do, and names no option: ``create``, metaTOR and
    hicstuff, which call it too, have no ``--temp-dir``."""
    path, assembly = mapped
    packed = tmp_path / "assembly.fa.gz"
    packed.write_bytes(gzip.compress(assembly.read_bytes()))

    def full(source, target, length=0):
        raise OSError(errno.ENOSPC, "No space left on device")

    monkeypatch.setattr(assembly_module.shutil, "copyfileobj", full)
    system = tmp_path / "system"
    system.mkdir()
    monkeypatch.setattr(assembly_module.tempfile, "tempdir", str(system))
    scratch = tmp_path / "scratch" if given else None
    with pytest.raises(OSError, match=r"plain copy of .*No space left") as error:
        _split(path, tmp_path / "out", fasta=packed, temp_dir=scratch)
    message = str(error.value)
    assert error.value.errno == errno.ENOSPC
    assert f"Cannot write the plain copy of {packed} into " in message
    if given:
        assert f"the temporary directory {scratch}: No space left" in message
        assert "give another temporary directory with room for it" in message
    else:
        assert f"the system's temporary directory, {system}: No space" in message
        assert "set TMPDIR to another directory with room for it" in message
    assert "--temp-dir" not in message
    assert not (tmp_path / "out").exists()


def test_a_temporary_directory_that_cannot_hold_the_copy(mapped, tmp_path):
    """A temporary directory that cannot be made is named alike."""
    path, assembly = mapped
    packed = tmp_path / "assembly.fa.gz"
    packed.write_bytes(gzip.compress(assembly.read_bytes()))
    taken = tmp_path / "a-file"
    taken.write_text("not a directory")
    with pytest.raises(OSError, match=r"plain copy of .* into the temporary") as error:
        _split(path, tmp_path / "out", fasta=packed, temp_dir=taken)
    assert f"the temporary directory {taken}: " in str(error.value)


@pytest.mark.parametrize("compressed", [True, False], ids=["gzip", "pipe"])
def test_the_plain_copy_has_no_name(mapped, tmp_path, monkeypatch, compressed):
    """The plain copy of a gzip-compressed or piped assembly is a file that
    has no name, from the moment it is made: a command killed while it reads
    the assembly (SIGKILL, the out-of-memory killer), which no ``finally``
    outlives, leaves nothing of it behind."""
    _, assembly = mapped
    data = assembly.read_bytes()
    if compressed:
        source = tmp_path / "assembly.fa.gz"
        source.write_bytes(gzip.compress(data))
        feeder = None
    else:
        source = tmp_path / "pipe"
        feeder = _fifo(source, data)
    system = tmp_path / "system"
    system.mkdir()
    monkeypatch.setattr(assembly_module.tempfile, "tempdir", str(system))
    with assembly_module._assembly(source, None) as read:
        assert bytes(read[:]) == data
        assert list(system.iterdir()) == []  # nothing named, while it is read
    assert list(system.iterdir()) == []
    if feeder is not None:
        feeder.join(timeout=10)


# ---------------------------------------------------------------------------
# Refusals
# ---------------------------------------------------------------------------


def _text_without(name: str) -> str:
    return "".join(raw for key, raw in RAW.items() if key != name)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        (_text_without("c2"), "1 contig\\(s\\) to write are not in"),
        (
            _text_without("c1") + ">c1\nACGT\n",
            "another length .* c1 \\(4 bases in the FASTA, 4000 in the map\\)",
        ),
        ("".join(RAW.values()) + RAW["c1"], "named by several records .*: c1"),
        ("not a fasta\n" + "".join(RAW.values()), "is not a FASTA file"),
        ("  " + "".join(RAW.values()), "is not a FASTA file"),
        ("", "is not a FASTA file"),
    ],
    ids=["missing", "length", "twice", "text-first", "indented", "empty"],
)
def test_an_assembly_that_is_not_the_maps(mapped, tmp_path, text, message):
    path, _ = mapped
    assembly = _write_assembly(tmp_path / "other.fa", text)
    with pytest.raises(ValueError, match=message):
        _split(path, tmp_path / "out", fasta=assembly)
    assert not (tmp_path / "out").exists()


def test_blank_lines_before_the_first_record(mapped, tmp_path):
    path, _ = mapped
    assembly = _write_assembly(tmp_path / "blank.fa", "\n\n" + "".join(RAW.values()))
    written = _split(path, tmp_path / "out", genomes=["MAG_B"], fasta=assembly)
    assert written["MAG_B"].read_text() == RAW["c3"]


def test_a_broken_gzip_assembly(mapped, tmp_path):
    path, _ = mapped
    broken = tmp_path / "broken.fa.gz"
    broken.write_bytes(gzip.compress(b">c1\nACGT\n" * 50)[:-20])
    with pytest.raises(ValueError, match="Cannot decompress"):
        _split(path, tmp_path / "out", fasta=broken)


def test_every_missing_contig_is_named_or_counted(mapped, tmp_path):
    path, _ = mapped
    assembly = _write_assembly(tmp_path / "x.fa", RAW["xx"])
    with pytest.raises(ValueError, match=r"5 contig.* not in .*: c1, c2, c3, c4, c5\."):
        _split(path, tmp_path / "out", unbinned=True, fasta=assembly)
    assert export_module._shown(list("abcdefgh")) == "a, b, c, d, e and 3 more"


def test_existing_files_need_force(mapped, tmp_path):
    path, assembly = mapped
    out = tmp_path / "out"
    out.mkdir()
    (out / "MAG_A.fa").write_text("old\n")
    (out / "keep.txt").write_text("mine\n")
    with pytest.raises(FileExistsError, match="1 output file\\(s\\) already exist"):
        export_sequences(path, out, split=True, fasta=assembly)
    assert (out / "MAG_A.fa").read_text() == "old\n"
    assert not (out / "MAG_B.fa").exists()

    export_sequences(path, out, split=True, fasta=assembly, force=True)
    assert (out / "MAG_A.fa").read_text() == RAW["c1"] + RAW["c2"]
    assert (out / "keep.txt").read_text() == "mine\n"
    assert sorted(p.name for p in out.iterdir()) == ["MAG_A.fa", "MAG_B.fa", "keep.txt"]


def test_an_output_link_is_an_existing_file(mapped, tmp_path):
    """A link at an output file, dangling or not, is an existing file: refused
    without force, and replaced -- never written through -- with it."""
    path, assembly = mapped
    out = tmp_path / "out"
    out.mkdir()
    mine = tmp_path / "mine.fa"
    mine.write_text("mine\n")
    nowhere = tmp_path / "nowhere.fa"
    (out / "MAG_A.fa").symlink_to(nowhere)
    (out / "MAG_B.fa").symlink_to(mine)
    with pytest.raises(FileExistsError, match="2 output file\\(s\\) already exist"):
        export_sequences(path, out, split=True, fasta=assembly)
    assert (out / "MAG_A.fa").is_symlink() and (out / "MAG_B.fa").is_symlink()

    export_sequences(path, out, split=True, fasta=assembly, force=True)
    assert not (out / "MAG_A.fa").is_symlink()
    assert not (out / "MAG_B.fa").is_symlink()
    assert (out / "MAG_A.fa").read_text() == RAW["c1"] + RAW["c2"]
    assert mine.read_text() == "mine\n"
    assert not nowhere.exists()

    one = tmp_path / "all.fa"
    one.symlink_to(nowhere)
    with pytest.raises(FileExistsError, match="a symbolic link to"):
        export_sequences(path, one, prefix=True, fasta=assembly)
    export_sequences(path, one, prefix=True, fasta=assembly, force=True)
    assert not one.is_symlink()
    assert one.read_text().startswith(">__unbinned__|c4\n")
    assert not nowhere.exists()


def test_one_existing_file_needs_force(mapped, tmp_path):
    path, assembly = mapped
    out = tmp_path / "all.fa"
    out.write_text("old\n")
    with pytest.raises(FileExistsError):
        export_sequences(path, out, fasta=assembly)
    assert out.read_text() == "old\n"
    export_sequences(path, out, fasta=assembly, force=True)
    assert out.read_text().startswith(">c4\n")


def test_an_input_is_never_an_output(mapped, tmp_path):
    path, assembly = mapped
    with pytest.raises(ValueError, match="same file as the input"):
        export_sequences(path, assembly, fasta=assembly, force=True)
    with pytest.raises(ValueError, match="same file as the input"):
        export_sequences(path, path, fasta=assembly, force=True)
    # A genome's file that is the assembly itself.
    inside = assembly.parent / "MAG_A.fa"
    inside.write_text(assembly.read_text())
    with pytest.raises(ValueError, match="same file as the input"):
        export_sequences(path, assembly.parent, split=True, fasta=inside, force=True)
    # The regions read.
    bed = tmp_path / "regions.bed"
    bed.write_text("c1\t0\t10\n")
    with pytest.raises(ValueError, match="same file as the input"):
        export_sequences(path, bed, regions=bed, fasta=assembly, force=True)


def test_an_output_directory_that_is_a_file(mapped, tmp_path):
    path, assembly = mapped
    out = tmp_path / "out"
    out.write_text("")
    with pytest.raises(NotADirectoryError, match="--split"):
        export_sequences(path, out, split=True, fasta=assembly)


def test_a_failed_write_leaves_no_file(mapped, tmp_path, monkeypatch):
    path, assembly = mapped
    out = tmp_path / "out"
    out.mkdir()
    (out / "MAG_A.fa").write_text("old\n")

    def broken(handle, records, source):
        handle.write(b">partial\n")
        raise KeyboardInterrupt

    monkeypatch.setattr(export_module, "_write_fasta", broken)
    with pytest.raises(KeyboardInterrupt):
        export_sequences(path, out, split=True, fasta=assembly, force=True)
    assert sorted(p.name for p in out.iterdir()) == ["MAG_A.fa"]
    assert (out / "MAG_A.fa").read_text() == "old\n"


@pytest.mark.parametrize(
    ("groups", "kwargs", "error", "message"),
    [
        ({"g": ["c1", "cX"]}, {}, KeyError, "not contigs of"),
        ({"g": ["c1", "c1"]}, {}, ValueError, "more than once: c1"),
        ({"g": []}, {}, ValueError, "has no contig"),
        ({"g": "c1"}, {}, ValueError, "not one text"),
        ({"": ["c1"]}, {}, ValueError, "needs a name"),
        ({}, {}, ValueError, "groups is empty"),
        (["c1"], {}, ValueError, "maps the name of each group"),
        ({"a/b": ["c1"]}, {}, ValueError, "Cannot name a file after 'a/b'"),
        ({"a b": ["c1"]}, {"layout": "stitched"}, ValueError, "first whitespace"),
        ({"__unbinned__": ["c1"]}, {"unbinned": True}, ValueError, "rename it"),
        ({"g": ["c1"]}, {"genomes": ["MAG_A"]}, ValueError, "cannot be combined"),
        ({"g": ["c1"]}, {"round": "r"}, ValueError, "cannot be combined"),
        (
            {"g": ["c1"]},
            {"spacer": -1, "layout": "stitched"},
            ValueError,
            "0 or more",
        ),
        (
            {"g": ["c1"]},
            {"spacer": True, "layout": "stitched"},
            ValueError,
            "number of N",
        ),
        ({"g": ["c1"]}, {"spacer": 7}, ValueError, "give layout='stitched' too"),
        ({"g": ["c1"]}, {"layout": "piled"}, ValueError, "layout is one of"),
        ({"g": ["c1"]}, {"layout": "scaffolds"}, ValueError, "scaffolds of genomes"),
        ({"Bin": ["c1"], "bin": ["c2"]}, {}, ValueError, "where case is ignored"),
    ],
)
def test_groups_and_arguments_that_are_refused(
    mapped, tmp_path, groups, kwargs, error, message
):
    path, assembly = mapped
    with pytest.raises(error, match=message):
        export_sequences(
            path, tmp_path / "out", split=True, groups=groups, fasta=assembly, **kwargs
        )


def test_a_record_name_written_twice_to_one_file(mapped, tmp_path):
    """A stitched group named like a contig written as it is: one file
    cannot hold both."""
    path, assembly = mapped
    with pytest.raises(ValueError, match=r"1 record name\(s\) .* more than once"):
        export_sequences(
            path,
            tmp_path / "all.fa",
            groups={"c4": ["c1", "c2"]},
            layout="stitched",
            unbinned=True,
            fasta=assembly,
        )
    written = _split(
        path,
        tmp_path / "out",
        groups={"c4": ["c1", "c2"]},
        layout="stitched",
        unbinned=True,
        fasta=assembly,
    )
    # In no group: c4, c5, then c3, in map order.
    assert written["__unbinned__"].read_text() == RAW["c4"] + RAW["c5"] + RAW["c3"]


def test_a_group_name_with_a_slash_in_one_file(mapped, tmp_path):
    path, assembly = mapped
    out = tmp_path / "all.fa"
    export_sequences(path, out, groups={"a/b": ["c3"]}, prefix=True, fasta=assembly)
    assert out.read_text() == f">a/b|{RAW['c3'][1:]}"


def test_the_lazy_export():
    assert metacooler.export_sequences is export_sequences
    assert not hasattr(metacooler, "write_fasta")


def test_every_file_is_written_before_any_is_renamed(mapped, tmp_path, monkeypatch):
    """Each file is staged as a short ``.sequences-*.tmp`` beside it; the
    renames come once every file is written."""
    path, assembly = mapped
    out = tmp_path / "out"
    seen = []
    replace = os.replace

    def spy(src, dst):
        if not seen:  # every staged file exists at the first rename
            seen.extend(sorted(p.name for p in out.iterdir()))
        replace(src, dst)

    monkeypatch.setattr(export_module.os, "replace", spy)
    export_sequences(path, out, split=True, unbinned=True, fasta=assembly)
    assert len(seen) == 3
    assert all(
        name.startswith(".sequences-") and name.endswith(".tmp") for name in seen
    )
    assert sorted(p.name for p in out.iterdir()) == [
        "MAG_A.fa",
        "MAG_B.fa",
        "__unbinned__.fa",
    ]
    mode = (out / "MAG_A.fa").stat().st_mode & 0o777
    mask = os.umask(0)
    os.umask(mask)
    assert mode == 0o666 & ~mask


def test_a_failure_in_the_second_file_writes_none(mapped, tmp_path, monkeypatch):
    path, assembly = mapped
    out = tmp_path / "out"
    out.mkdir()
    (out / "MAG_B.fa").write_text("old\n")
    write = export_module._write_fasta
    calls = []

    def second_fails(handle, records, source):
        calls.append(records.names[0])
        if len(calls) == 2:
            raise OSError(28, "No space left on device")
        write(handle, records, source)

    monkeypatch.setattr(export_module, "_write_fasta", second_fails)
    with pytest.raises(OSError, match="No space left"):
        export_sequences(path, out, split=True, fasta=assembly, force=True)
    # MAG_A was written, but not renamed: no new file, MAG_B as it was.
    assert sorted(p.name for p in out.iterdir()) == ["MAG_B.fa"]
    assert (out / "MAG_B.fa").read_text() == "old\n"


def test_a_long_name_is_staged_under_a_short_one(mapped, tmp_path):
    path, assembly = mapped
    name = "g" * 252  # 255 bytes with .fa: the longest file name
    written = _split(path, tmp_path / "out", groups={name: ["c3"]}, fasta=assembly)
    assert written[name].name == name + ".fa"
    assert written[name].read_text() == RAW["c3"]


def test_names_that_differ_by_case_alone_go_to_one_file(mapped, tmp_path):
    path, assembly = mapped
    out = tmp_path / "all.fa"
    export_sequences(
        path, out, groups={"Bin": ["c1"], "bin": ["c2"]}, prefix=True, fasta=assembly
    )
    assert out.read_text() == f">Bin|{RAW['c1'][1:]}>bin|{RAW['c2'][1:]}"


def test_one_file_in_a_new_directory(mapped, tmp_path):
    path, assembly = mapped
    out = tmp_path / "new" / "dir" / "all.fa"
    export_sequences(path, out, genomes="MAG_A", prefix=True, fasta=assembly)
    assert out.read_text().startswith(">MAG_A|c1 desc one\n")


def test_an_output_file_that_is_a_directory(mapped, tmp_path):
    path, assembly = mapped
    (tmp_path / "out" / "MAG_A.fa").mkdir(parents=True)
    with pytest.raises(IsADirectoryError):
        export_sequences(path, tmp_path / "out", split=True, fasta=assembly, force=True)


def test_the_api_takes_one_name_or_filter_as_text(mapped, tmp_path):
    path, assembly = mapped
    assert list(_split(path, tmp_path / "a", genomes="MAG_B", fasta=assembly)) == [
        "MAG_B"
    ]
    one = _split(path, tmp_path / "b", filters="genomes.length > 6kb", fasta=assembly)
    assert list(one) == ["MAG_A"]
    out = tmp_path / "c.fa"
    export_sequences(path, out, contigs="c5", fasta=assembly)
    assert out.read_text() == RAW["c5"]


# ---------------------------------------------------------------------------
# Contigs and ranges of them
# ---------------------------------------------------------------------------


def test_contigs_and_ranges_in_the_order_given(stored, tmp_path):
    """A range is named ``name:start-end``, its bases from start, counted
    from 0, to end, excluded; cooler's ``1k`` and ``name:start-`` read too."""
    out = tmp_path / "some.fa"
    asked = ["c5", "c1:0-10", "c2:1k-1,010", "c4:990-", "c1:10-20"]
    assert export_sequences(stored, out, contigs=asked) == 5
    assert _records(out.read_text()) == {
        "c5": SEQUENCES["c5"],
        "c1:0-10": SEQUENCES["c1"][:10],
        "c2:1000-1010": SEQUENCES["c2"][1000:1010],
        "c4:990-1000": SEQUENCES["c4"][990:],
        "c1:10-20": SEQUENCES["c1"][10:20],
    }
    # From the assembly, a range of the bases alone; a contig as it is there.
    given = tmp_path / "given.fa"
    export_sequences(stored, given, contigs=["c1:0-10", "c5"], fasta=_assembly(stored))
    assert given.read_text() == _wrapped(">c1:0-10", SEQUENCES["c1"][:10]) + RAW["c5"]


def _assembly(path: Path) -> Path:
    """The assembly of the map, beside it."""
    return _write_assembly(path.with_name("assembly.fa"))


@pytest.mark.parametrize(
    ("asked", "error", "message"),
    [
        (["c1:10-10"], ValueError, r"The range 'c1:10-10' is empty"),
        (["c1:20-10"], ValueError, r"Cannot read the range 'c1:20-10'"),
        (["c1:0-4001"], ValueError, r"passes the end of c1, of 4,000 bp"),
        (["c1:10"], ValueError, r"Cannot read the range 'c1:10'"),
        (["c1:a-b"], ValueError, r"Cannot read the range 'c1:a-b'"),
        (["zz", "zz:0-10", "c1"], KeyError, r"Not contigs of .*: zz, zz:0-10"),
    ],
    ids=["empty", "reversed", "past", "no-end", "words", "unknown"],
)
def test_ranges_that_are_refused(stored, tmp_path, asked, error, message):
    with pytest.raises(error, match=message):
        export_sequences(stored, tmp_path / "x.fa", contigs=asked)
    assert not (tmp_path / "x.fa").exists()


def test_the_map_reads_ranges_too(stored):
    sequences = MetaCooler(stored).sequences
    assert sequences is not None
    assert sequences.fetch(["c2:5-9", "c5", "c1:3990-"]) == {
        "c2:5-9": SEQUENCES["c2"][5:9],
        "c5": SEQUENCES["c5"],
        "c1:3990-": SEQUENCES["c1"][3990:],
    }
    assert sequences.fetch("c3:0-4") == {"c3:0-4": SEQUENCES["c3"][:4]}
    assert sequences.fetch([]) == {}
    with pytest.raises(ValueError, match="is empty"):
        sequences.fetch("c3:4-4")


def test_genomes_and_filters_select_whole_contigs(stored, tmp_path):
    out = tmp_path / "some.fa"
    export_sequences(stored, out, genomes="MAG_A", filters="contigs.length < 3500")
    assert _records(out.read_text()) == {"c2": SEQUENCES["c2"]}
    # Names choose, filters narrow.
    export_sequences(
        stored, out, genomes="MAG_B", contigs="c5", prefix=True, force=True
    )
    assert list(_records(out.read_text())) == ["__unbinned__|c5", "MAG_B|c3"]
    cases: list[dict[str, Any]] = [{"contigs": "c1:0-10"}, {"scaffolds": "sA"}]
    for named in cases:
        with pytest.raises(ValueError, match="select whole contigs"):
            export_sequences(stored, tmp_path / "x.fa", genomes="MAG_A", **named)


def test_contigs_named_after_their_genome(stored, tmp_path):
    out = tmp_path / "some.fa"
    export_sequences(
        stored, out, contigs=["c5", "c1:0-10"], scaffolds="sB:0-5", prefix=True
    )
    assert _records(out.read_text()) == {
        "__unbinned__|c5": SEQUENCES["c5"],
        "MAG_A|c1:0-10": SEQUENCES["c1"][:10],
        "MAG_B|sB:0-5": SEQUENCES["c3"][:5],
    }


def test_a_name_given_twice_with_other_bases_is_refused(stored, tmp_path):
    """A scaffold may have the name of a contig: one file cannot hold both."""
    pieces = pd.DataFrame({"scaffold": ["c3"], "contig": ["c3"], "end": [500]})
    write_scaffolds(stored, pieces)
    with pytest.raises(ValueError, match="the name of another one, but not its"):
        export_sequences(stored, tmp_path / "x.fa", contigs="c3", scaffolds="c3")
    # The same bases twice are written once.
    out = tmp_path / "same.fa"
    export_sequences(stored, out, contigs=["c3:0-500"], scaffolds=["c3", "c3:0-500"])
    assert _records(out.read_text()) == {
        "c3:0-500": SEQUENCES["c3"][:500],
        "c3": SEQUENCES["c3"][:500],
    }


# ---------------------------------------------------------------------------
# Regions of a BED file
# ---------------------------------------------------------------------------

BED = (
    "# regions\n"
    "track name=regions\n"
    "browser position c1:1-10\n"
    "\n"
    "c1\t0\t10\n"
    "c2\t5\t15\tr2\t0\t-\n"
    "sA\t2995\t3010\tr3\t0\t+\n"
    "sA\t2995\t3010\tr4\t0\t-\n"
    "c3\t0\t20\tr5\t0\t.\n"
    "c1\t0\t10\n"
)


@pytest.mark.parametrize("compressed", [False, True], ids=["plain", "gzip"])
def test_the_regions_of_a_bed_file(stored, tmp_path, compressed):
    """Each region a record ``name:start-end``, ``(+)`` or ``(-)`` after it
    on a strand, ``-`` reverse-complemented; on a scaffold, across its pieces
    and gaps. One given twice is written once."""
    bed = tmp_path / ("regions.bed.gz" if compressed else "regions.bed")
    bed.write_bytes(gzip.compress(BED.encode()) if compressed else BED.encode())
    out = tmp_path / "regions.fa"
    assert export_sequences(stored, out, regions=bed) == 5
    across = SCAFFOLDS["sA"][2995:3010]
    assert across == (
        SEQUENCES["c2"][2995:] + "N" * 5 + _reverse_complement(SEQUENCES["c1"][595:600])
    )
    assert _records(out.read_text()) == {
        "c1:0-10": SEQUENCES["c1"][:10],
        "c2:5-15(-)": _reverse_complement(SEQUENCES["c2"][5:15]),
        "sA:2995-3010(+)": across,
        "sA:2995-3010(-)": _reverse_complement(across),
        "c3:0-20": SEQUENCES["c3"][:20],
    }
    # From the assembly, the same bases.
    given = tmp_path / "given.fa"
    export_sequences(stored, given, regions=bed, fasta=_assembly(stored))
    assert given.read_text() == out.read_text()


def test_regions_follow_the_contigs_and_scaffolds(stored, tmp_path):
    bed = tmp_path / "regions.bed"
    bed.write_text("sB\t0\t3\tr\t0\t-\n")
    out = tmp_path / "all.fa"
    export_sequences(stored, out, contigs="c5:0-3", scaffolds="sB:0-3", regions=bed)
    assert list(_records(out.read_text())) == ["c5:0-3", "sB:0-3", "sB:0-3(-)"]


def test_a_reversed_region_of_a_scaffold_moves_its_gaps(stored, tmp_path):
    """Reverse-complemented, the N before a piece come after it: a region
    that starts in a gap ends in it."""
    bed = tmp_path / "regions.bed"
    bed.write_text("sA\t3002\t3008\tr\t0\t-\nsA\t3001\t3004\tr\t0\t-\n")
    out = tmp_path / "gap.fa"
    export_sequences(stored, out, regions=bed)
    assert _records(out.read_text()) == {
        "sA:3002-3008(-)": _reverse_complement(SCAFFOLDS["sA"][3002:3008]),
        "sA:3001-3004(-)": "NNN",
    }


@pytest.mark.parametrize(
    ("text", "error", "message"),
    [
        ("c1\t0\n", ValueError, "line 1: a BED line has three tab-separated"),
        ("c1 0 10\n", ValueError, "line 1: a BED line has three tab-separated"),
        ("#\nc1\tx\t10\n", ValueError, "line 2: its start and end are whole"),
        ("c1\t10\t10\n", ValueError, "the region 10-10 is empty"),
        ("c1\t-5\t10\n", ValueError, "the region -5-10 is empty"),
        ("c1\t0\t10\tr\t0\t*\n", ValueError, r"its strand is \+, - or \., not '\*'"),
        ("# nothing\n\n", ValueError, "holds no region"),
        ("zz\t0\t10\nyy\t0\t1\n", KeyError, r"Not contigs or scaffolds of .*: yy, zz"),
        ("c1\t0\t10\nc1\t5\t4001\n", ValueError, r"line 2, c1:5-4001"),
        ("sB\t0\t1001\n", ValueError, r"1 region\(s\) of .* pass the end"),
    ],
    ids=[
        "two-fields",
        "spaces",
        "words",
        "empty",
        "negative",
        "strand",
        "none",
        "unknown",
        "past",
        "past-scaffold",
    ],
)
def test_regions_that_are_refused(stored, tmp_path, text, error, message):
    bed = tmp_path / "regions.bed"
    bed.write_text(text)
    with pytest.raises(error, match=message):
        export_sequences(stored, tmp_path / "x.fa", regions=bed)
    assert not (tmp_path / "x.fa").exists()


def test_regions_of_a_map_without_scaffolds(mapped, tmp_path):
    path, assembly = mapped
    bed = tmp_path / "regions.bed"
    bed.write_text("sA\t0\t10\n")
    with pytest.raises(KeyError, match=r"Not contigs of .*: sA"):
        export_sequences(path, tmp_path / "x.fa", regions=bed, fasta=assembly)


def test_a_region_on_a_name_of_a_contig_and_a_scaffold(stored, tmp_path):
    pieces = pd.DataFrame({"scaffold": ["c3"], "contig": ["c3"], "end": [500]})
    write_scaffolds(stored, pieces)
    bed = tmp_path / "regions.bed"
    bed.write_text("c3\t0\t10\n")
    with pytest.raises(ValueError, match="both a contig and a scaffold"):
        export_sequences(stored, tmp_path / "x.fa", regions=bed)


# ---------------------------------------------------------------------------
# Where they are written
# ---------------------------------------------------------------------------


def test_the_standard_output(stored, capsysbinary):
    assert export_sequences(stored, contigs=["c5", "c1:0-10"]) == 2
    written = capsysbinary.readouterr().out.decode()
    assert written == _wrapped(">c5", SEQUENCES["c5"]) + _wrapped(
        ">c1:0-10", SEQUENCES["c1"][:10]
    )


def test_a_stream(stored, tmp_path):
    stream = io.BytesIO()
    export_sequences(stored, stream, contigs="c4:0-5")
    assert stream.getvalue() == f">c4:0-5\n{SEQUENCES['c4'][:5]}\n".encode()
    # A .2bit file where the stream is: its index written last, there.
    stream = io.BytesIO(b"head")
    stream.seek(4)
    export_sequences(stored, stream, contigs=["c5", "c2"], format="2bit")
    assert stream.tell() == len(stream.getvalue())
    out = tmp_path / "out.2bit"
    out.write_bytes(stream.getvalue()[4:])
    assert _read_twobit(out) == {
        "c5": SEQUENCES["c5"],
        "c2": SEQUENCES["c2"],
    }


class _Pipe(io.BytesIO):
    def seekable(self) -> bool:
        return False


def test_a_2bit_file_needs_to_go_back(stored, tmp_path):
    with pytest.raises(ValueError, match="whose index is written last"):
        export_sequences(stored, _Pipe(), format="2bit")
    with pytest.raises(ValueError, match="whose index is written last"):
        export_sequences(stored, object(), format="2bit")  # ty: ignore[invalid-argument-type]
    with pytest.raises(ValueError, match="give it \\(-o\\)"):
        export_sequences(stored, split=True)
    with pytest.raises(ValueError, match="format must be fasta or 2bit"):
        export_sequences(stored, tmp_path / "x", format="bam")


def test_2bit_files_of_genomes_and_scaffolds(stored, tmp_path):
    out = tmp_path / "genomes"
    export_sequences(
        stored, out, split=True, layout="stitched", spacer=3, format="2bit"
    )
    assert sorted(p.name for p in out.iterdir()) == ["MAG_A.2bit", "MAG_B.2bit"]
    assert _read_twobit(out / "MAG_A.2bit") == {"MAG_A": "NNN".join(_bases("c1", "c2"))}
    scaffolds = tmp_path / "scaffolds.2bit"
    export_sequences(stored, scaffolds, layout="scaffolds", genomes="MAG_A")
    assert _read_twobit(scaffolds) == {
        "sA": SCAFFOLDS["sA"],
        "c1:0-100": SEQUENCES["c1"][:100],
        "c1:600-4000": SEQUENCES["c1"][600:],
    }


def test_a_2bit_name_is_255_bytes_at_most(stored, tmp_path):
    name = "g" * 256
    with pytest.raises(ValueError, match="255 bytes at most"):
        export_sequences(
            stored,
            tmp_path / "x.2bit",
            groups={name: ["c1"]},
            layout="stitched",
        )


def test_a_2bit_file_of_more_than_4_gib(stored, tmp_path, monkeypatch):
    monkeypatch.setattr(export_module, "_TWOBIT_LIMIT", 1_000)
    with pytest.raises(ValueError, match="would pass 4 GiB"):
        export_sequences(stored, tmp_path / "x.2bit")
    assert not (tmp_path / "x.2bit").exists()


@pytest.mark.parametrize("batch", [1_000, 61, 4])
def test_batches_of_any_size_write_the_same_files(stored, tmp_path, monkeypatch, batch):
    """Bases are read and written a batch at a time: a record of more than
    a batch is cut, a piece reverse-complemented from its end, a .2bit record
    encoded in parts and its runs joined where they were cut."""
    bed = tmp_path / "regions.bed"
    bed.write_text("sA\t100\t3400\tr\t0\t-\nc1\t7\t3999\tr\t0\t-\n")
    jobs: dict[str, dict[str, Any]] = {
        "contigs.fa": {},
        "contigs.2bit": {},
        "scaffolds.fa": {"layout": "scaffolds", "unbinned": True},
        "scaffolds.2bit": {"layout": "scaffolds", "unbinned": True},
        "stitched.2bit": {"layout": "stitched", "spacer": 9},
        "regions.fa": {"regions": bed},
        "regions.2bit": {"regions": bed},
    }
    expected = {}
    for name, kwargs in jobs.items():
        export_sequences(stored, tmp_path / f"whole-{name}", **kwargs)
        expected[name] = (tmp_path / f"whole-{name}").read_bytes()
    monkeypatch.setattr(export_module, "_BATCH_BASES", batch)
    monkeypatch.setattr(sequences_module, "_BATCH_BASES", batch)
    for name, kwargs in jobs.items():
        export_sequences(stored, tmp_path / f"cut-{name}", **kwargs)
        assert (tmp_path / f"cut-{name}").read_bytes() == expected[name], name


def test_long_records_of_runs_and_case(tmp_path, monkeypatch):
    """Runs of N and of lower case that go on across the parts of a long
    .2bit record are one run."""
    bases = "acgt" * 30 + "N" * 50 + "ACGTN" * 20 + "nnnnacgtNN" + "ACGT" * 7
    assembly = tmp_path / "runs.fa"
    assembly.write_text(f">r1\n{bases}\n>r2\nACGTNNNNnnnn\n")
    pairs = tmp_path / "runs.pairs"
    pairs.write_text(
        "## pairs format v1.0\n"
        f"#chromsize: r1 {len(bases)}\n#chromsize: r2 12\n"
        "#columns: readID chrom1 pos1 chrom2 pos2\nx\tr1\t1\tr2\t1\n"
    )
    path = tmp_path / "runs.metacool"
    from_pairs(
        path,
        pairs=pairs,
        contig_genome_map={"r1": "G", "r2": "G"},
        fasta=assembly,
        ps=False,
    )
    whole = tmp_path / "whole.2bit"
    export_sequences(path, whole)
    assert _read_twobit(whole) == {"r1": bases, "r2": "ACGTNNNNnnnn"}
    for batch in (7, 8, 13):
        monkeypatch.setattr(export_module, "_BATCH_BASES", batch)
        cut = tmp_path / f"cut-{batch}.2bit"
        export_sequences(path, cut)
        assert cut.read_bytes() == whole.read_bytes(), batch


def test_a_map_without_bases(mapped, tmp_path):
    path, assembly = mapped
    with pytest.raises(ValueError, match="holds no sequences: give the assembly"):
        export_sequences(path, tmp_path / "x.fa")
    write_sequences(path, assembly, bases=False)
    with pytest.raises(ValueError, match="the md5s of its contigs alone: give"):
        export_sequences(path, tmp_path / "x.fa")
    # The assembly then gives the bases, checked against the md5s.
    export_sequences(path, tmp_path / "x.fa", contigs="c2:0-10", fasta=assembly)
    assert (tmp_path / "x.fa").read_text() == _wrapped(">c2:0-10", SEQUENCES["c2"][:10])


def test_what_the_arguments_name_goes_together(stored, tmp_path):
    out = tmp_path / "x.fa"
    cases: list[dict[str, Any]] = [
        {"contigs": "c1", "split": True},
        {"scaffolds": "sA", "layout": "stitched"},
        {"regions": tmp_path / "r.bed", "unbinned": True},
        {"contigs": "c1", "round": "r"},
    ]
    for kwargs in cases:
        with pytest.raises(ValueError, match="name the records to write"):
            export_sequences(stored, out, **kwargs)


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------


def test_cli_writes_the_files(mapped, tmp_path):
    path, assembly = mapped
    out = tmp_path / "out"
    result = CliRunner().invoke(
        cli,
        [
            "sequences",
            "export",
            str(path),
            "--fasta",
            str(assembly),
            "--split",
            "-o",
            str(out),
            "-q",
        ],
    )
    assert result.exit_code == 0, result.output
    assert (out / "MAG_A.fa").read_text() == RAW["c1"] + RAW["c2"]


def test_cli_writes_to_the_standard_output(stored):
    result = CliRunner().invoke(
        cli, ["sequences", "export", str(stored), "--contigs", "c5,c1:0-3", "-q"]
    )
    assert result.exit_code == 0, result.output
    assert (
        result.stdout_bytes
        == (
            _wrapped(">c5", SEQUENCES["c5"]) + _wrapped(">c1:0-3", SEQUENCES["c1"][:3])
        ).encode()
    )


def test_cli_with_every_option(clustered, tmp_path):
    path, assembly = clustered
    out = tmp_path / "all.fa"
    args = [
        "sequences",
        "export",
        str(path),
        "--fasta",
        str(assembly),
        "-o",
        str(out),
        "--round",
        "final",
        "--clusters",
        "F1,F2",
        "--filter",
        "clusters.completeness >= 50",
        "--unbinned",
        "--layout",
        "stitched",
        "--spacer",
        "200",
        "--prefix",
        "--format",
        "fasta",
        "--temp-dir",
        str(tmp_path / "scratch"),
    ]
    result = CliRunner().invoke(cli, args)
    assert result.exit_code == 0, result.output
    assert out.read_text().startswith(">F1\n")
    assert f">__unbinned__|{RAW['c4'][1:]}" in out.read_text()
    again = CliRunner().invoke(cli, args)
    assert again.exit_code == 1
    assert "already exists" in flat(again.output)
    assert CliRunner().invoke(cli, [*args, "-f"]).exit_code == 0


def test_cli_ranges_regions_and_scaffolds(stored, tmp_path):
    bed = tmp_path / "regions.bed"
    bed.write_text("c2\t5\t15\tr\t0\t-\n")
    out = tmp_path / "out.fa"
    result = CliRunner().invoke(
        cli,
        [
            "sequences",
            "export",
            str(stored),
            "--contigs",
            "c1:0-10",
            "--scaffolds",
            "sB",
            "--regions",
            str(bed),
            "-o",
            str(out),
        ],
    )
    assert result.exit_code == 0, result.output
    assert list(_records(out.read_text())) == ["c1:0-10", "sB", "c2:5-15(-)"]


def test_cli_refusals(clustered, tmp_path):
    path, assembly = clustered
    base = ["sequences", "export", str(path), "--fasta", str(assembly)]
    out = ["-o", str(tmp_path / "o")]
    spacer = CliRunner().invoke(cli, [*base, *out, "--spacer", "10"])
    assert spacer.exit_code == 2
    assert "add --layout stitched" in flat(spacer.output)
    split = CliRunner().invoke(cli, [*base, "--split"])
    assert split.exit_code == 2
    assert "give it with -o" in flat(split.output)
    table = CliRunner().invoke(cli, [*base, *out, "--filter", "bins.start > 1"])
    assert table.exit_code == 2
    assert "unknown table 'bins'" in flat(table.output)
    missing = CliRunner().invoke(cli, [*base, *out, "--round", "nope"])
    assert missing.exit_code == 1
    assert "is not a clustering round" in flat(missing.output)
    layout = CliRunner().invoke(cli, [*base, *out, "--layout", "piled"])
    assert layout.exit_code == 2


def test_other_commands_refuse_a_clusters_filter(mapped):
    path, _ = mapped
    result = CliRunner().invoke(
        cli, ["dump", str(path), "-t", "genomes", "--filter", "clusters.length > 1"]
    )
    assert result.exit_code == 2
    assert "only 'sequences export --round' reads" in flat(result.output)


def test_the_export_filter_reads_the_clusters_table():
    from metacooler.cli.cmd_sequences import sequences_export
    from metacooler.filters import TABLES_WITH_CLUSTERS

    (option,) = [p for p in sequences_export.params if p.name == "filters"]
    callback = option.callback
    assert isinstance(callback, functools.partial)
    assert callback.keywords["tables"] == TABLES_WITH_CLUSTERS


def test_the_fasta_command_is_gone():
    result = CliRunner().invoke(cli, ["fasta", "--help"])
    assert result.exit_code == 2
    assert "No such command 'fasta'" in flat(result.output)
