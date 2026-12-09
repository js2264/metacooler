"""Results, labels and fingerprints of /genomes (docs/format.md#results-and-labels,
docs/format.md#fingerprints).

A column a tool or a user adds to /genomes is a result, computed from the
genome's contigs, unless ``annotate --label`` makes it a label. Every writer
of /genomes stores the fingerprint of each genome's contigs next to its
values; ``reassign`` empties the results of a genome whose contigs it changes
and keeps its labels; and a reader of a map whose row was written for other
contigs than its genome holds now hides that row's results, with a warning.
"""

from __future__ import annotations

import hashlib
import logging
import shutil
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pytest
from _cli_output import flat
from click.testing import CliRunner

import metacooler
from metacooler.api import MetaCooler
from metacooler.cli.main import cli
from metacooler.fingerprints import contig_hashes, genome_fingerprints
from metacooler.io.annotate import annotate
from metacooler.io.columns import blanked, check_genomes, is_label
from metacooler.io.create import from_pairs
from metacooler.io.dump import dump_table
from metacooler.io.merge import merge
from metacooler.io.reassign import _not_carried_by_regroup, reassign
from metacooler.ops.binnify import binnify
from metacooler.ops.qc import qc
from metacooler.qc import QC_GENOME_COLUMNS, is_qc_column
from metacooler.schema import (
    Layout,
    MetaCoolerFormatError,
    check,
    ordered_columns,
    reserved_columns,
    validate,
)

LENGTHS = {
    "a1": 2_000,
    "a2": 4_000,
    "a3": 3_000,
    "b1": 1_000,
    "b2": 3_000,
    "c1": 2_000,
    "u1": 1_000,
}
ASSIGNMENT = {
    "a1": "MAG_A",
    "a2": "MAG_A",
    "a3": "MAG_A",
    "b1": "MAG_B",
    "b2": "MAG_B",
    "c1": "MAG_C",
    "u1": "__unbinned__",
}
#: a3 moves from MAG_A to MAG_B.
MOVED = {**ASSIGNMENT, "a3": "MAG_B"}


def _write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def _genome_table(path: Path, rows: dict[str, dict[str, object]]) -> Path:
    """A genomes table: one row per genome, its columns from *rows*."""
    columns = list(next(iter(rows.values())))
    lines = [
        "\t".join(["genome_name", *columns]),
        *("\t".join([g, *(str(v[c]) for c in columns)]) for g, v in rows.items()),
    ]
    return _write(path, "\n".join(lines) + "\n")


def _assignment_table(path: Path, assignment: dict[str, str]) -> Path:
    rows = "".join(f"{c}\t{g}\n" for c, g in assignment.items())
    return _write(path, "contig_name\tgenome_name\n" + rows)


def _map(path: Path) -> Path:
    """A map with three MAGs, its contacts drawn at random, a result
    (completeness) and a label (sample)."""
    pairs = path.with_suffix(".pairs")
    rng = np.random.default_rng(7)
    names = list(LENGTHS)
    rows = []
    for i in range(1200):
        a, b = (names[int(k)] for k in rng.integers(len(names), size=2))
        rows.append(
            f"r{i}\t{a}\t{rng.integers(1, LENGTHS[a])}\t{b}\t"
            f"{rng.integers(1, LENGTHS[b])}\n"
        )
    pairs.write_text(
        "## pairs format v1.0\n"
        + "".join(f"#chromsize: {c} {n}\n" for c, n in LENGTHS.items())
        + "#columns: readID chrom1 pos1 chrom2 pos2\n"
        + "".join(rows)
    )
    from_pairs(path, binsize=500, pairs=pairs, contig_genome_map=ASSIGNMENT, ps=False)
    table = _genome_table(
        path.parent / "genomes.tsv",
        {
            "MAG_A": {"completeness": 91.5, "sample": "gut"},
            "MAG_B": {"completeness": 72.0, "sample": "gut"},
            "MAG_C": {"completeness": 55.0, "sample": "soil"},
        },
    )
    annotate(path, genomes_table=table, labels=["sample"], inplace=True)
    return path


@pytest.fixture(scope="module")
def built(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The map, built once: tests copy it."""
    return _map(tmp_path_factory.mktemp("columns") / "map.metacool")


@pytest.fixture
def mapped(built: Path, tmp_path: Path) -> Path:
    path = tmp_path / "map.metacool"
    shutil.copy(built, path)
    return path


def _genomes(path: Path | str) -> pd.DataFrame:
    return MetaCooler(path).genomes.set_index("name")


def _empty(value: object) -> bool:
    return bool(pd.isna(value)) or value == ""


def _move_behind_metacoolers_back(path: Path, *, sizes: bool = True) -> None:
    """What a tool that writes the map without metacooler may do: move a3
    from MAG_A to MAG_B in /contigs/genome_id (relabelling: the contigs stay
    where they are), and count the genomes' sizes again when *sizes* says
    so, but leave their fingerprints and results as they were."""
    with h5py.File(path, "r+") as f:
        names = [n.decode() for n in f["genomes"]["name"][()]]
        contig_names = [n.decode() for n in f["contigs"]["name"][()]]
        ids = f["contigs"]["genome_id"][()]
        ids[contig_names.index("a3")] = names.index("MAG_B")
        f["contigs"]["genome_id"][...] = ids
        f.attrs["contig-ordering"] = "custom"
        if sizes:
            lengths = f["contigs"]["length"][()]
            bins = np.diff(f["indexes"]["chrom_offset"][()])
            n = len(names)
            f["genomes"]["length"][...] = np.bincount(ids, lengths, minlength=n)
            f["genomes"]["n_contigs"][...] = np.bincount(ids, minlength=n)
            f["genomes"]["n_bins"][...] = np.bincount(ids, bins, minlength=n)


# ---------------------------------------------------------------------------
# Fingerprints
# ---------------------------------------------------------------------------


def _hash(name: str) -> int:
    return int.from_bytes(hashlib.sha256(name.encode()).digest()[:8], "little")


def test_a_contigs_hash_is_the_head_of_the_sha256_of_its_name():
    assert contig_hashes(["a1", b"b2"]).tolist() == [_hash("a1"), _hash("b2")]
    assert contig_hashes(np.array([b"a1"], dtype="S4")).tolist() == [_hash("a1")]
    assert contig_hashes([]).dtype == np.uint64


def test_a_fingerprint_is_the_xor_of_the_hashes_of_a_genomes_contigs():
    names = ["a1", "a2", "b1"]
    fingerprints = genome_fingerprints(names, [0, 0, 2], 3)
    assert fingerprints.dtype == np.uint64
    assert fingerprints.tolist() == [_hash("a1") ^ _hash("a2"), 0, _hash("b1")]
    # A function of the set alone: the order the contigs are stored in does
    # not change it.
    again = genome_fingerprints(names[::-1], [2, 0, 0], 3)
    assert again.tolist() == fingerprints.tolist()
    assert metacooler.genome_fingerprints is genome_fingerprints


@pytest.mark.parametrize(
    ("ids", "match"),
    [([0, 0], "3 contig name.s. but 2 genome id"), ([0, 1, 5], "not one of the 3")],
)
def test_a_fingerprint_needs_a_genome_for_each_contig(ids, match):
    with pytest.raises(ValueError, match=match):
        genome_fingerprints(["a", "b", "c"], ids, 3)


def test_every_writer_of_genomes_stores_their_fingerprints(built: Path, tmp_path):
    mc = MetaCooler(built)
    expected = genome_fingerprints(
        mc.contigs["name"], mc.contigs["genome_id"], len(mc.genomes)
    )
    with h5py.File(built, "r") as f:
        stored = f["genomes"]["fingerprint"][()]
    assert stored.dtype == np.uint64
    assert stored.tolist() == expected.tolist()
    assert mc.genomes["fingerprint"].tolist() == expected.tolist()
    validate(built, full=True)
    # A re-grouping writes them for the genomes' new contigs.
    moved = tmp_path / "moved.metacool"
    reassign(built, _assignment_table(tmp_path / "a.tsv", MOVED), moved)
    after = MetaCooler(moved)
    assert after.genomes["fingerprint"].tolist() == (
        genome_fingerprints(
            after.contigs["name"], after.contigs["genome_id"], len(after.genomes)
        ).tolist()
    )
    assert after.stale_genomes == []


# ---------------------------------------------------------------------------
# The order of the columns
# ---------------------------------------------------------------------------


def test_metacoolers_columns_come_first(mapped: Path):
    qc(mapped, store=True)
    with h5py.File(mapped, "r") as f:
        stored = list(f["genomes"])
        contigs = list(f["contigs"])
    assert stored == [
        "name",
        "length",
        "n_contigs",
        "n_bins",
        "fingerprint",
        *QC_GENOME_COLUMNS,
        "completeness",
        "sample",
    ]
    assert contigs[:3] == ["name", "length", "genome_id"]
    assert list(MetaCooler(mapped).genomes.columns) == stored
    assert ordered_columns("contigs", ["x", "genome_id", "name"]) == [
        "name",
        "genome_id",
        "x",
    ]
    with pytest.raises(ValueError, match="'genomes' or 'contigs'"):
        reserved_columns("bins")


def test_a_reader_lists_metacoolers_columns_first_whatever_the_file_says(
    mapped: Path,
):
    """A map written before the order was fixed lists a user's column first."""
    with h5py.File(mapped, "r+") as f:
        genomes = f["genomes"]
        for name in ["completeness", "sample", "name", "length", "n_contigs"]:
            genomes.move(name, f"{name}.tmp")
            genomes.move(f"{name}.tmp", name)
    assert list(MetaCooler(mapped).genomes.columns[:5]) == [
        "name",
        "length",
        "n_contigs",
        "n_bins",
        "fingerprint",
    ]


# ---------------------------------------------------------------------------
# Labels
# ---------------------------------------------------------------------------


def test_annotate_makes_the_columns_it_names_labels(built: Path):
    mc = MetaCooler(built)
    assert mc.labels == ["sample"]
    with h5py.File(built, "r") as f:
        assert is_label(f["genomes"]["sample"])
        assert not is_label(f["genomes"]["completeness"])
        assert not f["genomes"]["completeness"].attrs
    assert mc.metadata["annotate"][-1]["labels"] == ["genomes.sample"]


def test_a_column_the_map_holds_is_made_a_label_without_a_table(mapped: Path):
    annotate(mapped, labels=["genomes.completeness"], inplace=True)
    mc = MetaCooler(mapped)
    assert mc.labels == ["completeness", "sample"]
    assert mc.metadata["annotate"][-1]["labels"] == ["genomes.completeness"]
    # Already one: nothing is written.
    before = mc.metadata
    annotate(mapped, labels=["completeness"], inplace=True)
    assert MetaCooler(mapped).metadata == before


def test_a_label_whose_values_are_replaced_stays_a_label(mapped: Path, tmp_path):
    table = _genome_table(tmp_path / "g.tsv", {"MAG_A": {"sample": "lake"}})
    annotate(mapped, genomes_table=table, replace=True, inplace=True)
    mc = MetaCooler(mapped)
    assert mc.labels == ["sample"]
    assert mc.genomes.set_index("name").at["MAG_A", "sample"] == "lake"


def test_a_label_dropped_and_added_again_is_a_result(mapped: Path, tmp_path):
    annotate(mapped, drop=["genomes.sample"], inplace=True)
    table = _genome_table(tmp_path / "g.tsv", {"MAG_A": {"sample": "lake"}})
    annotate(mapped, genomes_table=table, inplace=True)
    assert MetaCooler(mapped).labels == []


@pytest.mark.parametrize(
    ("labels", "match"),
    [
        (["contigs.gc"], "is a /contigs column"),
        (["length"], "metacooler keeps these columns"),
        (["qc_inter_genome"], "metacooler keeps these columns"),
        (["nope"], "cannot make 'nope' a label: no such column"),
    ],
)
def test_a_label_is_a_column_of_genomes(mapped: Path, labels, match):
    with pytest.raises(ValueError, match=match):
        annotate(mapped, labels=labels, inplace=True)


def test_annotate_label_on_the_command_line(mapped: Path, tmp_path):
    table = _genome_table(tmp_path / "g.tsv", {"MAG_A": {"colour": "red"}})
    result = CliRunner().invoke(
        cli,
        [
            "annotate",
            str(mapped),
            "--genomes",
            str(table),
            "--label",
            "colour",
            "--inplace",
        ],
    )
    assert result.exit_code == 0, result.output
    assert MetaCooler(mapped).labels == ["sample", "colour"]
    result = CliRunner().invoke(cli, ["annotate", str(mapped), "--inplace"])
    assert result.exit_code != 0
    assert "pass --genomes, --contigs, --drop, --label or --aggregate" in flat(
        result.output
    )


def test_annotate_with_nothing_to_do_says_what_it_takes(mapped: Path):
    with pytest.raises(ValueError, match="columns to drop, labels, or aggregates"):
        annotate(mapped, inplace=True)


def test_validate_refuses_a_label_that_is_not_a_boolean(mapped: Path):
    with h5py.File(mapped, "r+") as f:
        f["genomes"]["sample"].attrs["label"] = "yes"
    with pytest.raises(MetaCoolerFormatError, match="must be a boolean"):
        validate(mapped, full=True)


def test_validate_refuses_a_fingerprint_that_is_not_uint64(mapped: Path):
    with h5py.File(mapped, "r+") as f:
        values = f["genomes"]["fingerprint"][()].astype(np.int64)
        del f["genomes"]["fingerprint"]
        f["genomes"]["fingerprint"] = values
    with pytest.raises(MetaCoolerFormatError, match="must hold uint64 values"):
        validate(mapped, full=True)


# ---------------------------------------------------------------------------
# Writers: results emptied, labels kept
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("layout", ["keep", "auto"])
def test_reassign_empties_the_results_of_the_genomes_whose_contigs_change(
    built: Path, tmp_path: Path, layout: Layout, caplog: pytest.LogCaptureFixture
):
    out = tmp_path / "out.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(
            built, _assignment_table(tmp_path / "a.tsv", MOVED), out, layout=layout
        )
    genomes = _genomes(out)
    assert _empty(genomes.at["MAG_A", "completeness"])
    assert _empty(genomes.at["MAG_B", "completeness"])
    assert genomes.at["MAG_C", "completeness"] == 55.0
    assert genomes["sample"].to_dict() == {
        "__unbinned__": "",
        "MAG_A": "gut",
        "MAG_B": "gut",
        "MAG_C": "soil",
    }
    assert MetaCooler(out).labels == ["sample"]
    assert (
        "Emptied the result(s) completeness of 2 genome(s) whose contigs changed: "
        "'MAG_A', 'MAG_B'"
    ) in caplog.text
    validate(out, full=True)


def test_a_regrouping_keeps_the_labels(built: Path):
    """The label attribute is no attribute a re-grouping loses."""
    assert not any(
        "label" in dropped for dropped in _not_carried_by_regroup(MetaCooler(built))
    )


def test_a_genomes_table_gives_reassign_the_genomes_metadata(
    built: Path, tmp_path: Path
):
    table = _genome_table(tmp_path / "g.tsv", {"MAG_A": {"checkm": 1}})
    out = tmp_path / "out.metacool"
    reassign(
        built,
        _assignment_table(tmp_path / "a.tsv", MOVED),
        out,
        genomes_table=table,
    )
    mc = MetaCooler(out)
    assert "sample" not in mc.genomes.columns
    assert mc.labels == []


def test_binnify_keeps_the_labels(built: Path, tmp_path: Path):
    out = tmp_path / "coarse.metacool"
    binnify(built, out, binsize=1000)
    assert MetaCooler(out).labels == ["sample"]
    genome_level = tmp_path / "genomes.metacool"
    binnify(built, genome_level, binsize=1000, level="genome")
    mc = MetaCooler(genome_level)
    assert mc.labels == ["sample"]
    # The ligated genomes are the contigs: none of metacooler's own genome
    # columns passes for contig metadata.
    assert "fingerprint" not in mc.contigs.columns
    assert mc.stale_genomes == []


# ---------------------------------------------------------------------------
# Readers: what no longer describes its genome is not shown
# ---------------------------------------------------------------------------


def test_a_reader_hides_the_results_of_a_genome_whose_contigs_changed(
    mapped: Path, caplog: pytest.LogCaptureFixture
):
    qc(mapped, store=True)
    _move_behind_metacoolers_back(mapped)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        mc = MetaCooler(mapped)
        genomes = mc.genomes.set_index("name")
    assert mc.stale_genomes == ["MAG_A", "MAG_B"]
    assert _empty(genomes.at["MAG_A", "completeness"])
    assert _empty(genomes.at["MAG_B", QC_GENOME_COLUMNS[0]])
    assert genomes.at["MAG_C", "completeness"] == 55.0
    assert genomes.at["MAG_A", "sample"] == "gut"
    assert (
        "2 genome(s) hold other contigs than their /genomes row was written for "
        "('MAG_A', 'MAG_B')"
    ) in caplog.text
    assert genomes["fingerprint"].tolist() == (
        genome_fingerprints(
            mc.contigs["name"], mc.contigs["genome_id"], len(mc.genomes)
        ).tolist()
    )
    # metacooler check reports them; validate does not refuse the map.
    (row,) = [r for r in check(mapped) if r.name == "genome rows"]
    assert not row.ok
    assert "2 genome(s) hold other contigs" in row.detail
    validate(mapped, full=True)


def test_a_writer_of_the_reader_view_writes_the_hidden_results_empty(
    mapped: Path, tmp_path: Path
):
    """reassign carries what the reader shows: the stale results, emptied,
    and fresh fingerprints, which hold."""
    _move_behind_metacoolers_back(mapped)
    out = tmp_path / "out.metacool"
    reassign(mapped, _assignment_table(tmp_path / "a.tsv", MOVED), out, layout="keep")
    genomes = _genomes(out)
    assert _empty(genomes.at["MAG_A", "completeness"])
    assert genomes.at["MAG_C", "completeness"] == 55.0
    assert MetaCooler(out).stale_genomes == []
    assert all(r.ok for r in check(out) if r.name == "genome rows")


def test_annotate_writes_the_genomes_as_a_reader_reads_them(
    mapped: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    """A result annotate gives a stale genome is shown: the run empties its
    other results and writes its fingerprint again."""
    _move_behind_metacoolers_back(mapped)
    table = _genome_table(
        tmp_path / "checkm.tsv",
        {
            "MAG_A": {"contamination": 1.5},
            "MAG_B": {"contamination": 2.5},
            "MAG_C": {"contamination": 0.5},
        },
    )
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        annotate(mapped, genomes_table=table, inplace=True)
    assert "Emptied the column(s) completeness, qc_" in caplog.text
    assert (
        "of 2 genome(s) that hold other contigs than they were computed from: "
        "'MAG_A', 'MAG_B'"
    ) in caplog.text
    mc = MetaCooler(mapped)
    assert mc.stale_genomes == []
    genomes = mc.genomes.set_index("name")
    assert genomes.at["MAG_A", "contamination"] == 1.5
    assert _empty(genomes.at["MAG_A", "completeness"])
    assert genomes.at["MAG_C", "completeness"] == 55.0
    assert genomes.at["MAG_A", "sample"] == "gut"
    assert mc.labels == ["sample"]
    assert all(r.ok for r in check(mapped) if r.name == "genome rows")


def test_qc_store_writes_the_genomes_as_a_reader_reads_them(mapped: Path):
    _move_behind_metacoolers_back(mapped)
    qc(mapped, store=True)
    mc = MetaCooler(mapped)
    assert mc.stale_genomes == []
    genomes = mc.genomes.set_index("name")
    assert not _empty(genomes.at["MAG_A", QC_GENOME_COLUMNS[0]])
    assert _empty(genomes.at["MAG_A", "completeness"])
    assert genomes.at["MAG_C", "completeness"] == 55.0


def test_merge_writes_the_genomes_as_a_reader_reads_them(mapped: Path, tmp_path: Path):
    _move_behind_metacoolers_back(mapped)
    other = tmp_path / "other.metacool"
    shutil.copy(mapped, other)
    out = tmp_path / "merged.metacool"
    merge([mapped, other], out)
    mc = MetaCooler(out)
    assert mc.stale_genomes == []
    genomes = mc.genomes.set_index("name")
    assert _empty(genomes.at["MAG_B", "completeness"])
    assert genomes.at["MAG_C", "completeness"] == 55.0


def test_merge_copies_the_tables_but_their_qc_columns(mapped: Path, tmp_path: Path):
    """merge copies /genomes and /contigs column by column, but their QC
    columns: the order of the columns, the labels and the attributes of the
    groups as they were. Copied whole and then trimmed, a /genomes of more
    than 8 columns made HDF5 1.12 (h5py 3.8 and 3.9) fail to copy /contigs
    next, and crash a later write."""

    def columns(f: h5py.File) -> dict[str, list[str]]:
        return {
            table: [column for column in f[table] if not is_qc_column(table, column)]
            for table in ("genomes", "contigs")
        }

    with h5py.File(mapped, "r+") as f:
        f["genomes"].attrs["note"] = "kept"
        expected = columns(f)
    assert len(expected["genomes"]) > 6
    other = tmp_path / "other.metacool"
    shutil.copy(mapped, other)
    out = tmp_path / "merged.metacool"
    merge([mapped, other], out)
    with h5py.File(out, "r") as f:
        assert columns(f) == expected
        assert f["genomes"].attrs["note"] == "kept"
        assert is_label(f["genomes"]["sample"])
    assert MetaCooler(out).labels == ["sample"]


def test_annotate_stores_the_fingerprints_an_older_map_lacks(
    mapped: Path, tmp_path: Path
):
    with h5py.File(mapped, "r+") as f:
        del f["genomes"]["fingerprint"]
    annotate(mapped, labels=["completeness"], inplace=True)
    with h5py.File(mapped, "r") as f:
        assert list(f["genomes"])[:5] == [
            "name",
            "length",
            "n_contigs",
            "n_bins",
            "fingerprint",
        ]
    mc = MetaCooler(mapped)
    assert mc.genomes["fingerprint"].tolist() == (
        genome_fingerprints(
            mc.contigs["name"], mc.contigs["genome_id"], len(mc.genomes)
        ).tolist()
    )
    assert mc.labels == ["completeness", "sample"]


def test_a_reader_counts_the_sizes_from_the_contigs(
    mapped: Path, caplog: pytest.LogCaptureFixture
):
    _move_behind_metacoolers_back(mapped, sizes=False)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        genomes = _genomes(mapped)
    assert genomes.at["MAG_A", "n_contigs"] == 2
    assert genomes.at["MAG_B", "n_contigs"] == 3
    assert genomes.at["MAG_A", "length"] == 6_000
    assert (
        "the sizes /genomes stores for 2 genome(s) are not what their contigs "
        "count ('MAG_A', 'MAG_B')"
    ) in caplog.text
    # validate, which every writer runs on what it writes, refuses them.
    with pytest.raises(MetaCoolerFormatError):
        validate(mapped, full=True)


def test_a_map_without_fingerprints_is_checked_by_its_sizes(mapped: Path):
    with h5py.File(mapped, "r+") as f:
        del f["genomes"]["fingerprint"]
    assert MetaCooler(mapped).stale_genomes == []
    assert "fingerprint" not in MetaCooler(mapped).genomes.columns
    _move_behind_metacoolers_back(mapped, sizes=False)
    assert MetaCooler(mapped).stale_genomes == ["MAG_A", "MAG_B"]


def test_a_genome_grouped_map_whose_contigs_are_not_grouped_is_read_as_custom(
    mapped: Path, caplog: pytest.LogCaptureFixture
):
    _move_behind_metacoolers_back(mapped)
    with h5py.File(mapped, "r+") as f:
        f.attrs["contig-ordering"] = "genome-then-alpha"
    mc = MetaCooler(mapped)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        contig_ids = mc.genome_contig_ids("MAG_B")
    names = mc.contigs["name"].to_numpy()[contig_ids].tolist()
    assert sorted(names) == ["a3", "b1", "b2"]
    assert "it is read as a map in a custom order" in caplog.text


def test_check_genomes_leaves_a_table_whose_ids_are_out_of_range_alone():
    stored = pd.DataFrame({"name": ["G"], "length": [10], "n_contigs": [1]})
    checked = check_genomes(
        stored,
        contig_names=["c"],
        genome_ids=[3],
        contig_lengths=[10],
        contig_bins=[1],
    )
    assert checked.table.equals(stored)
    assert not checked.stale.any()


def test_blanked_empties_numbers_and_text():
    assert np.isnan(blanked(np.array([1, 2]), np.array([1]))).tolist() == [
        False,
        True,
    ]
    assert blanked(
        np.array(["x", "y"], dtype=object), np.array([True, False])
    ).tolist() == ["", "y"]
    unchanged = np.array([1, 2])
    assert blanked(unchanged, np.array([], dtype=np.int64)) is not None
    assert blanked(unchanged, np.zeros(2, dtype=bool)).dtype == unchanged.dtype


def test_dump_leaves_the_fingerprint_out(built: Path, tmp_path: Path):
    out = tmp_path / "genomes.tsv"
    dump_table(built, "genomes", header=True, out=out)
    header = out.read_text().splitlines()[0].split("\t")
    assert header[:4] == ["genome", "length", "n_contigs", "n_bins"]
    assert "fingerprint" not in header
