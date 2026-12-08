"""Derived columns of /genomes and /contigs (docs/format.md#derived-columns).

A tool declares the columns it computes from the map derived, with
``annotate(depends_on=..., tool=...)``; ``MetaCooler.derived_columns`` reads
the declarations back; ``validate`` checks them; and the writers that change
what a derived column was computed from drop it, while those that only move
the rows carry it, its attributes included.
"""

from __future__ import annotations

import logging
import shutil
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pytest
from _cli_output import flat
from click.testing import CliRunner

from metacooler.api import MetaCooler
from metacooler.cli.main import cli
from metacooler.io.annotate import annotate
from metacooler.io.clusters import write_clusters
from metacooler.io.columns import (
    DerivedColumn,
    check_column_depends,
    check_tool,
    declare,
    derived_columns,
    stale_columns,
)
from metacooler.io.create import from_pairs
from metacooler.io.links import write_links
from metacooler.io.merge import merge
from metacooler.io.reassign import _not_carried_by_regroup, reassign
from metacooler.io.weights import store_weights
from metacooler.ops.binnify import binnify
from metacooler.ops.zoomify import zoomify
from metacooler.schema import MetaCoolerFormatError, list_metacoolers, validate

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
SCAFFOLD = "metator scaffold"


def _write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def _contig_table(path: Path, column: str, values) -> Path:
    """A contigs table giving *column* the values *values*, by contig."""
    rows = "".join(f"{c}\t{v}\n" for c, v in zip(LENGTHS, values, strict=True))
    return _write(path, f"contig_name\t{column}\n{rows}")


def _genome_table(path: Path, column: str, values: dict[str, object]) -> Path:
    rows = "".join(f"{g}\t{v}\n" for g, v in values.items())
    return _write(path, f"genome_name\t{column}\n{rows}")


def _map(path: Path) -> Path:
    """A map with three MAGs, its contacts drawn at random, a gc column, and
    the scaffolds of its MAGs, declared derived from the assignment and the
    contacts as metaTOR's are."""
    pairs = path.with_suffix(".pairs")
    rng = np.random.default_rng(5)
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
    tables = path.parent
    gc = _contig_table(tables / "gc.tsv", "gc", [0.1 * (k + 1) for k in range(7)])
    annotate(path, contigs_table=gc, inplace=True)
    scaffolds = _write(
        tables / "scaffolds.tsv",
        "contig_name\tscaffold\tscaffold_rank\n"
        + "".join(
            f"{c}\t{ASSIGNMENT[c]}_s1\t{k}\n"
            for k, c in enumerate(LENGTHS)
            if c != "u1"
        ),
    )
    annotate(
        path,
        contigs_table=scaffolds,
        inplace=True,
        depends_on=["genome_id", "pixels"],
        tool=SCAFFOLD,
    )
    n50 = _genome_table(
        tables / "n50.tsv", "scaffold_N50", {"MAG_A": 9000, "MAG_B": 4000}
    )
    annotate(
        path, genomes_table=n50, inplace=True, depends_on="genome_id", tool=SCAFFOLD
    )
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


#: The derived columns of the map as built.
SCAFFOLDS = ["genomes/scaffold_N50", "contigs/scaffold", "contigs/scaffold_rank"]


def _derived(path: Path | str) -> list[str]:
    return list(MetaCooler(path).derived_columns)


def _columns(path: Path | str, table: str = "contigs") -> list[str]:
    mc = MetaCooler(path)
    return list((mc.contigs if table == "contigs" else mc.genomes).columns)


def _gc_norm(path: Path, tmp_path: Path) -> None:
    """A contig column computed from gc, and a genome column from that."""
    norm = _contig_table(tmp_path / "norm.tsv", "gc_norm", range(7))
    annotate(path, contigs_table=norm, inplace=True, depends_on="contigs/gc")
    mean = _genome_table(tmp_path / "mean.tsv", "gc_mean", {"MAG_A": 1, "MAG_B": 2})
    annotate(path, genomes_table=mean, inplace=True, depends_on="contigs/gc_norm")


# ---------------------------------------------------------------------------
# Declaring them, and reading them back
# ---------------------------------------------------------------------------


def test_annotate_declares_the_columns_it_writes(built: Path):
    validate(built, full=True)
    derived = MetaCooler(built).derived_columns
    assert list(derived) == SCAFFOLDS
    assert derived["contigs/scaffold"] == {
        "table": "contigs",
        "column": "scaffold",
        "depends_on": ["genome_id", "pixels"],
        "tool": SCAFFOLD,
    }
    assert derived["genomes/scaffold_N50"]["depends_on"] == ["genome_id"]
    with h5py.File(built, "r") as f:
        attrs = f["contigs"]["scaffold_rank"].attrs
        assert [
            v.decode() if isinstance(v, bytes) else v for v in attrs["depends_on"]
        ] == [
            "genome_id",
            "pixels",
        ]
        assert attrs["tool"] == SCAFFOLD
        assert not f["contigs"]["gc"].attrs
    entry = MetaCooler(built).metadata["annotate"][-1]
    assert entry["depends_on"] == ["genome_id"]
    assert entry["tool"] == SCAFFOLD
    assert entry["added"] == ["genomes.scaffold_N50"]


def test_the_columns_read_are_copies(built: Path):
    mc = MetaCooler(built)
    mc.derived_columns["contigs/scaffold"]["depends_on"].append("x")
    assert mc.derived_columns["contigs/scaffold"]["depends_on"] == [
        "genome_id",
        "pixels",
    ]


def test_a_map_without_derived_columns(tiny_metacooler: Path):
    assert MetaCooler(tiny_metacooler).derived_columns == {}
    with h5py.File(tiny_metacooler, "r") as f:
        assert derived_columns(f) == {}


def test_a_column_replaced_without_a_declaration_is_metadata(
    mapped: Path, tmp_path: Path
):
    table = _contig_table(tmp_path / "s.tsv", "scaffold", ["x"] * 7)
    annotate(mapped, contigs_table=table, inplace=True, replace=True)
    assert "contigs/scaffold" not in _derived(mapped)
    assert "contigs/scaffold_rank" in _derived(mapped)


def test_a_column_given_its_values_keeps_its_declaration(mapped: Path, tmp_path: Path):
    values = MetaCooler(mapped).contigs.set_index("name")["scaffold_rank"].dropna()
    table = _write(
        tmp_path / "s.tsv",
        "contig_name\tscaffold_rank\n"
        + "".join(f"{c}\t{int(v)}\n" for c, v in values.items()),
    )
    before = mapped.stat().st_mtime_ns
    annotate(mapped, contigs_table=table, inplace=True)
    assert mapped.stat().st_mtime_ns == before
    assert _derived(mapped) == SCAFFOLDS


def test_a_declaration_of_values_held_declares_them_again(
    mapped: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    table = _contig_table(tmp_path / "gc.tsv", "gc", [0.1 * (k + 1) for k in range(7)])
    with caplog.at_level(logging.INFO, logger="metacooler"):
        annotate(
            mapped, contigs_table=table, inplace=True, depends_on="pixels", tool="x"
        )
    assert MetaCooler(mapped).derived_columns["contigs/gc"]["depends_on"] == ["pixels"]
    assert "redeclared contigs.gc" in caplog.text
    assert MetaCooler(mapped).metadata["annotate"][-1]["redeclared"] == ["contigs.gc"]
    # The same declaration again changes nothing.
    before = mapped.stat().st_mtime_ns
    annotate(mapped, contigs_table=table, inplace=True, depends_on="pixels", tool="x")
    assert mapped.stat().st_mtime_ns == before


@pytest.mark.parametrize(
    ("depends_on", "match"),
    [
        (
            "contigs/nope",
            r"got 'contigs/nope'\. Columns they may name: genomes/scaffold_N50, "
            r"contigs/gc, contigs/scaffold, contigs/scaffold_rank\.",
        ),
        ("bins/weight", r"'bins/weight'"),
        ("scaffolds", r"'scaffolds'"),
        ("contigs/length", r"metacooler derives 'contigs/length' itself"),
        ("genomes/n_contigs", r"name 'pixels' or 'genome_id' instead"),
        ("contigs/genome_id", r"metacooler derives 'contigs/genome_id'"),
        # A column is not computed from itself, nor from one the run writes.
        ("contigs/cov", r"'contigs/cov'"),
        ([], r"must name what the columns were computed from"),
    ],
)
def test_what_a_column_cannot_depend_on_is_refused(
    mapped: Path, tmp_path: Path, depends_on, match
):
    table = _contig_table(tmp_path / "cov.tsv", "cov", range(7))
    with pytest.raises(ValueError, match=match):
        annotate(mapped, contigs_table=table, inplace=True, depends_on=depends_on)
    assert "cov" not in _columns(mapped)


def test_a_declaration_without_a_table_or_with_a_tool_alone_is_refused(
    mapped: Path, tmp_path: Path
):
    table = _contig_table(tmp_path / "cov.tsv", "cov", range(7))
    with pytest.raises(ValueError, match="it goes with depends_on"):
        annotate(mapped, contigs_table=table, inplace=True, tool=SCAFFOLD)
    with pytest.raises(ValueError, match="no table was given"):
        annotate(mapped, drop=["contigs.gc"], inplace=True, depends_on="pixels")
    with pytest.raises(ValueError, match="tool must be a non-empty text"):
        annotate(
            mapped, contigs_table=table, inplace=True, depends_on="pixels", tool=" "
        )


def test_an_entry_of_a_collection_is_checked_by_itself(tmp_path: Path, built: Path):
    from metacooler.io.mmetacool import create_mmetacool

    other = tmp_path / "other.metacool"
    shutil.copy(built, other)
    annotate(other, drop=["contigs.gc"], inplace=True)
    collection = tmp_path / "c.mmetacool"
    create_mmetacool(collection, {"one": built, "two": other})
    table = _contig_table(tmp_path / "cov.tsv", "cov", range(7))
    with pytest.raises(ValueError, match=r"entries/two: depends_on entries"):
        annotate(collection, contigs_table=table, inplace=True, depends_on="contigs/gc")


def test_the_checks_name_what_they_take():
    assert check_column_depends("pixels", {}) == ("pixels",)
    assert check_column_depends(
        ["genomes/x", "genome_id", "genomes/x"], {"genomes": ["x"]}
    ) == ("genomes/x", "genome_id")
    assert check_tool(None) is None
    with pytest.raises(ValueError, match="got 3"):
        check_tool(3)
    with pytest.raises(ValueError, match="must name what the columns were computed"):
        check_column_depends([], {})
    many = {"contigs": [f"c{k}" for k in range(12)]}
    with pytest.raises(ValueError, match=r"contigs/c9 \(\+2 more\)"):
        check_column_depends("contigs/nope", many)


def test_a_declaration_written_by_another_writer_is_read(mapped: Path):
    """A single text for depends_on, a tool as bytes: as another writer of
    HDF5 may store them."""
    with h5py.File(mapped, "r+") as f:
        f["contigs"]["gc"].attrs["depends_on"] = "pixels"
        f["contigs"]["gc"].attrs["tool"] = np.bytes_(b"gc-tool")
    validate(mapped, full=False)
    assert MetaCooler(mapped).derived_columns["contigs/gc"] == {
        "table": "contigs",
        "column": "gc",
        "depends_on": ["pixels"],
        "tool": "gc-tool",
    }


# ---------------------------------------------------------------------------
# The command line
# ---------------------------------------------------------------------------


def test_the_command_line_declares_them(mapped: Path, tmp_path: Path):
    table = _contig_table(tmp_path / "cov.tsv", "cov", range(7))
    result = CliRunner().invoke(
        cli,
        [
            "annotate",
            str(mapped),
            "--contigs",
            str(table),
            "--depends-on",
            "pixels,contigs.gc",
            "--tool",
            "my tool",
            "--inplace",
        ],
    )
    assert result.exit_code == 0, result.output
    assert MetaCooler(mapped).derived_columns["contigs/cov"] == {
        "table": "contigs",
        "column": "cov",
        "depends_on": ["pixels", "contigs/gc"],
        "tool": "my tool",
    }


@pytest.mark.parametrize(
    ("args", "match"),
    [
        (["--tool", "x"], "it goes with --depends-on"),
        (["--drop", "contigs.gc", "--depends-on", "pixels"], "pass a table"),
    ],
)
def test_the_command_line_refuses_a_declaration_it_cannot_make(
    mapped: Path, tmp_path: Path, args, match
):
    table = _contig_table(tmp_path / "cov.tsv", "cov", range(7))
    tables = [] if "--drop" in args else ["--contigs", str(table)]
    result = CliRunner().invoke(
        cli, ["annotate", str(mapped), *tables, *args, "--inplace"]
    )
    assert result.exit_code != 0
    assert match in flat(result.output)


# ---------------------------------------------------------------------------
# What validate checks
# ---------------------------------------------------------------------------


def _set(table: str, column: str, name: str, value):
    def edit(f: h5py.File) -> None:
        f[table][column].attrs[name] = value

    return edit


@pytest.mark.parametrize(
    ("edit", "match"),
    [
        (
            _set("contigs", "scaffold", "depends_on", np.array([], dtype="S1")),
            r"/contigs/scaffold attrs\['depends_on'\] must be a list of non-empty",
        ),
        (
            _set("genomes", "scaffold_N50", "depends_on", np.array([1, 2])),
            r"/genomes/scaffold_N50 attrs\['depends_on'\]",
        ),
        (
            _set("contigs", "scaffold", "tool", ""),
            r"/contigs/scaffold attrs\['tool'\] must be a non-empty text",
        ),
        (
            _set("contigs", "gc", "tool", 3),
            r"/contigs/gc attrs\['tool'\] must be a non-empty text, got 3",
        ),
    ],
)
def test_validate_refuses_a_broken_declaration(mapped: Path, edit, match):
    with h5py.File(mapped, "r+") as f:
        edit(f)
    with pytest.raises(MetaCoolerFormatError, match=match):
        validate(mapped, full=False)


def test_one_of_metacoolers_own_columns_is_never_derived(mapped: Path):
    with h5py.File(mapped, "r+") as f:
        declare(f["contigs"]["length"], ["genome_id"], "x")
        declare(f["genomes"]["n_bins"], ["genome_id"], "x")
    validate(mapped, full=True)
    assert _derived(mapped) == SCAFFOLDS
    reassign(mapped, MOVED, inplace=True, layout="keep")
    assert "length" in _columns(mapped)
    assert "n_bins" in _columns(mapped, "genomes")


# ---------------------------------------------------------------------------
# What an edit makes stale
# ---------------------------------------------------------------------------


def test_stale_columns(mapped: Path, tmp_path: Path):
    _gc_norm(mapped, tmp_path)
    with h5py.File(mapped, "r") as f:
        assert stale_columns(f) == {}
        assert list(stale_columns(f, assignment=True)) == SCAFFOLDS
        assert stale_columns(f, pixels=True) == {
            "contigs/scaffold": ["pixels"],
            "contigs/scaffold_rank": ["pixels"],
        }
        # A column computed from a stale column is stale.
        assert stale_columns(f, contig_columns=["gc"]) == {
            "genomes/gc_mean": ["contigs/gc_norm"],
            "contigs/gc_norm": ["contigs/gc"],
        }
        assert (
            stale_columns(
                derived_columns(f), contig_columns=["gc"], keep=["contigs/gc_norm"]
            )
            == {}
        )
        assert stale_columns(f, genome_columns=["scaffold_N50"]) == {}


def test_a_derived_column_knows_its_key():
    column = DerivedColumn("contigs", "scaffold", ("genome_id",))
    assert column.key == "contigs/scaffold"
    assert column.tool is None


# ---------------------------------------------------------------------------
# annotate
# ---------------------------------------------------------------------------


def test_replacing_a_column_drops_what_was_computed_from_it(
    mapped: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    _gc_norm(mapped, tmp_path)
    n_bins = len(MetaCooler(mapped).bins())
    store_weights(
        mapped, "w", np.ones(n_bins), method="x", depends_on="contigs/gc_norm"
    )
    table = _contig_table(tmp_path / "gc.tsv", "gc", [0.5] * 7)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        annotate(mapped, contigs_table=table, inplace=True, replace=True)
    assert _derived(mapped) == SCAFFOLDS
    assert "gc_norm" not in _columns(mapped)
    assert "gc_mean" not in _columns(mapped, "genomes")
    assert "w" not in MetaCooler(mapped).bins().columns
    assert (
        "Dropped the derived column(s) /genomes/gc_mean, /contigs/gc_norm: they were "
        "computed from the column /contigs/gc_norm, the column /contigs/gc, which "
        "this edit changed. Compute them again with the tool that wrote them."
    ) in caplog.text
    assert "Dropped normalization weight(s) 'w'" in caplog.text
    validate(mapped, full=True)


def test_dropping_a_column_drops_what_was_computed_from_it(
    mapped: Path, tmp_path: Path
):
    _gc_norm(mapped, tmp_path)
    annotate(mapped, drop=["contigs.gc"], inplace=True)
    assert _derived(mapped) == SCAFFOLDS


def test_a_column_written_by_the_run_is_what_the_run_says(mapped: Path, tmp_path: Path):
    _gc_norm(mapped, tmp_path)
    both = _write(
        tmp_path / "both.tsv",
        "contig_name\tgc\tgc_norm\n"
        + "".join(f"{c}\t0.5\t{k}\n" for k, c in enumerate(LENGTHS)),
    )
    annotate(mapped, contigs_table=both, inplace=True, replace=True)
    # gc_norm, given by the table, is kept; gc_mean, computed from it, too.
    assert "gc_norm" in _columns(mapped)
    assert "contigs/gc_norm" in _derived(mapped)
    assert "genomes/gc_mean" in _derived(mapped)


def test_a_genome_column_changed_drops_what_was_computed_from_it(
    mapped: Path, tmp_path: Path
):
    tier = _genome_table(tmp_path / "t.tsv", "tier", {"MAG_A": "high"})
    annotate(
        mapped, genomes_table=tier, inplace=True, depends_on="genomes/scaffold_N50"
    )
    n50 = _genome_table(tmp_path / "n50.tsv", "scaffold_N50", {"MAG_A": 1})
    annotate(mapped, genomes_table=n50, inplace=True, replace=True)
    assert "tier" not in _columns(mapped, "genomes")


def test_an_annotated_copy_drops_them_too(mapped: Path, tmp_path: Path):
    _gc_norm(mapped, tmp_path)
    out = tmp_path / "out.metacool"
    annotate(mapped, out, drop=["contigs.gc"])
    assert _derived(out) == SCAFFOLDS
    assert "contigs/gc_norm" in _derived(mapped)


# ---------------------------------------------------------------------------
# reassign
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("inplace", [True, False])
def test_a_relabelling_that_moves_a_contig_drops_those_of_the_assignment(
    mapped: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture, inplace: bool
):
    _gc_norm(mapped, tmp_path)
    out = None if inplace else tmp_path / "out.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(mapped, MOVED, out, inplace=inplace, layout="keep")
    target = mapped if inplace else out
    assert target is not None
    assert _derived(target) == ["genomes/gc_mean", "contigs/gc_norm"]
    assert "scaffold" not in _columns(target)
    assert "scaffold_N50" not in _columns(target, "genomes")
    assert (
        "Dropped the derived column(s) /genomes/scaffold_N50, /contigs/scaffold, "
        "/contigs/scaffold_rank: they were computed from the contig-to-genome "
        "assignment, which this edit changed. Compute them again with "
        "'metator scaffold'."
    ) in caplog.text
    validate(target, full=True)


@pytest.mark.parametrize("inplace", [True, False])
def test_a_relabelling_that_moves_no_contig_keeps_them(
    mapped: Path, tmp_path: Path, inplace: bool
):
    before = MetaCooler(mapped).derived_columns
    out = None if inplace else tmp_path / "out.metacool"
    reassign(mapped, ASSIGNMENT, out, inplace=inplace, layout="keep")
    target = mapped if inplace else out
    assert target is not None
    # /genomes is written anew: its column is declared again.
    assert MetaCooler(target).derived_columns == before
    validate(target, full=True)


def test_a_renamed_genome_is_another_genome(mapped: Path):
    renamed = {c: ("MAG_Z" if g == "MAG_C" else g) for c, g in ASSIGNMENT.items()}
    reassign(mapped, renamed, inplace=True, layout="keep")
    assert _derived(mapped) == []


def test_a_regrouping_that_moves_no_contig_keeps_them(mapped: Path, tmp_path: Path):
    out = tmp_path / "out.metacool"
    reassign(mapped, ASSIGNMENT, out, layout="genome-then-length")
    assert MetaCooler(out).derived_columns == MetaCooler(mapped).derived_columns
    validate(out, full=True)


def test_a_regrouping_that_moves_a_contig_drops_them(mapped: Path, tmp_path: Path):
    _gc_norm(mapped, tmp_path)
    n_bins = len(MetaCooler(mapped).bins())
    store_weights(
        mapped, "w", np.ones(n_bins), method="x", depends_on="contigs/scaffold"
    )
    store_weights(mapped, "v", np.ones(n_bins), method="x", depends_on="contigs/gc")
    out = tmp_path / "out.metacool"
    reassign(mapped, MOVED, out, layout="genome-then-alpha")
    assert _derived(out) == ["genomes/gc_mean", "contigs/gc_norm"]
    bins = MetaCooler(out).bins().columns
    assert "w" not in bins
    assert "v" in bins
    validate(out, full=True)


def test_an_in_place_regrouping_carries_their_attributes(mapped: Path):
    assert _not_carried_by_regroup(MetaCooler(mapped)) == []
    with h5py.File(mapped, "r+") as f:
        f["contigs"]["gc"].attrs["unit"] = "%"
    assert _not_carried_by_regroup(MetaCooler(mapped)) == [
        "the attributes of /contigs/gc (unit)"
    ]
    with h5py.File(mapped, "r+") as f:
        del f["contigs"]["gc"].attrs["unit"]
    reassign(mapped, MOVED, inplace=True, layout="genome-then-alpha")
    assert _derived(mapped) == []


def test_a_genomes_table_replaces_those_of_the_genomes(
    mapped: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    tier = _genome_table(tmp_path / "t.tsv", "tier", {"MAG_A": 1, "MAG_B": 2})
    annotate(mapped, genomes_table=tier, inplace=True)
    labels = _contig_table(tmp_path / "l.tsv", "label", range(7))
    annotate(mapped, contigs_table=labels, inplace=True, depends_on="genomes/tier")
    quality = _genome_table(tmp_path / "q.tsv", "completeness", {"MAG_A": 90})
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(mapped, ASSIGNMENT, inplace=True, layout="keep", genomes_table=quality)
    # No contig moved: the scaffolds of the contigs hold; that of the genomes
    # is not carried, as no column of the source genomes is, and the labels,
    # computed from one, go.
    assert _derived(mapped) == ["contigs/scaffold", "contigs/scaffold_rank"]
    assert "label" not in _columns(mapped)
    assert (
        "Dropped the derived column(s) /genomes/scaffold_N50: the genomes take "
        "their metadata from the genomes table. Compute them again with "
        "'metator scaffold'."
    ) in caplog.text
    assert "computed from the column /genomes/tier" in caplog.text
    validate(mapped, full=True)


def test_a_round_gives_the_genomes_their_metadata(mapped: Path):
    write_clusters(
        mapped,
        ["bins"],
        pd.DataFrame({"round": ["bins"] * 3, "name": ["MAG_A", "MAG_B", "MAG_C"]}),
        pd.DataFrame(
            {
                "round": ["bins"] * 6,
                "cluster": ["MAG_A"] * 3 + ["MAG_B"] * 2 + ["MAG_C"],
                "contig": ["a1", "a2", "a3", "b1", "b2", "c1"],
            }
        ),
    )
    reassign(mapped, round="bins", inplace=True, layout="keep")
    assert _derived(mapped) == ["contigs/scaffold", "contigs/scaffold_rank"]


def test_links_and_weights_of_a_column_dropped_go_with_it(mapped: Path):
    n_bins = len(MetaCooler(mapped).bins())
    store_weights(
        mapped, "w", np.ones(n_bins), method="x", depends_on="contigs/scaffold"
    )
    write_links(
        mapped,
        "near",
        pd.DataFrame({"source": ["a1"], "target": ["b1"]}),
        ends=("contigs", "contigs"),
        depends_on="contigs/scaffold_rank",
    )
    reassign(mapped, MOVED, inplace=True, layout="keep")
    mc = MetaCooler(mapped)
    assert "w" not in mc.bins().columns
    assert mc.link_sets == {}


# ---------------------------------------------------------------------------
# merge, binnify, zoomify
# ---------------------------------------------------------------------------


def test_a_merge_drops_those_of_the_contacts(
    mapped: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    twin = tmp_path / "twin.metacool"
    shutil.copy(mapped, twin)
    out = tmp_path / "merged.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([str(mapped), str(twin)], out)
    assert _derived(out) == ["genomes/scaffold_N50"]
    assert "computed from the contacts, which this edit changed" in caplog.text
    validate(out, full=True)


def test_a_rebinning_by_contig_keeps_them(mapped: Path, tmp_path: Path):
    out = tmp_path / "coarse.metacool"
    binnify(mapped, out, 1000)
    assert MetaCooler(out).derived_columns == MetaCooler(mapped).derived_columns


def test_a_rebinning_by_genome_keeps_those_of_the_genomes(mapped: Path, tmp_path: Path):
    out = tmp_path / "genomes.metacool"
    binnify(mapped, out, 1000, level="genome")
    assert _derived(out) == ["genomes/scaffold_N50"]
    # The genomes' column describes the ligated genomes too, as metadata.
    assert "scaffold_N50" in _columns(out)


def test_every_level_of_a_zoomified_map_keeps_them(mapped: Path, tmp_path: Path):
    out = tmp_path / "zoom.mmetacool"
    zoomify(mapped, out, resolutions="500,1000,2000")
    for entry in list_metacoolers(out):
        assert _derived(f"{out}::{entry}") == SCAFFOLDS
