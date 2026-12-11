"""Scaffolds: the scaffolds of a map's genomes (docs/format.md#scaffolds).

A tool stores them with ``write_scaffolds`` (``metacooler scaffolds add``
those of an AGP file); ``MetaCooler.scaffolds`` reads them back, the genomes
and contigs named, but not those whose digests say their units changed;
``validate`` checks them; ``export_scaffolds`` writes them as AGP and
``export_sequences`` their sequences;
and the writers that make a map from a map carry the scaffolds of each genome
that keeps its contigs, and drop the others, or all of them when what they
were found from changed.
"""

from __future__ import annotations

import gzip
import io
import json
import logging
import re
import shutil
from pathlib import Path
from typing import Any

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
from metacooler.io import scaffolds as io_scaffolds
from metacooler.io.annotate import annotate
from metacooler.io.export import export_sequences
from metacooler.io.merge import merge
from metacooler.io.mmetacool import create_mmetacool
from metacooler.io.reassign import _not_carried_by_regroup, reassign
from metacooler.io.scaffolds import (
    PIECE_COLUMNS,
    Scaffolds,
    carry_scaffolds,
    drop_scaffolds,
    drop_stale_scaffolds,
    export_scaffolds,
    read_agp,
    read_scaffolds,
    scaffolds_digest,
    stale_scaffolds,
    write_scaffolds,
)
from metacooler.io.staging import MapChangedError, staged_edit
from metacooler.io.weights import store_weights
from metacooler.ops.binnify import binnify
from metacooler.ops.zoomify import zoomify
from metacooler.schema import MetaCoolerFormatError, link_end_digest, validate

#: Two scaffolds of MAG_A (one circular), one of MAG_B, which cuts b2; MAG_C
#: has none. Given in another order than the genomes'.
PIECES = pd.DataFrame(
    {
        "scaffold": ["sA1", "sA1", "sB1", "sA2", "sB1"],
        "contig": ["a2", "a1", "b1", "a3", "b2"],
        "start": [0, 0, 0, 0, 100],
        "end": [4000, 2000, 1000, 3000, 3000],
        "orientation": ["+", "-", "+", "?", "-"],
    }
)
#: The tool's own table: a status per genome, a scaffolded one or not.
GENOMES = pd.DataFrame(
    {
        "genome": ["MAG_C", "MAG_A"],
        "status": ["SKIPPED", "OK"],
        "reason": ["one contig", ""],
    }
)
TOOL = {"tool": "metator scaffolds", "version": "1.0"}

#: Contigs of MAG_A and MAG_C.
SPREAD = ["a1", "a2", "c1"]

#: Every contig of a genome, a scaffold each: MAG_A of 4000, 3000, 2000 bp.
SINGLETONS = pd.DataFrame(
    {"scaffold": ["x1", "x2", "x3"], "contig": ["a1", "a2", "a3"]}
)


@pytest.fixture(scope="module")
def built(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A map with the scaffolds of two of its genomes, built once: tests copy
    it."""
    path = _map(tmp_path_factory.mktemp("scaffolds") / "map.metacool")
    write_scaffolds(
        path,
        PIECES,
        circular=["sA2"],
        genomes=GENOMES,
        gap=6,
        parameters=TOOL,
        depends_on="pixels",
    )
    return path


@pytest.fixture
def scaffolded(built: Path, tmp_path: Path) -> Path:
    path = tmp_path / "map.metacool"
    shutil.copy(built, path)
    return path


def _rows(path: Path | str) -> dict[str, int]:
    """The row of each contig of a map."""
    names = MetaCooler(path).contigs["name"].astype(str)
    return {name: row for row, name in enumerate(names)}


def _names(path: Path | str) -> list[str]:
    """The scaffolds of a map, by name, in their order."""
    scaffolds = MetaCooler(path).scaffolds
    return [] if scaffolds is None else scaffolds.sequences["name"].tolist()


def _held(path: Path | str) -> Scaffolds:
    """The scaffolds of a map that holds some."""
    scaffolds = MetaCooler(path).scaffolds
    assert scaffolds is not None
    return scaffolds


def _pieces(path: Path | str) -> set[tuple]:
    """The pieces of a map's scaffolds, by name: one tuple per piece."""
    return set(_held(path).pieces.itertuples(index=False))


# ---------------------------------------------------------------------------
# Storing them, and reading them back
# ---------------------------------------------------------------------------


def test_scaffolds_are_stored_and_read_back(built: Path):
    validate(built, full=True)
    scaffolds = MetaCooler(built).scaffolds
    assert isinstance(scaffolds, Scaffolds)
    # In the order of the genomes, the order given within one.
    assert scaffolds.sequences.to_dict("list") == {
        "name": ["sA1", "sA2", "sB1"],
        "genome": ["MAG_A", "MAG_A", "MAG_B"],
        "length": [6006, 3000, 3906],
        "n_pieces": [2, 1, 2],
        "circular": [False, True, False],
    }
    assert scaffolds.pieces.to_dict("list") == {
        "scaffold": ["sA1", "sA1", "sA2", "sB1", "sB1"],
        "contig": ["a2", "a1", "a3", "b1", "b2"],
        "start": [0, 0, 0, 0, 100],
        "end": [4000, 2000, 3000, 1000, 3000],
        "orientation": [1, -1, 0, 1, -1],
        "gap": [0, 6, 0, 0, 6],
    }
    assert scaffolds.contigs.to_dict("list") == {
        "contig": ["a2", "a1", "a3", "b1", "b2"],
        "genome": ["MAG_A", "MAG_A", "MAG_A", "MAG_B", "MAG_B"],
        "scaffold": ["sA1", "sA1", "sA2", "sB1", "sB1"],
        "rank": [1, 2, 3, 1, 2],
        "orientation": [1, -1, 0, 1, -1],
    }
    genomes = scaffolds.genomes
    assert genomes["genome"].tolist() == ["MAG_A", "MAG_B", "MAG_C"]
    assert genomes["n_scaffolds"].tolist() == [2, 1, 0]
    assert genomes["length"].tolist() == [9006, 3906, 0]
    assert genomes["n50"].tolist() == [6006, 3906, pd.NA]
    assert genomes["largest"].tolist() == [6006, 3906, pd.NA]
    assert genomes["n_circular"].tolist() == [1, 0, 0]
    # The tool's own columns, missing for a genome it reports nothing of.
    assert genomes["status"].tolist()[::2] == ["OK", "SKIPPED"]
    assert genomes["reason"].tolist()[::2] == ["", "one contig"]
    assert genomes[["status", "reason"]].iloc[1].isna().all()
    assert scaffolds.depends_on == ["genome_id", "pixels"]
    assert scaffolds.parameters == TOOL

    rows = _rows(built)
    with h5py.File(built, "r") as f:
        group = f["scaffolds"]
        assert list(group) == ["sequences", "pieces", "genomes"]
        assert group["sequences/genome_id"][()].tolist() == [1, 1, 2]
        assert group["sequences/circular"].dtype == bool
        assert group["pieces/scaffold_id"][()].tolist() == [0, 0, 1, 2, 2]
        assert group["pieces/contig_id"][()].tolist() == [
            rows[name] for name in ("a2", "a1", "a3", "b1", "b2")
        ]
        assert group["pieces/orientation"].dtype == np.int8
        assert group["genomes/genome_id"][()].tolist() == [1, 3]
        assert json.loads(group.attrs["digests"]) == {
            end: link_end_digest(f, end) for end in ("contigs", "genomes")
        }


def test_the_scaffolds_read_are_copies(built: Path):
    mc = MetaCooler(built)
    scaffolds = mc.scaffolds
    assert scaffolds is not None
    scaffolds.sequences.loc[0, "name"] = "other"
    scaffolds.parameters["tool"] = "other"
    scaffolds.depends_on.append("other")
    again = mc.scaffolds
    assert again is not None
    assert again.sequences["name"].tolist() == ["sA1", "sA2", "sB1"]
    assert again.parameters == TOOL
    assert again.depends_on == ["genome_id", "pixels"]


def test_a_map_without_scaffolds(tmp_path: Path):
    path = _map(tmp_path / "bare.metacool")
    assert MetaCooler(path).scaffolds is None
    with h5py.File(path, "r") as f:
        assert read_scaffolds(f) is None
        assert stale_scaffolds(f, pixels=True) == []
        assert scaffolds_digest(f, ()) == ""
    assert drop_scaffolds(path) is False


def test_read_scaffolds_reads_the_names_itself(built: Path):
    with h5py.File(built, "r") as f:
        scaffolds = read_scaffolds(f)
    assert scaffolds is not None
    assert scaffolds.pieces.equals(_held(built).pieces)


def test_the_defaults_take_whole_contigs(scaffolded: Path):
    write_scaffolds(
        scaffolded,
        pd.DataFrame({"scaffold": ["s", "s", "t"], "contig": ["b2", "b3", "c1"]}),
        circular="t",
        gap=10,
    )
    scaffolds = _held(scaffolded)
    assert scaffolds.pieces.to_dict("list") == {
        "scaffold": ["s", "s", "t"],
        "contig": ["b2", "b3", "c1"],
        "start": [0, 0, 0],
        "end": [3000, 2000, 2000],
        "orientation": [0, 0, 0],
        "gap": [0, 10, 0],
    }
    assert scaffolds.sequences["circular"].tolist() == [False, True]
    assert scaffolds.sequences["length"].tolist() == [5010, 2000]
    # They replace the map's: the tool's table and parameters with them.
    assert scaffolds.depends_on == ["genome_id"]
    assert scaffolds.parameters == {}
    assert scaffolds.genomes["genome"].tolist() == ["MAG_B", "MAG_C"]
    assert list(scaffolds.genomes.columns) == [
        "genome",
        "n_scaffolds",
        "length",
        "n50",
        "largest",
        "n_circular",
    ]
    validate(scaffolded, full=True)


def test_the_pieces_table_may_give_numbers(scaffolded: Path, built: Path):
    pieces = PIECES.assign(
        orientation=[1.0, -1.0, 1.0, 0.0, -1.0],
        start=["0", "0", "0", "0", "100"],
        gap=[0, 6, 0, 0, 6],
    )
    write_scaffolds(scaffolded, pieces)
    assert _pieces(scaffolded) == _pieces(built)
    assert _held(scaffolded).pieces["gap"].tolist() == [0, 6, 0, 0, 6]


def test_the_n50_of_each_genome(scaffolded: Path):
    pieces = pd.concat(
        [
            SINGLETONS,
            pd.DataFrame({"scaffold": ["y1", "y1"], "contig": ["b1", "b2"]}),
        ]
    )
    write_scaffolds(scaffolded, pieces, gap=100)
    genomes = _held(scaffolded).genomes
    # 4000, 3000, 2000: half of 9000 is reached with the second.
    assert genomes.to_dict("list") == {
        "genome": ["MAG_A", "MAG_B"],
        "n_scaffolds": [3, 1],
        "length": [9000, 4100],
        "n50": [3000, 4100],
        "largest": [4000, 4100],
        "n_circular": [0, 0],
    }


def test_a_contig_in_several_pieces(scaffolded: Path):
    pieces = pd.DataFrame(
        {
            "scaffold": ["s1", "s1", "s2", "s1"],
            "contig": ["a2", "a1", "a2", "a3"],
            "start": [0, 0, 1000, 0],
            "end": [1000, 2000, 4000, 3000],
        }
    )
    write_scaffolds(scaffolded, pieces)
    scaffolds = _held(scaffolded)
    assert scaffolds.contigs.to_dict("list") == {
        "contig": ["a2", "a1", "a3"],
        "genome": ["MAG_A"] * 3,
        "scaffold": ["s1", "s1", "s1"],
        "rank": [1, 2, 3],
        "orientation": [0, 0, 0],
    }
    validate(scaffolded, full=True)


def test_no_scaffold_at_all(scaffolded: Path):
    empty = pd.DataFrame({"scaffold": [], "contig": []})
    write_scaffolds(scaffolded, empty, genomes=GENOMES.iloc[:1])
    validate(scaffolded, full=True)
    scaffolds = _held(scaffolded)
    assert scaffolds is not None
    assert len(scaffolds.sequences) == len(scaffolds.pieces) == 0
    assert len(scaffolds.contigs) == 0
    assert scaffolds.genomes.drop(columns=["n50", "largest"]).to_dict("list") == {
        "genome": ["MAG_C"],
        "n_scaffolds": [0],
        "length": [0],
        "n_circular": [0],
        "status": ["SKIPPED"],
        "reason": ["one contig"],
    }
    assert scaffolds.genomes[["n50", "largest"]].isna().all().all()
    write_scaffolds(scaffolded, empty)
    assert len(_held(scaffolded).genomes) == 0
    validate(scaffolded, full=True)


def test_the_commands_are_recorded(scaffolded: Path):
    write_scaffolds(scaffolded, PIECES, commands=["metator scaffolds ..."])
    assert MetaCooler(scaffolded).metadata["commands"][-1] == "metator scaffolds ..."


def test_what_they_depend_on_is_checked(scaffolded: Path, tmp_path: Path):
    n_bins = len(MetaCooler(scaffolded).bins())
    store_weights(scaffolded, "w", np.ones(n_bins), method="x", depends_on="pixels")
    table = tmp_path / "gc.tsv"
    table.write_text("contig_name\tgc\n" + "".join(f"{c}\t0.5\n" for c in LENGTHS))
    annotate(scaffolded, contigs_table=table, inplace=True)
    write_scaffolds(
        scaffolded, PIECES, depends_on=["bins/w", "contigs/gc", "genome_id", "pixels"]
    )
    assert _held(scaffolded).depends_on == [
        "genome_id",
        "bins/w",
        "contigs/gc",
        "pixels",
    ]
    for entry in ("bins/nope", "contigs/nope", "contigs/genome_id", "clusters/mge"):
        with pytest.raises(ValueError, match="depends_on entries must be"):
            write_scaffolds(scaffolded, PIECES, depends_on=entry)


_REFUSED: dict[str, tuple[dict[str, Any], str]] = {
    "no contig column": (
        {"pieces": PIECES.drop(columns="contig")},
        "needs a 'scaffold' and a 'contig' column",
    ),
    "a column of its own": (
        {"pieces": PIECES.assign(note="x")},
        "columns metacooler does not store: note",
    ),
    "a negative gap": ({"gap": -1}, "gap is a number of N"),
    "a gap that is no number": ({"gap": 1.5}, "gap is a number of N"),
    "a gap that is a boolean": ({"gap": True}, "gap is a number of N"),
    "a missing scaffold": (
        {"pieces": PIECES.assign(scaffold=["sA1", None, "sB1", "sA2", "sB1"])},
        "row\\(s\\) without a 'scaffold'",
    ),
    "a name not in ASCII": (
        {"pieces": PIECES.replace({"sA1": "sé"})},
        "Scaffold names must be ASCII: sé",
    ),
    "a name with a space": (
        {"pieces": PIECES.replace({"sA1": "s A1"})},
        "hold no whitespace.*'s A1'",
    ),
    "a contig of no map": (
        {"pieces": PIECES.replace({"a2": "zz"})},
        "contigs that are not contigs of the map: zz",
    ),
    "a start that is no number": (
        {"pieces": PIECES.assign(start=[0, 0, "x", 0, 100])},
        "'start' holds whole numbers: row 2 holds 'x'",
    ),
    "an end that is no whole number": (
        {"pieces": PIECES.assign(end=[4000, 1999.5, 1000, 3000, 3000])},
        "'end' holds whole numbers: row 1",
    ),
    "a piece beyond its contig": (
        {"pieces": PIECES.assign(end=[4001, 2000, 1000, 3000, 3000])},
        "\\[0, 4001\\) of a2 \\(row 0\\) lies outside the contig, of 4000 bp",
    ),
    "an empty piece": (
        {"pieces": PIECES.assign(start=[0, 2000, 0, 0, 100])},
        "lies outside the contig",
    ),
    "an unknown orientation": (
        {"pieces": PIECES.assign(orientation=["+", "x", "+", "?", "-"])},
        "row 1 holds 'x'",
    ),
    "an unknown orientation number": (
        {"pieces": PIECES.assign(orientation=[1, 2, 1, 0, -1])},
        "row 1 holds 2",
    ),
    "a missing orientation": (
        {"pieces": PIECES.assign(orientation=[1.0, np.nan, 1.0, 0.0, -1.0])},
        "row 1 holds nan",
    ),
    "a negative gap in the table": (
        {"pieces": PIECES.assign(gap=[0, -6, 0, 0, 6])},
        "row 1 holds -6",
    ),
    "a gap before a scaffold": (
        {"pieces": PIECES.assign(gap=[0, 6, 6, 0, 6])},
        "The first piece of the scaffold sB1 has a gap before it",
    ),
    "contigs of several genomes": (
        {"pieces": pd.DataFrame({"scaffold": ["s", "t", "t"], "contig": SPREAD})},
        "The scaffold t joins contigs of several genomes \\(MAG_A, MAG_C\\)",
    ),
    "two pieces that overlap": (
        {
            "pieces": pd.DataFrame(
                {
                    "scaffold": ["s", "t"],
                    "contig": ["a2", "a2"],
                    "start": [0, 999],
                    "end": [1000, 4000],
                }
            )
        },
        "Two pieces of a2 overlap",
    ),
    "a circular scaffold of no piece": (
        {"circular": ["sA2", "zz"]},
        "Circular scaffolds that are not scaffolds of the pieces: zz",
    ),
    "a genomes table without genomes": (
        {"genomes": GENOMES.drop(columns="genome")},
        "The genomes table needs a 'genome' column",
    ),
    "a column the summary takes": (
        {"genomes": GENOMES.assign(n50=1)},
        "columns n50 bear names that metacooler stores or computes",
    ),
    "a genome of no map": (
        {"genomes": GENOMES.replace({"MAG_C": "MAG_Z"})},
        "Genomes that are not genomes of the map: MAG_Z",
    ),
    "a genome twice": (
        {"genomes": GENOMES.replace({"MAG_C": "MAG_A"})},
        "names 'MAG_A' more than once",
    ),
    "a missing genome": (
        {"genomes": GENOMES.assign(genome=["MAG_A", None])},
        "row\\(s\\) without a 'genome'",
    ),
    "a column that cannot be stored": (
        {"genomes": GENOMES.assign(when=pd.Timestamp("2026-01-01"))},
        "Columns are stored as numbers or as text",
    ),
    "parameters that are not JSON": (
        {"parameters": {"x": float("nan")}},
        "parameters must be JSON",
    ),
}


@pytest.mark.parametrize("name", list(_REFUSED))
def test_what_is_not_scaffolds_of_the_map_is_refused(scaffolded: Path, name: str):
    given, message = _REFUSED[name]
    arguments: dict[str, Any] = {"pieces": PIECES, **given}
    pieces = arguments.pop("pieces")
    before = _pieces(scaffolded)
    with pytest.raises(ValueError, match=message):
        write_scaffolds(scaffolded, pieces, **arguments)
    assert _pieces(scaffolded) == before
    validate(scaffolded, full=True)


def test_a_failure_leaves_the_map_as_it_was(
    scaffolded: Path, monkeypatch: pytest.MonkeyPatch
):
    def refuse(*_args, **_kwargs):
        raise MetaCoolerFormatError("refused")

    # A scratch group a crash left behind is not in the way.
    with h5py.File(scaffolded, "r+") as f:
        f.create_group(".scaffolds-scratch")
    monkeypatch.setattr(io_scaffolds, "_check_scaffolds", refuse)
    with pytest.raises(MetaCoolerFormatError, match="refused"):
        write_scaffolds(scaffolded, SINGLETONS)
    monkeypatch.undo()
    with h5py.File(scaffolded, "r") as f:
        assert ".scaffolds-scratch" in f  # the map was not written
    write_scaffolds(scaffolded, SINGLETONS)
    with h5py.File(scaffolded, "r") as f:
        assert ".scaffolds-scratch" not in f
    assert _names(scaffolded) == ["x1", "x2", "x3"]


def test_drop_scaffolds(scaffolded: Path):
    assert drop_scaffolds(scaffolded) is True
    assert MetaCooler(scaffolded).scaffolds is None
    with h5py.File(scaffolded, "r") as f:
        assert "scaffolds" not in f
    assert drop_scaffolds(scaffolded) is False
    validate(scaffolded, full=True)


def test_drop_scaffolds_leaves_a_plain_cooler_alone(tmp_path: Path):
    path = tmp_path / "plain.cool"
    with h5py.File(path, "w") as f:
        f.create_group("scaffolds")
    with pytest.raises(ValueError, match=r"is not a \.metacool map"):
        drop_scaffolds(path)


def test_scaffolds_of_an_entry_of_a_collection(built: Path, tmp_path: Path):
    collection = tmp_path / "maps.mmetacool"
    create_mmetacool(collection, {"one": built})
    uri = f"{collection}::entries/one"
    assert _pieces(uri) == _pieces(built)
    write_scaffolds(uri, SINGLETONS)
    assert _names(uri) == ["x1", "x2", "x3"]
    validate(uri, full=True)
    assert drop_scaffolds(uri) is True
    assert MetaCooler(uri).scaffolds is None


def test_the_package_exports_the_scaffolds_api():
    assert metacooler.write_scaffolds is write_scaffolds
    assert metacooler.drop_scaffolds is drop_scaffolds
    assert metacooler.export_scaffolds is export_scaffolds
    assert metacooler.read_agp is read_agp
    assert metacooler.Scaffolds is Scaffolds


def test_scaffolds_found_from_a_map_changed_since_are_refused(scaffolded: Path):
    mc = MetaCooler(scaffolded)
    write_scaffolds(scaffolded, SINGLETONS)
    with pytest.raises(MapChangedError):
        write_scaffolds(scaffolded, PIECES, source=mc)


def test_in_a_session_scaffolds_found_before_the_genomes_changed_are_refused(
    scaffolded: Path,
):
    with staged_edit(scaffolded) as staged:
        mc = MetaCooler(staged)
        reassign(staged, {**ASSIGNMENT, "c1": "MAG_B"}, inplace=True, layout="keep")
        with pytest.raises(MapChangedError, match="genome_id"):
            write_scaffolds(staged, SINGLETONS, source=mc)
        # Scaffolds found from the staged map after it are current.
        write_scaffolds(staged, SINGLETONS, source=MetaCooler(staged))
    assert _names(scaffolded) == ["x1", "x2", "x3"]


# ---------------------------------------------------------------------------
# The format: what validate refuses
# ---------------------------------------------------------------------------


def _corrupt(path: Path, edit) -> None:
    with h5py.File(path, "r+") as f:
        edit(f["scaffolds"])


def _replace(group: h5py.Group, column: str, values) -> None:
    del group[column]
    group.create_dataset(column, data=np.asarray(values))


def _set_attr(name: str, value):
    def edit(group: h5py.Group) -> None:
        group.attrs[name] = value

    return edit


def _column(table: str, column: str, values):
    def edit(group: h5py.Group) -> None:
        _replace(group[table], column, values)

    return edit


def _contigs(table: str, column: str, names: list[str]):
    """Replace a column of contig ids, the contigs named."""

    def edit(group: h5py.Group) -> None:
        stored = [n.decode() for n in group.file["contigs/name"][()]]
        _replace(group[table], column, [stored.index(name) for name in names])

    return edit


def _digest(end: str, value: str):
    def edit(group: h5py.Group) -> None:
        digests = json.loads(group.attrs["digests"])
        digests[end] = value
        group.attrs["digests"] = json.dumps(digests)

    return edit


def _text(values: list[str]) -> np.ndarray:
    return np.array(values, dtype=h5py.string_dtype())


def _member(name: str):
    def edit(group: h5py.Group) -> None:
        group.create_group(name)

    return edit


def _as_dataset(name: str):
    def edit(group: h5py.Group) -> None:
        del group[name]
        group.create_dataset(name, data=[1])

    return edit


def _without(table: str, column: str):
    def edit(group: h5py.Group) -> None:
        del group[table][column]

    return edit


_BROKEN = {
    "no genome_id in depends_on": (
        _set_attr("depends_on", _text(["pixels"])),
        "must name genome_id",
    ),
    "an empty depends_on entry": (
        _set_attr("depends_on", _text(["genome_id", ""])),
        "list of non-empty text",
    ),
    "no depends_on": (
        lambda group: group.attrs.__delitem__("depends_on"),
        "has no 'depends_on' attribute",
    ),
    "parameters that are not JSON": (
        _set_attr("parameters", "{"),
        "attrs\\['parameters'\\] is not JSON",
    ),
    "digests of other units": (
        _set_attr("digests", json.dumps({"contigs": "x"})),
        "a non-empty text for contigs and for genomes",
    ),
    "an unknown member": (_member("extra"), "/scaffolds/extra is none of the tables"),
    "a table that is not a group": (
        _as_dataset("genomes"),
        "Missing group: /scaffolds/genomes",
    ),
    "a missing column": (
        _without("pieces", "gap"),
        "Missing column in /scaffolds/pieces: gap",
    ),
    "a column of its own": (
        lambda group: group["pieces"].create_dataset("note", data=np.zeros(5)),
        "holds columns that are none of its own .*: note",
    ),
    "columns of unequal lengths": (
        _column("pieces", "gap", [0, 6, 0, 0]),
        "scaffolds/pieces",
    ),
    "names that are not text": (
        _column("sequences", "name", [1, 2, 3]),
        "name must hold text",
    ),
    "a name not in ASCII": (
        _column("sequences", "name", _text(["sA1", "sé", "sB1"])),
        "must hold ASCII names",
    ),
    "a name twice": (
        _column("sequences", "name", np.array([b"sA1", b"sA1", b"sB1"])),
        "the scaffolds' names are not unique",
    ),
    "a name with a space": (
        _column("sequences", "name", np.array([b"sA1", b"s A2", b"sB1"])),
        "without whitespace, got 's A2'",
    ),
    "an empty name": (
        _column("sequences", "name", np.array([b"sA1", b"", b"sB1"])),
        "non-empty names",
    ),
    "a genome of no map": (
        _column("sequences", "genome_id", [1, 1, 9]),
        "sequences/genome_id values out of range",
    ),
    "scaffolds not in the order of the genomes": (
        _column("sequences", "genome_id", [2, 1, 1]),
        "is not sorted by genome_id",
    ),
    "circular that is not booleans": (
        _column("sequences", "circular", [0, 1, 0]),
        "circular must hold booleans",
    ),
    "ids that are not integers": (
        _column("pieces", "scaffold_id", [0.0, 0.0, 1.0, 2.0, 2.0]),
        "scaffold_id must hold integers",
    ),
    "a scaffold of no row": (
        _column("pieces", "scaffold_id", [0, 0, 1, 2, 3]),
        "pieces/scaffold_id values out of range",
    ),
    "pieces not in the order of the scaffolds": (
        _column("pieces", "scaffold_id", [0, 1, 0, 2, 2]),
        "is not sorted by scaffold_id",
    ),
    "a scaffold of no piece": (
        _column("pieces", "scaffold_id", [0, 0, 0, 2, 2]),
        "row 1 is a scaffold of no piece",
    ),
    "a contig of no row": (
        _column("pieces", "contig_id", [0, 1, 2, 3, 99]),
        "contig_id values out of range",
    ),
    "a piece beyond its contig": (
        _column("pieces", "end", [4000, 2000, 3001, 1000, 3000]),
        "row 2 lies outside its contig: \\[0, 3001\\) of a contig of 3000 bp",
    ),
    "an unknown orientation": (
        _column("pieces", "orientation", [1, -1, 2, 1, -1]),
        "must be 1, -1 or 0 \\(unknown\\), got 2",
    ),
    "a negative gap": (
        _column("pieces", "gap", [0, -1, 0, 0, 6]),
        "gap must be 0 or more",
    ),
    "a gap before a scaffold": (
        _column("pieces", "gap", [0, 6, 6, 0, 6]),
        "must be 0 for the first piece of each scaffold",
    ),
    "a piece of another genome": (
        _contigs("pieces", "contig_id", ["a2", "a1", "b2", "b1", "b2"]),
        "row 2 is a piece of a contig of another genome",
    ),
    "two pieces that overlap": (
        _contigs("pieces", "contig_id", ["a2", "a1", "a3", "b2", "b2"]),
        "row 4 overlaps another piece of its contig",
    ),
    "a reported genome of no map": (
        _column("genomes", "genome_id", [1, 9]),
        "genomes/genome_id values out of range",
    ),
    "reported genomes out of order": (
        _column("genomes", "genome_id", [3, 1]),
        "not sorted by genome_id, or repeats a genome",
    ),
}


@pytest.mark.parametrize("name", list(_BROKEN))
def test_validate_refuses_broken_scaffolds(scaffolded: Path, name: str):
    edit, message = _BROKEN[name]
    _corrupt(scaffolded, edit)
    with pytest.raises(MetaCoolerFormatError, match=message):
        validate(scaffolded, full=True)


def test_validate_refuses_scaffolds_that_are_not_a_group(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    with h5py.File(path, "r+") as f:
        f.create_dataset("scaffolds", data=[1])
    with pytest.raises(MetaCoolerFormatError, match="/scaffolds is not a group"):
        validate(path, full=False)


def test_opening_a_map_checks_the_structure_only(scaffolded: Path):
    _corrupt(scaffolded, _column("pieces", "gap", [0, -1, 0, 0, 6]))
    MetaCooler(scaffolded)  # opens
    _corrupt(scaffolded, _member("extra"))
    with pytest.raises(MetaCoolerFormatError, match="is none of the tables"):
        MetaCooler(scaffolded)


def _rename_genome(path: Path, old: str, new: str) -> None:
    """Rename a genome as a writer that knows nothing of scaffolds does: its
    row keeps its contigs, and every other table is kept as it was."""
    with h5py.File(path, "r+") as f:
        names = [n.decode() for n in f["genomes/name"][()]]
        names[names.index(old)] = new
        del f["genomes/name"]
        f["genomes"].create_dataset("name", data=np.array(names, dtype="S"))


@pytest.mark.parametrize("end", ["genomes", "contigs"])
def test_scaffolds_that_no_longer_match_are_not_shown(
    scaffolded: Path, end: str, caplog: pytest.LogCaptureFixture
):
    _corrupt(scaffolded, _digest(end, "0" * 64))
    validate(scaffolded, full=True)  # not refused
    mc = MetaCooler(scaffolded)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        assert mc.scaffolds is None
    assert mc.unmatched_groups == {"scaffolds": [end]}
    assert f"/scaffolds (the {end} changed)" in caplog.text
    rows = {row.name: row for row in metacooler.check(scaffolded)}
    assert not rows["group ids"].ok


def test_scaffolds_kept_through_another_writers_edit_are_not_shown(
    scaffolded: Path,
):
    """metacooler 0.6.0's reassign keeps /scaffolds as it was while it renames
    a genome: the scaffolds would name another genome."""
    _rename_genome(scaffolded, "MAG_A", "MAG_Z")
    validate(scaffolded, full=True)
    mc = MetaCooler(scaffolded)
    assert mc.scaffolds is None
    assert mc.unmatched_groups == {"scaffolds": ["genomes"]}
    # Writing them again replaces them.
    write_scaffolds(scaffolded, SINGLETONS)
    assert MetaCooler(scaffolded).unmatched_groups == {}
    assert MetaCooler(scaffolded).scaffolds is not None


@pytest.mark.parametrize("inplace", [False, True], ids=["new-file", "in-place"])
def test_a_writer_that_renumbers_drops_scaffolds_that_no_longer_match(
    scaffolded: Path, inplace: bool, caplog: pytest.LogCaptureFixture
):
    _rename_genome(scaffolded, "MAG_A", "MAG_Z")
    out = scaffolded if inplace else scaffolded.with_name("out.metacool")
    assignment = {
        contig: "MAG_Z" if genome == "MAG_A" else genome
        for contig, genome in ASSIGNMENT.items()
    }
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(
            scaffolded,
            assignment,
            None if inplace else out,
            inplace=inplace,
            layout="keep",
        )
    assert "Dropped /scaffolds: the genomes changed" in caplog.text
    mc = MetaCooler(out)
    assert mc.scaffolds is None and mc.unmatched_groups == {}


def test_a_map_broken_elsewhere_gets_no_scaffolds_hint(scaffolded: Path):
    with h5py.File(scaffolded, "r+") as f:
        f.attrs["nbins"] = 1
    with pytest.raises(MetaCoolerFormatError) as error:
        write_scaffolds(scaffolded, PIECES)
    assert "drop_scaffolds" not in str(error.value)


def test_a_map_broken_elsewhere_without_scaffolds_gets_no_hint(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    with h5py.File(path, "r+") as f:
        f.attrs["nbins"] = 1
    with pytest.raises(MetaCoolerFormatError) as error:
        write_scaffolds(path, PIECES)
    assert "drop_scaffolds" not in str(error.value)


def test_a_map_without_its_tables_gets_no_scaffolds_hint(scaffolded: Path):
    with h5py.File(scaffolded, "r+") as f:
        del f["genomes"]
    with pytest.raises(MetaCoolerFormatError) as error:
        write_scaffolds(scaffolded, PIECES)
    assert "drop_scaffolds" not in str(error.value)


def test_a_scaffolds_dataset_gets_the_hint(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    with h5py.File(path, "r+") as f:
        f.create_dataset("scaffolds", data=[1])
    with pytest.raises(MetaCoolerFormatError, match=r"drop_scaffolds\(.*removes it"):
        write_scaffolds(path, PIECES)
    assert drop_scaffolds(path) is True
    write_scaffolds(path, PIECES)


def test_the_genomes_digest_ignores_the_order_of_the_contigs(scaffolded: Path):
    with h5py.File(scaffolded, "r") as f:
        before = {end: link_end_digest(f, end) for end in ("genomes", "contigs")}
    reassign(scaffolded, ASSIGNMENT, inplace=True, layout="genome-then-alpha")
    with h5py.File(scaffolded, "r") as f:
        after = {end: link_end_digest(f, end) for end in before}
    assert after["genomes"] == before["genomes"]
    assert after["contigs"] != before["contigs"]
    validate(scaffolded, full=True)


# ---------------------------------------------------------------------------
# The writers that make a map from a map carry them, or drop them
# ---------------------------------------------------------------------------


def _status(path: Path | str) -> dict[str, object]:
    """The tool's status of each genome it reports on."""
    genomes = _held(path).genomes
    return dict(zip(genomes["genome"], genomes["status"], strict=True))


@pytest.mark.parametrize("inplace", [False, True], ids=["new-file", "in-place"])
def test_a_relabelling_that_moves_no_contig_keeps_them(scaffolded: Path, inplace: bool):
    before = _pieces(scaffolded)
    out = scaffolded if inplace else scaffolded.with_name("out.metacool")
    reassign(
        scaffolded,
        ASSIGNMENT,
        None if inplace else out,
        inplace=inplace,
        layout="keep",
    )
    assert _pieces(out) == before
    status = _status(out)
    assert (status["MAG_A"], status["MAG_C"]) == ("OK", "SKIPPED")
    validate(out, full=True)


@pytest.mark.parametrize("inplace", [False, True], ids=["new-file", "in-place"])
def test_a_relabelling_that_moves_a_contig_drops_those_of_the_genomes(
    scaffolded: Path, inplace: bool, caplog: pytest.LogCaptureFixture
):
    out = scaffolded if inplace else scaffolded.with_name("out.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(
            scaffolded,
            {**ASSIGNMENT, "a3": "MAG_C"},
            None if inplace else out,
            inplace=inplace,
            layout="keep",
        )
    # MAG_A lost a3, MAG_C gained it: MAG_B keeps its scaffold, and nothing
    # of MAG_C's row is left.
    assert _names(out) == ["sB1"]
    assert _held(out).genomes["genome"].tolist() == ["MAG_B"]
    assert (
        "Dropped the scaffolds of 2 genome(s) whose contigs this edit changed: "
        "MAG_A, MAG_C. Find them again with the tool that found them (metator "
        "scaffolds)." in caplog.text
    )
    validate(out, full=True)


def test_a_renamed_genome_keeps_them(scaffolded: Path):
    """Unlike a link set, scaffolds are of the contigs of a genome, whatever
    its name: a genome renamed keeps them."""
    reassign(
        scaffolded,
        {c: "MAG_Z" if g == "MAG_A" else g for c, g in ASSIGNMENT.items()},
        inplace=True,
        layout="keep",
    )
    scaffolds = _held(scaffolded)
    assert scaffolds.sequences["genome"].tolist() == ["MAG_B", "MAG_Z", "MAG_Z"]
    assert scaffolds.sequences["name"].tolist() == ["sB1", "sA1", "sA2"]
    assert _status(scaffolded)["MAG_Z"] == "OK"
    validate(scaffolded, full=True)


def test_two_genomes_merged_lose_them(scaffolded: Path, caplog):
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(
            scaffolded,
            {
                c: "MAG_AB" if g in ("MAG_A", "MAG_B") else g
                for c, g in ASSIGNMENT.items()
            },
            inplace=True,
            layout="keep",
        )
    scaffolds = _held(scaffolded)
    # MAG_C keeps its row of the tool's table, and so the group.
    assert len(scaffolds.sequences) == 0
    assert scaffolds.genomes["genome"].tolist() == ["MAG_C"]
    assert "MAG_A, MAG_B" in caplog.text
    validate(scaffolded, full=True)


def test_nothing_left_drops_the_group(scaffolded: Path, caplog):
    write_scaffolds(scaffolded, SINGLETONS)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(scaffolded, {**ASSIGNMENT, "a1": "MAG_B"}, inplace=True, layout="keep")
    assert MetaCooler(scaffolded).scaffolds is None
    assert "Dropped the scaffolds of 1 genome(s)" in caplog.text
    validate(scaffolded, full=True)


def test_no_scaffold_is_kept_while_the_genomes_are(scaffolded: Path, caplog):
    write_scaffolds(scaffolded, pd.DataFrame({"scaffold": [], "contig": []}))
    reassign(scaffolded, ASSIGNMENT, inplace=True, layout="keep")
    assert MetaCooler(scaffolded).scaffolds is not None
    # What the tool found, none, may not hold of other genomes.
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(scaffolded, {**ASSIGNMENT, "a1": "MAG_B"}, inplace=True, layout="keep")
    assert MetaCooler(scaffolded).scaffolds is None
    assert "which held none" in caplog.text
    validate(scaffolded, full=True)


def test_a_regrouping_renumbers_them(scaffolded: Path):
    before = _pieces(scaffolded)
    out = scaffolded.with_name("alpha.metacool")
    reassign(scaffolded, ASSIGNMENT, out, layout="genome-then-alpha")
    assert _rows(out) != _rows(scaffolded)
    assert _pieces(out) == before
    assert _status(out)["MAG_C"] == "SKIPPED"
    rows = _rows(out)
    with h5py.File(out, "r") as f:
        assert f["scaffolds/pieces/contig_id"][()].tolist() == [
            rows[name] for name in ("a2", "a1", "a3", "b1", "b2")
        ]
    validate(out, full=True)


def test_a_regrouping_that_moves_a_contig_drops_those_of_the_genomes(
    scaffolded: Path, caplog: pytest.LogCaptureFixture
):
    out = scaffolded.with_name("out.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(
            scaffolded,
            {**ASSIGNMENT, "b3": "MAG_C"},
            out,
            layout="genome-then-alpha",
        )
    assert _names(out) == ["sA1", "sA2"]
    assert _held(out).genomes["genome"].tolist() == ["MAG_A"]
    assert "MAG_B, MAG_C" in caplog.text
    validate(out, full=True)


def test_a_round_made_the_genomes_keeps_those_of_the_same_contigs(scaffolded: Path):
    # bin_1 is MAG_A's contigs, bin_2 MAG_B's; c1 joins u1 in __unbinned__.
    reassign(scaffolded, round="bins", inplace=True, layout="keep")
    scaffolds = _held(scaffolded)
    assert scaffolds.sequences["genome"].tolist() == ["bin_1", "bin_1", "bin_2"]
    assert scaffolds.genomes["genome"].tolist() == ["bin_1", "bin_2"]
    validate(scaffolded, full=True)


def test_a_regrouping_names_what_it_would_not_carry(scaffolded: Path):
    with h5py.File(scaffolded, "r+") as f:
        f["scaffolds"].attrs["note"] = "mine"
        f["scaffolds/pieces/gap"].attrs["unit"] = "bp"
    lost = _not_carried_by_regroup(MetaCooler(scaffolded))
    assert "the attribute 'note' of /scaffolds" in lost
    assert "the attribute 'unit' of /scaffolds/pieces/gap" in lost


def test_an_annotation_keeps_them_unless_they_read_its_column(
    scaffolded: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    table = tmp_path / "gc.tsv"
    table.write_text(
        "contig_name\tgc\n"
        + "".join(f"{c}\t0.{k + 1}\n" for k, c in enumerate(LENGTHS))
    )
    annotate(scaffolded, contigs_table=table, inplace=True)
    assert _names(scaffolded) == ["sA1", "sA2", "sB1"]
    write_scaffolds(scaffolded, PIECES, depends_on="contigs/gc", parameters=TOOL)
    table.write_text(
        "contig_name\tgc\n"
        + "".join(f"{c}\t0.{k + 2}\n" for k, c in enumerate(LENGTHS))
    )
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        annotate(scaffolded, contigs_table=table, inplace=True, replace=True)
    assert MetaCooler(scaffolded).scaffolds is None
    assert (
        "Dropped the scaffolds of the genomes: they were found from the column "
        "/contigs/gc, which this edit changed. Find them again with the tool that "
        "found them (metator scaffolds)." in caplog.text
    )
    validate(scaffolded, full=True)


def test_replacing_their_weight_drops_them(scaffolded: Path, caplog):
    n_bins = len(MetaCooler(scaffolded).bins())
    store_weights(scaffolded, "w", np.ones(n_bins), method="x", depends_on="pixels")
    write_scaffolds(scaffolded, PIECES, depends_on="bins/w")
    store_weights(scaffolded, "v", np.ones(n_bins), method="x", depends_on="pixels")
    assert MetaCooler(scaffolded).scaffolds is not None
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        store_weights(
            scaffolded,
            "w",
            np.ones(n_bins),
            method="x",
            depends_on="pixels",
            force=True,
        )
    assert MetaCooler(scaffolded).scaffolds is None
    assert "found from the weight /bins/w" in caplog.text


def test_a_weight_dropped_by_a_reassignment_takes_them(scaffolded: Path):
    n_bins = len(MetaCooler(scaffolded).bins())
    store_weights(scaffolded, "w", np.ones(n_bins), method="x", depends_on="genome_id")
    write_scaffolds(scaffolded, PIECES, depends_on="bins/w")
    reassign(scaffolded, {**ASSIGNMENT, "c1": "MAG_B"}, inplace=True, layout="keep")
    assert MetaCooler(scaffolded).scaffolds is None
    validate(scaffolded, full=True)


def test_stale_scaffolds(scaffolded: Path):
    with h5py.File(scaffolded, "r") as f:
        assert stale_scaffolds(f) == []
        assert stale_scaffolds(f, pixels=True) == ["pixels"]
        assert stale_scaffolds(f, contig_columns=["gc"], weights=["ice"]) == []
    with h5py.File(scaffolded, "r+") as f:
        f["scaffolds"].attrs["depends_on"] = [b""]  # unreadable: stale
        assert stale_scaffolds(f, weights=["ice"]) == ["bins/ice"]
        assert drop_stale_scaffolds(f) is False
        assert drop_stale_scaffolds(f, contig_columns=["gc"]) is True
        assert "scaffolds" not in f
        assert stale_scaffolds(f, pixels=True) == []
        assert drop_stale_scaffolds(f, pixels=True) is False


def test_carry_scaffolds(scaffolded: Path, tmp_path: Path, caplog):
    out = tmp_path / "copy.metacool"
    shutil.copy(scaffolded, out)
    with h5py.File(out, "r+") as f:
        del f["scaffolds"]
    with h5py.File(scaffolded, "r") as src, h5py.File(out, "r+") as dst:
        assert carry_scaffolds(src, dst) is True
    assert _pieces(out) == _pieces(scaffolded)
    validate(out, full=True)
    with h5py.File(scaffolded, "r+") as f:
        with caplog.at_level(logging.WARNING, logger="metacooler"):
            assert carry_scaffolds(f, f, pixels=True) is False
        assert "scaffolds" not in f
        assert carry_scaffolds(f, f) is False
    assert "they were found from the contacts" in caplog.text


def test_carry_scaffolds_drops_those_of_other_contigs(
    scaffolded: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    """Carried without a map of the contigs, scaffolds need the same contigs,
    row for row."""
    out = tmp_path / "alpha.metacool"
    reassign(scaffolded, ASSIGNMENT, out, layout="genome-then-alpha")
    with h5py.File(out, "r+") as f:
        del f["scaffolds"]
    with h5py.File(scaffolded, "r") as src, h5py.File(out, "r+") as dst:
        with caplog.at_level(logging.WARNING, logger="metacooler"):
            assert carry_scaffolds(src, dst) is False
        assert "scaffolds" not in dst
    assert "does not have the contigs they are pieces of" in caplog.text
    with h5py.File(scaffolded, "r+") as f:
        # In place, the contigs are where they were.
        reads = f["contigs/genome_id"][()]
        names = np.array([n.decode() for n in f["genomes/name"][()]], dtype=object)
        assert carry_scaffolds(f, f, assignment=(names, reads)) is True
    validate(scaffolded, full=True)
    # In place, scaffolds of other contigs than the map's go.
    _corrupt(scaffolded, _digest("contigs", "0" * 64))
    with h5py.File(scaffolded, "r+") as f:
        assert carry_scaffolds(f, f) is False
        assert "scaffolds" not in f


def test_a_rebinning_by_contig_keeps_them(scaffolded: Path, tmp_path: Path):
    out = tmp_path / "coarse.metacool"
    binnify(scaffolded, out, 1_000)
    assert _pieces(out) == _pieces(scaffolded)
    validate(out, full=True)


def test_a_rebinning_drops_those_of_a_weight(
    scaffolded: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    n_bins = len(MetaCooler(scaffolded).bins())
    store_weights(scaffolded, "w", np.ones(n_bins), method="x", depends_on="pixels")
    write_scaffolds(scaffolded, PIECES, depends_on="bins/w")
    out = tmp_path / "coarse.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(scaffolded, out, 1_000)
    assert MetaCooler(out).scaffolds is None
    assert "they were found from the weight /bins/w" in caplog.text


def test_a_rebinning_by_genome_drops_them(
    scaffolded: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    out = tmp_path / "by-genome.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(scaffolded, out, 1_000, level="genome")
    assert MetaCooler(out).scaffolds is None
    assert "are not carried to" in caplog.text
    assert "binned by genome, it has none of its contigs" in caplog.text
    validate(out, full=True)


def test_every_level_of_a_zoomified_map_keeps_them(scaffolded: Path, tmp_path: Path):
    out = tmp_path / "multi.mmetacool"
    zoomify(scaffolded, out, resolutions="500,1000")
    for level in ("500", "1000"):
        uri = f"{out}::entries/{level}"
        assert _pieces(uri) == _pieces(scaffolded)
        validate(uri, full=True)


def test_a_merge_keeps_those_not_found_from_the_contacts(
    scaffolded: Path, caplog: pytest.LogCaptureFixture
):
    replica = scaffolded.with_name("replica.metacool")
    shutil.copy(scaffolded, replica)
    out = scaffolded.with_name("merged.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([scaffolded, replica], out)
    # Found from the contacts, which the merged map sums: dropped.
    assert MetaCooler(out).scaffolds is None
    assert "they were found from the contacts" in caplog.text
    assert "other scaffolds" not in caplog.text
    for path in (scaffolded, replica):
        write_scaffolds(path, PIECES, genomes=GENOMES)
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([scaffolded, replica], out)
    assert _pieces(out) == _pieces(scaffolded)
    assert "other scaffolds" not in caplog.text
    validate(out, full=True)


def test_a_merge_says_when_the_inputs_have_other_scaffolds(
    scaffolded: Path, caplog: pytest.LogCaptureFixture
):
    write_scaffolds(scaffolded, PIECES)
    replica = scaffolded.with_name("replica.metacool")
    shutil.copy(scaffolded, replica)
    write_scaffolds(replica, SINGLETONS)
    out = scaffolded.with_name("merged.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([scaffolded, replica], out)
    assert "has other scaffolds than" in caplog.text
    assert _pieces(out) == _pieces(scaffolded)


# ---------------------------------------------------------------------------
# AGP and FASTA
# ---------------------------------------------------------------------------

AGP = """\
##agp-version\t2.1
sA1\t1\t4000\t1\tW\ta2\t1\t4000\t+
sA1\t4001\t4006\t2\tN\t6\tscaffold\tyes\tproximity_ligation
sA1\t4007\t6006\t3\tW\ta1\t1\t2000\t-
sA2\t1\t3000\t1\tW\ta3\t1\t3000\t?
sB1\t1\t1000\t1\tW\tb1\t1\t1000\t+
sB1\t1001\t1006\t2\tN\t6\tscaffold\tyes\tproximity_ligation
sB1\t1007\t3906\t3\tW\tb2\t101\t3000\t-
"""


def _agp_of(agp: str, *names: str) -> str:
    """The AGP text *agp* holds of the scaffolds *names* alone."""
    header, *lines = agp.splitlines(keepends=True)
    return header + "".join(line for line in lines if line.split("\t")[0] in names)


def test_export_agp(scaffolded: Path, built: Path, tmp_path: Path):
    out = tmp_path / "scaffolds.agp"
    assert export_scaffolds(scaffolded, out) == 3
    assert out.read_text() == AGP
    back = read_agp(out)
    assert list(back.columns) == list(PIECE_COLUMNS)
    write_scaffolds(scaffolded, back, circular="sA2", depends_on="pixels")
    assert _pieces(scaffolded) == _pieces(built)


def test_export_agp_to_a_stream_or_the_standard_output(
    scaffolded: Path, capsysbinary: pytest.CaptureFixture[bytes]
):
    stream = io.BytesIO(b"before\n")
    stream.seek(0, io.SEEK_END)
    assert export_scaffolds(scaffolded, stream, genomes="MAG_B") == 1
    assert stream.getvalue().decode() == "before\n" + _agp_of(AGP, "sB1")
    assert export_scaffolds(scaffolded) == 3
    assert capsysbinary.readouterr().out.decode() == AGP


def test_export_agp_of_scaffolds_not_found_from_the_contacts(
    scaffolded: Path, tmp_path: Path
):
    write_scaffolds(scaffolded, PIECES, gap=6)
    out = tmp_path / "scaffolds.agp"
    export_scaffolds(scaffolded, out, genomes="MAG_B")
    assert out.read_text().splitlines()[1:] == [
        "sB1\t1\t1000\t1\tW\tb1\t1\t1000\t+",
        "sB1\t1001\t1006\t2\tN\t6\tscaffold\tyes\tunspecified",
        "sB1\t1007\t3906\t3\tW\tb2\t101\t3000\t-",
    ]


_BASES = "ACGTRYKMSWBDHVN"


def _assembly(path: Path) -> dict[str, str]:
    """An assembly of the map's contigs, in another order, with IUPAC codes
    and lowercase bases, its lines 70 wide."""
    rng = np.random.default_rng(5)
    sequences: dict[str, str] = {
        name: "".join(rng.choice(list(_BASES + _BASES.lower()), size=n))
        for name, n in reversed(LENGTHS.items())
    }
    path.write_text(
        "".join(
            f">{name} described\n"
            + "".join(seq[i : i + 70] + "\n" for i in range(0, len(seq), 70))
            for name, seq in sequences.items()
        )
    )
    return sequences


def _reverse_complement(sequence: str) -> str:
    pairs = dict(zip("ACGTUMRWSYKVHDBN", "TGCAAKYWSRMBDHVN", strict=True))
    pairs |= {k.lower(): v.lower() for k, v in pairs.items()}
    return "".join(pairs[base] for base in reversed(sequence))


def _records(text: str) -> dict[str, str]:
    """The records of a FASTA text, by header line, their lines joined; each
    line 80 wide but a record's last -- or, a contig copied from the
    assembly (its header line ``name described``), 70 as there."""
    records: dict[str, list[str]] = {}
    for line in text.splitlines():
        if line.startswith(">"):
            current = records.setdefault(line[1:], [])
        else:
            current.append(line)
    for header, lines in records.items():
        width = 70 if header.endswith(" described") else 80
        assert all(len(line) == width for line in lines[:-1])
        assert 0 < len(lines[-1]) <= width
    return {header: "".join(lines) for header, lines in records.items()}


@pytest.mark.parametrize("compressed", [False, True], ids=["plain", "gzip"])
def test_export_the_sequences_of_scaffolds(
    scaffolded: Path, tmp_path: Path, compressed: bool
):
    """A scaffold is written as its pieces, reverse-complemented where they
    are, and its gaps N, its bases those of the assembly given."""
    assembly = tmp_path / "assembly.fa"
    sequences = _assembly(assembly)
    if compressed:
        packed = tmp_path / "assembly.fa.gz"
        packed.write_bytes(gzip.compress(assembly.read_bytes()))
        assembly = packed
    out = tmp_path / "scaffolds.fa"
    written = export_sequences(
        scaffolded,
        out,
        scaffolds=["sB1", "sA1", "sA2"],
        fasta=assembly,
        temp_dir=tmp_path / "scratch",
    )
    assert written == 3
    records = _records(out.read_text())
    assert records == {
        "sB1": sequences["b1"]
        + "N" * 6
        + _reverse_complement(sequences["b2"][100:3000]),
        "sA1": sequences["a2"] + "N" * 6 + _reverse_complement(sequences["a1"]),
        "sA2 [topology=circular]": sequences["a3"],
    }
    assert list(records) == ["sB1", "sA1", "sA2 [topology=circular]"]


def test_export_ranges_of_scaffolds(scaffolded: Path, tmp_path: Path):
    """A range of a scaffold holds the bases of its pieces and the N of its
    gaps that it covers, the reverse complement of a piece reversed."""
    assembly = tmp_path / "assembly.fa"
    sequences = _assembly(assembly)
    sa1 = sequences["a2"] + "N" * 6 + _reverse_complement(sequences["a1"])
    sb1 = sequences["b1"] + "N" * 6 + _reverse_complement(sequences["b2"][100:3000])
    out = tmp_path / "ranges.fa"
    asked = ["sA1:3990-4020", "sA1:4002-4004", "sA1:0-6006", "sB1:1003-", "sA2:0-10"]
    export_sequences(scaffolded, out, scaffolds=asked, fasta=assembly)
    assert _records(out.read_text()) == {
        "sA1:3990-4020": sa1[3990:4020],
        "sA1:4002-4004": "NN",
        "sA1:0-6006": sa1,
        "sB1:1003-3906": sb1[1003:],
        # A range of a circular scaffold is not circular.
        "sA2:0-10": sequences["a3"][:10],
    }
    for asked, error, message in (
        (["sA1:10-10"], ValueError, "is empty"),
        (["sA1:0-6007"], ValueError, "passes the end of sA1, of 6,006 bp"),
        (["sZ", "sZ:1-2"], KeyError, r"Not scaffolds of .*: sZ, sZ:1-2"),
    ):
        with pytest.raises(error, match=message):
            export_sequences(
                scaffolded, tmp_path / "x.fa", scaffolds=asked, fasta=assembly
            )


def test_export_genomes_as_their_scaffolds(scaffolded: Path, tmp_path: Path):
    """The scaffolds layout writes each genome's scaffolds, then what they
    leave of its contigs, in map order: whole contigs and stretches."""
    assembly = tmp_path / "assembly.fa"
    sequences = _assembly(assembly)
    out = tmp_path / "genomes"
    export_sequences(
        scaffolded,
        out,
        layout="scaffolds",
        split=True,
        unbinned=True,
        fasta=assembly,
    )
    assert sorted(p.name for p in out.iterdir()) == [
        "MAG_A.fa",
        "MAG_B.fa",
        "MAG_C.fa",
        "__unbinned__.fa",
    ]
    mag_b = _records((out / "MAG_B.fa").read_text())
    assert list(mag_b) == ["sB1", "b2:0-100", "b3 described"]
    assert mag_b["b2:0-100"] == sequences["b2"][:100]
    assert mag_b["b3 described"] == sequences["b3"]
    assert list(_records((out / "MAG_A.fa").read_text())) == [
        "sA1",
        "sA2 [topology=circular]",
    ]
    # A genome without scaffolds is its contigs; the unbinned contigs too.
    assert list(_records((out / "MAG_C.fa").read_text())) == ["c1 described"]
    assert list(_records((out / "__unbinned__.fa").read_text())) == ["u1 described"]
    # A genome's every base is in one record or another, once.
    bases = "".join(mag_b.values()).replace("N", "").replace("n", "")
    assert len(bases) == sum(
        len(sequences[c].replace("N", "").replace("n", "")) for c in ("b1", "b2", "b3")
    )
    with pytest.raises(FilterError, match="filter the genomes"):
        export_sequences(
            scaffolded,
            tmp_path / "x.fa",
            layout="scaffolds",
            filters="contigs.length > 10",
            fasta=assembly,
        )
    cases: list[dict[str, Any]] = [{"round": "bins"}, {"groups": {"g": ["a1"]}}]
    for arguments in cases:
        with pytest.raises(ValueError, match="writes the scaffolds of genomes"):
            export_sequences(
                scaffolded, tmp_path / "x.fa", layout="scaffolds", **arguments
            )


def test_export_refuses_what_it_cannot_write(scaffolded: Path, tmp_path: Path):
    out = tmp_path / "out.agp"
    with pytest.raises(KeyError, match=r"Not genomes of .*: MAG_Z"):
        export_scaffolds(scaffolded, out, genomes=["MAG_A", "MAG_Z"])
    out.write_text("")
    with pytest.raises(FileExistsError):
        export_scaffolds(scaffolded, out)
    with pytest.raises(ValueError, match="is the same file as the input"):
        export_scaffolds(scaffolded, scaffolded, force=True)
    export_scaffolds(scaffolded, out, force=True)
    assert out.read_text() == AGP
    drop_scaffolds(scaffolded)
    with pytest.raises(ValueError, match="holds no scaffolds"):
        export_scaffolds(scaffolded, out, force=True)
    with pytest.raises(ValueError, match="holds no scaffolds"):
        export_sequences(scaffolded, tmp_path / "x.fa", scaffolds="sA1", fasta=out)


def test_export_scaffolds_from_the_sequences_the_map_stores(
    scaffolded: Path, tmp_path: Path
):
    """Without an assembly, the bases are those the map stores; with one, they
    must be those whose md5s it records."""
    from metacooler.io.sequences import write_sequences

    assembly = tmp_path / "assembly.fa"
    sequences = _assembly(assembly)
    names = ["sA1", "sA2", "sB1"]
    with pytest.raises(ValueError, match="holds no sequences: give the assembly"):
        export_sequences(scaffolded, tmp_path / "none.fa", scaffolds=names)
    write_sequences(scaffolded, assembly)
    stored, given = tmp_path / "stored.fa", tmp_path / "given.fa"
    export_sequences(scaffolded, stored, scaffolds=names)
    export_sequences(scaffolded, given, scaffolds=names, fasta=assembly)
    assert stored.read_text() == given.read_text()
    assert _records(stored.read_text())["sB1"] == (
        sequences["b1"] + "N" * 6 + _reverse_complement(sequences["b2"][100:3000])
    )
    other = tmp_path / "other.fa"
    line = sequences["a2"][:70]
    changed = ("C" if line[0] in "Aa" else "A") + line[1:]
    other.write_text(assembly.read_text().replace(line, changed, 1))
    with pytest.raises(ValueError, match=r"other bases in .* as their md5s record"):
        export_sequences(scaffolded, tmp_path / "out.fa", scaffolds=names, fasta=other)
    _run(
        "sequences",
        "export",
        str(scaffolded),
        "--scaffolds",
        ",".join(names),
        "-o",
        str(tmp_path / "cli.fa"),
    )
    assert (tmp_path / "cli.fa").read_text() == stored.read_text()


def test_export_scaffolds_refuses_another_assembly(scaffolded: Path, tmp_path: Path):
    assembly = tmp_path / "assembly.fa"
    sequences = _assembly(assembly)
    out = tmp_path / "out.fa"
    # a2 holds a base less; its line length counted a space.
    text = assembly.read_text().replace(
        sequences["a2"][:70], sequences["a2"][:69] + " "
    )
    assembly.write_text(text)
    with pytest.raises(
        ValueError, match=r"hold another number of bases .*: a2 \(3999 bases"
    ):
        export_sequences(scaffolded, out, scaffolds="sA1", fasta=assembly)
    assert not out.exists()
    assembly.write_text(">a2\nACGT\n")
    with pytest.raises(ValueError, match="are not in"):
        export_sequences(scaffolded, out, scaffolds="sA1", fasta=assembly)


def test_read_agp(tmp_path: Path):
    path = tmp_path / "in.agp"
    path.write_text(
        "##agp-version\t2.0\n"
        "# a comment\n"
        "\n"
        "s1\t1\t100\t1\tW\ta1\t1\t100\t+\n"
        "s1\t101\t110\t2\tN\t10\tscaffold\tyes\tpaired-ends\n"
        "s1\t111\t210\t3\tU\t100\tcontig\tno\tna\n"
        "s1\t211\t260\t4\tD\ta2\t51\t100\tna\r\n"
        "s2\t1\t30\t1\tW\ta3\t1\t30\t0\n"
    )
    assert read_agp(path).to_dict("list") == {
        "scaffold": ["s1", "s1", "s2"],
        "contig": ["a1", "a2", "a3"],
        "start": [0, 50, 0],
        "end": [100, 100, 30],
        "orientation": [1, 0, 0],
        "gap": [0, 110, 0],
    }


_AGP_ERRORS = {
    "few columns": ("s1\t1\t100\tW\n", "line 1: an AGP line holds 9 columns"),
    "a coordinate no number": (
        "s1\t1\tx\t1\tW\ta1\t1\t100\t+\n",
        "line 1: object_end is a whole number, got 'x'",
    ),
    "a coordinate of 0": (
        "s1\t0\t100\t1\tW\ta1\t1\t100\t+\n",
        "line 1: object_beg is 1 or more, got 0",
    ),
    "a hole in the object": (
        "s1\t1\t100\t1\tW\ta1\t1\t100\t+\ns1\t102\t110\t2\tW\ta2\t1\t9\t+\n",
        "line 2: the line spans \\[102, 110\\] of the object s1, whose next base is 101",
    ),
    "a gap of another length": (
        "s1\t1\t100\t1\tW\ta1\t1\t100\t+\ns1\t101\t110\t2\tN\t9\tscaffold\tyes\tna\n",
        "line 2: the gap is 9 bp long, but spans 10 bp",
    ),
    "a gap first": (
        "s1\t1\t10\t1\tN\t10\tscaffold\tyes\tna\n",
        "line 1: the object s1 starts with a gap",
    ),
    "a gap last": (
        "s1\t1\t100\t1\tW\ta1\t1\t100\t+\ns1\t101\t110\t2\tN\t10\tscaffold\tyes\tna\n",
        "line 2: the object s1 ends with a gap",
    ),
    "a gap last before another object": (
        "s1\t1\t100\t1\tW\ta1\t1\t100\t+\ns1\t101\t110\t2\tN\t10\tscaffold\tyes\tna\n"
        "s2\t1\t30\t1\tW\ta3\t1\t30\t+\n",
        "line 2: the object s1 ends with a gap",
    ),
    "an object in two runs": (
        "s1\t1\t100\t1\tW\ta1\t1\t100\t+\ns2\t1\t30\t1\tW\ta3\t1\t30\t+\n"
        "s1\t101\t130\t2\tW\ta2\t1\t30\t+\n",
        "line 3: the lines of the object s1 do not follow one another",
    ),
    "a component of few columns": (
        "s1\t1\t100\t1\tW\ta1\n",
        "line 1: a component line holds 9 columns",
    ),
    "a component of another length": (
        "s1\t1\t100\t1\tW\ta1\t1\t99\t+\n",
        "line 1: the component spans \\[1, 99\\] of a1, but 100 bp of the object",
    ),
    "an unknown orientation": (
        "s1\t1\t100\t1\tW\ta1\t1\t100\t1\n",
        "line 1: orientation is \\+, -, \\?, 0 or na, got '1'",
    ),
    "an unknown type": (
        "s1\t1\t100\t1\tX\ta1\t1\t100\t+\n",
        "line 1: component_type is W .* got 'X'",
    ),
    "no component": ("# nothing\n", "holds no component"),
}


@pytest.mark.parametrize("name", list(_AGP_ERRORS))
def test_read_agp_refuses_what_is_not_agp(tmp_path: Path, name: str):
    text, message = _AGP_ERRORS[name]
    path = tmp_path / "in.agp"
    path.write_text(text)
    with pytest.raises(ValueError, match=message):
        read_agp(path)


# ---------------------------------------------------------------------------
# The command line
# ---------------------------------------------------------------------------


def _run(*arguments: str) -> str:
    result = CliRunner().invoke(cli, list(arguments))
    assert result.exit_code == 0, result.output
    return result.output


def test_the_add_command_stores_an_agp_file(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    store_weights(
        path,
        "w",
        np.ones(len(MetaCooler(path).bins())),
        method="x",
        depends_on="pixels",
    )
    agp = tmp_path / "in.agp"
    agp.write_text(AGP)
    _run(
        "scaffolds",
        "add",
        str(path),
        "--agp",
        str(agp),
        "--circular",
        "sA2",
        "--depends-on",
        "pixels,bins.w",
        "--tool",
        "metator scaffolds",
    )
    mc = MetaCooler(path)
    scaffolds = mc.scaffolds
    assert scaffolds is not None
    assert scaffolds.depends_on == ["genome_id", "pixels", "bins/w"]
    assert scaffolds.parameters == {"tool": "metator scaffolds"}
    assert scaffolds.sequences["circular"].tolist() == [False, True, False]
    assert "scaffolds add" in mc.metadata["commands"][-1]
    validate(path, full=True)
    # Without a tool, no parameters.
    _run("scaffolds", "add", str(path), "--agp", str(agp))
    assert _held(path).parameters == {}


def test_the_add_command_reports_a_bad_file(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    agp = tmp_path / "in.agp"
    agp.write_text("s1\t1\t100\tW\n")
    result = CliRunner().invoke(cli, ["scaffolds", "add", str(path), "--agp", str(agp)])
    assert result.exit_code != 0
    assert "an AGP line holds 9 columns" in flat(result.output)


def test_the_drop_command(scaffolded: Path):
    _run("scaffolds", "drop", str(scaffolded))
    assert MetaCooler(scaffolded).scaffolds is None
    output = _run("scaffolds", "drop", str(scaffolded))
    assert "holds no scaffolds: nothing to drop" in output


def test_the_export_command(scaffolded: Path, tmp_path: Path):
    agp = tmp_path / "out.agp"
    _run("scaffolds", "export", str(scaffolded), "-o", str(agp), "--genomes", "MAG_A")
    assert agp.read_text().splitlines()[-1].startswith("sA2\t")
    result = CliRunner().invoke(
        cli, ["scaffolds", "export", str(scaffolded), "-o", str(agp)]
    )
    assert result.exit_code != 0
    assert "already exists" in flat(result.output)
    # Without -o, the standard output.
    result = CliRunner().invoke(cli, ["scaffolds", "export", str(scaffolded), "-q"])
    assert result.exit_code == 0, result.output
    assert result.stdout == AGP
    # --agp names the AGP file scaffolds add reads, not one to write.
    result = CliRunner().invoke(
        cli, ["scaffolds", "export", str(scaffolded), "--agp", str(agp)]
    )
    assert result.exit_code == 2
    # click words it "No such option: --agp" or "No such option '--agp'".
    assert re.search(r"No such option:? '?--agp", flat(result.output))
    # Their sequences are written by sequences export.
    assembly = tmp_path / "assembly.fa"
    sequences = _assembly(assembly)
    fasta = tmp_path / "out.fa"
    _run(
        "sequences",
        "export",
        str(scaffolded),
        "--layout",
        "scaffolds",
        "--genomes",
        "MAG_A",
        "--fasta",
        str(assembly),
        "-o",
        str(fasta),
    )
    assert _records(fasta.read_text())["sA2 [topology=circular]"] == sequences["a3"]


def test_dump_writes_the_scaffolds_and_their_pieces(scaffolded: Path):
    lines = _run("dump", "-t", "scaffolds", "-H", str(scaffolded)).splitlines()
    assert lines == [
        "scaffold\tgenome\tlength\tn_pieces\tcircular",
        "sA1\tMAG_A\t6006\t2\tFalse",
        "sA2\tMAG_A\t3000\t1\tTrue",
        "sB1\tMAG_B\t3906\t2\tFalse",
    ]
    lines = _run("dump", "-t", "pieces", "-H", str(scaffolded)).splitlines()
    assert lines[0] == "\t".join(PIECE_COLUMNS)
    assert lines[1:3] == ["sA1\ta2\t0\t4000\t1\t0", "sA1\ta1\t0\t2000\t-1\t6"]


@pytest.mark.parametrize(
    ("table", "selection", "expected"),
    [
        ("scaffolds", ["--contigs", "a1"], ["sA1"]),
        ("scaffolds", ["--genomes", "MAG_B"], ["sB1"]),
        ("pieces", ["--contigs", "a1,b2"], ["sA1\ta1", "sB1\tb2"]),
        ("scaffolds", ["--genomes", "MAG_C"], []),
    ],
)
def test_dump_selects_the_scaffolds_of_contigs(
    scaffolded: Path, table: str, selection: list[str], expected: list[str]
):
    lines = _run("dump", "-t", table, *selection, str(scaffolded)).splitlines()
    width = 1 if table == "scaffolds" else 2
    assert ["\t".join(line.split("\t")[:width]) for line in lines] == expected


def test_dump_of_a_map_without_scaffolds(tmp_path: Path):
    path = _map(tmp_path / "bare.metacool")
    assert _run("dump", "-t", "scaffolds", "-H", str(path)).splitlines() == [
        "scaffold\tgenome\tlength\tn_pieces\tcircular"
    ]
    assert _run("dump", "-t", "pieces", "-H", str(path)).splitlines() == [
        "\t".join(PIECE_COLUMNS)
    ]
    prefix = tmp_path / "out"
    _run("dump", "-t", "all", "--prefix", str(prefix), str(path))
    assert not Path(f"{prefix}.scaffolds.tsv").exists()


def test_dump_all_writes_the_scaffolds(scaffolded: Path, tmp_path: Path):
    prefix = tmp_path / "out"
    _run("dump", "-t", "all", "--prefix", str(prefix), str(scaffolded))
    assert len(Path(f"{prefix}.scaffolds.tsv").read_text().splitlines()) == 3
    assert len(Path(f"{prefix}.pieces.tsv").read_text().splitlines()) == 5


def test_the_tree_command_shows_the_group(scaffolded: Path):
    output = _run("tree", str(scaffolded))
    assert "scaffolds/" in output
    assert "pieces/" in output
