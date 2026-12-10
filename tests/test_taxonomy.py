"""The lineages of a map's genomes (docs/format.md#taxonomy).

A tool that classifies genomes stores them with ``write_taxonomy``
(``metacooler taxonomy add`` those of GTDB-Tk's and geNomad's tables, read by
``read_lineages``); ``MetaCooler.taxonomy`` reads them back, but the lineage
of a genome whose contigs changed since it was found; ``validate`` checks
them; and the writers carry each lineage to the genome that holds its
contigs.
"""

from __future__ import annotations

import io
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
from test_columns import _move_behind_metacoolers_back
from test_links import ASSIGNMENT, _map

from metacooler.api import MetaCooler
from metacooler.cli.main import cli
from metacooler.fingerprints import genome_fingerprints
from metacooler.io import taxonomy as io_taxonomy
from metacooler.io.merge import merge
from metacooler.io.reassign import _not_carried_by_regroup, reassign
from metacooler.io.staging import MapChangedError
from metacooler.io.taxonomy import (
    TAXONOMY_COLUMNS,
    carry_taxonomy,
    drop_taxonomy,
    parse_lineage,
    read_lineages,
    taxonomy_digest,
    write_taxonomy,
)
from metacooler.ops.binnify import binnify
from metacooler.ops.zoomify import zoomify
from metacooler.schema import TAXONOMY_RANKS, MetaCoolerFormatError, check, validate

BACILLUS = "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;" + (
    "g__Bacillus;s__Bacillus subtilis"
)
#: What GTDB-Tk found: MAG_A placed to its species, MAG_B a bacterium it could
#: not place.
GTDBTK = pd.DataFrame(
    {
        "genome": ["MAG_A", "MAG_B"],
        "domain": ["Bacteria", "Bacteria"],
        "phylum": ["Bacillota", ""],
        "genus": ["Bacillus", ""],
        "species": ["Bacillus subtilis", ""],
    }
)
#: What geNomad found: MAG_C a virus.
GENOMAD = pd.DataFrame(
    {
        "genome": ["MAG_C"],
        "domain": ["Viruses"],
        "realm": ["Duplodnaviria"],
        "class": ["Caudoviricetes"],
    }
)
CAUDO = "Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes"


@pytest.fixture(scope="module")
def built(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A map whose genomes are classified, built once: tests copy it."""
    path = _map(tmp_path_factory.mktemp("taxonomy") / "map.metacool")
    write_taxonomy(path, GTDBTK, tool="GTDB-Tk", version="2.4.0", database="R220")
    write_taxonomy(path, GENOMAD, tool="geNomad", version="1.8")
    return path


@pytest.fixture
def classified(built: Path, tmp_path: Path) -> Path:
    path = tmp_path / "map.metacool"
    shutil.copy(built, path)
    return path


def _lineages(path: Path | str) -> dict[str, dict]:
    """The lineages of a map, by genome name."""
    taxonomy = MetaCooler(path).taxonomy
    assert taxonomy is not None
    return taxonomy.set_index("genome").to_dict(orient="index")


def _ranks(path: Path | str, genome: str) -> dict[str, str]:
    """The ranks a genome was assigned, those it was not left out."""
    row = _lineages(path)[genome]
    return {rank: row[rank] for rank in TAXONOMY_RANKS if row[rank]}


# ---------------------------------------------------------------------------
# Writing and reading
# ---------------------------------------------------------------------------
def test_the_lineages_are_read_back(classified: Path):
    taxonomy = MetaCooler(classified).taxonomy
    assert taxonomy is not None
    assert list(taxonomy.columns) == list(TAXONOMY_COLUMNS)
    assert taxonomy["genome"].tolist() == ["MAG_A", "MAG_B", "MAG_C"]
    assert _ranks(classified, "MAG_A") == {
        "domain": "Bacteria",
        "phylum": "Bacillota",
        "genus": "Bacillus",
        "species": "Bacillus subtilis",
    }
    assert _ranks(classified, "MAG_B") == {"domain": "Bacteria"}
    lineages = _lineages(classified)
    assert (lineages["MAG_A"]["tool"], lineages["MAG_A"]["database"]) == (
        "GTDB-Tk",
        "R220",
    )
    assert (lineages["MAG_C"]["tool"], lineages["MAG_C"]["version"]) == (
        "geNomad",
        "1.8",
    )
    with h5py.File(classified, "r") as f:
        node = f["taxonomy"]
        assert json.loads(node.attrs["sources"]) == [
            {"tool": "GTDB-Tk", "version": "2.4.0", "database": "R220"},
            {"tool": "geNomad", "version": "1.8", "database": ""},
        ]
        table = node["table"]
        assert list(table) == [
            "genome_id",
            "source",
            "fingerprint",
            *TAXONOMY_RANKS,
        ]
        assert table["genome_id"].dtype == np.int32
        assert table["fingerprint"].dtype == np.uint64
        assert table["species"].dtype.kind == "S"
        prints = genome_fingerprints(
            f["contigs"]["name"][()],
            f["contigs"]["genome_id"][()],
            len(f["genomes"]["name"]),
        )
        assert table["fingerprint"][()].tolist() == prints[[1, 2, 3]].tolist()
    validate(classified, full=True)


def test_a_map_without_them(tmp_path: Path):
    assert MetaCooler(_map(tmp_path / "plain.metacool")).taxonomy is None


def test_the_lineages_are_a_copy(classified: Path):
    mc = MetaCooler(classified)
    taxonomy = mc.taxonomy
    assert taxonomy is not None
    taxonomy.loc[0, "domain"] = "Archaea"
    shown = mc.taxonomy
    assert shown is not None and shown.loc[0, "domain"] == "Bacteria"


def test_a_new_lineage_replaces_the_genomes_own(classified: Path):
    write_taxonomy(
        classified,
        pd.DataFrame({"genome": ["MAG_A"], "domain": ["Archaea"]}),
        tool="GTDB-Tk",
        version="2.5.0",
        database="R226",
    )
    assert _ranks(classified, "MAG_A") == {"domain": "Archaea"}
    assert _ranks(classified, "MAG_B") == {"domain": "Bacteria"}
    with h5py.File(classified, "r") as f:
        tools = [
            entry["version"] for entry in json.loads(f["taxonomy"].attrs["sources"])
        ]
    assert tools == ["2.4.0", "1.8", "2.5.0"]
    # A source no lineage is of any more goes, and one given again is reused.
    write_taxonomy(
        classified,
        pd.DataFrame({"genome": ["MAG_B"], "domain": ["Archaea"]}),
        tool="GTDB-Tk",
        version="2.5.0",
        database="R226",
    )
    with h5py.File(classified, "r") as f:
        tools = [
            entry["version"] for entry in json.loads(f["taxonomy"].attrs["sources"])
        ]
    assert tools == ["1.8", "2.5.0"]
    validate(classified, full=True)


def test_genomes_the_map_has_not(classified: Path, caplog: pytest.LogCaptureFixture):
    table = pd.DataFrame(
        {
            "genome": ["MAG_Q", "__unbinned__", "MAG_A", "MAG_B"],
            "domain": ["Bacteria", "Bacteria", "Archaea", ""],
        }
    )
    with caplog.at_level(logging.INFO, logger="metacooler"):
        write_taxonomy(classified, table, tool="mine")
    assert "are not genomes of the map, and are skipped: 'MAG_Q'" in caplog.text
    assert "__unbinned__ holds the contigs no genome holds" in caplog.text
    assert "have no lineage: the tool did not classify them" in caplog.text
    assert _ranks(classified, "MAG_A") == {"domain": "Archaea"}
    # Not classified by the run: MAG_B keeps its lineage.
    assert _lineages(classified)["MAG_B"]["tool"] == "GTDB-Tk"
    with pytest.raises(ValueError, match=r"none of its genomes \('MAG_Q'\)"):
        write_taxonomy(
            classified, pd.DataFrame({"genome": ["MAG_Q"], "domain": ["x"]}), tool="t"
        )
    with pytest.raises(ValueError, match="gives none of the map's genomes a lineage"):
        write_taxonomy(
            classified, pd.DataFrame({"genome": ["MAG_A"], "domain": [""]}), tool="t"
        )


@pytest.mark.parametrize(
    ("table", "options", "message"),
    [
        (GTDBTK.drop(columns="genome"), {}, "lacks the column genome"),
        (GTDBTK.assign(rank="x"), {}, "no rank: rank. The ranks are domain"),
        (GTDBTK.assign(genome=["MAG_A", ""]), {}, "needs a genome on every row"),
        (GTDBTK.assign(genome=["MAG_A", None]), {}, "needs a genome on every row"),
        (GTDBTK.assign(genome="MAG_A"), {}, "'MAG_A' is listed twice"),
        (GTDBTK.assign(genus=["Bacillé", ""]), {}, "is not ASCII"),
        (GTDBTK, {"tool": " "}, "tool must name the tool"),
        (GTDBTK, {"tool": "t", "version": 2}, "version must be text"),
    ],
)
def test_tables_that_are_not_lineages_are_refused(
    classified: Path, table: pd.DataFrame, options: dict, message: str
):
    options = {"tool": "GTDB-Tk", **options}
    with pytest.raises(ValueError, match=message):
        write_taxonomy(classified, table, **options)
    assert _ranks(classified, "MAG_C")["class"] == "Caudoviricetes"


def test_a_missing_value_is_an_unassigned_rank(classified: Path):
    table = pd.DataFrame(
        {"genome": ["MAG_A"], "domain": ["Bacteria"], "phylum": [np.nan]}
    )
    write_taxonomy(classified, table, tool="t", commands=["tool --run"])
    assert _ranks(classified, "MAG_A") == {"domain": "Bacteria"}
    assert MetaCooler(classified).metadata["commands"][-1] == "tool --run"


def test_a_write_refuses_a_source_that_changed(classified: Path):
    source = MetaCooler(classified)
    write_taxonomy(classified, GENOMAD, tool="geNomad")
    with pytest.raises(MapChangedError):
        write_taxonomy(classified, GENOMAD, tool="geNomad", source=source)


def test_drop_taxonomy(classified: Path, tmp_path: Path):
    assert drop_taxonomy(classified) is True
    assert MetaCooler(classified).taxonomy is None
    assert drop_taxonomy(classified) is False
    validate(classified, full=True)
    cool = tmp_path / "plain.cool"
    with h5py.File(classified, "r") as src, h5py.File(cool, "w") as dst:
        for key in ("bins", "pixels", "indexes", "chroms"):
            src.copy(src[key], dst, name=key)
        for key, value in src.attrs.items():
            if not key.startswith("metacooler"):
                dst.attrs[key] = value
    with pytest.raises((ValueError, KeyError, MetaCoolerFormatError)):
        drop_taxonomy(cool)


def test_a_failure_leaves_the_map_as_it_was(
    classified: Path, monkeypatch: pytest.MonkeyPatch
):
    def refuse(*_args, **_kwargs):
        raise MetaCoolerFormatError("refused")

    # A scratch group a crash left behind is not in the way.
    with h5py.File(classified, "r+") as f:
        f.create_group(".taxonomy-scratch")
    monkeypatch.setattr(io_taxonomy, "_check_taxonomy", refuse)
    with pytest.raises(MetaCoolerFormatError, match="refused"):
        write_taxonomy(classified, GENOMAD.assign(genome="MAG_A"), tool="geNomad")
    monkeypatch.undo()
    with h5py.File(classified, "r") as f:
        assert ".taxonomy-scratch" in f  # the map was not written
    assert _ranks(classified, "MAG_A")["domain"] == "Bacteria"
    write_taxonomy(classified, GENOMAD.assign(genome="MAG_A"), tool="geNomad")
    with h5py.File(classified, "r") as f:
        assert ".taxonomy-scratch" not in f
    assert _ranks(classified, "MAG_A")["domain"] == "Viruses"


# ---------------------------------------------------------------------------
# A lineage describes the genome's contigs
# ---------------------------------------------------------------------------
def test_the_lineage_of_a_genome_whose_contigs_changed_is_not_shown(
    classified: Path, caplog: pytest.LogCaptureFixture
):
    _move_behind_metacoolers_back(classified)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        lineages = _lineages(classified)
    assert list(lineages) == ["MAG_C"]
    assert "the lineage of 2 genome(s) is not shown" in caplog.text
    assert "('MAG_A', 'MAG_B')" in caplog.text
    (row,) = [r for r in check(classified) if r.name == "genome rows"]
    assert not row.ok
    assert "2 /taxonomy row(s) describe other contigs" in row.detail
    assert "2 genome(s) hold other contigs than their /genomes row" in row.detail
    validate(classified, full=True)
    # The next write drops them.
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        write_taxonomy(classified, GENOMAD, tool="geNomad", version="1.8")
    assert "Dropped the lineage of 2 genome(s), found for other contigs" in caplog.text
    assert list(_lineages(classified)) == ["MAG_C"]
    assert [r.ok for r in check(classified) if r.name == "genome rows"] == [False]


def test_the_lineage_of_a_genome_the_map_no_longer_has(classified: Path):
    with h5py.File(classified, "r+") as f:
        f["taxonomy/table/genome_id"][2] = 99
    assert list(_lineages(classified)) == ["MAG_A", "MAG_B"]
    (row,) = [r for r in check(classified) if r.name == "genome rows"]
    assert "'#99'" in row.detail
    validate(classified, full=True)


def test_a_map_whose_genomes_check_cannot_read(classified: Path):
    with h5py.File(classified, "r+") as f:
        del f["taxonomy/table/species"]
    (row,) = [r for r in check(classified) if r.name == "genome rows"]
    assert not row.ok
    assert "/genomes and /taxonomy could not be checked" in row.detail


# ---------------------------------------------------------------------------
# The format, checked
# ---------------------------------------------------------------------------
def _edit(path: Path, change) -> None:
    with h5py.File(path, "r+") as f:
        change(f["taxonomy"])


def _replace(node: h5py.Group, name: str, values) -> None:
    del node[name]
    node.create_dataset(name, data=values)


def _sources(*entries: dict) -> str:
    return json.dumps(list(entries))


ONE = {"tool": "t", "version": "", "database": ""}


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda g: g.attrs.__delitem__("sources"), "has no 'sources' attribute"),
        (lambda g: g.attrs.__setitem__("sources", "[x"), "is not JSON"),
        (lambda g: g.attrs.__setitem__("sources", "[]"), "one or more objects"),
        (
            lambda g: g.attrs.__setitem__("sources", _sources({"tool": "t"})),
            "one or more objects",
        ),
        (
            lambda g: g.attrs.__setitem__("sources", _sources({**ONE, "tool": ""})),
            "one or more objects",
        ),
        (
            lambda g: g.attrs.__setitem__("sources", _sources(ONE, ONE)),
            "lists a source twice",
        ),
        (lambda g: g.create_group("extra"), "is none of the members"),
        (lambda g: g.__delitem__("table"), "Missing group: /taxonomy/table"),
        (lambda g: g["table"].__delitem__("genus"), "Missing column"),
        (lambda g: g["table"].create_dataset("x", data=[0]), "none of its own"),
        (lambda g: _replace(g["table"], "genus", [b"x"]), "/taxonomy/table"),
    ],
)
def test_a_group_of_another_structure_is_refused(
    classified: Path, change, message: str
):
    _edit(classified, change)
    with pytest.raises(MetaCoolerFormatError, match=message):
        validate(classified, full=False)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda g: _replace(g["table"], "genome_id", [-1, 2, 3]), "0 or more"),
        (lambda g: _replace(g["table"], "genome_id", [2, 1, 3]), "not sorted"),
        (lambda g: _replace(g["table"], "genome_id", [1, 1, 3]), "not sorted"),
        (lambda g: _replace(g["table"], "genome_id", [1.0, 2, 3]), "integers"),
        (lambda g: _replace(g["table"], "source", [0, 0, 2]), "out of range"),
        (lambda g: _replace(g["table"], "source", [0, 0, 0]), "source of no row"),
        (
            lambda g: _replace(g["table"], "fingerprint", np.zeros(3, np.int64)),
            "must hold uint64",
        ),
        (lambda g: _replace(g["table"], "genus", [1, 2, 3]), "must hold text"),
        (
            lambda g: _replace(g["table"], "genus", ["é".encode(), b"", b""]),
            "must hold ASCII names",
        ),
        (
            lambda g: [
                _replace(g["table"], rank, [b"Bacteria", b"", b"Viruses"])
                for rank in TAXONOMY_RANKS
            ],
            "holds a row of no taxon",
        ),
    ],
)
def test_a_group_that_breaks_the_format_is_refused(
    classified: Path, change, message: str
):
    _edit(classified, change)
    validate(classified, full=False)
    with pytest.raises(MetaCoolerFormatError, match=message):
        validate(classified, full=True)


def test_a_writer_names_drop_taxonomy_for_broken_lineages(classified: Path):
    _edit(classified, lambda g: _replace(g["table"], "source", [0, 0, 0]))
    with pytest.raises(MetaCoolerFormatError, match=r"drop_taxonomy\(.*removes it"):
        write_taxonomy(classified, GENOMAD, tool="geNomad")
    assert drop_taxonomy(classified) is True
    write_taxonomy(classified, GENOMAD, tool="geNomad")
    validate(classified, full=True)


def test_a_map_broken_elsewhere_gets_no_hint(classified: Path, tmp_path: Path):
    with h5py.File(classified, "r+") as f:
        f.attrs["nbins"] = 1
    with pytest.raises(MetaCoolerFormatError) as error:
        write_taxonomy(classified, GENOMAD, tool="geNomad")
    assert "drop_taxonomy" not in str(error.value)
    path = _map(tmp_path / "other.metacool")
    with h5py.File(path, "r+") as f:
        f.attrs["nbins"] = 1
    with pytest.raises(MetaCoolerFormatError) as error:
        write_taxonomy(path, GENOMAD, tool="geNomad")
    assert "drop_taxonomy" not in str(error.value)


def test_a_taxonomy_dataset_gets_the_hint(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    with h5py.File(path, "r+") as f:
        f.create_dataset("taxonomy", data=[1])
    with pytest.raises(MetaCoolerFormatError, match=r"drop_taxonomy\(.*removes it"):
        write_taxonomy(path, GENOMAD, tool="geNomad")
    assert drop_taxonomy(path) is True
    write_taxonomy(path, GENOMAD, tool="geNomad")
    validate(path, full=True)


# ---------------------------------------------------------------------------
# The writers carry each lineage to the genome of its contigs
# ---------------------------------------------------------------------------
def test_a_reassignment_keeps_those_of_the_genomes_that_keep_their_contigs(
    classified: Path, caplog: pytest.LogCaptureFixture
):
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(classified, {**ASSIGNMENT, "a3": "MAG_B"}, inplace=True, layout="keep")
    assert list(_lineages(classified)) == ["MAG_C"]
    assert "Dropped the lineage of 2 genome(s): no genome of the map" in caplog.text
    assert "('MAG_A', 'MAG_B')" in caplog.text
    with h5py.File(classified, "r") as f:
        sources = json.loads(f["taxonomy"].attrs["sources"])
    assert [entry["tool"] for entry in sources] == ["geNomad"]
    validate(classified, full=True)
    # No lineage left: no group.
    reassign(
        classified,
        {**ASSIGNMENT, "a3": "MAG_B", "c1": "MAG_B"},
        inplace=True,
        layout="keep",
    )
    assert MetaCooler(classified).taxonomy is None
    validate(classified, full=True)


def test_a_renamed_genome_keeps_its_lineage(classified: Path):
    renamed = {
        contig: "MAG_X" if genome == "MAG_A" else genome
        for contig, genome in ASSIGNMENT.items()
    }
    reassign(classified, renamed, inplace=True, layout="keep")
    lineages = _lineages(classified)
    assert list(lineages) == ["MAG_B", "MAG_C", "MAG_X"]
    assert lineages["MAG_X"]["species"] == "Bacillus subtilis"
    assert [r.ok for r in check(classified) if r.name == "genome rows"] == [True]
    validate(classified, full=True)


def test_a_regrouping_keeps_them(classified: Path, tmp_path: Path):
    out = tmp_path / "alpha.metacool"
    reassign(classified, ASSIGNMENT, out, layout="genome-then-alpha")
    assert _lineages(out) == _lineages(classified)
    validate(out, full=True)


def test_a_regrouping_names_what_it_would_not_carry(classified: Path):
    with h5py.File(classified, "r+") as f:
        f["taxonomy"].attrs["note"] = "mine"
    lost = _not_carried_by_regroup(MetaCooler(classified))
    assert "the attribute 'note' of /taxonomy" in lost


def test_unbinned_takes_no_lineage(classified: Path, caplog):
    """The contigs of a genome that all go to __unbinned__, which held none,
    are not a genome: its lineage is dropped."""
    reassign(classified, {**ASSIGNMENT, "u1": "MAG_C"}, inplace=True, layout="keep")
    write_taxonomy(classified, GENOMAD, tool="geNomad")
    gone = {**ASSIGNMENT, "c1": "__unbinned__", "u1": "__unbinned__"}
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(classified, gone, inplace=True, layout="keep")
    assert "MAG_C" not in _lineages(classified)
    assert "('MAG_C')" in caplog.text


def test_carry_taxonomy(classified: Path, tmp_path: Path):
    out = _map(tmp_path / "other.metacool")
    with h5py.File(classified, "r") as src, h5py.File(out, "r+") as dst:
        assert carry_taxonomy(src, dst) is True
        assert carry_taxonomy(dst, dst) is True
    assert _lineages(out) == _lineages(classified)
    with h5py.File(_map(tmp_path / "plain.metacool"), "r") as plain:
        with h5py.File(out, "r+") as dst:
            assert carry_taxonomy(plain, dst) is False
        assert taxonomy_digest(plain) == ""


def test_a_rebinning_by_contig_keeps_them(classified: Path, tmp_path: Path):
    out = tmp_path / "coarse.metacool"
    binnify(classified, out, 1_000)
    assert _lineages(out) == _lineages(classified)
    validate(out, full=True)


def test_a_rebinning_by_genome_keeps_them_by_name(classified: Path, tmp_path: Path):
    out = tmp_path / "by-genome.metacool"
    binnify(classified, out, 1_000, level="genome")
    assert _lineages(out) == _lineages(classified)
    assert [r.ok for r in check(out) if r.name == "genome rows"] == [True]
    validate(out, full=True)


def test_a_rebinning_by_genome_drops_those_no_longer_shown(
    classified: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    _move_behind_metacoolers_back(classified)
    out = tmp_path / "by-genome.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(classified, out, 1_000, level="genome")
    assert list(_lineages(out)) == ["MAG_C"]
    assert "Dropped the lineage of 2 genome(s)" in caplog.text


def test_every_level_of_a_zoomified_map_keeps_them(classified: Path, tmp_path: Path):
    out = tmp_path / "multi.mmetacool"
    zoomify(classified, out, resolutions="500,1000")
    for level in ("500", "1000"):
        uri = f"{out}::entries/{level}"
        assert _lineages(uri) == _lineages(classified)
        validate(uri, full=True)


def test_a_merge_keeps_the_first_inputs(
    classified: Path, caplog: pytest.LogCaptureFixture
):
    replica = classified.with_name("replica.metacool")
    shutil.copy(classified, replica)
    out = classified.with_name("merged.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([classified, replica], out)
    assert _lineages(out) == _lineages(classified)
    assert "other lineages" not in caplog.text
    write_taxonomy(replica, GENOMAD.assign(genome="MAG_A"), tool="geNomad")
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([classified, replica], out)
    assert "has other lineages of the genomes than" in caplog.text
    assert _lineages(out) == _lineages(classified)
    validate(out, full=True)


# ---------------------------------------------------------------------------
# The tools' tables
# ---------------------------------------------------------------------------
def test_parse_lineage():
    assert parse_lineage(BACILLUS) == {
        "domain": "Bacteria",
        "phylum": "Bacillota",
        "class": "Bacilli",
        "order": "Bacillales",
        "family": "Bacillaceae",
        "genus": "Bacillus",
        "species": "Bacillus subtilis",
    }
    assert parse_lineage("d__Viruses; r__Riboviria ;k__;") == {
        "domain": "Viruses",
        "realm": "Riboviria",
        "kingdom": "",
    }
    assert parse_lineage("Unclassified") == {}
    assert parse_lineage("") == {}
    with pytest.raises(ValueError, match="'Bacteria' is no rank of a lineage"):
        parse_lineage("Bacteria;p__Bacillota")
    with pytest.raises(ValueError, match="gives the domain twice"):
        parse_lineage("d__Bacteria;d__Archaea")


def _gtdbtk(path: Path, rows: list[tuple[str, str]]) -> Path:
    lines = ["user_genome\tclassification\tclosest_genome_reference\tnote"]
    lines += [f"{genome}\t{lineage}\tN/A\t" for genome, lineage in rows]
    path.write_text("\n".join(lines) + "\n")
    return path


def test_gtdbtk_summaries(tmp_path: Path):
    bacteria = _gtdbtk(
        tmp_path / "gtdbtk.bac120.summary.tsv",
        [("MAG_A", BACILLUS), ("MAG_B", "Unclassified Bacteria")],
    )
    archaea = _gtdbtk(tmp_path / "gtdbtk.ar53.summary.tsv", [("MAG_Q", "Unclassified")])
    lineages = read_lineages([bacteria, archaea], "gtdbtk").set_index("genome")
    assert list(lineages.columns) == list(TAXONOMY_RANKS)
    assert lineages.loc["MAG_A", "species"] == "Bacillus subtilis"
    assert lineages.loc["MAG_B"].tolist() == ["Bacteria"] + [""] * 8
    assert lineages.loc["MAG_Q"].tolist() == [""] * 9
    broken = _gtdbtk(tmp_path / "broken.tsv", [("MAG_A", BACILLUS), ("MAG_B", "x")])
    with pytest.raises(ValueError, match=r"broken.tsv, line 3: 'x' is no rank"):
        read_lineages([broken], "gtdbtk")
    other = tmp_path / "other.tsv"
    other.write_text("genome\tlineage\nMAG_A\td__Bacteria\n")
    with pytest.raises(ValueError, match=r"lacks the column.*right --format"):
        read_lineages([other], "gtdbtk")


def test_a_table_of_lineages(tmp_path: Path):
    table = tmp_path / "lineages.tsv"
    table.write_text("bin\tlineage\nMAG_A\t" + BACILLUS + "\nMAG_C\td__Viruses\n")
    lineages = read_lineages([table], "table").set_index("genome")
    assert lineages.loc["MAG_C", "domain"] == "Viruses"
    assert lineages.loc["MAG_A", "genus"] == "Bacillus"
    headless = tmp_path / "headless.tsv"
    headless.write_text("MAG_A\t" + BACILLUS + "\n")
    with pytest.raises(ValueError, match="needs a header line"):
        read_lineages([headless], "table")
    wide = tmp_path / "wide.tsv"
    wide.write_text("genome\tlineage\tnote\nMAG_A\td__Bacteria\tx\n")
    with pytest.raises(ValueError, match="holds 3 column"):
        read_lineages([wide], "table")
    with pytest.raises(ValueError, match="fmt must be one of"):
        read_lineages([table], "kraken")


def _genomad(path: Path, rows: list[tuple[str, str]]) -> Path:
    lines = ["seq_name\tlength\ttopology\tvirus_score\ttaxonomy"]
    lines += [f"{contig}\t1000\tLinear\t0.9\t{lineage}" for contig, lineage in rows]
    path.write_text("\n".join(lines) + "\n")
    return path


def test_genomad_summaries(classified: Path, tmp_path: Path, caplog):
    summary = _genomad(
        tmp_path / "virus_summary.tsv",
        [
            ("a1", CAUDO + ";;"),
            ("a2", CAUDO + ";Crassvirales;"),
            ("a3", CAUDO + ";;"),
            ("b1", CAUDO + ";;"),
            ("c1", CAUDO + ";Crassvirales;Intestiviridae"),
            ("u1|provirus_10_500", CAUDO + ";;"),
            ("zz", "Unclassified"),
        ],
    )
    with caplog.at_level(logging.INFO, logger="metacooler"):
        lineages = read_lineages([summary], "genomad", uri=classified)
    lineages = lineages.set_index("genome")
    # MAG_A's contigs agree to the class; MAG_B's b2 and b3 are no virus.
    assert lineages.index.tolist() == ["MAG_A", "MAG_C"]
    assert lineages.loc["MAG_A", "class"] == "Caudoviricetes"
    assert lineages.loc["MAG_A", "order"] == ""
    assert lineages.loc["MAG_C", "family"] == "Intestiviridae"
    assert lineages.loc["MAG_C", "species"] == ""
    assert "1 provirus(es) skipped" in caplog.text
    assert "1 contig(s) of the geNomad virus summaries are not contigs" in caplog.text
    write_taxonomy(classified, lineages.reset_index(), tool="geNomad")
    assert _ranks(classified, "MAG_A")["kingdom"] == "Heunggongvirae"


@pytest.mark.parametrize(
    ("rows", "message"),
    [
        ([("zz", CAUDO)], "None of the 1 contig"),
        ([("c1", CAUDO), ("c1", CAUDO)], "'c1' is listed twice"),
        ([("c1", CAUDO + ";a;b;c")], "more than geNomad's 7"),
    ],
)
def test_genomad_summaries_that_are_refused(
    classified: Path, tmp_path: Path, rows, message: str
):
    summary = _genomad(tmp_path / "virus_summary.tsv", rows)
    with pytest.raises(ValueError, match=message):
        read_lineages([summary], "genomad", uri=classified)


def test_genomad_needs_the_map(tmp_path: Path):
    summary = _genomad(tmp_path / "virus_summary.tsv", [("c1", CAUDO)])
    with pytest.raises(ValueError, match="geNomad classifies contigs"):
        read_lineages([summary], "genomad")


# ---------------------------------------------------------------------------
# dump, tree and the command line
# ---------------------------------------------------------------------------
def _dump(path: Path, *args: str) -> pd.DataFrame:
    result = CliRunner().invoke(cli, ["dump", str(path), *args, "-H"])
    assert result.exit_code == 0, result.output
    return pd.read_csv(io.StringIO(result.output), sep="\t", keep_default_na=False)


def test_dump_prints_them(classified: Path):
    dumped = _dump(classified, "-t", "taxonomy")
    assert list(dumped.columns) == list(TAXONOMY_COLUMNS)
    assert dumped["genome"].tolist() == ["MAG_A", "MAG_B", "MAG_C"]
    assert _dump(classified, "-t", "taxonomy", "--contigs", "c1")[
        "genome"
    ].tolist() == ["MAG_C"]


def test_dump_all_writes_them(classified: Path, tmp_path: Path):
    prefix = tmp_path / "all"
    result = CliRunner().invoke(
        cli, ["dump", str(classified), "-t", "all", "--prefix", str(prefix)]
    )
    assert result.exit_code == 0, result.output
    assert Path(f"{prefix}.taxonomy.tsv").read_text().count("\n") == 3


def test_dump_of_a_map_without_them(tmp_path: Path):
    path = _map(tmp_path / "plain.metacool")
    assert _dump(path, "-t", "taxonomy").empty
    prefix = tmp_path / "all"
    result = CliRunner().invoke(
        cli, ["dump", str(path), "-t", "all", "--prefix", str(prefix)]
    )
    assert result.exit_code == 0, result.output
    assert not Path(f"{prefix}.taxonomy.tsv").exists()


def test_tree_shows_them(classified: Path):
    result = CliRunner().invoke(cli, ["tree", str(classified)])
    assert result.exit_code == 0, result.output
    assert "taxonomy/" in result.output


def test_taxonomy_list(classified: Path):
    """One row per tool, version and database, in the order of the first
    genome each classified, with the genomes it classified."""
    runner = CliRunner()
    result = runner.invoke(
        cli, ["taxonomy", "list", str(classified)], env={"COLUMNS": "200"}
    )
    assert result.exit_code == 0, result.output
    output = flat(result.output)
    for row in (
        "Lineage sources: map.metacool",
        "Tool ┃ Version ┃ Database ┃ Genomes",
        "GTDB-Tk 2.4.0 R220 2",
        "geNomad 1.8 - 1",
    ):
        assert row in output, output
    result = runner.invoke(cli, ["taxonomy", "list", str(classified), "--json"])
    assert result.exit_code == 0, result.output
    assert json.loads(result.output) == [
        {"tool": "GTDB-Tk", "version": "2.4.0", "database": "R220", "n_genomes": 2},
        {"tool": "geNomad", "version": "1.8", "database": "", "n_genomes": 1},
    ]
    assert runner.invoke(cli, ["taxonomy", "drop", str(classified)]).exit_code == 0
    result = runner.invoke(cli, ["taxonomy", "list", str(classified)])
    assert result.exit_code == 0, result.output
    assert "No lineages in" in flat(result.output)
    assert "'metacooler taxonomy add'" in flat(result.output)
    result = runner.invoke(cli, ["taxonomy", "list", str(classified), "--json"])
    assert json.loads(result.output) == []


def test_taxonomy_add_and_drop(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    summary = _gtdbtk(tmp_path / "gtdbtk.bac120.summary.tsv", [("MAG_A", BACILLUS)])
    runner = CliRunner()
    result = runner.invoke(
        cli,
        [
            "taxonomy",
            "add",
            str(path),
            str(summary),
            "--format",
            "gtdbtk",
            "--tool-version",
            "2.4.0",
            "--database",
            "R220",
        ],
    )
    assert result.exit_code == 0, result.output
    lineages = _lineages(path)
    assert lineages["MAG_A"]["species"] == "Bacillus subtilis"
    assert (lineages["MAG_A"]["tool"], lineages["MAG_A"]["database"]) == (
        "GTDB-Tk",
        "R220",
    )
    assert "taxonomy add" in MetaCooler(path).metadata["commands"][-1]
    table = tmp_path / "lineages.tsv"
    table.write_text("genome\tlineage\nMAG_C\td__Viruses\n")
    result = runner.invoke(
        cli, ["taxonomy", "add", str(path), str(table), "-f", "table"]
    )
    assert result.exit_code != 0
    assert "needs --tool" in flat(result.output)
    result = runner.invoke(
        cli,
        ["taxonomy", "add", str(path), str(table), "-f", "table", "--tool", "CAT"],
    )
    assert result.exit_code == 0, result.output
    assert _lineages(path)["MAG_C"]["tool"] == "CAT"
    result = runner.invoke(cli, ["taxonomy", "drop", str(path)])
    assert result.exit_code == 0, result.output
    assert MetaCooler(path).taxonomy is None
    result = runner.invoke(cli, ["taxonomy", "drop", str(path)])
    assert result.exit_code == 0
    assert "holds no lineages" in result.output
