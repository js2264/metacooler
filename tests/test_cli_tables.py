"""metacooler clusters and metacooler links: clustering rounds and link sets
added to a map from tables, or dropped (docs/cli.md#clusters,
docs/cli.md#links)."""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from _cli_output import flat
from click.testing import CliRunner
from test_links import HOST_ENDS, HOSTS, _map

from metacooler._version import __version__
from metacooler.api import MetaCooler
from metacooler.cli._options import map_name
from metacooler.cli.main import cli
from metacooler.io.clusters import describe_rounds, write_clusters
from metacooler.io.dump import dump_table
from metacooler.io.links import write_links
from metacooler.schema import validate


@pytest.fixture(scope="module")
def built(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A map with the rounds bins and mge, built once: tests copy it."""
    return _map(tmp_path_factory.mktemp("tables") / "map.metacool")


@pytest.fixture
def mapped(built: Path, tmp_path: Path) -> Path:
    import shutil

    path = tmp_path / "map.metacool"
    shutil.copy(built, path)
    return path


def _run(*args: object) -> tuple[int, str]:
    result = CliRunner().invoke(cli, [str(arg) for arg in args])
    return result.exit_code, flat(result.output)


def _json(*args: object) -> Any:
    """What a command prints with --json, read back."""
    result = CliRunner().invoke(cli, [str(arg) for arg in args] + ["--json"])
    assert result.exit_code == 0, result.output
    return json.loads(result.output)


def _write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def _names(mc: MetaCooler) -> list[str]:
    return [str(entry["name"]) for entry in mc.cluster_rounds]


def _members(mc: MetaCooler, round: str) -> dict[str, list[str]]:
    members = mc.cluster_members(round)
    return {
        str(name): sorted(group["contig"].astype(str))
        for name, group in members.groupby("cluster")
    }


# ---------------------------------------------------------------------------
# clusters add
# ---------------------------------------------------------------------------


def test_a_round_of_a_binners_table(mapped: Path, tmp_path: Path):
    """Each contig in one bin; a contig of no bin (NA) in none. The round goes
    after the map's, a curation round."""
    table = _write(
        tmp_path / "vamb.tsv",
        "contigname\tclustername\na1\tV1\na2\tV1\nb1\tV2\nc1\tNA\n",
    )
    code, output = _run(
        "clusters",
        "add",
        mapped,
        "--round",
        "vamb",
        "--contigs",
        table,
        "--contigs-format",
        "vamb",
        "--tool",
        "vamb",
    )
    assert code == 0, output
    mc = MetaCooler(mapped)
    assert _names(mc) == ["bins", "mge", "vamb"]
    assert mc.cluster_rounds[-1] == {
        "name": "vamb",
        "tool": "vamb",
        "curation": True,
        "parameters": {"contigs": str(table)},
    }
    assert _members(mc, "vamb") == {"V1": ["a1", "a2"], "V2": ["b1"]}
    validate(mapped, full=True)
    # A binner's next run keeps it.
    write_clusters(
        mapped,
        ["only"],
        pd.DataFrame({"round": ["only"], "name": ["X"]}),
        pd.DataFrame({"round": ["only"], "cluster": ["X"], "contig": ["a1"]}),
    )
    assert _names(MetaCooler(mapped)) == ["vamb", "only"]


def test_a_round_of_members_and_their_columns(mapped: Path, tmp_path: Path):
    """A contig in two clusters; the clusters' own columns, one empty, and a
    parent in a round of the map."""
    members = _write(
        tmp_path / "members.tsv",
        "bin\tseq\nK1\ta1\nK1\ta2\nK2\ta2\nK2\tb1\n",
    )
    clusters = _write(
        tmp_path / "clusters.tsv",
        "id\tcompleteness\tparent_round\tparent\n"
        "K1\t90.5\tbins\tbin_1\nK2\t40.0\t\t\nK3\t5.0\t\t\n",
    )
    code, output = _run(
        "clusters",
        "add",
        mapped,
        "--round",
        "curated",
        "--members",
        members,
        "--members-format",
        "bin,seq",
        "--clusters",
        clusters,
        "--clusters-format",
        "id",
    )
    assert code == 0, output
    mc = MetaCooler(mapped)
    assert _members(mc, "curated") == {"K1": ["a1", "a2"], "K2": ["a2", "b1"]}
    table = mc.clusters.set_index(["round", "name"]).loc["curated"]
    assert table["completeness"].tolist() == [90.5, 40.0, 5.0]
    assert table.loc["K1", "parent"] == "bin_1"
    assert pd.isna(table.loc["K2", "parent"])
    assert table.loc["K3", "n_contigs"] == 0
    assert mc.cluster_rounds[-1]["tool"] == "metacooler clusters add"
    validate(mapped, full=True)


def test_a_round_dumped_from_a_map(mapped: Path, tmp_path: Path):
    """dump -t members and -t clusters of one round, added back under another
    name: what dump computes is not read."""
    members, clusters = tmp_path / "members.tsv", tmp_path / "clusters.tsv"
    for table, path in (("members", members), ("clusters", clusters)):
        dump_table(str(mapped), table, out=path, header=True)
        dumped = pd.read_csv(path, sep="\t")
        dumped[dumped["round"] == "bins"].to_csv(path, sep="\t", index=False)
    code, output = _run(
        "clusters",
        "add",
        mapped,
        "--round",
        "again",
        "--members",
        members,
        "--clusters",
        clusters,
    )
    assert code == 0, output
    mc = MetaCooler(mapped)
    assert _members(mc, "again") == _members(mc, "bins")
    # The statistics dump computed are not stored: they are the map's.
    assert "n50" not in mc.clusters.columns


def test_the_round_of_its_name_from_a_dump_of_every_round(mapped: Path, tmp_path: Path):
    """A dump of another map's rounds: those of the round added, by name."""
    import shutil

    other = tmp_path / "other.metacool"
    shutil.copy(mapped, other)
    members, clusters = tmp_path / "members.tsv", tmp_path / "clusters.tsv"
    dump_table(str(other), "members", out=members, header=True)
    dump_table(str(other), "clusters", out=clusters, header=True)
    code, output = _run(
        "clusters",
        "add",
        mapped,
        "--round",
        "mge",
        "--replace",
        "--members",
        members,
        "--clusters",
        clusters,
    )
    assert code == 0, output
    mc = MetaCooler(mapped)
    assert _names(mc) == ["bins", "mge"]
    assert _members(mc, "mge") == _members(MetaCooler(other), "mge")


def test_a_members_table_of_two_rounds_is_refused(mapped: Path, tmp_path: Path):
    members = tmp_path / "members.tsv"
    dump_table(str(mapped), "members", out=members, header=True)
    code, output = _run("clusters", "add", mapped, "--round", "x", "--members", members)
    assert code != 0
    assert (
        "holds the members of 2 rounds (bins, mge), none called 'x': give those of one"
        in output
    )


def test_a_round_of_the_maps_name(mapped: Path, tmp_path: Path):
    table = _write(tmp_path / "bins.tsv", "contig_name\tgenome_name\na1\tZ\n")
    code, output = _run(
        "clusters", "add", mapped, "--round", "bins", "--contigs", table
    )
    assert code != 0
    assert "has a round 'bins' already" in output
    assert "--replace" in output
    code, output = _run(
        "clusters", "add", mapped, "--round", "bins", "--contigs", table, "--replace"
    )
    assert code == 0, output
    mc = MetaCooler(mapped)
    assert _names(mc) == ["mge", "bins"]
    assert _members(mc, "bins") == {"Z": ["a1"]}


@pytest.mark.parametrize(
    ("args", "message"),
    [
        ([], "as a --contigs table or a --members table, and not both"),
        (["--contigs", "T", "--members", "T"], "and not both"),
        (["--members", "T", "--contigs-format", "1,2"], "give --members-format"),
        (["--contigs", "T", "--members-format", "1,2"], "give --contigs-format"),
        (["--contigs", "T", "--clusters-format", "id"], "how to read a --clusters"),
    ],
)
def test_clusters_add_refuses(mapped: Path, tmp_path: Path, args, message: str):
    table = _write(tmp_path / "t.tsv", "contig_name\tgenome_name\na1\tZ\n")
    args = [str(table) if arg == "T" else arg for arg in args]
    code, output = _run("clusters", "add", mapped, "--round", "x", *args)
    assert code != 0
    assert message in output


def test_what_a_round_read_from_tables_refuses(tmp_path: Path):
    from metacooler.io.clusters import read_round

    members = _write(tmp_path / "members.tsv", "cluster\tcontig\nK1\ta1\n")
    cases: list[tuple[dict[str, Any], type[Exception], str]] = [
        ({}, ValueError, "a contig-to-cluster table .* or a members table"),
        (
            {"members": members, "contigs": members},
            ValueError,
            "and not both",
        ),
        ({"members": tmp_path / "nope.tsv"}, FileNotFoundError, "not found"),
        ({"members": _write(tmp_path / "empty.tsv", "")}, ValueError, "is empty"),
        (
            {"members": members, "members_format": "cluster,NA"},
            ValueError,
            "every column",
        ),
        (
            {
                "members": members,
                "clusters": _write(
                    tmp_path / "twice.tsv", "cluster\tx\nK1\t1\nK1\t2\n"
                ),
            },
            ValueError,
            "names 1 cluster\\(s\\) more than once: K1",
        ),
        (
            {
                "members": members,
                "clusters": _write(
                    tmp_path / "rounds.tsv", "round\tcluster\nr1\tK1\nr2\tK2\n"
                ),
            },
            ValueError,
            "holds the clusters of 2 rounds \\(r1, r2\\), none called 'x'",
        ),
    ]
    for kwargs, error, message in cases:
        with pytest.raises(error, match=message):
            read_round("x", **kwargs)


# ---------------------------------------------------------------------------
# clusters list
# ---------------------------------------------------------------------------


def _list(path: Path) -> str:
    """``clusters list``'s output, wide enough for a row to hold one line."""
    result = CliRunner().invoke(
        cli, ["clusters", "list", str(path)], env={"COLUMNS": "200"}
    )
    assert result.exit_code == 0, result.output
    return result.output


def test_clusters_list(mapped: Path, tmp_path: Path):
    """One row per round, in order: its tool, its clusters, the contigs they
    hold, a contig of two clusters once, and their length; whether it is a
    curation round, and whether its clusters are the genomes."""
    members = _write(
        tmp_path / "members.tsv", "cluster\tcontig\nK1\ta1\nK1\ta2\nK2\ta2\n"
    )
    genomes = _write(
        tmp_path / "genomes.tsv",
        "contig_name\tgenome_name\n"
        + "".join(
            f"{c}\t{c[0].upper()}\n" for c in ("a1", "a2", "a3", "b1", "b2", "b3", "c1")
        ),
    )
    for name, option, table in (
        ("shared", "--members", members),
        ("final", "--contigs", genomes),
    ):
        code, output = _run("clusters", "add", mapped, "--round", name, option, table)
        assert code == 0, output
    rounds = describe_rounds(mapped)
    assert [
        (r["name"], r["n_clusters"], r["n_contigs"], r["length"], r["curation"])
        for r in rounds
    ] == [
        ("bins", 2, 6, 15_000, False),
        ("mge", 2, 3, 5_000, False),
        ("shared", 2, 2, 6_000, True),
        ("final", 3, 7, 17_000, True),
    ]
    assert [r["genomes"] for r in rounds] == [False, False, False, True]
    assert rounds[0]["tool"] is None
    assert rounds[0]["stored"] == {"name": "bins"}
    assert rounds[2]["tool"] == "metacooler clusters add"
    assert rounds[2]["version"] == __version__
    assert rounds[2]["stored"] == {
        "name": "shared",
        "tool": "metacooler clusters add",
        "version": __version__,
        "curation": True,
        "parameters": {"members": str(members)},
    }
    output = flat(_list(mapped))
    tool = f"metacooler clusters add {__version__}"
    for row in (
        "Round ┃ Tool ┃ Clusters ┃ Contigs ┃ Length ┃ Curation ┃ Genomes",
        "bins - 2 6 15.0 kb no no",
        "mge - 2 3 5.0 kb no no",
        f"shared {tool} 2 2 6.0 kb yes no",
        f"final {tool} 3 7 17.0 kb yes yes",
    ):
        assert row in output, output
    assert "Date" not in output
    assert "Clustering rounds: map.metacool" in output
    assert _json("clusters", "list", mapped) == rounds


def test_clusters_list_with_dates_or_none(mapped: Path):
    """A date shows when a round stores one; a map without rounds says how
    to add one, and its JSON is an empty list."""
    write_clusters(
        mapped,
        [{"name": "final", "tool": "metator", "version": "1.3", "date": "2026-11-02"}],
        pd.DataFrame({"round": ["final"], "name": ["bin_1"]}),
        pd.DataFrame(
            {"round": ["final"] * 2, "cluster": ["bin_1"] * 2, "contig": ["a1", "u1"]}
        ),
    )
    output = flat(_list(mapped))
    assert "Round ┃ Tool ┃ Date ┃ Clusters" in output
    assert "final metator 1.3 2026-11-02 1 2 3.0 kb no no" in output
    code, output = _run("clusters", "drop", mapped, "--all")
    assert code == 0, output
    output = flat(_list(mapped))
    assert "No clustering rounds in" in output
    assert "add one with 'metacooler clusters add'" in output
    assert _json("clusters", "list", mapped) == []


# ---------------------------------------------------------------------------
# clusters drop
# ---------------------------------------------------------------------------


def test_clusters_drop(mapped: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture):
    code, output = _run("clusters", "drop", mapped, "mge")
    assert code == 0, output
    assert _names(MetaCooler(mapped)) == ["bins"]
    code, output = _run("clusters", "drop", mapped, "nope")
    assert code != 0
    assert "Not clustering rounds of" in output
    for args, message in (([], "Name the rounds"), (["bins", "--all"], "and not both")):
        code, output = _run("clusters", "drop", mapped, *args)
        assert code != 0
        assert message in output
    code, output = _run("clusters", "drop", mapped, "--all")
    assert code == 0, output
    assert MetaCooler(mapped).cluster_rounds == []
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        code, output = _run("clusters", "drop", mapped, "--all")
    assert code == 0
    assert "holds no clustering rounds: nothing to drop" in caplog.text + output


# ---------------------------------------------------------------------------
# links add
# ---------------------------------------------------------------------------


def test_a_link_set_of_a_table(mapped: Path, tmp_path: Path):
    """metaTOR's table of hosts, as it writes it."""
    table = _write(
        tmp_path / "mge_hosts.txt",
        "mge\tmag\tsignal\thost\nMGE_1\tMAG_A\t5.5\tTrue\nMGE_2\tMAG_C\t1.0\tFalse\n",
    )
    code, output = _run(
        "links",
        "add",
        mapped,
        "hosts",
        "--table",
        table,
        "--columns",
        "mge,mag",
        "--ends",
        "clusters/mge,genomes",
        "--depends-on",
        "pixels",
        "--tool",
        "metator host",
    )
    assert code == 0, output
    mc = MetaCooler(mapped)
    entry = mc.link_sets["hosts"]
    assert entry["ends"] == ("clusters/mge", "genomes")
    assert entry["directed"] is True
    assert entry["depends_on"] == ["pixels", "clusters/mge", "genome_id"]
    assert entry["parameters"] == {"tool": "metator host"}
    links = mc.links("hosts")
    assert links[["source", "target", "signal"]].values.tolist() == [
        ["MGE_2", "MAG_C", 1.0],
        ["MGE_1", "MAG_A", 5.5],
    ]
    validate(mapped, full=True)


def test_an_undirected_set_dumped_from_a_map(mapped: Path, tmp_path: Path):
    first = _write(
        tmp_path / "near.tsv", "source\ttarget\nMAG_B\tMAG_A\nMAG_A\tMAG_C\n"
    )
    code, output = _run(
        "links",
        "add",
        mapped,
        "near",
        "--table",
        first,
        "--ends",
        "genomes,genomes",
        "--undirected",
    )
    assert code == 0, output
    code, output = _run(
        "links", "add", mapped, "far", "--table", first, "--ends", "genomes,genomes"
    )
    assert code == 0, output
    dumped = tmp_path / "links.tsv"
    dump_table(str(mapped), "links", out=dumped, header=True)
    # Of several sets, those of the set added.
    code, output = _run(
        "links",
        "add",
        mapped,
        "near",
        "--table",
        dumped,
        "--ends",
        "genomes,genomes",
        "--undirected",
        "--replace",
    )
    assert code == 0, output
    mc = MetaCooler(mapped)
    assert mc.link_sets["near"]["n_links"] == 2
    assert mc.link_sets["near"]["directed"] is False
    code, output = _run(
        "links", "add", mapped, "other", "--table", dumped, "--ends", "genomes,genomes"
    )
    assert code != 0
    assert "holds the links of 2 sets (far, near), none called 'other'" in output


@pytest.mark.parametrize(
    ("args", "message"),
    [
        (["--ends", "genomes"], "--ends names two ends, SOURCE,TARGET"),
        (["--ends", "genomes,"], "--ends names two ends"),
        (["--ends", "genomes,bins"], "bins"),
    ],
)
def test_links_add_refuses(mapped: Path, tmp_path: Path, args, message: str):
    table = _write(tmp_path / "t.tsv", "source\ttarget\nMAG_A\tMAG_B\n")
    code, output = _run("links", "add", mapped, "x", "--table", table, *args)
    assert code != 0
    assert message in output


def test_a_link_set_of_the_maps_name(mapped: Path, tmp_path: Path):
    table = _write(tmp_path / "t.tsv", "source\ttarget\nMAG_A\tMAG_B\n")
    assert (
        _run(
            "links", "add", mapped, "x", "--table", table, "--ends", "genomes,genomes"
        )[0]
        == 0
    )
    code, output = _run(
        "links", "add", mapped, "x", "--table", table, "--ends", "genomes,genomes"
    )
    assert code != 0
    assert "has a link set 'x' already" in output


# ---------------------------------------------------------------------------
# links list
# ---------------------------------------------------------------------------


def test_links_list(mapped: Path):
    """One row per set, by name: its ends, one way or both, its links and
    columns, its tool and what it was found from."""
    write_links(
        mapped,
        "hosts",
        HOSTS,
        ends=HOST_ENDS,
        parameters={"tool": "metator host", "min_share": 10},
        depends_on="pixels",
    )
    write_links(
        mapped,
        "near",
        pd.DataFrame({"source": ["MAG_B"], "target": ["MAG_A"]}),
        ends=("genomes", "genomes"),
        directed=False,
    )
    result = CliRunner().invoke(
        cli, ["links", "list", str(mapped)], env={"COLUMNS": "200"}
    )
    assert result.exit_code == 0, result.output
    output = flat(result.output)
    for row in (
        "Link sets: map.metacool",
        "Set ┃ Ends ┃ Links ┃ Columns ┃ Tool ┃ Depends on ┃",
        "hosts clusters/mge → genomes 3 signal, contigs, host, note metator host "
        "pixels, clusters/mge, genome_id",
        "near genomes ↔ genomes 1 - - genome_id",
    ):
        assert row in output, output
    assert "Unresolved" not in output
    listed = _json("links", "list", mapped)
    assert listed == [
        {"name": name, **entry, "ends": list(entry["ends"])}
        for name, entry in MetaCooler(mapped).link_sets.items()
    ]
    assert listed[0]["parameters"] == {"tool": "metator host", "min_share": 10}
    code, output = _run("links", "drop", mapped, "--all")
    assert code == 0, output
    code, output = _run("links", "list", mapped)
    assert code == 0, output
    assert "No link sets in" in output
    assert "add one with 'metacooler links add'" in output
    assert _json("links", "list", mapped) == []


def test_a_listing_names_a_map_by_its_file_and_entry():
    assert map_name("results/gut.metacool") == "gut.metacool"
    assert map_name("results/gut.mmetacool::entries/T0") == "gut.mmetacool::entries/T0"


# ---------------------------------------------------------------------------
# links drop
# ---------------------------------------------------------------------------


def test_links_drop(mapped: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture):
    table = _write(tmp_path / "t.tsv", "source\ttarget\nMAG_A\tMAG_B\n")
    for name in ("x", "y", "z"):
        assert (
            _run(
                "links",
                "add",
                mapped,
                name,
                "--table",
                table,
                "--ends",
                "genomes,genomes",
            )[0]
            == 0
        )
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        code, output = _run("links", "drop", mapped, "x", "nope")
    assert code == 0, output
    assert "holds no link set 'nope'" in caplog.text + output
    assert list(MetaCooler(mapped).link_sets) == ["y", "z"]
    for args, message in (([], "Name the link sets"), (["y", "--all"], "and not both")):
        code, output = _run("links", "drop", mapped, *args)
        assert code != 0
        assert message in output
    code, output = _run("links", "drop", mapped, "--all")
    assert code == 0, output
    assert MetaCooler(mapped).link_sets == {}
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        code, output = _run("links", "drop", mapped, "--all")
    assert "holds no link set: nothing to drop" in caplog.text + output
