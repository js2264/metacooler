"""Link sets: links between the units of a map (docs/format.md#links).

A tool stores each of its sets of links with ``write_links``; ``MetaCooler``
reads them back, the units named, but not a set whose digests say its units
changed; ``validate`` checks them; and the writers that make a map from a map
carry them, renumbered, or drop them when what they were found from changed.
"""

from __future__ import annotations

import json
import logging
import shutil
from pathlib import Path
from typing import Any

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner

import metacooler
from metacooler.api import MetaCooler
from metacooler.cli.main import cli
from metacooler.io import links as io_links
from metacooler.io.annotate import annotate
from metacooler.io.clusters import drop_clusters, write_clusters
from metacooler.io.create import from_pairs
from metacooler.io.links import (
    carry_links,
    drop_links,
    drop_stale_links,
    stale_links,
    write_links,
)
from metacooler.io.merge import merge
from metacooler.io.mmetacool import create_mmetacool
from metacooler.io.reassign import _not_carried_by_regroup, reassign
from metacooler.io.staging import MapChangedError, staged_edit
from metacooler.io.weights import store_weights
from metacooler.ops.binnify import binnify
from metacooler.ops.zoomify import zoomify
from metacooler.schema import MetaCoolerFormatError, link_end_digest, validate

LENGTHS = {
    "a1": 2_000,
    "a2": 4_000,
    "a3": 3_000,
    "b1": 1_000,
    "b2": 3_000,
    "b3": 2_000,
    "c1": 2_000,
    "u1": 1_000,
}
ASSIGNMENT = {
    "a1": "MAG_A",
    "a2": "MAG_A",
    "a3": "MAG_A",
    "b1": "MAG_B",
    "b2": "MAG_B",
    "b3": "MAG_B",
    "c1": "MAG_C",
    "u1": "__unbinned__",
}
#: A round of mobile elements, its clusters in another order than their names.
ROUNDS = ["bins", "mge"]
CLUSTERS = pd.DataFrame(
    {
        "round": ["bins", "bins", "mge", "mge"],
        "name": ["bin_1", "bin_2", "MGE_2", "MGE_1"],
    }
)
MEMBERS = pd.DataFrame(
    {
        "round": ["bins"] * 6 + ["mge"] * 3,
        "cluster": ["bin_1"] * 3 + ["bin_2"] * 3 + ["MGE_1", "MGE_1", "MGE_2"],
        "contig": ["a1", "a2", "a3", "b1", "b2", "b3", "c1", "u1", "b3"],
    }
)
#: The hosts of the mobile elements, as metaTOR finds them.
HOSTS = pd.DataFrame(
    {
        "source": ["MGE_1", "MGE_1", "MGE_2"],
        "target": ["MAG_B", "MAG_A", "MAG_C"],
        "signal": [3.0, 5.5, 1.0],
        "contigs": [2, 4, 1],
        "host": [True, False, True],
        "note": ["x", "y", "z"],
    }
)
HOST_ENDS = ("clusters/mge", "genomes")


def _map(path: Path, binsize: int = 500) -> Path:
    """A map with two clustering rounds, its contacts drawn at random."""
    pairs = path.with_suffix(".pairs")
    rng = np.random.default_rng(3)
    names = list(LENGTHS)
    rows = []
    for i in range(1500):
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
    from_pairs(
        path, binsize=binsize, pairs=pairs, contig_genome_map=ASSIGNMENT, ps=False
    )
    write_clusters(path, ROUNDS, CLUSTERS, MEMBERS)
    return path


@pytest.fixture(scope="module")
def built(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A map with clustering rounds and the hosts of its mobile elements,
    built once: tests copy it."""
    path = _map(tmp_path_factory.mktemp("links") / "map.metacool")
    write_links(
        path,
        "hosts",
        HOSTS,
        ends=HOST_ENDS,
        parameters={"tool": "metator host", "min_share": 10},
        depends_on="pixels",
    )
    return path


@pytest.fixture
def linked(built: Path, tmp_path: Path) -> Path:
    path = tmp_path / "map.metacool"
    shutil.copy(built, path)
    return path


def _hosts(mc: MetaCooler) -> set[tuple]:
    """The hosts set of a map, by name: one tuple per link."""
    frame = mc.links("hosts")
    return set(frame[["source", "target", "signal"]].itertuples(index=False))


def _near(path: Path | str, **kwargs) -> None:
    """An undirected set between genomes, found from nothing but the genomes."""
    write_links(
        path,
        "near",
        pd.DataFrame({"source": ["MAG_B", "MAG_A"], "target": ["MAG_A", "MAG_C"]}),
        ends=("genomes", "genomes"),
        directed=False,
        **kwargs,
    )


def _sites(path: Path | str, **kwargs) -> None:
    """A set from contigs to the mobile elements, which needs no genome."""
    write_links(
        path,
        "sites",
        pd.DataFrame(
            {"source": ["a2", "b1", "a2"], "target": ["MGE_2", "MGE_1", "MGE_1"]}
        ),
        ends=("contigs", "clusters/mge"),
        **kwargs,
    )


def _sets(path: Path | str) -> list[str]:
    return sorted(MetaCooler(path).link_sets)


# ---------------------------------------------------------------------------
# Storing them, and reading them back
# ---------------------------------------------------------------------------


def test_links_are_stored_and_read_back(built: Path):
    validate(built, full=True)
    mc = MetaCooler(built)
    assert mc.link_sets == {
        "hosts": {
            "ends": ("clusters/mge", "genomes"),
            "directed": True,
            "n_links": 3,
            "columns": ["signal", "contigs", "host", "note"],
            "depends_on": ["pixels", "clusters/mge", "genome_id"],
            "parameters": {"min_share": 10, "tool": "metator host"},
            "unresolved": [],
        }
    }
    frame = mc.links("hosts")
    # By source, then target: MGE_2 is the round's first cluster, MAG_A the
    # first genome after __unbinned__.
    assert frame.to_dict("list") == {
        "source": ["MGE_2", "MGE_1", "MGE_1"],
        "target": ["MAG_C", "MAG_A", "MAG_B"],
        "signal": [1.0, 5.5, 3.0],
        "contigs": [1, 4, 2],
        "host": [True, False, True],
        "note": ["z", "y", "x"],
    }
    with h5py.File(built, "r") as f:
        table = f["links/hosts/table"]
        assert table["source"][()].tolist() == [0, 1, 1]
        assert table["target"][()].tolist() == [3, 1, 2]
        assert table["host"].dtype == bool
        assert json.loads(f["links/hosts"].attrs["digests"]) == {
            end: link_end_digest(f, end) for end in HOST_ENDS
        }


def test_the_sets_read_are_copies(built: Path):
    mc = MetaCooler(built)
    mc.link_sets["hosts"]["n_links"] = 0
    mc.link_sets["hosts"]["parameters"]["tool"] = "other"
    mc.link_sets["hosts"]["columns"].append("other")
    assert mc.link_sets == MetaCooler(built).link_sets


def test_an_unknown_set_is_refused(built: Path):
    with pytest.raises(
        KeyError, match=r"'nope' is not a link set .* its link sets: hosts"
    ):
        MetaCooler(built).links("nope")


def test_a_map_without_links(tmp_path: Path):
    path = _map(tmp_path / "bare.metacool")
    mc = MetaCooler(path)
    assert mc.link_sets == {}
    with pytest.raises(KeyError, match="its link sets: none"):
        mc.links("hosts")
    assert drop_links(path) is False


def test_an_undirected_set_stores_each_link_once(linked: Path):
    _near(linked, commands=["mine --near"])
    validate(linked, full=True)
    mc = MetaCooler(linked)
    assert mc.links("near").to_dict("list") == {
        "source": ["MAG_A", "MAG_A"],
        "target": ["MAG_B", "MAG_C"],
    }
    assert mc.link_sets["near"]["depends_on"] == ["genome_id"]
    assert mc.metadata["commands"][-1] == "mine --near"
    with pytest.raises(ValueError, match="given more than once, in either direction"):
        write_links(
            linked,
            "near",
            pd.DataFrame({"source": ["MAG_B", "MAG_A"], "target": ["MAG_A", "MAG_B"]}),
            ends=("genomes", "genomes"),
            directed=False,
        )


def test_a_set_of_contigs_and_clusters(linked: Path):
    _sites(linked)
    validate(linked, full=True)
    mc = MetaCooler(linked)
    assert mc.links("sites").to_dict("list") == {
        "source": ["a2", "a2", "b1"],
        "target": ["MGE_2", "MGE_1", "MGE_1"],
    }
    assert mc.link_sets["sites"]["depends_on"] == ["clusters/mge"]


def test_writing_a_set_again_replaces_it_alone(linked: Path):
    _near(linked)
    write_links(linked, "hosts", HOSTS.iloc[:1], ends=HOST_ENDS)
    mc = MetaCooler(linked)
    assert mc.link_sets["hosts"]["n_links"] == 1
    assert mc.link_sets["near"]["n_links"] == 2
    validate(linked, full=True)


def test_an_empty_set(linked: Path):
    write_links(linked, "none", HOSTS.iloc[:0], ends=HOST_ENDS)
    validate(linked, full=True)
    frame = MetaCooler(linked).links("none")
    assert len(frame) == 0
    assert list(frame.columns) == list(HOSTS.columns)


def test_nullable_columns_are_stored_as_numbers(linked: Path):
    links = HOSTS[["source", "target"]].copy()
    links["n"] = pd.array([1, 2, 3], dtype="Int64")
    links["flag"] = pd.array([True, False, True], dtype="boolean")
    links["share"] = pd.array([0.5, None, 1.5], dtype="Float64")
    links["label"] = pd.array(["p", "q", "r"], dtype="string")
    write_links(linked, "typed", links, ends=HOST_ENDS)
    with h5py.File(linked, "r") as f:
        table = f["links/typed/table"]
        assert table["n"].dtype.kind == "i"
        assert table["flag"].dtype == bool
        assert table["share"].dtype.kind == "f"
        assert table["label"].dtype.kind == "S"
    frame = MetaCooler(linked).links("typed").set_index("target")
    assert np.isnan(frame.loc["MAG_A", "share"])
    assert frame.loc["MAG_C", "label"] == "r"


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"name": ""}, "A link set's name must be non-empty ASCII"),
        ({"name": "a/b"}, "without '/'"),
        ({"name": ".hidden"}, "not start with '.'"),
        ({"name": "é"}, "non-empty ASCII"),
        ({"ends": ("genomes",)}, "ends are two"),
        ({"ends": "genomes"}, "ends are two"),
        ({"ends": ("clusters/mge", "bins")}, "got 'bins'"),
        ({"ends": ("clusters/", "genomes")}, "got 'clusters/'"),
        ({"ends": ("clusters/plasmids", "genomes")}, "no clustering round 'plasmids'"),
        ({"directed": False}, "its two ends must be the same"),
        ({"links": HOSTS.drop(columns="target")}, "needs a 'source' and a 'target'"),
        (
            {"links": HOSTS.assign(target=["MAG_B", "MAG_Z", "MAG_C"])},
            "whose target is not one of the genomes of the map: MAG_Z",
        ),
        (
            {"links": HOSTS.assign(source=["MGE_1", "bin_1", "MGE_2"])},
            "not one of the clusters of the round 'mge'",
        ),
        (
            {"links": HOSTS.assign(target=["MAG_B", None, "MAG_C"])},
            "row\\(s\\) without a 'target'",
        ),
        (
            {"links": pd.concat([HOSTS, HOSTS.iloc[:1]])},
            "1 link\\(s\\) given more than once",
        ),
        (
            {"links": HOSTS.assign(when=pd.to_datetime(["2026-01-01"] * 3))},
            "stored as numbers or as text",
        ),
        ({"links": HOSTS.rename(columns={"note": "a/b"})}, "HDF5 dataset names"),
        ({"depends_on": ["coverage"]}, "'coverage'"),
        ({"depends_on": ["clusters/plasmids"]}, "'clusters/plasmids'"),
        ({"depends_on": ["bins/ice"]}, "'bins/ice'"),
        ({"parameters": {"x": float("nan")}}, "parameters must be JSON"),
    ],
)
def test_what_is_not_a_link_set_of_the_map_is_refused(
    linked: Path, kwargs: dict, message: str
):
    arguments: dict[str, Any] = {
        "name": "new",
        "links": HOSTS,
        "ends": HOST_ENDS,
        **kwargs,
    }
    with pytest.raises(ValueError, match=message):
        write_links(linked, **arguments)
    assert _sets(linked) == ["hosts"]
    with h5py.File(linked, "r") as f:
        assert ".links-scratch" not in f


def test_drop_links(linked: Path):
    _near(linked)
    assert drop_links(linked, "nope") is False
    assert drop_links(linked, "near") is True
    assert _sets(linked) == ["hosts"]
    # The last set takes the group with it.
    assert drop_links(linked, "hosts") is True
    with h5py.File(linked, "r") as f:
        assert "links" not in f
    _near(linked)
    _sites(linked)
    assert drop_links(linked) is True
    assert drop_links(linked) is False
    validate(linked, full=True)


def test_drop_links_leaves_a_plain_cooler_alone(tmp_path: Path):
    path = tmp_path / "plain.cool"
    cooler.create_cooler(
        str(path),
        pd.DataFrame({"chrom": ["x"], "start": [0], "end": [10]}),
        pd.DataFrame({"bin1_id": [0], "bin2_id": [0], "count": [1]}),
    )
    with pytest.raises(ValueError, match=r"not a \.metacool map"):
        drop_links(path)


def test_links_of_an_entry_of_a_collection(built: Path, tmp_path: Path):
    collection = tmp_path / "maps.mmetacool"
    create_mmetacool(collection, {"one": built})
    uri = f"{collection}::entries/one"
    validate(uri, full=True)
    assert _hosts(MetaCooler(uri)) == _hosts(MetaCooler(built))
    _near(uri)
    assert _sets(uri) == ["hosts", "near"]
    assert drop_links(uri, "near") is True
    validate(uri, full=True)


def test_the_package_exports_the_links_api():
    assert metacooler.write_links is write_links
    assert metacooler.drop_links is drop_links
    assert {"write_links", "drop_links"} <= set(metacooler.__all__)


def test_links_found_from_a_map_changed_since_are_refused(linked: Path):
    mc = MetaCooler(linked)
    _near(linked)
    with pytest.raises(MapChangedError):
        write_links(linked, "new", HOSTS, ends=HOST_ENDS, source=mc)


def test_in_a_session_links_found_before_their_round_changed_are_refused(
    linked: Path,
):
    with staged_edit(linked) as staged:
        mc = MetaCooler(staged)
        members = MEMBERS[MEMBERS["contig"] != "u1"]
        write_clusters(staged, ROUNDS, CLUSTERS, members)
        with pytest.raises(MapChangedError, match="clusters/mge"):
            write_links(staged, "new", HOSTS, ends=HOST_ENDS, source=mc)
        # A set read from the staged map after it is current.
        write_links(staged, "new", HOSTS, ends=HOST_ENDS, source=MetaCooler(staged))
    assert _sets(linked) == ["new"]


# ---------------------------------------------------------------------------
# The format: what validate refuses
# ---------------------------------------------------------------------------


def _corrupt(path: Path, edit) -> None:
    with h5py.File(path, "r+") as f:
        edit(f["links/hosts"])


def _replace(group: h5py.Group, column: str, values) -> None:
    del group[column]
    group.create_dataset(column, data=np.asarray(values))


def _set_attr(name: str, value):
    def edit(group: h5py.Group) -> None:
        group.attrs[name] = value

    return edit


def _del_attr(name: str):
    def edit(group: h5py.Group) -> None:
        del group.attrs[name]

    return edit


def _column(column: str, values):
    def edit(group: h5py.Group) -> None:
        _replace(group["table"], column, values)

    return edit


def _digest(end: str, value: str):
    def edit(group: h5py.Group) -> None:
        digests = json.loads(group.attrs["digests"])
        digests[end] = value
        group.attrs["digests"] = json.dumps(digests)

    return edit


def _undirected(group: h5py.Group) -> None:
    """The set made an undirected one between genomes, a link stored from its
    higher end."""
    group.attrs["ends"] = ["genomes", "genomes"]
    group.attrs["directed"] = False
    group.attrs["depends_on"] = ["pixels", "genome_id"]
    digest = link_end_digest(group.file, "genomes")
    group.attrs["digests"] = json.dumps({"genomes": digest})
    _replace(group["table"], "source", [3, 1, 2])
    _replace(group["table"], "target", [0, 1, 1])


def _unknown_round(group: h5py.Group) -> None:
    group.attrs["ends"] = ["clusters/plasmids", "genomes"]
    group.attrs["depends_on"] = ["clusters/plasmids", "genome_id"]
    digests = json.loads(group.attrs["digests"])
    digests["clusters/plasmids"] = digests.pop("clusters/mge")
    group.attrs["digests"] = json.dumps(digests)


_BROKEN = {
    "no ends": (_del_attr("ends"), "has no 'ends' attribute"),
    "one end": (_set_attr("ends", ["genomes"]), "must be two of"),
    "an unknown end": (_set_attr("ends", ["genomes", "bins"]), "must be two of"),
    "directed is text": (_set_attr("directed", "yes"), "must be a boolean"),
    "no directed": (_del_attr("directed"), "must be a boolean"),
    "undirected between two kinds": (
        _set_attr("directed", False),
        "is undirected, so its two ends must be the same",
    ),
    "no depends_on": (_del_attr("depends_on"), "has no 'depends_on' attribute"),
    "an empty depends_on entry": (
        _set_attr("depends_on", ["pixels", ""]),
        "must be a list of non-empty text",
    ),
    "depends_on lacks its ends": (
        _set_attr("depends_on", ["pixels"]),
        "lacks 'clusters/mge', 'genome_id'",
    ),
    "no parameters": (_del_attr("parameters"), "has no 'parameters' attribute"),
    "parameters not JSON": (_set_attr("parameters", "{"), "is not JSON"),
    "parameters not an object": (
        _set_attr("parameters", "[1]"),
        "must be a JSON object",
    ),
    "digests of other ends": (
        _set_attr("digests", json.dumps({"genomes": "x"})),
        "must hold a non-empty text for each of its ends",
    ),
    "an empty digest": (_digest("genomes", ""), "must hold a non-empty text"),
    "no table": (lambda g: g.__delitem__("table"), "Missing group: /links/hosts/table"),
    "no target": (
        lambda g: g["table"].__delitem__("target"),
        "Missing column in /links/hosts/table: target",
    ),
    "unequal columns": (_column("signal", [1.0]), "unequal lengths"),
    "ids as floats": (_column("source", [0.0, 1.0, 1.0]), "must hold integers"),
    "a source out of range": (_column("source", [0, 1, 2]), "out of range \\[0, 2\\)"),
    "a target out of range": (_column("target", [3, 1, 4]), "out of range \\[0, 4\\)"),
    "unsorted": (_column("source", [1, 0, 1]), "is not sorted by \\(source, target\\)"),
    "a repeated link": (_column("target", [3, 1, 1]), "is not sorted"),
    "undirected, source above target": (
        _undirected,
        "is undirected: each link is stored once",
    ),
}

#: Sets kept as they were while their units changed: not refused, not shown.
_UNMATCHED = {
    "another genomes digest": (_digest("genomes", "0" * 64), ["genomes"]),
    "another round digest": (_digest("clusters/mge", "0" * 64), ["clusters/mge"]),
    "a round it lacks": (_unknown_round, ["clusters/plasmids"]),
}


@pytest.mark.parametrize("name", list(_BROKEN))
def test_validate_refuses_a_broken_set(linked: Path, name: str):
    edit, message = _BROKEN[name]
    _corrupt(linked, edit)
    with pytest.raises(MetaCoolerFormatError, match=message):
        validate(linked, full=True)


def test_validate_refuses_links_that_are_not_a_group(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    with h5py.File(path, "r+") as f:
        f.create_dataset("links", data=[1])
    with pytest.raises(MetaCoolerFormatError, match="/links is not a group"):
        validate(path, full=False)


def test_validate_refuses_a_set_that_is_not_a_group(linked: Path):
    with h5py.File(linked, "r+") as f:
        f["links"].create_dataset("odd", data=[1])
    with pytest.raises(MetaCoolerFormatError, match="/links/odd is not a group"):
        validate(linked, full=False)


def test_validate_refuses_a_set_named_otherwise_than_in_ascii(linked: Path):
    with h5py.File(linked, "r+") as f:
        f["links"].copy(f["links/hosts"], "hôtes")
    with pytest.raises(MetaCoolerFormatError, match="set names must be ASCII"):
        validate(linked, full=False)


def test_opening_a_map_checks_the_structure_only(linked: Path):
    _corrupt(linked, _column("source", [1, 0, 1]))
    MetaCooler(linked)  # opens
    _corrupt(linked, _del_attr("ends"))
    with pytest.raises(MetaCoolerFormatError, match="has no 'ends' attribute"):
        MetaCooler(linked)


def _rename_genome(path: Path, old: str, new: str) -> None:
    """Rename a genome as a writer that knows nothing of link sets does: its
    row keeps its contigs, and every other table is kept as it was."""
    with h5py.File(path, "r+") as f:
        names = [n.decode() for n in f["genomes/name"][()]]
        names[names.index(old)] = new
        del f["genomes/name"]
        f["genomes"].create_dataset("name", data=np.array(names, dtype="S"))


@pytest.mark.parametrize("name", list(_UNMATCHED))
def test_a_set_that_no_longer_matches_is_not_shown(
    linked: Path, name: str, caplog: pytest.LogCaptureFixture
):
    edit, ends = _UNMATCHED[name]
    _sites(linked)
    _corrupt(linked, edit)
    validate(linked, full=True)  # not refused
    mc = MetaCooler(linked)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        assert sorted(mc.link_sets) == ["sites"]
        assert sorted(mc.link_sets) == ["sites"]
    assert mc.unmatched_groups == {"links/hosts": ends}
    # Said once, naming what changed.
    said = [r.getMessage() for r in caplog.records if "/links/hosts" in r.getMessage()]
    assert len(said) == 1 and "are not shown" in said[0]
    with pytest.raises(KeyError, match=r"'hosts' .* is not shown"):
        mc.links("hosts")
    assert len(mc.links("sites")) == 3
    rows = {row.name: row for row in metacooler.check(linked)}
    assert not rows["group ids"].ok
    assert "/links/hosts (" in rows["group ids"].detail


def test_a_set_kept_through_another_writers_edit_is_not_shown(linked: Path):
    """metacooler 0.6.0's reassign keeps /links as it was while it renames a
    genome: the set's ids would name another genome."""
    _rename_genome(linked, "MAG_A", "MAG_Z")
    validate(linked, full=True)
    mc = MetaCooler(linked)
    assert mc.link_sets == {}
    assert mc.unmatched_groups == {"links/hosts": ["genomes"]}
    # A writer keeps it as it is, still not shown; drop_links removes it.
    renamed = HOSTS.replace({"target": {"MAG_A": "MAG_Z"}})
    write_links(linked, "new", renamed, ends=HOST_ENDS)
    assert sorted(MetaCooler(linked).link_sets) == ["new"]
    assert MetaCooler(linked).unmatched_groups == {"links/hosts": ["genomes"]}
    assert drop_links(linked, "hosts") is True
    assert MetaCooler(linked).unmatched_groups == {}
    rows = {row.name: row for row in metacooler.check(linked)}
    assert rows["group ids"].ok


@pytest.mark.parametrize("inplace", [False, True], ids=["new-file", "in-place"])
def test_a_writer_that_renumbers_drops_a_set_that_no_longer_matches(
    linked: Path, inplace: bool, caplog: pytest.LogCaptureFixture
):
    """Renumbered with the digests of the map written, a set whose ids name
    other units would look current: it is dropped instead."""
    _sites(linked)
    _rename_genome(linked, "MAG_A", "MAG_Z")
    out = linked if inplace else linked.with_name("out.metacool")
    assignment = {**ASSIGNMENT, "a1": "MAG_Z", "a2": "MAG_Z", "a3": "MAG_Z"}
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(
            linked,
            assignment,
            None if inplace else out,
            inplace=inplace,
            layout="keep",
        )
    assert "Dropped /links/hosts: the genomes changed" in caplog.text
    mc = MetaCooler(out)
    assert sorted(mc.link_sets) == ["sites"]
    assert mc.unmatched_groups == {}


def test_binnify_drops_a_set_that_no_longer_matches(
    linked: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    _sites(linked)
    _rename_genome(linked, "MAG_A", "MAG_Z")
    out = tmp_path / "coarse.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(linked, out, binsize=1_000)
    assert "Dropped /links/hosts" in caplog.text
    assert sorted(MetaCooler(out).link_sets) == ["sites"]


def test_write_clusters_drops_a_set_that_no_longer_matches(
    linked: Path, caplog: pytest.LogCaptureFixture
):
    """A round written again renumbers the sets of it: one whose genomes
    changed is dropped rather than renumbered."""
    _sites(linked)
    _rename_genome(linked, "MAG_A", "MAG_Z")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        write_clusters(linked, ROUNDS, CLUSTERS.iloc[[0, 1, 3, 2]], MEMBERS)
    assert "Dropped /links/hosts" in caplog.text
    mc = MetaCooler(linked)
    assert sorted(mc.link_sets) == ["sites"]
    assert mc.unmatched_groups == {}


def test_a_set_of_unmatched_clusters_is_not_shown(linked: Path):
    """/clusters written for other contigs is not shown, nor are the sets of
    its rounds, though their own digests hold."""
    with h5py.File(linked, "r+") as f:
        digests = json.loads(f["clusters"].attrs["digests"])
        f["clusters"].attrs["digests"] = json.dumps({key: "0" * 64 for key in digests})
    mc = MetaCooler(linked)
    assert mc.unmatched_groups == {
        "links/hosts": ["clusters/mge"],
        "clusters": ["contigs"],
    }
    assert mc.cluster_rounds == [] and mc.link_sets == {}
    validate(linked, full=True)


def test_two_broken_sets_are_dropped_together(linked: Path):
    _near(linked)
    with h5py.File(linked, "r+") as f:
        for name in ("hosts", "near"):
            del f["links"][name].attrs["parameters"]
    with pytest.raises(
        MetaCoolerFormatError, match=r"set\(s\) hosts, near .* removes them"
    ):
        _near(linked)


def test_a_map_broken_elsewhere_gets_no_links_hint(linked: Path):
    with h5py.File(linked, "r+") as f:
        f.attrs["nbins"] = 1
    with pytest.raises(MetaCoolerFormatError) as error:
        write_links(linked, "new", HOSTS, ends=HOST_ENDS)
    assert "drop_links" not in str(error.value)


def test_a_links_dataset_gets_the_hint(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    with h5py.File(path, "r+") as f:
        f.create_dataset("links", data=[1])
    with pytest.raises(
        MetaCoolerFormatError, match=r"The /links group .* removes them"
    ):
        write_links(path, "new", HOSTS, ends=HOST_ENDS)
    assert drop_links(path) is True


def test_the_digests_follow_what_the_ids_are_rows_of(linked: Path):
    with h5py.File(linked, "r") as f:
        before = {
            end: link_end_digest(f, end)
            for end in ("genomes", "contigs", "clusters/mge")
        }
        assert link_end_digest(f, "clusters/none") != before["clusters/mge"]
        with pytest.raises(ValueError, match="Not an end"):
            link_end_digest(f, "bins")
    # The same genomes, contigs and clusters, the contigs in another order.
    reassign(linked, ASSIGNMENT, inplace=True, layout="genome-then-alpha")
    with h5py.File(linked, "r") as f:
        after = {end: link_end_digest(f, end) for end in before}
    assert after["genomes"] == before["genomes"]
    assert after["clusters/mge"] == before["clusters/mge"]
    assert after["contigs"] != before["contigs"]


# ---------------------------------------------------------------------------
# The writers that make a map from a map carry them, or drop them
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("inplace", [False, True], ids=["new-file", "in-place"])
def test_a_relabelling_that_moves_no_contig_keeps_them(linked: Path, inplace: bool):
    _near(linked)
    _sites(linked)
    before = MetaCooler(linked)
    sets = {name: before.links(name) for name in ("hosts", "near", "sites")}
    out = linked if inplace else linked.with_name("out.metacool")
    reassign(
        linked, ASSIGNMENT, None if inplace else out, inplace=inplace, layout="keep"
    )
    after = MetaCooler(out)
    for name, links in sets.items():
        pd.testing.assert_frame_equal(after.links(name), links)
    validate(out, full=True)


@pytest.mark.parametrize("inplace", [False, True], ids=["new-file", "in-place"])
def test_a_relabelling_that_moves_a_contig_drops_those_of_the_genomes(
    linked: Path, inplace: bool, caplog: pytest.LogCaptureFixture
):
    _sites(linked)
    out = linked if inplace else linked.with_name("out.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(
            linked,
            {**ASSIGNMENT, "a3": "MAG_B"},
            None if inplace else out,
            inplace=inplace,
            layout="keep",
        )
    # The set of contigs and clusters needs no genome: it stays.
    assert _sets(out) == ["sites"]
    assert (
        "Dropped the link set 'hosts': it was found from the contig-to-genome "
        "assignment, which this edit changed. Find them again with the tool that "
        "wrote them (metator host)." in caplog.text
    )
    validate(out, full=True)


def test_a_renamed_genome_keeps_its_links_under_its_name(
    linked: Path, caplog: pytest.LogCaptureFixture
):
    """MAG_A renamed MAG_Z keeps its contigs: its links still hold."""
    _near(linked)
    before = MetaCooler(linked)
    hosts, near = _hosts(before), before.links("near")
    renamed = {"MAG_A": "MAG_Z"}
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(
            linked,
            {c: renamed.get(g, g) for c, g in ASSIGNMENT.items()},
            inplace=True,
            layout="keep",
        )
    after = MetaCooler(linked)
    assert _hosts(after) == {
        (source, renamed.get(target, target), signal)
        for source, target, signal in hosts
    }
    assert after.link_sets["hosts"]["unresolved"] == []
    assert {
        frozenset(pair) for pair in after.links("near").itertuples(index=False)
    } == {
        frozenset(renamed.get(g, g) for g in pair)
        for pair in near.itertuples(index=False)
    }
    assert "link" not in caplog.text
    validate(linked, full=True)


def test_a_regrouping_renumbers_them(linked: Path):
    _near(linked)
    _sites(linked)
    before = MetaCooler(linked)
    out = linked.with_name("alpha.metacool")
    reassign(linked, ASSIGNMENT, out, layout="genome-then-alpha")
    after = MetaCooler(out)
    assert after.contigs["name"].tolist() != before.contigs["name"].tolist()
    assert _hosts(after) == _hosts(before)
    assert after.links("near").equals(before.links("near"))
    # The contigs moved: the set is renumbered, then sorted by their new rows.
    assert set(after.links("sites").itertuples(index=False)) == set(
        before.links("sites").itertuples(index=False)
    )
    with h5py.File(out, "r") as f:
        assert f["links/sites/table/source"][()].tolist() == sorted(
            f["links/sites/table/source"][()].tolist()
        )
    validate(out, full=True)


def test_a_regrouping_that_moves_a_contig_drops_those_of_the_genomes(
    linked: Path, caplog: pytest.LogCaptureFixture
):
    _sites(linked)
    before = MetaCooler(linked).links("sites")
    out = linked.with_name("out.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(linked, {**ASSIGNMENT, "a3": "MAG_B"}, out, layout="genome-then-alpha")
    assert _sets(out) == ["sites"]
    assert set(MetaCooler(out).links("sites").itertuples(index=False)) == set(
        before.itertuples(index=False)
    )
    assert "Dropped the link set 'hosts'" in caplog.text
    validate(out, full=True)


def test_a_round_made_the_genomes_drops_those_of_the_genomes(linked: Path):
    _sites(linked)
    reassign(linked, round="bins", inplace=True, layout="keep")
    assert _sets(linked) == ["sites"]
    validate(linked, full=True)


def test_a_regrouping_names_what_it_would_not_carry(linked: Path):
    with h5py.File(linked, "r+") as f:
        f["links/hosts"].attrs["note"] = "mine"
        f["links/hosts"].create_group("extra")
    lost = _not_carried_by_regroup(MetaCooler(linked))
    assert "the attribute 'note' of /links/hosts" in lost
    assert "/links/hosts/extra" in lost


def test_an_annotation_keeps_them_unless_they_read_its_column(
    linked: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    table = tmp_path / "gc.tsv"
    table.write_text(
        "contig_name\tgc\n"
        + "".join(f"{c}\t0.{k + 1}\n" for k, c in enumerate(LENGTHS))
    )
    annotate(linked, contigs_table=table, inplace=True)
    _near(linked, depends_on="contigs/gc")
    table.write_text(
        "contig_name\tgc\n"
        + "".join(f"{c}\t0.{k + 2}\n" for k, c in enumerate(LENGTHS))
    )
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        annotate(linked, contigs_table=table, inplace=True, replace=True)
    assert _sets(linked) == ["hosts"]
    assert "Dropped the link set 'near': it was found from the column /contigs/gc" in (
        caplog.text
    )


def test_replacing_their_weight_drops_them(linked: Path, caplog):
    n_bins = len(MetaCooler(linked).bins())
    store_weights(linked, "w", np.ones(n_bins), method="x", depends_on="pixels")
    _near(linked, depends_on="bins/w")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        store_weights(
            linked, "w", np.ones(n_bins), method="x", depends_on="pixels", force=True
        )
    assert _sets(linked) == ["hosts"]
    assert "found from the weight /bins/w" in caplog.text


def test_a_weight_dropped_by_a_reassignment_takes_them(linked: Path):
    n_bins = len(MetaCooler(linked).bins())
    store_weights(linked, "w", np.ones(n_bins), method="x", depends_on="genome_id")
    _sites(linked, depends_on="bins/w")
    reassign(linked, {**ASSIGNMENT, "a3": "MAG_B"}, inplace=True, layout="keep")
    assert _sets(linked) == []


def test_clusters_written_again_keep_them_when_their_round_is_the_same(linked: Path):
    before = _hosts(MetaCooler(linked))
    # Another round changes; mge stays, its clusters in another order.
    clusters = pd.concat(
        [
            CLUSTERS.iloc[[1, 0]],
            CLUSTERS.iloc[[3, 2]],
            pd.DataFrame({"round": ["new"], "name": ["n1"]}),
        ]
    )
    members = pd.concat(
        [
            MEMBERS[MEMBERS["round"] == "mge"],
            pd.DataFrame(
                {
                    "round": ["bins", "new"],
                    "cluster": ["bin_1", "n1"],
                    "contig": ["a1", "c1"],
                }
            ),
        ]
    )
    write_clusters(linked, ["mge", "bins", "new"], clusters, members)
    mc = MetaCooler(linked)
    assert _hosts(mc) == before
    with h5py.File(linked, "r") as f:
        # MGE_1 is now the round's first cluster.
        assert f["links/hosts/table/source"][()].tolist() == [0, 0, 1]
    validate(linked, full=True)


@pytest.mark.parametrize(
    ("rounds", "clusters", "members"),
    [
        (ROUNDS, CLUSTERS, MEMBERS[MEMBERS["contig"] != "u1"]),
        (
            ROUNDS,
            CLUSTERS.replace({"MGE_2": "MGE_3"}),
            MEMBERS.replace({"MGE_2": "MGE_3"}),
        ),
        (
            ROUNDS,
            pd.concat([CLUSTERS, pd.DataFrame({"round": ["mge"], "name": ["MGE_3"]})]),
            MEMBERS,
        ),
        (["bins"], CLUSTERS.iloc[:2], MEMBERS.iloc[:6]),
    ],
    ids=["a-member-less", "a-cluster-renamed", "a-cluster-more", "the-round-gone"],
)
def test_clusters_written_again_drop_them_when_their_round_changed(
    linked: Path,
    rounds: list[str],
    clusters: pd.DataFrame,
    members: pd.DataFrame,
    caplog: pytest.LogCaptureFixture,
):
    _near(linked)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        write_clusters(linked, rounds, clusters, members)
    assert _sets(linked) == ["near"]
    assert (
        "Dropped the link set 'hosts': it was found from the clustering round 'mge'"
        in caplog.text
    )
    validate(linked, full=True)


def test_dropping_the_clusters_drops_them(linked: Path, caplog):
    _near(linked)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        assert drop_clusters(linked) is True
    assert _sets(linked) == ["near"]
    assert "Dropped the link set 'hosts'" in caplog.text
    validate(linked, full=True)


def test_stale_links(linked: Path):
    _near(linked, depends_on=["pixels"])
    with h5py.File(linked, "r") as f:
        assert stale_links(f) == {}
        assert stale_links(f, pixels=True) == {"hosts": ["pixels"], "near": ["pixels"]}
        assert stale_links(f, assignment=True) == {
            "hosts": ["genome_id"],
            "near": ["genome_id"],
        }
        assert stale_links(f, rounds=["mge"]) == {"hosts": ["clusters/mge"]}
        assert stale_links(f, contig_columns=["gc"], weights=["ice"]) == {}
    with h5py.File(linked, "r+") as f:
        f["links/near"].attrs["depends_on"] = [b""]  # unreadable: stale
        assert stale_links(f, weights=["ice"]) == {"near": ["bins/ice"]}
        assert drop_stale_links(f) == []
        assert drop_stale_links(f, rounds=["bins"]) == ["near"]
        assert drop_stale_links(f, pixels=True) == ["hosts"]
        assert "links" not in f
        assert stale_links(f, pixels=True) == {}
        assert io_links.linked_rounds(f) == []


def test_carry_links(linked: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture):
    out = tmp_path / "copy.metacool"
    shutil.copy(linked, out)
    with h5py.File(out, "r+") as f:
        del f["links"]
    with h5py.File(linked, "r") as src, h5py.File(out, "r+") as dst:
        assert carry_links(src, dst) == ["hosts"]
    validate(out, full=True)
    with h5py.File(linked, "r+") as f:
        n = len(f["genomes/name"])
        with caplog.at_level(logging.WARNING, logger="metacooler"):
            assert carry_links(f, f, genome_map=np.full(n, -1)) == []
        assert "links" not in f
        assert carry_links(f, f) == []
    assert "the map written does not have the units it links" in caplog.text


def test_carry_links_drops_a_set_whose_units_are_not_the_targets(
    linked: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    """Carried without a map of the genomes, a set needs the same genomes."""
    out = tmp_path / "other.metacool"
    shutil.copy(linked, out)
    _rename_genome(out, "MAG_A", "MAG_Z")
    with h5py.File(out, "r+") as f:
        del f["links"]
    with h5py.File(linked, "r") as src, h5py.File(out, "r+") as dst:
        with caplog.at_level(logging.WARNING, logger="metacooler"):
            assert carry_links(src, dst) == []
        assert "links" not in dst
    assert "does not have the units it links" in caplog.text


def test_a_rebinning_by_contig_keeps_them(linked: Path, tmp_path: Path):
    _sites(linked)
    out = tmp_path / "coarse.metacool"
    binnify(linked, out, 1_000)
    assert _hosts(MetaCooler(out)) == _hosts(MetaCooler(linked))
    assert _sets(out) == ["hosts", "sites"]
    validate(out, full=True)


def test_a_rebinning_drops_those_of_a_weight(
    linked: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    n_bins = len(MetaCooler(linked).bins())
    store_weights(linked, "w", np.ones(n_bins), method="x", depends_on="pixels")
    _near(linked, depends_on="bins/w")
    out = tmp_path / "coarse.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(linked, out, 1_000)
    assert _sets(out) == ["hosts"]
    assert "Dropped the link set 'near': it was found from the weight /bins/w" in (
        caplog.text
    )


def test_a_rebinning_by_genome_drops_them(
    linked: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    out = tmp_path / "by-genome.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(linked, out, 1_000, level="genome")
    assert _sets(out) == []
    assert (
        "The link set(s) 'hosts' of " in caplog.text
        and "binned by genome, it has none of its contigs" in caplog.text
    )
    validate(out, full=True)


def test_every_level_of_a_zoomified_map_keeps_them(linked: Path, tmp_path: Path):
    out = tmp_path / "multi.mmetacool"
    zoomify(linked, out, resolutions="500,1000")
    for level in ("500", "1000"):
        uri = f"{out}::entries/{level}"
        assert _hosts(MetaCooler(uri)) == _hosts(MetaCooler(linked))
        validate(uri, full=True)


def test_a_merge_keeps_those_not_found_from_the_contacts(
    linked: Path, caplog: pytest.LogCaptureFixture
):
    _near(linked)
    replica = linked.with_name("replica.metacool")
    shutil.copy(linked, replica)
    out = linked.with_name("merged.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([linked, replica], out)
    assert _sets(out) == ["near"]
    assert "Dropped the link set 'hosts': it was found from the contacts" in caplog.text
    assert "other link sets" not in caplog.text
    validate(out, full=True)


def test_a_merge_says_when_the_inputs_have_other_links(
    linked: Path, caplog: pytest.LogCaptureFixture
):
    replica = linked.with_name("replica.metacool")
    shutil.copy(linked, replica)
    _near(replica)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([linked, replica], linked.with_name("merged.metacool"))
    assert "has other link sets than" in caplog.text
    assert _sets(linked.with_name("merged.metacool")) == []


# ---------------------------------------------------------------------------
# The command line
# ---------------------------------------------------------------------------


def test_dump_writes_every_link(linked: Path):
    _near(linked)
    result = CliRunner().invoke(cli, ["dump", "-t", "links", "-H", str(linked)])
    assert result.exit_code == 0, result.output
    lines = [line.split("\t") for line in result.output.splitlines()]
    assert lines[0] == ["set", "source", "target", "signal", "contigs", "host", "note"]
    assert lines[1:4] == [
        ["hosts", "MGE_2", "MAG_C", "1.0", "1", "True", "z"],
        ["hosts", "MGE_1", "MAG_A", "5.5", "4", "False", "y"],
        ["hosts", "MGE_1", "MAG_B", "3.0", "2", "True", "x"],
    ]
    assert [line[:3] for line in lines[4:]] == [
        ["near", "MAG_A", "MAG_B"],
        ["near", "MAG_A", "MAG_C"],
    ]


@pytest.mark.parametrize(
    ("selection", "expected"),
    [
        (
            ["--genomes", "MAG_C"],
            {("hosts", "MGE_2", "MAG_C"), ("hosts", "MGE_1", "MAG_C")},
        ),
        (["--contigs", "b1"], {("hosts", "MGE_1", "MAG_B"), ("sites", "b1", "MGE_1")}),
    ],
)
def test_dump_selects_the_links_of_a_unit(linked: Path, selection, expected):
    write_links(
        linked,
        "hosts",
        pd.concat([HOSTS, pd.DataFrame({"source": ["MGE_1"], "target": ["MAG_C"]})]),
        ends=HOST_ENDS,
    )
    _sites(linked)
    result = CliRunner().invoke(cli, ["dump", "-t", "links", *selection, str(linked)])
    assert result.exit_code == 0, result.output
    got = {tuple(line.split("\t")[:3]) for line in result.output.splitlines()}
    # c1 is in MGE_1 and in MAG_C: MAG_C's links are those of MGE_1 too.
    if selection[0] == "--genomes":
        expected = expected | {
            ("hosts", "MGE_1", "MAG_A"),
            ("hosts", "MGE_1", "MAG_B"),
            ("sites", "a2", "MGE_1"),
            ("sites", "b1", "MGE_1"),
        }
    assert got == expected


def test_dump_of_a_map_without_links(tmp_path: Path):
    path = _map(tmp_path / "bare.metacool")
    result = CliRunner().invoke(cli, ["dump", "-t", "links", "-H", str(path)])
    assert result.exit_code == 0, result.output
    assert result.output.splitlines() == ["set\tsource\ttarget"]


def test_dump_all_writes_the_links(linked: Path, tmp_path: Path):
    prefix = tmp_path / "out"
    result = CliRunner().invoke(
        cli, ["dump", "-t", "all", "--prefix", str(prefix), str(linked)]
    )
    assert result.exit_code == 0, result.output
    assert len(Path(f"{prefix}.links.tsv").read_text().splitlines()) == 3


def test_the_tree_command_shows_the_group(linked: Path):
    result = CliRunner().invoke(cli, ["tree", str(linked)])
    assert result.exit_code == 0, result.output
    assert "links/" in result.output
    assert "hosts/" in result.output
