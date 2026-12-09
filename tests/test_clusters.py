"""The /clusters group: a map's clustering rounds (docs/format.md#clusters).

A tool that groups contigs into genomes (metaTOR) writes the rounds of its
latest run with ``write_clusters``; ``MetaCooler`` reads them back; ``validate``
checks them; and the writers that make a map from a map carry them.
"""

from __future__ import annotations

import json
import logging
import shutil
from pathlib import Path

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest
from _cli_output import flat
from click.testing import CliRunner

import metacooler
from metacooler import api as api_module
from metacooler.api import MetaCooler
from metacooler.cli.main import cli
from metacooler.io import clusters as clusters_module
from metacooler.io.annotate import annotate
from metacooler.io.clusters import copy_clusters, drop_clusters, write_clusters
from metacooler.io.create import from_pairs
from metacooler.io.merge import merge
from metacooler.io.mmetacool import add_entry, create_mmetacool
from metacooler.io.reassign import reassign
from metacooler.ops.binnify import binnify
from metacooler.ops.zoomify import zoomify
from metacooler.schema import MetaCoolerFormatError, validate

LENGTHS = {"c1": 4_000, "c2": 3_000, "c3": 2_000, "c4": 1_000}
ASSIGNMENT = {"c1": "MAG_A", "c2": "MAG_A", "c3": "MAG_B", "c4": "MAG_B"}

ROUNDS = [
    {"name": "overlapping", "tool": "metaTOR", "parameters": {"iterations": 100}},
    "recursive",
    {"name": "final", "tool": "metaTOR"},
]
CLUSTERS = pd.DataFrame(
    {
        "round": ["overlapping", "overlapping", "recursive", "recursive", "final"],
        "name": ["O1", "O2", "O1_1", "O1_2", "F1"],
        "parent_round": [None, None, "overlapping", "overlapping", "recursive"],
        "parent": [None, None, "O1", "O1", "O1_1"],
        "completeness": [90.5, 10.0, 60.0, 30.0, 60.0],
        "lineage": ["Bacteria", "Archaea", "Bacteria", "Bacteria", "Bacteria"],
    }
)
MEMBERS = pd.DataFrame(
    {
        "round": ["overlapping"] * 4 + ["recursive"] * 3 + ["final"] * 2,
        "cluster": ["O1", "O1", "O1", "O2", "O1_2", "O1_1", "O1_1", "F1", "F1"],
        "contig": ["c3", "c1", "c2", "c4", "c3", "c2", "c1", "c1", "c2"],
    }
)


def _map(path: Path, binsize: int | None = None):
    pairs = path.with_suffix(".pairs")
    rng = np.random.default_rng(1)
    names = list(LENGTHS)
    rows = []
    for i in range(400):
        a, b = names[rng.integers(4)], names[rng.integers(4)]
        rows.append(
            f"r{i}\t{a}\t{rng.integers(1, LENGTHS[a])}\t{b}\t{rng.integers(1, LENGTHS[b])}\n"
        )
    pairs.write_text(
        "## pairs format v1.0\n"
        + "".join(f"#chromsize: {c} {n}\n" for c, n in LENGTHS.items())
        + "#columns: readID chrom1 pos1 chrom2 pos2\n"
        + "".join(rows)
    )
    bins = None
    if binsize is None:
        bins = pd.DataFrame(
            {"chrom": list(LENGTHS), "start": 0, "end": list(LENGTHS.values())}
        )
    from_pairs(
        path,
        bins=bins,
        binsize=binsize,
        pairs=pairs,
        contig_genome_map=ASSIGNMENT,
        ps=False,
    )
    return path


@pytest.fixture
def clustered(tmp_path: Path) -> Path:
    path = _map(tmp_path / "map.metacool")
    write_clusters(path, ROUNDS, CLUSTERS, MEMBERS)
    return path


def _by_name(mc: MetaCooler) -> pd.DataFrame:
    """The memberships of a map, as names, in a stable order."""
    return (
        mc.cluster_members()
        .sort_values(["round", "cluster", "contig"])
        .reset_index(drop=True)
    )


# ---------------------------------------------------------------------------
# Writing and reading
# ---------------------------------------------------------------------------


def test_clusters_written_are_read_back(clustered: Path):
    validate(clustered, full=True)
    mc = MetaCooler(clustered)

    assert mc.cluster_rounds == [
        {"name": "overlapping", "tool": "metaTOR", "parameters": {"iterations": 100}},
        {"name": "recursive"},
        {"name": "final", "tool": "metaTOR"},
    ]
    table = mc.clusters
    assert list(table.columns) == [
        "round",
        "name",
        "parent_round",
        "parent",
        "n_contigs",
        "length",
        "genome",
        "completeness",
        "lineage",
    ]
    assert table["name"].tolist() == ["O1", "O2", "O1_1", "O1_2", "F1"]
    assert table["n_contigs"].tolist() == [3, 1, 2, 1, 2]
    assert table["length"].tolist() == [9_000, 1_000, 7_000, 2_000, 7_000]
    assert table["parent"].tolist()[2:] == ["O1", "O1", "O1_1"]
    assert table["parent_round"].tolist()[2:] == [
        "overlapping",
        "overlapping",
        "recursive",
    ]
    assert table[["parent", "parent_round"]].iloc[:2].isna().all().all()
    assert table["completeness"].tolist() == [90.5, 10.0, 60.0, 30.0, 60.0]
    assert table["lineage"].tolist()[1] == "Archaea"

    members = mc.cluster_members("recursive")
    assert members.to_dict("list") == {
        "round": ["recursive"] * 3,
        "cluster": ["O1_1", "O1_1", "O1_2"],
        "contig": ["c1", "c2", "c3"],
    }
    assert len(mc.cluster_members()) == len(MEMBERS)
    # The map stays a cooler, which never looks at /clusters.
    assert cooler.Cooler(str(clustered)).info["nchroms"] == 4


def test_clusters_are_kept_in_round_order_whatever_the_rows_order(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    write_clusters(path, ROUNDS, CLUSTERS.iloc[::-1], MEMBERS.iloc[::-1])
    table = MetaCooler(path).clusters
    assert table["round"].tolist() == [
        "overlapping",
        "overlapping",
        "recursive",
        "recursive",
        "final",
    ]
    # Within a round, the clusters keep the order they were given in.
    assert table["name"].tolist() == ["O2", "O1", "O1_2", "O1_1", "F1"]
    validate(path, full=True)


def test_rounds_stored_as_bytes_read_as_text(clustered: Path):
    """Another writer may store the attribute as bytes rather than a string."""
    rounds = MetaCooler(clustered).cluster_rounds
    with h5py.File(clustered, "r+") as f:
        f["clusters"].attrs["rounds"] = np.bytes_(json.dumps(rounds))
    assert MetaCooler(clustered).cluster_rounds == rounds
    validate(clustered, full=True)


def test_a_tools_text_column_of_variable_length_reads_as_text(clustered: Path):
    """h5py reads variable-length strings as bytes: they are decoded like the
    fixed-length ones."""
    with h5py.File(clustered, "r+") as f:
        f["clusters/table"].create_dataset(
            "note",
            data=["a", "b", "c", "d", "e"],
            dtype=h5py.string_dtype(encoding="utf-8"),
        )
    assert MetaCooler(clustered).clusters["note"].tolist() == ["a", "b", "c", "d", "e"]
    validate(clustered, full=True)


def test_a_map_without_clusters_reads_as_none(tmp_path: Path):
    mc = MetaCooler(_map(tmp_path / "map.metacool"))
    assert mc.cluster_rounds == []
    assert mc.clusters.empty
    assert list(mc.clusters.columns)[:2] == ["round", "name"]
    assert mc.cluster_members().empty
    with pytest.raises(KeyError, match="its rounds: none"):
        mc.cluster_members("final")


def test_an_unknown_round_is_refused_by_name(clustered: Path):
    with pytest.raises(KeyError, match="'partition' is not a clustering round"):
        MetaCooler(clustered).cluster_members("partition")


def test_a_round_without_clusters_reads_as_empty(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    write_clusters(path, [*ROUNDS, "empty"], CLUSTERS, MEMBERS)
    mc = MetaCooler(path)
    assert mc.cluster_members("empty").empty
    assert [r["name"] for r in mc.cluster_rounds][-1] == "empty"


def test_writing_clusters_replaces_the_previous_run(clustered: Path):
    write_clusters(
        clustered,
        ["only"],
        pd.DataFrame({"round": ["only"], "name": ["X"]}),
        pd.DataFrame({"round": ["only"], "cluster": ["X"], "contig": ["c4"]}),
    )
    mc = MetaCooler(clustered)
    assert mc.cluster_rounds == [{"name": "only"}]
    assert mc.clusters["name"].tolist() == ["X"]
    validate(clustered, full=True)


def test_clusters_of_an_entry_of_a_collection(tmp_path: Path):
    collection = tmp_path / "maps.mmetacool"
    create_mmetacool(collection, {"rep1": _map(tmp_path / "map.metacool")})
    uri = f"{collection}::entries/rep1"
    write_clusters(uri, ROUNDS, CLUSTERS, MEMBERS)
    assert MetaCooler(uri).clusters["name"].tolist() == [
        "O1",
        "O2",
        "O1_1",
        "O1_2",
        "F1",
    ]
    assert drop_clusters(uri)
    assert MetaCooler(uri).cluster_rounds == []


def test_drop_clusters(clustered: Path):
    assert drop_clusters(clustered) is True
    assert MetaCooler(clustered).cluster_rounds == []
    assert drop_clusters(clustered) is False
    validate(clustered, full=True)


def test_the_package_exports_the_writers():
    assert metacooler.write_clusters is write_clusters
    assert metacooler.drop_clusters is drop_clusters


def test_a_failed_write_leaves_the_map_as_it_was(
    clustered: Path, monkeypatch: pytest.MonkeyPatch
):
    before = _by_name(MetaCooler(clustered))

    def interrupted(*args, **kwargs):
        raise KeyboardInterrupt

    monkeypatch.setattr(clusters_module, "_write_group", interrupted)
    with pytest.raises(KeyboardInterrupt):
        write_clusters(clustered, ["only"], CLUSTERS.iloc[:0], MEMBERS.iloc[:0])

    pd.testing.assert_frame_equal(_by_name(MetaCooler(clustered)), before)
    with h5py.File(clustered, "r") as f:
        assert ".clusters-scratch" not in f


def test_a_scratch_group_left_behind_is_cleared(clustered: Path):
    with h5py.File(clustered, "r+") as f:
        f.create_group(".clusters-scratch/table")
    write_clusters(clustered, ROUNDS, CLUSTERS, MEMBERS)
    with h5py.File(clustered, "r") as f:
        assert ".clusters-scratch" not in f


@pytest.mark.parametrize(
    ("rounds", "clusters", "members", "message"),
    [
        ([{"tool": "x"}], CLUSTERS, MEMBERS, "needs a name"),
        (["über"], CLUSTERS, MEMBERS, "must be ASCII"),
        (["final", "final"], CLUSTERS, MEMBERS, "must be unique: final"),
        ([{"name": "a", "when": object()}], CLUSTERS, MEMBERS, "JSON-serialisable"),
        (ROUNDS, CLUSTERS.drop(columns="round"), MEMBERS, "needs a 'round' column"),
        (ROUNDS, CLUSTERS.drop(columns="parent"), MEMBERS, "given by two columns"),
        (ROUNDS, CLUSTERS.assign(n_contigs=1), MEMBERS, "names are metacooler's"),
        (
            ROUNDS,
            CLUSTERS.rename(columns={"lineage": "a/b"}),
            MEMBERS,
            "without '/'",
        ),
        (["final"], CLUSTERS, MEMBERS, "undeclared rounds: overlapping"),
        (ROUNDS, CLUSTERS.assign(name=["O1", "O1", "a", "b", "c"]), MEMBERS, "unique"),
        (ROUNDS, CLUSTERS.assign(name=["O1", "é", "a", "b", "c"]), MEMBERS, "ASCII"),
        (
            ROUNDS,
            CLUSTERS.assign(parent=[None, None, "O9", "O1", "O1_1"]),
            MEMBERS,
            "names a parent that is not a cluster: overlapping/O9",
        ),
        (
            ROUNDS,
            CLUSTERS.assign(parent_round=[None, None, "o", "o", "r"]),
            MEMBERS,
            "names a parent that is not a cluster: o/O1",
        ),
        (
            ROUNDS,
            CLUSTERS.assign(
                parent_round=[None, None, "final", "overlapping", "recursive"],
                parent=[None, None, "F1", "O1", "O1_1"],
            ),
            MEMBERS,
            "must be of an earlier round",
        ),
        (
            ROUNDS,
            CLUSTERS.assign(name=["O1", None, "a", "b", "c"]),
            MEMBERS,
            "clusters table has 1 row\\(s\\) without a 'name', e.g. row 1",
        ),
        (
            ROUNDS,
            CLUSTERS.assign(round=[np.nan, *CLUSTERS["round"][1:]]),
            MEMBERS,
            "clusters table has 1 row\\(s\\) without a 'round', e.g. row 0",
        ),
        (
            ROUNDS,
            CLUSTERS.assign(
                parent_round=[None, None, "overlapping", None, "recursive"]
            ),
            MEMBERS,
            "recursive/O1_2 gives a parent with only one of",
        ),
        (
            ROUNDS,
            CLUSTERS.assign(parent=[None, None, "O1", "O1", ""]),
            MEMBERS,
            "final/F1 gives a parent with only one of",
        ),
        (
            ROUNDS,
            CLUSTERS,
            MEMBERS.assign(contig=[*MEMBERS["contig"][:-1], None]),
            "members table has 1 row\\(s\\) without a 'contig', e.g. row 8",
        ),
        (
            ROUNDS,
            CLUSTERS,
            MEMBERS.assign(cluster=pd.array([pd.NA] * 9, dtype="string")),
            "members table has 9 row\\(s\\) without a 'cluster', e.g. row 0",
        ),
        (ROUNDS, CLUSTERS, MEMBERS.drop(columns="contig"), "needs a 'contig' column"),
        (
            ROUNDS,
            CLUSTERS,
            MEMBERS.assign(cluster=[*MEMBERS["cluster"][:-1], "Z9"]),
            "not in the clusters table: final/Z9",
        ),
        (
            ROUNDS,
            CLUSTERS,
            MEMBERS.assign(contig=[*MEMBERS["contig"][:-1], "c9"]),
            "not contigs of the map: c9",
        ),
        (
            ROUNDS,
            CLUSTERS,
            pd.concat([MEMBERS, MEMBERS.iloc[:2]]),
            "2 membership\\(s\\) given more than once, e.g. contig c3 of cluster "
            "overlapping/O1",
        ),
        ([1, 2], CLUSTERS, MEMBERS, "Every round is a name, or a mapping"),
        (ROUNDS, CLUSTERS.rename(columns={"lineage": ""}), MEMBERS, "not empty"),
        (ROUNDS, CLUSTERS.rename(columns={"lineage": "."}), MEMBERS, "not '.'"),
        (
            ROUNDS,
            CLUSTERS.assign(ok=pd.array([True, None, False, True, True], "boolean")),
            MEMBERS,
            "Nullable boolean or integer columns hold missing values",
        ),
        (
            ROUNDS,
            CLUSTERS.assign(when=pd.Timestamp("2026-01-01")),
            MEMBERS,
            "stored as numbers or as text: convert these \\(to text, say\\) "
            "first: when \\(datetime64",
        ),
    ],
)
def test_bad_clusters_are_refused_before_anything_is_written(
    tmp_path: Path, rounds, clusters, members, message
):
    path = _map(tmp_path / "map.metacool")
    with pytest.raises(ValueError, match=message):
        write_clusters(path, rounds, clusters, members)
    assert MetaCooler(path).cluster_rounds == []


def test_parents_missing_as_pandas_na_are_no_parents(tmp_path: Path):
    """Guard: ``pd.NA`` in the parent columns of a ``string`` frame means no
    parent, as ``None`` does (it raised "boolean value of NA is ambiguous")."""
    path = _map(tmp_path / "map.metacool")
    clusters = CLUSTERS.astype({"parent_round": "string", "parent": "string"})
    write_clusters(path, ROUNDS, clusters, MEMBERS)
    stored = MetaCooler(path).clusters
    assert stored["parent"].isna().tolist() == [True, True, False, False, False]


def test_parents_read_as_numbers_get_a_hint(tmp_path: Path):
    """``read_csv`` reads clusters called 1 and 2, in a parent column that
    also holds missing values, as 1.0 and 2.0: the refusal says why."""
    path = _map(tmp_path / "map.metacool")
    clusters = pd.DataFrame(
        {
            "round": ["a", "b"],
            "name": ["1", "2"],
            "parent_round": [None, "a"],
            "parent": [np.nan, 1.0],
        }
    )
    members = pd.DataFrame(
        {"round": ["a", "b"], "cluster": ["1", "2"], "contig": ["c1", "c1"]}
    )
    with pytest.raises(ValueError, match=r"a/1.0. The parent columns hold numbers"):
        write_clusters(path, ["a", "b"], clusters, members)
    write_clusters(path, ["a", "b"], clusters.astype({"parent": "Int64"}), members)


def test_member_columns_may_name_columns_of_the_clusters_table(tmp_path: Path):
    """``cluster_id`` and ``contig_id`` are columns of ``members/``, not of
    ``table/``: a tool may use either name for a column of its own."""
    path = _map(tmp_path / "map.metacool")
    write_clusters(path, ROUNDS, CLUSTERS.assign(cluster_id=range(5)), MEMBERS)
    assert MetaCooler(path).clusters["cluster_id"].tolist() == [0, 1, 2, 3, 4]


def test_names_that_join_alike_in_two_rounds_are_distinct(tmp_path: Path):
    """Guard: cluster 0x of round 1 and cluster x of round 10 are two clusters
    (validate() joined round and name into one byte string, and both made
    b"10x")."""
    path = _map(tmp_path / "map.metacool")
    rounds = [f"r{i}" for i in range(11)]
    clusters = pd.DataFrame({"round": ["r1", "r10"], "name": ["0x", "x"]})
    members = pd.DataFrame(
        {"round": ["r1", "r10"], "cluster": ["0x", "x"], "contig": ["c1", "c2"]}
    )
    write_clusters(path, rounds, clusters, members)
    validate(path, full=True)
    assert MetaCooler(path).clusters["name"].tolist() == ["0x", "x"]


def test_a_group_validate_would_refuse_never_reaches_the_map(
    clustered: Path, monkeypatch: pytest.MonkeyPatch
):
    """Guard: the new group is checked before it replaces the map's, so a
    wrong one leaves the map as it was (it used to be swapped in, then
    refused by validate(), leaving a map that does not open)."""
    before = _by_name(MetaCooler(clustered))
    write_group = clusters_module._write_group

    def wrong(group, built):
        write_group(group, built)
        _replace(group["table"], "n_contigs", np.zeros(len(built.table), np.int32))

    monkeypatch.setattr(clusters_module, "_write_group", wrong)
    with pytest.raises(MetaCoolerFormatError, match="n_contigs does not match"):
        write_clusters(clustered, ROUNDS, CLUSTERS, MEMBERS)
    pd.testing.assert_frame_equal(_by_name(MetaCooler(clustered)), before)
    validate(clustered, full=True)
    with h5py.File(clustered, "r") as f:
        assert ".clusters-scratch" not in f


@pytest.mark.parametrize(
    "edit",
    [
        lambda f: f["clusters"].__delitem__("indexes"),
        lambda f: (f.__delitem__("clusters"), f.create_dataset("clusters", data=[1])),
    ],
    ids=["broken-group", "not-a-group"],
)
def test_a_broken_clusters_group_is_named_with_its_remedy(clustered: Path, edit):
    with h5py.File(clustered, "r+") as f:
        edit(f)
    with pytest.raises(MetaCoolerFormatError, match="drop_clusters\\("):
        write_clusters(clustered, ROUNDS, CLUSTERS, MEMBERS)
    assert drop_clusters(clustered)
    write_clusters(clustered, ROUNDS, CLUSTERS, MEMBERS)
    validate(clustered, full=True)


@pytest.mark.parametrize("with_clusters", [True, False])
def test_a_map_broken_elsewhere_gets_no_clusters_hint(
    tmp_path: Path, with_clusters: bool
):
    path = _map(tmp_path / "map.metacool")
    if with_clusters:
        write_clusters(path, ROUNDS, CLUSTERS, MEMBERS)
    with h5py.File(path, "r+") as f:
        del f["indexes/genome_offset"]
    with pytest.raises(MetaCoolerFormatError) as caught:
        write_clusters(path, ROUNDS, CLUSTERS, MEMBERS)
    assert "drop_clusters" not in str(caught.value)


def test_drop_clusters_needs_one_map(tmp_path: Path):
    """Guard: a bare collection names its entries, and a missing entry is
    named (drop_clusters returned False for the first, and raised h5py's
    KeyError for the second)."""
    path = _map(tmp_path / "map.metacool")
    collection = tmp_path / "maps.mmetacool"
    create_mmetacool(collection, {"a": path})
    with pytest.raises(KeyError, match="Metacool entries found"):
        drop_clusters(collection)
    with pytest.raises(KeyError, match="entries/b"):
        drop_clusters(f"{collection}::entries/b")
    assert not drop_clusters(f"{collection}::entries/a")


def test_a_map_that_fails_the_check_is_left_as_it_was(clustered: Path):
    """The map is checked in full before the new group replaces its own (the
    group was swapped in, then the check of the rest of the map raised)."""
    with h5py.File(clustered, "r+") as f:
        lengths = f["genomes/length"][()]
        _replace(f["genomes"], "length", lengths + 1)
    with pytest.raises(MetaCoolerFormatError, match="length"):
        write_clusters(clustered, ["only"], CLUSTERS.iloc[:0], MEMBERS.iloc[:0])
    assert [entry["name"] for entry in MetaCooler(clustered).cluster_rounds] == [
        "overlapping",
        "recursive",
        "final",
    ]


def test_a_clusters_group_that_fails_the_full_check_is_named(clustered: Path):
    """A /clusters that opens (the structural check passes) but fails the full
    check is named with its remedy too."""
    _corrupt(clustered, lambda g: _replace(g["table"], "length", [1, 1, 1, 1, 1]))
    with pytest.raises(MetaCoolerFormatError, match="fails the check too: drop_clus"):
        write_clusters(clustered, ROUNDS, CLUSTERS, MEMBERS)


def test_a_map_broken_without_its_contig_lengths_gets_no_clusters_hint(
    clustered: Path,
):
    """Without /contigs/length the group cannot be checked: the error is the
    map's, and names no remedy that would not help (it blamed /clusters,
    which dropping did not fix)."""
    with h5py.File(clustered, "r+") as f:
        del f["contigs/length"]
    with pytest.raises(MetaCoolerFormatError) as caught:
        write_clusters(clustered, ROUNDS, CLUSTERS, MEMBERS)
    assert "drop_clusters" not in str(caught.value)


def test_drop_clusters_leaves_a_plain_cooler_alone(tmp_path: Path):
    """A ``clusters`` group of a plain cooler is not metacooler's."""
    from _cools import ECOLI, make_cool

    cool = make_cool(tmp_path / "plain.cool", ECOLI)
    with h5py.File(cool, "r+") as f:
        f.create_group("clusters")
    with pytest.raises(ValueError, match=r"is not a .metacool map"):
        drop_clusters(cool)
    with h5py.File(cool, "r") as f:
        assert "clusters" in f


# ---------------------------------------------------------------------------
# validate()
# ---------------------------------------------------------------------------


def _corrupt(path: Path, edit) -> None:
    with h5py.File(path, "r+") as f:
        edit(f["clusters"])


def _replace(group: h5py.Group, column: str, values) -> None:
    del group[column]
    group.create_dataset(column, data=np.asarray(values))


CORRUPTIONS = {
    "no rounds attribute": (
        lambda g: g.attrs.__delitem__("rounds"),
        "no 'rounds' attribute",
    ),
    "rounds not JSON": (
        lambda g: g.attrs.__setitem__("rounds", "{not json"),
        "is not JSON",
    ),
    "rounds not a list": (
        lambda g: g.attrs.__setitem__("rounds", json.dumps({"name": "a"})),
        "must be a list of objects",
    ),
    "repeated round": (
        lambda g: g.attrs.__setitem__("rounds", json.dumps([{"name": "a"}] * 3)),
        "round names are not unique",
    ),
    "non-ASCII round": (
        lambda g: g.attrs.__setitem__(
            "rounds", json.dumps([{"name": "a"}, {"name": "b"}, {"name": "ü"}])
        ),
        "round names must be ASCII",
    ),
    "no members": (
        lambda g: g.__delitem__("members"),
        "Missing group: /clusters/members",
    ),
    "no column": (
        lambda g: g["table"].__delitem__("parent"),
        "Missing column in /clusters/table: parent",
    ),
    "no index": (
        lambda g: g.__delitem__("indexes"),
        "Missing index: /clusters/indexes/cluster_offset",
    ),
    "unequal columns": (
        lambda g: _replace(g["table"], "parent", [-1, -1]),
        "columns have unequal lengths",
    ),
    "offset ends": (
        lambda g: _replace(g["indexes"], "cluster_offset", [0, 3, 4, 6, 7, 8]),
        "cluster_offset endpoints",
    ),
    "round out of range": (
        lambda g: _replace(g["table"], "round", [0, 0, 1, 1, 7]),
        "round values out of range",
    ),
    "rounds not grouped": (
        lambda g: _replace(g["table"], "round", [0, 1, 0, 1, 2]),
        "not grouped by round",
    ),
    "non-ASCII name": (
        lambda g: _replace(
            g["table"], "name", np.array([b"O1", b"O2", "\xe9".encode(), b"x", b"y"])
        ),
        "name must be non-empty ASCII",
    ),
    "empty name": (
        lambda g: _replace(
            g["table"], "name", np.array(["O1", "O2", "", "b", "c"], dtype="S")
        ),
        "name must be non-empty ASCII",
    ),
    "non-ASCII name of variable length": (
        lambda g: (
            g["table"].__delitem__("name"),
            g["table"].create_dataset(
                "name",
                data=["O1", "O2", "\xe9", "b", "c"],
                dtype=h5py.string_dtype(),
            ),
        ),
        "name must be non-empty ASCII",
    ),
    "names that are not text": (
        lambda g: _replace(g["table"], "name", [1, 2, 3, 4, 5]),
        "/clusters/table/name must hold text",
    ),
    "rounds that are not integers": (
        lambda g: _replace(g["table"], "round", [0.0, 0.0, 1.0, 1.0, 2.0]),
        "/clusters/table/round must hold integers",
    ),
    "contig ids that are not integers": (
        lambda g: _replace(g["members"], "contig_id", np.linspace(0, 1, 9)),
        "/clusters/members/contig_id must hold integers",
    ),
    "names repeated in a round": (
        lambda g: _replace(
            g["table"], "name", np.array(["O1", "O1", "a", "b", "c"], dtype="S")
        ),
        "not unique within their round",
    ),
    "parent out of range": (
        lambda g: _replace(g["table"], "parent", [-1, -1, 0, 0, 9]),
        "parent values out of range",
    ),
    "parent of a later round": (
        lambda g: _replace(g["table"], "parent", [4, -1, 0, 0, 2]),
        "must be a cluster of an earlier round",
    ),
    "cluster id out of range": (
        lambda g: _replace(g["members"], "cluster_id", [0, 0, 0, 1, 2, 2, 3, 4, 9]),
        "cluster_id values out of range",
    ),
    "contig id out of range": (
        lambda g: _replace(g["members"], "contig_id", [0, 1, 2, 3, 0, 1, 2, 0, 9]),
        "contig_id values out of range",
    ),
    "members unsorted": (
        lambda g: _replace(g["members"], "contig_id", [1, 0, 2, 3, 0, 1, 2, 0, 1]),
        "not sorted by",
    ),
    "offsets inconsistent": (
        lambda g: _replace(g["indexes"], "cluster_offset", [0, 2, 4, 6, 7, 9]),
        "cluster_offset is inconsistent",
    ),
    "n_contigs wrong": (
        lambda g: _replace(g["table"], "n_contigs", [3, 1, 2, 1, 1]),
        "n_contigs does not match",
    ),
    "length wrong": (
        lambda g: _replace(g["table"], "length", [9_000, 1_000, 7_000, 2_000, 1]),
        "length does not match",
    ),
    # The members transposed: contig_offset [0, 3, 6, 8, 9] into
    # contig_clusters [0, 2, 4, 0, 2, 4, 0, 3, 1] (c1, c2, c3, c4).
    "no contig index": (
        lambda g: g["indexes"].__delitem__("contig_offset"),
        "Missing index: /clusters/indexes/contig_offset",
    ),
    "contig index of another length": (
        lambda g: _replace(g["indexes"], "contig_clusters", [0, 2, 4, 0, 2, 4, 0, 3]),
        "contig_clusters has 8 rows, not one per member",
    ),
    "contig offsets of another length": (
        lambda g: _replace(g["indexes"], "contig_offset", [0, 3, 6, 9]),
        "contig_offset length",
    ),
    "contig offset ends": (
        lambda g: _replace(g["indexes"], "contig_offset", [0, 3, 6, 8, 8]),
        "contig_offset endpoints",
    ),
    "contig offsets inconsistent": (
        lambda g: _replace(g["indexes"], "contig_offset", [0, 2, 6, 8, 9]),
        "contig_offset is inconsistent",
    ),
    "contig clusters out of order": (
        lambda g: _replace(
            g["indexes"], "contig_clusters", [2, 0, 4, 0, 2, 4, 0, 3, 1]
        ),
        "contig_clusters is not the members' cluster ids",
    ),
    "contig clusters that are not integers": (
        lambda g: _replace(g["indexes"], "contig_clusters", np.linspace(0, 1, 9)),
        "/clusters/indexes/contig_clusters must hold integers",
    ),
}


@pytest.mark.parametrize("name", sorted(CORRUPTIONS))
def test_validate_refuses_a_broken_clusters_group(clustered: Path, name: str):
    edit, message = CORRUPTIONS[name]
    _corrupt(clustered, edit)
    with pytest.raises(MetaCoolerFormatError, match=message):
        validate(clustered, full=True)


def test_validate_refuses_clusters_that_are_not_a_group(tmp_path: Path):
    path = _map(tmp_path / "map.metacool")
    with h5py.File(path, "r+") as f:
        f.create_dataset("clusters", data=[1])
    with pytest.raises(MetaCoolerFormatError, match="/clusters is not a group"):
        validate(path, full=False)


def test_the_members_are_indexed_both_ways(clustered: Path):
    """The members of each cluster (cluster_offset), and the clusters of each
    contig (contig_offset into contig_clusters), round by round."""
    with h5py.File(clustered, "r") as f:
        assert f["contigs/name"][()].tolist() == [b"c1", b"c2", b"c3", b"c4"]
        indexes = f["clusters/indexes"]
        assert indexes["cluster_offset"][()].tolist() == [0, 3, 4, 6, 7, 9]
        assert indexes["contig_offset"][()].tolist() == [0, 3, 6, 8, 9]
        assert indexes["contig_clusters"][()].tolist() == [0, 2, 4, 0, 2, 4, 0, 3, 1]


def test_a_map_written_without_the_contig_index_is_named(clustered: Path):
    """A /clusters group of the first layout (no contig index) does not
    open; drop_clusters removes it, and write_clusters names that remedy."""
    _corrupt(
        clustered,
        lambda g: (
            g["indexes"].__delitem__("contig_offset"),
            g["indexes"].__delitem__("contig_clusters"),
        ),
    )
    with pytest.raises(MetaCoolerFormatError, match="indexes/contig_offset"):
        MetaCooler(clustered)
    with pytest.raises(MetaCoolerFormatError, match="drop_clusters"):
        write_clusters(clustered, ROUNDS, CLUSTERS, MEMBERS)
    assert drop_clusters(clustered)
    write_clusters(clustered, ROUNDS, CLUSTERS, MEMBERS)
    validate(clustered, full=True)


def test_opening_a_map_checks_the_structure_only(clustered: Path):
    """``MetaCooler()`` runs the O(n_columns) checks: a wrong length passes it,
    and the full check names it."""
    _corrupt(clustered, lambda g: _replace(g["table"], "length", [1, 1, 1, 1, 1]))
    MetaCooler(clustered)
    with pytest.raises(MetaCoolerFormatError, match="length does not match"):
        validate(clustered, full=True)


# ---------------------------------------------------------------------------
# The writers that make a map from a map carry the clusters
# ---------------------------------------------------------------------------


def _without(members: pd.DataFrame, round: str) -> pd.DataFrame:
    """The memberships of every round but *round*."""
    return members[members["round"] != round].reset_index(drop=True)


@pytest.mark.parametrize("inplace", [False, True], ids=["new-file", "in-place"])
def test_a_relabelling_keeps_the_clusters(clustered: Path, inplace: bool):
    """A guard: the relabel path copies the map as stored, or edits it in
    place, so it kept the group before it was part of the format; next to
    it, the curation round of the new genomes."""
    before = _by_name(MetaCooler(clustered))
    out = clustered if inplace else clustered.with_name("out.metacool")
    reassign(
        clustered,
        {"c1": "MAG_A", "c2": "MAG_A", "c3": "MAG_B", "c4": "MAG_C"},
        None if inplace else out,
        inplace=inplace,
        layout="keep",
    )
    mc = MetaCooler(out)
    pd.testing.assert_frame_equal(_without(_by_name(mc), "curation_1"), before)
    assert [r["name"] for r in mc.cluster_rounds] == [
        "overlapping",
        "recursive",
        "final",
        "curation_1",
    ]
    assert mc.genome_round == "curation_1"
    validate(out, full=True)


def test_a_regrouping_renumbers_the_members(clustered: Path):
    """The contigs move, and the members with them: by name, nothing changes."""
    before = _by_name(MetaCooler(clustered))
    out = clustered.with_name("out.metacool")
    reassign(
        clustered,
        {"c1": "MAG_Z", "c2": "MAG_B", "c3": "MAG_A", "c4": "MAG_Z"},
        out,
        layout="genome-then-length",
    )
    mc = MetaCooler(out)
    assert mc.contigs["name"].tolist() != list(LENGTHS)  # the rows did move
    pd.testing.assert_frame_equal(_without(_by_name(mc), "curation_1"), before)
    pd.testing.assert_frame_equal(
        mc.clusters.drop(columns="genome").iloc[:5],
        MetaCooler(clustered).clusters.drop(columns="genome"),
    )
    # The genome a cluster is follows the new assignment: MAG_A is {c3} now;
    # and the curation round recorded is the genomes.
    assert _genomes_of(mc.clusters) == [
        *["-", "-", "-", "MAG_A", "-"],
        *["MAG_A", "MAG_B", "MAG_Z"],
    ]
    validate(out, full=True)


def test_an_annotation_keeps_the_clusters(clustered: Path, tmp_path: Path):
    """A guard: annotate edits /genomes and /contigs only, in place or in a
    copy of the map."""
    table = tmp_path / "gc.tsv"
    table.write_text("contig_name\tgc\nc1\t0.4\nc2\t0.5\nc3\t0.6\nc4\t0.7\n")
    before = _by_name(MetaCooler(clustered))
    annotate(clustered, contigs_table=table, inplace=True)
    pd.testing.assert_frame_equal(_by_name(MetaCooler(clustered)), before)


def test_a_merge_keeps_the_first_inputs_clusters(
    clustered: Path, caplog: pytest.LogCaptureFixture
):
    replica = clustered.with_name("replica.metacool")
    shutil.copy(clustered, replica)
    out = clustered.with_name("merged.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([clustered, replica], out)
    assert "other clustering rounds" not in caplog.text
    pd.testing.assert_frame_equal(
        _by_name(MetaCooler(out)), _by_name(MetaCooler(clustered))
    )
    validate(out, full=True)


def test_a_merge_compares_the_clusters_not_their_storage(
    clustered: Path, caplog: pytest.LogCaptureFixture
):
    """The same clusters, names stored as text of variable length: not other
    clustering rounds (the digest hashed the stored bytes and dtypes)."""
    other = clustered.with_name("other.metacool")
    shutil.copy(clustered, other)
    with h5py.File(other, "r+") as f:
        names = [name.decode() for name in f["clusters/table/name"][()]]
        del f["clusters/table/name"]
        f["clusters/table"].create_dataset(
            "name", data=names, dtype=h5py.string_dtype()
        )
    validate(other, full=True)
    out = clustered.with_name("merged.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([clustered, other], out)
    assert "other clustering rounds" not in caplog.text


def test_a_merge_warns_about_an_input_with_other_clusters(
    clustered: Path, caplog: pytest.LogCaptureFixture
):
    other = clustered.with_name("other.metacool")
    shutil.copy(clustered, other)
    drop_clusters(other)
    out = clustered.with_name("merged.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        merge([clustered, other], out)
    assert f"{other} has other clustering rounds than {clustered}" in caplog.text
    assert MetaCooler(out).clusters["name"].tolist() == [
        "O1",
        "O2",
        "O1_1",
        "O1_2",
        "F1",
    ]


def test_a_rebinning_keeps_the_clusters(tmp_path: Path):
    source = _map(tmp_path / "map.metacool", binsize=500)
    write_clusters(source, ROUNDS, CLUSTERS, MEMBERS)
    out = tmp_path / "coarse.metacool"
    binnify(source, out, 1_000)
    pd.testing.assert_frame_equal(
        _by_name(MetaCooler(out)), _by_name(MetaCooler(source))
    )
    validate(out, full=True)


def test_a_rebinning_by_genome_drops_the_clusters(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    """Guard: binned by genome, the map's contigs are its genomes, so the
    rounds, which group the source's contigs, are not carried (they were,
    with contig ids out of range: a map validate() refused)."""
    source = _map(tmp_path / "map.metacool", binsize=500)
    write_clusters(source, ROUNDS, CLUSTERS, MEMBERS)
    out = tmp_path / "by-genome.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(source, out, 1_000, level="genome")
    assert MetaCooler(out).cluster_rounds == []
    validate(out, full=True)
    assert "binned by genome, has not: they are not carried" in caplog.text


def test_a_rebinning_by_genome_of_a_map_without_clusters_says_nothing(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    source = _map(tmp_path / "map.metacool", binsize=500)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(source, tmp_path / "by-genome.metacool", 1_000, level="genome")
    assert "clustering rounds" not in caplog.text


def test_every_level_of_a_pyramid_keeps_the_clusters(tmp_path: Path):
    source = _map(tmp_path / "map.metacool", binsize=500)
    write_clusters(source, ROUNDS, CLUSTERS, MEMBERS)
    out = tmp_path / "pyramid.mmetacool"
    zoomify(source, out, resolutions="500,1000,2000")
    expected = _by_name(MetaCooler(source))
    for level in (500, 1_000, 2_000):
        uri = f"{out}::entries/{level}"
        pd.testing.assert_frame_equal(_by_name(MetaCooler(uri)), expected)
        validate(uri, full=True)


def test_an_entry_added_to_a_collection_keeps_the_clusters(
    clustered: Path, tmp_path: Path
):
    """A guard: an entry is a copy of the map's group, whatever it holds."""
    collection = tmp_path / "maps.mmetacool"
    create_mmetacool(collection, {"rep1": clustered})
    add_entry(collection, "rep2", clustered)
    for entry in ("rep1", "rep2"):
        uri = f"{collection}::entries/{entry}"
        pd.testing.assert_frame_equal(
            _by_name(MetaCooler(uri)), _by_name(MetaCooler(clustered))
        )


def test_copy_clusters_needs_the_lengths_with_a_contig_map(clustered: Path):
    with (
        h5py.File(clustered, "r") as src,
        h5py.File(clustered.with_name("x.h5"), "w") as dst,
    ):
        assert not copy_clusters(dst, src)  # a map without clusters: nothing
        with pytest.raises(ValueError, match="needs the new contig lengths"):
            copy_clusters(src, dst, np.arange(4))


# ---------------------------------------------------------------------------
# Reading the memberships through the indexes
# ---------------------------------------------------------------------------


@pytest.fixture(params=["point reads", "whole datasets"])
def reads(request, monkeypatch: pytest.MonkeyPatch) -> str:
    """Run a lookup both ways: a few rows read one by one, and (past
    _POINT_READS rows) whole datasets read once. The answers are the same."""
    if request.param == "whole datasets":
        monkeypatch.setattr(api_module, "_POINT_READS", 0)
    return request.param


def test_the_clusters_of_a_contig_come_round_by_round(clustered: Path, reads: str):
    mc = MetaCooler(clustered)
    assert mc.contig_clusters("c3").values.tolist() == [
        ["c3", "overlapping", "O1"],
        ["c3", "recursive", "O1_2"],
    ]
    # Several contigs, in the order given, each one's clusters in round order.
    assert mc.contig_clusters(["c4", "c1"]).values.tolist() == [
        ["c4", "overlapping", "O2"],
        ["c1", "overlapping", "O1"],
        ["c1", "recursive", "O1_1"],
        ["c1", "final", "F1"],
    ]
    assert mc.contig_clusters([]).empty


def test_the_clusters_of_many_contigs(clustered: Path):
    """Past _POINT_READS rows, the indexes are read whole."""
    found = MetaCooler(clustered).contig_clusters(["c2"] * 600)
    assert len(found) == 1_800
    assert found["cluster"].tolist()[:3] == ["O1", "O1_1", "F1"]


def test_the_clusters_of_a_contig_in_two_clusters_of_a_round(clustered: Path):
    """Whatever the method: a round whose clusters share a contig."""
    write_clusters(
        clustered,
        ["r"],
        pd.DataFrame({"round": "r", "name": ["X", "Y"]}),
        pd.DataFrame(
            {"round": "r", "cluster": ["X", "X", "Y"], "contig": ["c1", "c2", "c2"]}
        ),
    )
    mc = MetaCooler(clustered)
    assert mc.contig_clusters("c2")["cluster"].tolist() == ["X", "Y"]
    assert mc.contig_clusters("c4").empty  # in no cluster


def test_contig_clusters_names_what_is_not_a_contig(clustered: Path):
    mc = MetaCooler(clustered)
    with pytest.raises(KeyError, match=r"Not contigs of .*: 'nope', 'caf\u00e9'"):
        mc.contig_clusters(["c1", "nope", "caf\u00e9"])
    assert mc.chromnames == ["c1", "c2", "c3", "c4"]  # cooler's name -> id dict
    assert mc.contig_clusters("c4")["cluster"].tolist() == ["O2"]
    with pytest.raises(KeyError, match="'nope'"):
        mc.contig_clusters("nope")


def test_contig_clusters_of_a_map_without_clusters(tmp_path: Path):
    mc = MetaCooler(_map(tmp_path / "plain.metacool"))
    found = mc.contig_clusters("c1")
    assert found.empty and list(found.columns) == ["contig", "round", "cluster"]


def test_the_contigs_of_a_cluster(clustered: Path, reads: str):
    mc = MetaCooler(clustered)
    assert mc.cluster_contigs("overlapping", "O2") == ["c4"]
    assert mc.cluster_contigs("recursive", "O1_1") == ["c1", "c2"]
    assert mc.cluster_contigs("overlapping", "O1") == ["c1", "c2", "c3"]
    loaded = MetaCooler(clustered)
    assert len(loaded.contigs) == 4  # a loaded contigs table names them too
    assert loaded.cluster_contigs("final", "F1") == ["c1", "c2"]
    with pytest.raises(KeyError, match="has no cluster 'O1'"):
        mc.cluster_contigs("final", "O1")
    with pytest.raises(KeyError, match="is not a clustering round"):
        mc.cluster_contigs("nope", "O1")


def test_names_that_are_not_ascii_are_decoded_all_the_same():
    """A map whose contig names are not ASCII does not open (cooler cannot
    read it), but one opened with validate=False is still named."""
    raw = np.array([b"c1", "caf\u00e9".encode()], dtype="S")
    assert api_module._decode_names(raw).tolist() == ["c1", "caf\u00e9"]


def test_the_genome_of_some_clusters_is_read_from_their_members(
    clustered: Path, reads: str
):
    """dump -t clusters with a selection computes the genome column from the
    selected clusters' members alone: the same answer as for every cluster."""
    _one_round(clustered, {"A": ["c1", "c2"], "E": [], "B": ["c3"], "M": ["c3", "c4"]})
    mc = MetaCooler(clustered)
    every = mc.clusters
    for rows in ([0], [1], [0, 2, 3], [1, 3], [0, 1, 2, 3]):
        some = mc._clusters_of(np.array(rows))
        pd.testing.assert_frame_equal(
            some.drop(columns="genome"), every.iloc[rows].drop(columns="genome")
        )
        # None, or NaN in a column pandas reads as text: no genome either way.
        assert _genomes_of(some) == _genomes_of(every.iloc[rows])
    assert _genomes_of(every) == ["MAG_A", "-", "-", "MAG_B"]


def test_one_round_is_read_alone(clustered: Path, reads: str):
    """cluster_members(round) reads that round's slice: the same rows as
    every membership filtered to the round."""
    mc = MetaCooler(clustered)
    every = mc.cluster_members()
    for entry in mc.cluster_rounds:
        name = entry["name"]
        pd.testing.assert_frame_equal(
            mc.cluster_members(round=name),
            every[every["round"] == name].reset_index(drop=True),
        )


# ---------------------------------------------------------------------------
# The genome a cluster is: computed from the map, never stored
# ---------------------------------------------------------------------------


def _genomes_of(clusters: pd.DataFrame) -> list[str]:
    """The genome column, "-" where a cluster is no genome."""
    return (
        clusters["genome"]
        .astype(object)
        .where(clusters["genome"].notna(), "-")
        .tolist()
    )


def test_the_genome_a_cluster_is(clustered: Path):
    """MAG_A is {c1, c2}: the recursive O1_1 and the final F1 hold exactly its
    contigs; O1 holds more, O1_2 and O2 fewer of MAG_B's."""
    clusters = MetaCooler(clustered).clusters
    assert list(clusters.columns[:7]) == [
        "round",
        "name",
        "parent_round",
        "parent",
        "n_contigs",
        "length",
        "genome",
    ]
    assert _genomes_of(clusters) == ["-", "-", "MAG_A", "-", "MAG_A"]


def test_the_genome_a_cluster_is_follows_a_reassignment(clustered: Path):
    """Not stored, so never stale: a reassignment moves it, whichever way."""
    to_round = clustered.with_name("to_round.metacool")
    reassign(clustered, output=to_round, round="overlapping")
    assert _genomes_of(MetaCooler(to_round).clusters) == ["O1", "O2", "-", "-", "-"]
    by_hand = clustered.with_name("by_hand.metacool")
    reassign(clustered, {"c2": "MAG_B"}, by_hand)  # MAG_A is {c1} now
    clusters = MetaCooler(by_hand).clusters
    assert clusters.loc[clusters["round"] != "curation_1", "genome"].isna().all()
    assert _genomes_of(clusters[clusters["round"] == "curation_1"]) == [
        "MAG_A",
        "MAG_B",
    ]


def test_unbinned_contigs_are_no_genome(clustered: Path):
    """A cluster of exactly the unbinned contigs is no genome."""
    _one_round(clustered, {"K": ["c1", "c2"], "U": ["c3", "c4"]})
    out = clustered.with_name("out.metacool")
    reassign(clustered, {"c3": "NA", "c4": "NA"}, out, record=False)
    assert _genomes_of(MetaCooler(out).clusters) == ["MAG_A", "-"]
    # Nor is it the genomes: the round recorded holds MAG_A alone.
    reassign(clustered, {"c3": "NA", "c4": "NA"}, out, force=True)
    mc = MetaCooler(out)
    assert _genomes_of(mc.clusters) == ["MAG_A", "-", "MAG_A"]
    assert mc.genome_round == "curation_1"


def test_the_genome_of_clusters_without_contigs(clustered: Path, tmp_path: Path):
    _one_round(clustered, {"E": []})
    assert _genomes_of(MetaCooler(clustered).clusters) == ["-"]
    plain = MetaCooler(_map(tmp_path / "plain.metacool")).clusters
    assert plain.empty and "genome" in plain.columns


@pytest.mark.parametrize("name", ["genome", "cluster"])
def test_genome_and_cluster_are_no_columns_a_tool_may_store(clustered: Path, name):
    """genome is computed, and cluster is what dump calls a cluster's name."""
    with pytest.raises(ValueError, match=f"Rename: {name}"):
        _one_round(clustered, {"K": ["c1"]}, **{name: ["x"]})
    _corrupt(
        clustered,
        lambda g: g["table"].create_dataset(name, data=np.zeros(5, "S1")),
    )
    with pytest.raises(MetaCoolerFormatError, match=f"table/{name} is reserved"):
        MetaCooler(clustered)


# ---------------------------------------------------------------------------
# reassign --round: a round of the map as its genomes
# ---------------------------------------------------------------------------


def _genomes_by_name(mc: MetaCooler) -> dict[str, list[str]]:
    """The contigs of each genome of a map, by name."""
    genome = mc.contigs["genome_id"].map(mc.genomes["name"])
    return {
        str(name): sorted(mc.contigs.loc[genome == name, "name"].astype(str))
        for name in mc.genomes["name"]
    }


def _one_round(path: Path, clusters: dict[str, list[str]], **columns) -> None:
    """Replace the clusters of *path* by one round, ``r``, of *clusters*."""
    write_clusters(
        path,
        ["r"],
        pd.DataFrame({"round": "r", "name": list(clusters), **columns}),
        pd.DataFrame(
            [
                ("r", name, contig)
                for name, contigs in clusters.items()
                for contig in contigs
            ],
            columns=["round", "cluster", "contig"],
        ),
    )


def test_a_round_becomes_the_genomes(clustered: Path):
    """Each contig goes to the genome named after its cluster, the clusters'
    columns become the genomes', and the clusters are left as they were."""
    before = _by_name(MetaCooler(clustered))
    out = clustered.with_name("out.metacool")
    reassign(clustered, output=out, round="overlapping")
    mc = MetaCooler(out)
    assert _genomes_by_name(mc) == {"O1": ["c1", "c2", "c3"], "O2": ["c4"]}
    genomes = mc.genomes.set_index("name")
    assert genomes["completeness"].to_dict() == {"O1": 90.5, "O2": 10.0}
    assert genomes["lineage"].to_dict() == {"O1": "Bacteria", "O2": "Archaea"}
    assert "genome" not in genomes.columns  # computed, not the tool's
    pd.testing.assert_frame_equal(_by_name(mc), before)
    assert mc.metadata["reassign"][-1]["round"] == "overlapping"
    validate(out, full=True)


def test_a_round_leaves_the_contigs_it_lacks_unbinned(
    clustered: Path, caplog: pytest.LogCaptureFixture
):
    """A round is a whole clustering: c4, in no recursive cluster, goes to
    __unbinned__, unless missing='keep' says to leave it where it was."""
    out = clustered.with_name("out.metacool")
    reassign(clustered, output=out, round="recursive")
    assert _genomes_by_name(MetaCooler(out)) == {
        "__unbinned__": ["c4"],
        "O1_1": ["c1", "c2"],
        "O1_2": ["c3"],
    }
    kept = clustered.with_name("kept.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(clustered, output=kept, round="recursive", missing="keep")
    assert _genomes_by_name(MetaCooler(kept))["MAG_B"] == ["c4"]
    assert "1 genome(s) of the source keep the contigs" in caplog.text
    assert "MAG_B" in caplog.text


def test_a_round_whose_clusters_share_a_contig_is_refused(clustered: Path):
    _one_round(clustered, {"X": ["c1", "c2"], "Y": ["c2", "c3"]})
    out = clustered.with_name("out.metacool")
    with pytest.raises(
        ValueError, match=r"1 contig\(s\) are in more than one .* c2 \(X, Y\)"
    ):
        reassign(clustered, output=out, round="r")
    assert not out.exists()


def test_a_round_that_is_not_there_is_refused(clustered: Path, tmp_path: Path):
    out = tmp_path / "out.metacool"
    with pytest.raises(ValueError, match="its rounds: overlapping, recursive, final"):
        reassign(clustered, output=out, round="nope")
    plain = _map(tmp_path / "plain.metacool")
    with pytest.raises(ValueError, match="no clustering round 'r': it has none"):
        reassign(plain, output=out, round="r")


def test_a_round_without_contigs_is_refused(clustered: Path):
    write_clusters(
        clustered,
        ["a", "b"],
        pd.DataFrame({"round": ["a", "b"], "name": ["x", "y"]}),
        pd.DataFrame({"round": ["a"], "cluster": ["x"], "contig": ["c1"]}),
    )
    with pytest.raises(ValueError, match=r"Round 'b' .* holds no contig"):
        reassign(clustered, output=clustered.with_name("out.metacool"), round="b")


@pytest.mark.parametrize("table", [None, {"c1": "MAG_A"}], ids=["neither", "both"])
def test_a_table_or_a_round(clustered: Path, table):
    with pytest.raises(ValueError, match=r"as a table .* or as a clustering round"):
        reassign(
            clustered,
            table,
            clustered.with_name("out.metacool"),
            round="overlapping" if table else None,
        )


def test_clusters_that_make_no_genome_are_named(
    clustered: Path, caplog: pytest.LogCaptureFixture
):
    """A cluster named as no genome sends its contigs to __unbinned__, as a
    table does, and a cluster without a contig makes none: both are named,
    and neither brings its columns."""
    _one_round(
        clustered,
        {"NA": ["c1"], "K": ["c2", "c3"], "E": []},
        score=[1.0, 2.0, 3.0],
    )
    out = clustered.with_name("out.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(clustered, output=out, round="r")
    assert "1 cluster(s) of round 'r' hold no contig of the map" in caplog.text
    assert "1 cluster(s) of round 'r' are named as no genome" in caplog.text
    mc = MetaCooler(out)
    assert _genomes_by_name(mc) == {"__unbinned__": ["c1", "c4"], "K": ["c2", "c3"]}
    score = mc.genomes.set_index("name")["score"]
    assert score["K"] == 2.0 and np.isnan(score["__unbinned__"])


def test_a_column_of_the_clusters_called_genome_id(
    clustered: Path, caplog: pytest.LogCaptureFixture
):
    """The genome names come from the clusters' names, by position: a tool
    column called genome_id is kept, renamed, and does not take their place."""
    _one_round(clustered, {"K": ["c1", "c2", "c3", "c4"]}, genome_id=["other"])
    out = clustered.with_name("out.metacool")
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(clustered, output=out, round="r")
    mc = MetaCooler(out)
    assert _genomes_by_name(mc) == {"K": ["c1", "c2", "c3", "c4"]}
    assert mc.genomes["genome_id_col2"].tolist() == ["other"]
    assert "renamed it to 'genome_id_col2'" in caplog.text


def test_a_genomes_table_replaces_the_clusters_columns(clustered: Path, tmp_path: Path):
    table = tmp_path / "genomes.tsv"
    table.write_text("genome_name\tnote\nO1\tfirst\nO2\tsecond\n")
    out = tmp_path / "out.metacool"
    reassign(clustered, output=out, round="overlapping", genomes_table=table)
    genomes = MetaCooler(out).genomes
    assert genomes["note"].tolist() == ["first", "second"]
    assert "completeness" not in genomes.columns


def test_a_round_that_is_the_genomes_moves_nothing(
    clustered: Path, caplog: pytest.LogCaptureFixture
):
    """A round that is already the map's assignment moves no contig, which
    can then be written in place; the genomes take the clusters' columns."""
    _one_round(clustered, {"MAG_A": ["c1", "c2"], "MAG_B": ["c3", "c4"]}, gc=[0.4, 0.6])
    with caplog.at_level(logging.INFO, logger="metacooler"):
        reassign(clustered, round="r", inplace=True)
    assert "No contig changes genome" in caplog.text
    assert "from the clusters of round 'r'" in caplog.text
    assert MetaCooler(clustered).genomes.set_index("name")["gc"].to_dict() == {
        "MAG_A": 0.4,
        "MAG_B": 0.6,
    }
    validate(clustered, full=True)


def test_a_stored_parent_round_is_refused(clustered: Path):
    """MetaCooler.clusters computes parent_round, so a stored one would give
    the frame two columns of that name."""
    _corrupt(
        clustered,
        lambda g: g["table"].create_dataset("parent_round", data=np.zeros(5, "S1")),
    )
    with pytest.raises(MetaCoolerFormatError, match="table/parent_round is reserved"):
        MetaCooler(clustered)


def test_the_genomes_a_round_leaves_in_place_keep_their_metadata(
    clustered: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    """With missing='keep', a genome the round does not replace keeps its
    columns, as any reassignment carries them; the round's clusters bring
    theirs."""
    table = tmp_path / "genomes.tsv"
    table.write_text("genome_name\tcompl\tsample\nMAG_A\t90\tgut\nMAG_B\t80\tgut\n")
    annotate(clustered, genomes_table=table, labels=["sample"], inplace=True)
    out = tmp_path / "out.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(clustered, output=out, round="recursive", missing="keep")
    genomes = MetaCooler(out).genomes.set_index("name")
    assert genomes.loc["O1_1", "completeness"] == 60.0
    assert np.isnan(genomes.loc["MAG_B", "completeness"])
    assert "keep the contigs that round 'recursive' does not hold" in caplog.text
    # MAG_B lost c3 to O1_2: its result, computed from its old contigs, is
    # emptied; its label is kept.
    assert np.isnan(genomes.loc["MAG_B", "compl"])
    assert genomes.loc["MAG_B", "sample"] == "gut"
    assert (
        "Emptied the result(s) compl of 1 genome(s) whose contigs changed: 'MAG_B'"
        in (caplog.text)
    )


def test_a_round_takes_no_table_format(clustered: Path):
    with pytest.raises(ValueError, match="contig_table_format says how to read"):
        reassign(
            clustered,
            output=clustered.with_name("out.metacool"),
            round="overlapping",
            contig_table_format="metator",
        )


def test_reassign_round_from_the_cli(clustered: Path, tmp_path: Path):
    runner = CliRunner()
    out = tmp_path / "out.metacool"
    result = runner.invoke(
        cli, ["reassign", str(clustered), "--round", "overlapping", "-o", str(out)]
    )
    assert result.exit_code == 0, result.output
    assert _genomes_by_name(MetaCooler(out)) == {"O1": ["c1", "c2", "c3"], "O2": ["c4"]}

    table = tmp_path / "contigs.tsv"
    table.write_text("contig_name\tgenome_name\nc1\tMAG_Z\n")
    for args, message in (
        ([], "as a --contigs table or as a --round"),
        (["--round", "r", "--contigs", str(table)], "and not both"),
        (["--round", "r", "--contigs-format", "1,2"], "--round takes the assignment"),
    ):
        result = runner.invoke(
            cli, ["reassign", str(clustered), "-o", str(tmp_path / "x.metacool"), *args]
        )
        assert result.exit_code != 0
        assert message in flat(result.output)


# ---------------------------------------------------------------------------
# Curation rounds: reassign records the genomes it makes, a tool's run keeps
# them; rounds added to a map's, or dropped from it
# ---------------------------------------------------------------------------


def _names(mc: MetaCooler) -> list[str]:
    return [str(entry["name"]) for entry in mc.cluster_rounds]


def _vamb(**kwargs) -> tuple[list, pd.DataFrame, pd.DataFrame]:
    """A round of another binner, ``vamb``: the map's genomes."""
    return (
        [{"name": "vamb", "tool": "vamb", **kwargs}],
        pd.DataFrame({"round": "vamb", "name": ["V1", "V2"], "score": [1, 2]}),
        pd.DataFrame(
            {
                "round": "vamb",
                "cluster": ["V1", "V1", "V2", "V2"],
                "contig": ["c1", "c2", "c3", "c4"],
            }
        ),
    )


def test_a_reassignment_records_the_genomes_as_a_curation_round(
    clustered: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    table = tmp_path / "curated.tsv"
    table.write_text("contig_name\tgenome_name\nc2\tMAG_B\nc4\tMAG_C\n")
    out = tmp_path / "out.metacool"
    with caplog.at_level(logging.INFO, logger="metacooler"):
        reassign(clustered, table, out)
    assert "Recorded the genomes as the curation round 'curation_1'" in caplog.text
    mc = MetaCooler(out)
    assert mc.cluster_rounds[-1] == {
        "name": "curation_1",
        "tool": "metacooler reassign",
        "version": metacooler.__version__,
        "curation": True,
        "parameters": {"table": str(table), "round": None, "missing": "keep"},
    }
    curated = {"MAG_A": ["c1"], "MAG_B": ["c2", "c3"], "MAG_C": ["c4"]}
    members = mc.cluster_members("curation_1")
    assert {
        str(name): sorted(group["contig"]) for name, group in members.groupby("cluster")
    } == curated
    assert mc.genome_round == "curation_1"
    validate(out, full=True)

    # The next one follows it; the first comes back with --round, which
    # records no round: the genomes are one already.
    again = tmp_path / "again.metacool"
    reassign(out, {"c4": "MAG_B"}, again)
    assert _names(MetaCooler(again))[-2:] == ["curation_1", "curation_2"]
    assert MetaCooler(again).genome_round == "curation_2"
    back = tmp_path / "back.metacool"
    reassign(again, output=back, round="curation_1")
    mc = MetaCooler(back)
    assert _genomes_by_name(mc) == curated
    assert _names(mc)[-1] == "curation_2"
    assert mc.genome_round == "curation_1"
    validate(back, full=True)


def test_the_genome_round(clustered: Path, tmp_path: Path):
    """No round of the fixture is the genomes; one that is, the last one."""
    assert MetaCooler(clustered).genome_round is None
    assert MetaCooler(_map(tmp_path / "plain.metacool")).genome_round is None
    write_clusters(clustered, *_vamb(), replace=False)
    assert MetaCooler(clustered).genome_round == "vamb"
    write_clusters(
        clustered,
        ["same"],
        pd.DataFrame({"round": "same", "name": ["A", "B"]}),
        pd.DataFrame(
            {
                "round": "same",
                "cluster": ["A", "A", "B", "B"],
                "contig": ["c1", "c2", "c3", "c4"],
            }
        ),
        replace=False,
    )
    assert MetaCooler(clustered).genome_round == "same"
    # A round of a cluster too few, or of an empty cluster, is not.
    reassign(clustered, {"c4": "MAG_C"}, inplace=True, record=False)
    assert MetaCooler(clustered).genome_round is None
    _one_round(clustered, {"A": ["c1", "c2"], "B": ["c3"], "E": []})
    assert MetaCooler(clustered).genome_round is None
    _one_round(clustered, {"A": ["c1", "c2"], "B": ["c3"], "C": ["c4"]})
    assert MetaCooler(clustered).genome_round == "r"
    # Nor is any, of a map whose contigs are all unbinned.
    unbinned = clustered.with_name("unbinned.metacool")
    reassign(clustered, {"c1": "NA"}, unbinned, missing="unbinned", record=False)
    assert MetaCooler(unbinned).genome_round is None
    _unmatch(clustered)
    assert MetaCooler(clustered).genome_round is None


def test_what_records_no_round(
    clustered: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    out = tmp_path / "out.metacool"
    # Nothing moved.
    reassign(clustered, dict(ASSIGNMENT), out)
    assert _names(MetaCooler(out)) == _names(MetaCooler(clustered))
    # Asked not to.
    reassign(clustered, {"c4": "MAG_C"}, out, force=True, record=False)
    assert "curation_1" not in _names(MetaCooler(out))
    # A round made the genomes.
    reassign(clustered, output=out, round="overlapping", force=True)
    assert _names(MetaCooler(out)) == _names(MetaCooler(clustered))
    assert MetaCooler(out).genome_round == "overlapping"
    # Every contig went to __unbinned__.
    with caplog.at_level(logging.INFO, logger="metacooler"):
        reassign(
            clustered, {"c1": "NA"}, out, force=True, missing="unbinned", record="x"
        )
    assert "every contig is in __unbinned__" in caplog.text
    assert "x" not in _names(MetaCooler(out))


def test_a_round_that_keeps_genomes_in_place_records_one(clustered: Path):
    """With missing='keep', the genomes are the round's clusters and the
    genomes it does not replace: no round of the map."""
    out = clustered.with_name("out.metacool")
    reassign(clustered, output=out, round="recursive", missing="keep")
    mc = MetaCooler(out)
    assert mc.genome_round == "curation_1"
    assert mc.cluster_rounds[-1]["parameters"] == {
        "table": "",
        "round": "recursive",
        "missing": "keep",
    }


def test_a_named_round_is_recorded_whatever(clustered: Path, tmp_path: Path):
    out = tmp_path / "out.metacool"
    reassign(clustered, dict(ASSIGNMENT), out, record="snapshot")
    mc = MetaCooler(out)
    assert _names(mc)[-1] == "snapshot"
    assert mc.genome_round == "snapshot"
    # Recorded again under its name, it replaces the curation round.
    reassign(out, {"c4": "MAG_C"}, inplace=True, record="snapshot")
    mc = MetaCooler(out)
    assert _names(mc).count("snapshot") == 1
    assert mc.genome_round == "snapshot"
    assert set(mc.cluster_members("snapshot")["cluster"]) == {"MAG_A", "MAG_B", "MAG_C"}
    # Not a tool's round, and not what is no round name.
    for name, message in (
        ("final", "'final' is a clustering round .* not a curation round"),
        ("", "Every round needs a name"),
        ("é", "Round names must be ASCII"),
    ):
        with pytest.raises(ValueError, match=message):
            reassign(clustered, {"c4": "MAG_C"}, tmp_path / "x.metacool", record=name)
    with pytest.raises(ValueError, match="record is True, False or the name"):
        reassign(clustered, {"c4": "MAG_C"}, tmp_path / "x.metacool", record=1)  # ty: ignore[invalid-argument-type]
    assert not (tmp_path / "x.metacool").exists()


def test_a_relabelled_entry_records_its_round(tmp_path: Path):
    collection = tmp_path / "maps.mmetacool"
    create_mmetacool(collection, {"rep1": _map(tmp_path / "map.metacool")})
    uri = f"{collection}::entries/rep1"
    reassign(uri, {"c4": "MAG_C"}, inplace=True, layout="keep")
    mc = MetaCooler(uri)
    assert _names(mc) == ["curation_1"]
    assert mc.genome_round == "curation_1"


def test_a_tools_run_keeps_the_curation_rounds(clustered: Path):
    """write_clusters replaces the rounds of the tool's last run, but the
    curation rounds, which go first, and the link sets that depend on them."""
    reassign(clustered, {"c2": "MAG_B"}, inplace=True)
    metacooler.write_links(
        clustered,
        "near",
        pd.DataFrame({"source": ["MAG_A"], "target": ["MAG_B"], "share": [0.5]}),
        ends=["clusters/curation_1", "clusters/curation_1"],
        directed=False,
    )
    curated = _by_name(MetaCooler(clustered)).query("round == 'curation_1'")
    write_clusters(clustered, ROUNDS, CLUSTERS, MEMBERS)  # the tool's next run
    mc = MetaCooler(clustered)
    assert _names(mc) == ["curation_1", "overlapping", "recursive", "final"]
    pd.testing.assert_frame_equal(
        _by_name(mc).query("round == 'curation_1'").reset_index(drop=True),
        curated.reset_index(drop=True),
    )
    assert mc.genome_round == "curation_1"
    assert list(mc.link_sets) == ["near"]
    # A run that names it replaces it, as it does any round.
    write_clusters(
        clustered, ["curation_1"], CLUSTERS.iloc[:0].assign(round=[]), MEMBERS.iloc[:0]
    )
    assert _names(MetaCooler(clustered)) == ["curation_1"]
    validate(clustered, full=True)


def test_rounds_added_to_the_maps(clustered: Path, caplog: pytest.LogCaptureFixture):
    before = MetaCooler(clustered).clusters
    with caplog.at_level(logging.INFO, logger="metacooler"):
        write_clusters(clustered, *_vamb(), replace=False)
    assert "Wrote 2 cluster(s) in 1 round(s)" in caplog.text
    assert "next to the 3 round(s) it kept" in caplog.text
    mc = MetaCooler(clustered)
    assert _names(mc) == ["overlapping", "recursive", "final", "vamb"]
    clusters = mc.clusters
    # The rounds kept are as they were, parents and columns; a column of one
    # round alone is missing in the others.
    pd.testing.assert_frame_equal(
        clusters.iloc[:5].drop(columns="score"), before, check_dtype=False
    )
    assert clusters["score"].iloc[:5].isna().all()
    assert clusters["score"].iloc[5:].tolist() == [1, 2]
    assert clusters["lineage"].iloc[5:].tolist() == ["", ""]
    # One of the same name is replaced.
    write_clusters(clustered, *_vamb(version="2"), replace=False)
    assert MetaCooler(clustered).cluster_rounds[-1] == {
        "name": "vamb",
        "tool": "vamb",
        "version": "2",
    }
    validate(clustered, full=True)


def test_a_kept_round_loses_the_parents_that_go(
    clustered: Path, caplog: pytest.LogCaptureFixture
):
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        write_clusters(
            clustered,
            ["overlapping"],
            pd.DataFrame({"round": ["overlapping"], "name": ["O1"]}),
            pd.DataFrame(
                {"round": ["overlapping"], "cluster": ["O1"], "contig": ["c1"]}
            ),
            replace=False,
        )
    assert (
        "Left out the parents of 2 cluster(s), of round(s) that are kept, split "
        "from clusters of round(s) that go: recursive from overlapping"
    ) in caplog.text
    mc = MetaCooler(clustered)
    assert _names(mc) == ["recursive", "final", "overlapping"]
    parents = mc.clusters.set_index(["round", "name"])["parent"]
    assert pd.isna(parents[("recursive", "O1_1")])
    assert parents[("final", "F1")] == "O1_1"
    validate(clustered, full=True)


def test_an_added_round_may_split_the_clusters_of_a_kept_one(clustered: Path):
    write_clusters(
        clustered,
        ["split"],
        pd.DataFrame(
            {
                "round": "split",
                "name": ["S1", "S2"],
                "parent_round": "final",
                "parent": "F1",
            }
        ),
        pd.DataFrame(
            {"round": "split", "cluster": ["S1", "S2"], "contig": ["c1", "c2"]}
        ),
        replace=False,
    )
    clusters = MetaCooler(clustered).clusters.set_index(["round", "name"])
    assert clusters.loc[("split", "S1"), "parent_round"] == "final"
    assert clusters.loc[("split", "S2"), "parent"] == "F1"


def test_drop_some_rounds(clustered: Path, caplog: pytest.LogCaptureFixture):
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        assert drop_clusters(clustered, ["overlapping"]) is True
    assert "recursive from overlapping" in caplog.text
    mc = MetaCooler(clustered)
    assert _names(mc) == ["recursive", "final"]
    assert mc.clusters["parent"].iloc[:2].isna().all()
    validate(clustered, full=True)
    assert drop_clusters(clustered, []) is False
    with pytest.raises(KeyError, match=r"Not clustering rounds of .*'nope'"):
        drop_clusters(clustered, ["nope"])
    assert drop_clusters(clustered, ["recursive", "final"]) is True
    assert MetaCooler(clustered).cluster_rounds == []
    with h5py.File(clustered, "r") as f:
        assert "clusters" not in f
    with pytest.raises(KeyError, match="has no clustering rounds"):
        drop_clusters(clustered, ["final"])
    validate(clustered, full=True)


def test_reassign_records_from_the_cli(clustered: Path, tmp_path: Path):
    runner = CliRunner()
    table = tmp_path / "contigs.tsv"
    table.write_text("contig_name\tgenome_name\nc4\tMAG_C\n")
    out = tmp_path / "out.metacool"
    base = ["reassign", str(clustered), "--contigs", str(table), "-o", str(out)]
    result = runner.invoke(cli, [*base, "--record-as", "manual"])
    assert result.exit_code == 0, result.output
    assert _names(MetaCooler(out))[-1] == "manual"
    result = runner.invoke(cli, [*base, "--force", "--no-record"])
    assert result.exit_code == 0, result.output
    assert _names(MetaCooler(out)) == ["overlapping", "recursive", "final"]
    result = runner.invoke(cli, [*base, "--force", "--no-record", "--record-as", "x"])
    assert result.exit_code != 0
    assert "Pass one or the other" in flat(result.output)
    help_text = flat(runner.invoke(cli, ["reassign", "--help"]).output)
    assert "The new genomes are recorded as a curation round" in help_text
    assert "Move contigs between genomes, from a table or a clustering round" in flat(
        runner.invoke(cli, ["--help"]).output
    )


def test_dropping_a_round_drops_the_link_sets_on_it(
    clustered: Path, caplog: pytest.LogCaptureFixture
):
    metacooler.write_links(
        clustered,
        "within",
        pd.DataFrame({"source": ["O1"], "target": ["O2"]}),
        ends=["clusters/overlapping", "clusters/overlapping"],
        directed=False,
    )
    metacooler.write_links(
        clustered,
        "kept",
        pd.DataFrame({"source": ["F1"], "target": ["F1"]}),
        ends=["clusters/final", "clusters/final"],
    )
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        drop_clusters(clustered, ["overlapping"])
    assert "Dropped the link set 'within'" in caplog.text
    assert list(MetaCooler(clustered).link_sets) == ["kept"]


# ---------------------------------------------------------------------------
# dump
# ---------------------------------------------------------------------------


def test_dump_the_clusters_and_their_members(clustered: Path):
    runner = CliRunner()
    result = runner.invoke(cli, ["dump", str(clustered), "-t", "clusters", "-H"])
    assert result.exit_code == 0, result.output
    lines = result.output.strip().splitlines()
    assert lines[0].split("\t")[:7] == [
        "round",
        "cluster",
        "parent_round",
        "parent",
        "n_contigs",
        "length",
        "genome",
    ]
    assert [line.split("\t")[6] for line in lines[1:]] == ["", "", "MAG_A", "", "MAG_A"]
    assert len(lines) == 6

    result = runner.invoke(
        cli, ["dump", str(clustered), "-t", "members", "-H", "--contigs", "c3"]
    )
    assert result.exit_code == 0, result.output
    assert result.output.strip().splitlines()[1:] == [
        "overlapping\tO1\tc3",
        "recursive\tO1_2\tc3",
    ]

    result = runner.invoke(
        cli, ["dump", str(clustered), "-t", "clusters", "--contigs", "c4"]
    )
    assert result.exit_code == 0, result.output
    assert [line.split("\t")[1] for line in result.output.strip().splitlines()] == [
        "O2"
    ]

    # Several contigs: their memberships in the stored order, cluster by
    # cluster, as without a selection.
    result = runner.invoke(
        cli, ["dump", str(clustered), "-t", "members", "--contigs", "c3,c1"]
    )
    assert result.exit_code == 0, result.output
    assert result.output.strip().splitlines() == [
        "overlapping\tO1\tc1",
        "overlapping\tO1\tc3",
        "recursive\tO1_1\tc1",
        "recursive\tO1_2\tc3",
        "final\tF1\tc1",
    ]


@pytest.mark.parametrize("table", ["clusters", "members"])
def test_dump_a_selection_of_a_map_without_clusters(tmp_path: Path, table: str):
    plain = _map(tmp_path / "plain.metacool")
    result = CliRunner().invoke(
        cli, ["dump", str(plain), "-t", table, "--contigs", "c1"]
    )
    assert result.exit_code == 0, result.output
    assert result.output.strip() == ""


def test_dump_all_writes_the_clusters_of_a_map_that_has_them(
    clustered: Path, tmp_path: Path
):
    prefix = tmp_path / "dumped"
    result = CliRunner().invoke(
        cli, ["dump", str(clustered), "-t", "all", "--prefix", str(prefix)]
    )
    assert result.exit_code == 0, result.output
    assert (tmp_path / "dumped.clusters.tsv").exists()
    assert (tmp_path / "dumped.members.tsv").exists()

    drop_clusters(clustered)
    other = tmp_path / "plain"
    result = CliRunner().invoke(
        cli, ["dump", str(clustered), "-t", "all", "--prefix", str(other)]
    )
    assert result.exit_code == 0, result.output
    assert not (tmp_path / "plain.clusters.tsv").exists()


@pytest.mark.parametrize("collection", [False, True])
def test_tree_shows_the_clusters(clustered: Path, tmp_path: Path, collection: bool):
    uri = clustered
    if collection:
        uri = tmp_path / "maps.mmetacool"
        create_mmetacool(uri, {"a": clustered})
    for target in [uri] + ([f"{uri}::entries/a"] if collection else []):
        result = CliRunner().invoke(cli, ["tree", str(target)])
        assert result.exit_code == 0, result.output
        assert "clusters" in result.output


def test_a_membership_given_twice_is_refused_wherever_it_comes_from():
    """The members are sorted and checked as they are stored, whoever hands
    them over: copy_clusters, renumbering the contigs of a regrouped map,
    as well as write_clusters, which names the cluster and contig first. A
    guard: no writer hands over a repeated pair today."""
    table = pd.DataFrame({"round": [0], "name": ["a"], "parent": [-1]})
    with pytest.raises(ValueError, match="1 membership\\(s\\) given more than once"):
        clusters_module._sorted(
            [{"name": "r"}],
            table,
            np.array([0, 0]),
            np.array([1, 1]),
            np.array([10, 20]),
        )


# ---------------------------------------------------------------------------
# The digest of the contigs (docs/format.md#digests)
# ---------------------------------------------------------------------------


def _unmatch(path: Path) -> None:
    """Record another digest of the contigs, as if a writer that knows
    nothing of /clusters had renamed or reordered them since."""
    with h5py.File(path, "r+") as f:
        f["clusters"].attrs["digests"] = json.dumps({"contigs": "0" * 64})


def test_the_clusters_record_the_digest_of_the_contigs(clustered: Path):
    from metacooler.schema import link_end_digest

    with h5py.File(clustered, "r") as f:
        assert json.loads(f["clusters"].attrs["digests"]) == {
            "contigs": link_end_digest(f, "contigs")
        }
    assert MetaCooler(clustered).unmatched_groups == {}


def test_clusters_whose_contigs_changed_are_not_shown(
    clustered: Path, caplog: pytest.LogCaptureFixture
):
    _unmatch(clustered)
    validate(clustered, full=True)  # not refused
    mc = MetaCooler(clustered)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        assert mc.cluster_rounds == []
        assert mc.clusters.empty
        assert mc.cluster_members().empty
        assert mc.contig_clusters(["c1"]).empty
    assert mc.unmatched_groups == {"clusters": ["contigs"]}
    assert "/clusters (the contigs changed)" in caplog.text
    rows = {row.name: row for row in metacooler.check(clustered)}
    assert not rows["group ids"].ok


def test_clusters_of_another_number_of_contigs_are_not_refused(clustered: Path):
    """A writer that adds a contig leaves /clusters indexing one fewer: with
    its digest, the group no longer matches the map, and is not shown."""
    with h5py.File(clustered, "r+") as f:
        offsets = f["clusters/indexes/contig_offset"][()]
        del f["clusters/indexes/contig_offset"]
        f["clusters/indexes"].create_dataset(
            "contig_offset", data=np.append(offsets, offsets[-1])
        )
        f["clusters"].attrs["digests"] = json.dumps({"contigs": "0" * 64})
    validate(clustered, full=True)
    assert MetaCooler(clustered).cluster_rounds == []
    # Without a digest, it is refused as before.
    with h5py.File(clustered, "r+") as f:
        del f["clusters"].attrs["digests"]
    with pytest.raises(MetaCoolerFormatError, match="contig_offset"):
        validate(clustered, full=False)


def test_clusters_without_a_digest_are_read_as_before(clustered: Path):
    """metacooler 0.6 wrote no digest: the group is checked and shown."""
    with h5py.File(clustered, "r+") as f:
        del f["clusters"].attrs["digests"]
    validate(clustered, full=True)
    mc = MetaCooler(clustered)
    assert mc.unmatched_groups == {}
    assert len(mc.clusters) == 5


def test_a_malformed_clusters_digest_is_refused(clustered: Path):
    with h5py.File(clustered, "r+") as f:
        f["clusters"].attrs["digests"] = json.dumps({"genomes": "x"})
    with pytest.raises(MetaCoolerFormatError, match="must hold a non-empty text"):
        validate(clustered, full=False)


def test_a_writer_drops_clusters_that_no_longer_match(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    source = _map(tmp_path / "map.metacool", binsize=500)
    write_clusters(source, ROUNDS, CLUSTERS, MEMBERS)
    _unmatch(source)
    out = tmp_path / "coarse.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(source, out, 1_000)
    assert "Dropped /clusters: the contigs changed" in caplog.text
    assert "(metaTOR)" in caplog.text
    assert MetaCooler(out).cluster_rounds == []


def test_a_regrouping_records_the_digest_of_the_new_contigs(clustered: Path):
    out = clustered.with_name("out.metacool")
    reassign(
        clustered,
        {"c1": "MAG_Z", "c2": "MAG_B", "c3": "MAG_A", "c4": "MAG_Z"},
        out,
        layout="genome-then-length",
    )
    from metacooler.schema import link_end_digest

    with h5py.File(out, "r") as f:
        assert json.loads(f["clusters"].attrs["digests"]) == {
            "contigs": link_end_digest(f, "contigs")
        }
    assert MetaCooler(out).unmatched_groups == {}


def test_copy_clusters_drops_a_group_that_no_longer_matches(
    clustered: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    _unmatch(clustered)
    with (
        h5py.File(clustered, "r") as src,
        h5py.File(tmp_path / "scratch.h5", "w") as dst,
    ):
        with caplog.at_level(logging.WARNING, logger="metacooler"):
            assert copy_clusters(src, dst) is False
        assert "clusters" not in dst
    assert "Dropped /clusters" in caplog.text
