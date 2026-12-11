"""What a reassignment keeps of the link sets found from the assignment: the
links that still hold, and the units a set then says nothing of
(docs/format.md#links).

The map's contacts are chosen: each mobile element (a cluster of the round
``mge``, its contig in ``__unbinned__``) touches the genomes it is said to
below, so that which links hold can be worked out by hand.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import cast

import h5py
import numpy as np
import pandas as pd
import pytest
from _cli_output import flat
from click.testing import CliRunner

from metacooler.api import MetaCooler
from metacooler.cli.main import cli
from metacooler.io.clusters import write_clusters
from metacooler.io.create import from_pairs
from metacooler.io.links import (
    Reassignment,
    contigs_in_contact,
    held_genomes,
    write_links,
)
from metacooler.io.reassign import _not_carried_by_regroup, reassign
from metacooler.ops.binnify import binnify
from metacooler.schema import Layout, MetaCoolerFormatError, validate

LENGTHS = {
    "a1": 2_000,
    "a2": 1_000,
    "b1": 2_000,
    "b2": 1_000,
    "c1": 2_000,
    "c2": 1_000,
    "d1": 2_000,
    "m1": 500,
    "m2": 500,
    "m3": 500,
}
ASSIGNMENT = {
    "a1": "MAG_A",
    "a2": "MAG_A",
    "b1": "MAG_B",
    "b2": "MAG_B",
    "c1": "MAG_C",
    "c2": "MAG_C",
    "d1": "MAG_D",
    "m1": "__unbinned__",
    "m2": "__unbinned__",
    "m3": "__unbinned__",
}
#: The contacts of the map, each pair of contigs so many times.
CONTACTS = {
    ("a1", "a2"): 5,
    ("b1", "b2"): 5,
    ("c1", "c2"): 5,
    ("m1", "c1"): 4,
    ("m2", "d1"): 4,
    ("m2", "a2"): 2,
    ("m3", "a1"): 3,
}
#: a2 goes from MAG_A to MAG_B: both genomes change; MGE_2 touches a2, MGE_3
#: touches a1, MGE_1 neither.
MOVE = {"a2": "MAG_B"}
#: The mobile elements' hosts, as metaTOR finds them: a link from each to
#: each genome it touches.
HOSTS = pd.DataFrame(
    {
        "source": ["MGE_1", "MGE_2", "MGE_2", "MGE_3"],
        "target": ["MAG_C", "MAG_A", "MAG_D", "MAG_A"],
        "signal": [4.0, 2.0, 4.0, 3.0],
        "share": [100.0, 33.3, 66.7, 100.0],
    }
)


def _map(path: Path) -> Path:
    pairs = path.with_suffix(".pairs")
    rows = []
    for (first, second), n in CONTACTS.items():
        rows += [f"r{len(rows) + k}\t{first}\t10\t{second}\t10\n" for k in range(n)]
    pairs.write_text(
        "## pairs format v1.0\n"
        + "".join(f"#chromsize: {c} {n}\n" for c, n in LENGTHS.items())
        + "#columns: readID chrom1 pos1 chrom2 pos2\n"
        + "".join(rows)
    )
    from_pairs(path, binsize=500, pairs=pairs, contig_genome_map=ASSIGNMENT, ps=False)
    write_clusters(
        path,
        ["mge"],
        pd.DataFrame({"round": "mge", "name": ["MGE_1", "MGE_2", "MGE_3"]}),
        pd.DataFrame(
            {
                "round": "mge",
                "cluster": ["MGE_1", "MGE_2", "MGE_3"],
                "contig": ["m1", "m2", "m3"],
            }
        ),
    )
    write_links(
        path,
        "hosts",
        HOSTS,
        ends=("clusters/mge", "genomes"),
        parameters={"tool": "metator host"},
        depends_on="pixels",
    )
    return path


@pytest.fixture(scope="module")
def built(tmp_path_factory: pytest.TempPathFactory) -> Path:
    return _map(tmp_path_factory.mktemp("held") / "map.metacool")


@pytest.fixture
def linked(built: Path, tmp_path: Path) -> Path:
    import shutil

    path = tmp_path / "map.metacool"
    shutil.copy(built, path)
    return path


def _links(mc: MetaCooler, name: str) -> set[tuple]:
    return set(mc.links(name).itertuples(index=False, name=None))


def test_links_list_counts_the_units_left_unresolved(linked: Path):
    """A set some of whose links an edit dropped says how many units it
    says nothing of any more; their names are in its JSON."""
    reassign(linked, MOVE, None, inplace=True, layout="keep", record=False)
    result = CliRunner().invoke(
        cli, ["links", "list", str(linked)], env={"COLUMNS": "200"}
    )
    assert result.exit_code == 0, result.output
    output = flat(result.output)
    assert "Depends on ┃ Unresolved ┃" in output, output
    assert (
        "hosts clusters/mge → genomes 1 signal, share metator host pixels, "
        "clusters/mge, genome_id 2"
    ) in output, output
    result = CliRunner().invoke(cli, ["links", "list", str(linked), "--json"])
    assert result.exit_code == 0, result.output
    assert json.loads(result.output)[0]["unresolved"] == ["MGE_2", "MGE_3"]


# ---------------------------------------------------------------------------
# The genomes that keep their contigs, and the contigs in contact
# ---------------------------------------------------------------------------


def test_held_genomes():
    """Genome 0 renamed (row 2), 1 and 2 merged (row 0), 3 split (rows 1 and
    3), 4 gone."""
    old = np.array([0, 0, 1, 2, 3, 3])
    new = np.array([2, 2, 0, 0, 1, 3])
    assert held_genomes(old, new, 5, 4).tolist() == [2, -1, -1, -1, -1]


def test_unbinned_keeps_its_contigs_as_unbinned_alone():
    """__unbinned__ is row 0 of both maps. Its contigs, whole, make genome 1,
    and genome 1's, whole, go to __unbinned__: neither keeps them, though no
    other contig moved; genome 2 does."""
    old = np.array([0, 1, 2])
    new = np.array([1, 0, 2])
    assert held_genomes(old, new, 3, 3).tolist() == [1, 0, 2]
    assert held_genomes(old, new, 3, 3, unbinned=(0, 0)).tolist() == [-1, -1, 2]
    assert held_genomes(old, old, 3, 3, unbinned=(0, 0)).tolist() == [0, 1, 2]


def test_a_reassignment_is_what_it_changes():
    change = Reassignment(
        genome_map=np.array([2, -1, -1]), n_genomes=4, old_genome=np.array([0, 1, 2])
    )
    assert change.changed.tolist() == [False, True, True]
    assert change.new_genomes.tolist() == [0, 1, 3]


def test_the_contigs_in_contact(linked: Path):
    mc = MetaCooler(linked)
    names = mc.contigs["name"].astype(str).tolist()
    with mc.open() as grp:
        near = contigs_in_contact(grp, np.isin(names, ["a2"]), chunksize=3)
        assert {n for n, hit in zip(names, near, strict=True) if hit} == {
            "a1",
            "a2",
            "m2",
        }
        none = contigs_in_contact(grp, np.zeros(len(names), bool), chunksize=3)
        assert not none.any()


# ---------------------------------------------------------------------------
# A set found from the contacts
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("layout", "inplace"),
    [("keep", False), ("keep", True), ("genome-then-alpha", False)],
    ids=["relabel", "relabel-in-place", "regroup"],
)
def test_the_links_that_still_hold_are_kept(
    linked: Path, layout: str, inplace: bool, caplog: pytest.LogCaptureFixture
):
    """MGE_1 touches neither changed genome: its link holds. MGE_2 touches a2,
    which moved, so its share of the genomes may change, and MGE_3 lost its
    link to MAG_A, which changed: the set says nothing of them."""
    out = linked if inplace else linked.with_name("out.metacool")
    with caplog.at_level(logging.INFO, logger="metacooler"):
        reassign(
            linked,
            MOVE,
            None if inplace else out,
            inplace=inplace,
            layout=cast("Layout", layout),
            record=False,
        )
    mc = MetaCooler(out)
    assert _links(mc, "hosts") == {("MGE_1", "MAG_C", 4.0, 100.0)}
    assert mc.link_sets["hosts"]["unresolved"] == ["MGE_2", "MGE_3"]
    assert "Reading the contacts of the 4 contig(s) whose genomes change" in (
        caplog.text
    )
    assert (
        "Kept 1 of the 4 link(s) of the set 'hosts', which still hold: the others "
        "join units whose contigs changed genome, or in contact with them. It now "
        "says nothing of 2 of the clusters of the round 'mge': MGE_2, MGE_3"
    ) in caplog.text
    assert "(metator host)" in caplog.text
    validate(out, full=True)


def test_the_units_it_says_nothing_of_are_named_on_read(
    linked: Path, caplog: pytest.LogCaptureFixture
):
    reassign(linked, MOVE, inplace=True, layout="keep", record=False)
    mc = MetaCooler(linked)
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        mc.links("hosts")
        mc.links("hosts")
    assert caplog.text.count("says nothing of 2 of the clusters") == 1
    assert "MGE_2, MGE_3. Find them again" in caplog.text


def test_a_reassignment_away_from_every_link_keeps_them_all(linked: Path):
    """b2 leaves MAG_B for a genome of its own: no mobile element touches
    either, nor their contigs."""
    reassign(linked, {"b2": "MAG_E"}, inplace=True, layout="keep", record=False)
    mc = MetaCooler(linked)
    assert _links(mc, "hosts") == set(HOSTS.itertuples(index=False, name=None))
    assert mc.link_sets["hosts"]["unresolved"] == []


def test_a_set_left_without_links_is_dropped(
    linked: Path, caplog: pytest.LogCaptureFixture
):
    """c2 joins MAG_D: MGE_1 and MGE_2 touch c1 and d1; MGE_3's MAG_A holds;
    then a2 moves, and MAG_A changes."""
    reassign(linked, {"c2": "MAG_D"}, inplace=True, layout="keep", record=False)
    mc = MetaCooler(linked)
    assert _links(mc, "hosts") == {("MGE_3", "MAG_A", 3.0, 100.0)}
    assert mc.link_sets["hosts"]["unresolved"] == ["MGE_1", "MGE_2"]
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(linked, MOVE, inplace=True, layout="keep", record=False)
    assert MetaCooler(linked).link_sets == {}
    assert "Dropped the link set 'hosts'" in caplog.text


def test_the_unbinned_contigs_made_a_genome_whole(
    linked: Path, caplog: pytest.LogCaptureFixture
):
    """m1, m2 and m3, all of __unbinned__, make MAG_M: not __unbinned__
    renamed, a genome made, which each mobile element holds a contig of; the
    set, left without links, goes."""
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(
            linked,
            dict.fromkeys(["m1", "m2", "m3"], "MAG_M"),
            inplace=True,
            layout="keep",
            record=False,
        )
    assert MetaCooler(linked).link_sets == {}
    assert "Dropped the link set 'hosts'" in caplog.text
    validate(linked, full=True)


def test_a_second_reassignment_keeps_what_the_first_left(linked: Path):
    reassign(linked, MOVE, inplace=True, layout="keep", record=False)
    # Away from MGE_1: the set says nothing more, and nothing less.
    reassign(linked, {"b1": "MAG_E"}, inplace=True, layout="keep", record=False)
    mc = MetaCooler(linked)
    assert _links(mc, "hosts") == {("MGE_1", "MAG_C", 4.0, 100.0)}
    assert mc.link_sets["hosts"]["unresolved"] == ["MGE_2", "MGE_3"]
    validate(linked, full=True)


def test_an_undirected_set_from_the_contacts(linked: Path):
    """Between genomes: MAG_A and MAG_B changed, __unbinned__ holds contigs in
    contact with them, and MAG_D lost its link to MAG_B."""
    write_links(
        linked,
        "near",
        pd.DataFrame(
            {
                "source": ["MAG_A", "MAG_C", "MAG_B"],
                "target": ["MAG_B", "MAG_D", "MAG_D"],
            }
        ),
        ends=("genomes", "genomes"),
        directed=False,
        depends_on="pixels",
    )
    reassign(linked, MOVE, inplace=True, layout="keep", record=False)
    mc = MetaCooler(linked)
    assert _links(mc, "near") == {("MAG_C", "MAG_D")}
    assert mc.link_sets["near"]["unresolved"] == [
        "__unbinned__",
        "MAG_A",
        "MAG_B",
        "MAG_D",
    ]
    validate(linked, full=True)


def test_a_set_without_links_from_the_contacts_is_dropped(
    linked: Path, caplog: pytest.LogCaptureFixture
):
    """No link to keep, and no contact read for it."""
    write_links(
        linked,
        "none",
        pd.DataFrame(
            {"source": pd.Series([], dtype=str), "target": pd.Series([], dtype=str)}
        ),
        ends=("clusters/mge", "genomes"),
        depends_on="pixels",
    )
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(linked, MOVE, inplace=True, layout="keep", record=False)
    assert "none" not in MetaCooler(linked).link_sets
    assert "Dropped the link set 'none'" in caplog.text


# ---------------------------------------------------------------------------
# A set found from the assignment alone
# ---------------------------------------------------------------------------


def test_a_set_whose_targets_changed_is_dropped(
    linked: Path, caplog: pytest.LogCaptureFixture
):
    """Without the contacts, nothing bounds which source may now be linked to
    a genome that changed."""
    write_links(
        linked,
        "like",
        pd.DataFrame({"source": ["MAG_C"], "target": ["MAG_D"]}),
        ends=("genomes", "genomes"),
    )
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        reassign(linked, MOVE, inplace=True, layout="keep", record=False)
    assert "like" not in MetaCooler(linked).link_sets
    assert "Dropped the link set 'like'" in caplog.text


def test_a_set_whose_sources_changed_keeps_the_others(linked: Path):
    """From the genomes to the mobile elements, which the reassignment does
    not touch: the links of the genomes that keep their contigs hold, and the
    new genomes are what the set says nothing of."""
    write_links(
        linked,
        "carries",
        pd.DataFrame({"source": ["MAG_C", "MAG_A"], "target": ["MGE_1", "MGE_3"]}),
        ends=("genomes", "clusters/mge"),
    )
    reassign(linked, MOVE, inplace=True, layout="genome-then-alpha", record=False)
    mc = MetaCooler(linked)
    assert _links(mc, "carries") == {("MAG_C", "MGE_1")}
    assert mc.link_sets["carries"]["unresolved"] == ["MAG_A", "MAG_B"]
    validate(linked, full=True)


def test_a_set_of_contigs_keeps_its_links_but_of_the_contigs_that_moved(
    linked: Path,
):
    """Its links join units the reassignment does not touch; the contigs of
    the genomes that changed are what it says nothing of."""
    write_links(
        linked,
        "sites",
        pd.DataFrame({"source": ["m1", "m3"], "target": ["MGE_1", "MGE_3"]}),
        ends=("contigs", "clusters/mge"),
        depends_on="genome_id",
    )
    reassign(linked, MOVE, inplace=True, layout="keep", record=False)
    mc = MetaCooler(linked)
    assert _links(mc, "sites") == {("m1", "MGE_1"), ("m3", "MGE_3")}
    assert mc.link_sets["sites"]["unresolved"] == ["a1", "a2", "b1", "b2"]


# ---------------------------------------------------------------------------
# The writers carry what a set says nothing of; validate checks it
# ---------------------------------------------------------------------------


def test_the_writers_carry_it(linked: Path, tmp_path: Path):
    reassign(linked, MOVE, inplace=True, layout="keep", record=False)
    assert _not_carried_by_regroup(MetaCooler(linked)) == []
    # No contig moves, they are laid out anew.
    regrouped = tmp_path / "regrouped.metacool"
    reassign(linked, {"a1": "MAG_A"}, regrouped, layout="genome-then-alpha")
    coarse = tmp_path / "coarse.metacool"
    binnify(linked, coarse, 1_000)
    for path in (regrouped, coarse):
        assert MetaCooler(path).link_sets["hosts"]["unresolved"] == ["MGE_2", "MGE_3"]
        validate(path, full=True)


def test_a_merge_compares_what_sets_say_nothing_of(linked: Path, tmp_path: Path):
    """Two maps whose set says nothing of the same units merge, the set
    kept; one whose set says nothing of others is warned of."""
    from metacooler.io.merge import merge

    write_links(
        linked,
        "carries",
        pd.DataFrame({"source": ["MAG_C", "MAG_A"], "target": ["MGE_1", "MGE_3"]}),
        ends=("genomes", "clusters/mge"),
    )
    reassign(linked, MOVE, inplace=True, layout="keep", record=False)
    import shutil

    twin = tmp_path / "twin.metacool"
    shutil.copy(linked, twin)
    merged = tmp_path / "merged.metacool"
    merge([linked, twin], merged)
    mc = MetaCooler(merged)
    assert mc.link_sets["carries"]["unresolved"] == ["MAG_A", "MAG_B"]
    validate(merged, full=True)


def _corrupt(path: Path, edit) -> None:
    with h5py.File(path, "r+") as f:
        edit(f["links/hosts"])


@pytest.mark.parametrize(
    ("edit", "message"),
    [
        (
            lambda g: g.create_dataset("unresolved", data=np.array([5], "i4")),
            r"unresolved values out of range \[0, 3\)",
        ),
        (
            lambda g: g.create_dataset("unresolved", data=np.array([1, 0], "i4")),
            "unresolved is not sorted, or a unit is repeated",
        ),
        (
            lambda g: g.create_dataset("unresolved", data=np.array([0.5])),
            "unresolved must hold integers",
        ),
        (
            lambda g: g.create_group("unresolved"),
            "unresolved must be a one-dimensional dataset",
        ),
    ],
    ids=["out-of-range", "unsorted", "not-integers", "a-group"],
)
def test_validate_refuses_what_is_no_unit(linked: Path, edit, message: str):
    _corrupt(linked, edit)
    with pytest.raises(MetaCoolerFormatError, match=message):
        validate(linked, full=True)
