"""A map's provenance lists stay bounded, and its ``metadata`` attribute is
rewritten where it is stored.

``commands``, ``reassign`` and ``annotate`` keep their last ``HISTORY_LENGTH``
entries each, and a reassignment run again, which moves nothing, adds none (see
docs/format.md#history); the 25 runs of ``test_staged_edit.TestBoundedHistory``
measure what that does to a map updated in place.
"""

from __future__ import annotations

import json
from pathlib import Path

import h5py
import numpy as np
import pytest
from click.testing import CliRunner

import metacooler
from metacooler.api import MetaCooler
from metacooler.cli.main import cli
from metacooler.io._utils import append_history, read_metadata, write_metadata
from metacooler.io.reassign import reassign
from metacooler.io.staging import copy_fresh, edit_metadata
from metacooler.io.weights import store_weights
from metacooler.schema import HISTORY_LENGTH, validate

#: More runs than a list keeps.
RUNS = HISTORY_LENGTH + 4
DATA = Path(__file__).parent / "data"

#: HDF5 1.12 (the HDF5 of h5py 3.8 and 3.9's wheels) leaves an attribute's
#: old variable-length value behind however it is rewritten; 1.14 frees it
#: first, and stores the new value in its place where it fits.
FREES_OLD_VALUES = h5py.version.hdf5_version_tuple >= (1, 14)


def _set_metadata(path: Path, **keys: object) -> None:
    """Give the map *path* these metadata keys, as an earlier version left them."""
    with h5py.File(path, "r+") as f:
        metadata = json.loads(f.attrs.get("metadata", "{}"))
        metadata.update(keys)
        f.attrs["metadata"] = json.dumps(metadata)


def _move_contig_d(tmp_path: Path, run: int) -> Path:
    """A table moving ``contig_D`` to ``MAG_1`` or ``MAG_2``, by the parity of
    *run*: two runs in a row never give the same entry."""
    genome = ("MAG_1", "MAG_2")[run % 2]
    table = tmp_path / f"contig_D_to_{genome}.tsv"
    table.write_text(f"contig_name\tgenome_name\ncontig_D\t{genome}\n")
    return table


def _coverage(path: Path, tmp_path: Path, value: float) -> Path:
    """A contigs table giving every contig of *path* a coverage of *value*."""
    names = MetaCooler(path).contigs["name"].astype(str)
    table = tmp_path / f"coverage_{value}.tsv"
    table.write_text(
        "contig_name\tcoverage\n" + "".join(f"{n}\t{value}\n" for n in names)
    )
    return table


class TestAppendHistory:
    def test_the_last_entries_are_kept(self):
        metadata: dict = {}
        for run in range(RUNS):
            append_history(metadata, "commands", [f"metacooler run {run}"])
        assert metadata["commands"] == [
            f"metacooler run {run}" for run in range(RUNS - HISTORY_LENGTH, RUNS)
        ]

    def test_every_entry_is_appended(self):
        """An entry the same as the one before may be another run's: two
        different mappings, each moving one contig, record the same."""
        metadata: dict = {}
        append_history(metadata, "reassign", [{"n": 1}, {"n": 1}])
        append_history(metadata, "reassign", [{"n": 1}])
        assert metadata["reassign"] == [{"n": 1}] * 3

    def test_a_longer_list_is_trimmed_by_the_next_entry(self):
        """A list an earlier version wrote, unbounded."""
        metadata: dict = {"annotate": [{"run": run} for run in range(40)]}
        append_history(metadata, "annotate", [{"run": 40}])
        assert metadata["annotate"] == [{"run": run} for run in range(25, 41)]

    def test_nothing_to_append_changes_nothing(self):
        held = list(range(40))
        metadata: dict = {"commands": held}
        append_history(metadata, "commands", [])
        assert metadata["commands"] is held

    def test_the_list_given_is_not_changed(self):
        """The source map's metadata, which a writer copies."""
        held = ["metacooler create pairs"]
        metadata = {"commands": held}
        append_history(metadata, "commands", ["metacooler annotate"])
        assert held == ["metacooler create pairs"]
        assert metadata["commands"] == [
            "metacooler create pairs",
            "metacooler annotate",
        ]

    def test_a_value_that_is_not_a_list_becomes_its_first_entry(self):
        metadata: dict = {"commands": "another tool's"}
        append_history(metadata, "commands", ["metacooler annotate"])
        assert metadata["commands"] == ["another tool's", "metacooler annotate"]


class TestWriteMetadata:
    @pytest.mark.skipif(not FREES_OLD_VALUES, reason="HDF5 1.12 keeps old values")
    def test_a_rewrite_of_the_same_size_takes_no_more_space(
        self, tiny_metacooler: Path
    ):
        """HDF5 frees the old value before it stores the new one, which takes
        its place: a write of the map leaves no copy of its history behind.
        Past 4 KB, as a long history is, the value has a heap collection of
        its own."""
        with h5py.File(tiny_metacooler, "r+") as f:
            write_metadata(f, {**read_metadata(f), "history": "0" * 6_000})
        size = tiny_metacooler.stat().st_size
        for run in range(1, 6):
            with h5py.File(tiny_metacooler, "r+") as f:
                write_metadata(f, {**read_metadata(f), "history": str(run) * 6_000})
        assert tiny_metacooler.stat().st_size == size
        assert MetaCooler(tiny_metacooler).metadata["history"] == "5" * 6_000

    def test_the_attribute_is_text_that_cooler_reads(self, tiny_metacooler: Path):
        with h5py.File(tiny_metacooler, "r+") as f:
            write_metadata(f, {**read_metadata(f), "sample": "échantillon"})
            stored = f.attrs.get_id("metadata")
            kind = h5py.check_string_dtype(stored.dtype)
            assert kind is not None and kind.length is None and stored.shape == ()
        import cooler

        assert cooler.Cooler(str(tiny_metacooler)).info["metadata"]["sample"] == (
            "échantillon"
        )

    def test_fixed_length_text_is_replaced_not_truncated(self, tiny_metacooler: Path):
        """Another tool's attribute, which a write in place would cut to its
        length."""
        with h5py.File(tiny_metacooler, "r+") as f:
            f.attrs["metadata"] = np.bytes_(b'{"sample": "S1"}')
        with h5py.File(tiny_metacooler, "r+") as f:
            metadata = read_metadata(f)
            assert metadata == {"sample": "S1"}
            write_metadata(f, {**metadata, "enzyme": "DpnII and HinfI"})
        assert MetaCooler(tiny_metacooler).metadata == {
            "sample": "S1",
            "enzyme": "DpnII and HinfI",
        }

    def test_a_map_without_one_gets_one(self, tiny_metacooler: Path):
        with h5py.File(tiny_metacooler, "r+") as f:
            del f.attrs["metadata"]
            assert read_metadata(f) == {}
            write_metadata(f, {"sample": "S1"})
        assert MetaCooler(tiny_metacooler).metadata == {"sample": "S1"}


class TestCopyFresh:
    def test_a_copy_given_its_metadata(self, tiny_metacooler: Path, tmp_path: Path):
        out = tmp_path / "copy.metacool"
        copy_fresh(tiny_metacooler, out, metadata={"sample": "S2"})
        validate(out, full=True)
        assert MetaCooler(out).metadata == {"sample": "S2"}
        with h5py.File(tiny_metacooler, "r") as src, h5py.File(out, "r") as dst:
            assert set(dst.attrs) == set(src.attrs)
            for key in src.attrs:
                if key != "metadata":
                    assert np.array_equal(dst.attrs[key], src.attrs[key]), key

    def test_an_entry_given_its_metadata(self, tiny_mmetacool: Path, tmp_path: Path):
        out = tmp_path / "entry1.metacool"
        copy_fresh(tiny_mmetacool, out, group="entries/entry1", metadata={"a": 1})
        validate(out, full=True)
        assert MetaCooler(out).metadata == {"a": 1}


class TestWritersKeepTheLastEntries:
    def test_reassign_in_place(self, tiny_metacooler: Path, tmp_path: Path):
        for run in range(RUNS):
            reassign(
                tiny_metacooler,
                _move_contig_d(tmp_path, run),
                inplace=True,
                layout="keep",
            )
        history = MetaCooler(tiny_metacooler).metadata["reassign"]
        assert [Path(entry["table"]).name for entry in history] == [
            _move_contig_d(tmp_path, run).name
            for run in range(RUNS - HISTORY_LENGTH, RUNS)
        ]

    def test_reassign_run_again(self, tiny_metacooler: Path, tmp_path: Path):
        """Run again, a reassignment moves nothing: its entry is there
        already, however often it runs."""
        table = _move_contig_d(tmp_path, 1)
        for _ in range(4):
            reassign(tiny_metacooler, table, inplace=True, layout="keep")
        history = MetaCooler(tiny_metacooler).metadata["reassign"]
        assert [
            (Path(e["table"]).name, e["n_contigs_reassigned"]) for e in history
        ] == [(table.name, 1)]

    def test_reassign_moving_nothing_from_another_table(
        self, tiny_metacooler: Path, tmp_path: Path
    ):
        """A table that moves nothing, but is not the last entry's: an entry
        of its own, which says that it moved nothing."""
        reassign(tiny_metacooler, _move_contig_d(tmp_path, 1), inplace=True)
        again = tmp_path / "again.tsv"
        again.write_text("contig_name\tgenome_name\ncontig_D\tMAG_2\n")
        reassign(tiny_metacooler, again, inplace=True)
        history = MetaCooler(tiny_metacooler).metadata["reassign"]
        assert [
            (Path(e["table"]).name, e["n_contigs_reassigned"]) for e in history
        ] == [
            ("contig_D_to_MAG_2.tsv", 1),
            ("again.tsv", 0),
        ]

    def test_reassign_from_two_mappings(self, tiny_metacooler: Path):
        """Two mappings, each moving a contig, record the same entry -- a
        mapping has no table to name: two runs, two entries."""
        for moved in ({"contig_D": "MAG_2"}, {"contig_A": "MAG_2"}):
            reassign(tiny_metacooler, moved, inplace=True, layout="keep")
        history = MetaCooler(tiny_metacooler).metadata["reassign"]
        assert history[0] == history[1]
        assert [entry["n_contigs_reassigned"] for entry in history] == [1, 1]

    def test_reassign_to_an_output(self, tiny_metacooler: Path, tmp_path: Path):
        """The relabelled copy is given its metadata as it is made."""
        _set_metadata(
            tiny_metacooler, reassign=[{"run": run} for run in range(HISTORY_LENGTH)]
        )
        out = tmp_path / "out.metacool"
        reassign(tiny_metacooler, _move_contig_d(tmp_path, 1), out, layout="keep")
        validate(out, full=True)
        history = MetaCooler(out).metadata["reassign"]
        assert len(history) == HISTORY_LENGTH
        assert history[0] == {"run": 1}
        assert history[-1]["source"] == str(tiny_metacooler)
        assert MetaCooler(out).genomes.set_index("name").loc["MAG_2", "n_contigs"] == 2

    def test_annotate_in_place(self, tiny_metacooler: Path, tmp_path: Path):
        table = _coverage(tiny_metacooler, tmp_path, 2.5)
        for _ in range(RUNS // 2):
            metacooler.annotate(tiny_metacooler, contigs_table=table, inplace=True)
            metacooler.annotate(
                tiny_metacooler, drop=["contigs.coverage"], inplace=True
            )
        history = MetaCooler(tiny_metacooler).metadata["annotate"]
        assert len(history) == HISTORY_LENGTH
        assert [entry["added"] or entry["dropped"] for entry in history] == [
            ["contigs.coverage"]
        ] * HISTORY_LENGTH
        assert history[-1]["dropped"] == ["contigs.coverage"]

    def test_store_weights_commands(self, tiny_metacooler: Path):
        n_bins = len(MetaCooler(tiny_metacooler).bins()[:])
        for run in range(RUNS):
            store_weights(
                tiny_metacooler,
                "w",
                np.full(n_bins, float(run + 1)),
                method="test",
                depends_on="pixels",
                force=True,
                commands=[f"tool weights --run {run}"],
            )
        assert MetaCooler(tiny_metacooler).metadata["commands"] == [
            f"tool weights --run {run}" for run in range(RUNS - HISTORY_LENGTH, RUNS)
        ]

    def test_annotate_from_the_command_line(
        self, tiny_metacooler: Path, tmp_path: Path
    ):
        """Each run records its command line and its entry."""
        runner = CliRunner()
        tables = [_coverage(tiny_metacooler, tmp_path, v) for v in (1.0, 2.0)]
        for run in range(RUNS):
            args = ["annotate", str(tiny_metacooler), "--inplace", "--replace"]
            args += ["--contigs", str(tables[run % 2]), "--contigs-format", "1"]
            result = runner.invoke(cli, args)
            assert result.exit_code == 0, result.output
        metadata = MetaCooler(tiny_metacooler).metadata
        assert len(metadata["annotate"]) == len(metadata["commands"]) == HISTORY_LENGTH
        assert str(tables[(RUNS - 1) % 2]) in metadata["commands"][-1]
        assert metadata["annotate"][-1]["contigs_table"] == str(tables[(RUNS - 1) % 2])

    def test_merge_from_the_command_line(self, tmp_path: Path):
        """Every input's command lines, then the merge's: the last of them."""
        inputs = []
        for name in ("rep1", "rep2"):
            path = tmp_path / f"{name}.metacool"
            path.write_bytes((DATA / f"assembly_1_{name}_1kb.metacool").read_bytes())
            commands = [f"metacooler run {name} {run}" for run in range(HISTORY_LENGTH)]
            _set_metadata(path, commands=commands)
            inputs.append(path)
        out = tmp_path / "merged.metacool"
        result = CliRunner().invoke(cli, ["merge", *map(str, inputs), "-o", str(out)])
        assert result.exit_code == 0, result.output
        commands = MetaCooler(out).metadata["commands"]
        assert len(commands) == HISTORY_LENGTH
        assert commands[:-1] == [f"metacooler run rep2 {run}" for run in range(1, 16)]
        assert "merge" in commands[-1] and str(out) in commands[-1]


class TestAnEarlierMapsHistory:
    """A map that an earlier version wrote may hold longer lists: its next
    run that adds an entry keeps the last ones; a write that adds none leaves
    them as they are."""

    @pytest.fixture
    def earlier(self, tiny_metacooler: Path) -> Path:
        _set_metadata(
            tiny_metacooler,
            reassign=[{"run": run} for run in range(40)],
            annotate=[{"run": run} for run in range(40)],
        )
        return tiny_metacooler

    def test_its_next_run_trims_its_list(self, earlier: Path, tmp_path: Path):
        reassign(earlier, _move_contig_d(tmp_path, 1), inplace=True, layout="keep")
        metadata = MetaCooler(earlier).metadata
        assert metadata["reassign"][:-1] == [{"run": run} for run in range(25, 40)]
        assert len(metadata["reassign"]) == HISTORY_LENGTH
        assert len(metadata["annotate"]) == 40

    def test_a_write_that_adds_no_entry_leaves_it(self, earlier: Path):
        edit_metadata(earlier, lambda metadata: metadata.update({"sample": "S1"}))
        metadata = MetaCooler(earlier).metadata
        assert len(metadata["reassign"]) == len(metadata["annotate"]) == 40
        assert metadata["sample"] == "S1"
