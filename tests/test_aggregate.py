"""Tests for metacooler.ops.aggregate."""

from __future__ import annotations

import shutil
from pathlib import Path

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest

from metacooler.api import MetaCooler
from metacooler.io.network import network
from metacooler.ops.aggregate import _write_aggregated_cool, aggregate


class TestAggregate:
    def test_aggregate_contig(self, tiny_metacooler, tmp_path):
        out = tmp_path / "agg_contig.cool"
        aggregate(tiny_metacooler, out, level="contig")
        assert cooler.fileops.is_cooler(str(out))
        clr = cooler.Cooler(str(out))
        assert len(clr.chroms()) == 4

    def test_aggregate_genome(self, tiny_metacooler, tmp_path):
        out = tmp_path / "agg_genome.cool"
        aggregate(tiny_metacooler, out, level="genome")
        assert cooler.fileops.is_cooler(str(out))
        clr = cooler.Cooler(str(out))
        assert len(clr.chroms()) == 3

    def test_pixel_sum_preserved(self, tiny_metacooler, tmp_path):
        mc = MetaCooler(tiny_metacooler)
        original_sum = mc.pixels()["count"].sum()

        out = tmp_path / "agg.cool"
        aggregate(tiny_metacooler, out, level="contig")
        clr = cooler.Cooler(str(out))
        agg_sum = clr.pixels()[:]["count"].sum()
        assert agg_sum == original_sum


class TestAggregateSelection:
    """``genomes``/``contigs``/``filters``: the chromosomes of the selected
    contigs alone, and the contacts between them, which ``network`` sums the
    same way."""

    PATH = Path(__file__).parent / "data" / "assembly_1_rep1_1kb.metacool"

    @staticmethod
    def _pixels(path: Path) -> pd.DataFrame:
        """A ``.cool``'s pixels as ``network`` gives its edges."""
        clr = cooler.Cooler(str(path))
        names = clr.bins()[:]["chrom"].astype(str).to_numpy()
        pixels = clr.pixels()[:]
        return pd.DataFrame(
            {
                "node1": names[pixels["bin1_id"].to_numpy()],
                "node2": names[pixels["bin2_id"].to_numpy()],
                "value": pixels["count"].to_numpy(),
            }
        )

    @pytest.mark.parametrize(
        "selection",
        [
            {"filters": ["contigs.length >= 20kb"]},
            {"filters": ["genomes.completeness > 0.9"]},
            {"genomes": ["MAG_02", "MAG_05"], "contigs": ["contig_1_010"]},
            {"genomes": ["MAG_02"], "filters": ["contigs.coverage > 30"]},
        ],
    )
    @pytest.mark.parametrize("level", ["contig", "genome"])
    @pytest.mark.parametrize("chunksize", [100, 50_000_000])
    def test_the_contacts_are_the_networks(
        self, tmp_path: Path, selection: dict, level, chunksize: int
    ):
        out = tmp_path / "selected.cool"
        aggregate(self.PATH, out, level=level, chunksize=chunksize, **selection)
        edges = network(self.PATH, level=level, **selection)
        assert edges is not None and len(edges)
        got = self._pixels(out).sort_values(["node1", "node2"], ignore_index=True)
        want = edges.sort_values(["node1", "node2"], ignore_index=True)
        pd.testing.assert_frame_equal(got, want, check_dtype=False)
        every = tmp_path / "every.cool"
        aggregate(self.PATH, every, level=level)
        total = cooler.Cooler(str(every)).info["sum"]
        assert cooler.Cooler(str(out)).info["sum"] < total

    def test_the_chromosomes_are_the_selected_contigs(self, tmp_path: Path):
        mc = MetaCooler(self.PATH)
        out = tmp_path / "contigs.cool"
        aggregate(self.PATH, out, level="contig", filters=["contigs.length >= 20kb"])
        long = mc.contigs[mc.contigs["length"] >= 20_000]
        chroms = cooler.Cooler(str(out)).chroms()[:]
        assert chroms["name"].tolist() == long["name"].tolist()
        assert chroms["length"].tolist() == long["length"].tolist()

    def test_a_genome_is_as_long_as_its_selected_contigs(self, tmp_path: Path):
        mc = MetaCooler(self.PATH)
        out = tmp_path / "genomes.cool"
        aggregate(self.PATH, out, level="genome", filters=["contigs.length >= 20kb"])
        contigs = mc.contigs[mc.contigs["length"] >= 20_000]
        names = mc.genomes["name"].to_numpy()[contigs["genome_id"].to_numpy()]
        expected = contigs.groupby(names, sort=False)["length"].sum()
        chroms = cooler.Cooler(str(out)).chroms()[:]
        assert chroms["name"].tolist() == expected.index.tolist()
        assert chroms["length"].tolist() == expected.tolist()

    def test_whole_genomes_keep_their_length(self, tmp_path: Path):
        mc = MetaCooler(self.PATH)
        out = tmp_path / "genomes.cool"
        aggregate(self.PATH, out, level="genome", genomes=["MAG_09", "MAG_01"])
        chroms = cooler.Cooler(str(out)).chroms()[:]
        genomes = mc.genomes.set_index("name").loc[["MAG_01", "MAG_09"]]
        assert chroms["name"].tolist() == ["MAG_01", "MAG_09"]  # the map's order
        assert chroms["length"].tolist() == genomes["length"].tolist()

    def test_a_selection_without_a_contact(self, tmp_path: Path):
        """Selected contigs that touch nothing selected: their chromosomes,
        and no pixel."""
        from metacooler.io.create import from_pairs

        bins = tmp_path / "bins.bed"
        bins.write_text("c1\t0\t1000\nc2\t0\t1000\nc3\t0\t500\n")
        pairs = tmp_path / "contacts.pairs"
        pairs.write_text(
            "#columns: readID chrom1 pos1 chrom2 pos2\nr1\tc1\t10\tc2\t20\n"
        )
        path = tmp_path / "map.metacool"
        from_pairs(uri=path, bins=bins, pairs=pairs)
        for level in ("contig", "genome"):
            out = tmp_path / f"{level}.cool"
            aggregate(path, out, level=level, contigs=["c3"])
            clr = cooler.Cooler(str(out))
            assert len(clr.chroms()[:]) == 1
            assert len(clr.pixels()[:]) == 0

    def test_a_genome_too_long_for_a_cooler_can_be_left_out(
        self, tmp_path: Path, tiny_metacooler: Path
    ):
        """The error names the selection, which leaves the genome out. A
        genome is as long as its contigs, which metacooler counts its length
        from: MAG_1's two contigs are made 1.5 Gbp each."""
        f = tmp_path / "big.metacool"
        shutil.copy(tiny_metacooler, f)
        with h5py.File(f, "a") as h:
            lengths = h["contigs"]["length"][:]
            lengths[h["contigs"]["genome_id"][:] == 1] = 1_500_000_000
            h["contigs"]["length"][...] = lengths
        mc = MetaCooler(f, validate=False)
        with pytest.raises(ValueError, match=r"leave them out with .*--filter"):
            _write_aggregated_cool(mc, tmp_path / "all.cool", level="genome")
        others = np.flatnonzero(mc.contigs["genome_id"].to_numpy() != 1)
        _write_aggregated_cool(
            mc, tmp_path / "rest.cool", level="genome", contig_ids=others
        )
        rest = cooler.Cooler(str(tmp_path / "rest.cool")).chroms()[:]
        names = mc.genomes["name"].tolist()
        assert rest["name"].tolist() == [names[0], names[2]]

    @pytest.mark.parametrize(
        ("selection", "error", "message"),
        [
            ({"genomes": ["MAG_99"]}, KeyError, r"MAG_99"),
            ({"filters": ["genomes.length > 1Gb"]}, ValueError, r"Nothing passed"),
        ],
    )
    def test_a_selection_of_nothing_writes_nothing(
        self, tmp_path: Path, selection, error, message
    ):
        out = tmp_path / "none.cool"
        with pytest.raises(error, match=message):
            aggregate(self.PATH, out, **selection)
        assert not out.exists()
