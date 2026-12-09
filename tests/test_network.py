"""Tests for network edge list export."""

from __future__ import annotations

import io
from pathlib import Path
from typing import Any, Literal

import numpy as np
import pandas as pd
import pytest
from _edges import assert_ids_name

from metacooler.api import MetaCooler
from metacooler.io.network import network

DATA = Path(__file__).parent / "data"


class TestNetwork:
    def test_network_bins_level(self, tmp_path: Path, tiny_metacooler: Path):
        out = tmp_path / "edges_bins.tsv"
        network(tiny_metacooler, level="bin", out=out)
        assert out.exists()
        lines = out.read_text().strip().split("\n")
        assert len(lines) > 0
        # Each line should have 3 tab-separated columns
        for line in lines:
            parts = line.split("\t")
            assert len(parts) == 3

    def test_network_contigs_level(self, tmp_path: Path, tiny_metacooler: Path):
        out = tmp_path / "edges_contigs.tsv"
        network(tiny_metacooler, level="contig", out=out)
        assert out.exists()
        lines = out.read_text().strip().split("\n")
        assert len(lines) > 0
        # Node names should be contig names
        first_parts = lines[0].split("\t")
        assert not first_parts[0].isdigit() or first_parts[0] == "0"

    def test_network_genomes_level(self, tmp_path: Path, tiny_metacooler: Path):
        out = tmp_path / "edges_genomes.tsv"
        network(tiny_metacooler, level="genome", out=out)
        assert out.exists()
        lines = out.read_text().strip().split("\n")
        assert len(lines) > 0

    def test_network_invalid_weight(self, tmp_path: Path, tiny_metacooler: Path):
        with pytest.raises(ValueError, match="not found"):
            network(tiny_metacooler, level="bin", weight="nonexistent")

    @pytest.mark.parametrize("level", ["bin", "contig", "genome"])
    def test_network_returns_the_edges_without_out(
        self, tmp_path: Path, tiny_metacooler: Path, capsys, level
    ):
        """Without *out*, nothing is printed: the edges are returned, the
        rows the file gets, in its order."""
        edges = network(tiny_metacooler, level=level)
        assert capsys.readouterr().out == ""
        assert isinstance(edges, pd.DataFrame)
        assert list(edges.columns) == ["node1", "node2", "value"]
        out = tmp_path / "edges.tsv"
        assert network(tiny_metacooler, level=level, out=out) is None
        written = pd.read_csv(out, sep="\t", header=None, names=list(edges.columns))
        if level != "bin":
            written = written.astype({"node1": str, "node2": str})
        pd.testing.assert_frame_equal(
            edges.reset_index(drop=True), written, check_dtype=False
        )

    def test_network_returned_contig_edges_sum_the_pixels(self, tiny_metacooler: Path):
        """The contig table holds one row per pair of contigs, a contig's
        contacts with itself included, and sums every pixel."""
        from metacooler.api import MetaCooler

        edges = network(tiny_metacooler, level="contig")
        assert edges is not None
        mc = MetaCooler(tiny_metacooler)
        assert int(edges["value"].sum()) == int(mc.pixels()[:]["count"].sum())
        assert not edges.duplicated(["node1", "node2"]).any()
        assert set(edges["node1"]) | set(edges["node2"]) <= set(mc.contigs["name"])

    @pytest.mark.parametrize("balance", [None, "flat"])
    @pytest.mark.parametrize("level", ["bin", "contig", "genome"])
    def test_network_returns_no_edge_of_an_empty_map(
        self, tmp_path: Path, level, balance
    ):
        """A map without a pixel has no edge, in the columns and dtypes of a
        map with some, so what a caller builds on the edges takes no edge too:
        bin ids and the count dtype at bin level, names and int64 sums at the
        other two, float64 normalized."""
        from metacooler.io.create import from_pairs
        from metacooler.io.weights import store_weights

        bins = tmp_path / "bins.bed"
        bins.write_text("c1\t0\t1000\nc1\t1000\t2000\nc2\t0\t1000\n")
        header = "#columns: readID chrom1 pos1 chrom2 pos2\n"
        contacts = tmp_path / "contacts.pairs"
        contacts.write_text(header + "r1\tc1\t10\tc2\t20\nr2\tc1\t10\tc1\t1500\n")
        no_contact = tmp_path / "empty.pairs"
        no_contact.write_text(header)
        some, none = tmp_path / "some.metacool", tmp_path / "none.metacool"
        from_pairs(uri=some, bins=bins, pairs=contacts)
        from_pairs(uri=none, bins=bins, pairs=no_contact)
        for path in (some, none):
            store_weights(
                path, "flat", np.ones(3), method="test", depends_on=["pixels"]
            )

        edges = network(some, level=level, balance=balance)
        empty = network(none, level=level, balance=balance)
        assert edges is not None and len(edges) > 0
        assert empty is not None
        pd.testing.assert_frame_equal(empty, edges.iloc[:0], check_dtype=True)
        value = {"bin": np.int32, "contig": np.int64, "genome": np.int64}[level]
        assert empty["value"].dtype == (value if balance is None else np.float64)
        if level == "bin":
            assert (empty["node1"].dtype, empty["node2"].dtype) == (np.int64,) * 2

    @pytest.mark.parametrize("chunksize", [1, 7, 10**6])
    def test_network_returned_bin_edges_are_the_pixels(
        self, tiny_metacooler: Path, chunksize: int
    ):
        """At bin level, the returned edges are the pixels, in their order and
        dtypes, however many chunks they are read in."""
        from metacooler.api import MetaCooler

        edges = network(tiny_metacooler, level="bin", chunksize=chunksize)
        assert edges is not None
        pixels = MetaCooler(tiny_metacooler).pixels()[:]
        expected = pd.DataFrame(
            {
                "node1": pixels["bin1_id"],
                "node2": pixels["bin2_id"],
                "value": pixels["count"],
            }
        )
        pd.testing.assert_frame_equal(edges, expected, check_dtype=True)

    @pytest.mark.parametrize("chunksize", [1, 7, 10**6])
    def test_network_returned_bin_edges_leave_masked_bins_out(
        self, tmp_path: Path, tiny_metacooler: Path, chunksize: int
    ):
        """Normalized, the bin edges leave out the pixels of a masked bin: fewer
        rows than pixels come back, those a file gets, in its order."""
        from metacooler.api import MetaCooler
        from metacooler.io.weights import store_weights

        n_bins = len(MetaCooler(tiny_metacooler).bins())
        w = np.where(np.arange(n_bins) % 5 == 0, np.nan, 0.5)
        store_weights(tiny_metacooler, "half", w, method="test", depends_on=["pixels"])
        edges = network(
            tiny_metacooler, level="bin", balance="half", chunksize=chunksize
        )
        assert edges is not None
        pixels = MetaCooler(tiny_metacooler).pixels()[:]
        b1, b2 = pixels["bin1_id"].to_numpy(), pixels["bin2_id"].to_numpy()
        kept = np.isfinite(w[b1] * w[b2])
        assert 0 < kept.sum() < len(pixels)
        expected = pd.DataFrame(
            {
                "node1": b1[kept],
                "node2": b2[kept],
                "value": pixels["count"].to_numpy()[kept] * 0.25,
            }
        )
        pd.testing.assert_frame_equal(edges, expected, check_dtype=True)
        out = tmp_path / "edges.tsv"
        network(
            tiny_metacooler, level="bin", balance="half", chunksize=chunksize, out=out
        )
        written = pd.read_csv(out, sep="\t", header=None, names=list(edges.columns))
        pd.testing.assert_frame_equal(edges, written, check_dtype=True)

    @pytest.mark.parametrize("level", ["bin", "contig"])
    def test_network_writes_to_an_open_stream(
        self, tmp_path: Path, tiny_metacooler: Path, level
    ):
        """A stream gets what a file gets, header included, and stays open."""
        stream = io.StringIO()
        assert network(tiny_metacooler, level=level, out=stream, header=True) is None
        assert not stream.closed
        out = tmp_path / "edges.tsv"
        network(tiny_metacooler, level=level, out=out, header=True)
        assert stream.getvalue() == out.read_text()
        assert stream.getvalue().startswith("node1\tnode2\tvalue\n")

    def test_network_invalid_level(self, tmp_path: Path, tiny_metacooler: Path):
        with pytest.raises(ValueError, match="level must be"):
            network(uri=tiny_metacooler, level="invalid")  # type: ignore

    def test_network_contigs_node_names_match_contigs_table(
        self, tmp_path: Path, tiny_metacooler: Path
    ):
        from metacooler.api import MetaCooler

        mc = MetaCooler(tiny_metacooler)
        contig_names = set(mc.contigs["name"].values)
        out = tmp_path / "edges.tsv"
        network(tiny_metacooler, level="contig", out=out)
        for line in out.read_text().strip().split("\n"):
            parts = line.split("\t")
            assert parts[0] in contig_names, f"Unknown node: {parts[0]}"
            assert parts[1] in contig_names, f"Unknown node: {parts[1]}"

    def test_network_genomes_node_names_match_genomes_table(
        self, tmp_path: Path, tiny_metacooler: Path
    ):
        from metacooler.api import MetaCooler

        mc = MetaCooler(tiny_metacooler)
        genome_names = set(mc.genomes["name"].values)
        out = tmp_path / "edges.tsv"
        network(tiny_metacooler, level="genome", out=out)
        for line in out.read_text().strip().split("\n"):
            parts = line.split("\t")
            assert parts[0] in genome_names, f"Unknown node: {parts[0]}"
            assert parts[1] in genome_names, f"Unknown node: {parts[1]}"

    def test_network_upper_triangular_at_contig_level(
        self, tmp_path: Path, tiny_metacooler: Path
    ):
        """At contig level, node1 id-order <= node2 id-order (no duplicated pairs)."""
        from metacooler.api import MetaCooler

        mc = MetaCooler(tiny_metacooler)
        contig_names = list(mc.contigs["name"].values)
        name_to_idx = {n: i for i, n in enumerate(contig_names)}

        out = tmp_path / "edges.tsv"
        network(tiny_metacooler, level="contig", out=out)
        seen = set()
        for line in out.read_text().strip().split("\n"):
            parts = line.split("\t")
            n1, n2 = parts[0], parts[1]
            i1 = name_to_idx[n1]
            i2 = name_to_idx[n2]
            assert i1 <= i2, f"Not upper-triangular: ({n1}, {n2})"
            pair = (n1, n2)
            assert pair not in seen, f"Duplicate edge: {pair}"
            seen.add(pair)

    def test_network_upper_triangular_at_genome_level(
        self, tmp_path: Path, tiny_metacooler: Path
    ):
        """At genome level, node1 id-order <= node2 id-order (no duplicated pairs)."""
        from metacooler.api import MetaCooler

        mc = MetaCooler(tiny_metacooler)
        genome_names = list(mc.genomes["name"].values)
        name_to_idx = {n: i for i, n in enumerate(genome_names)}

        out = tmp_path / "edges.tsv"
        network(tiny_metacooler, level="genome", out=out)
        seen = set()
        for line in out.read_text().strip().split("\n"):
            parts = line.split("\t")
            n1, n2 = parts[0], parts[1]
            i1 = name_to_idx[n1]
            i2 = name_to_idx[n2]
            assert i1 <= i2, f"Not upper-triangular: ({n1}, {n2})"
            pair = (n1, n2)
            assert pair not in seen, f"Duplicate edge: {pair}"
            seen.add(pair)

    def test_network_total_weight_conserved_across_levels(
        self, tmp_path: Path, tiny_metacooler: Path
    ):
        """Sum of weights should be equal at bin, contig, and genome levels."""
        bin_out = tmp_path / "bin.tsv"
        contig_out = tmp_path / "contig.tsv"
        genome_out = tmp_path / "genome.tsv"
        network(tiny_metacooler, level="bin", out=bin_out)
        network(tiny_metacooler, level="contig", out=contig_out)
        network(tiny_metacooler, level="genome", out=genome_out)

        def total_weight(path: Path) -> int:
            return sum(
                int(ln.split("\t")[2])
                for ln in path.read_text().strip().split("\n")
                if ln
            )

        assert total_weight(bin_out) == total_weight(contig_out)
        assert total_weight(contig_out) == total_weight(genome_out)

    def test_network_bin_nodes_are_integers(
        self, tmp_path: Path, tiny_metacooler: Path
    ):
        """At bin level, node1 and node2 are integer bin IDs."""
        out = tmp_path / "bin.tsv"
        network(tiny_metacooler, level="bin", out=out)
        for line in out.read_text().strip().split("\n"):
            parts = line.split("\t")
            assert parts[0].isdigit(), f"Expected integer bin ID, got: {parts[0]}"
            assert parts[1].isdigit(), f"Expected integer bin ID, got: {parts[1]}"


class TestNetworkIds:
    """``ids=True``: each contig or genome as its row in ``/contigs`` or
    ``/genomes``, the rows of the names in their order, summed without a
    name."""

    @pytest.mark.parametrize("level", ["contig", "genome"])
    @pytest.mark.parametrize("chunksize", [100, 50_000_000])
    def test_ids_name_back_to_the_names(self, level, chunksize):
        """Named through ``/contigs`` or ``/genomes``, the ids are the names:
        same rows, same order, same values, on a map whose contigs and
        genomes are not in name order (folds included at 100 pixels a chunk)."""
        path = DATA / "assembly_1_rep1_1kb.metacool"
        mc = MetaCooler(path)
        table = mc.contigs if level == "contig" else mc.genomes
        assert table["name"].tolist() != sorted(table["name"])
        by_name = network(path, level=level, chunksize=chunksize)
        by_id = network(path, level=level, chunksize=chunksize, ids=True)
        assert by_name is not None and by_id is not None
        assert len(by_id) > len(table)  # pairs, not only self-contacts
        assert_ids_name(by_id, by_name, table["name"])

    @pytest.mark.parametrize("level", ["contig", "genome"])
    def test_ids_on_the_tiny_map(self, tiny_metacooler: Path, level):
        mc = MetaCooler(tiny_metacooler)
        table = mc.contigs if level == "contig" else mc.genomes
        by_id = network(tiny_metacooler, level=level, ids=True)
        by_name = network(tiny_metacooler, level=level)
        assert by_id is not None and by_name is not None
        assert_ids_name(by_id, by_name, table["name"])
        assert (by_id["node1"] <= by_id["node2"]).all()
        assert int(by_id["value"].sum()) == int(mc.pixels()["count"].sum())

    def test_ids_change_nothing_at_bin_level(self, tiny_metacooler: Path, tmp_path):
        """Bin-level nodes are bin ids already: the same frame, the same file."""
        by_id = network(tiny_metacooler, level="bin", ids=True)
        by_name = network(tiny_metacooler, level="bin")
        assert by_id is not None and by_name is not None
        pd.testing.assert_frame_equal(by_id, by_name)
        ids_out, names_out = tmp_path / "ids.tsv", tmp_path / "names.tsv"
        network(tiny_metacooler, level="bin", ids=True, out=ids_out, header=True)
        network(tiny_metacooler, level="bin", out=names_out, header=True)
        assert ids_out.read_bytes() == names_out.read_bytes()

    @pytest.mark.parametrize("level", ["contig", "genome"])
    def test_ids_written_to_a_path_or_a_stream(self, tmp_path: Path, level):
        """``out=`` gets the ids the call returns, header included, the
        stream left open."""
        path = DATA / "assembly_1_rep1_1kb.metacool"
        by_id = network(path, level=level, ids=True)
        assert by_id is not None
        out = tmp_path / "edges.tsv"
        assert network(path, level=level, ids=True, out=out, header=True) is None
        written = pd.read_csv(out, sep="\t")
        pd.testing.assert_frame_equal(written, by_id)
        stream = io.StringIO()
        assert network(path, level=level, ids=True, out=stream, header=True) is None
        assert not stream.closed
        assert stream.getvalue() == out.read_text()
        bare = tmp_path / "bare.tsv"
        network(path, level=level, ids=True, out=bare)
        assert bare.read_text() == out.read_text().split("\n", 1)[1]

    def test_ids_refuse_what_names_refuse(self, tiny_metacooler: Path):
        with pytest.raises(ValueError, match="level must be"):
            network(tiny_metacooler, level="node", ids=True)  # type: ignore
        with pytest.raises(ValueError, match="not found"):
            network(tiny_metacooler, weight="nonexistent", ids=True)

    def test_ids_read_no_name(self, tiny_metacooler: Path, monkeypatch):
        """Without names to give, network reads neither ``/contigs`` nor
        ``/genomes`` as a table, nor the bin table: a bin's contig comes from
        ``chrom_offset``, a contig's genome from ``/contigs/genome_id``."""
        levels = ("contig", "genome")
        expected = [network(tiny_metacooler, level=level, ids=True) for level in levels]

        def refuse(self, *args, **kwargs):
            raise AssertionError("network(ids=True) read a table it does not need")

        monkeypatch.setattr(MetaCooler, "contigs", property(refuse))
        monkeypatch.setattr(MetaCooler, "genomes", property(refuse))
        monkeypatch.setattr(MetaCooler, "bins", refuse)
        for level, edges in zip(levels, expected, strict=True):
            got = network(tiny_metacooler, level=level, ids=True)
            assert got is not None and edges is not None
            pd.testing.assert_frame_equal(got, edges)
        with pytest.raises(AssertionError, match="does not need"):
            network(tiny_metacooler, level="contig")

    def test_ids_of_an_empty_map(self, tmp_path: Path):
        """A map without a pixel has no edge, its node columns ``int64``."""
        from metacooler.io.create import from_pairs

        bins = tmp_path / "bins.bed"
        bins.write_text("c1\t0\t1000\n")
        pairs = tmp_path / "empty.pairs"
        pairs.write_text("#columns: readID chrom1 pos1 chrom2 pos2\n")
        empty = tmp_path / "empty.metacool"
        from_pairs(uri=empty, bins=bins, pairs=pairs)
        for level in ("contig", "genome"):
            edges = network(empty, level=level, ids=True)
            assert edges is not None and edges.empty
            assert edges.dtypes.to_dict() == {
                "node1": np.int64,
                "node2": np.int64,
                "value": np.int64,
            }
            out = tmp_path / f"{level}.tsv"
            network(empty, level=level, ids=True, out=out, header=True)
            assert out.read_text() == "node1\tnode2\tvalue\n"
        by_id = network(empty, level="bin", ids=True)
        by_name = network(empty, level="bin")
        assert by_id is not None and by_name is not None
        pd.testing.assert_frame_equal(by_id, by_name)


class TestNetworkSelection:
    """``genomes``/``contigs``/``filters``: the network of the selected
    contigs alone, as ``dump`` selects them, its nodes still the map's."""

    PATH = DATA / "assembly_1_rep1_1kb.metacool"

    @staticmethod
    def _within(edges: pd.DataFrame, nodes) -> pd.DataFrame:
        """The rows of *edges* both of whose nodes are in *nodes*."""
        keep = edges["node1"].isin(nodes) & edges["node2"].isin(nodes)
        return edges[keep].reset_index(drop=True)

    def test_the_pixels_a_selection_holds_bound_its_edges(self):
        from metacooler.io.network import _n_pixels

        mc = MetaCooler(self.PATH)
        n_bins = len(mc.bins())
        assert _n_pixels(mc, np.zeros((0, 2), dtype=np.int64)) == 0
        assert _n_pixels(mc, np.array([[0, n_bins]])) == _n_pixels(mc, None)

    @pytest.mark.parametrize("chunksize", [100, 50_000_000])
    def test_bin_edges_are_the_pixels_between_selected_bins(self, chunksize: int):
        mc = MetaCooler(self.PATH)
        edges = network(
            self.PATH,
            level="bin",
            chunksize=chunksize,
            filters=["contigs.length >= 20kb"],
        )
        every = network(self.PATH, level="bin")
        assert edges is not None and every is not None
        bins = mc.bins()
        long = mc.contigs["name"][mc.contigs["length"] >= 20_000]
        selected_bins = np.flatnonzero(bins["chrom"].isin(long).to_numpy())
        expected = self._within(every, selected_bins)
        assert 0 < len(edges) < len(every)
        pd.testing.assert_frame_equal(edges, expected)

    def test_bin_edges_written_are_those_returned(self, tmp_path: Path):
        out = tmp_path / "bins.tsv"
        chosen = ["MAG_02", "MAG_05"]
        network(self.PATH, level="bin", out=out, chunksize=100, genomes=chosen)
        returned = network(self.PATH, level="bin", genomes=chosen)
        assert returned is not None
        written = pd.read_csv(out, sep="\t", header=None, names=returned.columns)
        pd.testing.assert_frame_equal(written, returned, check_dtype=False)

    @pytest.mark.parametrize("ids", [False, True])
    def test_contig_edges_join_two_selected_contigs(self, ids: bool):
        mc = MetaCooler(self.PATH)
        contigs = mc.contigs
        kept = contigs["coverage"] > 50
        nodes = (contigs.index if ids else contigs["name"])[kept]
        edges = network(
            self.PATH, level="contig", ids=ids, filters=["contigs.coverage > 50"]
        )
        every = network(self.PATH, level="contig", ids=ids)
        assert edges is not None and every is not None
        assert 0 < len(edges) < len(every)
        pd.testing.assert_frame_equal(edges, self._within(every, nodes))

    def test_a_genome_filter_keeps_whole_genomes(self):
        mc = MetaCooler(self.PATH)
        complete = mc.genomes["name"][mc.genomes["completeness"] > 0.9]
        edges = network(
            self.PATH, level="genome", filters=["genomes.completeness > 0.9"]
        )
        every = network(self.PATH, level="genome")
        assert edges is not None and every is not None
        assert set(edges["node1"]) | set(edges["node2"]) <= set(complete)
        pd.testing.assert_frame_equal(edges, self._within(every, complete))

    def test_a_genome_stands_for_its_selected_contigs(self):
        """With a ``contigs.*`` filter, a genome's edges sum the contacts of
        its selected contigs only: the contig edges, summed by genome."""
        mc = MetaCooler(self.PATH)
        filters = ["contigs.length >= 20kb"]
        edges = network(self.PATH, level="genome", ids=True, filters=filters)
        by_contig = network(self.PATH, level="contig", ids=True, filters=filters)
        assert edges is not None and by_contig is not None
        genome = mc.contigs["genome_id"].to_numpy()
        g1 = genome[by_contig["node1"].to_numpy()]
        g2 = genome[by_contig["node2"].to_numpy()]
        expected = (
            pd.DataFrame(
                {
                    "node1": np.minimum(g1, g2),
                    "node2": np.maximum(g1, g2),
                    "value": by_contig["value"].to_numpy(),
                }
            )
            .groupby(["node1", "node2"], as_index=False)["value"]
            .sum()
        )
        pd.testing.assert_frame_equal(edges, expected, check_dtype=False)
        every = network(self.PATH, level="genome", ids=True)
        assert every is not None
        assert edges["value"].sum() < every["value"].sum()

    def test_names_choose_and_filters_narrow(self):
        mc = MetaCooler(self.PATH)
        edges = network(
            self.PATH,
            level="contig",
            genomes=["MAG_02"],
            contigs=["contig_1_010"],
            filters=["contigs.length >= 12kb"],
        )
        every = network(self.PATH, level="contig")
        assert edges is not None and every is not None
        contigs = mc.contigs
        genome = mc.genomes["name"].to_numpy()[contigs["genome_id"].to_numpy()]
        chosen = (genome == "MAG_02") | (contigs["name"] == "contig_1_010")
        nodes = contigs["name"][chosen & (contigs["length"] >= 12_000)]
        assert "contig_1_010" in set(nodes)
        pd.testing.assert_frame_equal(edges, self._within(every, nodes))

    def test_balanced_with_the_whole_maps_weights(self, tmp_path: Path):
        """The weights are the whole map's: the selection only leaves edges
        out, it does not normalize the rest again."""
        from metacooler.io.weights import store_weights

        path = tmp_path / "map.metacool"
        path.write_bytes(self.PATH.read_bytes())
        mc = MetaCooler(path)
        weights = np.linspace(0.5, 2.0, len(mc.bins()))
        weights[::7] = np.nan
        store_weights(path, "w", weights, method="test", depends_on=["pixels"])
        mc = MetaCooler(path)
        chosen = ["MAG_01", "MAG_03"]
        genome = mc.genomes["name"].to_numpy()[mc.contigs["genome_id"].to_numpy()]
        contigs = mc.contigs["name"][np.isin(genome, chosen)]
        nodes: dict[Literal["bin", "contig", "genome"], Any] = {
            "bin": np.flatnonzero(mc.bins()["chrom"].isin(contigs).to_numpy()),
            "contig": contigs,
            "genome": chosen,
        }
        for level, kept in nodes.items():
            edges = network(path, level=level, balance="w", genomes=chosen)
            every = network(path, level=level, balance="w")
            assert edges is not None and every is not None
            expected = self._within(every, kept)
            assert len(edges) == len(expected) > 0
            pd.testing.assert_frame_equal(edges, expected)

    def test_a_selection_without_a_contact_has_no_edge(self, tmp_path: Path):
        """Selected contigs that touch nothing selected give no edge, in the
        dtypes of the edges of the whole map."""
        from metacooler.io.create import from_pairs

        bins = tmp_path / "bins.bed"
        bins.write_text("c1\t0\t1000\nc1\t1000\t2000\nc2\t0\t1000\nc3\t0\t500\n")
        pairs = tmp_path / "contacts.pairs"
        pairs.write_text(
            "#columns: readID chrom1 pos1 chrom2 pos2\n"
            "r1\tc1\t10\tc2\t20\nr2\tc1\t10\tc1\t1500\n"
        )
        path = tmp_path / "map.metacool"
        from_pairs(uri=path, bins=bins, pairs=pairs)
        for level in ("bin", "contig", "genome"):
            every = network(path, level=level)
            alone = network(path, level=level, contigs=["c3"])
            assert every is not None and alone is not None
            pd.testing.assert_frame_equal(alone, every.iloc[:0])

    def test_a_selection_reads_only_its_rows(self, monkeypatch):
        """The pixels of the selection are read by row block, never the whole
        table."""
        read: list[list[int]] = []
        original = MetaCooler._iter_pixel_rows

        def spy(self, row_ranges, keep=None, chunksize=50_000_000):
            read.extend(np.asarray(row_ranges).tolist())
            return original(self, row_ranges, keep, chunksize)

        monkeypatch.setattr(MetaCooler, "_iter_pixel_rows", spy)
        network(self.PATH, level="contig", genomes=["MAG_04"])
        mc = MetaCooler(self.PATH)
        assert read == mc.genome_bin_ranges("MAG_04").tolist()

    @pytest.mark.parametrize(
        ("selection", "error", "message"),
        [
            ({"genomes": ["MAG_99"]}, KeyError, r"MAG_99"),
            ({"contigs": ["nope"]}, KeyError, r"nope"),
            (
                {"filters": ["genomes.length > 1Gb"]},
                ValueError,
                r"Nothing passed --filter",
            ),
            ({"filters": ["contigs.lenght > 1kb"]}, ValueError, r"length"),
            ({"filters": ["clusters.length > 1kb"]}, ValueError, r"clusters"),
        ],
    )
    def test_a_selection_that_selects_nothing_is_refused(
        self, selection, error, message
    ):
        with pytest.raises(error, match=message):
            network(self.PATH, level="contig", **selection)
