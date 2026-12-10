"""Edge-case tests for metacooler.io.create."""

from __future__ import annotations

import bz2
import functools
import gzip
from pathlib import Path

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest

from metacooler.api import MetaCooler
from metacooler.io.create import (
    _bin_decoded,
    _build_bins,
    _build_contig_order,
    _build_contigs_table,
    _build_genomes_table,
    _drop_nonpositive_contigs,
    _folded_bin_keys,
    _one_bin_per_contig,
    _parse_pairs_header,
    _read_contig_lengths,
    _stream_pairs,
    _tile_bins,
    _total_time_str,
    _validate_bin_coords,
    from_cool,
    from_pairs,
)
from metacooler.io.genomes import parse_genomes_table


class TestBuildContigOrder:
    def test_fasta_order(self):
        lengths = {"c": 100, "a": 200, "b": 150}
        cg_map = {"a": "MAG_1", "b": "MAG_1", "c": "MAG_2"}
        order = _build_contig_order(lengths, cg_map, ordering="fasta")
        assert order == ["c", "a", "b"]

    def test_alpha_order(self):
        lengths = {"c": 100, "a": 200, "b": 150}
        cg_map = {"a": "MAG_1", "b": "MAG_1", "c": "MAG_2"}
        order = _build_contig_order(lengths, cg_map, ordering="alpha")
        assert order == ["a", "b", "c"]

    def test_unknown_ordering_raises(self):
        with pytest.raises(ValueError, match="Unknown ordering"):
            _build_contig_order({"a": 100}, {"a": "MAG_1"}, ordering="bogus")  # ty:ignore[invalid-argument-type]


class TestBuildGenomesTable:
    def test_unbinned_absent_when_all_contigs_assigned(self):
        """No phantom __unbinned__ row when every contig has an explicit genome."""
        contigs = ["a", "b"]
        lengths = {"a": 100, "b": 200}
        cg_map = {"a": "MAG_1", "b": "MAG_1"}
        df = _build_genomes_table(contigs, lengths, cg_map)
        assert "__unbinned__" not in df["name"].values
        assert list(df.columns[:3]) == ["name", "length", "n_contigs"]

    def test_unbinned_present_when_contig_unassigned(self):
        """__unbinned__ row is injected when at least one contig has no assignment."""
        contigs = ["a", "b", "c"]
        lengths = {"a": 100, "b": 200, "c": 50}
        cg_map = {"a": "MAG_1", "b": "MAG_1"}  # "c" is unassigned
        df = _build_genomes_table(contigs, lengths, cg_map)
        assert "__unbinned__" in df["name"].values

    def test_extra_columns_from_genomes_file(self):
        contigs = ["a", "b", "c"]
        lengths = {"a": 100, "b": 200, "c": 50}
        cg_map = {"a": "MAG_1", "b": "MAG_1", "c": "MAG_2"}
        extra = pd.DataFrame(
            {
                "genome_id": ["MAG_1", "MAG_2"],
                "col_1": ["high", "medium"],
            }
        )
        df = _build_genomes_table(contigs, lengths, cg_map, extra_genomes_df=extra)
        assert "col_1" in df.columns
        mag1_row = df[df["name"] == "MAG_1"].iloc[0]
        assert mag1_row["col_1"] == "high"

    def test_extra_columns_no_match(self):
        contigs = ["a"]
        lengths = {"a": 100}
        cg_map = {"a": "MAG_1"}
        extra = pd.DataFrame(
            {
                "genome_id": ["MAG_X"],
                "col_1": ["value"],
            }
        )
        df = _build_genomes_table(contigs, lengths, cg_map, extra_genomes_df=extra)
        # MAG_1 has no match → col_1 is NaN
        assert "col_1" in df.columns

    def test_extra_columns_numeric_conversion(self):
        """Test that numeric string columns are converted to float."""
        contigs = ["a", "b"]
        lengths = {"a": 100, "b": 200}
        cg_map = {"a": "MAG_1", "b": "MAG_1"}
        extra = pd.DataFrame(
            {
                "genome_id": ["MAG_1"],
                "completeness": ["95.5"],
            }
        )
        df = _build_genomes_table(contigs, lengths, cg_map, extra_genomes_df=extra)
        assert "completeness" in df.columns
        mag1_row = df[df["name"] == "MAG_1"].iloc[0]
        assert mag1_row["completeness"] == pytest.approx(95.5)


class TestParseGenomesTable:
    def test_single_column(self, tmp_path):
        path = tmp_path / "genomes.tsv"
        path.write_text("genome_name\nMAG_1\nMAG_2\n")
        df = parse_genomes_table(path)
        assert list(df.columns) == ["genome_id"]
        assert df["genome_id"].tolist() == ["MAG_1", "MAG_2"]

    def test_multiple_columns(self, tmp_path):
        path = tmp_path / "genomes.tsv"
        path.write_text(
            "genome_name\tquality\tphylum\nMAG_1\thigh\tBacteroidetes\nMAG_2\tmedium\tFirmicutes\n"
        )
        df = parse_genomes_table(path)
        assert list(df.columns) == ["genome_id", "quality", "phylum"]
        assert df["genome_id"].tolist() == ["MAG_1", "MAG_2"]
        assert df["phylum"].tolist() == ["Bacteroidetes", "Firmicutes"]

    def test_wrong_first_column(self, tmp_path):
        path = tmp_path / "genomes.tsv"
        path.write_text("genome_id\nMAG_1\n")
        with pytest.raises(ValueError, match="genome_name"):
            parse_genomes_table(path)

    def test_file_not_found(self):
        with pytest.raises(FileNotFoundError):
            parse_genomes_table("/nonexistent.tsv")

    def test_genomes_table_in_create(
        self, tmp_path, tiny_fasta, tiny_bins_bed, tiny_pairs, tiny_contigs_table
    ):
        genomes_path = tmp_path / "genomes.tsv"
        genomes_path.write_text(
            "genome_name\tquality\nMAG_1\thigh_quality\nMAG_2\tmedium_quality\n"
        )
        out = tmp_path / "out.metacool"
        from_pairs(
            uri=out,
            bins=tiny_bins_bed,
            pairs=tiny_pairs,
            contig_genome_map=tiny_contigs_table,
            contig_table_format="contigs",
            fasta=tiny_fasta,
            genomes_table=genomes_path,
            assembly_name="test",
            chunksize=1000,
        )
        assert out.exists()
        from metacooler.api import MetaCooler

        mc = MetaCooler(out)
        genomes_df = mc.genomes
        assert "quality" in genomes_df.columns
        assert "high_quality" in genomes_df["quality"].values


class TestReadContigLengths:
    def test_from_bins(self):
        import pandas as pd

        bins = pd.DataFrame(
            {"chrom": ["a", "a", "b"], "start": [0, 50, 0], "end": [50, 100, 80]}
        )
        lengths = _read_contig_lengths(bins=bins)
        assert lengths == {"a": 100, "b": 80}

    def test_no_source_raises(self):
        with pytest.raises(ValueError, match="Contig lengths required"):
            _read_contig_lengths()

    def test_from_gzip_fasta(self, tmp_path):
        """Test _read_contig_lengths with a gzipped FASTA."""
        fa_path = tmp_path / "test.fa.gz"
        with gzip.open(fa_path, "wt") as fh:
            fh.write(">contig_a\n" + "A" * 1000 + "\n")
            fh.write(">contig_b\n" + "T" * 500 + "\n")
        lengths = _read_contig_lengths(fasta=fa_path)
        assert lengths == {"contig_a": 1000, "contig_b": 500}

    # The assembly is read as the map's sequences read it, not through pyfaidx:
    # the same records, lengths and refusals as `sequences add`, whatever the
    # file's name, and no index written beside it.

    @pytest.mark.parametrize(
        ("text", "lengths"),
        [
            (">a\nACGT \nAC  \n>b\nAC\tGT\n", {"a": 6, "b": 4}),
            (">a\r\nACGT\r\nAC\r\n>b desc\r\nGG", {"a": 6, "b": 2}),
            (">a\nACGTACGT\nAC\nACGTAC\n\n>b\n\nGG\n", {"a": 16, "b": 2}),
            ("\n\n> a  first\nAC\n>b\n>c\nG\n", {"a": 2, "b": 0, "c": 1}),
        ],
        ids=["spaces", "crlf", "widths-and-blank-lines", "spaced-header-and-empty"],
    )
    def test_from_fasta_counts_the_bases(self, tmp_path, text, lengths):
        """A contig's length is its number of bases, whitespace left out: a
        trailing space is no base (pyfaidx counted it, so that the map's
        length was not the number of bases its sequences hold)."""
        fa_path = tmp_path / "assembly.fa"
        fa_path.write_text(text)
        assert _read_contig_lengths(fasta=fa_path) == lengths
        assert list(_read_contig_lengths(fasta=fa_path)) == list(lengths)
        assert sorted(p.name for p in tmp_path.iterdir()) == ["assembly.fa"]

    @pytest.mark.parametrize(
        ("name", "packed"),
        [("assembly.fa", True), ("assembly.fa.gz", False)],
        ids=["gzip-named-fa", "plain-named-gz"],
    )
    def test_from_fasta_whatever_its_name(self, tmp_path, name, packed):
        text = b">contig_a\nACGT\n>contig_b\nGG\n"
        fa_path = tmp_path / name
        fa_path.write_bytes(gzip.compress(text) if packed else text)
        assert _read_contig_lengths(fasta=fa_path) == {"contig_a": 4, "contig_b": 2}

    @pytest.mark.parametrize(
        ("data", "message"),
        [
            (b"ACGT\n>a\nAC\n", "is not a FASTA file"),
            (b">a\nAC\n>b\nGG\n>a\nTT\n", "given to several records .*: a"),
            (b">a\nAC\n>\nGG\n> \nTT\n", "2 record\\(s\\) .* have no name"),
            (b">caf\xe9\nAC\n", "names a record with bytes that are not text"),
        ],
        ids=["not-fasta", "twice", "unnamed", "not-text"],
    )
    def test_from_fasta_refusals(self, tmp_path, data, message):
        fa_path = tmp_path / "assembly.fa"
        fa_path.write_bytes(data)
        with pytest.raises(ValueError, match=message):
            _read_contig_lengths(fasta=fa_path)

    def test_a_long_contig_is_counted_a_slice_at_a_time(self, tmp_path, monkeypatch):
        from metacooler.io import assembly as assembly_module

        monkeypatch.setattr(assembly_module, "_COPY_BUFFER", 7)
        fa_path = tmp_path / "assembly.fa"
        fa_path.write_text(">a\n" + "ACGTACGTA\n" * 11 + ">b\nAC GT\n")
        assert _read_contig_lengths(fasta=fa_path) == {"a": 99, "b": 4}


class TestParsePairsHeader:
    def test_parse_chromsizes(self, tmp_path):
        path = tmp_path / "pairs.pairs"
        path.write_text(
            "#chromsize: chr1 1000\n#chromsize: chr2 500\nread_0\tchr1\t1\tchr2\t1\n"
        )
        result = _parse_pairs_header(path)
        assert result == {"chr1": 1000, "chr2": 500}

    def test_parse_empty(self, tmp_path):
        path = tmp_path / "pairs.pairs"
        path.write_text("read_0\tchr1\t1\tchr2\t1\n")
        result = _parse_pairs_header(path)
        assert result is None

    def test_parse_gzipped(self, tmp_path):
        path = tmp_path / "pairs.pairs.gz"
        with gzip.open(path, "wt") as f:
            f.write("#chromsize: chr1 1000\nread_0\tchr1\t1\tchr1\t1\n")
        result = _parse_pairs_header(path)
        assert result == {"chr1": 1000}


class TestStreamPairs:
    def test_stream_plain(self, tmp_path):
        path = tmp_path / "pairs.pairs"
        path.write_text("#c\nread_0\tchr1\t10\tchr2\t20\t+\t+\n")
        chunks = list(_stream_pairs(path, chunksize=1))
        assert len(chunks) == 1
        assert chunks[0]["chrom1"].iloc[0] == "chr1"
        assert chunks[0]["pos1"].iloc[0] == 10

    def test_stream_gzipped(self, tmp_path):
        path = tmp_path / "pairs.pairs.gz"
        with gzip.open(path, "wt") as f:
            f.write("#c\nread_0\tchr1\t10\tchr2\t20\t+\t+\n")
        chunks = list(_stream_pairs(path, chunksize=1))
        assert len(chunks) == 1
        assert chunks[0]["chrom1"].iloc[0] == "chr1"

    def test_stream_bz2(self, tmp_path):
        """Test _stream_pairs with a bz2-compressed pairs file."""
        path = tmp_path / "pairs.pairs.bz2"
        with bz2.open(path, "wt") as fh:
            fh.write("#c\nread_0\tchr1\t10\tchr2\t20\t+\t+\n")
        chunks = list(_stream_pairs(path, chunksize=1))
        assert len(chunks) == 1
        assert chunks[0]["chrom1"].iloc[0] == "chr1"


class TestTileBins:
    def test_tile(self):
        order = ["a", "b"]
        lengths = {"a": 250, "b": 100}
        name_to_id = {"a": 0, "b": 1}
        df = _tile_bins(order, lengths, name_to_id, binsize=100)
        assert len(df) == 4  # a: 3 bins, b: 1 bin
        assert df["chrom"].tolist() == [0, 0, 0, 1]
        assert df["end"].tolist() == [100, 200, 250, 100]


def _tile(specs: dict[int, int], binsize: int) -> pd.DataFrame:
    """Tile ``{contig_id: length}`` into a bins table, last bin of each clamped."""
    rows = [
        (cid, start, min(start + binsize, length))
        for cid, length in specs.items()
        for start in range(0, length, binsize)
    ]
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def _bins_case(case: str) -> pd.DataFrame:
    match case:
        case "uniform, short last bins":
            return _tile({0: 250, 1: 300}, 100)
        case "uniform, exact multiples":
            return _tile({0: 300, 1: 200}, 100)
        case "every contig a single bin":
            return _tile({0: 80, 1: 90}, 100)
        case "single contig":
            return _tile({0: 250}, 100)
        case "two different widths":
            return pd.DataFrame(
                {
                    "chrom": [0, 0, 1, 1],
                    "start": [0, 100, 0, 50],
                    "end": [100, 150, 50, 90],
                }
            )
        case "zero-width bins":
            return pd.DataFrame(
                {"chrom": [0, 0, 0], "start": [0, 0, 0], "end": [0, 0, 0]}
            )
        case "empty":
            return pd.DataFrame({"chrom": [], "start": [], "end": []}, dtype="int64")
    raise AssertionError(f"unknown case {case!r}")


class TestInferBinsize:
    """infer_binsize must agree with cooler.util.get_binsize, case for case.

    metacooler substitutes its answer for cooler's during ``create``
    (see ``cooler_writer_shims``), and on the ``--bins`` path that value is what
    lands in the file's ``bin-size`` / ``bin-type`` attributes unedited.
    """

    @pytest.mark.parametrize(
        "case",
        [
            "uniform, short last bins",
            "uniform, exact multiples",
            "every contig a single bin",
            "single contig",
            "two different widths",
            "zero-width bins",
            "empty",
        ],
    )
    def test_matches_cooler(self, case):
        from cooler.util import get_binsize

        from metacooler.io._utils import infer_binsize

        frame = _bins_case(case)
        expected = get_binsize(frame)
        got = infer_binsize(frame)
        assert got == expected, f"{case}: {got!r} != cooler's {expected!r}"


class TestCoolerWriterShims:
    def test_installed_cooler_is_recognised(self):
        """A cooler that moved its writer must fail here, not degrade silently.

        cooler 0.11 moved ``write_bins`` out of ``create/_create.py``; the shims
        kept looking there, found nothing, and the quadratic enum build came back
        with nothing but a debug log line to show for it.
        """
        from metacooler.io._utils import cooler_writer_module

        module = cooler_writer_module()
        assert module is not None, f"cooler {cooler.__version__} not recognised"

    def test_shims_reach_coolers_writer(self, tmp_path, monkeypatch):
        """Through write_cooler, cooler's own writer sees chrom_as_enum=False."""
        from metacooler.io._utils import cooler_writer_module, write_cooler

        module = cooler_writer_module()
        assert module is not None
        real_write_bins = module.write_bins
        seen: list[bool] = []

        def spy_write_bins(*args, chrom_as_enum=True, **kwargs):
            seen.append(chrom_as_enum)
            return real_write_bins(*args, chrom_as_enum=chrom_as_enum, **kwargs)

        def forbidden_get_binsize(bins):
            raise AssertionError("cooler's per-contig get_binsize was called")

        monkeypatch.setattr(module, "write_bins", spy_write_bins)
        monkeypatch.setattr(module, "get_binsize", forbidden_get_binsize)
        bins = pd.DataFrame(
            {"chrom": ["a", "a", "b"], "start": [0, 10, 0], "end": [10, 20, 5]}
        )
        pixels = pd.DataFrame({"bin1_id": [0, 1], "bin2_id": [1, 2], "count": [3, 4]})
        write_cooler(tmp_path / "x.cool", bins, pixels)
        assert seen == [False]
        assert cooler.Cooler(str(tmp_path / "x.cool")).binsize == 10

    def test_restores_cooler_globals(self):
        from metacooler.io._utils import cooler_writer_module, cooler_writer_shims

        module = cooler_writer_module()
        assert module is not None
        before = (module.write_bins, module.get_binsize)
        with cooler_writer_shims(1000):
            assert module.write_bins is not before[0]
            assert module.get_binsize(None) == 1000
        assert (module.write_bins, module.get_binsize) == before

    def test_restores_after_exception(self):
        from metacooler.io._utils import cooler_writer_module, cooler_writer_shims

        module = cooler_writer_module()
        assert module is not None
        before = (module.write_bins, module.get_binsize)
        with pytest.raises(RuntimeError), cooler_writer_shims(None):
            raise RuntimeError("boom")
        assert (module.write_bins, module.get_binsize) == before

    def test_unrecognised_cooler_warns_once(self, monkeypatch, caplog):
        import metacooler.io._utils as utils

        monkeypatch.setattr(utils, "cooler_writer_module", lambda: None)
        monkeypatch.setattr(utils, "_warned_no_writer_module", False)
        with caplog.at_level("WARNING", logger="metacooler"):
            for _ in range(2):
                with utils.cooler_writer_shims(10):
                    pass
        assert sum("quadratically" in r.getMessage() for r in caplog.records) == 1

    def test_bins_chrom_is_plain_int32(self, tiny_metacooler):
        """The suppressed enum is the one _finalize_metacool_file strips anyway."""
        with h5py.File(tiny_metacooler, "r") as f:
            dset = f["bins"]["chrom"]
            assert dset.dtype == "int32"
            assert h5py.check_enum_dtype(dset.dtype) is None


class TestUnorderedWrites:
    """cooler's unordered writer is only correct when every chunk is sorted.

    Before cooler 0.12 it indexes each chunk as if it were, so a merge that takes
    more than one ``mergebuf`` epoch interleaves them: out-of-order and duplicate
    pixels, which ``validate()`` rejected only once the whole run was over.
    """

    @staticmethod
    def _unsorted_chunks(n_bins: int) -> list[pd.DataFrame]:
        """Upper-triangle pixels, aggregated with ``sort=False`` as ``create`` does."""
        rng = np.random.default_rng(0)
        chunks = []
        for _ in range(4):
            bin1, bin2 = np.sort(rng.integers(0, n_bins, (2, 300)), axis=0)
            frame = pd.DataFrame({"bin1_id": bin1, "bin2_id": bin2, "count": 1})
            grouped = frame.groupby(["bin1_id", "bin2_id"], sort=False, as_index=False)
            chunks.append(grouped["count"].sum())
        return chunks

    def test_sorts_only_the_chunks_that_need_it(self):
        from metacooler.io._utils import _sorted_pixel_chunks

        done = pd.DataFrame(
            {"bin1_id": [0, 0, 2], "bin2_id": [1, 3, 2], "count": [1, 2, 3]}
        )
        todo = done.iloc[::-1]
        first, second = _sorted_pixel_chunks([done, todo], n_bins=4)
        assert first is done
        assert second.to_numpy().tolist() == done.to_numpy().tolist()

    def test_multi_epoch_merge_of_unsorted_chunks(self, tmp_path):
        from metacooler.io._utils import write_cooler

        n_bins = 40
        chunks = self._unsorted_chunks(n_bins)
        assert not all(c["bin1_id"].is_monotonic_increasing for c in chunks)
        expected = (
            pd.concat(chunks)
            .groupby(["bin1_id", "bin2_id"], as_index=False)["count"]
            .sum()
        )
        bins = pd.DataFrame(
            {
                "chrom": ["a"] * n_bins,
                "start": np.arange(n_bins) * 10,
                "end": np.arange(1, n_bins + 1) * 10,
            }
        )
        out = tmp_path / "x.cool"
        # ~1,000 records through a 50-record buffer: some twenty merge epochs.
        write_cooler(out, bins, iter(chunks), ordered=False, mergebuf=50)

        got = pd.DataFrame(cooler.Cooler(str(out)).pixels()[:])
        pd.testing.assert_frame_equal(got, expected, check_dtype=False)
        with h5py.File(out, "r") as f:
            offsets = f["indexes/bin1_offset"][:]
        starts = np.searchsorted(got["bin1_id"].to_numpy(), np.arange(n_bins + 1))
        assert offsets.tolist() == starts.tolist()

    def test_create_pairs_external_sort(
        self, tmp_path, tiny_bins_bed, tiny_pairs, tiny_contigs_table, monkeypatch
    ):
        """``create pairs --sort-strategy external`` gives the in-memory result."""

        def create(name: str, sort_in_memory: bool):
            out = tmp_path / f"{name}.metacool"
            from_pairs(
                uri=out,
                bins=tiny_bins_bed,
                pairs=tiny_pairs,
                contig_genome_map=tiny_contigs_table,
                chunksize=20,
                sort_in_memory=sort_in_memory,
            )
            return pd.DataFrame(cooler.Cooler(str(out)).pixels()[:])

        memory = create("memory", sort_in_memory=True)
        # Ten chunks of 20 pairs, merged through a 10-record buffer.
        monkeypatch.setattr(
            cooler,
            "create_cooler",
            functools.partial(cooler.create_cooler, mergebuf=10),
        )
        external = create("external", sort_in_memory=False)
        pd.testing.assert_frame_equal(external, memory, check_dtype=False)


class TestBuildContigsTableExtra:
    """Tests for _build_contigs_table with extra columns."""

    def test_extra_columns_numeric_conversion(self, tmp_path):
        """Numeric columns of a contigs table are typed as it is read.

        Over every row of the table, before any is matched -- so the builder
        stores them as they come (see ``TestOneTableOneType``).
        """
        from metacooler.io.create import _parse_contig_map

        genomes_df = pd.DataFrame(
            {"name": ["MAG_1", "__unbinned__"], "length": [300, 0], "n_contigs": [2, 0]}
        )
        table = tmp_path / "c.tsv"
        table.write_text(
            "contig_name\tgenome_name\tgc_content\na\tMAG_1\t0.52\nb\tMAG_1\t0.48\n"
        )
        _, contig_df = _parse_contig_map(table, "contigs")
        assert contig_df is not None
        df = _build_contigs_table(
            contig_order=["a", "b"],
            contig_lengths={"a": 200, "b": 100},
            contig_genome_map={"a": "MAG_1", "b": "MAG_1"},
            genomes=genomes_df,
            contig_df=contig_df,
        )
        assert "gc_content" in df.columns
        # Numeric string "0.52" should be converted to float
        assert df.loc[df["name"] == "a", "gc_content"].iloc[0] == pytest.approx(0.52)

    def test_extra_columns_non_numeric_string(self):
        """Test that non-numeric extra columns remain as strings."""
        genomes_df = pd.DataFrame(
            {"name": ["MAG_1", "__unbinned__"], "length": [300, 0], "n_contigs": [2, 0]}
        )
        contig_df = pd.DataFrame(
            {
                "contig_name": ["a"],
                "genome_id": ["MAG_1"],
                "taxonomy": ["Bacteria"],
            }
        )
        df = _build_contigs_table(
            contig_order=["a"],
            contig_lengths={"a": 200},
            contig_genome_map={"a": "MAG_1"},
            genomes=genomes_df,
            contig_df=contig_df,
        )
        assert "taxonomy" in df.columns
        assert df.loc[df["name"] == "a", "taxonomy"].iloc[0] == "Bacteria"


class TestFromPairsValidation:
    """Tests for argument validation and error paths in from_pairs."""

    def test_invalid_contig_genome_map_type(self, tmp_path, tiny_bins_bed, tiny_pairs):
        with pytest.raises(TypeError, match="contig_genome_map must be"):
            from_pairs(
                uri=tmp_path / "out.metacool",
                bins=tiny_bins_bed,
                pairs=tiny_pairs,
                contig_genome_map=42,  # type: ignore
            )

    def test_contig_genome_map_as_dict(self, tmp_path, tiny_bins_bed, tiny_pairs):
        """from_pairs accepts a dict for contig_genome_map."""
        cg_map = {
            "contig_A": "MAG_1",
            "contig_B": "MAG_1",
            "contig_C": "MAG_2",
        }
        out = tmp_path / "out.metacool"
        from_pairs(
            uri=out,
            bins=tiny_bins_bed,
            pairs=tiny_pairs,
            contig_genome_map=cg_map,
        )
        assert out.exists()

    def test_bins_as_dataframe(self, tmp_path, tiny_pairs, tiny_contigs_table):
        """Test that bins can be passed as a pre-built DataFrame."""
        bins_df = pd.DataFrame(
            {
                "chrom": ["contig_A", "contig_A", "contig_B", "contig_C", "contig_D"],
                "start": [0, 500, 0, 0, 0],
                "end": [500, 1000, 600, 400, 200],
            }
        )
        out = tmp_path / "out.metacool"
        from_pairs(
            uri=out,
            bins=bins_df,
            pairs=tiny_pairs,
            contig_genome_map=tiny_contigs_table,
        )
        assert out.exists()

    def test_invalid_bins_type(self, tmp_path, tiny_pairs, tiny_contigs_table):
        with pytest.raises(TypeError, match="bins must be"):
            from_pairs(
                uri=tmp_path / "out.metacool",
                bins=42,  # type: ignore
                pairs=tiny_pairs,
                contig_genome_map=tiny_contigs_table,
            )

    def test_contigs_extra_columns_via_from_pairs(
        self, tmp_path, tiny_bins_bed, tiny_pairs
    ):
        """Contigs table with extra numeric columns should be stored correctly."""
        ctg_table = tmp_path / "ctg_extras.tsv"
        ctg_table.write_text(
            "contig_name\tgenome_name\tgc_content\n"
            "contig_A\tMAG_1\t0.52\n"
            "contig_B\tMAG_1\t0.48\n"
            "contig_C\tMAG_2\t0.55\n"
        )
        out = tmp_path / "out.metacool"
        from_pairs(
            uri=out,
            bins=tiny_bins_bed,
            pairs=tiny_pairs,
            contig_genome_map=ctg_table,
        )
        assert out.exists()
        with h5py.File(out, "r") as f:
            assert "gc_content" in f["contigs"]


def _datasets(path: Path) -> dict[str, np.ndarray]:
    """Every dataset of a file, by name."""
    out: dict[str, np.ndarray] = {}
    with h5py.File(path, "r") as f:

        def visit(name, obj):
            if isinstance(obj, h5py.Dataset):
                out[name] = obj[()]

        f.visititems(visit)
    return out


def _contig_table(lengths: dict[str, int]) -> pd.DataFrame:
    """One bin per contig, as metaTOR hands it to from_pairs."""
    return pd.DataFrame(
        {"chrom": list(lengths), "start": 0, "end": list(lengths.values())}
    )


class TestOneBinPerContig:
    """Without bins or binsize, from_pairs makes one bin per contig."""

    DATA = Path(__file__).parent / "data"

    def test_one_bin_per_contig(
        self, tmp_path, tiny_fasta, tiny_pairs, tiny_contigs_table
    ):
        out = tmp_path / "out.metacool"
        from_pairs(
            uri=out,
            fasta=tiny_fasta,
            pairs=tiny_pairs,
            contig_genome_map=tiny_contigs_table,
            ps=False,
        )
        clr = cooler.Cooler(str(out))
        contigs = clr.chroms()[:]
        bins = clr.bins()[:]
        assert len(bins) == len(contigs) == 4
        assert bins["chrom"].astype(str).tolist() == contigs["name"].tolist()
        assert (bins["start"] == 0).all()
        assert bins["end"].tolist() == contigs["length"].tolist()
        assert clr.binsize is None
        with h5py.File(out, "r") as f:
            np.testing.assert_array_equal(f["indexes/chrom_offset"][:], np.arange(5))
            assert f["genomes/n_bins"][:].tolist() == f["genomes/n_contigs"][:].tolist()

        # Every pair is one contact between its two contigs, upper triangle.
        pairs = pd.read_csv(tiny_pairs, sep="\t", comment="#", header=None)
        ids = {name: i for i, name in enumerate(contigs["name"])}
        a, b = pairs[1].map(ids).to_numpy(), pairs[3].map(ids).to_numpy()
        expected = (
            pd.DataFrame({"bin1_id": np.minimum(a, b), "bin2_id": np.maximum(a, b)})
            .value_counts()
            .sort_index()
            .rename("count")
            .reset_index()
        )
        got = clr.pixels()[:][["bin1_id", "bin2_id", "count"]]
        pd.testing.assert_frame_equal(got, expected, check_dtype=False)

    def test_same_map_as_a_table_of_contigs(self, tmp_path):
        """The map metaTOR makes from its table of one bin per contig, exactly."""
        fasta = tmp_path / "assembly.fa"
        fasta.write_bytes((self.DATA / "assembly_1.fa").read_bytes())
        pairs = self.DATA / "contacts_1_rep1.pairs.gz"
        table = _contig_table(_read_contig_lengths(fasta=fasta))
        from_table, from_nothing = (
            tmp_path / "table.metacool",
            tmp_path / "none.metacool",
        )
        from_pairs(from_table, bins=table, pairs=pairs, ps=False)
        from_pairs(from_nothing, fasta=fasta, pairs=pairs, ps=False)

        # The map made from the assembly stores its sequences too.
        expected, got = _datasets(from_table), _datasets(from_nothing)
        assert MetaCooler(from_nothing).sequences is not None
        got = {k: v for k, v in got.items() if not k.startswith("sequences/")}
        assert expected.keys() == got.keys()
        for name in expected:
            np.testing.assert_array_equal(got[name], expected[name], err_msg=name)
        assert len(got["bins/start"]) == len(table)
        assert got["pixels/count"].sum() > 0
        qc = [
            cooler.Cooler(str(p)).info["metadata"]["qc"]
            for p in (from_table, from_nothing)
        ]
        assert qc[0] == qc[1]

    def test_lengths_from_the_pairs_headers(self, tmp_path):
        out = tmp_path / "out.metacool"
        from_pairs(out, pairs=self.DATA / "contacts_1_rep1.pairs.gz", ps=False)
        sizes = pd.read_csv(self.DATA / "assembly_1.chrom.sizes", sep="\t", header=None)
        contigs = cooler.Cooler(str(out)).chroms()[:]
        assert dict(zip(contigs["name"], contigs["length"], strict=True)) == dict(
            zip(sizes[0], sizes[1], strict=True)
        )
        assert len(cooler.Cooler(str(out)).bins()[:]) == len(sizes)

    def test_needs_contig_lengths(self, tmp_path, tiny_pairs):
        """Pairs without #chromsize lines and no fasta: no length to tile."""
        with pytest.raises(ValueError, match="Contig lengths required"):
            from_pairs(tmp_path / "out.metacool", pairs=tiny_pairs, ps=False)

    def test_no_binary_search(self, tmp_path, monkeypatch, tiny_fasta, tiny_pairs):
        """One bin per contig, however given, skips the search over bin starts."""
        from metacooler.io import create as create_mod

        def refuse(*args, **kwargs):
            raise AssertionError("a binary search over one bin per contig")

        monkeypatch.setattr(create_mod, "_folded_bin_keys", refuse)
        table = _contig_table(_read_contig_lengths(fasta=tiny_fasta))
        bed = tmp_path / "contigs.bed"
        table.to_csv(bed, sep="\t", header=False, index=False)
        for i, bins in enumerate((None, table, bed)):
            out = tmp_path / f"out{i}.metacool"
            from_pairs(out, bins=bins, fasta=tiny_fasta, pairs=tiny_pairs, ps=False)
            assert cooler.Cooler(str(out)).pixels()[:]["count"].sum() == 200

    def test_lookup_is_the_binary_search(self):
        """Taking a contig's first bin gives what the search over starts gives."""
        rng = np.random.default_rng(0)
        n = 50
        lengths = rng.integers(1, 10_000, n)
        chrom_offset = np.arange(n + 1, dtype=np.int64)
        c1, c2 = rng.integers(0, n, (2, 5000))
        p1 = (rng.random(5000) * lengths[c1]).astype(np.int64)
        p2 = (rng.random(5000) * lengths[c2]).astype(np.int64)
        keys = _folded_bin_keys(chrom_offset, np.zeros(n, dtype=np.int64))
        decoded = (c1, c2, p1, p2)
        pd.testing.assert_frame_equal(
            _bin_decoded(decoded, chrom_offset, None, None),
            _bin_decoded(decoded, chrom_offset, None, keys),
        )
        assert _one_bin_per_contig(chrom_offset)
        assert not _one_bin_per_contig(np.array([0, 1, 3]))


class TestFromPairsEmptyChunks:
    """Tests for the empty-chunk fast-path in pixel_stream."""

    def test_empty_chunks_binsize_path(self, tmp_path, tiny_fasta, tiny_contigs_table):
        """Chunks with unknown contigs are skipped in the binsize path."""
        pairs_path = tmp_path / "mixed.pairs"
        # Two reads: one on unknown contig (→ empty chunk), one valid
        pairs_path.write_text(
            "#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2\n"
            "read_0\tunknown_ctg\t100\tunknown_ctg\t200\t+\t+\n"
            "read_1\tcontig_A\t100\tcontig_A\t200\t+\t+\n"
        )
        out = tmp_path / "out.metacool"
        from_pairs(
            uri=out,
            bins=None,
            binsize=1000,
            fasta=tiny_fasta,
            pairs=pairs_path,
            contig_genome_map=tiny_contigs_table,
            chunksize=1,  # one read per chunk so we get at least one empty chunk
        )
        assert out.exists()
        with h5py.File(out, "r") as f:
            assert f["pixels"]["count"][:].sum() >= 1

    def test_empty_chunks_fragment_path(
        self, tmp_path, tiny_bins_bed, tiny_contigs_table
    ):
        """Chunks with unknown contigs are skipped in the fragment-level path."""
        pairs_path = tmp_path / "mixed.pairs"
        pairs_path.write_text(
            "#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2\n"
            "read_0\tunknown_ctg\t100\tunknown_ctg\t200\t+\t+\n"
            "read_1\tcontig_A\t100\tcontig_A\t200\t+\t+\n"
        )
        out = tmp_path / "out.metacool"
        from_pairs(
            uri=out,
            bins=tiny_bins_bed,
            pairs=pairs_path,
            contig_genome_map=tiny_contigs_table,
            chunksize=1,  # one read per chunk so we get at least one empty chunk
        )
        assert out.exists()
        with h5py.File(out, "r") as f:
            assert f["pixels"]["count"][:].sum() >= 1


_COOL_PATH = Path("tests/data/assembly_1_rep1_1kb.cool")
_CONTIGS_TABLE = Path("tests/data/contigs_table_1.tsv")


class TestFromCoolExtras:
    """Tests for optional from_cool parameters."""

    def test_from_cool_with_genomes_table(self, tmp_path):
        """from_cool with genomes_table stores extra genome metadata."""
        genomes_table = tmp_path / "genomes.tsv"
        genomes_table.write_text("genome_name\tquality\nMAG_01\thigh\nMAG_02\tmedium\n")
        out = tmp_path / "out.metacool"
        from_cool(
            cool_uri=_COOL_PATH,
            output=out,
            contig_genome_map=_CONTIGS_TABLE,
            genomes_table=genomes_table,
        )
        assert out.exists()
        with h5py.File(out, "r") as f:
            assert "quality" in f["genomes"]

    def test_from_cool_with_assembly_name(self, tmp_path):
        """from_cool stores assembly_name in file attrs."""
        out = tmp_path / "out.metacool"
        from_cool(
            cool_uri=_COOL_PATH,
            output=out,
            contig_genome_map=_CONTIGS_TABLE,
            assembly_name="my_assembly",
        )
        assert out.exists()
        with h5py.File(out, "r") as f:
            assert f.attrs["genome-assembly"] == "my_assembly"

    def test_from_cool_drop_unassigned_succeeds(self, tmp_path):
        """drop_unassigned=True should create a file with only assigned contigs."""
        out = tmp_path / "out.metacool"
        from_cool(
            cool_uri=_COOL_PATH,
            output=out,
            contig_genome_map=_CONTIGS_TABLE,
            drop_unassigned=True,
        )
        assert out.exists()
        import cooler

        clr = cooler.Cooler(str(out))
        # All chroms in the output must come from the contigs table
        import pandas as pd

        contigs_table = pd.read_csv(_CONTIGS_TABLE, sep="\t")
        assigned_contigs = set(contigs_table.iloc[:, 0].astype(str))
        output_chroms = set(clr.chroms()[:]["name"].astype(str))
        assert output_chroms <= assigned_contigs


class TestValidateBinCoords:
    def test_negative_coords_raise(self):
        df = pd.DataFrame({"chrom": ["c"], "start": [-1], "end": [100]})
        with pytest.raises(ValueError, match="non-negative"):
            _validate_bin_coords(df)

    def test_inverted_coords_raise(self):
        df = pd.DataFrame({"chrom": ["c"], "start": [100], "end": [50]})
        with pytest.raises(ValueError, match="end < start"):
            _validate_bin_coords(df)

    def test_zero_width_raises(self):
        """Refused up front: validate() rejected them anyway, after the pass."""
        df = pd.DataFrame({"chrom": ["c"], "start": [100], "end": [100]})
        with pytest.raises(ValueError, match="zero-width"):
            _validate_bin_coords(df)

    def test_valid_coords_pass(self):
        df = pd.DataFrame({"chrom": ["c", "c"], "start": [0, 100], "end": [100, 200]})
        _validate_bin_coords(df)  # no raise


class TestBuildBinsErrors:
    def test_unknown_contig_raises(self):
        bins = pd.DataFrame({"chrom": ["ghost"], "start": [0], "end": [100]})
        with pytest.raises(ValueError, match="unknown contig"):
            _build_bins(bins, {"c": 0})


class TestParsePairsHeaderErrors:
    def test_malformed_chromsize_raises(self, tmp_path: Path):
        p = tmp_path / "bad.pairs"
        p.write_text(
            "#chromsize: contigA notanumber\nread1\tcontigA\t1\tcontigA\t2\t+\t+\n"
        )
        with pytest.raises(ValueError, match="Malformed #chromsize"):
            _parse_pairs_header(p)

    def test_no_chromsize_returns_none(self, tmp_path: Path):
        p = tmp_path / "plain.pairs"
        p.write_text("read1\tcontigA\t1\tcontigA\t2\t+\t+\n")
        assert _parse_pairs_header(p) is None


class TestTotalTimeStr:
    def test_seconds(self):
        import time

        assert _total_time_str(time.perf_counter()).endswith("s")

    def test_minutes(self):
        import time

        s = _total_time_str(time.perf_counter() - 90)
        assert "m:" in s and "h:" not in s

    def test_hours(self):
        import time

        assert "h:" in _total_time_str(time.perf_counter() - 3700)


class TestCreateCleanupOnFailure:
    def test_from_pairs_removes_partial_file_on_validate_error(
        self,
        tmp_path: Path,
        tiny_fasta: Path,
        tiny_contigs_table: Path,
        tiny_bins_bed: Path,
        tiny_pairs: Path,
        monkeypatch,
    ):
        # A validation failure mid-creation must not leave a half-written file.
        import metacooler.io.create as create_mod

        def _boom(*args, **kwargs):
            raise ValueError("simulated validation failure")

        monkeypatch.setattr(create_mod, "validate", _boom)
        out = tmp_path / "should_be_removed.metacool"
        with pytest.raises(ValueError, match="simulated validation failure"):
            from_pairs(
                uri=out,
                bins=tiny_bins_bed,
                pairs=tiny_pairs,
                contig_genome_map=tiny_contigs_table,
                contig_table_format="contigs",
                fasta=tiny_fasta,
                chunksize=1000,
            )
        assert not out.exists()


class TestDropNonpositiveContigs:
    def test_drops_zero_and_negative_length(self, caplog):
        lengths = {"good": 100, "empty": 0, "neg": -5}
        with caplog.at_level("WARNING"):
            out_lengths, _ = _drop_nonpositive_contigs(lengths)
        assert out_lengths == {"good": 100}
        assert any("non-positive length" in r.message for r in caplog.records)

    def test_filters_bins_in_lockstep(self):
        lengths = {"good": 100, "empty": 0}
        bins = pd.DataFrame(
            {
                "chrom": ["good", "good", "empty"],
                "start": [0, 50, 0],
                "end": [50, 100, 0],
            }
        )
        out_lengths, out_bins = _drop_nonpositive_contigs(lengths, bins)
        assert out_lengths == {"good": 100}
        assert out_bins is not None
        assert set(out_bins["chrom"]) == {"good"}

    def test_no_change_when_all_positive(self):
        lengths = {"a": 100, "b": 200}
        out_lengths, out_bins = _drop_nonpositive_contigs(lengths, None)
        assert out_lengths == lengths
        assert out_bins is None


class TestFromPairsGzip:
    def test_gzipped_pairs_roundtrip(
        self,
        tmp_path: Path,
        tiny_fasta: Path,
        tiny_contigs_table: Path,
        tiny_bins_bed: Path,
        tiny_pairs: Path,
    ):
        # A .pairs.gz input exercises the gzip reader and the size-based
        # sort_in_memory auto-detection (ISIZE trailer branch).
        gz = tmp_path / "pairs.pairs.gz"
        with open(tiny_pairs, "rb") as src, gzip.open(gz, "wb") as dst:
            dst.write(src.read())

        out = tmp_path / "from_gz.metacool"
        from_pairs(
            uri=out,
            bins=tiny_bins_bed,
            pairs=gz,
            contig_genome_map=tiny_contigs_table,
            contig_table_format="contigs",
            fasta=tiny_fasta,
            chunksize=1000,
        )
        assert out.exists()
        from metacooler.api import MetaCooler

        assert MetaCooler(out).shape[0] > 0


class TestBufferPixelsFolding:
    """``_buffer_pixels`` must decide on deduplicated pixels, not raw rows.

    The sort-strategy decision used to be driven by the sum of per-chunk row
    counts.  Bin pairs recur across chunks and Hi-C pixel counts saturate on a
    fixed bin grid, so that proxy overestimates the real pixel table badly on a
    deep library — tripping the budget and paying for an external sort (one
    ``cooler.create`` call per chunk, seconds each on a metagenome) that the
    data never needed.  Folding the buffer as it fills makes the budget measure
    the thing it is supposed to bound.
    """

    @staticmethod
    def _chunks(n_chunks: int, rows: int, n_bins: int, seed: int = 0):
        """Build aggregated pixel chunks drawn from a bin grid of *n_bins*."""
        import numpy as np

        rng = np.random.default_rng(seed)
        out = []
        for _ in range(n_chunks):
            b1 = rng.integers(0, n_bins, rows)
            b2 = rng.integers(0, n_bins, rows)
            frame = pd.DataFrame(
                {
                    "bin1_id": np.minimum(b1, b2),
                    "bin2_id": np.maximum(b1, b2),
                    "count": np.ones(rows, dtype="int64"),
                }
            )
            out.append(
                frame.groupby(["bin1_id", "bin2_id"], sort=False, as_index=False)[
                    "count"
                ].sum()
            )
        return out

    def test_saturating_stream_stays_in_memory(self):
        """Raw rows over budget but distinct pixels under it must not spill."""
        from metacooler.io.create import _buffer_pixels

        chunks = self._chunks(n_chunks=40, rows=5000, n_bins=200)
        raw_rows = sum(len(c) for c in chunks)
        distinct = len(
            pd.concat(chunks)
            .groupby(["bin1_id", "bin2_id"], as_index=False)["count"]
            .sum()
        )
        budget = 50_000
        # The premise of the test: the two measures straddle the budget.
        assert distinct < budget < raw_rows

        frames, rest = _buffer_pixels(iter(chunks), max_rows=budget)
        assert rest is None, "a saturating stream must not fall back to external sort"
        assert len(frames) == 1, "the buffer should be folded to a single frame"

    def test_folding_preserves_counts_exactly(self):
        """Folding must be arithmetically identical to one global aggregate."""
        from metacooler.io.create import _buffer_pixels

        chunks = self._chunks(n_chunks=40, rows=5000, n_bins=200, seed=1)
        expected = (
            pd.concat(chunks)
            .groupby(["bin1_id", "bin2_id"], as_index=False)["count"]
            .sum()
            .sort_values(["bin1_id", "bin2_id"])
            .reset_index(drop=True)
        )
        frames, _ = _buffer_pixels(iter(chunks), max_rows=50_000)
        got = (
            frames[0]
            .sort_values(["bin1_id", "bin2_id"])
            .reset_index(drop=True)
            .astype(expected.dtypes.to_dict())
        )
        pd.testing.assert_frame_equal(got, expected)
        assert got["count"].sum() == sum(int(c["count"].sum()) for c in chunks)

    def test_non_saturating_stream_still_spills(self):
        """The external-sort safety net must survive the optimisation.

        Folding narrows *when* the fallback fires; it must not remove it, or a
        genuinely huge pixel table would be held entirely in RAM.
        """
        from metacooler.io.create import _buffer_pixels

        chunks = self._chunks(n_chunks=40, rows=5000, n_bins=10_000_000)
        frames, rest = _buffer_pixels(iter(chunks), max_rows=50_000)
        assert rest is not None
        assert len(frames) == 1, "the partial accumulator is handed back as one frame"

    def test_empty_stream(self):
        from metacooler.io.create import _buffer_pixels

        assert _buffer_pixels(iter([]), max_rows=1000) == ([], None)

    def test_single_oversized_chunk_spills(self):
        """One chunk larger than the whole budget must still be detected."""
        from metacooler.io.create import _buffer_pixels

        chunks = self._chunks(n_chunks=1, rows=20_000, n_bins=10_000_000)
        frames, rest = _buffer_pixels(iter(chunks), max_rows=100)
        assert rest is not None
        assert len(frames) == 1
