"""The sequences of a map's contigs (docs/format.md#sequences).

``create`` stores them from the assembly it is given (``--fasta``), their
bases or, with ``--no-sequences``, the md5 of each alone; ``write_sequences``
(``metacooler sequences add``) stores them in a map, ``drop_sequences``
removes them, leaving no byte of them behind; ``MetaCooler.sequences`` reads
them back, the bases as the assembly had them; ``validate`` checks them, and
``check --deep`` their md5s; ``export_sequences`` writes them; the writers
that keep the contigs carry them, and ``binnify --level genome`` joins them.
"""

from __future__ import annotations

import errno
import gzip
import hashlib
import json
import logging
import os
import shutil
import struct
import threading
from concurrent.futures import ThreadPoolExecutor
from concurrent.futures import TimeoutError as FutureTimeout
from pathlib import Path

import click
import h5py
import numpy as np
import pytest
from _cli_output import flat
from click.testing import CliRunner

import metacooler
from metacooler.api import MetaCooler
from metacooler.cli._options import parse_comma_list
from metacooler.cli.main import cli
from metacooler.io import assembly as assembly_module
from metacooler.io import sequences as sequences_module
from metacooler.io.create import from_cool, from_pairs
from metacooler.io.export import export_sequences, wrapped
from metacooler.io.merge import merge
from metacooler.io.reassign import _not_carried_by_regroup, reassign
from metacooler.io.sequences import (
    Sequences,
    _encode,
    assembly_digest,
    carry_sequences,
    check_assembly,
    drop_sequences,
    sequence_problems,
    sequences_digest,
    write_sequences,
)
from metacooler.ops.binnify import binnify
from metacooler.ops.zoomify import zoomify
from metacooler.schema import MetaCoolerFormatError, check, validate

LENGTHS = {
    "a1": 2_000,
    "a2": 4_000,
    "a3": 3_000,
    "b1": 1_000,
    "b2": 3_001,
    "b3": 2_002,
    "c1": 2_000,
    "u1": 1_003,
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


def _bases() -> dict[str, str]:
    """The bases of each contig: upper and lower case, runs of N that end or
    start a contig, so that they would run on into the next one if they were
    not cut, and symbols, one between two runs of N."""
    rng = np.random.default_rng(7)
    out = {}
    for name, length in LENGTHS.items():
        out[name] = "".join(rng.choice(list("ACGT"), size=length))
    a2 = out["a2"]
    out["a2"] = "acgta" + a2[5:100] + "N" * 50 + a2[150:3_990] + "tttttnnnnn"
    a3 = out["a3"]
    out["a3"] = "ggccnn" + a3[6:2_990] + "N" * 10
    a1 = out["a1"]
    out["a1"] = "NNNN" + a1[4:500] + "NNNNRNNN" + a1[508:1_000] + "Ry*-7k" + a1[1_006:]
    out["b2"] = out["b2"].lower()
    out["c1"] = "N" * LENGTHS["c1"]
    b3 = out["b3"]
    out["b3"] = b3[:1_000] + "nnnnnnnnnn" + b3[1_010:1_500] + "WSKMBDHV" + b3[1_508:]
    assert {name: len(bases) for name, bases in out.items()} == LENGTHS
    return out


BASES = _bases()


def _write_assembly(
    path: Path, bases: dict[str, str] = BASES, *, extra: bool = False
) -> Path:
    """The assembly as a FASTA file: lines of 60, one record in one line, one
    with CRLF line ends, one header with a description and, with *extra*, a
    record that is not a contig of the map."""
    lines = []
    for name, sequence in bases.items():
        if name == "b1":
            lines.append(f">{name} a description\n{sequence}\n")
        elif name == "b3":
            body = "\r\n".join(
                sequence[i : i + 70] for i in range(0, len(sequence), 70)
            )
            lines.append(f">{name}\r\n{body}\r\n")
        else:
            body = "\n".join(sequence[i : i + 60] for i in range(0, len(sequence), 60))
            lines.append(f">{name}\n{body}\n")
    if extra:
        lines.append(">x9 not in the map\nACGTACGT\n")
    path.write_text("".join(lines))
    return path


def _pairs(path: Path) -> Path:
    rng = np.random.default_rng(3)
    names = list(LENGTHS)
    rows = []
    for i in range(800):
        a, b = (names[int(k)] for k in rng.integers(len(names), size=2))
        rows.append(
            f"r{i}\t{a}\t{rng.integers(1, LENGTHS[a])}\t{b}\t"
            f"{rng.integers(1, LENGTHS[b])}\n"
        )
    path.write_text(
        "## pairs format v1.0\n"
        + "".join(f"#chromsize: {c} {n}\n" for c, n in LENGTHS.items())
        + "#columns: readID chrom1 pos1 chrom2 pos2\n"
        + "".join(rows)
    )
    return path


def _map(
    path: Path,
    *,
    fasta: Path | None = None,
    sequences: bool = True,
    binsize=500,
    temp_dir: Path | None = None,
) -> Path:
    from_pairs(
        path,
        binsize=binsize,
        pairs=_pairs(path.with_suffix(".pairs")),
        contig_genome_map=ASSIGNMENT,
        fasta=fasta,
        sequences=sequences,
        ps=False,
        temp_dir=temp_dir,
    )
    return path


@pytest.fixture(scope="module")
def built(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, Path]:
    """A map that stores the bases of its contigs, and its assembly, built
    once: tests copy them."""
    folder = tmp_path_factory.mktemp("sequences")
    fasta = _write_assembly(folder / "assembly.fa")
    return _map(folder / "map.metacool", fasta=fasta), fasta


@pytest.fixture
def stored(built: tuple[Path, Path], tmp_path: Path) -> Path:
    """A copy of the map that stores its sequences."""
    return Path(shutil.copy(built[0], tmp_path / "map.metacool"))


@pytest.fixture
def assembly(built: tuple[Path, Path]) -> Path:
    return built[1]


def _sequences(uri: str | Path) -> Sequences:
    sequences = MetaCooler(uri).sequences
    assert sequences is not None
    return sequences


def _md5(bases: str) -> str:
    return hashlib.md5(bases.upper().encode()).hexdigest()


def _fasta_bases(path: Path) -> dict[str, str]:
    """The bases of each record of a FASTA file, by name."""
    out = {}
    for block in path.read_text().split(">")[1:]:
        head, _, body = block.partition("\n")
        out[head.split()[0]] = "".join(body.split())
    return out


def _edit(path: Path, change) -> None:
    with h5py.File(path, "r+") as f:
        change(f["sequences"])


def _rewrite(group: h5py.Group, name: str, values: np.ndarray) -> None:
    del group[name]
    group.create_dataset(name, data=values)


# ---------------------------------------------------------------------------
# Stored, and read back
# ---------------------------------------------------------------------------
def test_create_stores_the_bases_of_the_contigs_of_the_map(stored: Path):
    mc = MetaCooler(stored)
    sequences = mc.sequences
    assert sequences is not None and sequences.has_bases
    assert len(sequences) == len(LENGTHS)
    fetched = sequences.fetch()
    # In map order, as the assembly has them, and not x9.
    assert list(fetched) == mc.contigs["name"].tolist()
    assert fetched == BASES
    table = sequences.contigs
    assert table.columns.tolist() == ["contig", "length", "md5"]
    assert table["length"].tolist() == [LENGTHS[c] for c in table["contig"]]
    assert table["md5"].tolist() == [_md5(BASES[c]) for c in table["contig"]]
    assert sequences.digest == assembly_digest(table["contig"], table["md5"])
    assert "bases" in repr(sequences)
    validate(stored, full=True)


def test_the_assembly_digest_is_of_the_contigs_whatever_their_order():
    names, md5 = ["a", "b"], ["0" * 32, "1" * 32]
    assert assembly_digest(names, md5) == assembly_digest(names[::-1], md5[::-1])
    assert assembly_digest(names, md5) != assembly_digest(names, md5[::-1])


def test_sequences_are_read_by_name(stored: Path):
    sequences = MetaCooler(stored).sequences
    assert sequences is not None
    assert sequences.fetch("b2") == {"b2": BASES["b2"]}
    assert dict(sequences.items(["u1", "a2"])) == {
        "u1": BASES["u1"],
        "a2": BASES["a2"],
    }
    with pytest.raises(KeyError, match="nope"):
        sequences.fetch(["a1", "nope"])


def test_runs_are_cut_where_a_contig_starts(stored: Path):
    with h5py.File(stored, "r") as f:
        node = f["sequences"]
        starts = np.sort(node["contigs/offset"][()] * 4)
        for table in ("nblocks", "maskblocks"):
            start = node[table]["start"][()]
            length = node[table]["length"][()]
            first = np.searchsorted(starts, start, side="right")
            last = np.searchsorted(starts, start + length - 1, side="right")
            assert np.array_equal(first, last), table
        # The one symbol between two runs of N, and those of a1 and b3.
        symbols = node["exceptions/symbol"][()].tobytes()
    assert sorted(symbols) == sorted(b"R" + b"RY*-7K" + b"WSKMBDHV")


def test_the_md5s_alone(tmp_path: Path, assembly: Path):
    path = _map(tmp_path / "md5.metacool", fasta=assembly, sequences=False)
    sequences = MetaCooler(path).sequences
    assert sequences is not None and not sequences.has_bases
    assert sequences.contigs["md5"].tolist() == [
        _md5(BASES[c]) for c in sequences.contigs["contig"]
    ]
    assert "md5 digests alone" in repr(sequences)
    with h5py.File(path, "r") as f:
        assert list(f["sequences"]) == ["contigs"]
        assert list(f["sequences/contigs"]) == ["length", "md5"]
    with pytest.raises(ValueError, match="not their bases"):
        sequences.fetch()
    with pytest.raises(ValueError, match="md5s of its contigs alone"):
        export_sequences(path, tmp_path / "out.fa")
    validate(path, full=True)


def test_summary_and_tree_show_them(stored: Path, tmp_path: Path, assembly: Path):
    from metacooler.ops.summary import summarize, summary_lines

    def line(path: Path) -> tuple[str, str]:
        lines = summary_lines(summarize(MetaCooler(path)))
        return next((mark, text) for part, mark, text in lines if part == "Sequences")

    assert line(stored) == ("✔", f"the bases of its {len(LENGTHS)} contigs")
    md5s = _map(tmp_path / "md5.metacool", fasta=assembly, sequences=False)
    assert line(md5s) == (
        "✔",
        f"the md5s of its {len(LENGTHS)} contigs, not their bases",
    )
    plain = _map(tmp_path / "plain.metacool")
    assert line(plain) == ("✗", "metacooler sequences add, or create --fasta")
    result = CliRunner().invoke(cli, ["tree", str(stored)])
    assert result.exit_code == 0, result.output
    assert "sequences" in flat(result.output) and "packed" in flat(result.output)


def test_a_map_made_without_an_assembly_has_none(tmp_path: Path):
    path = _map(tmp_path / "plain.metacool")
    assert MetaCooler(path).sequences is None
    with pytest.raises(ValueError, match="holds no sequences"):
        export_sequences(path, tmp_path / "all.fa")
    with pytest.raises(ValueError, match="no sequences"):
        check_assembly(path, tmp_path / "missing.fa")
    with h5py.File(path, "r") as f:
        assert sequences_digest(f) == ""


def test_a_compressed_assembly(
    tmp_path: Path, assembly: Path, caplog: pytest.LogCaptureFixture
):
    packed = tmp_path / "assembly.fa.gz"
    packed.write_bytes(gzip.compress(assembly.read_bytes()))
    path = _map(tmp_path / "gz.metacool", fasta=packed)
    sequences = MetaCooler(path).sequences
    assert sequences is not None and sequences.fetch() == BASES
    # Copied plain where it is told, and gone once stored.
    scratch = tmp_path / "scratch"
    with caplog.at_level(logging.INFO, logger="metacooler"):
        path = _map(tmp_path / "scratch.metacool", fasta=packed, temp_dir=scratch)
    assert _sequences(path).fetch() == BASES
    assert f"into {scratch}" in caplog.text
    # Decompressed once, for the contigs' lengths, order and sequences alike.
    assert caplog.text.count(f"Decompressing {packed} into") == 1
    assert scratch.is_dir() and not any(scratch.iterdir())
    cool = tmp_path / "map.cool"
    metacooler.flatten(path, cool)
    out = tmp_path / "from-cool.metacool"
    from_cool(cool, out, contig_genome_map=None, fasta=packed, temp_dir=scratch)
    assert _sequences(out).fetch() == BASES
    assert not any(scratch.iterdir())


def test_short_contigs_and_bytes_of_every_kind():
    pieces = [b"A", b"cG", b"TnN", b"", b"ACGTacgtNnRr*"]
    encoded = _encode(pieces)
    assert encoded.wrong == []
    assert [m.decode() for m in encoded.md5] == [
        hashlib.md5(p.upper()).hexdigest() for p in pieces
    ]
    # Each piece from a byte boundary: 1, 1, 1, 0 and 4 bytes.
    assert len(encoded.packed) == 7
    wrong = _encode([b"ACGT", b"AC\x01G>", b"\xe9"])
    assert wrong.wrong == [(1, 1), (2, 0xE9)]
    # As a .2bit file has them: every symbol an N.
    as_n = _encode([b"ARNy"], symbols_as_n=True)
    assert as_n.positions.size == 0
    assert as_n.n_runs[0].tolist() == [1] and as_n.n_runs[1].tolist() == [3]


def test_wrapped_lines():
    assert wrapped(b"") == b""
    assert wrapped(b"ACG", 2) == b"AC\nG\n"
    assert wrapped(b"ACGT", 2) == b"AC\nGT\n"
    assert wrapped(b"A" * 160) == (b"A" * 80 + b"\n") * 2


# ---------------------------------------------------------------------------
# An assembly that is not the map's
# ---------------------------------------------------------------------------
def test_an_assembly_with_other_lengths_is_refused(tmp_path: Path, stored: Path):
    other = dict(BASES, b2=BASES["b2"] + "A")
    fasta = _write_assembly(tmp_path / "other.fa", other)
    with pytest.raises(ValueError, match=r"another number of bases.*b2 \(3002"):
        write_sequences(stored, fasta)
    # The map is as it was.
    sequences = MetaCooler(stored).sequences
    assert sequences is not None and sequences.fetch() == BASES


def test_an_assembly_without_a_contig_is_refused(tmp_path: Path, stored: Path):
    fasta = _write_assembly(
        tmp_path / "other.fa", {k: v for k, v in BASES.items() if k != "c1"}
    )
    with pytest.raises(ValueError, match=r"1 contig\(s\) of the map are not in"):
        write_sequences(stored, fasta)


def test_a_byte_that_is_no_base_is_refused(tmp_path: Path, stored: Path):
    fasta = _write_assembly(
        tmp_path / "other.fa", dict(BASES, u1="\x01" + BASES["u1"][1:])
    )
    with pytest.raises(
        ValueError, match=r"hold a byte that is no base.*u1 \(b'\\x01'\)"
    ):
        write_sequences(stored, fasta)


def test_create_leaves_out_sequences_it_cannot_store(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    # The bins are of the map's lengths, the assembly of others.
    bins = tmp_path / "bins.bed"
    bins.write_text("".join(f"{c}\t0\t{n}\n" for c, n in LENGTHS.items()))
    fasta = _write_assembly(tmp_path / "other.fa", dict(BASES, a1=BASES["a1"][:-1]))
    out = tmp_path / "map.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        from_pairs(
            out,
            bins=bins,
            pairs=_pairs(tmp_path / "map.pairs"),
            contig_genome_map=ASSIGNMENT,
            fasta=fasta,
            contig_ordering="fasta",
            ps=False,
        )
    assert MetaCooler(out).sequences is None
    assert "The sequences of the contigs are not stored in the map" in caplog.text
    assert "metacooler sequences add" in caplog.text
    validate(out, full=True)


# ---------------------------------------------------------------------------
# The assembly, as create reads it
# ---------------------------------------------------------------------------
def test_create_reads_a_piped_assembly_once(tmp_path: Path, assembly: Path):
    """The contigs' lengths, their order and their sequences come from one
    read of the assembly, which a pipe allows."""
    pipe = tmp_path / "assembly.fa"
    os.mkfifo(pipe)
    feeder = threading.Thread(
        target=pipe.write_bytes, args=(assembly.read_bytes(),), daemon=True
    )
    feeder.start()
    path = tmp_path / "piped.metacool"
    with ThreadPoolExecutor(1) as pool:
        made = pool.submit(_map, path, fasta=pipe)
        try:
            made.result(timeout=60)
        except FutureTimeout:
            # Waiting to open the pipe again: give it an end, and fail.
            os.close(os.open(pipe, os.O_WRONLY | os.O_NONBLOCK))
            pytest.fail("create opened the piped assembly twice")
    feeder.join(timeout=10)
    contigs = MetaCooler(path).contigs
    assert dict(zip(contigs["name"], contigs["length"], strict=True)) == LENGTHS
    assert _sequences(path).fetch() == BASES


def test_create_writes_nothing_beside_the_assembly(built: tuple[Path, Path]):
    """No index (``.fai``) is written beside the assembly."""
    path, fasta = built
    assert sorted(p.name for p in fasta.parent.iterdir()) == sorted(
        [fasta.name, path.name, path.with_suffix(".pairs").name]
    )


def test_create_counts_the_bases(tmp_path: Path, assembly: Path):
    """A contig's length is its number of bases: a space at the end of a line,
    or blank lines, are none (pyfaidx counted the spaces, and refused the
    blank lines), so the map's lengths are those its sequences are stored
    with."""
    spaced = tmp_path / "spaced.fa"
    spaced.write_bytes(
        assembly.read_bytes()
        .replace(b"\n", b" \n")
        .replace(b">", b"\n>")
        .replace(b"\r \n", b"\r\n")
    )
    path = _map(tmp_path / "spaced.metacool", fasta=spaced)
    contigs = MetaCooler(path).contigs
    assert dict(zip(contigs["name"], contigs["length"], strict=True)) == LENGTHS
    assert _sequences(path).fetch() == BASES
    validate(path, full=True)


@pytest.mark.parametrize("byte", ["\x01", "\xe9"], ids=["control", "not-ascii"])
def test_create_leaves_out_a_byte_that_is_no_base(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, byte: str
):
    """A byte that is no base, ASCII or not, gives a map without sequences
    and a warning, as for other sequences it cannot store: no map, before
    (pyfaidx decoded the assembly as UTF-8)."""
    fasta = tmp_path / "other.fa"
    fasta.write_bytes(
        _write_assembly(tmp_path / "plain.fa")
        .read_bytes()
        .replace(b">u1\n" + BASES["u1"][:1].encode(), b">u1\n" + byte.encode("latin-1"))
    )
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        path = _map(tmp_path / "map.metacool", fasta=fasta)
    contigs = MetaCooler(path).contigs
    assert dict(zip(contigs["name"], contigs["length"], strict=True)) == LENGTHS
    assert MetaCooler(path).sequences is None
    assert "hold a byte that is no base" in caplog.text
    assert "The sequences of the contigs are not stored in the map" in caplog.text


def test_a_copy_that_cannot_be_written_fails_create(
    tmp_path: Path, assembly: Path, monkeypatch: pytest.MonkeyPatch
):
    """A gzip-compressed assembly that cannot be copied plain fails create,
    rather than give a map without its sequences, with a message that says
    where it was copied and what to do, and names no option create lacks."""
    packed = tmp_path / "assembly.fa.gz"
    packed.write_bytes(gzip.compress(assembly.read_bytes()))

    def full(source, target, length=0):
        raise OSError(errno.ENOSPC, "No space left on device")

    monkeypatch.setattr(assembly_module.shutil, "copyfileobj", full)
    scratch = tmp_path / "scratch"
    path = tmp_path / "full.metacool"
    with pytest.raises(OSError, match="Cannot write the plain copy") as error:
        _map(path, fasta=packed, temp_dir=scratch)
    assert error.value.errno == errno.ENOSPC
    assert f"into the temporary directory {scratch}: No space left" in str(error.value)
    assert "--temp-dir" not in str(error.value)
    assert not path.exists()
    assert not any(scratch.iterdir())


def test_an_assembly_is_checked_against_the_md5s(
    tmp_path: Path, stored: Path, assembly: Path
):
    assert check_assembly(stored, assembly) == []
    swapped = dict(BASES, a2=BASES["a2"][::-1], c1="A" * LENGTHS["c1"])
    other = _write_assembly(tmp_path / "other.fa", swapped)
    assert sorted(check_assembly(stored, other)) == ["a2", "c1"]
    with pytest.raises(ValueError, match="as their md5s record"):
        export_sequences(stored, tmp_path / "out.fa", fasta=other)
    # The case of a base is not its identity.
    lower = _write_assembly(
        tmp_path / "lower.fa", {k: v.lower() for k, v in BASES.items()}
    )
    assert check_assembly(stored, lower) == []


# ---------------------------------------------------------------------------
# Stored and removed in place
# ---------------------------------------------------------------------------
def test_write_sequences_stores_them_in_place(tmp_path: Path):
    path = _map(tmp_path / "plain.metacool")
    # An assembly may hold other records: they are not stored.
    assembly = _write_assembly(tmp_path / "assembly.fa", extra=True)
    write_sequences(path, assembly, commands=["metacooler sequences add"])
    sequences = MetaCooler(path).sequences
    assert sequences is not None and sequences.fetch() == BASES
    commands = MetaCooler(path).metadata["commands"]
    assert commands[-1] == "metacooler sequences add"
    write_sequences(path, assembly, bases=False)
    sequences = MetaCooler(path).sequences
    assert sequences is not None and not sequences.has_bases
    validate(path, full=True)


def test_no_byte_of_the_bases_is_left_once_dropped(stored: Path):
    with h5py.File(stored, "r") as f:
        row = MetaCooler(stored).contigs["name"].tolist().index("u1")
        start = int(f["sequences/contigs/offset"][row])
        tell = f["sequences/packed"][start : start + 200].tobytes()
    assert tell in stored.read_bytes()
    assert drop_sequences(stored) is True
    assert MetaCooler(stored).sequences is None
    assert tell not in stored.read_bytes()
    assert drop_sequences(stored) is False
    validate(stored, full=True)


def test_replaced_bases_leave_no_byte(tmp_path: Path, stored: Path):
    with h5py.File(stored, "r") as f:
        tell = f["sequences/packed"][:400].tobytes()
    other = {name: bases[::-1] for name, bases in BASES.items()}
    write_sequences(stored, _write_assembly(tmp_path / "other.fa", other))
    assert _sequences(stored).fetch() == other
    assert tell not in stored.read_bytes()


def test_sequences_in_an_entry_of_a_collection(tmp_path: Path, stored: Path):
    collection = tmp_path / "maps.mmetacool"
    metacooler.create_mmetacool(collection, {"one": stored, "two": stored})
    uri = f"{collection}::entries/one"
    assert _sequences(uri).fetch() == BASES
    assert drop_sequences(uri) is True
    assert MetaCooler(uri).sequences is None
    # Each entry holds its own.
    assert _sequences(f"{collection}::entries/two").fetch() == BASES


# ---------------------------------------------------------------------------
# Checked
# ---------------------------------------------------------------------------
def test_check_deep_recomputes_the_md5s(stored: Path):
    results = {r.name: r for r in check(stored, deep=True)}
    assert results["sequences"].ok
    with h5py.File(stored, "r+") as f:
        row = MetaCooler(stored).contigs["name"].tolist().index("a3")
        at = int(f["sequences/contigs/offset"][row]) + 100
        f["sequences/packed"][at] = f["sequences/packed"][at] ^ 0xFF
    assert sequence_problems(stored) == [
        "1 contig(s) of /sequences have bases whose md5 is not the one recorded: "
        "a3. Store them again from the assembly (metacooler sequences add)."
    ]
    results = {r.name: r for r in check(stored, deep=True)}
    assert not results["sequences"].ok
    # The fast check does not read the bases.
    assert "sequences" not in {r.name for r in check(stored)}


def _two_runs_that_overlap(group: h5py.Group) -> None:
    start = np.asarray(group["nblocks/start"][()])
    length = np.asarray(group["nblocks/length"][()])
    length[0] = start[1] - start[0] + 1
    _rewrite(group["nblocks"], "length", length)


def _an_exception_in_a_run_of_n(group: h5py.Group) -> None:
    starts = np.asarray(group["nblocks/start"][()])
    _rewrite(group["exceptions"], "position", starts)
    _rewrite(group["exceptions"], "symbol", np.full(len(starts), b"R", dtype="S1"))


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (
            lambda g: _rewrite(
                g["contigs"], "md5", np.array([b"A" * 32] * len(LENGTHS), dtype="S32")
            ),
            "is not 32 lower-case hexadecimal digits",
        ),
        (
            lambda g: _rewrite(
                g["contigs"], "md5", np.array([b"a" * 30] * len(LENGTHS), dtype="S30")
            ),
            "must hold 32-byte text",
        ),
        (
            lambda g: _rewrite(
                g["contigs"],
                "length",
                np.asarray(g["contigs/length"][()]) + 1,
            ),
            "length of row 0",
        ),
        (
            lambda g: _rewrite(
                g["contigs"], "offset", np.asarray(g["contigs/offset"][()]) + 10**6
            ),
            "lie outside /sequences/packed",
        ),
        (_two_runs_that_overlap, "not sorted by start, or two of its runs overlap"),
        (
            lambda g: _rewrite(
                g["maskblocks"], "length", np.zeros(len(g["maskblocks/length"]), int)
            ),
            "must be 1 or more",
        ),
        (
            lambda g: _rewrite(
                g["exceptions"],
                "position",
                np.asarray(g["exceptions/position"][()])[::-1],
            ),
            "not sorted by position",
        ),
        (
            lambda g: _rewrite(
                g["exceptions"],
                "symbol",
                np.full(len(g["exceptions/symbol"]), b"a", dtype="S1"),
            ),
            "a symbol is printable ASCII",
        ),
        (_an_exception_in_a_run_of_n, "an N is no exception"),
        (
            lambda g: _rewrite(g, "packed", np.zeros(4, dtype=np.int16)),
            "must hold uint8",
        ),
        (lambda g: g.create_group("other"), "none of the members of /sequences"),
        (
            lambda g: g.attrs.__setitem__("digests", json.dumps({})),
            "digests",
        ),
    ],
)
def test_a_broken_store_does_not_validate(stored: Path, change, message: str):
    _edit(stored, change)
    with pytest.raises(MetaCoolerFormatError, match=message):
        validate(stored, full=True)


def test_the_tables_of_the_bases_go_with_packed(stored: Path):
    _edit(stored, lambda g: g.__delitem__("packed"))
    with pytest.raises(MetaCoolerFormatError, match="go with /sequences/packed"):
        validate(stored)


def test_sequences_of_other_contigs_are_not_shown(
    stored: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    _edit(
        stored,
        lambda g: g.attrs.__setitem__("digests", json.dumps({"contigs": "0" * 64})),
    )
    mc = MetaCooler(stored)
    assert "sequences" in mc.unmatched_groups
    assert mc.sequences is None
    validate(stored, full=True)
    with h5py.File(stored, "r") as f:
        assert sequences_digest(f) == ""
    for level in ("contig", "genome"):
        out = tmp_path / f"coarse-{level}.metacool"
        with caplog.at_level(logging.WARNING, logger="metacooler"):
            binnify(stored, out, 1_000, level=level)
        with h5py.File(out, "r") as f:
            assert "sequences" not in f


# ---------------------------------------------------------------------------
# Carried with the contigs
# ---------------------------------------------------------------------------
def test_a_rebinning_by_contig_keeps_them(stored: Path, tmp_path: Path):
    out = tmp_path / "coarse.metacool"
    binnify(stored, out, 1_000)
    assert _sequences(out).fetch() == BASES
    validate(out, full=True)


#: Each genome's contigs, longest first: as ``binnify --level genome`` joins
#: them.
JOINED = {
    "MAG_A": ["a2", "a3", "a1"],
    "MAG_B": ["b2", "b3", "b1"],
    "MAG_C": ["c1"],
    "__unbinned__": ["u1"],
}


def _tables(uri: Path) -> dict[str, np.ndarray]:
    """Every dataset of the sequences of a map, by path."""
    out: dict[str, np.ndarray] = {}

    def read(name: str, node: object) -> None:
        if isinstance(node, h5py.Dataset):
            out[name] = node[()]

    with h5py.File(uri, "r") as f:
        f["sequences"].visititems(read)
    return out


def test_a_rebinning_by_genome_joins_them(
    stored: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """Binned by genome, each contig is a genome, its bases its contigs',
    longest first, as its bins lay them out: what export_sequences stitches
    with no spacer."""
    out = tmp_path / "by-genome.metacool"
    binnify(stored, out, 1_000, level="genome")
    joined = {g: "".join(BASES[c] for c in names) for g, names in JOINED.items()}
    assert _sequences(out).fetch() == joined
    validate(out, full=True)
    assert all(result.ok for result in check(out, deep=True))
    stitched = tmp_path / "stitched.fa"
    export_sequences(stored, stitched, layout="stitched", spacer=0, unbinned=True)
    assert _fasta_bases(stitched) == {
        "MAG_A": joined["MAG_A"],
        "MAG_B": joined["MAG_B"],
        "MAG_C": joined["MAG_C"],
        # The contigs in no genome are written as they are.
        "u1": joined["__unbinned__"],
    }
    # Encoded a few bases at a time, cut where a run of N or of lower case
    # goes on, or between two contigs: the same tables.
    for batch in (1_001, 4, 3):
        monkeypatch.setattr(sequences_module, "_BATCH_BASES", batch)
        again = tmp_path / f"again-{batch}.metacool"
        binnify(stored, again, 1_000, level="genome")
        first, second = _tables(out), _tables(again)
        assert first.keys() == second.keys()
        for name, values in first.items():
            assert np.array_equal(values, second[name]), (batch, name)


def test_joined_sequences_that_fail_their_check_leave_nothing(
    stored: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    def broken(*args: object) -> None:
        raise MetaCoolerFormatError("broken")

    monkeypatch.setattr(sequences_module, "_check_sequences", broken)
    out = tmp_path / "by-genome.metacool"
    with pytest.raises(MetaCoolerFormatError, match="broken"):
        binnify(stored, out, 1_000, level="genome")
    with h5py.File(out, "r") as f:
        assert sequences_module._SCRATCH not in f
        assert "sequences" not in f


def test_parts_of_another_number_of_bases_are_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """Given whole or in parts, a contig of another number of bases than its
    length stores nothing of the map: every such contig is named."""
    monkeypatch.setattr(sequences_module, "_BATCH_BASES", 2)
    names = np.array(["a", "b", "c", "d", "e"], dtype=object)
    lengths = np.array([4, 4, 4, 4, 9], dtype=np.int64)
    given = [
        b"ACGT",
        b"ACG",  # a base less
        [b"AC", b"GTA"],  # a base more, in parts
        b"ACGT",
        [b"ACGTA", b"CG"],  # two bases less, in parts
    ]
    with h5py.File(tmp_path / "x.h5", "w") as f:
        with pytest.raises(ValueError, match=r"3 contig\(s\) have another number"):
            sequences_module._store(
                f.create_group("s"), names, lengths, given, keep_bases=True, source="x"
            )
        message = r"b \(3 bases in x, 4 .*c \(5 bases in x, 4 .*e \(7 bases in x, 9"
        with pytest.raises(ValueError, match=message):
            sequences_module._store(
                f.create_group("t"), names, lengths, given, keep_bases=True, source="x"
            )


def test_the_contigs_a_genome_joins():
    """Longest first, ties by row, the genomes without contigs left out: as
    binnify lays them out."""
    from metacooler.ops.binnify import _ligated_contig_offsets, _ligated_members

    lengths = np.array([5, 9, 5, 7, 3], dtype=np.int64)
    genomes = np.array([2, 0, 2, 0, 3], dtype=np.int64)
    members = _ligated_members(lengths, genomes)
    assert [m.tolist() for m in members] == [[1, 3], [0, 2], [4]]
    offsets, _ = _ligated_contig_offsets(lengths, genomes, 4)
    for rows in members:
        assert (
            offsets[rows].tolist()
            == np.cumsum(np.concatenate([[0], lengths[rows][:-1]])).tolist()
        )
    assert _ligated_members(lengths[:0], genomes[:0]) == []


def test_a_rebinning_by_genome_cannot_join_md5s_alone(
    stored: Path, assembly: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    write_sequences(stored, assembly, bases=False)
    out = tmp_path / "by-genome.metacool"
    with caplog.at_level(logging.WARNING, logger="metacooler"):
        binnify(stored, out, 1_000, level="genome")
    assert MetaCooler(out).sequences is None
    assert "The sequences of the contigs of" in caplog.text
    assert "the md5s of its contigs alone, from which those" in caplog.text
    validate(out, full=True)


def test_a_regrouping_moves_their_rows(stored: Path, tmp_path: Path):
    out = tmp_path / "alpha.metacool"
    reassign(stored, ASSIGNMENT, out, layout="genome-then-alpha")
    names = MetaCooler(out).contigs["name"].tolist()
    assert names != MetaCooler(stored).contigs["name"].tolist()
    sequences = MetaCooler(out).sequences
    assert sequences is not None
    assert list(sequences.fetch()) == names
    assert sequences.fetch() == BASES
    validate(out, full=True)
    assert all(result.ok for result in check(out, deep=True))
    assert not [
        lost
        for lost in _not_carried_by_regroup(MetaCooler(stored))
        if "sequences" in lost
    ]


def test_a_reassignment_in_place_keeps_them(stored: Path):
    reassign(stored, {**ASSIGNMENT, "a3": "MAG_B"}, inplace=True, layout="keep")
    assert _sequences(stored).fetch() == BASES
    validate(stored, full=True)


def test_carry_sequences_drops_those_of_other_contigs(
    stored: Path, tmp_path: Path, caplog: pytest.LogCaptureFixture
):
    out = tmp_path / "alpha.metacool"
    reassign(stored, ASSIGNMENT, out, layout="genome-then-alpha")
    with h5py.File(out, "r+") as f:
        del f["sequences"]
    with h5py.File(stored, "r") as src, h5py.File(out, "r+") as dst:
        with caplog.at_level(logging.WARNING, logger="metacooler"):
            assert carry_sequences(src, dst) is False
            assert carry_sequences(src, dst, contig_map=np.zeros(8, int)) is False
        assert "sequences" not in dst
    assert "does not have the contigs they are of" in caplog.text
    with h5py.File(out, "r") as f:
        assert carry_sequences(f, f) is False


def test_every_level_of_a_zoomified_map_keeps_them(stored: Path, tmp_path: Path):
    out = tmp_path / "multi.mmetacool"
    zoomify(stored, out, resolutions="500,1000")
    for level in ("500", "1000"):
        uri = f"{out}::entries/{level}"
        assert _sequences(uri).fetch() == BASES
        validate(uri, full=True)


def test_a_merge_keeps_the_bases_of_any_input(
    stored: Path, tmp_path: Path, assembly: Path
):
    md5 = _map(tmp_path / "md5.metacool", fasta=assembly, sequences=False)
    plain = _map(tmp_path / "plain.metacool")
    out = tmp_path / "merged.metacool"
    merge([plain, md5, stored], out)
    sequences = MetaCooler(out).sequences
    assert sequences is not None and sequences.fetch() == BASES
    validate(out, full=True)
    merge([plain, md5], out)
    sequences = MetaCooler(out).sequences
    assert sequences is not None and not sequences.has_bases
    validate(out, full=True)


def test_a_merge_refuses_maps_of_other_bases(stored: Path, tmp_path: Path):
    other = _map(
        tmp_path / "other.metacool",
        fasta=_write_assembly(
            tmp_path / "other.fa", {k: v[::-1] for k, v in BASES.items()}
        ),
    )
    with pytest.raises(ValueError, match="Sequences mismatch"):
        merge([stored, other], tmp_path / "merged.metacool")


# ---------------------------------------------------------------------------
# Written as FASTA and 2bit
# ---------------------------------------------------------------------------
def _read_twobit(path: Path) -> dict[str, str]:
    """The sequences of a .2bit file (UCSC's twoBit.h, version 0)."""
    data = path.read_bytes()
    signature, version, n, _ = struct.unpack_from("<IIII", data, 0)
    assert (signature, version) == (0x1A412743, 0)
    at, index = 16, []
    for _ in range(n):
        size = data[at]
        name = data[at + 1 : at + 1 + size].decode()
        (offset,) = struct.unpack_from("<I", data, at + 1 + size)
        index.append((name, offset))
        at += 5 + size
    out = {}
    for name, offset in index:
        size, n_blocks = struct.unpack_from("<II", data, offset)
        offset += 8
        n_start = np.frombuffer(data, "<u4", n_blocks, offset)
        n_length = np.frombuffer(data, "<u4", n_blocks, offset + 4 * n_blocks)
        offset += 8 * n_blocks
        (m_blocks,) = struct.unpack_from("<I", data, offset)
        offset += 4
        m_start = np.frombuffer(data, "<u4", m_blocks, offset)
        m_length = np.frombuffer(data, "<u4", m_blocks, offset + 4 * m_blocks)
        offset += 8 * m_blocks + 4
        packed = np.frombuffer(data, np.uint8, (size + 3) // 4, offset)
        codes = (packed[:, None] >> np.array([6, 4, 2, 0])) & 3
        bases = np.frombuffer(b"TCAG", np.uint8)[codes].ravel()[:size].copy()
        for start, length in zip(n_start, n_length, strict=True):
            bases[start : start + length] = ord("N")
        for start, length in zip(m_start, m_length, strict=True):
            bases[start : start + length] |= 0x20
        out[name] = bases.tobytes().decode()
    return out


def _as_twobit(bases: str) -> str:
    """What a .2bit file holds of *bases*: every symbol an N."""
    return "".join(
        c if c.upper() in "ACGTN" else ("n" if c.islower() else "N") for c in bases
    )


def test_export_as_fasta_and_2bit(stored: Path, tmp_path: Path):
    assert export_sequences(stored, tmp_path / "all.fa") == len(LENGTHS)
    assert _fasta_bases(tmp_path / "all.fa") == BASES
    lines = (tmp_path / "all.fa").read_text().splitlines()
    assert max(map(len, lines)) == 80
    export_sequences(stored, tmp_path / "all.2bit")
    assert _read_twobit(tmp_path / "all.2bit") == {
        name: _as_twobit(bases) for name, bases in BASES.items()
    }
    export_sequences(stored, tmp_path / "some.bin", contigs=["u1", "a1"], format="2bit")
    assert list(_read_twobit(tmp_path / "some.bin")) == ["u1", "a1"]
    with pytest.raises(FileExistsError):
        export_sequences(stored, tmp_path / "all.fa")
    export_sequences(stored, tmp_path / "all.fa", contigs=["c1"], force=True)
    assert _fasta_bases(tmp_path / "all.fa") == {"c1": BASES["c1"]}
    with pytest.raises(KeyError, match="nope"):
        export_sequences(stored, tmp_path / "x.fa", contigs=["nope"])
    with pytest.raises(ValueError, match="format must be"):
        export_sequences(stored, tmp_path / "x.fa", format="bam")


@pytest.mark.parametrize("suffix", [".fa", ".2bit"])
def test_export_writes_a_contig_named_twice_once(
    stored: Path, tmp_path: Path, suffix: str
):
    """A FASTA or .2bit file names each record once: the contigs named are
    written each once, in the order first named."""
    out = tmp_path / f"some{suffix}"
    assert export_sequences(stored, out, contigs=["u1", "a1", "u1", "a1"]) == 2
    if suffix == ".fa":
        text = out.read_text()
        assert [line for line in text.splitlines() if line.startswith(">")] == [
            ">u1",
            ">a1",
        ]
        assert _fasta_bases(out) == {"u1": BASES["u1"], "a1": BASES["a1"]}
    else:
        assert struct.unpack_from("<I", out.read_bytes(), 8)[0] == 2  # seqCount
        assert list(_read_twobit(out)) == ["u1", "a1"]


def test_genome_files_from_the_map(stored: Path, tmp_path: Path, assembly: Path):
    export_sequences(stored, tmp_path / "stored", split=True, unbinned=True)
    export_sequences(
        stored, tmp_path / "assembly", split=True, unbinned=True, fasta=assembly
    )
    files = sorted(p.name for p in (tmp_path / "stored").iterdir())
    assert files == sorted(p.name for p in (tmp_path / "assembly").iterdir())
    for name in files:
        assert _fasta_bases(tmp_path / "stored" / name) == _fasta_bases(
            tmp_path / "assembly" / name
        )
    # Records named after their contig, 80 bases a line.
    text = (tmp_path / "stored" / "MAG_B.fa").read_text()
    assert ">b1\n" in text and "a description" not in text
    export_sequences(
        stored, tmp_path / "stitched", split=True, layout="stitched", spacer=5
    )
    stitched = _fasta_bases(tmp_path / "stitched" / "MAG_A.fa")
    assert stitched == {"MAG_A": ("N" * 5).join(BASES[c] for c in ("a2", "a3", "a1"))}


# ---------------------------------------------------------------------------
# The command line
# ---------------------------------------------------------------------------
def test_cli_add_check_export_and_drop(tmp_path: Path, assembly: Path):
    path = _map(tmp_path / "plain.metacool")
    runner = CliRunner()
    result = runner.invoke(cli, ["sequences", "check", str(path)])
    assert result.exit_code != 0 and "holds no sequences" in flat(result.output)
    result = runner.invoke(
        cli, ["sequences", "add", str(path), "--fasta", str(assembly), "--md5-only"]
    )
    assert result.exit_code == 0, result.output
    assert not _sequences(path).has_bases
    result = runner.invoke(cli, ["sequences", "check", str(path)])
    assert result.exit_code != 0 and "--fasta" in flat(result.output)
    result = runner.invoke(
        cli, ["sequences", "check", str(path), "--fasta", str(assembly)]
    )
    assert result.exit_code == 0, result.output
    assert "holds the bases of the 8 contig(s)" in flat(result.output)
    result = runner.invoke(
        cli, ["sequences", "add", str(path), "--fasta", str(assembly)]
    )
    assert result.exit_code == 0, result.output
    assert "sequences add" in MetaCooler(path).metadata["commands"][-1]
    result = runner.invoke(cli, ["sequences", "check", str(path)])
    assert result.exit_code == 0, result.output
    assert "have the md5s it records" in flat(result.output)
    out = tmp_path / "all.2bit"
    result = runner.invoke(cli, ["sequences", "export", str(path), "-o", str(out)])
    assert result.exit_code == 0, result.output
    assert set(_read_twobit(out)) == set(LENGTHS)
    result = runner.invoke(cli, ["sequences", "export", str(path), "-o", str(out)])
    assert result.exit_code != 0 and "exists" in flat(result.output)
    result = runner.invoke(
        cli,
        [
            "sequences",
            "export",
            str(path),
            "-o",
            str(tmp_path / "two.txt"),
            "--format",
            "fasta",
            "--contigs",
            "b1,u1",
        ],
    )
    assert result.exit_code == 0, result.output
    assert _fasta_bases(tmp_path / "two.txt") == {"b1": BASES["b1"], "u1": BASES["u1"]}
    other = _write_assembly(tmp_path / "other.fa", dict(BASES, u1=BASES["u1"][::-1]))
    result = runner.invoke(
        cli, ["sequences", "check", str(path), "--fasta", str(other)]
    )
    assert result.exit_code != 0 and "u1" in flat(result.output)
    result = runner.invoke(cli, ["sequences", "drop", str(path)])
    assert result.exit_code == 0, result.output
    assert MetaCooler(path).sequences is None
    result = runner.invoke(cli, ["sequences", "drop", str(path)])
    assert result.exit_code == 0 and "nothing to drop" in flat(result.output)


@pytest.mark.parametrize(
    ("given", "parsed"),
    [
        (("a,b",), ["a", "b"]),
        (("a\\,b",), ["a,b"]),
        (("a\\,b,c", "d"), ["a,b", "c", "d"]),
        ((" a\\, b , c,",), ["a, b", "c"]),
        (("a\\b,c",), ["a\\b", "c"]),
    ],
    ids=["split", "escaped", "escaped-then-split", "stripped", "other-backslash"],
)
def test_a_comma_after_a_backslash_is_part_of_a_name(given, parsed):
    option = click.Option(["--contigs"], multiple=True)
    assert parse_comma_list(None, option, given) == parsed


def test_cli_export_a_contig_whose_name_has_a_comma(tmp_path: Path):
    """A contig named ``a,b``, legal in FASTA, is named ``a\\,b``."""
    bases = {"a,b": "ACGT" * 10, "c": "GGCC" * 10, "d": "ATAT" * 5}
    fasta = tmp_path / "comma.fa"
    fasta.write_text("".join(f">{n} desc\n{b}\n" for n, b in bases.items()))
    pairs = tmp_path / "comma.pairs"
    pairs.write_text(
        "## pairs format v1.0\n"
        + "".join(f"#chromsize: {n} {len(b)}\n" for n, b in bases.items())
        + "#columns: readID chrom1 pos1 chrom2 pos2\nr0\ta,b\t1\tc\t5\n"
    )
    path = tmp_path / "comma.metacool"
    from_pairs(
        path,
        pairs=pairs,
        contig_genome_map=dict.fromkeys(bases, "G"),
        fasta=fasta,
        ps=False,
    )
    out = tmp_path / "out.fa"
    result = CliRunner().invoke(
        cli,
        [
            "sequences",
            "export",
            str(path),
            "-o",
            str(out),
            "--contigs",
            "a\\,b,d",
            "--contigs",
            "a\\,b",
        ],
    )
    assert result.exit_code == 0, result.output
    assert out.read_text() == f">a,b\n{bases['a,b']}\n>d\n{bases['d']}\n"


def test_cli_check_names_bases_that_changed(stored: Path):
    with h5py.File(stored, "r+") as f:
        f["sequences/packed"][0] = f["sequences/packed"][0] ^ 0xFF
    result = CliRunner().invoke(cli, ["sequences", "check", str(stored)])
    assert result.exit_code != 0
    assert "whose md5 is not the one recorded" in flat(result.output)


def test_cli_create_stores_them_unless_told_not_to(tmp_path: Path, assembly: Path):
    pairs = _pairs(tmp_path / "map.pairs")
    contigs = tmp_path / "contigs.tsv"
    contigs.write_text(
        "".join(f"{c}\t{g}\n" for c, g in ASSIGNMENT.items() if c != "u1")
    )
    base = [
        "create",
        "pairs",
        "--pairs",
        str(pairs),
        "--bins",
        "500",
        "--contigs",
        str(contigs),
        "--contigs-format",
        "1,2,noheader",
        "--fasta",
        str(assembly),
        "--no-ps",
    ]
    runner = CliRunner()
    out = tmp_path / "bases.metacool"
    result = runner.invoke(cli, [*base, "-o", str(out)])
    assert result.exit_code == 0, result.output
    assert _sequences(out).fetch() == BASES
    out = tmp_path / "md5.metacool"
    result = runner.invoke(cli, [*base, "-o", str(out), "--no-sequences"])
    assert result.exit_code == 0, result.output
    assert not _sequences(out).has_bases


def test_create_cool_stores_them_from_its_assembly(
    tmp_path: Path, stored: Path, assembly: Path
):
    cool = tmp_path / "map.cool"
    metacooler.flatten(stored, cool)
    out = tmp_path / "from-cool.metacool"
    from_cool(cool, out, contig_genome_map=None, fasta=assembly)
    assert _sequences(out).fetch() == BASES
    out = tmp_path / "cli.metacool"
    result = CliRunner().invoke(
        cli,
        [
            "create",
            "cool",
            "--cool",
            str(cool),
            "-o",
            str(out),
            "--fasta",
            str(assembly),
            "--no-sequences",
        ],
    )
    assert result.exit_code == 0, result.output
    assert not _sequences(out).has_bases


def test_cli_export_writes_from_the_map_without_an_assembly(
    stored: Path, tmp_path: Path, assembly: Path
):
    runner = CliRunner()
    result = runner.invoke(
        cli,
        ["sequences", "export", str(stored), "--split", "-o", str(tmp_path / "out")],
    )
    assert result.exit_code == 0, result.output
    assert _fasta_bases(tmp_path / "out" / "MAG_C.fa") == {"c1": BASES["c1"]}
    plain = _map(tmp_path / "plain.metacool")
    result = runner.invoke(
        cli, ["sequences", "export", str(plain), "-o", str(tmp_path / "none.fa")]
    )
    assert result.exit_code != 0
    assert "give the assembly it was made from (--fasta)" in flat(result.output)
    first = (tmp_path / "out" / "MAG_C.fa").read_text().splitlines()[0]
    assert first == ">c1"
