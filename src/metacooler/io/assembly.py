"""Reading the assembly a map was made from: a FASTA file, plain or
compressed with gzip (or bgzip), or a pipe.

``create --fasta`` reads it for the contigs' lengths, their order and their
sequences (:class:`_AssemblyOnce`, one read for all three), ``metacooler
sequences add`` and ``check --fasta`` for the bases of the map's contigs, and
``metacooler sequences export --fasta`` for the records it writes
(:mod:`metacooler.io.export`).

A record is named, and measured, as the map's creator reads it: its name is
the header up to the first whitespace, past any space after the ``>``
(``> c1 desc`` is ``c1``, as for ``create`` and metaTOR), and a contig is the
map's when the map's length counts either its bases alone (as ``create
--fasta`` counts them) or its sequence's bytes but line breaks (as it counted
them through pyfaidx up to metacooler 0.6.0, a trailing space a base).

The assembly is read once, to find its records, and each record is then read
from it: a plain file is mapped in memory; a gzip-compressed one (gzip or
bgzip), or one that is no regular file (a pipe, ``<(zcat ...)``), is first
copied, plain, into a temporary file that has no name, which nothing can leave
behind. Nothing is written next to it.
"""

from __future__ import annotations

import contextlib
import gzip
import logging
import mmap
import os
import re
import shutil
import stat
import tempfile
import zlib
from collections.abc import Generator, Iterator, Mapping, Sequence
from dataclasses import dataclass
from itertools import chain
from pathlib import Path
from typing import BinaryIO

import numpy as np

logger = logging.getLogger("metacooler")

_GZIP_MAGIC = b"\x1f\x8b"
# What a sequence line may hold besides its bases.
_WHITESPACE = b" \t\r\n\v\f"
# A record starts with a line that starts with ">"; its name runs to the first
# whitespace, past any space or tab after the ">", as metacooler's readers and
# metaTOR read it. The first record is the file's first text; every other
# follows a line break, which a search for the literal "\n>" finds several
# times faster than a multi-line "^>".
_FIRST_TEXT = re.compile(rb"\S")
_FIRST_HEADER = re.compile(rb">[ \t]*(\S*)")
_HEADER = re.compile(rb"\n>[ \t]*(\S*)")
# How many names an error shows, before counting the rest.
_SHOWN = 5
_COPY_BUFFER = 1 << 24


@dataclass(frozen=True)
class _Record:
    """Where a record lies in the assembly: from its ``>`` (``start``) to the
    next record (``end``), its sequence from ``sequence``."""

    start: int
    sequence: int
    end: int


def _shown(items: Sequence[object]) -> str:
    """The first items, then how many more."""
    shown = ", ".join(str(item) for item in items[:_SHOWN])
    return shown + (f" and {len(items) - _SHOWN} more" if len(items) > _SHOWN else "")


# ----------------------------------------------------------------------
# The assembly
# ----------------------------------------------------------------------
@contextlib.contextmanager
def _assembly(
    path: Path, temp_dir: Path | None
) -> Generator[bytes | mmap.mmap, None, None]:
    """The bytes of the assembly, mapped in memory: a plain file as it is; a
    gzip-compressed one, or a pipe, copied plain first into a temporary file
    of *temp_dir* (by default the system's temporary directory).

    The copy has no name: it is unlinked as it is made (``O_TMPFILE`` on
    Linux), so that a command killed while it reads the assembly (SIGKILL,
    the kernel's out-of-memory killer) leaves nothing of it behind.
    """
    if stat.S_ISREG(os.stat(path).st_mode):
        with open(path, "rb") as handle:
            compressed = handle.read(len(_GZIP_MAGIC)) == _GZIP_MAGIC
        if not compressed:
            with _mapped(path) as data:
                yield data
            return
    directory = Path(tempfile.gettempdir()) if temp_dir is None else temp_dir
    try:
        if temp_dir is not None:
            temp_dir.mkdir(parents=True, exist_ok=True)
        copy = tempfile.TemporaryFile(prefix="metacooler-fasta-", dir=temp_dir)  # noqa: SIM115
    except OSError as exc:
        raise _copy_failed(path, directory, exc, given=temp_dir is not None) from exc
    with copy:
        _copy_plain(path, copy, directory, given=temp_dir is not None)
        copy.flush()
        with _mapped_handle(copy) as data:
            yield data


def _copy_plain(source: Path, copy: BinaryIO, directory: Path, *, given: bool) -> None:
    """Copy *source*, decompressed if it is gzip, into *copy*, a temporary
    file of *directory*: read once, as a pipe can be.

    Args:
        source: The assembly.
        copy: The file its plain copy is written to.
        directory: Where *copy* lies, for the messages.
        given: Whether the caller chose *directory* (a temporary directory
            given) rather than the system's, for an error.

    Raises:
        ValueError: If *source* is compressed but cannot be decompressed.
        OSError: If the copy cannot be written, with a message that names
            *directory* (see :func:`_copy_failed`).
    """
    with open(source, "rb") as handle:
        compressed = handle.peek(len(_GZIP_MAGIC))[: len(_GZIP_MAGIC)] == _GZIP_MAGIC
        logger.info(
            "%s %s into %s.",
            "Decompressing" if compressed else "Copying",
            source,
            directory,
        )
        reader = gzip.GzipFile(fileobj=handle) if compressed else handle
        try:
            shutil.copyfileobj(reader, copy, _COPY_BUFFER)
        except (gzip.BadGzipFile, EOFError, zlib.error) as exc:
            raise ValueError(f"Cannot decompress {source}: {exc}") from exc
        except OSError as exc:
            raise _copy_failed(source, directory, exc, given=given) from exc


def _copy_failed(
    source: Path, directory: Path, exc: OSError, *, given: bool
) -> OSError:
    """The error of a plain copy of *source* that cannot be written in
    *directory*: its cause, where, and what to do. It names no option, which
    the caller may not have (``create`` has none): a temporary directory
    *given* by the caller (``--temp-dir``, metaTOR's and hicstuff's
    ``--tmpdir``, ``temp_dir=``), or the system's, which ``TMPDIR`` sets."""
    where = (
        f"the temporary directory {directory}"
        if given
        else f"the system's temporary directory, {directory}"
    )
    instead = (
        "give another temporary directory"
        if given
        else "set TMPDIR to another directory"
    )
    return OSError(
        exc.errno,
        f"Cannot write the plain copy of {source} into {where}: "
        f"{exc.strerror or exc}. A gzip-compressed or piped assembly is copied "
        "plain to be read, which takes as much space as the plain assembly: "
        f"free space there, or {instead} with room for it.",
    )


@contextlib.contextmanager
def _mapped(path: Path) -> Generator[bytes | mmap.mmap, None, None]:
    """A file's bytes, read-only, mapped in memory (an empty file: ``b""``)."""
    with open(path, "rb") as handle, _mapped_handle(handle) as data:
        yield data


@contextlib.contextmanager
def _mapped_handle(handle: BinaryIO) -> Generator[bytes | mmap.mmap, None, None]:
    """The bytes of an open file, read-only, mapped in memory (an empty file:
    ``b""``, which cannot be mapped)."""
    if os.fstat(handle.fileno()).st_size:
        with mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ) as data:
            yield data
    else:
        yield b""


class _AssemblyOnce:
    """An assembly that a writer reads once, when it first needs it: its bytes
    (:func:`_assembly`) and the length of each of its records.

    ``create pairs --fasta`` reads its assembly for the contigs' lengths, for
    their order and for their sequences: all three from one read, as a pipe
    can be read, and one decompression of a gzip-compressed one, kept until
    :meth:`close` (it is a context manager).

    Args:
        path: The assembly: FASTA, plain or gzip-compressed, or a pipe.
        temp_dir: Where a gzip-compressed or piped one is copied plain
            (default: the system temporary directory).
    """

    def __init__(self, path: str | Path, temp_dir: str | Path | None = None) -> None:
        self.path = Path(path)
        self._temp_dir = None if temp_dir is None else Path(temp_dir)
        self._stack = contextlib.ExitStack()
        self._data: bytes | mmap.mmap | None = None
        self._lengths: dict[str, int] | None = None

    def __enter__(self) -> _AssemblyOnce:
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()

    def close(self) -> None:
        """Unmap the assembly, and remove its plain copy, if any."""
        self._data = None
        self._stack.close()

    @property
    def data(self) -> bytes | mmap.mmap:
        """The assembly's bytes, read on first use."""
        if self._data is None:
            self._data = self._stack.enter_context(_assembly(self.path, self._temp_dir))
        return self._data

    def lengths(self) -> dict[str, int]:
        """The name and number of bases of each record, in the assembly's
        order (:func:`_record_lengths`)."""
        if self._lengths is None:
            self._lengths = _record_lengths(self.data, self.path)
        return self._lengths


def _headers(data: bytes | mmap.mmap, fasta: Path) -> Iterator[tuple[int, bytes, int]]:
    """The header of each record of the assembly, in one pass: where the
    record starts (its ``>``), its name, and where its name ends.

    Raises:
        ValueError: If *data* is not FASTA: its first text is not a record.
    """
    first = _FIRST_TEXT.search(data)
    at = -1 if first is None else first.start()
    if at < 0 or data[at : at + 1] != b">" or (at and data[at - 1 : at] != b"\n"):
        raise ValueError(
            f"{fasta} is not a FASTA file: it does not start with a record, a "
            "line that starts with '>' (plain or gzip-compressed FASTA)."
        )
    head = _FIRST_HEADER.match(data, at)
    assert head is not None  # data[at] is ">"
    yield at, head.group(1), head.end()
    for match in _HEADER.finditer(data, at):
        yield match.start() + 1, match.group(1), match.end()


def _record_lengths(data: bytes | mmap.mmap, fasta: Path) -> dict[str, int]:
    """The name and number of bases of each record of the assembly, in its
    order, as the map's sequences count them: a record named as
    :func:`_find_records` names it, its bases its sequence but whitespace
    (:func:`_bases`).

    Raises:
        ValueError: If *data* is not FASTA, or a record has no name, a name
            that is not text (UTF-8), or the name of another record.
    """
    lengths: dict[str, int] = {}
    twice: set[str] = set()
    unnamed = 0
    pending: tuple[str, int, int] | None = None
    for start, raw, after in chain(_headers(data, fasta), [(len(data), b"", -1)]):
        if pending is not None:
            name, at, after_name = pending
            record = _record(data, at, after_name, start)
            if name in lengths:
                twice.add(name)
            else:
                lengths[name] = _count_bases(data, record.sequence, record.end)
            pending = None
        if after < 0:  # past the last record
            break
        if not raw:
            unnamed += 1
            continue
        try:
            name = raw.decode()
        except UnicodeDecodeError as exc:
            raise ValueError(
                f"{fasta} names a record with bytes that are not text: {raw!r}. "
                "A contig's name is ASCII."
            ) from exc
        pending = (name, start, after)
    if unnamed:
        raise ValueError(
            f"{unnamed} record(s) of {fasta} have no name: their line is a '>' "
            "and no text."
        )
    if twice:
        raise ValueError(
            f"{len(twice)} contig name(s) are given to several records of "
            f"{fasta}: {_shown(sorted(twice))}."
        )
    return lengths


def _count_bases(data: bytes | mmap.mmap, start: int, end: int) -> int:
    """How many bases lie from *start* to *end*: every byte but whitespace,
    counted a slice at a time, so that no long contig is copied whole."""
    return sum(
        len(data[at : min(at + _COPY_BUFFER, end)].translate(None, _WHITESPACE))
        for at in range(start, end, _COPY_BUFFER)
    )


def _find_records(
    data: bytes | mmap.mmap, wanted: set[str], fasta: Path, *, of: str = "to write"
) -> dict[str, _Record]:
    """Where the records named in *wanted* lie in the assembly, in one pass.

    Args:
        data: The assembly's bytes.
        wanted: The names of the records to find.
        fasta: The assembly's path, for an error.
        of: What the contigs are, for an error: ``to write``, ``of the map``.

    Raises:
        ValueError: If *data* is not FASTA, lacks a contig of *wanted*, or
            names one by several records.
    """
    keys = {name.encode("ascii"): name for name in wanted}  # names are ASCII
    records: dict[str, _Record] = {}
    twice: set[str] = set()
    pending: tuple[str, int, int] | None = None
    for start, raw, after in _headers(data, fasta):
        if pending is not None:
            records[pending[0]] = _record(data, *pending[1:], start)
            pending = None
        name = keys.get(raw)
        if name is not None:
            if name in records:
                twice.add(name)
            else:
                pending = (name, start, after)
    if pending is not None:
        records[pending[0]] = _record(data, *pending[1:], len(data))
    missing = sorted(wanted - set(records))
    if missing:
        raise ValueError(
            f"{len(missing)} contig(s) {of} are not in {fasta}: "
            f"{_shown(missing)}. Give the assembly the map was made from."
        )
    if twice:
        raise ValueError(
            f"{len(twice)} contig(s) {of} are named by several records of "
            f"{fasta}: {_shown(sorted(twice))}."
        )
    return records


def _record(data: bytes | mmap.mmap, start: int, after_name: int, end: int) -> _Record:
    """The record from *start* to *end*, its sequence after its header line."""
    line_end = data.find(b"\n", after_name, end)
    return _Record(start, end if line_end < 0 else line_end + 1, end)


def _bases(data: bytes | mmap.mmap, record: _Record) -> bytes:
    """A record's bases: its sequence, every whitespace removed."""
    return data[record.sequence : record.end].translate(None, _WHITESPACE)


def _check_lengths(
    data: bytes | mmap.mmap,
    records: Mapping[str, _Record],
    names: np.ndarray,
    lengths: np.ndarray,
    fasta: Path,
    uri: str,
    *,
    strict: bool = False,
) -> None:
    """Refuse an assembly that gives a contig another length than the map.

    A map's length counts a contig's sequence as the tool that made it read
    the assembly: its bases alone (``create --fasta``), or every byte but
    line breaks (pyfaidx, which ``create --fasta`` read it with up to
    metacooler 0.6.0, counts a trailing space as a base). Either is the map's
    contig, unless *strict*: a range of a contig or a piece of a scaffold
    counts its bases, which must then be as many as the map's length.
    """
    wrong = []
    for name, length in zip(names.tolist(), lengths.tolist(), strict=True):
        record = records[name]
        sequence = data[record.sequence : record.end]
        if (
            not strict
            and len(sequence) - sequence.count(b"\n") - sequence.count(b"\r") == length
        ):
            continue
        found = len(sequence.translate(None, _WHITESPACE))
        if found != length:
            wrong.append(f"{name} ({found} bases in the FASTA, {length} in the map)")
    if wrong:
        what = "hold another number of bases" if strict else "have another length"
        raise ValueError(
            f"{len(wrong)} contig(s) {what} in {fasta} than in {uri}, so it is not "
            f"the assembly of this map: {_shown(wrong)}."
        )
