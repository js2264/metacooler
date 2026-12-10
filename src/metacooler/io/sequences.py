"""The ``/sequences`` group: the bases of a map's contigs, or their digests.

A map made from an assembly holds the sequence of each of its contigs
(:func:`write_sequences`; ``create --fasta`` and ``metacooler sequences add``
store them by default): its bases, packed four to a byte as UCSC's ``.2bit``
packs them, with what that code cannot say beside -- the runs of N, the runs
of lower case and any other symbol --, so that they come back as the assembly
gave them; and the md5 of its upper-case bases (the SAM ``M5``). Or the md5s
alone (``bases=False``; ``--no-sequences``): the map then names the assembly it
was made from without holding it, and an assembly given later is checked
against it. :class:`metacooler.MetaCooler` reads them back (``sequences``, a
:class:`Sequences`); ``metacooler sequences export`` writes them, as contigs,
ranges, scaffolds or genomes, when no assembly is given, and checks one given
against them. See ``docs/format.md#sequences`` for the layout.

The group has one row per contig of the map, in its order: a writer that keeps
the contigs carries it, its rows renumbered when it moves them
(:func:`carry_sequences`) -- ``reassign``, ``binnify --level contig`` and so
``zoomify``, ``merge``, and the entries of a collection, each its own copy --
and one that makes other contigs drops it, with a warning; but ``binnify
--level genome``, whose contigs each join the contigs of a genome, stores
theirs, joined from the bases (:func:`store_ligated_sequences`). The bases lie
in ``packed`` in any order, each contig's from the byte its row names: a
writer that moves the contigs renumbers the rows and leaves the bases as they
are. The group records the digest of the contigs, so
that sequences kept as they were by a writer that knows nothing of them, while
it renamed or moved the contigs, are not shown rather than named wrong
(:mod:`metacooler.io.unmatched`).
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import logging
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any

import h5py
import numpy as np
import pandas as pd

from metacooler.io._utils import (
    append_history,
    read_metadata,
    write_column,
    write_metadata,
)
from metacooler.io.links import _map_group
from metacooler.io.unmatched import dropped_unmatched
from metacooler.schema import (
    LINK_END_CONTIGS,
    SEQUENCE_CODES,
    SEQUENCE_CONTIGS,
    SEQUENCE_DIGESTS,
    SEQUENCE_EXCEPTIONS,
    SEQUENCE_MASKBLOCKS,
    SEQUENCE_NBLOCKS,
    SEQUENCE_OFFSET,
    SEQUENCE_PACKED,
    SEQUENCES_GROUP,
    _check_sequences,
    _check_sequences_structure,
    _decode_text,
    changed_ends,
    has_sequence_bases,
    is_metacooler,
    link_end_digest,
    link_end_names,
    map_digests,
    sequence_digests,
    sequence_symbols,
    validate,
)

if TYPE_CHECKING:
    import mmap

    from metacooler.api import MetaCooler

logger = logging.getLogger("metacooler")

#: Where :func:`write_sequences` builds the new group before it is named
#: ``/sequences``.
_SCRATCH = ".sequences-scratch"
#: How to store them again, as the warnings say.
_RESTORE = (
    "Store them again from the assembly with 'metacooler sequences add' "
    "(metacooler.write_sequences)"
)
#: The bases encoded at once, and the bytes of ``packed`` decoded at once
#: (four bases each): a few hundred MB of memory at most.
_BATCH_BASES = 1 << 24
_SPAN_BYTES = 1 << 22
#: How far apart, in bytes of ``packed``, two contigs are read in one span
#: rather than in two.
_GAP = 1 << 16

#: The 2-bit code of each byte, in either case: 0 (T) for any but a base the
#: code packs, which a run of N or an exception says.
_CODE = np.zeros(256, dtype=np.uint8)
for _code, _base in enumerate(SEQUENCE_CODES):
    _CODE[_base] = _CODE[_base + 32] = _code
#: The four bases of each byte of ``packed``, the first in its high bits.
_DECODE = np.frombuffer(SEQUENCE_CODES, dtype=np.uint8)[
    (np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3
]
#: What each byte says besides its code, as bit flags: lower case, N, a
#: symbol of ``exceptions/`` -- or none of what a contig's bases may hold (a
#: base the code packs, N or a symbol, in either case).
_LOWER, _IS_N, _SYMBOL, _WRONG = 1, 2, 4, 8
_FLAGS = np.zeros(256, dtype=np.uint8)
_FLAGS[ord("a") : ord("z") + 1] = _LOWER
_FLAGS[[ord("N"), ord("n")]] |= _IS_N
_SYMBOLS = sequence_symbols()
_FLAGS[_SYMBOLS] |= _SYMBOL
_FLAGS[ord("a") : ord("z") + 1] |= np.where(
    _SYMBOLS[ord("A") : ord("Z") + 1], _SYMBOL, 0
).astype(np.uint8)
_FLAGS[~(_SYMBOLS | (_FLAGS != 0))] = _WRONG
_FLAGS[[*b"ACGT"]] = 0
_N = ord("N")
# How many names an error shows, before counting the rest.
_SHOWN = 5


def _shown(items: Sequence[object]) -> str:
    """The first items, then how many more."""
    shown = ", ".join(str(item) for item in items[:_SHOWN])
    return shown + (f" and {len(items) - _SHOWN} more" if len(items) > _SHOWN else "")


def assembly_digest(names: Iterable[str], md5: Iterable[str]) -> str:
    """The digest of an assembly: the SHA-256, in hexadecimal, of each
    contig's name, a tab, its md5 and a line break, the contigs sorted by name
    -- the same whatever their order in the map or their genomes, another one
    once a contig is renamed, dropped or added, or its bases change."""
    pairs = sorted(zip(map(str, names), map(str, md5), strict=True))
    digest = hashlib.sha256()
    digest.update("".join(f"{name}\t{value}\n" for name, value in pairs).encode())
    return digest.hexdigest()


# ----------------------------------------------------------------------
# Reading
# ----------------------------------------------------------------------
class Sequences:
    """The sequences of a map's contigs (see docs/format.md#sequences).

    :attr:`metacooler.MetaCooler.sequences` gives one: the length and the md5
    of each contig and, unless the map holds those digests alone
    (:attr:`has_bases`), the bases, read when asked for (:meth:`fetch`,
    :meth:`items`) -- in batches, from the map's file, which must not have
    changed since the map was opened.
    """

    def __init__(self, mc: MetaCooler, contigs: pd.DataFrame, has_bases: bool):
        self._mc = mc
        self._contigs = contigs
        self._has_bases = has_bases
        self._index: _Index | None = None

    def __repr__(self) -> str:
        what = "bases" if self._has_bases else "md5 digests alone"
        return (
            f"<Sequences of {len(self._contigs)} contig(s), "
            f"{int(self._contigs['length'].sum()):,} bp ({what}) of {self._mc.uri}>"
        )

    def __len__(self) -> int:
        return len(self._contigs)

    @property
    def contigs(self) -> pd.DataFrame:
        """One row per contig of the map, in its order: ``contig`` (its
        name), ``length`` and ``md5`` (of its upper-case bases, in
        hexadecimal)."""
        return self._contigs.copy()

    @property
    def has_bases(self) -> bool:
        """Whether the map holds the bases of its contigs, not their md5s
        alone (``--no-sequences``)."""
        return self._has_bases

    @property
    def digest(self) -> str:
        """The digest of the assembly the map holds (:func:`assembly_digest`):
        the same for two maps of the same contigs and bases, whatever their
        order or genomes."""
        return assembly_digest(self._contigs["contig"], self._contigs["md5"])

    def fetch(self, contigs: str | Sequence[str] | None = None) -> dict[str, str]:
        """The bases of contigs, by name: every contig of the map, in its
        order, or those named, in the order given -- a contig, or a range of
        one, ``name:start-end`` (from 0, the end excluded, as BED counts),
        by the text given.

        Raises:
            KeyError: If a name is not a contig of the map.
            ValueError: If a range cannot be read, is empty or passes the end
                of its contig, or the map holds the md5s of its contigs alone.
        """
        return dict(self.items(contigs))

    def items(
        self, contigs: str | Sequence[str] | None = None
    ) -> Iterator[tuple[str, str]]:
        """Each contig's name and bases: every contig of the map, in its
        order, or those named, in the order given (a contig, or a range
        ``name:start-end`` of one, as :meth:`fetch` reads them); read in
        batches of about 16 Mbp, so that a pass over the assembly holds one
        batch at a time.

        Raises:
            KeyError: If a name is not a contig of the map.
            ValueError: If a range cannot be read, is empty or passes the end
                of its contig, or the map holds the md5s of its contigs alone.
        """
        if not self._has_bases:
            raise ValueError(
                f"{self._mc.uri} holds the md5 of each of its contigs, not their "
                f"bases: read them from the assembly. {_RESTORE}."
            )
        names = self._contigs["contig"].to_numpy(dtype=object)
        lengths = self._contigs["length"].to_numpy(dtype=np.int64)
        if contigs is None:
            keys = names
            rows = np.arange(len(names), dtype=np.int64)
            starts, ends = np.zeros_like(rows), lengths
        else:
            asked = [contigs] if isinstance(contigs, str) else [str(c) for c in contigs]
            keys = np.asarray(asked, dtype=object)
            rows, starts, ends, _ = resolve_ranges(
                asked, names, lengths, what="contigs", uri=self._mc.uri
            )
        for batch in _batches(np.arange(len(rows)), ends - starts):
            # One read of the map per batch: it is checked unchanged each time.
            with self._mc.open() as grp:
                node = grp[SEQUENCES_GROUP]
                if self._index is None:
                    self._index = _read_index(node)
                bases = _Reader(node, self._index).regions(
                    rows[batch], starts[batch], ends[batch]
                )
            for i, value in zip(batch.tolist(), bases, strict=True):
                yield str(keys[i]), value.decode("ascii")


def resolve_ranges(
    asked: Sequence[str],
    names: np.ndarray,
    lengths: np.ndarray,
    *,
    what: str,
    uri: object,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Where each sequence or range of *asked* lies: a name of *names*, its
    every base, or ``name:start-end``, its bases from *start*, counted from 0,
    to *end*, excluded -- as BED, cooler and ``dump --range`` count them,
    ``1k`` and ``1,000`` read as cooler reads them, ``name:start-`` to the end.
    A text that is a name is that sequence, whatever it holds.

    Args:
        asked: The names and ranges.
        names: The names of the sequences, by row (unique).
        lengths: Their lengths.
        what: What they are, for an error: ``contigs``.
        uri: The map, for an error.

    Returns:
        The row, the first base and the end of each, and whether it names a
        whole sequence.

    Raises:
        KeyError: If a name is none of *names*.
        ValueError: If a range cannot be read, is empty or passes the end of
            its sequence.
    """
    from cooler.util import parse_region_string

    index = pd.Index(names)
    rows = index.get_indexer(list(asked)).astype(np.int64)
    whole = rows >= 0
    starts = np.zeros(len(rows), dtype=np.int64)
    ends = np.zeros(len(rows), dtype=np.int64)
    ends[whole] = lengths[rows[whole]]
    missing: list[str] = []
    for i in np.flatnonzero(~whole).tolist():
        text = asked[i]
        name, colon, coords = text.rpartition(":")
        row = int(index.get_indexer([name])[0]) if colon else -1
        if row < 0:
            missing.append(text)
            continue
        try:
            _, first, last = parse_region_string(f"x:{coords}")
        except ValueError as error:
            raise ValueError(
                f"Cannot read the range {text!r}: {error}. A range is "
                "name:start-end, its bases from start, counted from 0, to end, "
                "excluded (as BED counts them)."
            ) from None
        length = int(lengths[row])
        start = 0 if first is None else int(first)
        end = length if last is None else int(last)
        if end <= start:
            raise ValueError(
                f"The range {text!r} is empty: it holds the bases from start, "
                "counted from 0, to end, excluded."
            )
        if end > length:
            raise ValueError(
                f"The range {text!r} passes the end of {name}, of {length:,} bp."
            )
        rows[i], starts[i], ends[i] = row, start, end
    if missing:
        raise KeyError(f"Not {what} of {uri}: {_shown(missing)}.")
    return rows, starts, ends, whole


def _batches(rows: np.ndarray, lengths: np.ndarray) -> list[np.ndarray]:
    """*rows* cut into consecutive batches of about :data:`_BATCH_BASES`
    bases (a longer contig alone in its own)."""
    if not len(rows):
        return []
    total = np.cumsum(lengths[rows])
    cuts = np.flatnonzero(np.diff(total // _BATCH_BASES)) + 1
    return np.split(rows, cuts)


def read_sequences(mc: MetaCooler, grp: h5py.Group) -> Sequences:
    """The :class:`Sequences` of the map *mc*, its group *grp* open."""
    node = grp[SEQUENCES_GROUP]
    table = node[SEQUENCE_CONTIGS]
    contigs = pd.DataFrame(
        {
            "contig": link_end_names(grp, LINK_END_CONTIGS).astype(object),
            "length": np.asarray(table["length"][()], dtype=np.int64),
            "md5": np.asarray(_decode_text(table["md5"][()]), dtype=object),
        }
    )
    return Sequences(mc, contigs, has_sequence_bases(node))


@dataclass(frozen=True)
class _Index:
    """What a ``/sequences`` group that holds the bases says of them but the
    bases: read once, for every read of ``packed``."""

    lengths: np.ndarray
    offsets: np.ndarray
    #: The runs of N, and of lower case: their starts and ends.
    n_runs: tuple[np.ndarray, np.ndarray]
    mask_runs: tuple[np.ndarray, np.ndarray]
    #: Every other symbol: position and byte.
    positions: np.ndarray
    symbols: np.ndarray


def _read_index(node: h5py.Group) -> _Index:
    """The :class:`_Index` of a ``/sequences`` group that holds the bases."""
    table = node[SEQUENCE_CONTIGS]
    exceptions = node[SEQUENCE_EXCEPTIONS]
    return _Index(
        lengths=np.asarray(table["length"][()], dtype=np.int64),
        offsets=np.asarray(table[SEQUENCE_OFFSET][()], dtype=np.int64),
        n_runs=_read_runs(node[SEQUENCE_NBLOCKS]),
        mask_runs=_read_runs(node[SEQUENCE_MASKBLOCKS]),
        positions=np.asarray(exceptions["position"][()], dtype=np.int64),
        symbols=np.frombuffer(
            np.ascontiguousarray(exceptions["symbol"][()]).tobytes(), dtype=np.uint8
        ),
    )


class _Reader:
    """Reads the bases of contigs from an open ``/sequences`` group that
    holds them: ``packed`` in spans, with the group's :class:`_Index`."""

    def __init__(self, node: h5py.Group, index: _Index | None = None) -> None:
        index = _read_index(node) if index is None else index
        self.lengths = index.lengths
        self.offsets = index.offsets
        self.packed = node[SEQUENCE_PACKED]
        self.n_runs = index.n_runs
        self.mask_runs = index.mask_runs
        self.positions = index.positions
        self.symbols = index.symbols

    def bases(self, rows: np.ndarray) -> list[bytes]:
        """The bases of the contigs of *rows* (rows of the table), in that
        order."""
        rows = np.asarray(rows, dtype=np.int64)
        return self.regions(rows, np.zeros_like(rows), self.lengths[rows])

    def regions(
        self, rows: np.ndarray, starts: np.ndarray, ends: np.ndarray
    ) -> list[bytes]:
        """The bases of regions of contigs, in that order: of the contig of
        each row of *rows*, from its base *starts* (from 0) to *ends*
        (excluded), which must lie within it."""
        rows = np.asarray(rows, dtype=np.int64)
        starts = np.asarray(starts, dtype=np.int64)
        ends = np.asarray(ends, dtype=np.int64)
        offsets = self.offsets[rows]
        out: list[bytes] = [b""] * len(rows)
        spans = self._spans(offsets + starts // 4, offsets + (ends + 3) // 4)
        for members, first, last in spans:
            decoded = self._decode(first, last)
            for i in members.tolist():
                at = 4 * int(offsets[i] - first) + int(starts[i])
                out[i] = decoded[at : at + int(ends[i] - starts[i])].tobytes()
        return out

    def _spans(
        self, first: np.ndarray, last: np.ndarray
    ) -> list[tuple[np.ndarray, int, int]]:
        """The spans of ``packed`` that hold the bytes ``first:last`` of each
        region: the positions of the regions of each span, and its first byte
        and the one past its last. Regions less than :data:`_GAP` bytes apart
        are read in one span, of :data:`_SPAN_BYTES` or so."""
        if not len(first):
            return []
        order = np.argsort(first, kind="stable")
        begin = first[order]
        end = np.maximum.accumulate(last[order])
        cuts = (
            np.flatnonzero(
                (begin[1:] > end[:-1] + _GAP)
                | (begin[1:] // _SPAN_BYTES != begin[:-1] // _SPAN_BYTES)
            )
            + 1
        )
        spans = []
        for members in np.split(np.arange(len(order)), cuts):
            spans.append(
                (order[members], int(begin[members[0]]), int(end[members[-1]]))
            )
        return spans

    def _decode(self, first: int, last: int) -> np.ndarray:
        """The bases of the bytes ``first:last`` of ``packed``, as bytes: the
        code's, the runs of N, the other symbols and the lower case."""
        bases = _DECODE[self.packed[first:last]].ravel()
        start = 4 * first
        covered = _covered(self.n_runs, start, len(bases))
        if covered is not None:
            bases[covered] = _N
        low, high = np.searchsorted(self.positions, [start, start + len(bases)])
        bases[self.positions[low:high] - start] = self.symbols[low:high]
        covered = _covered(self.mask_runs, start, len(bases))
        if covered is not None:
            letters = covered & (bases >= ord("A")) & (bases <= ord("Z"))
            bases[letters] += 32
        return bases


def _read_runs(table: h5py.Group) -> tuple[np.ndarray, np.ndarray]:
    """The starts and the ends of the runs of a table of runs."""
    start = np.asarray(table["start"][()], dtype=np.int64)
    return start, start + np.asarray(table["length"][()], dtype=np.int64)


def _covered(
    runs: tuple[np.ndarray, np.ndarray], start: int, size: int
) -> np.ndarray | None:
    """Which of the positions ``start:start + size`` the *runs* cover, or
    ``None`` for none of them. The runs are sorted and do not overlap, so
    their ends are sorted too."""
    starts, ends = runs
    low = int(np.searchsorted(ends, start, side="right"))
    high = int(np.searchsorted(starts, start + size, side="left"))
    if low >= high:
        return None
    edges = np.zeros(size + 1, dtype=np.int8)
    edges[np.clip(starts[low:high] - start, 0, size)] += 1
    edges[np.clip(ends[low:high] - start, 0, size)] -= 1
    return np.cumsum(edges[:-1], dtype=np.int8) > 0


# ----------------------------------------------------------------------
# Encoding
# ----------------------------------------------------------------------
@dataclass(frozen=True)
class _Encoded:
    """A batch of contigs, packed, each from a byte boundary: what each
    contig of it adds to the group, its positions counted from the first
    base of the batch's first contig."""

    packed: np.ndarray
    #: The bases of the batch, in upper case, each contig's from its start
    #: (its md5 is theirs), and its number of bases.
    upper: np.ndarray
    starts: np.ndarray
    lengths: np.ndarray
    #: The runs of N, and of lower case: start and length.
    n_runs: tuple[np.ndarray, np.ndarray]
    mask_runs: tuple[np.ndarray, np.ndarray]
    #: Every other symbol: position and byte.
    positions: np.ndarray
    symbols: np.ndarray
    #: The contigs (positions in the batch) whose bases hold a byte that is
    #: none of a sequence's, and the first such byte of each.
    wrong: list[tuple[int, int]]

    def upper_of(self, i: int) -> np.ndarray:
        """The upper-case bases of the contig *i* of the batch."""
        at = int(self.starts[i])
        return self.upper[at : at + int(self.lengths[i])]

    def digest(self, i: int) -> bytes:
        """The md5 of the upper-case bases of the contig *i*, in
        hexadecimal."""
        return hashlib.md5(self.upper_of(i)).hexdigest().encode()

    @property
    def md5(self) -> list[bytes]:
        """The md5 of each contig's upper-case bases, in hexadecimal."""
        return [self.digest(i) for i in range(len(self.lengths))]


def _encode(pieces: Sequence[bytes], *, symbols_as_n: bool = False) -> _Encoded:
    """Pack the bases of *pieces*, each from a byte boundary, as
    docs/format.md#sequences says.

    Two lookups classify every byte, its code and what it says besides
    (:data:`_FLAGS`); the runs and the exceptions are found among the bytes
    that say something besides, which an assembly of upper-case bases alone
    has none of.

    Args:
        pieces: The bases of each contig, every whitespace removed.
        symbols_as_n: Make every symbol but the bases the code packs and N an
            N, as a ``.2bit`` file has it, instead of an exception.
    """
    lengths = np.fromiter(map(len, pieces), dtype=np.int64, count=len(pieces))
    padded = (lengths + 3) // 4 * 4
    starts = np.zeros(len(pieces), dtype=np.int64)
    np.cumsum(padded[:-1], out=starts[1:])
    buffer = np.full(int(padded.sum()), ord("T"), dtype=np.uint8)
    for piece, at in zip(pieces, starts.tolist(), strict=True):
        buffer[at : at + len(piece)] = np.frombuffer(piece, dtype=np.uint8)
    quads = _CODE[buffer].reshape(-1, 4)
    packed = (quads[:, 0] << 6) | (quads[:, 1] << 4) | (quads[:, 2] << 2) | quads[:, 3]
    flagged = np.flatnonzero(_FLAGS[buffer])
    flags = _FLAGS[buffer[flagged]]
    wrong: list[tuple[int, int]] = []
    if np.any(flags & _WRONG):
        bad = flagged[(flags & _WRONG) != 0]
        owner, first = np.unique(
            np.searchsorted(starts, bad, side="right") - 1, return_index=True
        )
        wrong = [
            (int(piece), int(buffer[bad[i]]))
            for piece, i in zip(owner.tolist(), first.tolist(), strict=True)
        ]
    lower = flagged[(flags & _LOWER) != 0]
    upper = buffer
    if len(lower):
        upper = buffer.copy()
        upper[lower] -= 32
    n_flags = _IS_N | _SYMBOL if symbols_as_n else _IS_N
    symbols = np.empty(0, dtype=np.int64)
    if not symbols_as_n:
        symbols = flagged[(flags & _SYMBOL) != 0]
    return _Encoded(
        packed=packed,
        upper=upper,
        starts=starts,
        lengths=lengths,
        n_runs=_runs(flagged[(flags & n_flags) != 0], starts),
        mask_runs=_runs(lower, starts),
        positions=symbols,
        symbols=upper[symbols],
        wrong=wrong,
    )


def _runs(positions: np.ndarray, starts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The starts and lengths of the runs of consecutive *positions*, cut
    where a contig starts (*starts*): each run lies within one contig."""
    if not len(positions):
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
    owner = np.searchsorted(starts, positions, side="right")
    cuts = np.flatnonzero((np.diff(positions) != 1) | (np.diff(owner) != 0)) + 1
    first = positions[np.concatenate([[0], cuts])]
    last = positions[np.concatenate([cuts - 1, [len(positions) - 1]])]
    return first.astype(np.int64), (last - first + 1).astype(np.int64)


def merged_runs(
    start: np.ndarray, length: np.ndarray, firsts: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Runs (sorted, none overlapping), those that touch joined -- one that
    starts where the one before it ends --, but at the first base of a
    contig (*firsts*): a run encoded in parts (:func:`_encode` cuts its runs
    where a part starts) as it is encoded whole."""
    if len(start) < 2:
        return start, length
    end = start + length
    join = (start[1:] == end[:-1]) & ~np.isin(start[1:], firsts)
    if not join.any():
        return start, length
    heads = np.flatnonzero(np.concatenate([[True], ~join]))
    lasts = np.concatenate([heads[1:] - 1, [len(start) - 1]])
    return start[heads], end[lasts] - start[heads]


def _store(
    node: h5py.Group,
    names: np.ndarray,
    lengths: np.ndarray,
    bases: Iterable[bytes | Iterable[bytes]],
    *,
    keep_bases: bool,
    source: str,
) -> None:
    """Write the tables of a ``/sequences`` group into the empty *node*.

    The bases are encoded in batches of about :data:`_BATCH_BASES`, a contig
    longer than that given in parts encoded a batch at a time: each part, but
    its last, cut at a multiple of four bases, so that it starts at a byte of
    ``packed``; its md5 summed over them, its runs joined where they were cut.

    Args:
        node: The group, empty.
        names: The map's contig names, by row.
        lengths: Their lengths in the map.
        bases: The bases of each contig, by row, every whitespace removed:
            ``bytes``, or the parts they are made of, in order, of any size
            (``binnify --level genome`` joins the bases of each genome).
        keep_bases: Store the bases; ``False`` for their md5s alone.
        source: What *bases* were read from, for an error.

    Raises:
        ValueError: If a contig has another number of bases than its length
            in the map, or a byte that is none of a sequence's.
    """
    n = len(lengths)
    nbytes = (lengths + 3) // 4
    offsets = np.zeros(n, dtype=np.int64)
    if n:
        np.cumsum(nbytes[:-1], out=offsets[1:])
    total = int(nbytes.sum())
    md5 = np.empty(n, dtype="S32")
    packed = None
    if keep_bases:
        # Stored as it is: the bases are packed four to a byte already, and
        # gzip would save 3% of them for a second per 170 Mbp written, and a
        # third of one per read of them all.
        packed = node.create_dataset(SEQUENCE_PACKED, shape=(total,), dtype=np.uint8)
    found: dict[str, list[np.ndarray]] = {
        key: [] for key in ("n_start", "n_length", "m_start", "m_length", "pos", "sym")
    }
    other_length: list[int] = []
    other_bytes: dict[int, str] = {}
    # The batch: pieces of consecutive contigs, each the bases of one from a
    # byte of packed on -- the byte the batch starts at, and the one past it.
    batch: list[bytes] = []
    owners: list[int] = []
    # Whether a piece holds every base of its contig, or the last ones.
    whole: list[bool] = []
    last: list[bool] = []
    span = [0, 0]
    size = 0
    # The md5 of each contig given in parts, over its parts encoded so far.
    digests: dict[int, Any] = {}

    def flush() -> None:
        nonlocal size
        if not batch:
            return
        encoded = _encode(batch)
        for i, row in enumerate(owners):
            if whole[i]:
                md5[row] = encoded.digest(i)
            elif row in digests:
                digests[row].update(encoded.upper_of(i))
                if last[i]:
                    md5[row] = digests.pop(row).hexdigest().encode()
        for piece, byte in encoded.wrong:
            row = owners[piece]
            other_bytes.setdefault(row, f"{names[row]} ({bytes([byte])!r})")
        if packed is not None and not other_bytes and not other_length:
            at = span[0]
            packed[at : at + len(encoded.packed)] = encoded.packed
            origin = 4 * at
            found["n_start"].append(encoded.n_runs[0] + origin)
            found["n_length"].append(encoded.n_runs[1])
            found["m_start"].append(encoded.mask_runs[0] + origin)
            found["m_length"].append(encoded.mask_runs[1])
            found["pos"].append(encoded.positions + origin)
            found["sym"].append(encoded.symbols)
        batch.clear()
        owners.clear()
        whole.clear()
        last.clear()
        size = 0

    def add(row: int, piece: bytes, first: int, *, entire: bool, end: bool) -> None:
        """Add the bases *piece* of the contig *row*, from its base *first*
        (a multiple of 4) on."""
        nonlocal size
        at = int(offsets[row]) + first // 4
        if batch and at != span[1]:
            flush()
        if not batch:
            span[0] = at
        span[1] = at + (len(piece) + 3) // 4
        batch.append(piece)
        owners.append(row)
        whole.append(entire)
        last.append(end)
        size += len(piece)
        if size >= _BATCH_BASES:
            flush()

    counted = np.full(n, -1, dtype=np.int64)
    for row, given in enumerate(bases):
        if isinstance(given, (bytes, bytearray)):
            counted[row] = len(given)
            if len(given) == lengths[row]:
                add(row, bytes(given), 0, entire=True, end=True)
            else:
                other_length.append(row)
            continue
        # A contig in parts: cut into pieces of a batch or so, each a
        # multiple of 4 bases but the last, which holds one at least.
        count, first, held = 0, 0, []
        kept = 0
        for part in given:
            count += len(part)
            if count > lengths[row]:
                continue  # counted for the error, no longer stored
            held.append(part)
            kept += len(part)
            if kept >= _BATCH_BASES:
                data = b"".join(held)
                cut = (len(data) - 1) // 4 * 4
                if cut:
                    if not first:
                        digests[row] = hashlib.md5()
                    add(row, data[:cut], first, entire=False, end=False)
                    first += cut
                    data = data[cut:]
                held, kept = [data], len(data)
        counted[row] = count
        if count != lengths[row]:
            other_length.append(row)
            digests.pop(row, None)
            continue
        add(row, b"".join(held), first, entire=not first, end=True)
    flush()
    _check_bases(counted.tolist(), names, lengths, source)
    if other_bytes:
        raise ValueError(
            f"{len(other_bytes)} contig(s) of {source} hold a byte that is no "
            f"base, N or printable symbol: {_shown(list(other_bytes.values()))}."
        )
    table = node.create_group(SEQUENCE_CONTIGS, track_order=True)
    write_column(table, "length", lengths, np.int64)
    write_column(table, "md5", md5, "S32")
    if not keep_bases:
        return
    write_column(table, SEQUENCE_OFFSET, offsets, np.int64)

    def joined(key: str, dtype: str | type) -> np.ndarray:
        parts = found[key]
        return np.concatenate(parts).astype(dtype) if parts else np.empty(0, dtype)

    firsts = 4 * offsets
    for name, start, length in (
        (SEQUENCE_NBLOCKS, "n_start", "n_length"),
        (SEQUENCE_MASKBLOCKS, "m_start", "m_length"),
    ):
        starts, sizes = merged_runs(
            joined(start, np.int64), joined(length, np.int64), firsts
        )
        runs = node.create_group(name, track_order=True)
        write_column(runs, "start", starts, np.int64)
        write_column(runs, "length", sizes, np.int64)
    exceptions = node.create_group(SEQUENCE_EXCEPTIONS, track_order=True)
    write_column(exceptions, "position", joined("pos", np.int64), np.int64)
    write_column(exceptions, "symbol", joined("sym", np.uint8).view("S1"), "S1")


def _check_bases(
    found: Iterable[int], names: np.ndarray, lengths: np.ndarray, source: str
) -> None:
    """Refuse an assembly that gives a contig another number of bases (*found*,
    by row) than its length in the map."""
    other = [
        f"{name} ({bases} bases in {source}, {length} in the map)"
        for name, bases, length in zip(
            names.tolist(), found, lengths.tolist(), strict=True
        )
        if bases != length
    ]
    if other:
        raise ValueError(
            f"{len(other)} contig(s) have another number of bases in {source} "
            "than their length in the map, so it is not the assembly the map "
            f"was made from: {_shown(other)}."
        )


def store_sequences(
    grp: h5py.Group,
    fasta: str | Path,
    *,
    bases: bool = True,
    temp_dir: str | Path | None = None,
    data: bytes | mmap.mmap | None = None,
) -> None:
    """Write the ``/sequences`` of a map open for writing from the assembly
    it was made from: for a writer of a new map (``create``), whose contigs
    are written already. The map must have no ``/sequences``.

    Args:
        grp: The map's group, open for writing.
        fasta: The assembly: FASTA, plain or gzip-compressed, or a pipe.
            Every contig of the map must be in it, once, with the map's
            length; it may hold others.
        bases: Store the bases; ``False`` for the md5 of each contig alone.
        temp_dir: Where to copy a gzip-compressed or piped assembly, plain.
        data: The assembly's bytes, read already (``create`` reads its
            assembly once, for its contigs too): *fasta* then only names it.

    Raises:
        ValueError: If the assembly is not FASTA, lacks a contig of the map,
            names one twice, gives one another number of bases than its
            length in the map, or holds a byte that is no base.
    """
    from metacooler.io.assembly import _assembly, _bases, _find_records

    names = link_end_names(grp, LINK_END_CONTIGS).astype(object)
    lengths = np.asarray(grp["contigs"]["length"][()], dtype=np.int64)
    fasta = Path(fasta)
    read: contextlib.AbstractContextManager[bytes | mmap.mmap] = (
        _assembly(fasta, None if temp_dir is None else Path(temp_dir))
        if data is None
        else contextlib.nullcontext(data)
    )
    node = grp.create_group(_SCRATCH, track_order=True)
    try:
        with read as data:
            records = _find_records(data, set(names.tolist()), fasta, of="of the map")
            # Before a byte is stored: a map written anew (create) keeps no
            # dead space of a failure.
            _check_bases(
                (len(_bases(data, records[name])) for name in names.tolist()),
                names,
                lengths,
                str(fasta),
            )
            _store(
                node,
                names,
                lengths,
                (_bases(data, records[name]) for name in names.tolist()),
                keep_bases=bases,
                source=str(fasta),
            )
        node.attrs["digests"] = json.dumps(
            map_digests(grp, SEQUENCE_DIGESTS), sort_keys=True
        )
        # Checked before it is named /sequences, with errors that name it.
        _check_sequences_structure(node)
        _check_sequences(node, lengths)
        grp.move(_SCRATCH, SEQUENCES_GROUP)
    finally:
        # A failure leaves no scratch group in the map written.
        if _SCRATCH in grp:
            del grp[_SCRATCH]
    logger.info(
        "Stored the %s of %d contig(s), %s bp, from %s.",
        "sequences" if bases else "md5 digests of the sequences",
        len(names),
        f"{int(lengths.sum()):,}",
        fasta,
    )


def write_sequences(
    uri: str | Path,
    fasta: str | Path,
    *,
    bases: bool = True,
    temp_dir: str | Path | None = None,
    commands: Sequence[str] = (),
    source: MetaCooler | None = None,
) -> None:
    """Store the sequences of a map's contigs, in place, from the assembly
    the map was made from.

    They replace the map's sequences, if any. The map is checked in full
    first, under its lock; then written anew, all but its sequences copied as
    they are, beside it (see :mod:`metacooler.io.staging`), the sequences
    stored, checked, and the new map, validated in full, replaces it: a
    failure leaves the map as it was, and no byte of sequences replaced is
    left in the map.

    Args:
        uri: A ``.metacool`` path, or an entry of an ``.mmetacool``
            (``file.mmetacool::entries/<name>``).
        fasta: The assembly: FASTA, plain or gzip-compressed (gzip or
            bgzip), or a pipe. Every contig of the map must be in it, once,
            with as many bases as its length in the map; it may hold others,
            which are not stored.
        bases: Store the bases; ``False`` for the md5 of each contig alone,
            which names the assembly without holding it.
        temp_dir: Where to copy a gzip-compressed or piped assembly, plain
            (default: the system temporary directory).
        commands: Command lines to append to ``metadata["commands"]``.
        source: The map, as opened to plan this: refused
            (``MapChangedError``) if its file changed since.

    Raises:
        ValueError: If the assembly is not FASTA, lacks a contig of the map,
            names one twice, gives one another number of bases than its
            length in the map, or holds a byte that is no base, N or
            printable symbol.
    """
    from metacooler.api import MetaCooler
    from metacooler.io.staging import copy_fresh, in_session, lock, staged_inplace

    path, key = _map_group(uri)
    with lock(path):
        mc = MetaCooler(uri)
        if not in_session(uri):
            validate(uri)
        planned = [mc] if source is None else [mc, source]
        with staged_inplace(uri, planned=planned, copy=False, touches=()) as staged:
            copy_fresh(path, staged, without=[_path_in(key)])
            with h5py.File(staged, "r+") as f:
                grp = f[key] if key else f
                store_sequences(grp, fasta, bases=bases, temp_dir=temp_dir)
                if commands:
                    metadata = read_metadata(grp)
                    append_history(metadata, "commands", commands)
                    write_metadata(grp, metadata)


def _path_in(key: str) -> str:
    """The path of ``/sequences`` in the file of the map whose group is *key*."""
    return f"{key}/{SEQUENCES_GROUP}" if key else SEQUENCES_GROUP


def drop_sequences(uri: str | Path) -> bool:
    """Remove the sequences of a map's contigs, in place.

    The map is written anew, all but its sequences copied as they are, beside
    it, under its lock (see :mod:`metacooler.io.staging`), and replaces it: no
    byte of the sequences is left in the file, as a deletion would leave one,
    as space the file no longer uses. A map without them is not written.

    Args:
        uri: A ``.metacool`` path, or an ``.mmetacool`` entry URI.

    Returns:
        Whether the map had them.

    Raises:
        KeyError: If *uri* is a ``.mmetacool`` collection or names no entry
            of one, as :class:`~metacooler.api.MetaCooler` raises.
        ValueError: If *uri* is not a ``.metacool`` map (a plain cooler).
    """
    from metacooler.api import MetaCooler
    from metacooler.io.staging import copy_fresh, lock, staged_inplace

    path, key = _map_group(uri)
    with lock(path):
        # Resolves the URI without checking the map: drop_sequences is what
        # removes sequences that keep it from validating.
        mc = MetaCooler(uri, validate=False)
        if not is_metacooler(uri):
            raise ValueError(
                f"{uri} is not a .metacool map: its 'sequences' group, if any, is "
                "not metacooler's, and is left alone."
            )
        with mc.open() as grp:
            if SEQUENCES_GROUP not in grp:
                return False
        with staged_inplace(uri, planned=mc, copy=False, touches=()) as staged:
            copy_fresh(path, staged, without=[_path_in(key)])
    return True


# ----------------------------------------------------------------------
# What the writers carry, renumber or drop
# ----------------------------------------------------------------------
def warn_sequences_not_carried(uri: str | Path, output: str | Path, why: str) -> None:
    """Say that the sequences of *uri* are not in *output*, and why."""
    logger.warning(
        "The sequences of the contigs of %s are not carried to %s: %s. %s.",
        uri,
        output,
        why,
        _RESTORE,
    )


def carry_sequences(
    source: h5py.Group,
    target: h5py.Group,
    *,
    contig_map: np.ndarray | None = None,
) -> bool:
    """Carry a map's sequences into a map made from it, of its contigs.

    Copied as they are -- the bases as stored --, their rows renumbered when
    *contig_map* moves the contigs. They are dropped, with a warning, when
    they no longer match the source (see :mod:`metacooler.io.unmatched`), or
    when *target* has not the source's contigs, each in one row. The new
    map's contigs must be written already.

    Args:
        source: The source map's group (the file root for a ``.metacool``).
        target: The new map's group, which must not hold ``/sequences``.
        contig_map: The row in *target* of each source contig; ``None`` for
            the same contigs, row for row.

    Returns:
        Whether *target* holds sequences.

    Raises:
        MetaCoolerFormatError: If the sequences of the source cannot be read.
    """
    node = source.get(SEQUENCES_GROUP)
    if not isinstance(node, h5py.Group):
        return False
    digests = sequence_digests(node)
    if dropped_unmatched(source, SEQUENCES_GROUP, digests):
        return False
    n_source = len(node[SEQUENCE_CONTIGS]["length"])
    n_target = len(target["contigs"]["name"])
    move = None if contig_map is None else np.asarray(contig_map, dtype=np.int64)
    if move is None:
        same = digests[LINK_END_CONTIGS] == link_end_digest(target, LINK_END_CONTIGS)
    else:
        same = len(move) == n_source == n_target and np.array_equal(
            np.sort(move), np.arange(n_target)
        )
    if not same:
        logger.warning(
            "Dropped the sequences of the contigs: the map written does not have "
            "the contigs they are of, each in one row. %s.",
            _RESTORE,
        )
        return False
    if move is None or np.array_equal(move, np.arange(n_target)):
        source.file.copy(node, target, name=SEQUENCES_GROUP)
    else:
        # The bases stay where they are in packed: each contig's row, its
        # offset with the rest, moves.
        carried = target.create_group(SEQUENCES_GROUP, track_order=True)
        _copy_attrs(node, carried)
        for name, member in node.items():
            if name != SEQUENCE_CONTIGS:
                source.file.copy(member, carried, name=name)
                continue
            table = carried.create_group(name, track_order=True)
            _copy_attrs(member, table)
            for column, values in member.items():
                moved = np.empty_like(values[()])
                moved[move] = values[()]
                write_column(table, column, moved, values.dtype)
                _copy_attrs(values, table[column])
    target[SEQUENCES_GROUP].attrs["digests"] = json.dumps(
        map_digests(target, SEQUENCE_DIGESTS), sort_keys=True
    )
    return True


def _copy_attrs(source: h5py.HLObject, target: h5py.HLObject) -> None:
    """Copy the attributes of *source* to *target*, each of its type."""
    for name in source.attrs:
        target.attrs.create(
            name, source.attrs[name], dtype=source.attrs.get_id(name).dtype
        )


def sequences_digest(grp: h5py.Group) -> str:
    """A digest of the sequences of a map's contigs, of their md5s by row, to
    compare two maps of the same contigs (``merge``): empty for a map without
    them, or whose sequences no longer match it."""
    node = grp.get(SEQUENCES_GROUP)
    if not isinstance(node, h5py.Group) or changed_ends(grp, sequence_digests(node)):
        return ""
    md5 = np.ascontiguousarray(node[SEQUENCE_CONTIGS]["md5"][()])
    return hashlib.sha256(md5.astype("S32").tobytes()).hexdigest()


# ----------------------------------------------------------------------
# Checking
# ----------------------------------------------------------------------
def sequence_problems(path: str | Path, group: str = "") -> list[str] | None:
    """What is wrong with the bases a map holds: the contigs whose bases do
    not have the md5 the map records (``metacooler check --deep``).

    Args:
        path: The map's file.
        group: The map's group in it (``entries/<name>``; the root without).

    Returns:
        A sentence per problem, none for bases that match their md5s; ``None``
        for a map that holds no bases, or whose sequences no longer match it
        (``check`` names those).
    """
    key = group.strip("/")
    with h5py.File(path, "r") as f:
        grp = f[key] if key else f
        node = grp.get(SEQUENCES_GROUP)
        if (
            not isinstance(node, h5py.Group)
            or not has_sequence_bases(node)
            or changed_ends(grp, sequence_digests(node))
        ):
            return None
        names = link_end_names(grp, LINK_END_CONTIGS)
        expected = np.asarray(node[SEQUENCE_CONTIGS]["md5"][()])
        reader = _Reader(node)
        wrong = []
        for batch in _batches(np.arange(len(names)), reader.lengths):
            for row, bases in zip(batch.tolist(), reader.bases(batch), strict=True):
                if hashlib.md5(bases.upper()).hexdigest().encode() != expected[row]:
                    wrong.append(str(names[row]))
    if not wrong:
        return []
    return [
        f"{len(wrong)} contig(s) of /sequences have bases whose md5 is not the "
        f"one recorded: {_shown(wrong)}. Store them again from the assembly "
        "(metacooler sequences add)."
    ]


def check_assembly(
    uri: str | Path, fasta: str | Path, *, temp_dir: str | Path | None = None
) -> list[str]:
    """The contigs of a map whose bases in *fasta* are not those the map
    records: their md5 is not the map's (``metacooler sequences check
    --fasta``).

    Raises:
        ValueError: If the map has no sequences, or *fasta* is not FASTA,
            lacks a contig of the map, or names one twice.
    """
    from metacooler.api import MetaCooler
    from metacooler.io.assembly import _assembly, _bases, _find_records

    mc = MetaCooler(uri)
    sequences = mc.sequences
    if sequences is None:
        raise ValueError(
            f"{mc.uri} holds no sequences of its contigs to check {fasta} against. "
            f"{_RESTORE}."
        )
    table = sequences.contigs
    fasta = Path(fasta)
    wrong = []
    with _assembly(fasta, None if temp_dir is None else Path(temp_dir)) as data:
        records = _find_records(data, set(table["contig"]), fasta, of="of the map")
        for name, md5 in zip(table["contig"], table["md5"], strict=True):
            bases = _bases(data, records[name])
            if hashlib.md5(bases.upper()).hexdigest() != md5:
                wrong.append(str(name))
    return wrong


def check_records(
    data: bytes | mmap.mmap,
    records: dict,
    names: np.ndarray,
    md5: np.ndarray,
    fasta: Path,
    uri: str,
) -> None:
    """Refuse an assembly whose bases are not those of the map's contigs, as
    their md5s record (``metacooler sequences export --fasta`` on a map that
    holds them)."""
    from metacooler.io.assembly import _bases

    wrong = [
        str(name)
        for name, value in zip(names.tolist(), md5.tolist(), strict=True)
        if hashlib.md5(_bases(data, records[name]).upper()).hexdigest() != value
    ]
    if wrong:
        raise ValueError(
            f"{len(wrong)} contig(s) have other bases in {fasta} than those of "
            f"{uri}, as their md5s record, so it is not the assembly of this map: "
            f"{_shown(wrong)}."
        )


# ----------------------------------------------------------------------
# Reading the bases for a writer
# ----------------------------------------------------------------------
class StoredBases:
    """The bases of a map's contigs, read from its ``/sequences`` group a
    batch at a time: what :func:`metacooler.io.export.export_sequences`
    writes from when it is given no assembly. Use it as a context manager:
    the map's file is open meanwhile.
    """

    def __init__(self, mc: MetaCooler) -> None:
        self._mc = mc
        self._open = contextlib.ExitStack()
        self._reader: _Reader | None = None

    def __enter__(self) -> StoredBases:
        grp = self._open.enter_context(self._mc.open())
        self._reader = _Reader(grp[SEQUENCES_GROUP])
        return self

    def __exit__(self, *exc: object) -> None:
        self._reader = None
        self._open.close()

    def regions(
        self, rows: np.ndarray, starts: np.ndarray, ends: np.ndarray
    ) -> list[bytes]:
        """The bases of regions of contigs, read at once: of the contig of
        each row of *rows*, from its base *starts* to *ends*, excluded."""
        assert self._reader is not None
        return self._reader.regions(rows, starts, ends)


def store_ligated_sequences(
    source: h5py.Group,
    target: h5py.Group,
    members: Sequence[np.ndarray],
    *,
    uri: str | Path,
    output: str | Path,
) -> bool:
    """Store the sequences of a map whose contigs each join contigs of the
    map it was made from (``binnify --level genome``): the bases of each
    contig of *target* are those of its *members*, one after the other, with
    nothing between them.

    They are computed from the bases the source holds: none are stored, with
    a warning, when it holds their md5s alone, and none when its sequences no
    longer match it (see :mod:`metacooler.io.unmatched`). The new map's
    contigs must be written already.

    Args:
        source: The source map's group (the file root for a ``.metacool``).
        target: The new map's group, which must not hold ``/sequences``.
        members: For each contig of *target*, by row, the rows of the source
            contigs it joins, in order.
        uri: The source map, for a warning.
        output: The new map, for a warning.

    Returns:
        Whether *target* holds sequences.
    """
    node = source.get(SEQUENCES_GROUP)
    if not isinstance(node, h5py.Group):
        return False
    if dropped_unmatched(source, SEQUENCES_GROUP, sequence_digests(node)):
        return False
    if not has_sequence_bases(node):
        warn_sequences_not_carried(
            uri,
            output,
            "it holds the md5s of its contigs alone, from which those of the "
            "contigs joined cannot be computed",
        )
        return False
    reader = _Reader(node)
    names = link_end_names(target, LINK_END_CONTIGS).astype(object)
    lengths = np.asarray(target["contigs"]["length"][()], dtype=np.int64)

    def joined(rows: np.ndarray) -> Iterator[bytes]:
        for batch in _batches(np.asarray(rows, dtype=np.int64), reader.lengths):
            yield from reader.bases(batch)

    scratch = target.create_group(_SCRATCH, track_order=True)
    try:
        _store(
            scratch,
            names,
            lengths,
            (joined(rows) for rows in members),
            keep_bases=True,
            source=str(uri),
        )
        scratch.attrs["digests"] = json.dumps(
            map_digests(target, SEQUENCE_DIGESTS), sort_keys=True
        )
        _check_sequences_structure(scratch)
        _check_sequences(scratch, lengths)
        target.move(_SCRATCH, SEQUENCES_GROUP)
    finally:
        if _SCRATCH in target:
            del target[_SCRATCH]
    return True
