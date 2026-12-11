"""Writing the sequences of a map: ``metacooler sequences export``.

One writer for every sequence a map knows of: its contigs, whole or a range
of one (``name:start-end``, from 0, the end excluded, as BED, cooler and
``dump --range`` count); the loci of a BED file, reverse-complemented on its
``-`` strand; its scaffolds, whole or a range of one; and its genomes, or the
clusters of a clustering round, each as its contigs (layout ``contigs``), as
one record of its contigs joined by N (``stitched``), or as its scaffolds then
what no scaffold holds of its contigs (``scaffolds``). They go to one FASTA or
``.2bit`` file, to the standard output, or to a file per genome or cluster
(``split``).

The bases are those the map stores (``/sequences``, see
:mod:`metacooler.io.sequences`), or those of the assembly it was made from
(``fasta``), checked first to be the map's: each contig of the map's length
and, when the map records them, of its md5. A whole contig is copied from the
assembly as it is there, its header line and its line breaks included.

Each record is planned first, in the order written, as pieces: a run of N,
then the bases of a contig from one base to another, as they are or
reverse-complemented. The pieces are read a batch of about 16 Mbp at a time,
a longer one cut into parts, so that a record of any length is written with a
batch in memory (a ``.2bit`` record holds its packed bases, a quarter of
them).
"""

from __future__ import annotations

import contextlib
import gzip
import logging
import os
import struct
import sys
import tempfile
from collections import Counter
from collections.abc import Callable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, BinaryIO, NoReturn

import numpy as np
import pandas as pd

from metacooler.io._utils import (
    check_output_path,
    clusters_filter_frame,
    contigs_filter_frame,
    genomes_filter_frame,
    resolve_contig_selection,
    with_filtered_stats,
)
from metacooler.io.staging import _umask
from metacooler.qc import UNBINNED_GENOME, unbinned_genome_id

if TYPE_CHECKING:
    import mmap

    from metacooler.api import MetaCooler
    from metacooler.filters import Filter
    from metacooler.io.assembly import _Record
    from metacooler.io.scaffolds import Scaffolds
    from metacooler.io.sequences import StoredBases, _Encoded

logger = logging.getLogger("metacooler")

#: The width of the sequence lines of a record written from bases.
LINE_WIDTH = 80
#: The number of N between two contigs of a stitched record, by default.
DEFAULT_SPACER = 100
#: What separates a record's genome or cluster from its name (``prefix``).
PREFIX_SEPARATOR = "|"
#: How the contigs of a genome or a cluster are written.
LAYOUTS = ("contigs", "stitched", "scaffolds")
#: The formats written, and the extension of each one's files.
SUFFIXES = {"fasta": ".fa", "2bit": ".2bit"}
#: What follows the name of a circular scaffold on its header line.
CIRCULAR = " [topology=circular]"
#: The bases read, and encoded, at once: a piece longer than that is cut.
_BATCH_BASES = 1 << 24
#: The complement of each base (IUPAC codes too), for a piece written
#: reverse-complemented.
_COMPLEMENT = bytes.maketrans(
    b"ACGTUMRWSYKVHDBNacgtumrwsykvhdbn", b"TGCAAKYWSRMBDHVNtgcaakywsrmbdhvn"
)
# The header of a .2bit file: signature, version, number of sequences, and a
# reserved word (UCSC's twoBit.h), each a little-endian 32-bit integer.
_TWOBIT_SIGNATURE = 0x1A412743
_TWOBIT_LIMIT = 1 << 32
_GZIP_MAGIC = b"\x1f\x8b"
# How many names an error shows, before counting the rest.
_SHOWN = 5
# The columns of a piece of a record: the row of its contig (-1 for N
# alone), its first base and the one past its last, whether it is
# reverse-complemented, and the number of N before it.
_ROW, _START, _END, _REVERSE, _GAP = range(5)


def export_sequences(
    uri: str | Path,
    out: str | Path | BinaryIO | None = None,
    *,
    contigs: str | Sequence[str] | None = None,
    regions: str | Path | None = None,
    scaffolds: str | Sequence[str] | None = None,
    genomes: str | Sequence[str] | None = None,
    filters: str | Sequence[str] | None = None,
    round: str | None = None,
    clusters: str | Sequence[str] | None = None,
    groups: Mapping[str, Sequence[str]] | None = None,
    unbinned: bool = False,
    layout: str = "contigs",
    spacer: int | None = None,
    split: bool = False,
    prefix: bool = False,
    format: str | None = None,
    fasta: str | Path | None = None,
    temp_dir: str | Path | None = None,
    force: bool = False,
) -> int:
    """Write sequences of a map, as FASTA or ``.2bit``.

    By default, every contig of the map, in its order, each a record named
    after it. *contigs*, *scaffolds* and *regions* name the records instead,
    in the order given (contigs, then scaffolds, then regions; one given
    twice is written once): a contig or a scaffold, ``name``, or a range of
    one, ``name:start-end``, its bases from *start*, counted from 0, to
    *end*, excluded -- as BED and cooler count them --, a record named
    ``name:start-end``. *genomes* and *filters* alone select whole contigs, in
    map order: names choose, filters narrow (as ``--genomes`` and ``--filter``
    do in every command).

    With *layout*, *round*, *clusters*, *groups*, *split* or *unbinned*, the
    records are written by genome instead -- every genome but
    ``__unbinned__``, those of *genomes*, narrowed by *filters* --, or by
    cluster of *round*, or by group of *groups*: each as its contigs, in map
    order (``contigs``); as one record named after it, its contigs longest
    first (ties in map order; a group's in the order given) joined by
    *spacer* N (``stitched``); or as its scaffolds, each a record named after
    it (`` [topology=circular]`` after the name of a circular one), its
    pieces reverse-complemented where they are and its gaps N, then what no
    scaffold holds of its contigs, each contig in none whole and the rest of
    the others as ranges (``scaffolds``).

    A FASTA record is ``>name``, then its bases, 80 to a line; a whole
    contig read from the assembly is as the assembly has it. A ``.2bit`` file
    is UCSC's (version 0): it has the bases, N and the lower case, but no
    other symbol, each written as an N, nor what follows a name.

    Args:
        uri: A ``.metacool`` path, or an entry of an ``.mmetacool``
            (``file.mmetacool::entries/<name>``).
        out: The file to write, written beside it first, then renamed over
            it (its directory created if missing); with *split*, the
            directory to write ``<name>.fa`` (``.2bit``) into, created if
            missing, its other files left alone; or a binary stream to write
            to. ``None``: the standard output (FASTA).
        contigs: Contigs to write, by name, or ranges of contigs.
        regions: A BED file of the regions to write (``.gz`` too): its first
            three fields name a contig or a scaffold and the range of it, its
            sixth a strand, ``-`` written reverse-complemented; each a record
            ``name:start-end``, then ``(+)`` or ``(-)`` for a stranded one.
        scaffolds: Scaffolds to write, by name, or ranges of scaffolds.
        genomes: Genomes whose contigs to write: alone, every contig of
            theirs, in map order; by genome, those to write.
        filters: ``--filter`` expressions (see :mod:`metacooler.filters`),
            narrowing the selection; by cluster of *round*,
            ``clusters.<column>`` selects clusters, over the round's table as
            ``dump -t clusters`` prints it.
        round: A clustering round of ``/clusters`` (``mc.cluster_rounds``):
            write its clusters.
        clusters: The clusters of *round* to write, by name. Default: every
            one.
        groups: Name -> contig names: write these groups of contigs, each in
            the order given; for clusters the map does not hold yet.
        unbinned: Also write the contigs in no genome (in no cluster of
            *round*, in no group of *groups*), by genome, as
            ``__unbinned__``: as they are, in map order, never stitched.
        layout: ``contigs``, ``stitched`` or ``scaffolds``: how each genome,
            cluster or group is written.
        spacer: The number of N between two stitched contigs, with
            ``layout="stitched"`` only: :data:`DEFAULT_SPACER` by default.
        split: Write each genome, cluster or group to its own file in *out*,
            ``<name>.fa``; ``__unbinned__`` too, with *unbinned*.
        prefix: Name each record after its genome, cluster or group too,
            ``<genome>|<name>``, but a stitched record, named after it: one
            file can then hold clusters that share contigs. Of contigs,
            ranges, regions and scaffolds, the genome is their own.
        format: ``fasta`` or ``2bit``. Default: ``2bit`` for a ``.2bit``
            file, ``fasta`` for any other.
        fasta: The assembly the map was made from, to read the bases from
            instead of the map: FASTA, plain or compressed with gzip (or
            bgzip), or a pipe. Every contig written must be in it, once, with
            the map's length and, when the map records them, its md5.
        temp_dir: Where to copy a gzip-compressed or piped assembly, plain
            (created if missing). Default: the system temporary directory.
        force: Replace the files that exist. An output that is the map, the
            assembly or the regions is refused all the same.

    Returns:
        How many records were written.

    Raises:
        KeyError: If a contig, a scaffold, a genome, a round, a cluster or a
            group's contig is not one of the map.
        ValueError: If the arguments do not go together, a range is empty or
            passes the end of its sequence, a name cannot be that of a file
            or a record, two records of a file have the same name, the
            assembly is not that of the map, or, without *fasta*, the map
            holds no bases of its contigs (a
            :class:`metacooler.filters.FilterError` for a filter that does not
            apply, or keeps nothing).
        FileExistsError: If an output exists and *force* is False.
        NotADirectoryError: If *out* is a file, with *split*.
    """
    from metacooler.api import MetaCooler
    from metacooler.filters import TABLES, TABLES_WITH_CLUSTERS, parse_filters

    contigs, scaffolds = _listed(contigs), _listed(scaffolds)
    genomes, clusters = _listed(genomes), _listed(clusters)
    filters = _listed(filters)
    if layout not in LAYOUTS:
        raise ValueError(f"layout is one of {', '.join(LAYOUTS)}: got {layout!r}.")
    spacer = _spacer(spacer, layout)
    by_group = (
        layout != "contigs"
        or split
        or unbinned
        or round is not None
        or bool(clusters)
        or groups is not None
    )
    named = bool(contigs) or bool(scaffolds) or regions is not None
    if by_group and named:
        raise ValueError(
            "contigs, scaffolds and regions name the records to write: they "
            "cannot be combined with layout, round, clusters, groups, split or "
            "unbinned, which write genomes or clusters."
        )
    if clusters and round is None:
        raise ValueError("clusters names clusters of a round: give round too.")
    if round is not None and genomes:
        raise ValueError(
            f"The clusters of round {round!r} are written, not genomes: name "
            "them with clusters."
        )
    if groups is not None and (genomes or filters or round is not None):
        raise ValueError(
            "groups names the contigs to write: it cannot be combined with "
            "genomes, filters, round or clusters."
        )
    if layout == "scaffolds" and (round is not None or groups is not None):
        raise ValueError(
            "The scaffolds layout writes the scaffolds of genomes: it cannot be "
            "combined with round or groups."
        )
    parsed = parse_filters(filters, tables=TABLES_WITH_CLUSTERS if by_group else TABLES)
    if layout == "scaffolds":
        _refuse_tables(
            parsed,
            "contigs",
            "the scaffolds layout writes whole genomes: filter the genomes.",
        )
    stream = _stream_of(out, split)
    if format is None:
        format = (
            "2bit"
            if stream is None and not split and Path(str(out)).suffix.lower() == ".2bit"
            else "fasta"
        )
    if format not in SUFFIXES:
        raise ValueError(f"format must be fasta or 2bit, got {format!r}.")
    if stream is not None and format == "2bit" and not _seekable(stream):
        raise ValueError(
            "A .2bit file is written to a file, whose index is written last: "
            "give one (-o)."
        )

    mc = MetaCooler(uri)
    sequences = mc.sequences
    if fasta is None and (sequences is None or not sequences.has_bases):
        raise ValueError(
            f"{mc.uri} holds "
            + ("the md5s of its contigs alone" if sequences else "no sequences")
            + ": give the assembly it was made from (--fasta), or store its "
            "sequences in it first (metacooler sequences add)."
        )
    table = mc.contigs
    names = table["name"].to_numpy(dtype=object)
    lengths = table["length"].to_numpy(dtype=np.int64)
    inputs: list[str | Path] = [uri]
    inputs += [p for p in (fasta, regions) if p is not None]

    # The records of each file, planned.
    if by_group:
        selection, files, what = _plan_groups(
            mc,
            table,
            genomes=genomes,
            parsed=parsed,
            round=round,
            clusters=clusters,
            groups=groups,
            unbinned=unbinned,
            layout=layout,
            spacer=spacer,
            split=split,
            prefix=prefix,
        )
    else:
        selection, what = [], "contig(s)"
        files = [
            _plan_records(
                mc,
                table,
                contigs=contigs,
                scaffolds=scaffolds,
                regions=None if regions is None else Path(regions),
                genomes=genomes,
                filters=filters,
                prefix=prefix,
            )
        ]
    suffix = SUFFIXES[format]
    if split:
        assert out is not None and stream is None
        destinations: list[Path | None] = list(
            _destinations(selection, Path(str(out)), suffix, force, inputs).values()
        )
    elif stream is None:
        assert out is not None
        check_output_path(Path(str(out)), force, inputs=inputs, defer_removal=True)
        destinations = [Path(str(out))]
    else:
        destinations = [None]
    for records, destination in zip(files, destinations, strict=True):
        _check_unique(records, "the output" if destination is None else destination)

    # The bases, and the files written.
    whole, ranges = _rows_used(files)
    with contextlib.ExitStack() as stack:
        if fasta is None:
            from metacooler.io.sequences import StoredBases

            source: _Source = _Stored(stack.enter_context(StoredBases(mc)))
        else:
            source = _assembly_source(
                stack,
                mc,
                Path(fasta),
                None if temp_dir is None else Path(temp_dir),
                names,
                lengths,
                whole,
                ranges,
            )
        write = _write_fasta if format == "fasta" else _write_twobit
        plan = [
            (destination, _bind(write, records, source))
            for records, destination in zip(files, destinations, strict=True)
        ]
        if stream is not None:
            plan[0][1](stream)
            stream.flush()
        else:
            for destination in destinations:
                assert destination is not None
                destination.parent.mkdir(parents=True, exist_ok=True)
            _write_files([(d, w) for d, w in plan if d is not None])
    n_records = sum(len(records) for records in files)
    bases = sum(records.bases() for records in files)
    where = "the standard output" if stream is not None and out is None else out
    if by_group:
        written = [group for group in selection if not group.unbinned]
        logger.info(
            "Wrote %d record(s), %s bp, of %d %s%s to %s%s.",
            n_records,
            f"{bases:,}",
            len(written),
            what,
            f" and {UNBINNED_GENOME}" if len(written) < len(selection) else "",
            where,
            f" ({len(files)} {format} file(s))" if split else f" ({format})",
        )
    else:
        logger.info(
            "Wrote %d record(s), %s bp, of %s to %s (%s).",
            n_records,
            f"{bases:,}",
            mc.uri,
            where,
            format,
        )
    return n_records


def _listed(value: str | Sequence[str] | None) -> list[str]:
    """*value*, a name or names, as a list."""
    if value is None:
        return []
    if isinstance(value, str):
        return [value]
    return [str(item) for item in value]


def _spacer(spacer: int | None, layout: str) -> int:
    """The number of N between two stitched contigs, checked."""
    if spacer is None:
        return DEFAULT_SPACER
    if layout != "stitched":
        raise ValueError(
            "spacer separates stitched contigs: give layout='stitched' too."
        )
    if isinstance(spacer, bool) or not isinstance(spacer, (int, np.integer)):
        raise ValueError(f"spacer is a number of N: got {spacer!r}.")
    if spacer < 0:
        raise ValueError(f"spacer is a number of N, 0 or more: got {spacer}.")
    return int(spacer)


def _stream_of(out: str | Path | BinaryIO | None, split: bool) -> BinaryIO | None:
    """The stream *out* names: the standard output for ``None``; ``None``
    for a path."""
    if isinstance(out, (str, os.PathLike)):
        return None
    if split:
        raise ValueError(
            "split writes a file per genome or cluster into a directory: give it (-o)."
        )
    return sys.stdout.buffer if out is None else out


def _seekable(stream: BinaryIO) -> bool:
    """Whether *stream* can go back, as a ``.2bit`` file's index needs."""
    try:
        return bool(stream.seekable())
    except (AttributeError, OSError, ValueError):
        return False


def _bind(
    write: Callable[[BinaryIO, _Records, _Source], None],
    records: _Records,
    source: _Source,
) -> Callable[[BinaryIO], None]:
    """What writes *records* from *source* to a file."""
    return lambda handle: write(handle, records, source)


def _shown(items: Sequence[object]) -> str:
    """The first items, then how many more."""
    shown = ", ".join(str(item) for item in items[:_SHOWN])
    return shown + (f" and {len(items) - _SHOWN} more" if len(items) > _SHOWN else "")


# ----------------------------------------------------------------------
# Records
# ----------------------------------------------------------------------
@dataclass(frozen=True)
class _Group:
    """What one genome, cluster or group writes: its contigs (rows of
    ``/contigs``), in map order or in the caller's (``given``)."""

    name: str
    contig_ids: np.ndarray
    #: The contigs in no genome or cluster: never stitched.
    unbinned: bool = False
    #: The order is the caller's: kept when stitching too.
    given: bool = False


class _Records:
    """The records of one file, in the order written: each a name, its
    prefix (``<genome>|`` or nothing), what follows its name on its header
    line, and its pieces (rows of the :data:`_ROW` to :data:`_GAP`
    columns)."""

    def __init__(self) -> None:
        self.names: list[str] = []
        self.prefixes: list[str] = []
        self.notes: list[str] = []
        #: Whether a record is one contig, whole: copied from the assembly
        #: as it is there.
        self.copied: list[bool] = []
        #: Whether a record's pieces are ranges of their contigs, which must
        #: then hold as many bases as the map counts: a range, a region, a
        #: scaffold's piece. A whole contig, alone or stitched, is the map's
        #: whichever way its length was counted.
        self.exact: list[bool] = []
        self._counts: list[np.ndarray] = [np.empty(0, dtype=np.int64)]
        self._pieces: list[np.ndarray] = [np.empty((0, 5), dtype=np.int64)]

    def __len__(self) -> int:
        return len(self.names)

    def add(
        self,
        name: str,
        pieces: np.ndarray,
        *,
        prefix: str = "",
        note: str = "",
        exact: bool = True,
    ) -> None:
        """One record, of *pieces*: ranges of their contigs (*exact*), or
        whole contigs."""
        pieces = np.asarray(pieces, dtype=np.int64).reshape(-1, 5)
        self.names.append(name)
        self.prefixes.append(prefix)
        self.notes.append(note)
        self.copied.append(False)
        self.exact.append(exact)
        self._counts.append(np.array([len(pieces)], dtype=np.int64))
        self._pieces.append(pieces)

    def add_ranges(
        self,
        names: Sequence[str],
        rows: np.ndarray,
        starts: np.ndarray,
        ends: np.ndarray,
        *,
        reverse: np.ndarray | None = None,
        prefixes: Sequence[str] | None = None,
        whole: np.ndarray | None = None,
    ) -> None:
        """Records of a range of a contig each, a contig's bases from
        *starts* to *ends*; *whole* for those that are every base of theirs,
        as they are."""
        n = len(rows)
        zeros = np.zeros(n, dtype=np.int64)
        entire = (
            [False] * n if whole is None else np.asarray(whole, dtype=bool).tolist()
        )
        self.names.extend(str(name) for name in names)
        self.prefixes.extend([""] * n if prefixes is None else prefixes)
        self.notes.extend([""] * n)
        self.copied.extend(entire)
        self.exact.extend(not e for e in entire)
        self._counts.append(np.ones(n, dtype=np.int64))
        self._pieces.append(
            np.column_stack(
                [
                    rows,
                    starts,
                    ends,
                    zeros if reverse is None else reverse,
                    zeros,
                ]
            ).astype(np.int64)
        )

    def pieces(self) -> tuple[np.ndarray, np.ndarray]:
        """The record of each piece, and the pieces, in the order written."""
        counts = np.concatenate(self._counts)
        owner = np.repeat(np.arange(len(counts), dtype=np.int64), counts)
        return owner, np.concatenate(self._pieces)

    def bases(self) -> int:
        """How many bases of contigs the records hold (N aside)."""
        _, pieces = self.pieces()
        keep = pieces[:, _ROW] >= 0
        return int((pieces[keep, _END] - pieces[keep, _START]).sum())

    def lengths(self) -> np.ndarray:
        """The length of each record, its N included."""
        owner, pieces = self.pieces()
        size = np.where(pieces[:, _ROW] >= 0, pieces[:, _END] - pieces[:, _START], 0)
        return np.bincount(
            owner, weights=size + pieces[:, _GAP], minlength=len(self)
        ).astype(np.int64)

    def keep_first(self) -> None:
        """Keep the first of records of one name that are the same, and
        refuse two of one name that are not."""
        owner, pieces = self.pieces()
        seen: dict[str, int] = {}
        drop: list[int] = []
        other: list[str] = []
        starts = np.searchsorted(owner, np.arange(len(self) + 1))
        for i, name in enumerate(self.full_names()):
            first = seen.setdefault(name, i)
            if first == i:
                continue
            same = self.notes[i] == self.notes[first] and np.array_equal(
                pieces[starts[i] : starts[i + 1]],
                pieces[starts[first] : starts[first + 1]],
            )
            if same:
                drop.append(i)
            else:
                other.append(name)
        if other:
            raise ValueError(
                f"{len(other)} record(s) would have the name of another one, but "
                f"not its bases: {_shown(other)}."
            )
        if drop:
            self._select(np.setdiff1d(np.arange(len(self)), drop))

    def full_names(self) -> list[str]:
        """Each record's name, its prefix included."""
        return [p + n for p, n in zip(self.prefixes, self.names, strict=True)]

    def _select(self, kept: np.ndarray) -> None:
        """Keep the records *kept*, in their order."""
        owner, pieces = self.pieces()
        starts = np.searchsorted(owner, np.arange(len(self) + 1))
        counts = (starts[1:] - starts[:-1])[kept]
        self._pieces = [
            np.concatenate([pieces[starts[i] : starts[i + 1]] for i in kept.tolist()])
            if len(kept)
            else np.empty((0, 5), dtype=np.int64)
        ]
        self._counts = [counts]
        index = kept.tolist()
        self.names = [self.names[i] for i in index]
        self.prefixes = [self.prefixes[i] for i in index]
        self.notes = [self.notes[i] for i in index]
        self.copied = [self.copied[i] for i in index]
        self.exact = [self.exact[i] for i in index]


def _rows_used(files: Sequence[_Records]) -> tuple[np.ndarray, np.ndarray]:
    """The contigs that *files* write whole, and those they write ranges of
    (see :attr:`_Records.exact`), as rows."""
    whole: list[np.ndarray] = [np.empty(0, dtype=np.int64)]
    ranges: list[np.ndarray] = [np.empty(0, dtype=np.int64)]
    for records in files:
        owner, pieces = records.pieces()
        rows = pieces[:, _ROW]
        exact = np.asarray(records.exact, dtype=bool)[owner]
        whole.append(rows[(rows >= 0) & ~exact])
        ranges.append(rows[(rows >= 0) & exact])
    return np.unique(np.concatenate(whole)), np.unique(np.concatenate(ranges))


def _check_unique(records: _Records, where: object) -> None:
    """Refuse two records of one name in one file."""
    counts = Counter(records.full_names())
    twice = [name for name, n in counts.items() if n > 1]
    if twice:
        raise ValueError(
            f"{len(twice)} record name(s) would be written more than once to "
            f"{where}: {_shown(twice)}."
        )


def _range_names(names: np.ndarray, rows, starts, ends, whole) -> list[str]:
    """The name of each record of a range: the sequence's own for a whole
    one, ``name:start-end`` for a range of it."""
    return [
        str(names[row]) if entire else f"{names[row]}:{start}-{end}"
        for row, start, end, entire in zip(
            np.asarray(rows).tolist(),
            np.asarray(starts).tolist(),
            np.asarray(ends).tolist(),
            np.asarray(whole).tolist(),
            strict=True,
        )
    ]


def _reversed(pieces: np.ndarray) -> np.ndarray:
    """The pieces of the reverse complement of the sequence of *pieces*: in
    reverse order, each reverse-complemented, each run of N now after the
    piece it was before."""
    out = pieces[::-1].copy()
    out[:, _REVERSE] = 1 - out[:, _REVERSE]
    out[:, _GAP] = np.roll(pieces[::-1, _GAP], 1)
    out[:1, _GAP] = 0
    # The N before the first piece now come last.
    tail = np.array([[-1, 0, 0, 0, pieces[0, _GAP] if len(pieces) else 0]])
    out = np.concatenate([out, tail.astype(np.int64)])
    # A run of N alone that now has none before it holds nothing.
    return out[(out[:, _ROW] >= 0) | (out[:, _GAP] > 0)]


class _ScaffoldTable:
    """The scaffolds of a map, by row, and their pieces as records' pieces
    (see :class:`metacooler.io.scaffolds.Scaffolds`)."""

    def __init__(self, scaffolds: Scaffolds, contig_names: np.ndarray) -> None:
        sequences = scaffolds.sequences
        self.names = sequences["name"].to_numpy(dtype=object)
        self.genomes = sequences["genome"].to_numpy(dtype=object)
        self.lengths = sequences["length"].to_numpy(dtype=np.int64)
        self.circular = sequences["circular"].to_numpy(dtype=bool)
        pieces = scaffolds.pieces
        owner = pd.Index(self.names).get_indexer(pieces["scaffold"])
        order = np.argsort(owner, kind="stable")
        self.first = np.searchsorted(
            owner[order], np.arange(len(self.names) + 1, dtype=np.int64)
        )
        rows = pd.Index(contig_names).get_indexer(pieces["contig"])
        self.pieces = np.column_stack(
            [
                rows,
                pieces["start"].to_numpy(dtype=np.int64),
                pieces["end"].to_numpy(dtype=np.int64),
                (pieces["orientation"].to_numpy() == -1).astype(np.int64),
                pieces["gap"].to_numpy(dtype=np.int64),
            ]
        )[order].astype(np.int64)

    def of(
        self, i: int, start: int | None = None, end: int | None = None
    ) -> np.ndarray:
        """The pieces of the scaffold *i*, or of its bases from *start* to
        *end*, excluded."""
        part = self.pieces[self.first[i] : self.first[i + 1]]
        if start is None or end is None:
            return part.copy()
        rows, starts, ends, reverse, gaps = part.T
        size = ends - starts
        begin = np.cumsum(gaps + size) - size
        gap = np.clip(np.minimum(begin, end) - np.maximum(begin - gaps, start), 0, None)
        low = np.maximum(begin, start)
        high = np.minimum(begin + size, end)
        kept = high > low
        u = np.where(kept, low - begin, 0)
        v = np.where(kept, high - begin, 0)
        flip = reverse == 1
        out = np.column_stack(
            [
                np.where(kept, rows, -1),
                np.where(kept, np.where(flip, ends - v, starts + u), 0),
                np.where(kept, np.where(flip, ends - u, starts + v), 0),
                np.where(kept, reverse, 0),
                gap,
            ]
        )
        return out[kept | (gap > 0)].astype(np.int64)

    def unplaced(
        self, rows: np.ndarray, lengths: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """What no scaffold holds of the contigs *rows*: each contig in none,
        whole, and the stretches of the others its pieces leave, in the order
        of *rows*, then along each contig.

        Returns:
            The row, the start and the end of each, and whether it is whole.
        """
        placed = self.pieces[self.pieces[:, _ROW] >= 0]
        order = np.lexsort((placed[:, _START], placed[:, _ROW]))
        row, start, end = (
            placed[order, _ROW],
            placed[order, _START],
            placed[order, _END],
        )
        # Before each piece, from the end of the one before it on its contig;
        # after the last of each contig, to its end.
        same = row[1:] == row[:-1]
        since = np.concatenate([[0], np.where(same, end[:-1], 0)])[: len(row)]
        last = np.concatenate([~same, [True]])[: len(row)]
        gap_row = np.concatenate([row, row[last]])
        gap_start = np.concatenate([since, end[last]])
        gap_end = np.concatenate([start, lengths[row[last]]])
        keep = (gap_end > gap_start) & np.isin(gap_row, rows)
        in_none = rows[~np.isin(rows, row)]
        all_rows = np.concatenate([in_none, gap_row[keep]])
        all_starts = np.concatenate([np.zeros(len(in_none), np.int64), gap_start[keep]])
        all_ends = np.concatenate([lengths[in_none], gap_end[keep]])
        whole = np.concatenate(
            [np.ones(len(in_none), bool), np.zeros(keep.sum(), bool)]
        )
        rank = np.zeros(len(lengths), dtype=np.int64)
        rank[rows] = np.arange(len(rows), dtype=np.int64)
        order = np.lexsort((all_starts, rank[all_rows]))
        return all_rows[order], all_starts[order], all_ends[order], whole[order]


def _scaffold_table(mc: MetaCooler, names: np.ndarray) -> _ScaffoldTable:
    """The scaffolds of *mc*, refused without them."""
    scaffolds = mc.scaffolds
    if scaffolds is None:
        raise ValueError(
            f"{mc.uri} holds no scaffolds: store them first (metacooler scaffolds "
            "add, or metacooler.write_scaffolds)."
        )
    return _ScaffoldTable(scaffolds, names)


# ----------------------------------------------------------------------
# Contigs, ranges, regions and scaffolds
# ----------------------------------------------------------------------
def _plan_records(
    mc: MetaCooler,
    table: pd.DataFrame,
    *,
    contigs: list[str],
    scaffolds: list[str],
    regions: Path | None,
    genomes: list[str],
    filters: list[str],
    prefix: bool,
) -> _Records:
    """The records of contigs, of ranges, regions and scaffolds: those
    named, in the order given, or the contigs selected, in map order."""
    from metacooler.io.sequences import resolve_ranges

    names = table["name"].to_numpy(dtype=object)
    lengths = table["length"].to_numpy(dtype=np.int64)
    genome_names = mc.genomes["name"].to_numpy(dtype=object)
    genome_of = genome_names[table["genome_id"].to_numpy(dtype=np.int64)]
    records = _Records()

    def prefixes(of: np.ndarray) -> list[str] | None:
        return [f"{g}{PREFIX_SEPARATOR}" for g in of.tolist()] if prefix else None

    def add_whole(rows: np.ndarray) -> None:
        records.add_ranges(
            names[rows],
            rows,
            np.zeros(len(rows), dtype=np.int64),
            lengths[rows],
            prefixes=prefixes(genome_of[rows]),
            whole=np.ones(len(rows), dtype=bool),
        )

    if genomes or filters:
        if scaffolds or regions is not None or not _only_names(contigs, names):
            raise ValueError(
                "genomes and filters select whole contigs: name contigs alone "
                "with them, not ranges, regions or scaffolds."
            )
        ids = resolve_contig_selection(
            mc, genomes=genomes or None, contigs=contigs or None, filters=filters
        )
        add_whole(np.array(sorted(ids or ()), dtype=np.int64))
        return records
    if not contigs and not scaffolds and regions is None:
        add_whole(np.arange(len(names), dtype=np.int64))
        return records
    if contigs:
        rows, starts, ends, whole = resolve_ranges(
            contigs, names, lengths, what="contigs", uri=mc.uri
        )
        records.add_ranges(
            _range_names(names, rows, starts, ends, whole),
            rows,
            starts,
            ends,
            prefixes=prefixes(genome_of[rows]),
            whole=whole,
        )
    if scaffolds:
        known = _scaffold_table(mc, names)
        rows, starts, ends, whole = resolve_ranges(
            scaffolds, known.names, known.lengths, what="scaffolds", uri=mc.uri
        )
        for name, row, start, end, entire in zip(
            _range_names(known.names, rows, starts, ends, whole),
            rows.tolist(),
            starts.tolist(),
            ends.tolist(),
            whole.tolist(),
            strict=True,
        ):
            records.add(
                name,
                known.of(row) if entire else known.of(row, start, end),
                prefix=f"{known.genomes[row]}{PREFIX_SEPARATOR}" if prefix else "",
                note=CIRCULAR if entire and known.circular[row] else "",
            )
    if regions is not None:
        _add_regions(records, mc, regions, names, lengths, genome_of, prefix)
    records.keep_first()
    return records


def _only_names(asked: Sequence[str], names: np.ndarray) -> bool:
    """Whether *asked* names contigs alone, no range: each a name of *names*,
    or, unknown, without a ``:``."""
    rows = pd.Index(names).get_indexer(list(asked))
    return all(
        row >= 0 or ":" not in text for text, row in zip(asked, rows, strict=True)
    )


def _add_regions(
    records: _Records,
    mc: MetaCooler,
    path: Path,
    names: np.ndarray,
    lengths: np.ndarray,
    genome_of: np.ndarray,
    prefix: bool,
) -> None:
    """The records of the regions of a BED file, in its order."""
    lines, chroms, starts, ends, strands = _read_regions(path)
    contig_rows = pd.Index(names).get_indexer(chroms)
    scaffolds = mc.scaffolds
    known = None if scaffolds is None else _ScaffoldTable(scaffolds, names)
    scaffold_rows = np.full(len(chroms), -1, dtype=np.int64)
    if known is not None:
        scaffold_rows = pd.Index(known.names).get_indexer(chroms)
    pairs = list(zip(chroms, contig_rows, scaffold_rows, strict=True))
    both = sorted({chrom for chrom, a, b in pairs if a >= 0 and b >= 0})
    if both:
        raise ValueError(
            f"{len(both)} name(s) of {path} are both a contig and a scaffold of "
            f"{mc.uri}, so the regions on them name no one sequence: "
            f"{_shown(both)}."
        )
    missing = sorted({chrom for chrom, a, b in pairs if a < 0 and b < 0})
    if missing:
        what = "contigs" if known is None else "contigs or scaffolds"
        raise KeyError(f"Not {what} of {mc.uri}, in {path}: {_shown(missing)}.")
    on_contig = contig_rows >= 0
    size = np.zeros(len(chroms), dtype=np.int64)
    size[on_contig] = lengths[contig_rows[on_contig]]
    if known is not None:
        size[~on_contig] = known.lengths[scaffold_rows[~on_contig]]
    past = np.flatnonzero(ends > size)
    if len(past):
        shown = [f"line {lines[i]}, {chroms[i]}:{starts[i]}-{ends[i]}" for i in past]
        raise ValueError(
            f"{len(past)} region(s) of {path} pass the end of their sequence: "
            f"{_shown(shown)}."
        )
    reverse = (strands == "-").astype(np.int64)
    region_names = [
        f"{chrom}:{start}-{end}" + (f"({strand})" if strand else "")
        for chrom, start, end, strand in zip(
            chroms, starts.tolist(), ends.tolist(), strands.tolist(), strict=True
        )
    ]
    for i in range(len(chroms)):
        if contig_rows[i] >= 0:
            row = int(contig_rows[i])
            records.add(
                region_names[i],
                np.array([[row, starts[i], ends[i], reverse[i], 0]]),
                prefix=f"{genome_of[row]}{PREFIX_SEPARATOR}" if prefix else "",
            )
        else:
            assert known is not None
            row = int(scaffold_rows[i])
            pieces = known.of(row, int(starts[i]), int(ends[i]))
            records.add(
                region_names[i],
                _reversed(pieces) if reverse[i] else pieces,
                prefix=f"{known.genomes[row]}{PREFIX_SEPARATOR}" if prefix else "",
            )


def _read_regions(
    path: Path,
) -> tuple[list[int], list[str], np.ndarray, np.ndarray, np.ndarray]:
    """The regions of a BED file, in its order: the number of the line of
    each, its sequence, start and end, and its strand (``+``, ``-``, or
    empty for none, or ``.``). Blank lines, ``#`` comments, ``track`` and
    ``browser`` lines are left out.

    Raises:
        ValueError: If a line has less than three fields, a start or an end
            that is no whole number, an empty range, or a strand that is
            none of ``+``, ``-`` and ``.``.
    """
    with open(path, "rb") as handle:
        compressed = handle.read(2) == _GZIP_MAGIC
    with gzip.open(path, "rb") if compressed else open(path, "rb") as handle:
        text = handle.read()
    lines: list[int] = []
    chroms: list[str] = []
    starts: list[int] = []
    ends: list[int] = []
    strands: list[str] = []
    for number, line in enumerate(text.splitlines(), start=1):
        if not line.strip() or line.startswith((b"#", b"track", b"browser")):
            continue
        fields = line.split(b"\t")
        if len(fields) < 3:
            raise ValueError(
                f"{path}, line {number}: a BED line has three tab-separated "
                f"fields at least, its sequence, start and end: {line[:80]!r}."
            )
        try:
            start, end = int(fields[1]), int(fields[2])
        except ValueError:
            raise ValueError(
                f"{path}, line {number}: its start and end are whole numbers: "
                f"{line[:80]!r}."
            ) from None
        if not 0 <= start < end:
            raise ValueError(
                f"{path}, line {number}: the region {start}-{end} is empty: it "
                "holds the bases from its start, counted from 0, to its end, "
                "excluded."
            )
        strand = fields[5].strip().decode("ascii", "replace") if len(fields) > 5 else ""
        if strand not in ("+", "-", ".", ""):
            raise ValueError(
                f"{path}, line {number}: its strand is +, - or ., not {strand!r}."
            )
        lines.append(number)
        chroms.append(fields[0].decode("ascii", "replace"))
        starts.append(start)
        ends.append(end)
        strands.append("" if strand == "." else strand)
    if not lines:
        raise ValueError(f"{path} holds no region.")
    return (
        lines,
        chroms,
        np.asarray(starts, dtype=np.int64),
        np.asarray(ends, dtype=np.int64),
        np.asarray(strands, dtype=object),
    )


# ----------------------------------------------------------------------
# Genomes, clusters and groups
# ----------------------------------------------------------------------
def _plan_groups(
    mc: MetaCooler,
    table: pd.DataFrame,
    *,
    genomes: list[str],
    parsed: Sequence[Filter],
    round: str | None,
    clusters: list[str],
    groups: Mapping[str, Sequence[str]] | None,
    unbinned: bool,
    layout: str,
    spacer: int,
    split: bool,
    prefix: bool,
) -> tuple[list[_Group], list[_Records], str]:
    """The genomes, clusters or groups written, the records of each file,
    and what they are, for the log."""
    names = table["name"].to_numpy(dtype=object)
    lengths = table["length"].to_numpy(dtype=np.int64)
    if groups is not None:
        selection, what = (
            _given_groups(mc, table, groups, unbinned=unbinned),
            "group(s)",
        )
    elif round is not None:
        selection = _round_groups(mc, table, round, clusters, parsed, unbinned)
        what = "cluster(s)"
    else:
        selection = _genome_groups(mc, table, genomes, parsed, unbinned)
        what = "genome(s)"
    _check_names(selection, files=split, headers=layout == "stitched" or prefix)
    if layout == "contigs" and not split and not prefix:
        counts = np.bincount(
            np.concatenate([group.contig_ids for group in selection]),
            minlength=len(names),
        )
        shared = np.flatnonzero(counts > 1)
        if len(shared):
            kind = what.removesuffix("(s)")
            raise ValueError(
                f"{len(shared)} contig(s) are in several {kind}s, so one file "
                f"would hold two records of each, of one name: "
                f"{_shown(names[shared].tolist())}. Name each record after its "
                f"{kind} too (--prefix), or write a file per {kind} (--split)."
            )
    known = _scaffold_table(mc, names) if layout == "scaffolds" else None
    files = [_Records() for _ in selection] if split else [_Records()]
    for i, group in enumerate(selection):
        records = files[i if split else 0]
        _add_group(records, group, layout, spacer, prefix, names, lengths, known)
    return selection, files, what


def _add_group(
    records: _Records,
    group: _Group,
    layout: str,
    spacer: int,
    prefix: bool,
    names: np.ndarray,
    lengths: np.ndarray,
    known: _ScaffoldTable | None,
) -> None:
    """The records of one genome, cluster or group."""
    head = f"{group.name}{PREFIX_SEPARATOR}" if prefix else ""
    ids = group.contig_ids
    if layout == "contigs" or group.unbinned:
        records.add_ranges(
            names[ids],
            ids,
            np.zeros(len(ids), dtype=np.int64),
            lengths[ids],
            prefixes=[head] * len(ids),
            whole=np.ones(len(ids), dtype=bool),
        )
    elif layout == "stitched":
        if not group.given:
            # Longest first; a stable sort keeps map order among equals.
            ids = ids[np.argsort(-lengths[ids], kind="stable")]
        gaps = np.full(len(ids), spacer, dtype=np.int64)
        gaps[:1] = 0
        zeros = np.zeros(len(ids), dtype=np.int64)
        records.add(
            group.name,
            np.column_stack([ids, zeros, lengths[ids], zeros, gaps]),
            exact=False,
        )
    else:
        assert known is not None
        for i in np.flatnonzero(known.genomes == group.name).tolist():
            records.add(
                str(known.names[i]),
                known.of(i),
                prefix=head,
                note=CIRCULAR if known.circular[i] else "",
            )
        rows, starts, ends, whole = known.unplaced(ids, lengths)
        records.add_ranges(
            _range_names(names, rows, starts, ends, whole),
            rows,
            starts,
            ends,
            prefixes=[head] * len(rows),
            whole=whole,
        )


def _refuse_tables(parsed: Sequence[Filter], table: str, reason: str) -> None:
    """Refuse a filter on *table*, which this selection does not read."""
    from metacooler.filters import FilterError

    for filt in parsed:
        if filt.table == table:
            raise FilterError(f"Filter {filt.raw!r}: {reason}")


def _check_known(asked: Sequence[str], known: np.ndarray, what: str) -> None:
    """Refuse names that are none of *known*."""
    present = set(known.tolist())
    missing = [name for name in asked if name not in present]
    if missing:
        raise KeyError(
            f"Not {what}: {_shown(missing)}. There are {len(known)}: "
            f"{_shown(known.tolist())}."
        )


def _key_runs(keys: np.ndarray) -> tuple[np.ndarray, list[np.ndarray]]:
    """The positions of each run of equal *keys*: its key, and its positions."""
    if not len(keys):
        return keys, []
    cuts = np.flatnonzero(keys[1:] != keys[:-1]) + 1
    return keys[np.concatenate([[0], cuts])], np.split(np.arange(len(keys)), cuts)


def _unbinned_group(rows: np.ndarray, taken: Sequence[str]) -> list[_Group]:
    """The ``__unbinned__`` group of *rows*, if any; never alongside a genome,
    cluster or group of that name."""
    if UNBINNED_GENOME in taken:
        raise ValueError(
            f"A cluster or group is named {UNBINNED_GENOME!r}, which names the "
            "contigs in none: rename it to write the unbinned contigs too."
        )
    if not rows.size:
        logger.info("No contig is in no genome or cluster: no %s.", UNBINNED_GENOME)
        return []
    return [_Group(UNBINNED_GENOME, rows, unbinned=True)]


def _nothing_selected(
    parsed: Sequence[Filter],
    frames: Mapping[str, pd.DataFrame],
    named: Sequence[str] | None,
    what: str,
    otherwise: str,
    hint: str = "",
    option: str = "--genomes",
) -> NoReturn:
    """Refuse a selection that keeps nothing: which filter emptied it, or
    *otherwise* without a filter."""
    from metacooler.filters import FilterError, explain_empty

    if not parsed:
        raise ValueError(otherwise)
    context = [hint] if hint else []
    if named:
        context.insert(
            0,
            f"The {len(named)} {what} named by {option} were then intersected "
            "with the above, leaving none.",
        )
    raise FilterError(explain_empty(frames, parsed, context="\n".join(context)))


def _genome_groups(
    mc: MetaCooler,
    contigs: pd.DataFrame,
    genomes: Sequence[str] | None,
    parsed: Sequence[Filter],
    unbinned: bool,
) -> list[_Group]:
    """Every genome (but ``__unbinned__``), or those named, narrowed by the
    filters; a genome whose every contig a filter drops writes nothing."""
    from metacooler.filters import filter_mask

    _refuse_tables(
        parsed,
        "clusters",
        "it selects the clusters of a round: give the round (--round NAME), or "
        "filter genomes.",
    )
    table = mc.genomes
    genome_names = table["name"].to_numpy(dtype=object)
    by_genome = with_filtered_stats(
        genomes_filter_frame(table),
        lambda: mc.genome_stats().drop(columns="genome"),
        parsed,
        "genomes",
    )
    by_contig = contigs_filter_frame(contigs, table["name"])
    keep_genome = filter_mask(by_genome, parsed, table="genomes")
    if genomes:
        asked = [str(name) for name in genomes]
        if UNBINNED_GENOME in asked:
            raise ValueError(
                f"{UNBINNED_GENOME} is no genome: it holds the contigs in none. "
                "Write them with --unbinned (unbinned=True)."
            )
        _check_known(asked, genome_names, f"genomes of {mc.uri}")
        keep_genome &= np.isin(genome_names, asked)
    unbinned_id = unbinned_genome_id(genome_names)
    # The filters kept __unbinned__, which is no genome: --unbinned writes it.
    kept_unbinned = unbinned_id is not None and bool(keep_genome[unbinned_id])
    if unbinned_id is not None:
        keep_genome[unbinned_id] = False
    keep_contig = filter_mask(by_contig, parsed, table="contigs")
    genome_ids = contigs["genome_id"].to_numpy(dtype=np.int64)

    rows = np.flatnonzero(keep_contig & keep_genome[genome_ids])
    rows = rows[np.argsort(genome_ids[rows], kind="stable")]
    ids, positions = _key_runs(genome_ids[rows])
    selection = [
        _Group(str(genome_names[gid]), rows[at])
        for gid, at in zip(ids, positions, strict=True)
    ]
    # Every genome holds a contig: only a contig filter empties one.
    emptied = int(keep_genome.sum()) - len(selection)
    if emptied:
        logger.info(
            "%d genome(s) have no contig left after --filter: nothing is written "
            "of them.",
            emptied,
        )
    restricted = bool(genomes) or any(f.table == "genomes" for f in parsed)
    frames = {"genomes": by_genome, "contigs": by_contig}
    if not selection and (not unbinned or (restricted and not kept_unbinned)):
        _nothing_selected(
            parsed,
            frames,
            genomes,
            "genome(s)",
            f"{mc.uri} has no genome to write: every contig is in "
            f"{UNBINNED_GENOME}. Write them with --unbinned (unbinned=True).",
            hint=(
                f"{UNBINNED_GENOME} is no genome: write its contigs with --unbinned."
                if kept_unbinned and not unbinned
                else ""
            ),
        )
    if unbinned:
        # A map without __unbinned__ has every contig in a genome.
        in_none = genome_ids == (-1 if unbinned_id is None else unbinned_id)
        selection += _unbinned_group(np.flatnonzero(keep_contig & in_none), [])
        if not selection:
            _nothing_selected(
                parsed, frames, genomes, "genome(s)", f"{mc.uri} has no contig."
            )
    return selection


def _round_groups(
    mc: MetaCooler,
    contigs: pd.DataFrame,
    round: str,
    clusters: Sequence[str] | None,
    parsed: Sequence[Filter],
    unbinned: bool,
) -> list[_Group]:
    """The clusters of *round* (those named, those the filters keep), each
    with its contigs in map order."""
    from metacooler.filters import filter_mask

    _refuse_tables(
        parsed,
        "genomes",
        f"the clusters of round {round!r} are written, not genomes: filter them "
        "with 'clusters.<column>'.",
    )
    mc._check_round(round)
    every = mc.clusters
    table = every[every["round"].to_numpy(dtype=object) == round]
    cluster_names = table["name"].to_numpy(dtype=object)
    by_cluster = with_filtered_stats(
        clusters_filter_frame(table),
        lambda: mc.cluster_stats(round).drop(columns=["round", "cluster"]),
        parsed,
        "clusters",
    )
    by_contig = contigs_filter_frame(contigs, mc.genomes["name"])
    keep_cluster = filter_mask(by_cluster, parsed, table="clusters")
    if clusters:
        asked = [str(name) for name in clusters]
        _check_known(asked, cluster_names, f"clusters of round {round!r}")
        keep_cluster &= np.isin(cluster_names, asked)
    keep_contig = filter_mask(by_contig, parsed, table="contigs")

    # Cluster by cluster in the order of the round, each one's contigs in
    # map order: as the memberships are stored.
    members = mc.cluster_members(round)
    rows = pd.Index(contigs["name"]).get_indexer(members["contig"])
    names, positions = _key_runs(members["cluster"].to_numpy(dtype=object))
    kept = cluster_names[keep_cluster].tolist()
    wanted, held = set(kept), set(names.tolist())
    selection = []
    for name, at in zip(names, positions, strict=True):
        if name in wanted:
            part = rows[at][keep_contig[rows[at]]]
            if part.size:
                selection.append(_Group(str(name), part))
    memberless = [name for name in kept if name not in held]
    if memberless:
        logger.info(
            "%d cluster(s) of round %r hold no contig: nothing is written of "
            "them (%s).",
            len(memberless),
            round,
            _shown(memberless),
        )
    emptied = len(kept) - len(memberless) - len(selection)
    if emptied:
        logger.info(
            "%d cluster(s) of round %r have no contig left after --filter: "
            "nothing is written of them.",
            emptied,
            round,
        )
    restricted = bool(clusters) or any(f.table == "clusters" for f in parsed)
    frames = {"clusters": by_cluster, "contigs": by_contig}
    if not selection and (restricted or not unbinned):
        _nothing_selected(
            parsed,
            frames,
            clusters,
            "cluster(s)",
            f"Round {round!r} of {mc.uri} has no contig to write"
            + (f" in {_shown(kept)}." if clusters else "."),
            option="--clusters",
        )
    if unbinned:
        in_round = np.zeros(len(contigs), dtype=bool)
        in_round[rows] = True
        rest = np.flatnonzero(keep_contig & ~in_round)
        selection += _unbinned_group(rest, cluster_names.tolist())
        if not selection:
            _nothing_selected(
                parsed,
                frames,
                clusters,
                "cluster(s)",
                f"Round {round!r} of {mc.uri} has no contig to write.",
                option="--clusters",
            )
    return selection


def _given_groups(
    mc: MetaCooler,
    contigs: pd.DataFrame,
    groups: Mapping[str, Sequence[str]],
    *,
    unbinned: bool,
) -> list[_Group]:
    """A caller's groups of contigs, each in the order given."""
    if not isinstance(groups, Mapping):
        raise ValueError(
            "groups maps the name of each group to its contigs' names: got "
            f"{type(groups).__name__}."
        )
    index = pd.Index(contigs["name"])
    selection = []
    for name, members in groups.items():
        if not isinstance(name, str) or not name:
            raise ValueError(f"Every group needs a name, a non-empty text: {name!r}.")
        if isinstance(members, (str, bytes)):
            raise ValueError(
                f"Group {name!r}: give its contigs as a list of names, not one text."
            )
        asked = [str(contig) for contig in members]
        if not asked:
            raise ValueError(f"Group {name!r} has no contig.")
        rows = index.get_indexer(asked)
        missing = [contig for contig, row in zip(asked, rows, strict=True) if row < 0]
        if missing:
            raise KeyError(
                f"Group {name!r}: not contigs of {mc.uri}: {_shown(missing)}."
            )
        twice = sorted(c for c, n in Counter(asked).items() if n > 1)
        if twice:
            raise ValueError(
                f"Group {name!r} names a contig more than once: {_shown(twice)}."
            )
        selection.append(_Group(name, rows.astype(np.int64), given=True))
    if unbinned:
        grouped = np.zeros(len(contigs), dtype=bool)
        for group in selection:
            grouped[group.contig_ids] = True
        selection += _unbinned_group(np.flatnonzero(~grouped), list(groups))
    if not selection:
        raise ValueError("groups is empty: name at least one group of contigs.")
    return selection


def _check_names(selection: Sequence[_Group], *, files: bool, headers: bool) -> None:
    """Refuse a name that cannot be that of a file (*files*), or of a record
    (*headers*: stitched records, and the prefix of every record)."""
    names = [group.name for group in selection]
    if files:
        bad = [n for n in names if n in (".", "..") or "/" in n or "\0" in n]
        if bad:
            raise ValueError(
                f"Cannot name a file after {_shown([repr(n) for n in bad])}: write "
                "every record to one file instead (without --split)."
            )
        folded: dict[str, list[str]] = {}
        for name in names:
            folded.setdefault(name.casefold(), []).append(name)
        same = [" and ".join(map(repr, n)) for n in folded.values() if len(n) > 1]
        if same:
            raise ValueError(
                f"{_shown(same)} would write one file where case is ignored "
                "(macOS, Windows): write every record to one file instead "
                "(without --split)."
            )
    if headers:
        bad = [n for n in names if any(c.isspace() for c in n)]
        if bad:
            raise ValueError(
                "A record cannot be named after "
                f"{_shown([repr(n) for n in bad])}: a FASTA name ends at the "
                "first whitespace. Write the contigs as they are (neither "
                "--layout stitched nor --prefix)."
            )


def _destinations(
    selection: Sequence[_Group],
    out: Path,
    suffix: str,
    force: bool,
    inputs: Sequence[str | Path],
) -> dict[str, Path]:
    """The file of each group, checked before a base is read.

    An output that is one of *inputs* (the map, the assembly) is refused even
    with *force*: a file is replaced only once its new version is written.
    """
    if out.exists() and not out.is_dir():
        raise NotADirectoryError(
            f"Output {str(out)!r} is a file: one file per genome or cluster is "
            "written into a directory (--split)."
        )
    paths = {group.name: out / f"{group.name}{suffix}" for group in selection}
    existing = []
    for path in paths.values():
        # Refuses an input, a directory, a device or a FIFO in the way:
        # replaced only once written, an existing file is kept until then. A
        # symbolic link there, dangling or not, is an existing file: the
        # rename replaces the link, never its target.
        check_output_path(path, True, inputs=inputs, defer_removal=True)
        if os.path.lexists(path):
            existing.append(path.name)
    if existing and not force:
        raise FileExistsError(
            f"{len(existing)} output file(s) already exist in {str(out)!r}: "
            f"{_shown(existing)}. Use --force to overwrite."
        )
    return paths


# ----------------------------------------------------------------------
# The bases
# ----------------------------------------------------------------------
class _Stored:
    """The bases the map stores."""

    #: Whether a whole contig is copied as the source has it.
    copies = False

    def __init__(self, stored: StoredBases) -> None:
        self._stored = stored

    def fetch(
        self, rows: np.ndarray, starts: np.ndarray, ends: np.ndarray
    ) -> list[bytes]:
        """The bases of the contigs of *rows*, from *starts* to *ends*."""
        return self._stored.regions(rows, starts, ends)


class _FromAssembly:
    """The bases of the assembly, its records found."""

    copies = True

    def __init__(
        self,
        data: bytes | mmap.mmap,
        records: Mapping[str, _Record],
        names: np.ndarray,
    ) -> None:
        self._data = data
        self._records = records
        self._names = names

    def fetch(
        self, rows: np.ndarray, starts: np.ndarray, ends: np.ndarray
    ) -> list[bytes]:
        """The bases of the contigs of *rows*, from *starts* to *ends*."""
        from metacooler.io.assembly import _bases

        out = [b""] * len(rows)
        # A contig's bases at a time, each read once a batch.
        current, bases = -1, b""
        for i in np.argsort(rows, kind="stable").tolist():
            row = int(rows[i])
            if row != current:
                bases = _bases(self._data, self._records[str(self._names[row])])
                current = row
            out[i] = bases[int(starts[i]) : int(ends[i])]
        return out

    def raw(self, row: int) -> bytes:
        """The record of the contig *row* as it is, from its ``>`` on."""
        record = self._records[str(self._names[row])]
        body = self._data[record.start : record.end]
        if not body.endswith(b"\n"):
            body += b"\n"  # the last record of an assembly that ends without
        return body


#: Where the bases are read from.
_Source = _Stored | _FromAssembly


def _assembly_source(
    stack: contextlib.ExitStack,
    mc: MetaCooler,
    fasta: Path,
    temp_dir: Path | None,
    names: np.ndarray,
    lengths: np.ndarray,
    whole: np.ndarray,
    ranges: np.ndarray,
) -> _FromAssembly:
    """The assembly, open in *stack*, checked to be that of the map: each
    contig written *whole* or *ranges* of in it, with the map's length (as
    many bases, for *ranges*: see :attr:`_Records.exact`) and, if the map
    records them, its md5."""
    from metacooler.io.assembly import _assembly, _check_lengths, _find_records

    used = np.union1d(whole, ranges)
    data = stack.enter_context(_assembly(fasta, temp_dir))
    records = _find_records(data, {str(names[i]) for i in used}, fasta)
    whole = np.setdiff1d(whole, ranges)
    _check_lengths(data, records, names[whole], lengths[whole], fasta, mc.uri)
    _check_lengths(
        data, records, names[ranges], lengths[ranges], fasta, mc.uri, strict=True
    )
    sequences = mc.sequences
    if sequences is not None:
        from metacooler.io.sequences import check_records

        md5 = sequences.contigs["md5"].to_numpy(dtype=object)
        check_records(data, records, names[used], md5[used], fasta, mc.uri)
    return _FromAssembly(data, records, names)


def _cut(owner: np.ndarray, pieces: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The pieces, those of more than :data:`_BATCH_BASES` bases cut into
    parts of that many, in the order written (from the end of a piece
    reverse-complemented)."""
    size = pieces[:, _END] - pieces[:, _START]
    count = np.maximum(1, -(-size // _BATCH_BASES))
    if np.all(count == 1):
        return owner, pieces
    which = np.repeat(np.arange(len(pieces), dtype=np.int64), count)
    k = np.arange(len(which), dtype=np.int64) - np.repeat(
        np.cumsum(count) - count, count
    )
    step = k * _BATCH_BASES
    start, end = pieces[which, _START], pieces[which, _END]
    flip = pieces[which, _REVERSE] == 1
    cut = pieces[which].copy()
    cut[:, _START] = np.where(
        flip, np.maximum(end - step - _BATCH_BASES, start), start + step
    )
    cut[:, _END] = np.where(
        flip, end - step, np.minimum(start + step + _BATCH_BASES, end)
    )
    cut[:, _GAP] = np.where(k == 0, pieces[which, _GAP], 0)
    return owner[which], cut


def _stream(
    records: _Records, source: _Source, *, copy: bool
) -> Iterator[tuple[int, bytes | None]]:
    """The bases of each record, in the order written: ``(record, None)`` as
    a record starts, then ``(record, bases)`` for each run of N and each piece
    of it -- or, with *copy*, the record of a whole contig as the source has
    it, from its ``>`` on, when the source copies one."""
    owner, pieces = _cut(*records.pieces())
    copied = np.asarray(records.copied, dtype=bool)
    raw = copied[owner] if copy and source.copies else np.zeros(len(owner), bool)
    read = (pieces[:, _ROW] >= 0) & ~raw
    size = np.where(read, pieces[:, _END] - pieces[:, _START], 0)
    current = -1
    for batch in _batches(size):
        wanted = batch[read[batch]]
        bases = source.fetch(
            pieces[wanted, _ROW], pieces[wanted, _START], pieces[wanted, _END]
        )
        fetched = dict(zip(wanted.tolist(), bases, strict=True))
        for i in batch.tolist():
            record = int(owner[i])
            if record != current:
                current = record
                yield record, None
            if raw[i]:
                assert isinstance(source, _FromAssembly)
                yield record, source.raw(int(pieces[i, _ROW]))
                continue
            gap = int(pieces[i, _GAP])
            while gap > 0:
                yield record, b"N" * min(gap, _BATCH_BASES)
                gap -= _BATCH_BASES
            if read[i]:
                piece = fetched.pop(i)
                if pieces[i, _REVERSE]:
                    piece = piece.translate(_COMPLEMENT)[::-1]
                yield record, piece


def _batches(size: np.ndarray) -> list[np.ndarray]:
    """The positions of *size* cut into consecutive batches of about
    :data:`_BATCH_BASES` bases."""
    total = np.cumsum(size)
    cuts = np.flatnonzero(np.diff(total // _BATCH_BASES)) + 1
    return np.split(np.arange(len(size)), cuts)


# ----------------------------------------------------------------------
# Writing
# ----------------------------------------------------------------------
def wrapped(bases: bytes, width: int = LINE_WIDTH) -> bytes:
    """*bases* as the lines of a FASTA record: *width* to a line, each line
    ended by a line break."""
    size = len(bases)
    full = size - size % width
    tail = bases[full:] + b"\n" if size % width else b""
    if not full:
        return tail
    lines = np.empty((full // width, width + 1), dtype=np.uint8)
    lines[:, :width] = np.frombuffer(bases, dtype=np.uint8, count=full).reshape(
        -1, width
    )
    lines[:, width] = ord("\n")
    return lines.tobytes() + tail


class _Wrapped:
    """The sequence lines of a record, :data:`LINE_WIDTH` bases each, from
    bases given in chunks of any size."""

    def __init__(self, handle: BinaryIO) -> None:
        self.handle = handle
        self.pending = b""

    def write(self, chunk: bytes) -> None:
        data = self.pending + chunk if self.pending else chunk
        full = len(data) - len(data) % LINE_WIDTH
        if full:
            self.handle.write(wrapped(data[:full]))
        self.pending = data[full:]

    def close(self) -> None:
        if self.pending:
            self.handle.write(self.pending + b"\n")
            self.pending = b""


def _write_fasta(handle: BinaryIO, records: _Records, source: _Source) -> None:
    """Write *records* as FASTA: ``>name``, then the bases, 80 to a line; a
    whole contig of the assembly as it is there."""
    lines: _Wrapped | None = None
    for record, bases in _stream(records, source, copy=True):
        if bases is None:
            if lines is not None:
                lines.close()
                lines = None
            if not (source.copies and records.copied[record]):
                head = records.prefixes[record] + records.names[record]
                handle.write(f">{head}{records.notes[record]}\n".encode())
                lines = _Wrapped(handle)
        elif lines is None:
            # A contig as the assembly has it: its header line, but the
            # prefix, then its lines.
            handle.write(b">" + records.prefixes[record].encode() + bases[1:])
        else:
            lines.write(bases)
    if lines is not None:
        lines.close()


def _write_twobit(handle: BinaryIO, records: _Records, source: _Source) -> None:
    """Write *records* as a ``.2bit`` file (UCSC's twoBit.h, version 0: each
    sequence's offset a 32-bit integer)."""
    from metacooler.io.sequences import _encode

    names = [name.encode("ascii") for name in records.full_names()]
    long = [name for name in names if len(name) > 255]
    if long:
        raise ValueError(
            "A .2bit file names a sequence in 255 bytes at most: "
            f"{_shown([name.decode() for name in long])}."
        )

    def index(offsets: Sequence[int]) -> bytes:
        return struct.pack("<IIII", _TWOBIT_SIGNATURE, 0, len(names), 0) + b"".join(
            struct.pack("<B", len(name)) + name + struct.pack("<I", offset)
            for name, offset in zip(names, offsets, strict=True)
        )

    # Each record is its size, its runs of N and of lower case, a reserved
    # word and its bases: its size is known once its bases are read. The
    # index, whose size the names fix, is written once the records are, where
    # the file starts (a stream may hold bytes before it).
    origin = handle.tell()
    head = len(index([0] * len(names)))
    handle.write(b"\0" * head)
    offsets: list[int] = []
    at = [head]
    pending: list[bytes] = []
    held = [0]

    def emit(record: bytes) -> None:
        offsets.append(at[0])
        at[0] += len(record)
        if at[0] > _TWOBIT_LIMIT:
            raise ValueError(
                "The .2bit file would pass 4 GiB, which its 32-bit offsets "
                "cannot address: write a FASTA file instead."
            )
        handle.write(record)

    def flush() -> None:
        # Short records encoded together: one pass over a batch of them.
        if pending:
            encoded = _encode(pending, symbols_as_n=True)
            for record in _twobit_records(encoded, len(pending)):
                emit(record)
        pending.clear()
        held[0] = 0

    long_records = records.lengths() > _BATCH_BASES
    parts: list[bytes] = []
    current: _LongRecord | None = None
    started = -1

    def finish() -> None:
        if started < 0:
            return
        if current is not None:
            flush()
            emit(current.close())
            return
        pending.append(b"".join(parts))
        held[0] += len(pending[-1])
        if held[0] >= _BATCH_BASES:
            flush()

    for record, bases in _stream(records, source, copy=False):
        if bases is None:
            finish()
            started = record
            parts = []
            current = _LongRecord() if long_records[record] else None
        elif current is not None:
            current.write(bases)
        else:
            parts.append(bases)
    finish()
    flush()
    end = handle.tell()
    handle.seek(origin)
    handle.write(index(offsets))
    handle.seek(end)


def _twobit_records(encoded: _Encoded, n: int) -> list[bytes]:
    """The ``.2bit`` record of each of the *n* sequences *encoded*
    (:func:`metacooler.io.sequences._encode`, its symbols as N): its size,
    its runs of N, its runs of lower case, a reserved word, and its bases,
    packed."""
    starts = encoded.starts
    lengths = encoded.lengths
    n_owner = np.searchsorted(starts, encoded.n_runs[0], side="right") - 1
    mask_owner = np.searchsorted(starts, encoded.mask_runs[0], side="right") - 1
    n_cut = np.searchsorted(n_owner, np.arange(n + 1))
    mask_cut = np.searchsorted(mask_owner, np.arange(n + 1))
    records = []
    for i in range(n):
        first = int(starts[i]) // 4
        records.append(
            _twobit_record(
                int(lengths[i]),
                encoded.n_runs[0][n_cut[i] : n_cut[i + 1]] - starts[i],
                encoded.n_runs[1][n_cut[i] : n_cut[i + 1]],
                encoded.mask_runs[0][mask_cut[i] : mask_cut[i + 1]] - starts[i],
                encoded.mask_runs[1][mask_cut[i] : mask_cut[i + 1]],
                encoded.packed[first : first + (int(lengths[i]) + 3) // 4].tobytes(),
            )
        )
    return records


def _twobit_record(
    size: int,
    n_start: np.ndarray,
    n_size: np.ndarray,
    mask_start: np.ndarray,
    mask_size: np.ndarray,
    packed: bytes,
) -> bytes:
    """One record of a ``.2bit`` file."""
    return (
        struct.pack("<II", size, len(n_start))
        + n_start.astype("<u4").tobytes()
        + n_size.astype("<u4").tobytes()
        + struct.pack("<I", len(mask_start))
        + mask_start.astype("<u4").tobytes()
        + mask_size.astype("<u4").tobytes()
        + struct.pack("<I", 0)
        + packed
    )


class _LongRecord:
    """A ``.2bit`` record of more than a batch of bases: encoded a batch at
    a time, as they come, its packed bases and its runs alone held."""

    def __init__(self) -> None:
        self.held: list[bytes] = []
        self.kept = 0
        self.size = 0
        self.packed: list[np.ndarray] = []
        self.runs: dict[str, list[np.ndarray]] = {
            key: [] for key in ("n_start", "n_size", "m_start", "m_size")
        }

    def write(self, bases: bytes) -> None:
        self.held.append(bases)
        self.kept += len(bases)
        if self.kept >= _BATCH_BASES:
            self._encode(last=False)

    def _encode(self, *, last: bool) -> None:
        from metacooler.io.sequences import _encode

        data = b"".join(self.held)
        # Every part but the last a multiple of 4 bases: whole bytes.
        cut = len(data) if last else len(data) // 4 * 4
        encoded = _encode([data[:cut]], symbols_as_n=True)
        self.packed.append(encoded.packed)
        self.runs["n_start"].append(encoded.n_runs[0] + self.size)
        self.runs["n_size"].append(encoded.n_runs[1])
        self.runs["m_start"].append(encoded.mask_runs[0] + self.size)
        self.runs["m_size"].append(encoded.mask_runs[1])
        self.size += cut
        rest = data[cut:]
        self.held = [rest] if rest else []
        self.kept = len(rest)

    def close(self) -> bytes:
        from metacooler.io.sequences import merged_runs

        self._encode(last=True)
        joined = {key: np.concatenate(parts) for key, parts in self.runs.items()}
        firsts = np.zeros(1, dtype=np.int64)
        n_start, n_size = merged_runs(joined["n_start"], joined["n_size"], firsts)
        m_start, m_size = merged_runs(joined["m_start"], joined["m_size"], firsts)
        return _twobit_record(
            self.size,
            n_start,
            n_size,
            m_start,
            m_size,
            np.concatenate(self.packed).tobytes(),
        )


def _write_files(plan: Sequence[tuple[Path, Callable[[BinaryIO], None]]]) -> None:
    """Write every file of *plan* beside its destination, then, once all of
    them are written, rename each over its destination.

    A failure while writing leaves no new file and every existing one as it
    was; only a failure between two renames can leave a set half updated. The
    files get the mode of any new file (``mkstemp`` makes them private).
    """
    mode = 0o666 & ~_umask()
    staged: list[tuple[Path, Path]] = []
    try:
        for destination, write in plan:
            fd, name = tempfile.mkstemp(
                dir=destination.parent, prefix=".sequences-", suffix=".tmp"
            )
            staged.append((Path(name), destination))
            with os.fdopen(fd, "wb") as handle:
                write(handle)
            os.chmod(name, mode)
        for path, destination in staged:
            os.replace(path, destination)
    except BaseException:
        for path, _ in staged:
            with contextlib.suppress(OSError):
                path.unlink()
        raise
