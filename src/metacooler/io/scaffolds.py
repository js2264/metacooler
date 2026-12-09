"""The ``/scaffolds`` group: the scaffolds of a map's genomes.

A scaffold orders and orients pieces of the contigs of one genome, with the
gaps between them, as an AGP file lays out the objects of an assembly. A tool
that scaffolds the genomes of a map -- metaTOR's ``scaffold``, from the
contacts between the contigs of each MAG -- stores them with
:func:`write_scaffolds`, and ``metacooler scaffolds add --agp`` stores those
of an AGP file (:func:`read_agp`); :class:`metacooler.MetaCooler` reads them
back (``scaffolds``, a :class:`Scaffolds`), the genomes and contigs named,
and :func:`export_scaffolds` writes them as AGP, or as FASTA from the
assembly. See ``docs/format.md#scaffolds`` for the layout.

Scaffolds are *derived data*, as a link set is, but of each genome alone: the
scaffolds of a genome hold as long as it has the same contigs. A writer that
changes the contig-to-genome assignment keeps the scaffolds of each genome
whose contigs are all those of one genome of the map it writes, renumbered,
and drops the others (:func:`carry_scaffolds`); one that changes what else
they were found from -- the contacts, a weight, a ``/contigs`` column, as
their ``depends_on`` attribute says -- drops them all
(:func:`drop_stale_scaffolds`). Their ``digests`` attribute records what their
ids were rows of when they were written, so that scaffolds kept as they were
by a writer that knows nothing of them, while it moved the genomes or the
contigs, are not shown rather than naming other contigs
(:mod:`metacooler.io.unmatched`).
"""

from __future__ import annotations

import hashlib
import json
import logging
import mmap
from collections.abc import Callable, Collection, Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, BinaryIO

import h5py
import numpy as np
import pandas as pd

from metacooler.io._utils import (
    append_history,
    check_output_path,
    read_metadata,
    write_column,
    write_metadata,
)
from metacooler.io.clusters import _first, _refuse_missing, refuse_unstorable
from metacooler.io.dendrograms import (
    CONTIG_COLUMN_PREFIX,
    DEPENDS_ON_ASSIGNMENT,
    DEPENDS_ON_PIXELS,
    WEIGHT_PREFIX,
    _described,
)
from metacooler.io.links import _map_group, _stored_values, _tool_of
from metacooler.io.unmatched import dropped_unmatched
from metacooler.schema import (
    LINK_END_CONTIGS,
    LINK_END_GENOMES,
    SCAFFOLD_DIGESTS,
    SCAFFOLD_GENOME_KEY,
    SCAFFOLD_GENOMES,
    SCAFFOLD_PIECE_COLUMNS,
    SCAFFOLD_PIECES,
    SCAFFOLD_SEQUENCE_COLUMNS,
    SCAFFOLD_SEQUENCES,
    SCAFFOLDS_GROUP,
    MetaCoolerFormatError,
    _blank_or_spaced,
    _check_scaffolds,
    _check_scaffolds_structure,
    _decode_table_group,
    changed_ends,
    is_metacooler,
    link_end_digest,
    link_end_names,
    non_ascii_values,
    scaffolds_attributes,
    validate,
)

if TYPE_CHECKING:
    from metacooler.api import MetaCooler

logger = logging.getLogger("metacooler")

#: Where :func:`write_scaffolds` builds the new group before it replaces
#: ``/scaffolds``.
_SCRATCH = ".scaffolds-scratch"

#: How to find the scaffolds again, as the warnings say.
_REFIND = "Find them again with the tool that found them"

#: The columns of a table of pieces, as :func:`write_scaffolds` takes it and
#: :attr:`Scaffolds.pieces` gives it: the scaffold and the contig by name.
PIECE_COLUMNS = ("scaffold", "contig", "start", "end", "orientation", "gap")

#: The columns of ``dump -t scaffolds``: :attr:`Scaffolds.sequences`, its
#: ``name`` as ``scaffold``.
SCAFFOLD_DUMP_COLUMNS = ("scaffold", "genome", "length", "n_pieces", "circular")

#: The columns :attr:`Scaffolds.genomes` computes, after ``genome``: the
#: genome's scaffolds, their length (gaps included), N50 and largest, and its
#: circular scaffolds. A tool's own column may not be named so.
SUMMARY_COLUMNS = ("n_scaffolds", "length", "n50", "largest", "n_circular")

#: The dtypes of the columns metacooler stores.
_DTYPES: dict[str, type[np.generic]] = {
    "genome_id": np.int32,
    "circular": np.bool_,
    "scaffold_id": np.int32,
    "contig_id": np.int32,
    "start": np.int64,
    "end": np.int64,
    "orientation": np.int8,
    "gap": np.int64,
}

#: The orientations of a piece, as a table may give them: AGP's (``+``,
#: ``-``, and ``?``, ``0`` or ``na`` for unknown) or numbers.
_ORIENTATIONS = {"+": 1, "1": 1, "-": -1, "-1": -1, "?": 0, "0": 0, "na": 0}

#: AGP: the version written, the types of the component lines that are a
#: sequence and of those that are a gap, and the orientation of a piece.
AGP_VERSION = "2.1"
_AGP_SEQUENCES = frozenset("ADFGOPW")
_AGP_GAPS = frozenset("NU")
_AGP_ORIENTATION = {1: "+", -1: "-", 0: "?"}

#: The complement of each base (IUPAC codes too), for a piece written
#: reverse-complemented.
_COMPLEMENT = bytes.maketrans(
    b"ACGTUMRWSYKVHDBNacgtumrwsykvhdbn", b"TGCAAKYWSRMBDHVNtgcaakywsrmbdhvn"
)


@dataclass(frozen=True)
class _Stored:
    """The scaffolds of a map in memory, by row ids, as they are stored."""

    depends_on: list[str]
    parameters: dict
    digests: dict[str, str]
    #: ``name``, ``genome_id`` and ``circular``: one row per scaffold.
    sequences: pd.DataFrame
    #: :data:`~metacooler.schema.SCAFFOLD_PIECE_COLUMNS`: one row per piece.
    pieces: pd.DataFrame
    #: ``genome_id``, then the tool's own columns; ``None`` without the table.
    genomes: pd.DataFrame | None


@dataclass(frozen=True, eq=False)
class Scaffolds:
    """The scaffolds of a map's genomes, as :attr:`MetaCooler.scaffolds
    <metacooler.MetaCooler.scaffolds>` reads them: the genomes and the contigs
    named (see docs/format.md#scaffolds).

    Attributes:
        sequences: One row per scaffold, in the order of the genomes, the
            tool's within a genome: ``name``, ``genome``, ``length`` (in bp,
            its pieces and its gaps), ``n_pieces`` and ``circular``.
        pieces: One row per piece of a contig, scaffold by scaffold, in order
            along each: ``scaffold``, ``contig``, ``start`` and ``end`` (on
            the contig, from 0, the end excluded), ``orientation`` (``1`` as
            the assembly holds it, ``-1`` reverse-complemented, ``0``
            unknown) and ``gap`` (the number of ``N`` before it, ``0`` for
            the first piece of a scaffold). :func:`write_scaffolds` takes it
            back as it is.
        contigs: One row per contig in a scaffold, in the order of the
            scaffolds: ``contig``, ``genome``, ``scaffold`` and
            ``orientation`` (those of its first piece) and ``rank``, its place
            among the contigs of its genome, from 1, in the order of their
            scaffolds and of the pieces in each: the order to draw a genome's
            contigs in.
        genomes: One row per genome with scaffolds or a row of the tool's own
            table, in the order of ``/genomes``: ``genome``, ``n_scaffolds``,
            ``length`` (of its scaffolds, gaps included), ``n50``,
            ``largest`` (missing without a scaffold) and ``n_circular``, then
            the tool's own columns (a status, a reason), missing for a genome
            it reports nothing of.
        depends_on: What the scaffolds were found from: ``genome_id``, and
            ``pixels``, ``bins/<weight>`` or ``contigs/<column>`` entries.
        parameters: How: by convention ``tool`` and ``version``.
    """

    sequences: pd.DataFrame
    pieces: pd.DataFrame
    contigs: pd.DataFrame
    genomes: pd.DataFrame
    depends_on: list[str]
    parameters: dict


# ----------------------------------------------------------------------
# Storage
# ----------------------------------------------------------------------
def _write_group(group: h5py.Group, stored: _Stored) -> None:
    """Write *stored* into the empty *group* (see docs/format.md#scaffolds)."""
    group.attrs["depends_on"] = np.array(stored.depends_on, dtype=h5py.string_dtype())
    group.attrs["parameters"] = json.dumps(stored.parameters, sort_keys=True)
    group.attrs["digests"] = json.dumps(stored.digests, sort_keys=True)
    tables = (
        (SCAFFOLD_SEQUENCES, stored.sequences),
        (SCAFFOLD_PIECES, stored.pieces),
        (SCAFFOLD_GENOMES, stored.genomes),
    )
    for name, table in tables:
        if table is None:
            continue
        node = group.create_group(name, track_order=True)
        for column in table.columns:
            key = str(column)
            own = name != SCAFFOLD_GENOMES or key == SCAFFOLD_GENOME_KEY
            values = _stored_values(table[column])
            if key == "name" and not len(values):
                values = np.zeros(0, dtype="S1")  # text, though empty
            write_column(node, key, values, _DTYPES.get(key) if own else None)


def _read_group(group: h5py.Group) -> _Stored:
    """Read a stored ``/scaffolds`` group, by row ids."""
    attributes = scaffolds_attributes(group)
    sequences = _decode_table_group(group[SCAFFOLD_SEQUENCES])
    pieces = _decode_table_group(group[SCAFFOLD_PIECES])
    genomes = None
    if SCAFFOLD_GENOMES in group:
        genomes = _decode_table_group(group[SCAFFOLD_GENOMES])
        rest = [c for c in genomes.columns if c != SCAFFOLD_GENOME_KEY]
        genomes = genomes[[SCAFFOLD_GENOME_KEY, *rest]]
    return _Stored(
        depends_on=attributes.depends_on,
        parameters=attributes.parameters,
        digests=attributes.digests,
        sequences=sequences[list(SCAFFOLD_SEQUENCE_COLUMNS)],
        pieces=pieces[list(SCAFFOLD_PIECE_COLUMNS)],
        genomes=genomes,
    )


def _digests(grp: h5py.Group) -> dict[str, str]:
    """What the ids of scaffolds written to the map *grp* are rows of."""
    return {end: link_end_digest(grp, end) for end in SCAFFOLD_DIGESTS}


def _ids(table: pd.DataFrame, column: str) -> np.ndarray:
    """A column of ids of a stored table, as ``int64``."""
    return table[column].to_numpy(dtype=np.int64)


# ----------------------------------------------------------------------
# Reading
# ----------------------------------------------------------------------
def read_scaffolds(
    grp: h5py.Group,
    *,
    genome_names: np.ndarray | None = None,
    contig_names: np.ndarray | None = None,
) -> Scaffolds | None:
    """The scaffolds of the map *grp*, named (``None`` without ``/scaffolds``).

    Whether they still match the map is the caller's to know
    (:func:`metacooler.schema.unmatched_groups`): read as stored, they are
    named by the rows they name.

    Args:
        grp: The map's group.
        genome_names: The names of the map's genomes, by row, if read
            already.
        contig_names: The names of its contigs, by row, if read already.
    """
    node = grp.get(SCAFFOLDS_GROUP)
    if node is None:
        return None
    stored = _read_group(node)
    if genome_names is None:
        genome_names = link_end_names(grp, LINK_END_GENOMES).astype(object)
    if contig_names is None:
        contig_names = link_end_names(grp, LINK_END_CONTIGS).astype(object)
    return _named(stored, np.asarray(genome_names), np.asarray(contig_names))


def _named(
    stored: _Stored, genome_names: np.ndarray, contig_names: np.ndarray
) -> Scaffolds:
    """*stored*, its genomes and contigs named, with what is computed of it."""
    sequences, pieces = stored.sequences, stored.pieces
    genome = _ids(sequences, "genome_id")
    scaffold = _ids(pieces, "scaffold_id")
    contig = _ids(pieces, "contig_id")
    size = _ids(pieces, "end") - _ids(pieces, "start")
    gap = _ids(pieces, "gap")
    n = len(sequences)
    length = np.bincount(scaffold, weights=size + gap, minlength=n).astype(np.int64)
    names = sequences["name"].astype(str).to_numpy(dtype=object)
    circular = sequences["circular"].to_numpy(dtype=bool)
    named_sequences = pd.DataFrame(
        {
            "name": names,
            "genome": genome_names[genome],
            "length": length,
            "n_pieces": np.bincount(scaffold, minlength=n).astype(np.int64),
            "circular": circular,
        }
    )
    orientation = pieces["orientation"].to_numpy(dtype=np.int8)
    named_pieces = pd.DataFrame(
        {
            "scaffold": names[scaffold],
            "contig": contig_names[contig],
            "start": _ids(pieces, "start"),
            "end": _ids(pieces, "end"),
            "orientation": orientation,
            "gap": gap,
        }
    )
    # Where each contig first comes, and its rank among its genome's.
    first = ~pd.Series(contig).duplicated().to_numpy(dtype=bool)
    of_genome = genome[scaffold[first]]
    contigs = pd.DataFrame(
        {
            "contig": contig_names[contig[first]],
            "genome": genome_names[of_genome],
            "scaffold": names[scaffold[first]],
            "rank": pd.Series(of_genome).groupby(of_genome).cumcount().to_numpy() + 1,
            "orientation": orientation[first],
        }
    )
    return Scaffolds(
        sequences=named_sequences,
        pieces=named_pieces,
        contigs=contigs,
        genomes=_genome_summary(stored, genome, length, circular, genome_names),
        depends_on=list(stored.depends_on),
        parameters=dict(stored.parameters),
    )


def _genome_summary(
    stored: _Stored,
    genome: np.ndarray,
    length: np.ndarray,
    circular: np.ndarray,
    genome_names: np.ndarray,
) -> pd.DataFrame:
    """One row per genome with scaffolds or a row of the tool's table: its
    scaffolds' count, length, N50, largest and circular ones, then the tool's
    columns (:attr:`Scaffolds.genomes`)."""
    table = stored.genomes
    told = np.zeros(0, dtype=np.int64) if table is None else _ids(table, "genome_id")
    rows = np.union1d(np.unique(genome), told).astype(np.int64)
    at = np.searchsorted(rows, genome)
    n_rows = len(rows)
    count = np.bincount(at, minlength=n_rows).astype(np.int64)
    total = np.bincount(at, weights=length, minlength=n_rows).astype(np.int64)
    # The N50: the length of the first scaffold, longest first, from which
    # the genome's scaffolds make half its total.
    order = np.lexsort((-length, at))
    by_genome, sizes = at[order], length[order]
    starts = np.flatnonzero(np.r_[True, by_genome[1:] != by_genome[:-1]][: len(sizes)])
    sums = np.cumsum(sizes)
    before = np.repeat(sums[starts] - sizes[starts], np.diff(np.r_[starts, len(sizes)]))
    reached = 2 * (sums - before) >= total[by_genome]
    newly = reached & ~np.r_[False, reached[:-1] & (by_genome[1:] == by_genome[:-1])]
    n50 = pd.array(np.zeros(n_rows, dtype=np.int64), dtype="Int64")
    largest = pd.array(np.zeros(n_rows, dtype=np.int64), dtype="Int64")
    n50[count == 0] = pd.NA
    largest[count == 0] = pd.NA
    n50[by_genome[newly]] = sizes[newly]
    largest[by_genome[starts]] = sizes[starts]
    summary = pd.DataFrame(
        {
            "genome": genome_names[rows],
            "n_scaffolds": count,
            "length": total,
            "n50": n50,
            "largest": largest,
            "n_circular": np.bincount(
                at, weights=circular.astype(np.int64), minlength=n_rows
            ).astype(np.int64),
        }
    )
    if table is not None:
        own = table.drop(columns=[SCAFFOLD_GENOME_KEY])
        own.index = pd.Index(np.searchsorted(rows, told))
        summary = summary.join(own)
    return summary


# ----------------------------------------------------------------------
# Writing
# ----------------------------------------------------------------------
def _check_depends(
    depends_on: str | Iterable[str],
    contig_columns: Iterable[str],
    weights: Iterable[str],
) -> list[str]:
    """The ``depends_on`` entries of scaffolds about to be stored, checked,
    ``genome_id`` first.

    An entry is ``genome_id`` (which is added), ``pixels``,
    ``contigs/<column>`` naming a column of ``/contigs``, or
    ``bins/<weight>`` naming a weight column of ``/bins``: a typo would leave
    scaffolds no edit can make stale.

    Raises:
        ValueError: If an entry is none of these.
    """
    if isinstance(depends_on, str):
        depends_on = [depends_on]
    entries = list(dict.fromkeys(str(entry) for entry in depends_on))
    named = (
        (CONTIG_COLUMN_PREFIX, {c for c in contig_columns if c != "genome_id"}),
        (WEIGHT_PREFIX, set(weights)),
    )

    def known(entry: str) -> bool:
        if entry in (DEPENDS_ON_PIXELS, DEPENDS_ON_ASSIGNMENT):
            return True
        return any(
            entry.startswith(prefix) and entry[len(prefix) :] in names
            for prefix, names in named
        )

    bad = [entry for entry in entries if not known(entry)]
    if bad:
        raise ValueError(
            "depends_on entries must be 'pixels', 'genome_id', "
            "'contigs/<column>' naming a /contigs column or 'bins/<weight>' "
            f"naming a weight column; got {', '.join(repr(b) for b in bad)}."
        )
    return [DEPENDS_ON_ASSIGNMENT, *(e for e in entries if e != DEPENDS_ON_ASSIGNMENT)]


def _integers(
    frame: pd.DataFrame, column: str, default: int | np.ndarray
) -> np.ndarray:
    """A column of whole numbers of the pieces table, or *default* without it.

    Raises:
        ValueError: If a value is missing or is not a whole number.
    """
    if column not in frame.columns:
        return np.broadcast_to(np.asarray(default, dtype=np.int64), len(frame)).copy()
    values = pd.to_numeric(frame[column], errors="coerce").to_numpy(
        dtype=np.float64, na_value=np.nan
    )
    bad = ~np.isfinite(values) | (values != np.round(values))
    if bad.any():
        row = int(np.argmax(bad))
        raise ValueError(
            f"The pieces table's {column!r} holds whole numbers: row {row} holds "
            f"{frame[column].tolist()[row]!r}."
        )
    return values.astype(np.int64)


def _orientations(frame: pd.DataFrame) -> np.ndarray:
    """The orientation of each piece: ``1``, ``-1`` or ``0`` (unknown, also
    without the column), as AGP or numbers give it.

    Raises:
        ValueError: If one is none of these.
    """
    if "orientation" not in frame.columns:
        return np.zeros(len(frame), dtype=np.int8)
    given = frame["orientation"]
    if pd.api.types.is_numeric_dtype(given):
        found = given.to_numpy(dtype=np.float64, na_value=np.nan)
        found = np.where(np.isin(found, (1, -1, 0)), found, 2)
    else:
        found = given.astype(str).str.strip().map(_ORIENTATIONS).fillna(2)
        found = found.to_numpy(dtype=np.float64)
    bad = found == 2
    if bad.any():
        row = int(np.argmax(bad))
        raise ValueError(
            "An orientation is 1 or '+' (as the assembly holds the piece), -1 "
            "or '-' (reverse-complemented), or 0, '?' or 'na' (unknown): row "
            f"{row} holds {given.tolist()[row]!r}."
        )
    return found.astype(np.int8)


def _check_names(names: np.ndarray, what: str) -> None:
    """Refuse a name that is not non-empty ASCII without whitespace."""
    foreign = non_ascii_values(names)
    if foreign:
        raise ValueError(f"{what} names must be ASCII: {_first(foreign)}.")
    bad = _blank_or_spaced(np.asarray(names, dtype=str))
    if bad.any():
        raise ValueError(
            f"{what} names must be non-empty and hold no whitespace, as an AGP "
            f"or FASTA file names them: {names[int(np.argmax(bad))]!r}."
        )


def _genome_table(
    genomes: pd.DataFrame | None, genome_names: np.ndarray
) -> pd.DataFrame | None:
    """The tool's own table of the genomes, by row of ``/genomes``, sorted.

    Raises:
        ValueError: If it has no ``genome`` column, names a genome of no map
            or one twice, or a column cannot be stored or bears a name the
            summary of the genomes takes.
    """
    if genomes is None:
        return None
    if "genome" not in genomes.columns:
        raise ValueError(
            "The genomes table needs a 'genome' column: the genome of the map "
            "each row reports on."
        )
    extra = [c for c in genomes.columns if c != "genome"]
    taken = [str(c) for c in extra if str(c) in (SCAFFOLD_GENOME_KEY, *SUMMARY_COLUMNS)]
    if taken:
        raise ValueError(
            f"The genomes table's columns {', '.join(taken)} bear names that "
            "metacooler stores or computes: rename them."
        )
    refuse_unstorable(genomes, extra)
    _refuse_missing(genomes, "genomes", ["genome"])
    frame = genomes.reset_index(drop=True)
    given = frame["genome"].astype(str).to_numpy()
    rows = pd.Index(genome_names).get_indexer(given)
    if np.any(rows < 0):
        missing = sorted(set(given[rows < 0]))
        raise ValueError(f"Genomes that are not genomes of the map: {_first(missing)}.")
    twice = pd.Series(given).duplicated().to_numpy(dtype=bool)
    if twice.any():
        raise ValueError(
            f"The genomes table names {given[int(np.argmax(twice))]!r} more than "
            "once: one row per genome."
        )
    order = np.argsort(rows, kind="stable")
    out = pd.DataFrame({SCAFFOLD_GENOME_KEY: rows[order].astype(np.int64)})
    for column in extra:
        out[str(column)] = frame[column].iloc[order].reset_index(drop=True)
    return out


def _as_stored(
    pieces: pd.DataFrame,
    circular: Collection[str],
    genomes: pd.DataFrame | None,
    gap: int,
    parameters: dict,
    depends_on: list[str],
    grp: h5py.Group,
) -> _Stored:
    """*pieces*, by rows of the map *grp*, as :func:`_write_group` writes them.

    Raises:
        ValueError: If a piece, a name or the genomes table is not what
            :func:`write_scaffolds` says.
    """
    for column in ("scaffold", "contig"):
        if column not in pieces.columns:
            raise ValueError(
                "The pieces table needs a 'scaffold' and a 'contig' column: the "
                "scaffold each piece is of, and the contig it is a piece of."
            )
    extra = [str(c) for c in pieces.columns if c not in PIECE_COLUMNS]
    if extra:
        raise ValueError(
            f"The pieces table has columns metacooler does not store: "
            f"{', '.join(extra)}. Its columns: {', '.join(PIECE_COLUMNS)}."
        )
    if isinstance(gap, bool) or not isinstance(gap, (int, np.integer)) or gap < 0:
        raise ValueError(f"gap is a number of N, 0 or more: got {gap!r}.")
    _refuse_missing(pieces, "pieces", ("scaffold", "contig"))
    frame = pieces.reset_index(drop=True)
    codes, uniques = pd.factorize(frame["scaffold"].astype(str), sort=False)
    names = np.asarray(uniques, dtype=object)
    _check_names(names, "Scaffold")

    contig_names = link_end_names(grp, LINK_END_CONTIGS)
    given = frame["contig"].astype(str).to_numpy()
    contig = pd.Index(contig_names).get_indexer(given)
    if np.any(contig < 0):
        missing = sorted(set(given[contig < 0]))
        raise ValueError(
            f"Pieces of contigs that are not contigs of the map: {_first(missing)}."
        )
    contig_length = np.asarray(grp["contigs"]["length"][()]).astype(np.int64)
    start = _integers(frame, "start", 0)
    end = _integers(frame, "end", contig_length[contig])
    outside = (start < 0) | (end <= start) | (end > contig_length[contig])
    if outside.any():
        row = int(np.argmax(outside))
        raise ValueError(
            f"The piece [{start[row]}, {end[row]}) of {given[row]} (row {row}) lies "
            f"outside the contig, of {contig_length[contig[row]]} bp: a piece runs "
            "from start, from 0, to end, excluded, 0 <= start < end <= its length."
        )
    orientation = _orientations(frame)
    gaps = _integers(frame, "gap", gap)
    if np.any(gaps < 0):
        row = int(np.argmax(gaps < 0))
        raise ValueError(
            f"A gap is a number of N, 0 or more: row {row} holds {gaps[row]}."
        )

    # The pieces, scaffold by scaffold, in the order given within each.
    order = np.argsort(codes, kind="stable")
    scaffold = codes[order].astype(np.int64)
    first = np.r_[True, scaffold[1:] != scaffold[:-1]][: len(scaffold)]
    gaps = gaps[order]
    if "gap" in frame.columns and np.any(gaps[first] != 0):
        bad = int(scaffold[first][np.argmax(gaps[first] != 0)])
        raise ValueError(
            f"The first piece of the scaffold {names[bad]} has a gap before it: "
            "the gap before the first piece of a scaffold is 0."
        )
    gaps[first] = 0
    contig, start, end, orientation = (
        contig[order],
        start[order],
        end[order],
        orientation[order],
    )

    # One genome per scaffold.
    contig_genome = np.asarray(grp["contigs"]["genome_id"][()]).astype(np.int64)
    piece_genome = contig_genome[contig]
    starts = np.flatnonzero(first)
    low = np.minimum.reduceat(piece_genome, starts) if len(starts) else starts
    high = np.maximum.reduceat(piece_genome, starts) if len(starts) else starts
    mixed = low != high
    if mixed.any():
        bad = int(np.argmax(mixed))
        genome_names = link_end_names(grp, LINK_END_GENOMES)
        held = np.unique(piece_genome[scaffold == bad])
        raise ValueError(
            f"The scaffold {names[bad]} joins contigs of several genomes "
            f"({_first(list(genome_names[held]))}): a scaffold joins contigs of "
            "one genome."
        )

    # No base of a contig in two pieces.
    by_contig = np.lexsort((start, contig))
    overlap = (contig[by_contig][1:] == contig[by_contig][:-1]) & (
        start[by_contig][1:] < end[by_contig][:-1]
    )
    if overlap.any():
        row = int(by_contig[1:][np.argmax(overlap)])
        raise ValueError(
            f"Two pieces of {contig_names[contig[row]]} overlap: a base of a contig "
            "is in one piece at most."
        )

    unknown = sorted(set(circular) - set(names.tolist()))
    if unknown:
        raise ValueError(
            f"Circular scaffolds that are not scaffolds of the pieces: {_first(unknown)}."
        )
    # The scaffolds in the order of their genomes, the order given within one.
    by_genome = np.argsort(low, kind="stable")
    renumber = np.empty(len(by_genome), dtype=np.int64)
    renumber[by_genome] = np.arange(len(by_genome))
    scaffold = renumber[scaffold]
    placed = np.argsort(scaffold, kind="stable")
    sequences = pd.DataFrame(
        {
            "name": names[by_genome].astype(str),
            "genome_id": low[by_genome].astype(np.int64),
            "circular": np.isin(names[by_genome], list(circular)),
        }
    )
    stored_pieces = pd.DataFrame(
        {
            "scaffold_id": scaffold[placed],
            "contig_id": contig[placed],
            "start": start[placed],
            "end": end[placed],
            "orientation": orientation[placed],
            "gap": gaps[placed],
        }
    )
    return _Stored(
        depends_on=depends_on,
        parameters=parameters,
        digests=_digests(grp),
        sequences=sequences,
        pieces=stored_pieces,
        genomes=_genome_table(genomes, link_end_names(grp, LINK_END_GENOMES)),
    )


def write_scaffolds(
    uri: str | Path,
    pieces: pd.DataFrame,
    *,
    circular: str | Collection[str] = (),
    genomes: pd.DataFrame | None = None,
    gap: int = 0,
    parameters: Mapping[str, object] | None = None,
    depends_on: str | Sequence[str] = (),
    commands: Sequence[str] = (),
    source: MetaCooler | None = None,
) -> None:
    """Store the scaffolds of a map's genomes, in place.

    They replace the map's scaffolds, if any. The map is checked in full
    first, under its lock, and the scaffolds are written to a staged copy of
    the map, checked, and the copy, validated in full, replaces the map (see
    :mod:`metacooler.io.staging`): a failure leaves the map as it was.

    Args:
        uri: A ``.metacool`` path, or an entry of an ``.mmetacool``
            (``file.mmetacool::entries/<name>``).
        pieces: One row per piece of a contig, as :attr:`Scaffolds.pieces`
            gives them: ``scaffold``, the name of its scaffold (non-empty
            ASCII without whitespace); ``contig``, a contig of the map; and,
            optional, ``start`` and ``end`` on the contig, from 0, the end
            excluded (the whole contig without them), ``orientation`` (``1``
            or ``+`` as the assembly holds it, ``-1`` or ``-``
            reverse-complemented, ``0``, ``?`` or ``na`` unknown, the default)
            and ``gap``, the number of ``N`` before the piece (``0`` for the
            first piece of a scaffold). A scaffold's pieces come in the order
            given, along it; a scaffold joins contigs of one genome, its
            genome; no two pieces overlap on a contig. The scaffolds are stored
            in the order of their genomes, in the order given within one.
        circular: The scaffolds that close on themselves, by name.
        genomes: The tool's own table of the genomes, optional: ``genome``, a
            genome of the map, once, and any other column, stored as given (a
            status, a reason): one row per genome it reports on, scaffolded
            or not.
        gap: The number of ``N`` between two pieces of a scaffold, when
            *pieces* has no ``gap`` column.
        parameters: How they were found, stored as JSON (the group's
            ``parameters`` attribute); by convention ``tool`` (the command
            that finds them, which the warnings name) and ``version``.
        depends_on: What else than the genomes' contigs (``genome_id``,
            always) they were found from: ``pixels``, ``bins/<weight>`` for a
            weight the contacts were balanced with, ``contigs/<column>`` for a
            ``/contigs`` column read. A writer that changes one drops them;
            one that changes the assignment drops those of the genomes whose
            contigs it changes.
        commands: Command lines to append to ``metadata["commands"]``.
        source: The map they were found from, as opened for it: refused
            (``MapChangedError``) if its file changed since.

    Raises:
        ValueError: If a piece, a name, the genomes table or a ``depends_on``
            entry is not what the description above says.
    """
    from metacooler.api import MetaCooler
    from metacooler.io.staging import (
        check_source_depends,
        in_session,
        lock,
        staged_inplace,
    )
    from metacooler.io.weights import weight_columns

    try:
        stored_parameters = json.loads(
            json.dumps(dict(parameters or {}), default=str, allow_nan=False)
        )
    except (TypeError, ValueError) as exc:
        raise ValueError(f"parameters must be JSON: {exc}") from exc
    circular = [circular] if isinstance(circular, str) else list(circular)
    path, key = _map_group(uri)
    with lock(path):
        try:
            mc = MetaCooler(uri)
            if not in_session(uri):
                validate(uri)
        except MetaCoolerFormatError as exc:
            _hint_broken_scaffolds(uri, exc)
            raise
        with mc.open() as grp:
            entries = _check_depends(
                depends_on, grp["contigs"].keys(), weight_columns(grp["bins"])
            )
            built = _as_stored(
                pieces, circular, genomes, gap, stored_parameters, entries, grp
            )
        judged = check_source_depends(uri, source, entries)
        planned = [mc] if source is None or judged else [mc, source]
        with (
            staged_inplace(uri, planned=planned, touches=()) as staged,
            h5py.File(staged, "r+") as f,
        ):
            grp = f[key] if key else f
            if _SCRATCH in grp:
                del grp[_SCRATCH]
            try:
                node = grp.create_group(_SCRATCH, track_order=True)
                _write_group(node, built)
                # Checked before it replaces the map's, with errors that
                # name it.
                _check_scaffolds_structure(node)
                _check_scaffolds(node, grp)
                if SCAFFOLDS_GROUP in grp:
                    del grp[SCAFFOLDS_GROUP]
                grp.move(_SCRATCH, SCAFFOLDS_GROUP)
            finally:
                # A failure leaves no scratch group in the map written.
                if _SCRATCH in grp:
                    del grp[_SCRATCH]
            if commands:
                metadata = read_metadata(grp)
                append_history(metadata, "commands", commands)
                write_metadata(grp, metadata)
    logger.info(
        "Wrote %d scaffold(s) of %d genome(s), %d piece(s) of contigs, to %s",
        len(built.sequences),
        built.sequences["genome_id"].nunique(),
        len(built.pieces),
        uri,
    )


def drop_scaffolds(uri: str | Path) -> bool:
    """Remove the scaffolds of a map, in place.

    Through a staged copy of the map, under its lock (see
    :mod:`metacooler.io.staging`); a map without them is not written.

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
    from metacooler.io.staging import lock, staged_inplace

    path, key = _map_group(uri)
    with lock(path):
        # Resolves the URI without checking the map: drop_scaffolds is what
        # removes scaffolds that keep it from validating.
        mc = MetaCooler(uri, validate=False)
        if not is_metacooler(uri):
            raise ValueError(
                f"{uri} is not a .metacool map: its 'scaffolds' group, if any, is "
                "not metacooler's, and is left alone."
            )
        with mc.open() as grp:
            if SCAFFOLDS_GROUP not in grp:
                return False
        with (
            staged_inplace(uri, planned=mc, touches=()) as staged,
            h5py.File(staged, "r+") as f,
        ):
            grp = f[key] if key else f
            del grp[SCAFFOLDS_GROUP]
    return True


def _hint_broken_scaffolds(uri: str | Path, error: MetaCoolerFormatError) -> None:
    """Name ``drop_scaffolds`` when the scaffolds of the map fail the check."""
    path, key = _map_group(uri)
    with h5py.File(path, "r") as f:
        grp = f[key] if key else f
        node = grp.get(SCAFFOLDS_GROUP)
        if node is None:
            return
        try:
            if not isinstance(node, h5py.Group):
                raise MetaCoolerFormatError("/scaffolds is not a group")
            _check_scaffolds_structure(node)
            # Scaffolds that no longer match the map are not refused.
            if not changed_ends(grp, scaffolds_attributes(node).digests):
                _check_scaffolds(node, grp)
        except MetaCoolerFormatError:
            pass
        except (KeyError, ValueError, OSError):
            # Without the tables the scaffolds name, the error is the map's:
            # no hint.
            return
        else:
            return
    raise MetaCoolerFormatError(
        f"{error}. The /scaffolds group of {uri} fails the check: "
        f"drop_scaffolds({str(uri)!r}) removes it."
    ) from error


# ----------------------------------------------------------------------
# Derived data: what the writers keep, renumber or drop
# ----------------------------------------------------------------------
def stale_scaffolds(
    grp: h5py.Group,
    *,
    pixels: bool = False,
    contig_columns: Iterable[str] = (),
    weights: Iterable[str] = (),
) -> list[str]:
    """What, of what the scaffolds of a map depend on, an edit changes.

    The assignment is not one of these: an edit of it keeps the scaffolds of
    the genomes whose contigs it leaves alone (:func:`carry_scaffolds`).

    Args:
        grp: The map's group.
        pixels: The edit changes the contacts.
        contig_columns: ``/contigs`` columns the edit adds, replaces or drops.
        weights: Weight columns of ``/bins`` the edit replaces or drops.

    Returns:
        The ``depends_on`` entries of the scaffolds that the edit changes;
        none for a map without scaffolds. Scaffolds whose attributes cannot
        be read are stale whatever the edit changes.
    """
    node = grp.get(SCAFFOLDS_GROUP)
    changed = {
        *([DEPENDS_ON_PIXELS] if pixels else []),
        *(f"{CONTIG_COLUMN_PREFIX}{c}" for c in contig_columns),
        *(f"{WEIGHT_PREFIX}{w}" for w in weights),
    }
    if not isinstance(node, h5py.Group) or not changed:
        return []
    try:
        needs = scaffolds_attributes(node).depends_on
    except MetaCoolerFormatError:
        return sorted(changed)
    return [entry for entry in needs if entry in changed]


def _parameters_of(node: h5py.Group) -> dict | None:
    """The parameters of stored scaffolds, or ``None`` if unreadable."""
    try:
        return scaffolds_attributes(node).parameters
    except MetaCoolerFormatError:
        return None


def warn_dropped_scaffolds(
    entries: Iterable[str], parameters: Mapping[str, object] | None
) -> None:
    """Say that the scaffolds of a map were dropped, found from *entries*
    (``depends_on`` entries), which an edit changed."""
    logger.warning(
        "Dropped the scaffolds of the genomes: they were found from %s, which "
        "this edit changed. %s%s.",
        _described(entries),
        _REFIND,
        _tool_of(parameters),
    )


def drop_stale_scaffolds(
    grp: h5py.Group,
    *,
    pixels: bool = False,
    contig_columns: Iterable[str] = (),
    weights: Iterable[str] = (),
) -> bool:
    """Delete the scaffolds of a map that an edit makes stale, and say so.

    Args:
        grp: The map's group, open for writing.
        pixels: The edit changes the contacts.
        contig_columns: ``/contigs`` columns the edit adds, replaces or drops.
        weights: Weight columns of ``/bins`` the edit replaces or drops.

    Returns:
        Whether they were deleted.
    """
    stale = stale_scaffolds(
        grp, pixels=pixels, contig_columns=contig_columns, weights=weights
    )
    if not stale:
        return False
    parameters = _parameters_of(grp[SCAFFOLDS_GROUP])
    del grp[SCAFFOLDS_GROUP]
    warn_dropped_scaffolds(stale, parameters)
    return True


def warn_scaffolds_not_carried(uri: str | Path, output: str | Path, why: str) -> None:
    """Say that the scaffolds of *uri* are not in *output*, and why."""
    logger.warning(
        "The scaffolds of the genomes of %s are not carried to %s: %s. %s.",
        uri,
        output,
        why,
        _REFIND,
    )


def _genome_moves(
    old_genome: np.ndarray,
    new_genome: np.ndarray,
    contig_map: np.ndarray,
    n_old: int,
    n_new: int,
) -> np.ndarray:
    """The row in the new map of each genome of the old one whose contigs are,
    there, every contig of one genome; ``-1`` for the others.

    Args:
        old_genome: The genome of each contig of the old map.
        new_genome: The genome of each contig of the new map.
        contig_map: The new row of each old contig, ``-1`` for none.
        n_old: The genomes of the old map.
        n_new: The genomes of the new map.
    """
    rows = np.asarray(contig_map, dtype=np.int64)
    there = np.full(len(rows), -1, dtype=np.int64)
    present = rows >= 0
    there[present] = new_genome[rows[present]]
    low = np.full(n_old, np.iinfo(np.int64).max, dtype=np.int64)
    high = np.full(n_old, -2, dtype=np.int64)
    np.minimum.at(low, old_genome, there)
    np.maximum.at(high, old_genome, there)
    count_old = np.bincount(old_genome, minlength=n_old)
    count_new = np.bincount(new_genome, minlength=n_new)
    kept = (count_old > 0) & (low == high) & (low >= 0)
    kept[kept] = count_new[low[kept]] == count_old[kept]
    return np.where(kept, low, -1)


def _renumbered(
    stored: _Stored, move: np.ndarray, contig_map: np.ndarray, target: h5py.Group
) -> tuple[_Stored, np.ndarray]:
    """*stored*, but the scaffolds and the rows of the genomes that *move*
    drops (``-1``), the others' genomes and contigs moved to their rows in
    the map *target*, sorted again, and its digests *target*'s.

    Returns:
        The scaffolds kept, and the old rows of the genomes dropped (those
        with scaffolds or a row of the tool's table).
    """
    sequences, pieces = stored.sequences, stored.pieces
    genome = _ids(sequences, "genome_id")
    kept = move[genome] >= 0
    rows = np.flatnonzero(kept)
    rows = rows[np.argsort(move[genome[rows]], kind="stable")]
    renumber = np.full(len(sequences), -1, dtype=np.int64)
    renumber[rows] = np.arange(len(rows))
    new_sequences = sequences.iloc[rows].reset_index(drop=True)
    new_sequences["genome_id"] = move[genome[rows]]
    scaffold = _ids(pieces, "scaffold_id")
    held = kept[scaffold]
    new_pieces = pieces[held].copy()
    new_pieces["scaffold_id"] = renumber[scaffold[held]]
    new_pieces["contig_id"] = np.asarray(contig_map, dtype=np.int64)[
        _ids(pieces, "contig_id")[held]
    ]
    new_pieces = new_pieces.iloc[
        np.argsort(new_pieces["scaffold_id"].to_numpy(), kind="stable")
    ].reset_index(drop=True)
    lost = genome[~kept]
    table = stored.genomes
    if table is not None:
        told = _ids(table, SCAFFOLD_GENOME_KEY)
        stays = move[told] >= 0
        lost = np.concatenate([lost, told[~stays]])
        table = table[stays].copy()
        table[SCAFFOLD_GENOME_KEY] = move[told[stays]]
        table = table.iloc[
            np.argsort(table[SCAFFOLD_GENOME_KEY].to_numpy(), kind="stable")
        ].reset_index(drop=True)
    carried = _Stored(
        depends_on=stored.depends_on,
        parameters=stored.parameters,
        digests=_digests(target),
        sequences=new_sequences,
        pieces=new_pieces,
        genomes=table,
    )
    return carried, np.unique(lost)


def carry_scaffolds(
    source: h5py.Group,
    target: h5py.Group,
    *,
    contig_map: np.ndarray | None = None,
    assignment: tuple[np.ndarray, np.ndarray] | None = None,
    pixels: bool = False,
    contig_columns: Iterable[str] = (),
    weights: Iterable[str] = (),
) -> bool:
    """Carry a map's scaffolds into a map made from it, or keep them,
    renumbered, in a map edited in place.

    They are dropped whole, with a warning, when the writer changes what
    else they depend on (*pixels*, *contig_columns*, *weights*: as
    :func:`stale_scaffolds` takes them); when, carried to a new map, they no
    longer match the source (see :mod:`metacooler.io.unmatched`; a writer
    that renumbers a map in place drops them first); or when no
    *contig_map* says where the contigs went and *target*'s are not the
    source's. Otherwise the
    scaffolds of each genome whose contigs are, in *target*, every contig of
    one genome -- whatever its name or row there -- are carried, with the
    genome's row of the tool's table, their genome and contigs renumbered;
    those of a genome that lost or gained a contig are dropped, with a
    warning naming it. The group goes when nothing of it is left but the
    genomes kept nothing (scaffolds that the map's genomes, as they were,
    held none of). The new map's genomes and contigs must be written already.

    Args:
        source: The source map's group (the file root for a ``.metacool``).
        target: The new map's group, which must not hold ``/scaffolds``; or
            *source* itself, edited in place.
        contig_map: The new row of each source contig, ``-1`` for none;
            ``None`` for the same contigs, row for row.
        assignment: For a map edited in place, its genomes before the edit:
            their names, and the genome row of each contig. Read from
            *source* otherwise.
        pixels: The writer changes the contacts.
        contig_columns: ``/contigs`` columns the writer changes.
        weights: Weight columns the writer changes, or does not carry.

    Returns:
        Whether *target* holds scaffolds.

    Raises:
        MetaCoolerFormatError: If the scaffolds of the source cannot be read.
    """
    node = source.get(SCAFFOLDS_GROUP)
    if not isinstance(node, h5py.Group):
        return False
    in_place = source == target
    stale = stale_scaffolds(
        source, pixels=pixels, contig_columns=contig_columns, weights=weights
    )
    if stale:
        warn_dropped_scaffolds(stale, _parameters_of(node))
        if in_place:
            del source[SCAFFOLDS_GROUP]
        return False
    stored = _read_group(node)
    if not in_place and dropped_unmatched(source, SCAFFOLDS_GROUP, stored.digests):
        return False
    if assignment is None:
        genome_names = link_end_names(source, LINK_END_GENOMES)
        old_genome = np.asarray(source["contigs"]["genome_id"][()]).astype(np.int64)
    else:
        genome_names, old_genome = assignment
        old_genome = np.asarray(old_genome, dtype=np.int64)
    if contig_map is None:
        if stored.digests[LINK_END_CONTIGS] != link_end_digest(
            target, LINK_END_CONTIGS
        ):
            logger.warning(
                "Dropped the scaffolds of the genomes: the map written does not "
                "have the contigs they are pieces of. %s%s.",
                _REFIND,
                _tool_of(stored.parameters),
            )
            if in_place:
                del source[SCAFFOLDS_GROUP]
            return False
        contig_map = np.arange(len(old_genome), dtype=np.int64)
    new_genome = np.asarray(target["contigs"]["genome_id"][()]).astype(np.int64)
    n_new = len(target["genomes"]["name"])
    move = _genome_moves(old_genome, new_genome, contig_map, len(genome_names), n_new)
    carried, lost = _renumbered(stored, move, contig_map, target)
    if len(lost):
        logger.warning(
            "Dropped the scaffolds of %d genome(s) whose contigs this edit "
            "changed: %s. %s%s.",
            len(lost),
            _first(list(np.asarray(genome_names, dtype=object)[lost])),
            _REFIND,
            _tool_of(stored.parameters),
        )
    told = 0 if carried.genomes is None else len(carried.genomes)
    same = bool(np.all(move[np.bincount(old_genome, minlength=len(move)) > 0] >= 0))
    same = same and len(np.unique(move[move >= 0])) == len(np.unique(new_genome))
    if in_place:
        del source[SCAFFOLDS_GROUP]
    if not len(carried.sequences) and not told and not same:
        if not len(lost):
            # Scaffolds of none of the genomes as they were: what they say,
            # that the tool found none, may not hold of the new ones.
            logger.warning(
                "Dropped the scaffolds of the genomes, which held none: the "
                "genomes they were found of changed their contigs. %s%s.",
                _REFIND,
                _tool_of(stored.parameters),
            )
        return False
    _write_group(target.create_group(SCAFFOLDS_GROUP, track_order=True), carried)
    return True


def scaffolds_digest(grp: h5py.Group, weights: Iterable[str]) -> str:
    """A digest of the scaffolds of a map, of their values, to compare two
    maps' (``merge``): empty for a map without them, or whose scaffolds were
    found from its contacts or from one of *weights*, which a map that sums
    other contacts does not keep."""
    node = grp.get(SCAFFOLDS_GROUP)
    if not isinstance(node, h5py.Group) or stale_scaffolds(
        grp, pixels=True, weights=weights
    ):
        return ""
    stored = _read_group(node)
    digest = hashlib.sha256()
    attributes = {
        "depends_on": stored.depends_on,
        "parameters": stored.parameters,
        "digests": stored.digests,
    }
    digest.update(json.dumps(attributes, sort_keys=True).encode())
    for name, table in (
        (SCAFFOLD_SEQUENCES, stored.sequences),
        (SCAFFOLD_PIECES, stored.pieces),
        (SCAFFOLD_GENOMES, stored.genomes),
    ):
        if table is None:
            continue
        for column in table.columns:
            values = json.dumps(table[column].tolist(), default=str)
            digest.update(f"{name}/{column}:{values}".encode())
    return digest.hexdigest()


# ----------------------------------------------------------------------
# AGP
# ----------------------------------------------------------------------
def read_agp(path: str | Path) -> pd.DataFrame:
    """The scaffolds of an AGP file (AGP 2.1, 2.0 or 1.1), as
    :func:`write_scaffolds` takes them.

    Each object is a scaffold; each line of a sequence component (``W``, or
    any of ``A``, ``D``, ``F``, ``G``, ``O``, ``P``) a piece of a contig; each
    gap line (``N``, ``U``) a gap before the next piece. The lines of an
    object follow one another, its coordinates follow its lines, and it
    neither starts nor ends with a gap. Comment lines (``#``) are skipped.

    Args:
        path: The AGP file.

    Returns:
        One row per component, in the order of the file: ``scaffold`` (the
        object), ``contig`` (the component), ``start`` and ``end`` (from 0,
        the end excluded: ``component_beg - 1`` and ``component_end``),
        ``orientation`` (``1`` for ``+``, ``-1`` for ``-``, ``0`` for ``?``,
        ``0`` or ``na``) and ``gap`` (the gap lines before it, in bp; ``0``
        for the first component of an object).

    Raises:
        ValueError: If a line is not what AGP says, naming it, or the file
            holds no component.
    """
    rows: list[tuple[str, str, int, int, int, int]] = []
    finished: set[str] = set()
    current: str | None = None
    expected, pending, pending_line, components = 1, 0, 0, 0

    def fail(number: int, message: str) -> ValueError:
        return ValueError(f"{path}, line {number}: {message}")

    def whole(text: str, number: int, what: str) -> int:
        try:
            value = int(text)
        except ValueError:
            raise fail(number, f"{what} is a whole number, got {text!r}") from None
        if value <= 0:
            raise fail(number, f"{what} is 1 or more, got {value}")
        return value

    with open(path, encoding="utf-8") as handle:
        for number, raw in enumerate(handle, 1):
            line = raw.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 6:
                raise fail(
                    number,
                    "an AGP line holds 9 columns, separated by tabs: object, "
                    "object_beg, object_end, part_number, component_type, then "
                    "the component or the gap",
                )
            name, begin, finish, _, kind = (field.strip() for field in fields[:5])
            if name != current:
                if pending:
                    raise fail(
                        pending_line,
                        f"the object {current} ends with a gap: a scaffold ends "
                        "with a piece of a contig",
                    )
                if name in finished:
                    raise fail(
                        number,
                        f"the lines of the object {name} do not follow one another",
                    )
                finished.add(name)
                current, expected, components = name, 1, 0
            first = whole(begin, number, "object_beg")
            last = whole(finish, number, "object_end")
            if first != expected or last < first:
                raise fail(
                    number,
                    f"the line spans [{first}, {last}] of the object {name}, whose "
                    f"next base is {expected}",
                )
            span = last - first + 1
            expected = last + 1
            if kind in _AGP_GAPS:
                length = whole(fields[5].strip(), number, "gap_length")
                if length != span:
                    raise fail(
                        number, f"the gap is {length} bp long, but spans {span} bp"
                    )
                if not components:
                    raise fail(
                        number,
                        f"the object {name} starts with a gap: a scaffold starts "
                        "with a piece of a contig",
                    )
                pending, pending_line = pending + length, number
            elif kind in _AGP_SEQUENCES:
                if len(fields) < 9:
                    raise fail(
                        number,
                        "a component line holds 9 columns: the component, its "
                        "begin and end, and its orientation",
                    )
                contig = fields[5].strip()
                low = whole(fields[6].strip(), number, "component_beg")
                high = whole(fields[7].strip(), number, "component_end")
                if high < low or high - low + 1 != span:
                    raise fail(
                        number,
                        f"the component spans [{low}, {high}] of {contig}, but "
                        f"{span} bp of the object",
                    )
                sign = fields[8].strip()
                if sign not in _ORIENTATIONS or sign in ("1", "-1"):
                    raise fail(
                        number,
                        f"orientation is +, -, ?, 0 or na, got {sign!r}",
                    )
                rows.append((name, contig, low - 1, high, _ORIENTATIONS[sign], pending))
                pending, components = 0, components + 1
            else:
                raise fail(
                    number,
                    f"component_type is W (or A, D, F, G, O, P) for a piece of a "
                    f"contig, N or U for a gap, got {kind!r}",
                )
    if pending:
        raise fail(
            pending_line,
            f"the object {current} ends with a gap: a scaffold ends with a piece "
            "of a contig",
        )
    if not rows:
        raise ValueError(f"{path} holds no component: it lays out no scaffold.")
    return pd.DataFrame(rows, columns=list(PIECE_COLUMNS)).astype(
        {"start": np.int64, "end": np.int64, "orientation": np.int8, "gap": np.int64}
    )


def _agp(scaffolds: Scaffolds) -> pd.DataFrame:
    """The lines of the AGP file of *scaffolds* (AGP 2.1): a gap line ``N``
    before each piece that follows a gap, then the piece's line ``W``."""
    pieces = scaffolds.pieces
    size = (pieces["end"] - pieces["start"]).to_numpy(dtype=np.int64)
    gap = pieces["gap"].to_numpy(dtype=np.int64)
    by = pieces["scaffold"]
    reach = pd.Series(gap + size).groupby(by.to_numpy(), sort=False).cumsum()
    finish = reach.to_numpy(dtype=np.int64)
    begin = finish - size + 1
    gapped = gap > 0
    lines = pd.Series(gapped.astype(np.int64) + 1)
    part = lines.groupby(by.to_numpy(), sort=False).cumsum().to_numpy(dtype=np.int64)
    found = scaffolds.depends_on
    evidence = "proximity_ligation" if DEPENDS_ON_PIXELS in found else "unspecified"
    orient = pieces["orientation"].map(_AGP_ORIENTATION).to_numpy(dtype=object)
    order = np.arange(len(pieces), dtype=np.int64)
    components = pd.DataFrame(
        {
            "order": 2 * order + 1,
            "object": by.to_numpy(dtype=object),
            "object_beg": begin,
            "object_end": finish,
            "part_number": part,
            "component_type": "W",
            "c6": pieces["contig"].to_numpy(dtype=object),
            "c7": (pieces["start"] + 1).to_numpy(dtype=np.int64).astype(str),
            "c8": pieces["end"].to_numpy(dtype=np.int64).astype(str),
            "c9": orient,
        }
    )
    gaps = pd.DataFrame(
        {
            "order": 2 * order[gapped],
            "object": by.to_numpy(dtype=object)[gapped],
            "object_beg": begin[gapped] - gap[gapped],
            "object_end": begin[gapped] - 1,
            "part_number": part[gapped] - 1,
            "component_type": "N",
            "c6": gap[gapped].astype(str),
            "c7": "scaffold",
            "c8": "yes",
            "c9": evidence,
        }
    )
    return (
        pd.concat([components, gaps], ignore_index=True)
        .sort_values("order", kind="stable")
        .drop(columns="order")
    )


# ----------------------------------------------------------------------
# Export
# ----------------------------------------------------------------------
def _selected(
    scaffolds: Scaffolds,
    genomes: Sequence[str] | None,
    known: Collection[str],
    uri: str,
) -> Scaffolds:
    """*scaffolds*, of *genomes* alone (every one with ``None``).

    Raises:
        KeyError: If a genome is not one of the map's, *known*.
    """
    if genomes is None:
        return scaffolds
    known = set(known)
    missing = [name for name in genomes if name not in known]
    if missing:
        raise KeyError(f"Not genomes of {uri}: {_first(missing)}.")
    keep = scaffolds.sequences["genome"].isin(list(genomes)).to_numpy(dtype=bool)
    names = set(scaffolds.sequences["name"][keep])
    return Scaffolds(
        sequences=scaffolds.sequences[keep].reset_index(drop=True),
        pieces=scaffolds.pieces[scaffolds.pieces["scaffold"].isin(names)].reset_index(
            drop=True
        ),
        contigs=scaffolds.contigs[
            scaffolds.contigs["scaffold"].isin(names)
        ].reset_index(drop=True),
        genomes=scaffolds.genomes[scaffolds.genomes["genome"].isin(list(genomes))],
        depends_on=scaffolds.depends_on,
        parameters=scaffolds.parameters,
    )


#: The bases of the contigs a batch of scaffolds' FASTA records are read
#: from, about: a batch is of whole scaffolds.
_BATCH_BASES = 1 << 24


def _fasta_writer(scaffolds: Scaffolds, fetch: Callable[[list[str]], Iterable[bytes]]):
    """What writes the sequence of each scaffold of *scaffolds*, one record
    each, its gaps as ``N``: the bases of its contigs *fetch* gives, given the
    names of those of a batch of scaffolds (about :data:`_BATCH_BASES` of
    them), in that order."""
    from metacooler.io.fasta import _Wrapped

    def write(handle: BinaryIO) -> None:
        pieces = scaffolds.pieces
        circular = dict(
            zip(
                scaffolds.sequences["name"],
                scaffolds.sequences["circular"],
                strict=True,
            )
        )
        columns = list(
            zip(*(pieces[column].tolist() for column in PIECE_COLUMNS), strict=True)
        )
        wrapped = _Wrapped(handle)
        current = None
        for batch in _scaffold_batches(columns):
            contigs = list(dict.fromkeys(piece[1] for piece in batch))
            bases_of = dict(zip(contigs, fetch(contigs), strict=True))
            for name, contig, start, end, orientation, gap in batch:
                if name != current:
                    wrapped.close()
                    topology = " [topology=circular]" if circular[name] else ""
                    handle.write(f">{name}{topology}\n".encode())
                    current = name
                if gap:
                    wrapped.write(b"N" * int(gap))
                bases = bases_of[contig][start:end]
                if orientation == -1:
                    bases = bases.translate(_COMPLEMENT)[::-1]
                wrapped.write(bases)
        wrapped.close()

    return write


def _scaffold_batches(pieces: list[tuple]) -> list[list[tuple]]:
    """*pieces* (rows of :data:`PIECE_COLUMNS`, a scaffold's together) cut
    into batches of whole scaffolds of about :data:`_BATCH_BASES` bases."""
    batches: list[list[tuple]] = []
    first, held = 0, 0
    for i, piece in enumerate(pieces):
        if held >= _BATCH_BASES and piece[0] != pieces[i - 1][0]:
            batches.append(pieces[first:i])
            first, held = i, 0
        held += int(piece[3]) - int(piece[2])
    if first < len(pieces):
        batches.append(pieces[first:])
    return batches


def export_scaffolds(
    uri: str | Path,
    *,
    agp: str | Path | None = None,
    fasta: str | Path | None = None,
    assembly: str | Path | None = None,
    genomes: str | Sequence[str] | None = None,
    force: bool = False,
    temp_dir: str | Path | None = None,
) -> None:
    """Write the scaffolds of a map as AGP, or their sequences as FASTA.

    Args:
        uri: A ``.metacool`` path, or an entry of an ``.mmetacool``.
        agp: Where to write them as AGP 2.1: a gap line ``N`` of type
            ``scaffold`` before each piece that follows a gap, its linkage
            ``yes``, its evidence ``proximity_ligation`` for scaffolds found
            from the contacts (``pixels``), ``unspecified`` otherwise. AGP
            holds no circularity.
        fasta: Where to write their sequences: one record per scaffold, named
            after it (`` [topology=circular]`` after the name of a circular
            one), its pieces' bases, reverse-complemented where a piece is,
            and its gaps as ``N``, wrapped at 80 columns.
        assembly: The assembly the map was made from, which *fasta* reads
            the contigs from: FASTA, plain or gzip-compressed, or a pipe.
            Every contig of a scaffold must be in it, with the map's length --
            and with the bases whose md5s the map records, if it stores its
            sequences (``/sequences``). ``None``: the bases the map stores.
        genomes: Write the scaffolds of these genomes alone.
        force: Overwrite an output that exists.
        temp_dir: Where to copy a gzip-compressed or piped assembly, plain.

    Raises:
        ValueError: If neither output is given, *assembly* is given without
            *fasta*, or the map holds no scaffolds; or the assembly is not
            that of the map; or, without *assembly*, the map stores no bases
            of its contigs.
        KeyError: If a genome is not one of the map's.
        FileExistsError: If an output exists and *force* is False.
    """
    from metacooler.api import MetaCooler
    from metacooler.io.fasta import _assembly, _bases, _find_records, _write_files

    if fasta is None and assembly is not None:
        raise ValueError(
            "assembly is what fasta, the scaffolds' sequences, is written from: "
            "give fasta too."
        )
    if agp is None and fasta is None:
        raise ValueError("Nothing to write: give agp, fasta, or both.")
    if isinstance(genomes, str):
        genomes = [genomes]
    outputs = [Path(p) for p in (agp, fasta) if p is not None]
    if len(outputs) == 2 and outputs[0].resolve() == outputs[1].resolve():
        raise ValueError("agp and fasta are one file: give each its own.")
    inputs = [uri] if assembly is None else [uri, assembly]
    for output in outputs:
        check_output_path(output, force, inputs=inputs, defer_removal=True)
    mc = MetaCooler(uri)
    scaffolds = mc.scaffolds
    if scaffolds is None:
        raise ValueError(
            f"{uri} holds no scaffolds: store them first (metacooler scaffolds "
            "add, or metacooler.write_scaffolds)."
        )
    scaffolds = _selected(scaffolds, genomes, mc.genomes["name"].astype(str), str(uri))
    sequences = mc.sequences
    if (
        fasta is not None
        and assembly is None
        and not (sequences is not None and sequences.has_bases)
    ):
        raise ValueError(
            f"{mc.uri} holds "
            + ("the md5s of its contigs alone" if sequences else "no sequences")
            + ": give the assembly it was made from to write the scaffolds' "
            "sequences from, or store its sequences in it first (metacooler "
            "sequences add)."
        )
    plan = []
    if agp is not None:
        lines = _agp(scaffolds)

        def write_agp(handle: BinaryIO) -> None:
            handle.write(f"##agp-version\t{AGP_VERSION}\n".encode())
            handle.write(lines.to_csv(sep="\t", header=False, index=False).encode())

        plan.append((Path(agp), write_agp))
    if fasta is None:
        _write_files(plan)
    elif assembly is None:
        from metacooler.io.sequences import StoredBases

        rows = pd.Index(mc.contigs["name"].astype(str))
        with StoredBases(mc) as stored:

            def stored_bases(contigs: list[str]) -> Iterable[bytes]:
                return stored.bases(rows.get_indexer(contigs))

            plan.append((Path(fasta), _fasta_writer(scaffolds, stored_bases)))
            _write_files(plan)
    else:
        used = sorted(set(scaffolds.pieces["contig"]))
        lengths = mc.contigs.set_index("name")["length"][used]
        temp = None if temp_dir is None else Path(temp_dir)
        with _assembly(Path(assembly), temp) as data:
            records = _find_records(data, set(used), Path(assembly))
            _check_bases(data, records, lengths, Path(assembly), str(uri))
            if sequences is not None:
                from metacooler.io.sequences import check_records

                md5 = sequences.contigs.set_index("contig")["md5"][used]
                check_records(
                    data,
                    records,
                    np.asarray(used, dtype=object),
                    md5.to_numpy(dtype=object),
                    Path(assembly),
                    str(mc.uri),
                )

            def assembly_bases(contigs: list[str]) -> Iterable[bytes]:
                return [_bases(data, records[contig]) for contig in contigs]

            plan.append((Path(fasta), _fasta_writer(scaffolds, assembly_bases)))
            _write_files(plan)
    logger.info(
        "Wrote %d scaffold(s) of %d genome(s) to %s",
        len(scaffolds.sequences),
        scaffolds.sequences["genome"].nunique(),
        " and ".join(str(output) for output in outputs),
    )


def _check_bases(
    data: bytes | mmap.mmap,
    records: Mapping,
    lengths: pd.Series,
    fasta: Path,
    uri: str,
) -> None:
    """Refuse an assembly whose record of a contig of the scaffolds holds
    another number of bases than the map's length (*lengths*, by contig
    name): the pieces, which count the contig's bases, would not be the map's.

    Raises:
        ValueError: Naming the contigs.
    """
    from metacooler.io.fasta import _bases

    names = lengths.index.tolist()
    found = np.array(
        [len(_bases(data, records[name])) for name in names], dtype=np.int64
    )
    wrong = np.flatnonzero(found != lengths.to_numpy(dtype=np.int64))
    if len(wrong):
        shown = [
            f"{names[i]} ({found[i]} bases in the FASTA, {lengths.iloc[i]} bp in the map)"
            for i in wrong.tolist()
        ]
        raise ValueError(
            f"{len(wrong)} contig(s) of the scaffolds hold another number of bases "
            f"in {fasta} than in {uri}, so it is not the assembly of this map: "
            f"{_first(shown)}."
        )
