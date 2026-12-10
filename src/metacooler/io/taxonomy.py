"""The ``/taxonomy`` group: the lineages of a map's genomes.

A tool that classifies genomes finds the lineage of each: the taxon it places
the genome in at each rank, from its domain down -- GTDB-Tk for bacteria and
archaea, geNomad for viruses. This group keeps one lineage per genome, with
the tool that found it, its version and its database (:func:`write_taxonomy`);
``metacooler taxonomy add`` stores those of the tools' tables
(:func:`read_lineages`). :class:`metacooler.MetaCooler` reads them back
(``taxonomy``). See ``docs/format.md#taxonomy`` for the layout.

A lineage describes the contigs the genome held when the tool classified it:
its row records their fingerprint (:mod:`metacooler.fingerprints`). A reader
does not show the lineage of a genome whose contigs changed since, and a
writer that moves contigs between genomes carries each lineage to the genome
that holds its contigs -- the same genome, or the one it was renamed to --
and drops the others (:func:`carry_taxonomy`).
"""

from __future__ import annotations

import hashlib
import json
import logging
from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import h5py
import numpy as np
import pandas as pd

from metacooler.fingerprints import genome_fingerprints
from metacooler.io._utils import (
    append_history,
    read_metadata,
    read_user_table,
    write_column,
    write_metadata,
)
from metacooler.io.columns import named
from metacooler.io.links import _map_group
from metacooler.qc import UNBINNED_GENOME
from metacooler.schema import (
    TAXONOMY_GROUP,
    TAXONOMY_RANKS,
    TAXONOMY_SOURCE_KEYS,
    TAXONOMY_TABLE,
    MetaCoolerFormatError,
    _check_taxonomy,
    _check_taxonomy_structure,
    _decode_text,
    is_metacooler,
    taxonomy_sources,
    validate,
)

if TYPE_CHECKING:
    from metacooler.api import MetaCooler

logger = logging.getLogger("metacooler")

#: Where :func:`write_taxonomy` builds the new group before it replaces
#: ``/taxonomy``.
_SCRATCH = ".taxonomy-scratch"

#: The prefix of each rank in a lineage written as text: GTDB's, ``d__`` to
#: ``s__``, and ``r__`` and ``k__`` for the realm and the kingdom of a virus.
RANK_PREFIXES = {
    "d": "domain",
    "r": "realm",
    "k": "kingdom",
    "p": "phylum",
    "c": "class",
    "o": "order",
    "f": "family",
    "g": "genus",
    "s": "species",
}

#: The ranks of a lineage of geNomad, in its order: ``Viruses`` its domain.
GENOMAD_RANKS = ("domain", "realm", "kingdom", "phylum", "class", "order", "family")

#: The formats :func:`read_lineages` reads, and the tool of each.
FORMATS = ("gtdbtk", "genomad", "table")
FORMAT_TOOLS = {"gtdbtk": "GTDB-Tk", "genomad": "geNomad"}

#: The columns of the table :func:`write_taxonomy` takes (any rank may be
#: missing), and of the one ``MetaCooler.taxonomy`` gives.
LINEAGE_COLUMNS = ("genome", *TAXONOMY_RANKS)
TAXONOMY_COLUMNS = (*LINEAGE_COLUMNS, *TAXONOMY_SOURCE_KEYS)

#: How geNomad names a provirus: its contig, then this, then where it is.
_PROVIRUS = "|provirus_"


@dataclass(frozen=True)
class _Stored:
    """A ``/taxonomy`` group in memory, as it is stored."""

    #: ``@sources``: the tool, version and database of each source.
    sources: list[dict]
    #: ``table/``, sorted by genome.
    genome: np.ndarray
    source: np.ndarray
    fingerprint: np.ndarray
    #: One column per rank, as text (empty for a rank not assigned).
    ranks: pd.DataFrame


def _write_group(group: h5py.Group, stored: _Stored) -> None:
    """Write *stored* into the empty *group* (see docs/format.md#taxonomy)."""
    group.attrs["sources"] = json.dumps(stored.sources)
    table = group.create_group(TAXONOMY_TABLE, track_order=True)
    write_column(table, "genome_id", stored.genome, np.int32)
    write_column(table, "source", stored.source, np.int32)
    write_column(table, "fingerprint", stored.fingerprint, np.uint64)
    for rank in TAXONOMY_RANKS:
        write_column(table, rank, stored.ranks[rank].to_numpy(dtype=object))


def _read_group(group: h5py.Group) -> _Stored:
    """Read a stored ``/taxonomy`` group."""
    sources = taxonomy_sources(group)
    table = group[TAXONOMY_TABLE]
    ranks = pd.DataFrame(
        {
            rank: np.asarray(_decode_text(table[rank][()]), dtype=object).astype(str)
            for rank in TAXONOMY_RANKS
        }
    )
    return _Stored(
        sources=sources,
        genome=np.asarray(table["genome_id"][()], dtype=np.int64),
        source=np.asarray(table["source"][()], dtype=np.int64),
        fingerprint=np.asarray(table["fingerprint"][()], dtype=np.uint64),
        ranks=ranks,
    )


def _genome_names(grp: h5py.Group) -> np.ndarray:
    """The names of a map's genomes, by row, as ``str``."""
    return np.asarray(_decode_text(grp["genomes"]["name"][()]), dtype=object).astype(
        str
    )


def _fingerprints(grp: h5py.Group) -> np.ndarray:
    """The fingerprint of each genome of a map, from the contigs it holds."""
    contigs = grp["contigs"]
    return genome_fingerprints(
        contigs["name"][()], contigs["genome_id"][()], len(grp["genomes"]["name"])
    )


def _fresh(stored: _Stored, fingerprints: np.ndarray) -> np.ndarray:
    """Which rows describe the contigs their genome holds: a genome of the
    map whose fingerprint is the row's."""
    inside = stored.genome < len(fingerprints)
    fresh = np.zeros(len(stored.genome), dtype=bool)
    fresh[inside] = fingerprints[stored.genome[inside]] == stored.fingerprint[inside]
    return fresh


def _row_names(genome: np.ndarray, names: np.ndarray) -> list[str]:
    """The genome of each row, by name; ``#<id>`` for a genome the map no
    longer has."""
    return [str(names[g]) if g < len(names) else f"#{g}" for g in genome.tolist()]


def read_taxonomy(
    grp: h5py.Group,
    genome_names: np.ndarray | None = None,
    fingerprints: np.ndarray | None = None,
) -> tuple[pd.DataFrame, list[str]]:
    """The lineages of a map's genomes, named, but those of the genomes whose
    contigs changed since they were found.

    Args:
        grp: The map's group, which holds ``/taxonomy``.
        genome_names: The map's genome names, by row; read from *grp*
            without.
        fingerprints: The fingerprint of each genome of the map, from its
            contigs; computed from *grp* without.

    Returns:
        One row per lineage shown, by genome (:data:`TAXONOMY_COLUMNS`), and
        the genomes whose lineage is not shown.
    """
    stored = _read_group(grp[TAXONOMY_GROUP])
    names = _genome_names(grp) if genome_names is None else np.asarray(genome_names)
    if fingerprints is None:
        fingerprints = _fingerprints(grp)
    fresh = _fresh(stored, np.asarray(fingerprints, dtype=np.uint64))
    frame = pd.DataFrame(
        {"genome": np.asarray(names, dtype=object)[stored.genome[fresh]]}
    )
    for rank in TAXONOMY_RANKS:
        frame[rank] = stored.ranks[rank].to_numpy(dtype=object)[fresh]
    source = stored.source[fresh]
    for key in TAXONOMY_SOURCE_KEYS:
        values = np.array([entry[key] for entry in stored.sources], dtype=object)
        frame[key] = values[source]
    return frame, _row_names(stored.genome[~fresh], names)


# ----------------------------------------------------------------------
# Writing
# ----------------------------------------------------------------------
def _text(values: pd.Series) -> pd.Series:
    """*values* as stripped text, a missing value empty."""
    return values.astype(object).where(values.notna(), "").astype(str).str.strip()


def _lineages(lineages: pd.DataFrame) -> pd.DataFrame:
    """The table given, checked: ``genome`` and every rank, as text."""
    if "genome" not in lineages.columns:
        raise ValueError("The table of the lineages lacks the column genome.")
    other = [
        str(column)
        for column in lineages.columns
        if column != "genome" and column not in TAXONOMY_RANKS
    ]
    if other:
        raise ValueError(
            f"The table of the lineages holds column(s) that are no rank: "
            f"{', '.join(other)}. The ranks are {', '.join(TAXONOMY_RANKS)}."
        )
    genome = _text(lineages["genome"])
    if (genome == "").any():
        raise ValueError("The table of the lineages needs a genome on every row.")
    repeated = genome[genome.duplicated()]
    if len(repeated):
        raise ValueError(
            f"The genome {repeated.iloc[0]!r} is listed twice in the table of the "
            "lineages: a genome has one lineage."
        )
    frame = pd.DataFrame({"genome": genome.to_numpy(dtype=object)})
    for rank in TAXONOMY_RANKS:
        frame[rank] = (
            _text(lineages[rank]).to_numpy(dtype=object)
            if rank in lineages.columns
            else ""
        )
    ranks = frame[list(TAXONOMY_RANKS)]
    # Column by column: DataFrame.map is pandas 2.1's, and the floor is 2.0.
    foreign = ~ranks.apply(lambda rank: rank.map(str.isascii)).to_numpy(dtype=bool)
    if foreign.any():
        row, column = np.argwhere(foreign)[0]
        raise ValueError(
            f"The {TAXONOMY_RANKS[column]} of {frame['genome'].iloc[row]!r}, "
            f"{ranks.iat[row, column]!r}, is not ASCII: a map stores ASCII names."
        )
    return frame


def _new_rows(
    lineages: pd.DataFrame, names: np.ndarray
) -> tuple[np.ndarray, pd.DataFrame]:
    """The rows the table given makes: the genome of each, by row of the map,
    and its ranks. A genome the map has not, ``__unbinned__`` and a genome
    without a lineage get none."""
    frame = _lineages(lineages)
    classified = (frame[list(TAXONOMY_RANKS)] != "").any(axis=1).to_numpy()
    if not classified.all():
        logger.info(
            "%d genome(s) of the table of the lineages have no lineage: the tool "
            "did not classify them, and they keep the one they have, if any "
            "(%s).",
            int((~classified).sum()),
            named(frame["genome"][~classified].tolist()),
        )
    frame = frame[classified].reset_index(drop=True)
    unbinned = (frame["genome"] == UNBINNED_GENOME).to_numpy()
    if unbinned.any():
        logger.warning(
            "%s holds the contigs no genome holds: it gets no lineage.",
            UNBINNED_GENOME,
        )
        frame = frame[~unbinned].reset_index(drop=True)
    rows = pd.Index(names).get_indexer(frame["genome"])
    absent = rows < 0
    if absent.all():
        raise ValueError(
            "The table of the lineages gives none of the map's genomes a lineage"
            + (
                f": none of its genomes ({named(frame['genome'].tolist())}) is a "
                "genome of the map."
                if len(frame)
                else "."
            )
        )
    if absent.any():
        logger.warning(
            "%d genome(s) of the table of the lineages are not genomes of the "
            "map, and are skipped: %s.",
            int(absent.sum()),
            named(frame["genome"][absent].tolist()),
        )
    frame = frame[~absent].reset_index(drop=True)
    return rows[~absent].astype(np.int64), frame[list(TAXONOMY_RANKS)]


def _used_sources(
    sources: list[dict], source: np.ndarray
) -> tuple[list[dict], np.ndarray]:
    """The sources the rows use, in order, and the source of each row
    renumbered among them."""
    used = np.unique(source)
    return [sources[i] for i in used.tolist()], np.searchsorted(used, source)


def _merged(
    stored: _Stored | None,
    rows: np.ndarray,
    ranks: pd.DataFrame,
    entry: dict,
    names: np.ndarray,
    fingerprints: np.ndarray,
) -> _Stored:
    """The group to write: the lineages of the genomes the table classifies,
    and those the map shows of the others."""
    sources = [entry]
    genome = rows
    source = np.zeros(len(rows), dtype=np.int64)
    if stored is not None:
        fresh = _fresh(stored, fingerprints)
        if not fresh.all():
            logger.warning(
                "Dropped the lineage of %d genome(s), found for other contigs "
                "than they hold now: %s. Classify them again.",
                int((~fresh).sum()),
                named(_row_names(stored.genome[~fresh], names)),
            )
        kept = fresh & ~np.isin(stored.genome, rows)
        sources = list(stored.sources)
        if entry not in sources:
            sources.append(entry)
        genome = np.concatenate([stored.genome[kept], rows])
        source = np.concatenate(
            [
                stored.source[kept],
                np.full(len(rows), sources.index(entry), dtype=np.int64),
            ]
        )
        ranks = pd.concat([stored.ranks[kept], ranks], ignore_index=True)
    order = np.argsort(genome, kind="stable")
    used, source = _used_sources(sources, source[order])
    return _Stored(
        sources=used,
        genome=genome[order],
        source=source,
        fingerprint=fingerprints[genome[order]],
        ranks=ranks.iloc[order].reset_index(drop=True),
    )


def write_taxonomy(
    uri: str | Path,
    lineages: pd.DataFrame,
    *,
    tool: str,
    version: str = "",
    database: str = "",
    commands: Sequence[str] = (),
    source: MetaCooler | None = None,
) -> None:
    """Store the lineages a tool found for a map's genomes, in place.

    Each genome the table gives a lineage takes it, in place of the one it
    had; the others keep theirs, but a genome whose contigs changed since its
    lineage was found, which is dropped (see docs/format.md#taxonomy). The map
    is checked in full first, under its lock, and the lineages are written to
    a staged copy of the map, checked, and the copy, validated in full,
    replaces the map (see :mod:`metacooler.io.staging`): a failure leaves the
    map as it was.

    Args:
        uri: A ``.metacool`` path, or an entry of an ``.mmetacool``
            (``file.mmetacool::entries/<name>``).
        lineages: The lineages: ``genome`` (a genome of the map) and the taxon
            at each rank the tool assigned, any of ``domain``, ``realm``,
            ``kingdom``, ``phylum``, ``class``, ``order``, ``family``,
            ``genus`` and ``species`` (empty, or missing, where it assigned
            none); a genome once. A genome without any rank is a genome the
            tool did not classify: it keeps its lineage, if any. A genome the
            map has not is skipped, with a warning, as is ``__unbinned__``.
        tool: The tool that found them, such as ``GTDB-Tk``.
        version: Its version, if known.
        database: Its database and release, such as ``R220``, if any.
        commands: Command lines to append to ``metadata["commands"]``.
        source: The map they were found from, as opened for it: refused
            (``MapChangedError``) if its file changed since.

    Raises:
        ValueError: If the table is not what the description above says, or
            gives a lineage to none of the map's genomes.
    """
    from metacooler.api import MetaCooler
    from metacooler.io.staging import in_session, lock, staged_inplace

    for what, value in (("tool", tool), ("version", version), ("database", database)):
        if not isinstance(value, str):
            raise ValueError(f"{what} must be text, got {value!r}.")
    entry = {
        "tool": tool.strip(),
        "version": version.strip(),
        "database": database.strip(),
    }
    if not entry["tool"]:
        raise ValueError("tool must name the tool that classified the genomes.")
    path, key = _map_group(uri)
    with lock(path):
        try:
            mc = MetaCooler(uri)
            if not in_session(uri):
                validate(uri)
        except MetaCoolerFormatError as exc:
            _hint_broken_taxonomy(uri, exc)
            raise
        with mc.open() as grp:
            names = _genome_names(grp)
            fingerprints = _fingerprints(grp)
        rows, ranks = _new_rows(lineages, names)
        planned = [mc] if source is None else [mc, source]
        with (
            staged_inplace(uri, planned=planned, touches=()) as staged,
            h5py.File(staged, "r+") as f,
        ):
            grp = f[key] if key else f
            node = grp.get(TAXONOMY_GROUP)
            stored = _read_group(node) if isinstance(node, h5py.Group) else None
            built = _merged(stored, rows, ranks, entry, names, fingerprints)
            if _SCRATCH in grp:
                del grp[_SCRATCH]
            try:
                node = grp.create_group(_SCRATCH, track_order=True)
                _write_group(node, built)
                # Checked before it replaces the map's, with errors that
                # name it.
                _check_taxonomy_structure(node)
                _check_taxonomy(node)
                if TAXONOMY_GROUP in grp:
                    del grp[TAXONOMY_GROUP]
                grp.move(_SCRATCH, TAXONOMY_GROUP)
            finally:
                # A failure leaves no scratch group in the map written.
                if _SCRATCH in grp:
                    del grp[_SCRATCH]
            if commands:
                metadata = read_metadata(grp)
                append_history(metadata, "commands", commands)
                write_metadata(grp, metadata)
    logger.info(
        "Wrote the lineage of %d genome(s), found by %s, to %s",
        len(rows),
        entry["tool"],
        uri,
    )


def describe_sources(source: MetaCooler | str | Path) -> list[dict[str, object]]:
    """Describe what found the lineages of a map's genomes: each tool,
    version and database, and how many genomes it classified.
    ``metacooler taxonomy list`` prints them.

    Args:
        source: ``file.metacool``, ``file.mmetacool::entries/<name>``, or an
            open ``MetaCooler``.

    Returns:
        One dict per source, in the order of the first genome each
        classified: ``tool``, ``version`` and ``database``, each empty if
        unknown, and ``n_genomes``, the genomes whose lineage it found, of
        those shown (``MetaCooler.taxonomy``). Empty when the map has no
        lineages.
    """
    from metacooler.api import MetaCooler

    mc = source if isinstance(source, MetaCooler) else MetaCooler(source)
    taxonomy = mc.taxonomy
    if taxonomy is None:
        return []
    # A genome's source, each counted in the order it first comes.
    keys = [taxonomy[key].astype(str).tolist() for key in TAXONOMY_SOURCE_KEYS]
    counts = Counter(zip(*keys, strict=True))
    return [
        {**dict(zip(TAXONOMY_SOURCE_KEYS, key, strict=True)), "n_genomes": n}
        for key, n in counts.items()
    ]


def drop_taxonomy(uri: str | Path) -> bool:
    """Remove the lineages of a map's genomes, in place.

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
        # Resolves the URI without checking the map: drop_taxonomy is what
        # removes lineages that keep it from validating.
        mc = MetaCooler(uri, validate=False)
        if not is_metacooler(uri):
            raise ValueError(
                f"{uri} is not a .metacool map: its 'taxonomy' group, if any, is "
                "not metacooler's, and is left alone."
            )
        with mc.open() as grp:
            if TAXONOMY_GROUP not in grp:
                return False
        with (
            staged_inplace(uri, planned=mc, touches=()) as staged,
            h5py.File(staged, "r+") as f,
        ):
            grp = f[key] if key else f
            del grp[TAXONOMY_GROUP]
    return True


def _hint_broken_taxonomy(uri: str | Path, error: MetaCoolerFormatError) -> None:
    """Name ``drop_taxonomy`` when the lineages of the map fail the check."""
    path, key = _map_group(uri)
    with h5py.File(path, "r") as f:
        grp = f[key] if key else f
        node = grp.get(TAXONOMY_GROUP)
        if node is None:
            return
        try:
            if not isinstance(node, h5py.Group):
                raise MetaCoolerFormatError("/taxonomy is not a group")
            _check_taxonomy_structure(node)
            _check_taxonomy(node)
        except MetaCoolerFormatError:
            pass
        else:
            return
    raise MetaCoolerFormatError(
        f"{error}. The /taxonomy group of {uri} fails the check: "
        f"drop_taxonomy({str(uri)!r}) removes it."
    ) from error


# ----------------------------------------------------------------------
# What the writers carry
# ----------------------------------------------------------------------
def carry_taxonomy(
    source: h5py.Group,
    target: h5py.Group,
    *,
    by_name: bool = False,
    genome_names: np.ndarray | None = None,
) -> bool:
    """Carry the lineages of a map's genomes into a map made from it, or into
    the map itself once a writer changed its genomes.

    Each lineage goes to the genome of *target* that holds the contigs it was
    found for -- the same genome, or the one it became when renamed or
    renumbered -- and is dropped, with a warning, when no genome holds them
    any more (``__unbinned__`` takes none). With *by_name*, for a map whose
    contigs are not the source's (``binnify --level genome``, whose contigs
    are the genomes), each lineage that still describes its genome in
    *source* goes to the genome of the same name. *target* may be *source*:
    its group is then written again. The new map's genomes and contigs must be
    written already.

    Args:
        source: The source map's group (the file root for a ``.metacool``).
        target: The new map's group.
        by_name: Carry each lineage to the genome of its name, rather than to
            the genome that holds its contigs.
        genome_names: The names of the source's genomes, by row, when
            *source* is *target* and its ``/genomes`` was written again; read
            from *source* without.

    Returns:
        Whether *target* holds lineages.

    Raises:
        MetaCoolerFormatError: If the lineages of the source cannot be read.
    """
    node = source.get(TAXONOMY_GROUP)
    if not isinstance(node, h5py.Group):
        return False
    stored = _read_group(node)
    names = (
        _genome_names(source)
        if genome_names is None
        else np.asarray(genome_names, dtype=object).astype(str)
    )
    target_names = _genome_names(target)
    target_prints = _fingerprints(target)
    if by_name:
        fresh = _fresh(stored, _fingerprints(source))
        moved = np.full(len(stored.genome), -1, dtype=np.int64)
        moved[fresh] = pd.Index(target_names).get_indexer(names[stored.genome[fresh]])
    else:
        # A genome of no contig holds no lineage, and __unbinned__ none; two
        # genomes of one fingerprint, which two sets of contigs share once in
        # 2**64, take none either.
        candidates = np.flatnonzero(
            (target_prints != 0) & (target_names != UNBINNED_GENOME)
        )
        lookup = pd.Index(target_prints[candidates])
        single = ~lookup.duplicated(keep=False)
        found = lookup[single].get_indexer(stored.fingerprint)
        moved = np.full(len(found), -1, dtype=np.int64)
        moved[found >= 0] = candidates[single][found[found >= 0]]
    # Two rows of the same contigs (one no longer shown): the first is kept.
    first = np.zeros(len(moved), dtype=bool)
    if len(moved):
        _, at = np.unique(moved, return_index=True)
        first[at] = True
    kept = (moved >= 0) & first
    lost = moved < 0
    if lost.any():
        logger.warning(
            "Dropped the lineage of %d genome(s): no genome of the map written "
            "holds the contigs it was found for (%s). Classify them again.",
            int(lost.sum()),
            named(_row_names(stored.genome[lost], names)),
        )
    if TAXONOMY_GROUP in target:
        del target[TAXONOMY_GROUP]
    if not kept.any():
        return False
    genome = moved[kept]
    order = np.argsort(genome, kind="stable")
    sources, source_rows = _used_sources(stored.sources, stored.source[kept][order])
    _write_group(
        target.create_group(TAXONOMY_GROUP, track_order=True),
        _Stored(
            sources=sources,
            genome=genome[order],
            source=source_rows,
            fingerprint=target_prints[genome[order]],
            ranks=stored.ranks[kept].iloc[order].reset_index(drop=True),
        ),
    )
    return True


def taxonomy_digest(grp: h5py.Group) -> str:
    """A digest of the lineages of a map, of their values, to compare two
    maps' (``merge``): empty for a map without them."""
    node = grp.get(TAXONOMY_GROUP)
    if not isinstance(node, h5py.Group):
        return ""
    stored = _read_group(node)
    digest = hashlib.sha256()
    digest.update(json.dumps(stored.sources, sort_keys=True).encode())
    for values in (stored.genome, stored.source, stored.fingerprint):
        digest.update(np.ascontiguousarray(values).tobytes())
    digest.update(json.dumps(stored.ranks.to_numpy().tolist()).encode())
    return digest.hexdigest()


# ----------------------------------------------------------------------
# The tables of ``metacooler taxonomy add``
# ----------------------------------------------------------------------
def parse_lineage(text: str) -> dict[str, str]:
    """The ranks of a lineage written as text: ranks separated by ``;``, each
    with its prefix (:data:`RANK_PREFIXES`), as GTDB writes them
    (``d__Bacteria;p__Bacillota;...;s__``). A rank without a taxon (``s__``)
    is not assigned; an empty lineage, or ``Unclassified``, assigns none.

    Raises:
        ValueError: If a part is not a rank with its prefix, or a rank comes
            twice.
    """
    text = str(text).strip()
    ranks: dict[str, str] = {}
    if text.lower() in ("", "unclassified", "na", "n/a"):
        return ranks
    for part in text.split(";"):
        part = part.strip()
        if not part:
            continue
        prefix, separator, taxon = part.partition("__")
        rank = RANK_PREFIXES.get(prefix.strip().lower()) if separator else None
        if rank is None:
            raise ValueError(
                f"{part!r} is no rank of a lineage: each rank goes with its "
                "prefix, "
                + ", ".join(f"{p}__ ({r})" for p, r in RANK_PREFIXES.items())
                + "."
            )
        if rank in ranks:
            raise ValueError(f"The lineage {text!r} gives the {rank} twice.")
        ranks[rank] = taxon.strip()
    return ranks


def _gtdbtk_lineage(text: str) -> dict[str, str]:
    """The ranks of a GTDB-Tk classification: ``Unclassified Bacteria`` (a
    genome GTDB-Tk could not place) gives its domain alone."""
    text = str(text).strip()
    if text.startswith("Unclassified"):
        domain = text.removeprefix("Unclassified").strip()
        return {"domain": domain} if domain else {}
    return parse_lineage(text)


def _columns(frame: pd.DataFrame, columns: Sequence[str], what: str) -> None:
    """Refuse *frame* if it lacks one of *columns*."""
    missing = [column for column in columns if column not in frame.columns]
    if missing:
        raise ValueError(
            f"{what} lacks the column(s) {', '.join(missing)}: is it the right "
            "--format?"
        )


def _per_line(path: Path, texts: Iterable[str], parse) -> list[dict[str, str]]:
    """Each lineage of a table, parsed; an error names its line."""
    out = []
    for line, text in enumerate(texts, start=2):
        try:
            out.append(parse(text))
        except ValueError as exc:
            raise ValueError(f"{path}, line {line}: {exc}") from exc
    return out


def _rank_frame(ranks: list[dict[str, str]]) -> pd.DataFrame:
    """One row per lineage, one column per rank: empty where unassigned."""
    frame = pd.DataFrame(ranks, columns=list(TAXONOMY_RANKS), dtype=object)
    return frame.where(frame.notna(), "")


def _gtdbtk_table(path: Path) -> pd.DataFrame:
    """The lineages of a GTDB-Tk summary (``gtdbtk.bac120.summary.tsv``)."""
    frame = read_user_table(path, kind="GTDB-Tk summary")
    _columns(frame, ("user_genome", "classification"), f"GTDB-Tk summary {path}")
    ranks = _per_line(path, frame["classification"], _gtdbtk_lineage)
    out = _rank_frame(ranks)
    out.insert(0, "genome", frame["user_genome"].to_numpy(dtype=object))
    return out


def _lineage_table(path: Path) -> pd.DataFrame:
    """The lineages of a table of two columns: the genome, and its lineage."""
    frame = read_user_table(path, kind="Taxonomy table")
    if frame.shape[1] != 2:
        raise ValueError(
            f"Taxonomy table {path} holds {frame.shape[1]} column(s): it holds "
            "two, the genome and its lineage."
        )
    if "__" in str(frame.columns[1]):
        raise ValueError(
            f"The first line of {path} is a lineage: the table needs a header "
            "line naming its columns (genome, lineage)."
        )
    ranks = _per_line(path, frame.iloc[:, 1], parse_lineage)
    out = _rank_frame(ranks)
    out.insert(0, "genome", frame.iloc[:, 0].to_numpy(dtype=object))
    return out


def _genomad_lineage(text: str) -> list[str]:
    """The ranks of a lineage of geNomad, :data:`GENOMAD_RANKS` in order, an
    empty one where it assigned none."""
    text = str(text).strip()
    if text.lower() in ("", "unclassified", "na", "n/a"):
        return [""] * len(GENOMAD_RANKS)
    parts = [part.strip() for part in text.split(";")]
    if len(parts) > len(GENOMAD_RANKS):
        raise ValueError(
            f"The lineage {text!r} has {len(parts)} ranks, more than geNomad's "
            f"{len(GENOMAD_RANKS)} ({', '.join(GENOMAD_RANKS)})."
        )
    return parts + [""] * (len(GENOMAD_RANKS) - len(parts))


def _genomad_genomes(paths: Sequence[Path], uri: str | Path) -> pd.DataFrame:
    """The lineage of each genome of the map whose contigs geNomad classified
    alike: the deepest one they all agree on."""
    from metacooler.api import MetaCooler

    frames = []
    for path in paths:
        frame = read_user_table(path, kind="geNomad virus summary")
        _columns(frame, ("seq_name", "taxonomy"), f"geNomad virus summary {path}")
        ranks = _per_line(path, frame["taxonomy"], _genomad_lineage)
        out = pd.DataFrame(ranks, columns=list(GENOMAD_RANKS))
        out.insert(0, "contig", frame["seq_name"].str.strip().to_numpy(dtype=object))
        frames.append(out)
    found = pd.concat(frames, ignore_index=True)
    provirus = found["contig"].str.contains(_PROVIRUS, regex=False).to_numpy()
    if provirus.any():
        logger.info(
            "%d provirus(es) skipped: a provirus is part of a contig, and does "
            "not classify it.",
            int(provirus.sum()),
        )
        found = found[~provirus]
    if found["contig"].duplicated().any():
        raise ValueError(
            f"The contig {found['contig'][found['contig'].duplicated()].iloc[0]!r} "
            "is listed twice in the geNomad virus summaries."
        )
    mc = MetaCooler(uri)
    contigs = mc.contigs
    contig_names = contigs["name"].astype(str).to_numpy(dtype=object)
    genome_names = mc.genomes["name"].astype(str).to_numpy(dtype=object)
    genome_of = genome_names[contigs["genome_id"].to_numpy(np.int64)]
    rows = pd.Index(contig_names).get_indexer(found["contig"])
    if len(found) and (rows < 0).all():
        raise ValueError(
            f"None of the {len(found)} contig(s) of the geNomad virus summaries is "
            f"a contig of {uri}: {named(found['contig'].tolist())}."
        )
    if (rows < 0).any():
        logger.info(
            "%d contig(s) of the geNomad virus summaries are not contigs of %s, "
            "and are skipped.",
            int((rows < 0).sum()),
            uri,
        )
    found = found[rows >= 0]
    rows = rows[rows >= 0]
    touched = np.unique(genome_of[rows])
    touched = touched[touched != UNBINNED_GENOME]
    # Every contig of those genomes: one geNomad found no virus on has no
    # lineage, and the genome none beyond what its contigs agree on.
    members = np.flatnonzero(np.isin(genome_of, touched))
    lineage = pd.DataFrame(
        "", index=pd.RangeIndex(len(contig_names)), columns=list(GENOMAD_RANKS)
    )
    lineage.iloc[rows] = found[list(GENOMAD_RANKS)].to_numpy(dtype=object)
    table = lineage.iloc[members].copy()
    table.insert(0, "genome", genome_of[members])
    grouped = table.groupby("genome", sort=True)[list(GENOMAD_RANKS)]
    agree = (grouped.nunique() == 1).astype(np.int64).cummin(axis=1).astype(bool)
    common = grouped.first().where(agree, "")
    common = common[(common != "").any(axis=1)]
    out = common.reset_index()
    return out


def read_lineages(
    paths: Iterable[str | Path], fmt: str, *, uri: str | Path | None = None
) -> pd.DataFrame:
    """Read the lineages of genomes from a tool's tables, as
    :func:`write_taxonomy` takes them.

    Args:
        paths: The tables, read one after the other.
        fmt: Their format:

            - ``gtdbtk``: GTDB-Tk's summaries (``gtdbtk.bac120.summary.tsv``,
              ``gtdbtk.ar53.summary.tsv``): ``user_genome`` is the genome, and
              ``classification`` its lineage; ``Unclassified Bacteria``, for
              a genome GTDB-Tk could not place, gives its domain alone.
            - ``genomad``: geNomad's virus summaries
              (``<prefix>_virus_summary.tsv``), which classify contigs: a
              genome of the map *uri* takes the deepest lineage its contigs
              all agree on, which none has where one of them is no virus for
              geNomad. A provirus, part of a contig, is skipped.
            - ``table``: a table of two columns, with a header line: the
              genome, and its lineage, its ranks separated by ``;``, each with
              its prefix (``d__Bacteria;p__Bacillota;...``,
              :func:`parse_lineage`).
        uri: The map whose genomes geNomad's contigs are of; for ``genomad``.

    Returns:
        ``genome`` and one column per rank (:data:`LINEAGE_COLUMNS`).

    Raises:
        ValueError: If *fmt* is none of :data:`FORMATS`, a table lacks a column
            of its format, or a lineage cannot be read.
    """
    paths = [Path(path) for path in paths]
    if fmt not in FORMATS:
        raise ValueError(f"fmt must be one of {', '.join(FORMATS)}, got {fmt!r}.")
    if fmt == "genomad":
        if uri is None:
            raise ValueError(
                "geNomad classifies contigs: give the map whose genomes they are "
                "of (uri)."
            )
        out = _genomad_genomes(paths, uri)
    else:
        read = _gtdbtk_table if fmt == "gtdbtk" else _lineage_table
        out = pd.concat([read(path) for path in paths], ignore_index=True)
    return out.reindex(columns=list(LINEAGE_COLUMNS), fill_value="")
