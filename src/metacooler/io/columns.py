"""Derived columns of ``/genomes`` and ``/contigs``: what each was computed from.

Most columns of the two tables are metadata that a user brings -- a
completeness, a taxonomy, a coverage -- which no edit of the map makes wrong.
A tool may also store there what it computes from the map itself -- the
scaffolds of each MAG, found from the contacts between its contigs -- which
holds only as long as what it was computed from. Such a column is *derived*:
it carries, as HDF5 attributes, what it was computed from
(:data:`DEPENDS_ATTR`) and, optionally, the tool that computes it again
(:data:`TOOL_ATTR`).

An entry of ``depends_on`` is ``pixels`` (the contacts), ``genome_id`` (the
contig-to-genome assignment), or ``contigs/<column>`` or ``genomes/<column>``:
another column of the tables, one that metacooler does not derive itself
(:func:`is_own_column`).

A derived column is *derived data*, as a weight is: a writer that changes
what it depends on drops it, with a warning naming its tool
(:func:`drop_stale_columns`), and a column computed from a column dropped goes
with it; a writer that only moves the rows carries it, attributes included
(:func:`derived_columns`, :func:`restore_derived_columns`). A column without
``depends_on`` is metadata, which every writer keeps as it is.

``annotate`` declares the columns it writes derived (its ``depends_on`` and
``tool``), and :attr:`metacooler.MetaCooler.derived_columns` reads them back.
"""

from __future__ import annotations

import logging
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass

import h5py
import numpy as np

from metacooler.qc import is_qc_column

logger = logging.getLogger("metacooler")

#: Attribute of a derived column listing what it was computed from.
DEPENDS_ATTR = "depends_on"

#: Attribute of a derived column naming the tool that computes it again, for
#: the warning when an edit drops it: ``checkm lineage_wf``, say.
TOOL_ATTR = "tool"

#: The attributes of a derived column, which the writers carry with it.
COLUMN_ATTRS = (DEPENDS_ATTR, TOOL_ATTR)

#: The tables whose columns may be derived.
TABLES = ("genomes", "contigs")

#: :data:`DEPENDS_ATTR` entry for the contacts.
DEPENDS_ON_PIXELS = "pixels"

#: :data:`DEPENDS_ATTR` entry for the contig-to-genome assignment
#: (``/contigs/genome_id``).
DEPENDS_ON_ASSIGNMENT = "genome_id"

#: The columns of each table that metacooler derives itself, beside the
#: ``qc_*`` columns of the QC block. A derived column does not name them: they
#: follow the contacts and the assignment, which it names instead.
OWN_COLUMNS = {
    "genomes": frozenset({"name", "length", "n_contigs", "n_bins"}),
    "contigs": frozenset({"name", "length", "genome_id"}),
}

#: How many columns an error lists.
_MAX_LISTED = 10


@dataclass(frozen=True)
class DerivedColumn:
    """A derived column of a map, as its attributes describe it.

    Attributes:
        table: ``genomes`` or ``contigs``.
        name: The column.
        depends_on: What it was computed from (:data:`DEPENDS_ATTR`).
        tool: The tool that computes it again, if it names one.
    """

    table: str
    name: str
    depends_on: tuple[str, ...]
    tool: str | None = None

    @property
    def key(self) -> str:
        """The column as a ``depends_on`` entry names it: ``<table>/<name>``."""
        return f"{self.table}/{self.name}"


def is_own_column(table: str, column: object) -> bool:
    """Whether metacooler derives the column *column* of *table* itself: its
    names, lengths, assignment and counts (:data:`OWN_COLUMNS`), and the
    columns of the QC block."""
    return column in OWN_COLUMNS[table] or is_qc_column(table, column)


def _text(value: object) -> str:
    """An attribute value as text."""
    return value.decode("utf-8") if isinstance(value, bytes) else str(value)


def _entries(raw: object) -> tuple[str, ...]:
    """A :data:`DEPENDS_ATTR` attribute, decoded."""
    if isinstance(raw, (str, bytes)):
        raw = [raw]
    return tuple(
        _text(value) for value in np.atleast_1d(np.asarray(raw, dtype=object)).tolist()
    )


def derived_columns(grp: h5py.Group) -> dict[str, DerivedColumn]:
    """The derived columns of a map: those with a :data:`DEPENDS_ATTR`.

    One of metacooler's own columns (:func:`is_own_column`) is never derived,
    whatever its attributes say: it is not for an edit to drop it.

    Args:
        grp: The map's group.

    Returns:
        Each by ``<table>/<column>``, ``/genomes`` first, in table order.
    """
    out: dict[str, DerivedColumn] = {}
    for table in TABLES:
        node = grp.get(table)
        if not isinstance(node, h5py.Group):
            continue
        for name, column in node.items():
            if (
                not isinstance(column, h5py.Dataset)
                or DEPENDS_ATTR not in column.attrs
                or is_own_column(table, name)
            ):
                continue
            tool = column.attrs.get(TOOL_ATTR)
            derived = DerivedColumn(
                table,
                name,
                _entries(column.attrs[DEPENDS_ATTR]),
                None if tool is None else _text(tool),
            )
            out[derived.key] = derived
    return out


def normalized_depends(depends_on: str | Iterable[str]) -> tuple[str, ...]:
    """The entries of a ``depends_on`` as given, as text, without repeats, in
    the order given."""
    if isinstance(depends_on, str):
        depends_on = [depends_on]
    return tuple(dict.fromkeys(str(entry) for entry in depends_on))


def check_column_depends(
    depends_on: str | Iterable[str], columns: Mapping[str, Iterable[str]]
) -> tuple[str, ...]:
    """Validate the :data:`DEPENDS_ATTR` entries of columns about to be stored.

    An entry is ``pixels``, ``genome_id``, or ``contigs/<column>`` or
    ``genomes/<column>`` naming one of *columns*: a typo would leave a column
    that no edit can make stale.

    Args:
        depends_on: The entries, or a single entry.
        columns: For each table, the columns an entry may name: those the map
            holds once they are stored, but the columns being declared --
            a column is not computed from itself -- and metacooler's own
            (:func:`is_own_column`).

    Returns:
        The entries, without repeats, in the order given.

    Raises:
        ValueError: If there is no entry, or an entry is none of the above.
    """
    entries = normalized_depends(depends_on)
    if not entries:
        raise ValueError(
            "depends_on must name what the columns were computed from: "
            "'pixels', 'genome_id', 'contigs/<column>' or 'genomes/<column>'."
        )
    named = {table: set(columns.get(table, ())) for table in TABLES}
    bad = []
    for entry in entries:
        if entry in (DEPENDS_ON_PIXELS, DEPENDS_ON_ASSIGNMENT):
            continue
        table, slash, column = entry.partition("/")
        if not slash or table not in TABLES or column not in named[table]:
            bad.append(entry)
    if bad:
        own = [
            entry
            for entry in bad
            if entry.partition("/")[0] in TABLES
            and is_own_column(entry.partition("/")[0], entry.partition("/")[2])
        ]
        hint = (
            f" metacooler derives {', '.join(map(repr, own))} itself, from the "
            "contacts and the assignment: name 'pixels' or 'genome_id' instead."
            if own
            else ""
        )
        listed = [f"{table}/{c}" for table in TABLES for c in columns.get(table, ())]
        shown = ", ".join(listed[:_MAX_LISTED]) or "none"
        if len(listed) > _MAX_LISTED:
            shown += f" (+{len(listed) - _MAX_LISTED} more)"
        raise ValueError(
            "depends_on entries must be 'pixels', 'genome_id', or "
            "'contigs/<column>' or 'genomes/<column>' naming another column of "
            f"the map; got {', '.join(map(repr, bad))}.{hint} Columns they may "
            f"name: {shown}."
        )
    return entries


def check_tool(tool: object) -> str | None:
    """The :data:`TOOL_ATTR` of columns about to be stored, checked: ``None``
    or a non-empty text.

    Raises:
        ValueError: If *tool* is neither.
    """
    if tool is None:
        return None
    if not isinstance(tool, str) or not tool.strip():
        raise ValueError(
            "tool must be a non-empty text naming what computes the columns "
            f"again, such as 'checkm lineage_wf'; got {tool!r}."
        )
    return tool


def declare(dataset: h5py.Dataset, depends_on: Sequence[str], tool: str | None) -> None:
    """Make *dataset* a derived column: write its :data:`COLUMN_ATTRS`,
    replacing any it has."""
    for key in COLUMN_ATTRS:
        if key in dataset.attrs:
            del dataset.attrs[key]
    dataset.attrs[DEPENDS_ATTR] = np.array(list(depends_on), dtype=h5py.string_dtype())
    if tool is not None:
        dataset.attrs[TOOL_ATTR] = tool


def restore_derived_columns(grp: h5py.Group, declared: Iterable[DerivedColumn]) -> None:
    """Declare again, in a map whose tables a writer rebuilt, the derived
    columns *declared* (as :func:`derived_columns` read them from the map it
    was made from): those it holds. A writer that rebuilds a table from its
    values writes none of their attributes."""
    for column in declared:
        node = grp.get(column.table)
        if isinstance(node, h5py.Group) and isinstance(
            node.get(column.name), h5py.Dataset
        ):
            declare(node[column.name], column.depends_on, column.tool)


def _changed(
    *,
    pixels: bool,
    assignment: bool,
    contig_columns: Iterable[str],
    genome_columns: Iterable[str],
) -> set[str]:
    """What an edit changes, as ``depends_on`` entries."""
    return {
        *([DEPENDS_ON_PIXELS] if pixels else []),
        *([DEPENDS_ON_ASSIGNMENT] if assignment else []),
        *(f"contigs/{column}" for column in contig_columns),
        *(f"genomes/{column}" for column in genome_columns),
    }


def _stale(
    declared: Mapping[str, DerivedColumn], changed: set[str], keep: Iterable[str]
) -> dict[str, list[str]]:
    """The columns of *declared* computed from one of *changed*, or from a
    column that is, each with the entries of its ``depends_on`` that changed;
    never one of *keep*."""
    kept = set(keep)
    changed = set(changed)
    stale: dict[str, list[str]] = {}
    grew = bool(changed)
    while grew:
        grew = False
        for key, column in declared.items():
            if key in stale or key in kept:
                continue
            hit = [entry for entry in column.depends_on if entry in changed]
            if hit:
                stale[key] = hit
                changed.add(key)
                grew = True
    return {key: stale[key] for key in declared if key in stale}


def stale_columns(
    grp: h5py.Group | Mapping[str, DerivedColumn],
    *,
    pixels: bool = False,
    assignment: bool = False,
    contig_columns: Iterable[str] = (),
    genome_columns: Iterable[str] = (),
    keep: Iterable[str] = (),
) -> dict[str, list[str]]:
    """The derived columns of a map that an edit makes stale.

    A column computed from what the edit changes is stale, and so is a column
    computed from a stale column.

    Args:
        grp: The map's group, or its derived columns as
            :func:`derived_columns` read them.
        pixels: The edit changes the contacts.
        assignment: The edit changes the contig-to-genome assignment.
        contig_columns: ``/contigs`` columns the edit adds, replaces or drops.
        genome_columns: ``/genomes`` columns the edit adds, replaces or drops.
        keep: Columns the edit writes itself, as ``<table>/<column>``: never
            stale.

    Returns:
        Each stale column, by ``<table>/<column>``, in table order, with the
        entries of its ``depends_on`` that the edit changed.
    """
    changed = _changed(
        pixels=pixels,
        assignment=assignment,
        contig_columns=contig_columns,
        genome_columns=genome_columns,
    )
    declared = derived_columns(grp) if isinstance(grp, h5py.Group) else grp
    return _stale(declared, changed, keep)


def by_table(keys: Iterable[str]) -> dict[str, list[str]]:
    """Columns named ``<table>/<column>``, as the columns of each table."""
    out: dict[str, list[str]] = {table: [] for table in TABLES}
    for key in keys:
        table, _, column = key.partition("/")
        out[table].append(column)
    return out


def _described(entries: Iterable[str]) -> str:
    """``depends_on`` entries, in words."""
    words = []
    for entry in entries:
        if entry == DEPENDS_ON_PIXELS:
            words.append("the contacts")
        elif entry == DEPENDS_ON_ASSIGNMENT:
            words.append("the contig-to-genome assignment")
        else:
            words.append(f"the column /{entry}")
    return ", ".join(words)


def warn_dropped_columns(
    stale: Mapping[str, Sequence[str]], tools: Mapping[str, str | None]
) -> None:
    """Say that the derived columns *stale* were dropped, each computed from
    its entries, which an edit changed: one warning for the columns of each
    tool (*tools*, by column)."""
    groups: dict[str | None, list[str]] = {}
    for key in stale:
        groups.setdefault(tools.get(key), []).append(key)
    for tool, keys in groups.items():
        entries = dict.fromkeys(entry for key in keys for entry in stale[key])
        logger.warning(
            "Dropped the derived column(s) %s: they were computed from %s, "
            "which this edit changed. Compute them again with %s.",
            ", ".join(f"/{key}" for key in keys),
            _described(entries),
            f"'{tool}'" if tool else "the tool that wrote them",
        )


def warn_columns_not_carried(columns: Iterable[DerivedColumn], why: str) -> None:
    """Say that the derived columns *columns* are not carried by a writer,
    and *why*: one warning for the columns of each tool."""
    groups: dict[str | None, list[str]] = {}
    for column in columns:
        groups.setdefault(column.tool, []).append(column.key)
    for tool, keys in groups.items():
        logger.warning(
            "Dropped the derived column(s) %s: %s. Compute them again with %s.",
            ", ".join(f"/{key}" for key in keys),
            why,
            f"'{tool}'" if tool else "the tool that wrote them",
        )


def drop_stale_columns(
    grp: h5py.Group,
    *,
    pixels: bool = False,
    assignment: bool = False,
    contig_columns: Iterable[str] = (),
    genome_columns: Iterable[str] = (),
    keep: Iterable[str] = (),
) -> dict[str, list[str]]:
    """Delete the derived columns of a map that an edit makes stale, and say
    so.

    Args:
        grp: The map's group, open for writing.
        pixels: The edit changes the contacts.
        assignment: The edit changes the contig-to-genome assignment.
        contig_columns: ``/contigs`` columns the edit adds, replaces or drops.
        genome_columns: ``/genomes`` columns the edit adds, replaces or drops.
        keep: Columns the edit writes itself, as ``<table>/<column>``.

    Returns:
        The columns deleted, by table (see :func:`stale_columns`).
    """
    declared = derived_columns(grp)
    changed = _changed(
        pixels=pixels,
        assignment=assignment,
        contig_columns=contig_columns,
        genome_columns=genome_columns,
    )
    stale = _stale(declared, changed, keep)
    for key in stale:
        column = declared[key]
        del grp[column.table][column.name]
    warn_dropped_columns(stale, {key: declared[key].tool for key in stale})
    return by_table(stale)


def changed_words(assignment: bool, contig_columns: Sequence[str]) -> str:
    """What an edit changed of what a weight may depend on, in words: what
    completes "Dropped ... computed from"."""
    words = []
    if assignment:
        words.append("the contig-to-genome assignment")
    if contig_columns:
        words.append(f"the /contigs column(s) {', '.join(contig_columns)}")
    return " and ".join(words)


def drop_stale_derived(
    grp: h5py.Group,
    *,
    assignment: bool = False,
    contig_columns: Iterable[str] = (),
    genome_columns: Iterable[str] = (),
    keep: Iterable[str] = (),
) -> dict[str, list[str]]:
    """Delete, in a map edited in place, all that the edit makes stale, and
    say so: the derived columns (:func:`drop_stale_columns`), then the
    weights, the dendrograms, the link sets and the scaffolds computed from
    what the edit changed or from a column dropped
    (:func:`metacooler.io.weights.drop_stale_weights`).

    Args:
        grp: The map's group, open for writing.
        assignment: The edit changes the contig-to-genome assignment.
        contig_columns: ``/contigs`` columns the edit adds, replaces or drops.
        genome_columns: ``/genomes`` columns the edit adds, replaces or drops.
        keep: Columns the edit writes itself, as ``<table>/<column>``.

    Returns:
        The derived columns deleted, by table.
    """
    from metacooler.io.weights import drop_stale_weights

    dropped = drop_stale_columns(
        grp,
        assignment=assignment,
        contig_columns=contig_columns,
        genome_columns=genome_columns,
        keep=keep,
    )
    contigs = list(dict.fromkeys([*contig_columns, *dropped["contigs"]]))
    if assignment or contigs:
        drop_stale_weights(
            grp["bins"],
            assignment=assignment,
            contig_columns=contigs,
            why=changed_words(assignment, contigs),
        )
    return dropped
