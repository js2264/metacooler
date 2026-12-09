"""Reassign the contigs of an existing metacool file to different genomes (MAGs).

Re-binning a metagenome is iterative: a first MetaTOR/vamb/MetaBAT pass produces
one contig→MAG table, curation produces another, and the Hi-C matrix itself does
not change between them — only the labels do.  This module rewrites those labels
without re-binning a single pair.

Two things make that less trivial than "overwrite ``/contigs/genome_id``":

- ``/genomes`` is *derived*.  Its rows, their order (which defines the
  ``genome_id`` integers), and its ``length``/``n_contigs``/``n_bins`` and
  ``fingerprint`` columns all follow from the assignment, so the whole table
  has to be rebuilt and every genome renumbered.  What tools and users added
  follows by genome name: a genome whose contigs change gets its results
  emptied and keeps its labels (see :mod:`metacooler.io.columns`).
- Under a genome-grouped ``contig-ordering`` the contigs are *physically* laid
  out in ascending ``genome_id`` order, which is what makes ``genome_offset``
  delimit a genome's contig block and a genome's bins a contiguous range.  Move
  one contig between two non-adjacent MAGs and that layout no longer holds:
  :func:`metacooler.schema.validate` rejects the file, and it is right to.

Restoring the layout means permuting the contigs, hence the bins, hence every
pixel's bin ids — an O(nnz) rewrite.  So :func:`reassign` runs one of two paths:

- **relabel** (O(n_contigs) edits, on a copy of the file): the physical order
  is left alone and only the labels, the derived ``/genomes`` table,
  ``genome_offset`` and the ``contig-ordering`` attribute are rewritten.
- **regroup** (O(nnz)): the contigs are re-ordered by the file's own ordering
  strategy, the bins are permuted with them, and the pixel table is remapped and
  re-sorted, exactly as ``create cool`` does.

Both run in place too, through a staged copy that replaces the map (see
:mod:`metacooler.io.staging`); a re-grouping in place is refused for an entry
of a collection, and for a map holding what it does not carry.

Either path records the genomes it makes as a curation round of the map's
``/clusters`` (:func:`metacooler.io.clusters.record_genomes`), which a tool's
next run keeps: the curation stays in the map, ``reassign --round`` brings
any step of it back, and ``MetaCooler.genome_round`` names the round the
genomes are.

``layout="auto"`` picks between them by what the source file guaranteed: a
genome-grouped file is regrouped so it stays one, and a file that never grouped
its contigs (``fasta``/``alpha``/``cool``) is only relabelled, since there is no
invariant left to preserve.  Either way the *contacts* are untouched: reassign
never changes a count, only which genome a contig is credited to.

The contact-quality block follows the assignment too, but only half of it
depends on it.  The two intra-contig categories are stored per contig
(``/contigs`` ``qc_intra_contig_short``/``qc_intra_contig_long``) and carried
over -- so a ``create pairs`` map keeps its split measured on read positions --
while the two inter-contig categories are re-measured from the pixels, which
classify them exactly at any bin size (:func:`_measure_qc`).  A source written
before those columns existed has its block recomputed from the pixels.
"""

from __future__ import annotations

import logging
from collections import Counter
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING, Literal, NamedTuple, cast

import h5py
import numpy as np
import pandas as pd

from metacooler.io._utils import (
    _finalize_metacool_file,
    append_history,
    check_ascii_names,
    check_output_path,
    rename_key_columns,
    resolve_count_dtype,
    write_column,
    write_cooler,
    write_metadata,
)
from metacooler.io.clusters import (
    _rounds,
    copy_clusters,
    genome_round,
    next_curation_name,
    record_genomes,
)
from metacooler.io.colspec import CONTIGS_FORMAT_DEFAULT, GENOMES_FORMAT_DEFAULT
from metacooler.io.columns import (
    blank_rows,
    is_own_genome_column,
    mark_aggregates,
    mark_labels,
    named,
    result_columns,
    with_fingerprints,
)
from metacooler.io.create import (
    _build_contig_order,
    _build_contigs_table,
    _build_genomes_table,
    _compute_all_offsets,
    _load_extra_genomes_table,
    _normalize_genome_name,
    _parse_contig_map,
    _refuse_staging_an_input,
    _remap_bins,
    _staged_output,
    _stream_remapped_pixels,
)
from metacooler.io.dendrograms import (
    carry_dendrograms,
    carry_held_dendrograms,
    drop_stale_dendrograms,
    stale_dendrograms,
    warn_dropped_dendrograms,
)
from metacooler.io.links import (
    Reassignment,
    carry_links,
    contact_sets,
    contigs_in_contact,
    held_genomes,
    touched_contigs,
)
from metacooler.io.markers import carry_markers
from metacooler.io.scaffolds import carry_scaffolds, drop_stale_scaffolds
from metacooler.io.sequences import carry_sequences
from metacooler.io.staging import (
    copy_fresh,
    locked_when_inplace,
    map_output,
    recorded_uri,
    staged_inplace,
)
from metacooler.io.taxonomy import carry_taxonomy
from metacooler.io.unmatched import drop_unmatched
from metacooler.io.weights import (
    restore_weight_attrs,
    stale_weights,
    warn_dropped_weights,
    weight_attrs,
    weight_columns,
)
from metacooler.qc import (
    QC_CONTIG_COLUMNS,
    QC_GENOME_COLUMNS,
    QC_METADATA_KEY,
    QC_SUMMARY_KEYS,
    QC_VERSION,
    ContactQC,
    _contig_counts_add_up,
    strip_contig_qc_columns,
    strip_qc_columns,
    strip_qc_metadata,
    unbinned_genome_id,
)
from metacooler.schema import (
    AGGREGATE_ATTR,
    CLUSTERS_GROUP,
    CURATION_KEY,
    CUSTOM_ORDERING,
    DEFAULT_CHUNKSIZE,
    DENDROGRAMS_GROUP,
    GENOME_GROUPED_ORDERINGS,
    LABEL_ATTR,
    LAYOUT_CHOICES,
    LINKS_GROUP,
    MARKERS_GROUP,
    SCAFFOLDS_GROUP,
    SEQUENCES_GROUP,
    TAXONOMY_GROUP,
    ContigOrderStrategy,
    Layout,
    _stored_names,
    is_curation,
    ordered_columns,
    validate,
)

if TYPE_CHECKING:
    from collections.abc import Sequence

    from metacooler.api import MetaCooler

logger = logging.getLogger("metacooler")

#: What a reassignment changes, as :func:`warn_dropped_weights` words it.
_ASSIGNMENT = "the contig-to-genome assignment"

UNBINNED = "__unbinned__"

# Orderings whose meaning does not depend on the contig→genome assignment, so a
# reassignment cannot invalidate the label.
_ASSIGNMENT_INDEPENDENT_ORDERINGS = frozenset(
    {"alpha", "fasta", "cool", "pairs-header"}
)

# How many names to spell out in a warning before truncating.
_MAX_REPORTED_NAMES = 10

# The columns of ``MetaCooler.clusters`` that metacooler makes; every other one
# is the clustering tool's (completeness, ...), which ``reassign(round=...)``
# carries into the new genomes.
_CLUSTER_KEY_COLUMNS = (
    "round",
    "name",
    "parent_round",
    "parent",
    "n_contigs",
    "length",
    "genome",
)


class ReassignReport(NamedTuple):
    """What a reassignment did, as counted before anything was written.

    Attributes:
        moved: Contigs whose genome changed.
        unchanged: Contigs whose genome is the same as before.
        unknown: Names in the table that are not contigs of this file.
        created: Genome names that did not exist in the source file.
        emptied: Genome names that lost every contig they had.
    """

    moved: list[str]
    unchanged: list[str]
    unknown: list[str]
    created: list[str]
    emptied: list[str]


def _names(values: list[str]) -> str:
    """Render a name list for a log message, truncated to a readable length."""
    shown = ", ".join(values[:_MAX_REPORTED_NAMES])
    return shown + (", ..." if len(values) > _MAX_REPORTED_NAMES else "")


def _apply_reassignment(
    before: dict[str, str],
    table: dict[str, str],
    missing: Literal["keep", "unbinned"],
) -> tuple[dict[str, str], ReassignReport]:
    """Merge a contig→genome table into the file's current assignment.

    Args:
        before: Current ``{contig name: genome name}`` mapping of the file.
        table: Parsed reassignment table, genome sentinels already normalised.
        missing: What to do with a contig of the file that the table does not
            mention — ``"keep"`` leaves its current genome, ``"unbinned"``
            moves it to ``__unbinned__``.

    Returns:
        ``(after, report)``: the new mapping, over exactly the same contigs, and
        a :class:`ReassignReport` describing the change.

    Raises:
        ValueError: If the table names no contig of this file at all, which
            means the wrong table (or the wrong ``--contigs-format``) rather
            than a reassignment that happens to change nothing.
    """
    if not table:
        raise ValueError("The reassignment table is empty; there is nothing to apply.")

    known = set(before)
    unknown = sorted(name for name in table if name not in known)
    if len(unknown) == len(table):
        raise ValueError(
            f"None of the {len(table)} contig name(s) in the reassignment table "
            "match a contig of this file. Check that the table describes this "
            "assembly and that --contigs-format names the right columns "
            f"(first table names: {_names(unknown)})."
        )

    after = dict(before)
    if missing == "unbinned":
        for contig in before:
            if contig not in table:
                after[contig] = UNBINNED
    for contig, genome in table.items():
        if contig in known:
            after[contig] = genome

    moved = [c for c in before if after[c] != before[c]]
    unchanged = [c for c in before if after[c] == before[c]]
    old_genomes = set(before.values())
    new_genomes = set(after.values())
    report = ReassignReport(
        moved=moved,
        unchanged=unchanged,
        unknown=unknown,
        created=sorted(new_genomes - old_genomes),
        emptied=sorted(old_genomes - new_genomes),
    )
    return after, report


def _log_report(report: ReassignReport, n_contigs: int) -> None:
    """Log what the reassignment changed, before any file is written."""
    logger.info(
        "Reassignment: %d of %d contig(s) change genome, %d unchanged.",
        len(report.moved),
        n_contigs,
        len(report.unchanged),
    )
    if report.created:
        logger.info("%d new genome(s): %s", len(report.created), _names(report.created))
    if report.emptied:
        logger.info(
            "%d genome(s) lose their last contig and disappear from /genomes: %s",
            len(report.emptied),
            _names(report.emptied),
        )
    if report.unknown:
        logger.warning(
            "%d name(s) in the reassignment table are not contigs of this file "
            "and were ignored: %s",
            len(report.unknown),
            _names(report.unknown),
        )


def _round_assignment(
    mc: MetaCooler, round_name: str
) -> tuple[dict[str, str], pd.DataFrame]:
    """The assignment that one clustering round of the map makes.

    Each contig of the round goes to the genome named after its cluster, and
    the clusters' own columns (the tool's: completeness, contamination, ...)
    become the new genomes' metadata. A cluster named as no genome (``NA``,
    ``-1``, ... as in a contigs table) sends its contigs to ``__unbinned__``,
    and a cluster without a contig makes no genome; both are named in a
    warning.

    Args:
        mc: The map, open.
        round_name: The name of one of its rounds (``MetaCooler.cluster_rounds``).

    Returns:
        ``(table, genomes)``: ``{contig: genome}`` over the contigs of the
        round, and the genomes' metadata, keyed by ``genome_id`` (the genome
        name) as a parsed ``--genomes`` table is.

    Raises:
        ValueError: If the map has no round of that name, the round holds no
            contig, or a contig is in two of its clusters: an assignment puts
            each contig in one genome.
    """
    rounds = [str(entry["name"]) for entry in mc.cluster_rounds]
    if round_name not in rounds:
        found = f"its rounds: {', '.join(rounds)}" if rounds else "it has none"
        raise ValueError(f"{mc.uri} has no clustering round {round_name!r}: {found}.")
    members = mc.cluster_members(round=round_name)
    if members.empty:
        raise ValueError(
            f"Round {round_name!r} of {mc.uri} holds no contig, so it makes no genome."
        )
    contigs = members["contig"].astype(str)
    shared = contigs.duplicated(keep=False).to_numpy()
    if shared.any():
        clusters_of = (
            members.loc[shared]
            .groupby("contig", sort=False)["cluster"]
            .agg(lambda names: ", ".join(map(str, names)))
        )
        examples = [f"{contig} ({names})" for contig, names in clusters_of.items()]
        raise ValueError(
            f"Round {round_name!r} cannot be an assignment: {len(examples)} "
            "contig(s) are in more than one of its clusters, e.g. "
            f"{_names(examples)}. An assignment puts each contig in one genome."
        )
    clusters = mc.clusters
    clusters = clusters.loc[clusters["round"].to_numpy() == round_name]
    names = clusters["name"].astype(str)
    genome_of = {name: _normalize_genome_name(name) for name in names}
    table = dict(
        zip(contigs, members["cluster"].astype(str).map(genome_of), strict=True)
    )

    held = clusters["n_contigs"].to_numpy() > 0
    unbinned = held & (names.map(genome_of).to_numpy() == UNBINNED)
    for rows, what in (
        (~held, "hold no contig of the map, and make no genome"),
        (unbinned, f"are named as no genome, so their contigs go to {UNBINNED}"),
    ):
        if rows.any():
            logger.warning(
                "%d cluster(s) of round %r %s: %s.",
                int(rows.sum()),
                round_name,
                what,
                _names(names[rows].tolist()),
            )
    tool_columns = [c for c in clusters.columns if c not in _CLUSTER_KEY_COLUMNS]
    genomes = clusters.loc[held & ~unbinned, ["name", *tool_columns]]
    # By position: a tool column may itself be called "genome_id".
    genomes = rename_key_columns(
        genomes.reset_index(drop=True), {0: "genome_id"}, kind=f"Round {round_name!r}"
    )
    logger.info(
        "Round %r assigns %d contig(s) to %d genome(s)%s.",
        round_name,
        len(table),
        len(genomes),
        f", with {len(tool_columns)} column(s) of its clusters" if tool_columns else "",
    )
    return table, genomes


def _and(items: list[str]) -> str:
    """Join phrases as English does: ``a``, ``a and b``, ``a, b and c``."""
    return items[0] if len(items) == 1 else f"{', '.join(items[:-1])} and {items[-1]}"


def _log_nothing_moved(
    *,
    genomes_from: str | None,
    reorder: bool,
    strategy: str,
    source_ordering: str | None,
    ordering: str,
    qc_block: Literal["recomputed", "dropped"] | None,
    metadata_keys: list[str],
) -> None:
    """Say what a reassignment that moves no contig changes all the same.

    Alone, a table that moves nothing is most likely the wrong table (or the
    wrong ``--contigs-format``), which is worth a WARNING.  But the output may
    still differ from the input in what the caller asked for -- a genomes
    table, a layout, metadata -- and in a QC block the command recomputes from
    the pixels or drops; the message names each, and drops to INFO when the
    caller changed something on purpose.  A carried block is not named: with
    no contig moved, it is the source's.

    Args:
        genomes_from: What replaced the ``/genomes`` metadata columns (the
            genomes table, or a round's clusters), or ``None``.
        reorder: Whether the contigs (hence bins and pixels) are re-laid out.
        strategy: The layout strategy, for the message.
        source_ordering: The source's ``contig-ordering`` attribute.
        ordering: The output's ``contig-ordering`` attribute.
        qc_block: ``"recomputed"`` or ``"dropped"`` when that happens to the
            source's QC block; ``None`` when it has none, or it is carried.
        metadata_keys: Metadata keys the caller merged in, provenance aside.
    """
    asked = []
    if genomes_from:
        asked.append(f"its /genomes metadata columns (from {genomes_from})")
    if reorder:
        asked.append(f"its contig layout (re-grouped as {strategy!r})")
    elif ordering != source_ordering:
        asked.append(f"its contig-ordering attribute (now {ordering!r})")
    if qc_block == "dropped":
        asked.append("its QC block (dropped)")
    if metadata_keys:
        asked.append(f"its metadata key(s) ({', '.join(metadata_keys)})")
    also = asked + (
        ["its QC block (recomputed from the pixels)"]
        if qc_block == "recomputed"
        else []
    )
    logger.log(
        logging.INFO if asked else logging.WARNING,
        "No contig changes genome; the output differs from the input only in %s.",
        _and(["its provenance metadata", *also]),
    )


def _resolve_layout(layout: str, source_ordering: str | None) -> str:
    """Return the contig-ordering strategy to lay the output out with.

    Args:
        layout: One of :data:`LAYOUT_CHOICES`.
        source_ordering: The source file's ``contig-ordering`` attribute.

    Returns:
        ``"keep"`` to leave the physical contig order alone, or the name of a
        :func:`metacooler.io.create._build_contig_order` strategy to re-derive
        it with.

    Raises:
        ValueError: If *layout* is not one of :data:`LAYOUT_CHOICES`.
    """
    if layout not in LAYOUT_CHOICES:
        raise ValueError(
            f"layout must be one of {list(LAYOUT_CHOICES)}, got {layout!r}"
        )
    if layout != "auto":
        return layout
    # Preserve whatever the source file guaranteed: regroup a genome-grouped
    # file (so genome_offset and genome_extent keep working), and leave a file
    # that never grouped its contigs exactly where it is.
    if source_ordering in GENOME_GROUPED_ORDERINGS:
        return str(source_ordering)
    return "keep"


def _scattered_genomes(
    contig_order: list[str], assignment: dict[str, str]
) -> list[str]:
    """Return the genomes whose contigs do not form one contiguous run.

    Args:
        contig_order: The physical contig order.
        assignment: Contig → genome mapping over the same contigs.

    Returns:
        Sorted names of the genomes split into two or more runs of rows.
    """
    labels = [assignment[contig] for contig in contig_order]
    runs = Counter(
        label for i, label in enumerate(labels) if i == 0 or label != labels[i - 1]
    )
    return sorted(genome for genome, n_runs in runs.items() if n_runs > 1)


def _kept_ordering(
    source_ordering: str | None,
    contig_order: list[str],
    contig_lengths: dict[str, int],
    before: dict[str, str],
    assignment: dict[str, str],
) -> str:
    """Return the ``contig-ordering`` value for a relabelled (un-permuted) file.

    A label like ``genome-then-alpha`` is a claim about the row order, and the
    reassignment may have falsified it.  ``alpha``/``fasta``/``cool`` do not
    mention genomes, so they survive untouched; a genome-grouped label survives
    only if the order it *would* produce under the new assignment is the order
    the file already has.  Otherwise the file is labelled
    :data:`CUSTOM_ORDERING` — which also stops ``validate()`` from enforcing a
    grouping the rows no longer have.

    A label that does not promise grouping can still describe a file whose
    genomes happen to be contiguous — every ``collect``ed map is, under
    ``cool`` — and relabelling may scatter them.  Nothing on disk becomes
    false, so the label stays, but the loss is warned about by name: it is
    exactly what ``layout="auto"`` does not protect against for such a file.

    Args:
        source_ordering: The source file's ``contig-ordering`` attribute.
        contig_order: The (unchanged) physical contig order.
        contig_lengths: Contig name → length, for the length-based strategy.
        before: The source's contig → genome mapping.
        assignment: The new contig → genome mapping.

    Returns:
        The ``contig-ordering`` value to write.
    """
    if source_ordering not in GENOME_GROUPED_ORDERINGS:
        scattered = _scattered_genomes(contig_order, assignment)
        if scattered and not _scattered_genomes(contig_order, before):
            logger.warning(
                "Every genome of the source occupied one contiguous block of "
                "contigs, but contig-ordering=%r does not promise it, so the "
                "rows were left where they are and %d genome(s) are now "
                "scattered: %s. Anything that needs one bin range per genome "
                "('show'/'ps' region strings, genome_extent) fails for those; "
                "selecting by contig membership is unaffected. Pass "
                "layout='genome-then-alpha' or 'genome-then-length' to re-group "
                "the file instead.",
                source_ordering,
                len(scattered),
                _names(scattered),
            )
    if source_ordering in _ASSIGNMENT_INDEPENDENT_ORDERINGS:
        return str(source_ordering)
    if source_ordering in GENOME_GROUPED_ORDERINGS:
        would_be = _build_contig_order(
            contig_lengths,
            assignment,
            ordering=cast("ContigOrderStrategy", source_ordering),
        )
        if would_be == contig_order:
            return str(source_ordering)
        logger.warning(
            "The contigs are no longer laid out as %r under the new assignment, "
            "so the file is recorded as contig-ordering=%r. A genome's contigs "
            "may now be scattered, which makes genome_offset non-delimiting and "
            "'show'/'ps' region strings that name a genome fail; selecting by "
            "contig membership ('dump --genomes', 'extract --genomes') is "
            "unaffected. Pass layout='%s' to re-group the file instead.",
            source_ordering,
            CUSTOM_ORDERING,
            source_ordering,
        )
        return CUSTOM_ORDERING
    return source_ordering or CUSTOM_ORDERING


def _carry_genome_metadata(
    old_genomes: pd.DataFrame,
    keep: set[str],
    restated: set[str],
    labels: Sequence[str] = (),
) -> pd.DataFrame | None:
    """Extract the user metadata columns of ``/genomes`` for re-merging.

    Only the columns metacooler does not keep itself are carried: ``length``,
    ``n_contigs``, ``n_bins`` and the fingerprint are recomputed from the new
    assignment, and the ``qc_*`` columns are per-genome contact tallies that
    the reassignment invalidates outright.

    The results of a genome whose contigs change (see
    docs/format.md#results-and-labels) are carried empty: computed from its
    old contigs, they no longer describe it. Its labels are carried as they
    are.

    The frame is restricted to genomes that still exist, so
    ``_report_genome_table_divergence`` only reports what is genuinely new
    (a MAG with no metadata) rather than re-reporting the genomes the caller has
    already been told disappeared.

    Args:
        old_genomes: The source file's ``/genomes`` table.
        keep: Genome names present in the new assignment.
        restated: Genome names that gained or lost a contig: their results are
            emptied, with a warning.
        labels: The labels of the source's ``/genomes``.

    Returns:
        A frame keyed by ``genome_id`` (the genome name) plus the carried
        columns, or ``None`` when the source carried no user metadata.
    """
    extra = [
        c for c in old_genomes.columns if c != "name" and not is_own_genome_column(c)
    ]
    if not extra:
        return None
    frame = old_genomes.loc[
        old_genomes["name"].astype(str).isin(keep), ["name", *extra]
    ].reset_index(drop=True)
    logger.info(
        "Carrying %d metadata column(s) over from the source /genomes table: %s.",
        len(extra),
        ", ".join(map(str, extra)),
    )
    results = result_columns(extra, labels)
    stale = frame["name"].astype(str).isin(restated).to_numpy()
    if results and stale.any():
        logger.warning(
            "Emptied the result(s) %s of %d genome(s) whose contigs changed: %s. "
            "Computed from their old contigs, they no longer describe them; "
            "compute them again (a column that names the genome rather than "
            "describes its contigs is a label: 'annotate --label' keeps it).",
            ", ".join(map(str, results)),
            int(stale.sum()),
            named(sorted(frame["name"].astype(str)[stale])),
        )
        frame = blank_rows(frame, results, stale)
    return frame.rename(columns={"name": "genome_id"})


def _carry_contig_metadata(
    old_contigs: pd.DataFrame, assignment: dict[str, str]
) -> pd.DataFrame | None:
    """Extract the user metadata columns of ``/contigs`` for re-merging.

    Contigs themselves are untouched by a reassignment — same names, same
    lengths, same bins — so every extra column stays valid and is carried
    verbatim.  The two per-contig QC columns are the exception: they belong to
    the QC block, which :func:`reassign` carries (or drops) as a whole.  A
    user's own ``qc_*`` column is metadata like any other.

    Args:
        old_contigs: The source file's ``/contigs`` table.
        assignment: The new contig → genome mapping, used to shape the frame
            like a parsed ``--contigs`` table.

    Returns:
        A frame with ``contig_name``, ``genome_id`` and the carried columns, or
        ``None`` when the source carried no extra column.
    """
    derived = {"name", "length", "genome_id"}
    extra = [
        c for c in strip_contig_qc_columns(old_contigs).columns if c not in derived
    ]
    if not extra:
        return None
    names = old_contigs["name"].astype(str)
    frame = pd.DataFrame({"contig_name": names, "genome_id": names.map(assignment)})
    for column in extra:
        frame[column] = old_contigs[column].to_numpy()
    logger.info(
        "Carrying %d metadata column(s) over from the source /contigs table: %s.",
        len(extra),
        ", ".join(map(str, extra)),
    )
    return frame


def _build_metadata(
    source_metadata: dict,
    extra: dict | None,
    *,
    source_uri: str,
    table: str,
    layout: str,
    n_moved: int,
    round_name: str | None = None,
) -> tuple[dict, bool]:
    """Assemble the output's ``metadata`` attribute.

    The source metadata is carried over minus its QC block: two of its four
    categories, and every per-genome count, are defined by the contig→genome
    assignment, so the caller measures the output's block (see
    :func:`_measure_qc`) rather than copy the source's here.  The run's entry
    is appended to the ``reassign`` history, unless it moves no contig and
    the last entry records the same reassignment: run again, it changes
    nothing, and a map re-binned in place from the same assignment run after
    run would otherwise fill its history with that one entry.

    Args:
        source_metadata: The source file's ``metadata`` attribute.
        extra: Keys to merge in (the CLI passes ``commands`` here, which is
            *appended* to the carried provenance list rather than replacing it,
            as the entry of this run is to the ``reassign`` history: each
            keeps its last :data:`~metacooler.schema.HISTORY_LENGTH` entries).
        source_uri: URI of the file being reassigned, for the history entry.
        table: Path of the reassignment table, for the history entry.
        layout: Resolved layout strategy, for the history entry.
        n_moved: Number of contigs that changed genome.
        round_name: The clustering round the assignment came from, if any,
            for the history entry.

    Returns:
        ``(metadata, had_qc)`` — the metadata to write, and whether the source
        carried a QC block (so the caller can offer to recompute it).
    """
    had_qc = QC_METADATA_KEY in source_metadata
    metadata = strip_qc_metadata(source_metadata)
    for key, value in (extra or {}).items():
        if key == "commands":
            append_history(metadata, key, value if isinstance(value, list) else [value])
        else:
            metadata[key] = value
    entry: dict[str, object] = {"source": source_uri, "table": table}
    if round_name is not None:
        entry["round"] = round_name
    entry["layout"] = layout
    history = metadata.get("reassign")
    last = history[-1] if isinstance(history, list) and history else None
    if n_moved == 0 and isinstance(last, dict) and _same_reassignment(last, entry):
        # Run again, a reassignment moves nothing: its entry is there already
        # (metaTOR re-bins its map in place from the same assignment).
        logger.debug(
            "The last entry of the reassign history records this reassignment."
        )
    else:
        entry["n_contigs_reassigned"] = int(n_moved)
        append_history(metadata, "reassign", [entry])
    return metadata, had_qc


def _same_reassignment(recorded: dict, entry: dict[str, object]) -> bool:
    """Whether the history entry *recorded* is of the reassignment *entry*
    describes (its ``source``, ``table``, ``round`` and ``layout``), whatever
    number of contigs it moved."""
    return {k: v for k, v in recorded.items() if k != "n_contigs_reassigned"} == entry


def _materialise_copy(
    mc: MetaCooler, target: Path, metadata: dict | None = None
) -> None:
    """Copy the source map to *target* as a standalone ``.metacool`` file.

    A fresh copy (:func:`metacooler.io.staging.copy_fresh`): every object as
    stored -- balancing weights, extra pixel columns, HDF5 chunking and
    filters, attributes with their dtypes -- but none of the space earlier
    edits left in the source, which a byte copy carried into every map
    relabelled from it, the map growing with each.  An mmetacool *entry* is
    copied into the root of a new file, so the output of ``reassign`` is
    always a single map rather than a collection.

    Args:
        mc: The open source file.
        target: Path to write; must not exist.
        metadata: The copy's ``metadata`` attribute, if not the source's:
            written once, with the copy (see ``copy_fresh``).
    """
    group = mc._group_path.strip("/")
    # The map read is the map copied: a file replaced or written since is
    # refused (MapChangedError), before and after the copy.
    mc._check_unchanged()
    copy_fresh(mc.store, target, group=group or None, metadata=metadata)
    mc._check_unchanged()


#: Where the relabel path builds the new ``/genomes``, ``/contigs`` and
#: ``genome_offset`` before swapping them in.
_SCRATCH = ".reassign-scratch"


def _build_relabelled_contigs(
    stored: h5py.Group, new: h5py.Group, contigs: pd.DataFrame
) -> None:
    """Write the relabelled ``/contigs`` into *new*, in the column order of *contigs*.

    ``genome_id`` is written anew, and so is a QC column the file does not hold
    with these values; every other column is the file's, linked as stored (the
    dataset itself, not a copy, which HDF5 would leave behind as dead space
    once the old group is deleted). A stored QC column that *contigs* lacks is
    left out. The group's attributes are the stored group's.

    Args:
        stored: The map's ``/contigs`` group.
        new: The empty group to fill (created with ``track_order=True``).
        contigs: The rebuilt ``/contigs`` table, in the file's row order.
    """
    for column in contigs.columns:
        wanted = contigs[column].to_numpy()
        if column == "genome_id":
            write_column(new, column, wanted.astype(np.int32))
        elif column in stored and (
            column not in QC_CONTIG_COLUMNS
            or np.array_equal(stored[column][()], wanted)
        ):
            new[column] = stored[column]
        else:
            write_column(new, column, wanted)
    for key, value in stored.attrs.items():
        new.attrs[key] = value


def _write_relabelled(
    path: Path,
    group_path: str,
    genomes: pd.DataFrame,
    contigs: pd.DataFrame,
    genome_offset: np.ndarray,
    ordering: str,
    metadata: dict | None,
    *,
    assignment_changed: bool = True,
    labels: Sequence[str] = (),
    change: Reassignment | None = None,
) -> None:
    """Rewrite the genome-dependent parts of a map, in place, leaving bins alone.

    Everything the reassignment cannot touch — ``/bins``, ``/pixels``,
    ``chrom_offset``, ``bin1_offset``, every extra ``/contigs`` column — keeps
    its values, because the contig rows keep their positions.  The values
    written are ``/genomes`` (whose rows are derived), ``/contigs/genome_id``,
    ``indexes/genome_offset`` and the affected attributes, and the per-contig
    QC columns are made to match *contigs*: written where it has them and the
    file's differ, removed where it has none.

    ``/contigs`` is rebuilt with the columns of *contigs*, in its order, the
    order the regroup path writes: columns are listed in creation order, so
    rewriting ``genome_id`` alone moved it after every other column.  A column
    the relabelling leaves alone is the stored dataset, linked into the new
    group — dtype, chunks, filters.  So the tables on disk are the ones the
    regroup path would write.

    Both tables and ``genome_offset`` are built in a scratch group, then
    swapped in, with the attributes.  *path* is a staged copy (in place) or the
    staged output: a failure, Ctrl-C included, leaves the map as it was.

    Args:
        path: File to modify.
        group_path: HDF5 group of the map (``"/"`` for a plain metacool).
        genomes: The rebuilt ``/genomes`` table.
        contigs: The rebuilt ``/contigs`` table, in the file's existing row
            order.
        genome_offset: CSR offsets over ``/contigs``, length ``n_genomes + 1``.
        ordering: Value for the ``contig-ordering`` attribute.
        metadata: Value for the ``metadata`` attribute; ``None`` leaves it as
            it is, for a copy that was given it (see :func:`_materialise_copy`).
        assignment_changed: Some contig changed genome, so the normalization
            weights computed per genome (or fitted on the pairs of contigs of
            one genome) no longer hold and are dropped, and so do the
            dendrograms and the links that no longer hold (see *change*).
        labels: The labels of the source's ``/genomes`` (see
            docs/format.md#results-and-labels), marked again in ``/genomes``,
            which is written anew.
        change: What the reassignment changed, when some contig changed
            genome: the dendrograms and the links of the genomes that keep
            their contigs are kept (see
            :func:`metacooler.io.dendrograms.carry_held_dendrograms` and
            :func:`metacooler.io.links.carry_links`).

    Raises:
        ValueError: If *contigs* does not describe the same contigs, in the same
            order, as the file on disk — the precondition that makes writing
            only ``genome_id`` equivalent to rewriting the table.
    """
    check_ascii_names(genomes, contigs)
    # The fingerprint of each genome's contigs, and metacooler's columns first.
    genomes = with_fingerprints(genomes, contigs["name"], contigs["genome_id"])
    contigs = contigs[ordered_columns("contigs", contigs.columns)]
    with h5py.File(path, "r+") as f:
        key = group_path.strip("/")
        grp = f[key] if key else f

        on_disk = [
            name.decode() if isinstance(name, bytes) else str(name)
            for name in grp["contigs"]["name"][:]
        ]
        if on_disk != contigs["name"].astype(str).tolist():
            raise ValueError(
                "The rebuilt contigs table does not match the file's contig "
                "rows; refusing to write genome ids that would not line up."
            )

        # What no longer matches the map goes, rather than be renumbered as
        # if it did (metacooler.io.unmatched), as a re-grouping drops it.
        drop_unmatched(grp)
        # The genomes' rows before the relabelling, which the dendrograms
        # name them by, and the scaffolds' genomes.
        old_genomes = pd.Index(
            [
                name.decode() if isinstance(name, bytes) else str(name)
                for name in grp["genomes"]["name"][:]
            ]
        )
        old_genome_ids = np.asarray(grp["contigs"]["genome_id"][()])
        if _SCRATCH in grp:
            del grp[_SCRATCH]
        try:
            scratch = grp.create_group(_SCRATCH)
            genomes_group = scratch.create_group("genomes", track_order=True)
            for column in genomes.columns:
                write_column(genomes_group, column, genomes[column].values)
            for key, value in grp["genomes"].attrs.items():
                genomes_group.attrs[key] = value
            _build_relabelled_contigs(
                grp["contigs"],
                scratch.create_group("contigs", track_order=True),
                contigs,
            )
            write_column(scratch, "genome_offset", genome_offset, dtype=np.int64)
        except BaseException:
            if _SCRATCH in grp:
                del grp[_SCRATCH]
            raise
        # The swap is never interrupted halfway in the map itself: it runs in
        # a staged copy, in place as for an output (see
        # metacooler.io.staging), which only replaces the map once it
        # validates.
        for table in ("genomes", "contigs"):
            del grp[table]
            grp.move(f"{_SCRATCH}/{table}", table)
        if "genome_offset" in grp["indexes"]:
            del grp["indexes"]["genome_offset"]
        grp.move(f"{_SCRATCH}/genome_offset", "indexes/genome_offset")
        grp.attrs["ngenomes"] = len(genomes)
        grp.attrs["contig-ordering"] = ordering
        if metadata is not None:
            write_metadata(grp, metadata)
        # /genomes is written anew: its labels are marked again.
        mark_labels(grp["genomes"], labels)
        if assignment_changed:
            assert change is not None  # measured for a reassignment
            # The weights computed from the assignment go, and what was
            # computed with one; of the rest, what still holds is kept: the
            # contigs and the clusters are where they were.
            bins = grp["bins"]
            stale = stale_weights(bins, assignment=True)
            for name in stale:
                del bins[name]
            warn_dropped_weights(stale, _ASSIGNMENT)
            if not drop_stale_dendrograms(grp, weights=stale):
                carry_held_dendrograms(
                    grp,
                    grp,
                    genome_map=change.genome_map,
                    genome_names=old_genomes.to_numpy(dtype=object),
                    new_genomes=_made_genomes(change, genomes, contigs),
                )
            carry_links(grp, grp, weights=stale, change=change)
            drop_stale_scaffolds(grp, weights=stale)
        else:
            # Every genome keeps its contigs, maybe not its row.
            genome_map = pd.Index(genomes["name"].astype(str)).get_indexer(old_genomes)
            carry_dendrograms(grp, grp, genome_map=genome_map)
            carry_links(grp, grp, genome_map=genome_map)
        # The scaffolds of each genome that keeps its contigs, whatever the
        # others do; and the lineage of each, under its new name.
        carry_scaffolds(
            grp, grp, assignment=(old_genomes.to_numpy(dtype=object), old_genome_ids)
        )
        carry_taxonomy(grp, grp, genome_names=old_genomes.to_numpy(dtype=object))
        del grp[_SCRATCH]


#: What a re-grouping writes: the root members, the root attributes (cooler's
#: and metacooler's; a legacy ``assembly-name`` is carried as
#: ``genome-assembly``), the pixel columns and the index datasets.
_REGROUP_ROOT_MEMBERS = frozenset(
    {
        "genomes",
        "contigs",
        "bins",
        "pixels",
        "indexes",
        "chroms",
        CLUSTERS_GROUP,
        DENDROGRAMS_GROUP,
        LINKS_GROUP,
        SCAFFOLDS_GROUP,
        MARKERS_GROUP,
        TAXONOMY_GROUP,
        SEQUENCES_GROUP,
    }
)
_REGROUP_ROOT_ATTRS = frozenset(
    {
        "assembly-name",
        "bin-size",
        "bin-type",
        "contig-ordering",
        "creation-date",
        "format",
        "format-url",
        "format-version",
        "generated-by",
        "genome-assembly",
        "metacooler-format",
        "metacooler-format-url",
        "metacooler-format-version",
        "metadata",
        "nbins",
        "nchroms",
        "ngenomes",
        "nnz",
        "storage-mode",
        "sum",
    }
)
_REGROUP_PIXEL_COLUMNS = frozenset({"bin1_id", "bin2_id", "count"})
_REGROUP_INDEXES = frozenset({"chrom_offset", "bin1_offset", "genome_offset"})


def _not_carried_by_regroup(mc: MetaCooler) -> list[str]:
    """What a re-grouping of the map would not carry, each named.

    :func:`_rewrite_regrouped` writes the map anew from its tables: the
    columns of ``/genomes``, ``/contigs`` and ``/bins`` (the weights with their
    attributes), the counts of ``/pixels``, the clustering rounds (rebuilt
    from their rounds, table and members) and the ``metadata``.  Anything else
    the map holds -- another group or dataset at its root, a root attribute,
    another pixel column or index, an attribute of a table or of one of its
    columns (but a weight's, the ``label`` of a ``/genomes`` column and the
    ``aggregate`` of a ``/contigs`` column), anything else in ``/clusters`` --
    is not written.
    """
    from metacooler.io.weights import weight_columns

    dropped: list[str] = []
    with mc.open() as grp:
        dropped += [f"/{key}" for key in grp if key not in _REGROUP_ROOT_MEMBERS]
        dropped += [
            f"the root attribute {key!r}"
            for key in grp.attrs
            if key not in _REGROUP_ROOT_ATTRS
        ]
        dropped += [
            f"/pixels/{key}"
            for key in grp["pixels"]
            if key not in _REGROUP_PIXEL_COLUMNS
        ]
        dropped += [
            f"/indexes/{key}" for key in grp["indexes"] if key not in _REGROUP_INDEXES
        ]
        weights = set(weight_columns(grp["bins"]))
        for table in ("genomes", "contigs", "bins", "pixels", "indexes"):
            node = grp[table]
            if node.attrs:
                dropped.append(
                    f"the attributes of /{table} ({', '.join(sorted(node.attrs))})"
                )
            for key in node:
                column = node[key]
                if not isinstance(column, h5py.Dataset) or (
                    table == "bins" and key in weights
                ):
                    continue
                # A label of /genomes is marked again (mark_labels), and so
                # are the aggregates of /contigs (mark_aggregates).
                lost = sorted(
                    name
                    for name in column.attrs
                    if not (table == "genomes" and name == LABEL_ATTR)
                    and not (table == "contigs" and name == AGGREGATE_ATTR)
                )
                if lost:
                    dropped.append(
                        f"the attributes of /{table}/{key} ({', '.join(lost)})"
                    )
        dropped += _clusters_not_carried(grp)
        dropped += _dendrograms_not_carried(grp)
        dropped += _links_not_carried(grp)
        dropped += _scaffolds_not_carried(grp)
        dropped += _markers_not_carried(grp)
        dropped += _taxonomy_not_carried(grp)
    return dropped


def _clusters_not_carried(grp: h5py.Group) -> list[str]:
    """What a re-grouping would not carry of the map's ``/clusters``.

    The group is rebuilt from its rounds, table and members
    (:func:`metacooler.io.clusters.copy_clusters`), so anything else it holds
    -- another dataset or group, an attribute of the group or of one of its
    datasets -- is lost: it is found by rebuilding the group in memory and
    comparing the two.
    """
    from metacooler.io.clusters import _read_group, _write_group

    return _not_rebuilt(grp, CLUSTERS_GROUP, _read_group, _write_group)


def _dendrograms_not_carried(grp: h5py.Group) -> list[str]:
    """What a re-grouping would not carry of the map's ``/dendrograms``, which
    it rebuilds from their table, leaves and merges
    (:func:`metacooler.io.dendrograms.carry_dendrograms`), as
    :func:`_clusters_not_carried` says of the clusters."""
    from metacooler.io.dendrograms import _read_group, _write_group

    return _not_rebuilt(grp, DENDROGRAMS_GROUP, _read_group, _write_group)


def _links_not_carried(grp: h5py.Group) -> list[str]:
    """What a re-grouping would not carry of the map's ``/links``, which it
    rebuilds from each set's attributes and table
    (:func:`metacooler.io.links.carry_links`), as
    :func:`_clusters_not_carried` says of the clusters."""
    from metacooler.io.links import _read_group, _write_group

    return _not_rebuilt(grp, LINKS_GROUP, _read_group, _write_group)


def _scaffolds_not_carried(grp: h5py.Group) -> list[str]:
    """What a re-grouping would not carry of the map's ``/scaffolds``, which
    it rebuilds from their attributes and tables
    (:func:`metacooler.io.scaffolds.carry_scaffolds`), as
    :func:`_clusters_not_carried` says of the clusters."""
    from metacooler.io.scaffolds import _read_group, _write_group

    return _not_rebuilt(grp, SCAFFOLDS_GROUP, _read_group, _write_group)


def _markers_not_carried(grp: h5py.Group) -> list[str]:
    """What a re-grouping would not carry of the map's ``/markers``, which it
    rebuilds from their attributes and tables
    (:func:`metacooler.io.markers.carry_markers`), as
    :func:`_clusters_not_carried` says of the clusters."""
    from metacooler.io.markers import _read_group, _write_group

    return _not_rebuilt(grp, MARKERS_GROUP, _read_group, _write_group)


def _taxonomy_not_carried(grp: h5py.Group) -> list[str]:
    """What a re-grouping would not carry of the map's ``/taxonomy``, which
    it rebuilds from its sources and table
    (:func:`metacooler.io.taxonomy.carry_taxonomy`), as
    :func:`_clusters_not_carried` says of the clusters."""
    from metacooler.io.taxonomy import _read_group, _write_group

    return _not_rebuilt(grp, TAXONOMY_GROUP, _read_group, _write_group)


def _not_rebuilt(grp: h5py.Group, name: str, read, write) -> list[str]:
    """What the group *name* of a map holds that rebuilding it from what
    *read* gives with *write* does not, each named (none without the group)."""
    import uuid

    if name not in grp:
        return []
    source = grp[name]
    with h5py.File(
        f"metacooler-probe-{uuid.uuid4().hex}.h5",
        "w",
        driver="core",
        backing_store=False,
    ) as probe:
        rebuilt = probe.create_group(name)
        write(rebuilt, read(source))
        return _not_in(source, rebuilt, f"/{name}")


def _not_in(node: h5py.Group | h5py.Dataset, rebuilt, prefix: str) -> list[str]:
    """What *node* holds that *rebuilt* does not: members and attributes, each
    named by its path under *prefix*."""
    lost = [
        f"the attribute {name!r} of {prefix}"
        for name in node.attrs
        if name not in rebuilt.attrs
    ]
    if isinstance(node, h5py.Group):
        for name in node:
            child = f"{prefix}/{name}"
            if name not in rebuilt or isinstance(node[name], h5py.Group) != isinstance(
                rebuilt[name], h5py.Group
            ):
                lost.append(child)
            else:
                lost += _not_in(node[name], rebuilt[name], child)
    return lost


def _rewrite_regrouped(
    mc: MetaCooler,
    target: Path,
    genomes: pd.DataFrame,
    contigs: pd.DataFrame,
    contig_order: list[str],
    ordering: str,
    metadata: dict,
    chunksize: int,
    *,
    assignment_changed: bool = True,
    labels: Sequence[str] = (),
    change: Reassignment | None = None,
) -> None:
    """Write a new file with the contigs re-ordered and the pixels remapped.

    The permutation is a *relabelling of bin ids*, not a change of contacts:
    every pixel keeps its count and its two bins, which merely acquire new
    indices (and get swapped back into the upper triangle when the permutation
    inverts a pair).  Extra ``/bins`` columns ride along with their bins, so a
    balanced file stays balanced.

    Args:
        mc: The open source file.
        target: Path to write.
        genomes: The rebuilt ``/genomes`` table.
        contigs: The rebuilt ``/contigs`` table, in *contig_order*.
        contig_order: The new physical contig order.
        ordering: Value for the ``contig-ordering`` attribute.
        metadata: Value for the ``metadata`` attribute.
        chunksize: Source pixels read and remapped per chunk.
        assignment_changed: Some contig changed genome: the normalization
            weights that depend on the assignment are not carried over.  The
            others are, with their attributes, which cooler does not write.
        labels: The labels of the source's ``/genomes`` (see
            docs/format.md#results-and-labels), marked again in the new
            table.
        change: What the reassignment changed, when some contig changed
            genome: the dendrograms and the links that still hold are carried
            (see :func:`_write_relabelled`).
    """
    with mc.open() as grp:
        source_bins = grp["bins"]
        stale = stale_weights(source_bins, assignment=assignment_changed)
        carried_attrs = weight_attrs(
            source_bins, [c for c in weight_columns(source_bins) if c not in stale]
        )
    warn_dropped_weights(stale, _ASSIGNMENT)
    bins_remapped, old_to_new_bin = _remap_bins(
        mc.bins().drop(columns=stale), contig_order, keep_extra_columns=True
    )
    chrom_offset, genome_offset = _compute_all_offsets(bins_remapped, contigs, genomes)
    check_ascii_names(genomes, contigs)

    source = str(mc.store) if mc._group_path == "/" else mc.uri
    count_dtype = resolve_count_dtype(
        mc._clr.pixels()[0:1]["count"].dtype, context="reassign"
    )
    binsize = mc.binsize
    binsize = None if binsize is None else int(binsize)

    write_cooler(
        target,
        bins_remapped,
        _stream_remapped_pixels(
            source,
            int(mc.info["nnz"]),
            old_to_new_bin,
            nproc=1,
            count_dtype=count_dtype,
            chunksize=chunksize,
        ),
        binsize=binsize,
        # Neither the chunks nor their sequence are ordered: a permutation
        # moves a late bin pair anywhere. write_cooler sorts each chunk.
        ordered=False,
        symmetric_upper=True,
        assembly=mc.info.get("assembly") or "unknown",
        metadata=metadata,
        dtypes={"count": count_dtype},
    )
    _finalize_metacool_file(
        target,
        genomes,
        contigs,
        chrom_offset,
        genome_offset,
        contig_ordering=ordering,
        assembly_name=mc.info.get("assembly"),
        binsize=binsize,
    )
    # cooler wrote the carried weights' values but not their attributes; and
    # the clustering rounds name contigs by row: renumber them with the rows.
    # So do the dendrograms, genomes and contigs: those of the genomes that
    # keep their contigs, when a contig moved. So do the link sets: of those
    # that depend on the assignment, the links that still hold, when a contig
    # moved; the scaffolds of the genomes that keep their contigs; the marker
    # genes and the sequences, which are of the contigs alone; and the lineage
    # of each genome that keeps its contigs, which follows them.
    new_row = pd.Index(contig_order).get_indexer(mc.contigs["name"].astype(str))
    genome_map = pd.Index(genomes["name"].astype(str)).get_indexer(
        mc.genomes["name"].astype(str)
    )
    with mc.open() as src, h5py.File(target, "r+") as dst:
        restore_weight_attrs(dst["bins"], carried_attrs)
        mark_labels(dst["genomes"], labels)
        mark_aggregates(dst["contigs"], mc.aggregates)
        copy_clusters(src, dst, new_row, contigs["length"].to_numpy(np.int64))
        if not assignment_changed:
            carry_dendrograms(src, dst, genome_map=genome_map, contig_map=new_row)
        else:
            assert change is not None  # measured for a reassignment
            gone = stale_dendrograms(src, weights=stale)
            if gone:
                warn_dropped_dendrograms(gone)
            else:
                carry_held_dendrograms(
                    src,
                    dst,
                    genome_map=change.genome_map,
                    genome_names=mc.genomes["name"].to_numpy(dtype=object),
                    contig_map=new_row,
                    new_genomes=_made_genomes(change, genomes, contigs),
                )
        carry_links(
            src,
            dst,
            genome_map=None if assignment_changed else genome_map,
            contig_map=new_row,
            weights=stale,
            change=change if assignment_changed else None,
        )
        carry_scaffolds(src, dst, contig_map=new_row, weights=stale)
        carry_markers(src, dst, contig_map=new_row)
        carry_sequences(src, dst, contig_map=new_row)
        carry_taxonomy(src, dst)


def _carried_contig_qc(block: object, old_contigs: pd.DataFrame) -> pd.DataFrame | None:
    """Return the source's per-contig QC counts, if its block can be carried.

    The block is carried when the per-contig columns it was stored with are
    there and still describe it: same block version, and per-contig counts
    adding up to the block's intra-contig totals (a ``qc --store`` from a
    release without per-contig columns rewrites the block and leaves older
    columns behind).  Otherwise the caller recomputes the block from the pixels,
    as before those columns existed, and this says why.

    Args:
        block: The source's ``metadata["qc"]`` value.
        old_contigs: The source's ``/contigs`` table.

    Returns:
        The :data:`metacooler.qc.QC_CONTIG_COLUMNS` of *old_contigs*, indexed
        by contig name, or ``None`` when the block must be recomputed.
    """
    missing = [c for c in QC_CONTIG_COLUMNS if c not in old_contigs.columns]
    counts = None
    if not isinstance(block, dict):
        reason = "it is not a JSON object"
    elif missing:
        reason = (
            f"the source has no per-contig counts ({', '.join(missing)} in "
            "/contigs; maps written by metacooler 0.2.0 and earlier lack them)"
        )
    elif block.get("version") != QC_VERSION:
        reason = f"it is a version {block.get('version')!r} block, not {QC_VERSION}"
    elif not isinstance(block.get("distance_threshold"), int):
        reason = "it records no integer distance threshold"
    else:
        counts = old_contigs[list(QC_CONTIG_COLUMNS)]
        reason = (
            None
            if _contig_counts_add_up(block, counts.to_numpy())
            else "its per-contig counts do not add up to its intra-contig "
            "totals (they were stored by another run)"
        )
    if reason is None:
        assert counts is not None
        return counts.set_axis(old_contigs["name"].astype(str).to_numpy())
    if isinstance(block, dict) and block.get("source") == "pairs":
        logger.warning(
            "Recomputing the source's QC block from the pixels, since %s. It "
            "was measured on read positions (source='pairs'), and what only "
            "they can give is lost: the short/long intra-contig split is now "
            "measured between bin midpoints -- at one bin per contig every "
            "intra-contig contact becomes intra_contig_short and "
            "intra_contig_long drops to 0 -- and n_pairs_read and "
            "n_pairs_discarded go.",
            reason,
        )
    else:
        logger.info(
            "Recomputing the source's QC block from the pixels, since %s.", reason
        )
    return None


class _NewQC(NamedTuple):
    """The reassigned map's QC block, measured before anything is written.

    Attributes:
        summary: The ``metadata["qc"]`` block.
        per_genome: The ``/genomes`` ``qc_*`` columns, in the new genome order.
        per_contig: The ``/contigs`` ``qc_*`` columns, in the output's contig
            order.
        carried: Whether the intra-contig counts were carried over from the
            source; ``False`` when the whole block was recomputed from the
            pixels.
    """

    summary: dict
    per_genome: pd.DataFrame
    per_contig: pd.DataFrame
    carried: bool


def _measure_qc(
    mc: MetaCooler,
    genomes: pd.DataFrame,
    contigs: pd.DataFrame,
    block: object,
    carried: pd.DataFrame | None,
    chunksize: int,
) -> _NewQC:
    """Measure the reassigned map's QC block from the *source's* pixels.

    Done before anything is written: this pass over the pixels is the one long
    step, and a run stopped during it -- in place included -- then leaves the
    source's block and per-contig counts as they were, never none.  The
    source's pixels measure the output exactly: a pixel is classified by the
    contig and the (new) genome of each of its bins, and a re-grouping only
    renumbers the bins.

    With *carried*, the two intra-contig categories are the source's per-contig
    counts, summed per new genome, and every key of the source block that
    ``summary()`` does not compute (``source``, ``distance_threshold``,
    ``binsize``, ``n_pairs_read``, ...) is kept, so a ``create pairs`` block
    stays one; only the two inter-contig categories come from the pixels.
    Without it, the whole block is measured from the pixels, as ``qc --store``
    would, at the source's distance threshold.

    Args:
        mc: The open source map.
        genomes: The output's ``/genomes`` table.
        contigs: The output's ``/contigs`` table, with the new ``genome_id``.
        block: The source's ``metadata["qc"]`` value.
        carried: The source's per-contig counts (:func:`_carried_contig_qc`),
            or ``None`` to recompute the whole block.
        chunksize: Pixels read per iteration.

    Returns:
        A :class:`_NewQC`.
    """
    from metacooler.ops.qc import tally_map
    from metacooler.qc import DEFAULT_DISTANCE_THRESHOLD, bin_maps

    old_contigs = mc.contigs
    source_names = old_contigs["name"].astype(str).to_numpy()
    output_names = contigs["name"].astype(str).to_numpy()
    # A reassignment never adds or removes a contig, only moves it.
    rows = pd.Index(source_names).get_indexer(output_names)
    assert (rows >= 0).all(), "the reassigned map has contigs the source lacks"
    new_genome = np.empty(len(source_names), dtype=np.int64)
    new_genome[rows] = contigs["genome_id"].to_numpy(np.int64)
    if carried is not None:
        assert isinstance(block, dict)
        threshold = int(block["distance_threshold"])
        source = cast("Literal['pairs', 'pixels']", block.get("source", "pixels"))
    else:
        threshold = (
            block.get("distance_threshold", DEFAULT_DISTANCE_THRESHOLD)
            if isinstance(block, dict)
            else DEFAULT_DISTANCE_THRESHOLD
        )
        try:
            threshold = int(threshold)
        except (TypeError, ValueError):
            threshold = DEFAULT_DISTANCE_THRESHOLD
        source = "pixels"
    tally = ContactQC(
        len(genomes),
        threshold,
        source=source,
        unbinned_genome=unbinned_genome_id(genomes["name"]),
        n_contigs=None if carried is not None else len(source_names),
    )
    tally_map(
        mc,
        tally,
        chunksize=chunksize,
        maps=bin_maps(mc.bins(), old_contigs.assign(genome_id=new_genome)),
    )
    if carried is not None:
        assert isinstance(block, dict)
        tally.set_intra_contig(carried.to_numpy(), new_genome)
        # Every key summary() does not write records how the counts were
        # measured, which a reassignment does not change: carried as is.
        summary = tally.summary(
            **{k: v for k, v in block.items() if k not in QC_SUMMARY_KEYS}
        )
        logger.info(
            "Carried the source's intra-contig QC counts (source=%r) over to the "
            "new assignment and re-measured its inter-contig ones from the pixels.",
            source,
        )
    else:
        binsize = mc.binsize
        summary = tally.summary(binsize=None if binsize is None else int(binsize))
        logger.info("Recomputed the QC block for the new genome assignment")
    per_contig = tally.contig_table(source_names).iloc[rows].reset_index(drop=True)
    return _NewQC(
        summary,
        tally.genome_table(genomes["name"].to_numpy()),
        per_contig,
        carried is not None,
    )


def _with_columns(
    frame: pd.DataFrame, table: pd.DataFrame, columns: tuple[str, ...]
) -> pd.DataFrame:
    """*frame* with *columns* of *table* (same rows, same order) appended."""
    return frame.assign(**{column: table[column].to_numpy() for column in columns})


@locked_when_inplace
def reassign(
    uri: str | Path,
    contig_genome_map: str | Path | dict[str, str] | None = None,
    output: str | Path | None = None,
    *,
    round: str | None = None,
    contig_table_format: str = CONTIGS_FORMAT_DEFAULT,
    genomes_table: str | Path | None = None,
    genomes_table_format: str = GENOMES_FORMAT_DEFAULT,
    missing: Literal["keep", "unbinned"] | None = None,
    layout: Layout = "auto",
    inplace: bool = False,
    metadata: dict | None = None,
    qc: bool = True,
    chunksize: int = DEFAULT_CHUNKSIZE,
    force: bool = False,
    keep_partial: bool = True,
    record: bool | str = True,
) -> None:
    """Reassign the contigs of a metacool file to different genomes.

    The contact matrix is never recomputed: contigs, their lengths and their
    bins are exactly those of the source file, and every pixel keeps its count.
    What changes is which genome each contig belongs to, and everything derived
    from that — the ``/genomes`` table, the ``genome_id`` column, and (on the
    regroup path) the order the contigs are stored in.

    Args:
        uri: Source ``.metacool`` path or ``file.mmetacool::entries/name`` URI.
        contig_genome_map: Reassignment table (path), or a ready-made
            ``{contig: genome}`` mapping.  It need not cover every contig — see
            *missing*.  Leave it out to take the assignment from a *round*.
        output: Destination ``.metacool`` path.  Required unless *inplace*.
        round: The name of a clustering round of the map (``/clusters``; see
            ``MetaCooler.cluster_rounds``) to take the assignment from, instead
            of a table: each contig of the round goes to the genome named after
            its cluster, and the clusters' own columns (completeness, ...)
            become the new genomes' metadata, replacing those carried over from
            the source ``/genomes`` table as *genomes_table* does (which, when
            given too, is used instead).  A cluster named as no genome (``NA``,
            ``-1``, ...) sends its contigs to ``__unbinned__``, as in a table.
            A round in which a contig is in two clusters is refused.  The
            clusters themselves are left as they are, and the genomes made are
            the round's: no curation round is recorded (see *record*).
        contig_table_format: Which columns of the reassignment table hold the
            contig and the genome names, as accepted by
            :func:`metacooler.io.contigs.parse_contigs_table`:
            ``CONTIG,GENOME[,noheader]``, each a 1-based position or a header
            name, or an alias.  Extra columns of the table are ignored; only
            the two name columns are read.  Unused with *round*.
        genomes_table: Optional ``--genomes`` metadata table for the *new*
            genomes.  When given it replaces the metadata columns carried over
            from the source ``/genomes`` table rather than merging with them.
        genomes_table_format: Which column of *genomes_table* holds the genome
            names: a 1-based position or a header name, plus ``,noheader`` for
            a table without a header line.  Defaults to ``genome_name``.
        missing: What to do with a contig the table (or the round) does not
            mention.  ``"keep"`` leaves its current genome, which makes a short
            table an incremental edit; ``"unbinned"`` moves it to
            ``__unbinned__``, which makes the table authoritative — the right
            choice when it is the output of a fresh binning run.  Defaults to
            ``"keep"`` with a table and ``"unbinned"`` with a *round*, whose
            clusters are a whole clustering.  Neither drops a contig: removing
            contigs (and their pixels) is what
            :func:`metacooler.io.extract.extract` is for.
        layout: How to lay the output's contigs out.  ``"auto"`` (default)
            re-groups a file whose ``contig-ordering`` is genome-grouped and
            leaves any other file's order alone; ``"keep"`` never re-orders;
            ``"genome-then-alpha"``/``"genome-then-length"`` force a re-grouping
            with that strategy.  Re-ordering costs a full pixel rewrite and is
            skipped automatically when the strategy reproduces the order the
            file already has.
        inplace: Modify *uri* itself instead of writing a new file: under the
            map's lock, taken before the map is read, through a staged copy
            that replaces it once it validates (see
            :mod:`metacooler.io.staging`).  A re-ordering writes the new map
            beside the old one; it is refused for an entry of a collection, and
            for a map holding what a re-ordering does not carry (extra groups,
            root attributes, pixel columns or attributes of the tables), which
            it names.
        metadata: Extra keys to merge into the output's ``metadata`` attribute.
            A ``commands`` list is appended to the carried provenance rather
            than replacing it.
        qc: Keep the contact-quality block when the source carries one, for
            the new genomes: the per-contig intra-contig counts are carried
            (so a ``create pairs`` split measured on read positions survives)
            and the inter-contig categories are re-measured from the pixels.
            A source without per-contig counts (written by metacooler 0.2.0 or
            earlier) has its whole block recomputed from the pixels.  With
            ``False`` the block is dropped and not replaced.
        chunksize: Pixels read per chunk: remapped on the re-ordering path, and
            classified when the QC block is stored.
        force: Replace *output* if it exists.  The existing file is only
            replaced once the new one has been written and validated, so a
            failed run leaves it untouched.
        keep_partial: On a failure while the output is being written, leave
            ``<output>.partial`` behind for inspection, as the default does
            (logged at ERROR).  ``False`` removes it instead, whatever stopped
            the run (``KeyboardInterrupt`` included), and logs that at INFO.
            The output path itself is never written by a failed run.  With
            *inplace*, a failure always removes the staged copy.
        record: Record the new genomes as a curation round of the map's
            ``/clusters`` (see docs/format.md#clusters): one cluster per
            genome, named after it, with its contigs (``__unbinned__`` is
            none), marked ``curation``, which a tool's next run of
            :func:`~metacooler.write_clusters` keeps.  ``True`` (default)
            names it ``curation_<k>``, the next number, and records it when
            some contig moved and no round of the map holds the new genomes
            already (``reassign --round``, or a revert, makes them a round's);
            a name records it under that name whatever, replacing a curation
            round of that name; ``False`` records none.  The round's
            parameters are the table or round the assignment came from, and
            *missing*.

    Raises:
        ValueError: If the output arguments are inconsistent, if *output* is
            one of the inputs or names a group inside a file, if *inplace* is
            asked to re-order an entry of a collection or a map holding what a
            re-ordering does not carry, if re-ordering is asked of a map whose
            storage mode is not ``symmetric-upper``, if the table names no
            contig of this file, if neither or both of a table and a *round*
            are given, or if the map has no such round, the round holds no
            contig, or a contig is in two of its clusters, or *record* names a
            round of the map that is not a curation round, or is no round name.
        FileExistsError: If *output* exists and *force* is not set.
        MapLockedError: With *inplace*, if another process or thread holds the
            map's lock.
        MapChangedError: With *inplace*, if the map changed while it was read.
        PermissionError: With *inplace*, if the map is read-only.
    """
    from metacooler.api import MetaCooler

    if (contig_genome_map is None) == (round is None):
        raise ValueError(
            "Pass the new assignment as a table (contig_genome_map) or as a "
            "clustering round of the map (round=...), and not both."
        )
    if round is not None and contig_table_format != CONTIGS_FORMAT_DEFAULT:
        raise ValueError(
            "contig_table_format says how to read a reassignment table; "
            "round=... takes the assignment from the map itself."
        )
    if inplace and output is not None:
        raise ValueError(
            "inplace rewrites the input file, so no output path is expected; "
            "pass one or the other."
        )
    if not inplace and output is None:
        raise ValueError(
            "An output path is required. Pass output=... to write a new file, "
            "or inplace=True to rewrite the input."
        )
    inputs = [
        uri,
        genomes_table,
        None if isinstance(contig_genome_map, dict) else contig_genome_map,
    ]
    if output is not None:
        output = map_output(output)
        # Before anything is read: an output (or the partial file it is staged
        # as) that is one of the inputs is refused even under force, and an
        # existing output is left in place for _staged_output to replace once
        # the new file has validated.
        check_output_path(output, force, inputs=inputs, defer_removal=True)
        _refuse_staging_an_input(output, inputs)

    mc = MetaCooler(uri)
    recorded_as = _curation_name(mc, record)
    old_contigs = mc.contigs
    old_genomes = mc.genomes
    contig_names = old_contigs["name"].astype(str).tolist()
    genome_names = old_genomes["name"].astype(str).to_numpy()
    before = dict(
        zip(
            contig_names,
            genome_names[old_contigs["genome_id"].to_numpy(np.int64)],
            strict=True,
        )
    )

    round_genomes: pd.DataFrame | None = None
    if round is not None:
        table, round_genomes = _round_assignment(mc, round)
    else:
        assert contig_genome_map is not None  # one of the two, checked above
        source_table: str | Path | dict[str, str] = (
            {str(k): str(v) for k, v in contig_genome_map.items()}
            if isinstance(contig_genome_map, dict)
            else contig_genome_map
        )
        table, _ = _parse_contig_map(source_table, contig_table_format)
    if missing is None:
        missing = "keep" if round is None else "unbinned"
    assignment, report = _apply_reassignment(before, table, missing)
    _log_report(report, len(contig_names))
    kept: list[str] = []
    if round is not None and missing == "keep":
        kept = sorted(set(assignment.values()) - set(table.values()) - {UNBINNED})
        if kept:
            logger.warning(
                "With missing='keep', %d genome(s) of the source keep the "
                "contigs that round %r does not hold, next to its clusters, and "
                "their metadata: %s. Pass missing='unbinned' to take the round "
                "alone.",
                len(kept),
                round,
                _names(kept),
            )

    contig_lengths = {
        name: int(length)
        for name, length in zip(
            contig_names, old_contigs["length"].to_numpy(np.int64), strict=True
        )
    }
    source_ordering = mc.info.get("ordering")
    strategy = _resolve_layout(layout, source_ordering)
    if strategy == "keep":
        contig_order = contig_names
    else:
        contig_order = _build_contig_order(
            contig_lengths, assignment, ordering=cast("ContigOrderStrategy", strategy)
        )
    reorder = contig_order != contig_names
    # The label follows the *strategy*, not the amount of movement: a requested
    # layout that happens to reproduce the existing order still describes the
    # rows correctly, and writing the source's old label there would understate
    # what the file now guarantees.  Only "keep" has to interrogate the rows.
    ordering = (
        _kept_ordering(
            source_ordering, contig_order, contig_lengths, before, assignment
        )
        if strategy == "keep"
        else strategy
    )

    storage_mode = mc.info.get("storage-mode", "symmetric-upper")
    if reorder and storage_mode != "symmetric-upper":
        # Remapping folds every pixel into the upper triangle, which is only
        # right for a symmetric matrix -- and square storage is chosen precisely
        # when one is not guaranteed, so a pixel and its mirror would be summed.
        # Relabelling never touches a pixel, so it stays available.
        raise ValueError(
            f"{uri} uses storage-mode {storage_mode!r}, and laying its contigs "
            f"out as {strategy!r} would fold every pixel into the upper "
            "triangle, summing each contact with its mirror. Pass layout='keep' "
            "to relabel without moving any pixel."
        )
    if reorder and inplace and mc._group_path.strip("/"):
        raise ValueError(
            f"An in-place reassignment cannot re-group an entry of a collection: "
            f"laying the contigs out as {strategy!r} rewrites the whole map, "
            "which is written as a file of its own. Write a new file (-o, or "
            "output=...), or relabel the entry in place without re-ordering "
            "(--layout keep, or layout='keep'): the genomes' bins then stop "
            "being contiguous."
        )
    if reorder:
        dropped = _not_carried_by_regroup(mc)
        if dropped and inplace:
            raise ValueError(
                f"An in-place reassignment of {uri} would re-group its contigs, "
                f"which rewrites the map from its tables and drops what it "
                f"holds besides: {'; '.join(dropped)}. Write a new file (-o, or "
                "output=...), or relabel in place without re-ordering "
                "(--layout keep, or layout='keep'), which keeps everything."
            )
        if dropped:
            logger.warning(
                "Re-grouping the contigs of %s writes %s from its tables, "
                "without what it holds besides: %s.",
                uri,
                output,
                "; ".join(dropped),
            )

    moved = bool(report.moved)
    restated = {before[c] for c in report.moved} | {assignment[c] for c in report.moved}
    # The source's labels, which the genomes it carries the metadata of keep
    # (a genomes table gives the genomes their metadata instead).
    labels = mc.labels if genomes_table is None else []
    if genomes_table is not None:
        genome_metadata = _load_extra_genomes_table(genomes_table, genomes_table_format)
    elif round_genomes is not None:
        # The round's clusters bring their columns; the genomes a round leaves
        # in place (missing='keep') keep theirs, as any reassignment carries them.
        carried = (
            _carry_genome_metadata(old_genomes, set(kept), restated, labels)
            if kept
            else None
        )
        genome_metadata = (
            round_genomes
            if carried is None
            else pd.concat([round_genomes, carried], ignore_index=True)
        )
    else:
        genome_metadata = _carry_genome_metadata(
            old_genomes, set(assignment.values()), restated, labels
        )
    genomes = _build_genomes_table(
        contig_order=contig_order,
        contig_lengths=contig_lengths,
        contig_genome_map=assignment,
        extra_genomes_df=genome_metadata,
        # A round's clusters are its genomes, by construction: what the
        # divergence report would say of them, _round_assignment said already.
        report_divergence=genomes_table is not None or round is None,
    )
    contigs = _build_contigs_table(
        contig_order=contig_order,
        contig_lengths=contig_lengths,
        contig_genome_map=assignment,
        genomes=genomes,
        contig_df=_carry_contig_metadata(old_contigs, assignment),
    )
    genomes = strip_qc_columns(genomes)
    contigs = strip_contig_qc_columns(contigs)
    if not reorder:
        # The re-ordering path gets n_bins from _compute_all_offsets, which needs
        # the bins table; here the bins have not moved, so the per-contig counts
        # already on disk answer the same question without reading them.
        _insert_n_bins(mc, genomes, contigs)

    source_metadata = mc.metadata
    output_metadata, had_qc = _build_metadata(
        source_metadata,
        metadata,
        source_uri=recorded_uri(uri),
        table=(
            str(contig_genome_map) if isinstance(contig_genome_map, str | Path) else ""
        ),
        layout=strategy,
        n_moved=len(report.moved),
        round_name=round,
    )
    block = source_metadata.get(QC_METADATA_KEY)
    carried = _carried_contig_qc(block, old_contigs) if had_qc and qc else None
    if not report.moved:
        _log_nothing_moved(
            genomes_from=(
                "the genomes table"
                if genomes_table is not None
                else f"the clusters of round {round!r}"
                if round is not None
                else None
            ),
            reorder=reorder,
            strategy=strategy,
            source_ordering=source_ordering,
            ordering=ordering,
            qc_block=(
                None
                if not had_qc or carried is not None
                else "recomputed"
                if qc
                else "dropped"
            ),
            metadata_keys=[k for k in (metadata or {}) if k != "commands"],
        )
    if had_qc and qc:
        # Measured before anything is written, and written with the rest of
        # the map: a run stopped meanwhile leaves the source's block intact.
        new_qc = _measure_qc(mc, genomes, contigs, block, carried, chunksize)
        output_metadata[QC_METADATA_KEY] = new_qc.summary
        genomes = _with_columns(genomes, new_qc.per_genome, QC_GENOME_COLUMNS)
        contigs = _with_columns(contigs, new_qc.per_contig, QC_CONTIG_COLUMNS)

    # What the curation round records of how it was made.
    curation_parameters: dict[str, object] = {
        "table": (
            str(contig_genome_map) if isinstance(contig_genome_map, str | Path) else ""
        ),
        "round": round,
        "missing": missing,
    }
    # What the reassignment changes, for what still holds of the dendrograms
    # and the link sets.
    change = (
        _reassignment(mc, old_contigs, genomes, contigs, chunksize) if moved else None
    )
    if inplace:
        # A staged file replaces the map once it validates (see
        # metacooler.io.staging): a copy of it, relabelled, or a new map with
        # the contigs re-grouped.
        # A relabelling changes the assignment, and the /contigs columns that
        # count by it; a re-grouping, anything.
        touches = (
            None
            if reorder
            else [
                "genome_id",
                *(f"contigs/{c}" for c in QC_CONTIG_COLUMNS),
                *([] if recorded_as is None else [f"clusters/{recorded_as}"]),
            ]
        )
        with staged_inplace(
            mc.uri, copy=not reorder, planned=mc, touches=touches
        ) as staged:
            if reorder:
                logger.info(
                    "Re-ordering %d contigs of %s into %r layout, in place: the "
                    "bins move with them, so the %s pixels are remapped and "
                    "re-sorted.",
                    len(contig_order),
                    mc.uri,
                    strategy,
                    f"{int(mc.info['nnz']):,}",
                )
                _rewrite_regrouped(
                    mc,
                    staged,
                    genomes,
                    contigs,
                    contig_order,
                    ordering,
                    output_metadata,
                    chunksize,
                    assignment_changed=moved,
                    labels=labels,
                    change=change,
                )
            else:
                _relabel_in_place(
                    staged,
                    mc,
                    genomes,
                    contigs,
                    ordering,
                    output_metadata,
                    assignment_changed=moved,
                    labels=labels,
                    change=change,
                )
            recorded = _record_curation(
                staged,
                "/" if reorder else mc._group_path,
                recorded_as,
                explicit=isinstance(record, str),
                moved=moved,
                parameters=curation_parameters,
            )
        target_uri = mc.uri
    else:
        assert output is not None  # guaranteed by the argument check above
        target = Path(output)
        with _staged_output(target, keep_partial=keep_partial, inputs=inputs) as staged:
            if reorder:
                logger.info(
                    "Re-ordering %d contigs into %r layout: the bins move with "
                    "them, so the %s pixels are remapped and re-sorted.",
                    len(contig_order),
                    strategy,
                    f"{int(mc.info['nnz']):,}",
                )
                _rewrite_regrouped(
                    mc,
                    staged,
                    genomes,
                    contigs,
                    contig_order,
                    ordering,
                    output_metadata,
                    chunksize,
                    assignment_changed=moved,
                    labels=labels,
                    change=change,
                )
            else:
                # The new metadata goes into the copy as it is made: written
                # after the tables, it would leave the copied one behind.
                _materialise_copy(mc, staged, output_metadata)
                _write_relabelled(
                    staged,
                    "/",
                    genomes,
                    contigs,
                    _genome_offset(contigs, len(genomes)),
                    ordering,
                    None,
                    assignment_changed=moved,
                    labels=labels,
                    change=change,
                )
            recorded = _record_curation(
                staged,
                "/",
                recorded_as,
                explicit=isinstance(record, str),
                moved=moved,
                parameters=curation_parameters,
            )
            validate(staged)
        target_uri = str(target)

    if had_qc and not qc:
        logger.warning(
            "The source's QC block describes the old genome assignment and "
            "was dropped; run 'metacooler qc --store %s' to measure the new "
            "one.",
            target_uri,
        )

    logger.info(
        "Reassigned %d contig(s) across %d genome(s) → %s",
        len(report.moved),
        len(genomes),
        target_uri,
    )
    if recorded is not None:
        logger.info(
            "Recorded the genomes as the curation round %r of %s: "
            "'metacooler reassign --round %s' brings them back.",
            recorded,
            target_uri,
            recorded,
        )


def _curation_name(mc: MetaCooler, record: bool | str) -> str | None:
    """The name of the curation round a reassignment of *mc* records, as
    *record* says (see :func:`reassign`); ``None`` for none.

    Raises:
        ValueError: If *record* is no round name, or names a round of the map
            that is not a curation round.
    """
    if record is False:
        return None
    if record is True:
        return next_curation_name(mc.cluster_rounds)
    if not isinstance(record, str):
        raise ValueError(
            f"record is True, False or the name of a round: got {record!r}."
        )
    _rounds([record])
    held = {entry["name"]: entry for entry in mc.cluster_rounds}
    if record in held and not is_curation(held[record]):
        raise ValueError(
            f"{record!r} is a clustering round of {mc.uri} that is not a "
            "curation round: name the round of this reassignment otherwise."
        )
    return record


def _record_curation(
    path: Path,
    group_path: str,
    name: str | None,
    *,
    explicit: bool,
    moved: bool,
    parameters: dict[str, object],
) -> str | None:
    """Record the genomes of the map written at *path* as the curation round
    *name* (see :func:`reassign`'s *record*): whatever, when its name was
    *explicit*; otherwise when some contig *moved* and no round of the map is
    the genomes already. Not when no genome but ``__unbinned__`` holds a
    contig.

    Returns:
        The name recorded; ``None`` for none.
    """
    from metacooler._version import __version__

    if name is None:
        return None
    with h5py.File(path, "r+") as f:
        key = group_path.strip("/")
        grp = f[key] if key else f
        genome_ids = np.asarray(grp["contigs"]["genome_id"][()]).astype(np.int64)
        unbinned = unbinned_genome_id(_stored_names(grp["genomes"]["name"]))
        if unbinned is not None and np.all(genome_ids == unbinned):
            logger.info("No curation round recorded: every contig is in %s.", UNBINNED)
            return None
        if not explicit:
            if not moved:
                return None
            same = genome_round(grp)
            if same is not None:
                logger.info(
                    "No curation round recorded: the genomes are those of round %r.",
                    same,
                )
                return None
        record_genomes(
            grp,
            {
                "name": name,
                "tool": "metacooler reassign",
                "version": __version__,
                CURATION_KEY: True,
                "parameters": parameters,
            },
        )
    return name


def _insert_n_bins(
    mc: MetaCooler, genomes: pd.DataFrame, contigs: pd.DataFrame
) -> None:
    """Insert the per-genome bin count into *genomes*, without reading ``/bins``.

    The re-ordering path gets this column from
    :func:`metacooler.io.create._compute_all_offsets`, which counts the bins of
    the table it is about to write.  A relabelling writes no bins at all, and
    ``indexes/chrom_offset`` already holds the same counts per contig, so this
    is O(n_contigs) instead of O(n_bins).

    Args:
        mc: The open source file.
        genomes: Genomes table built by
            :func:`metacooler.io.create._build_genomes_table`; modified in
            place, with ``n_bins`` inserted after ``n_contigs``.
        contigs: Contigs table in the file's own row order — the precondition
            that lets ``chrom_offset`` be read positionally.
    """
    with mc.open() as grp:
        chrom_offset = np.asarray(grp["indexes"]["chrom_offset"][:], dtype=np.int64)
    bins_per_contig = np.diff(chrom_offset)
    counts = np.bincount(
        contigs["genome_id"].to_numpy(np.int64),
        weights=bins_per_contig.astype(np.float64),
        minlength=len(genomes),
    ).astype(np.int64)
    genomes.insert(3, "n_bins", counts)


def _genome_offset(contigs: pd.DataFrame, n_genomes: int) -> np.ndarray:
    """Return the CSR offsets of contigs per genome, length ``n_genomes + 1``."""
    counts = np.bincount(contigs["genome_id"].to_numpy(np.int64), minlength=n_genomes)
    offset = np.zeros(n_genomes + 1, dtype=np.int64)
    offset[1:] = np.cumsum(counts)
    return offset


def _relabel_in_place(
    staged: Path,
    mc: MetaCooler,
    genomes: pd.DataFrame,
    contigs: pd.DataFrame,
    ordering: str,
    metadata: dict,
    *,
    assignment_changed: bool = True,
    labels: Sequence[str] = (),
    change: Reassignment | None = None,
) -> None:
    """Apply a relabelling to a staged copy of the source file.

    The staged copy replaces the file once it validates (see
    :func:`metacooler.io.staging.staged_inplace`).

    Args:
        staged: The staged copy of the source file.
        mc: The open source file.
        genomes: The rebuilt ``/genomes`` table.
        contigs: The rebuilt ``/contigs`` table, in the file's row order.
        ordering: Value for the ``contig-ordering`` attribute.
        metadata: Value for the ``metadata`` attribute.
        assignment_changed: Some contig changed genome (see
            :func:`_write_relabelled`).
        labels: The labels of the source's ``/genomes`` (see
            :func:`_write_relabelled`).
        change: What the reassignment changed (see :func:`_write_relabelled`).
    """
    logger.info("Rewriting the genome assignment of %s in place", mc.uri)
    _write_relabelled(
        staged,
        mc._group_path,
        genomes,
        contigs,
        _genome_offset(contigs, len(genomes)),
        ordering,
        metadata,
        assignment_changed=assignment_changed,
        labels=labels,
        change=change,
    )


def _unbinned_row(genomes: pd.DataFrame) -> int:
    """The row of ``__unbinned__`` in a genomes table; ``-1`` without it."""
    rows = np.flatnonzero(genomes["name"].astype(str).to_numpy() == UNBINNED)
    return int(rows[0]) if len(rows) else -1


def _made_genomes(
    change: Reassignment, genomes: pd.DataFrame, contigs: pd.DataFrame
) -> list[str]:
    """The genomes of the new map (*genomes*, *contigs*) that hold contigs and
    that no source genome is with its contigs -- made, or changed, by the
    reassignment -- but ``__unbinned__``, by name: those a dendrogram of all
    the genomes would have to place."""
    names = genomes["name"].astype(str).to_numpy()
    ids = contigs["genome_id"].to_numpy(np.int64)
    filled = np.bincount(ids[ids >= 0], minlength=len(names)) > 0
    return [
        str(names[row])
        for row in change.new_genomes
        if filled[row] and names[row] != UNBINNED
    ]


def _reassignment(
    mc: MetaCooler,
    old_contigs: pd.DataFrame,
    genomes: pd.DataFrame,
    contigs: pd.DataFrame,
    chunksize: int,
) -> Reassignment:
    """What a reassignment of *mc* to *genomes* and *contigs* changes, for
    the dendrograms and the link sets that still hold: the genomes that keep
    their contigs, and, when a link set found from the contacts needs them,
    the contigs in contact with one the reassignment touches -- one pass over
    the pixels (see :class:`metacooler.io.links.Reassignment`)."""
    names = old_contigs["name"].astype(str)
    old_genome = old_contigs["genome_id"].to_numpy(np.int64)
    new_genome = (
        contigs["genome_id"]
        .set_axis(contigs["name"].astype(str))
        .reindex(names)
        .to_numpy(np.int64)
    )
    change = Reassignment(
        genome_map=held_genomes(
            old_genome,
            new_genome,
            len(mc.genomes),
            len(genomes),
            unbinned=(_unbinned_row(mc.genomes), _unbinned_row(genomes)),
        ),
        n_genomes=len(genomes),
        old_genome=old_genome,
    )
    changed = change.changed
    if not changed.any():
        # Genomes renamed, or renumbered: no contig is touched.
        return replace(change, near=changed)
    with mc.open() as grp:
        sets = contact_sets(grp)
        if not sets:
            return change
        touched = touched_contigs(grp, sets, changed)
        logger.info(
            "Reading the contacts of the %d contig(s) whose genomes change, to "
            "keep the links of %s that still hold.",
            int(touched.sum()),
            ", ".join(repr(name) for name in sets),
        )
        near = contigs_in_contact(grp, touched, chunksize)
    return replace(change, near=near)
