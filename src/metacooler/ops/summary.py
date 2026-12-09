"""metacooler summary: what a map holds, a line for each part of it.

:func:`summarize` reads a map's parts -- its assembly, bins and contacts, its
genomes and the round they are, and each optional group: clustering rounds,
link sets, dendrograms, scaffolds, marker genes, lineages, the sequences of
the contigs, aggregates, normalization weights and the contact-quality block
-- into a
JSON-serialisable dict, and :func:`summary_lines` words it, a line each,
what a part holds or the command that adds it.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from metacooler.api import MetaCooler

#: The quality of a genome by its markers, as the MIMAG standard's tiers:
#: its completeness at least, and the excess of its redundancy over 1 (a
#: marker in one copy each) at most.
QUALITY_TIERS = {"high": (0.9, 0.05), "medium": (0.5, 0.1)}


def summarize(mc: MetaCooler) -> dict[str, object]:
    """What a map holds, by part (see the module's docstring).

    Args:
        mc: The map.

    Returns:
        A JSON-serialisable dict: ``assembly``, ``bins``, ``contacts`` and
        ``genomes`` always; ``clusters``, ``links``, ``dendrograms``,
        ``scaffolds``, ``markers``, ``taxonomy``, ``sequences``,
        ``aggregates``, ``weights`` and ``qc`` empty (``None`` or empty) for a
        part the map does not hold; ``not_shown``, the groups that no longer
        match the map.
    """
    from metacooler.io.weights import weight_columns
    from metacooler.qc import QC_METADATA_KEY, UNBINNED_GENOME
    from metacooler.schema import is_curation
    from metacooler.stats import length_stats

    info = mc.info
    contigs = mc.contigs
    lengths = contigs["length"].to_numpy(np.int64)
    n50 = int(
        length_stats(
            np.zeros(len(lengths), np.int64), np.arange(len(lengths)), 1, lengths
        )["n50"].iloc[0]
    )
    genomes = mc.genomes
    names = genomes["name"].astype(str).to_numpy()
    binned = names != UNBINNED_GENOME
    out: dict[str, object] = {
        "assembly": {"length": int(lengths.sum()), "contigs": len(lengths), "n50": n50},
        "bins": {
            "bins": int(info.get("nbins", 0)),
            "binsize": None if mc.binsize is None else int(mc.binsize),
        },
        "contacts": {
            "pixels": int(info.get("nnz", 0)),
            "contacts": _number(info.get("sum", 0)),
        },
        "genomes": {
            "genomes": int(binned.sum()),
            "length": int(genomes["length"].to_numpy(np.int64)[binned].sum()),
            "unbinned_contigs": int(
                genomes["n_contigs"].to_numpy(np.int64)[~binned].sum()
            ),
            "unbinned_length": int(genomes["length"].to_numpy(np.int64)[~binned].sum()),
            "round": mc.genome_round,
            "stale": list(mc.stale_genomes),
        },
    }
    rounds = mc.cluster_rounds
    out["clusters"] = {
        "rounds": [str(entry["name"]) for entry in rounds],
        "curation": [str(entry["name"]) for entry in rounds if is_curation(entry)],
    }
    out["links"] = {
        name: {
            "ends": list(entry["ends"]),
            "links": int(entry["n_links"]),
            "unresolved": len(entry["unresolved"]),
            "tool": entry["parameters"].get("tool"),
        }
        for name, entry in mc.link_sets.items()
    }
    dendrograms = mc.dendrograms
    out["dendrograms"] = (
        {
            "genomes": any(tree.genome is None for tree in dendrograms),
            "contigs": sum(tree.genome is not None for tree in dendrograms),
        }
        if dendrograms
        else None
    )
    scaffolds = mc.scaffolds
    out["scaffolds"] = (
        None
        if scaffolds is None
        else {
            "scaffolds": len(scaffolds.sequences),
            "genomes": int(scaffolds.sequences["genome"].nunique()),
        }
    )
    markers = mc.markers
    if markers is None:
        out["markers"] = None
    else:
        stats = mc.genome_stats()[binned]
        complete = stats["completeness"].to_numpy(np.float64)
        excess = stats["redundancy"].to_numpy(np.float64) - 1
        counts = {}
        for tier, (least, most) in QUALITY_TIERS.items():
            counts[tier] = int(np.sum((complete >= least) & (excess <= most)))
        counts["medium"] -= counts["high"]
        out["markers"] = {
            "sets": list(dict.fromkeys(markers.sets["set"].astype(str))),
            **counts,
        }
    taxonomy = mc.taxonomy
    out["taxonomy"] = (
        None
        if taxonomy is None
        else {
            "classified": int(taxonomy["genome"].isin(names[binned]).sum()),
            "tools": sorted({str(tool) for tool in taxonomy["tool"] if str(tool)}),
        }
    )
    sequences = mc.sequences
    out["sequences"] = (
        None
        if sequences is None
        else {"bases": sequences.has_bases, "contigs": len(sequences)}
    )
    out["aggregates"] = mc.aggregates
    with mc.open() as grp:
        out["weights"] = list(weight_columns(grp["bins"]))
    block = mc.metadata.get(QC_METADATA_KEY)
    out["qc"] = (
        {
            key: block.get(key)
            for key in (
                "intra_contig_short_fraction",
                "intra_contig_long_fraction",
                "inter_contig_intra_genome_fraction",
                "inter_genome_fraction",
                "source",
            )
        }
        if isinstance(block, dict)
        else None
    )
    out["not_shown"] = mc.unmatched_groups
    return out


def _number(value: float) -> int | float:
    """A count, as an int when it is whole."""
    number = float(value)
    return int(number) if number.is_integer() else number


def bp(length: float) -> str:
    """A length, in the unit that reads best: ``182.4 Mb``, ``12.3 kb``."""
    for unit, size in (("Gb", 1e9), ("Mb", 1e6), ("kb", 1e3)):
        if length >= size:
            return f"{length / size:.1f} {unit}"
    return f"{int(length)} bp"


def count(value: float) -> str:
    """A count, in the unit that reads best: ``512.3 M``, ``34,210``."""
    for unit, size in (("G", 1e9), ("M", 1e6)):
        if value >= size:
            return f"{value / size:.1f} {unit}"
    return f"{int(value):,}"


def _percent(value: float | None) -> str:
    return "?" if value is None else f"{100 * value:.1f}%"


#: The marks of a line: the map holds the part, it does not, or no longer
#: shows it.
HELD, ABSENT, NOT_SHOWN = "✔", "✗", "!"


def summary_lines(summary: dict) -> list[tuple[str, str, str]]:
    """The lines of a summary (see :func:`summarize`): for each part, its
    name, a mark -- :data:`HELD`, :data:`ABSENT`, or nothing for the parts
    every map holds, :data:`NOT_SHOWN` for a group that no longer matches the
    map --, and what it holds, or the command that adds it."""
    assembly, bins, contacts, genomes = (
        summary[key] for key in ("assembly", "bins", "contacts", "genomes")
    )
    lines: list[tuple[str, str, str]] = [
        (
            "Assembly",
            "",
            f"{bp(assembly['length'])} in {assembly['contigs']:,} contigs, "
            f"N50 {bp(assembly['n50'])}",
        ),
        (
            "Contacts",
            "",
            f"{count(contacts['contacts'])} in {count(contacts['pixels'])} pixels, "
            f"{bins['bins']:,} bins"
            + (f" of {bp(bins['binsize'])}" if bins["binsize"] else ""),
        ),
    ]
    share = genomes["length"] / assembly["length"] if assembly["length"] else 0
    text = (
        f"{genomes['genomes']:,} genomes, {bp(genomes['length'])} ({100 * share:.1f}%)"
    )
    if genomes["unbinned_contigs"]:
        text += (
            f"; unbinned: {genomes['unbinned_contigs']:,} contigs, "
            f"{bp(genomes['unbinned_length'])}"
        )
    if genomes["round"]:
        text += f"; the clusters of round {genomes['round']}"
    if genomes["stale"]:
        text += f"; {len(genomes['stale'])} written for other contigs"
    lines.append(("Genomes", "", text))
    clusters = summary["clusters"]
    curation = set(clusters["curation"])
    lines.append(
        (
            "Clusters",
            _mark(bool(clusters["rounds"])),
            (
                f"{len(clusters['rounds'])} round(s): "
                + ", ".join(
                    f"{name}*" if name in curation else name
                    for name in clusters["rounds"]
                )
                + (" (* curation)" if curation else "")
            )
            if clusters["rounds"]
            else "metacooler clusters add, or a binner (metator pipeline)",
        )
    )
    links = summary["links"]
    lines.append(
        (
            "Links",
            _mark(bool(links)),
            "; ".join(
                f"{name} ({entry['links']:,} links, {' → '.join(entry['ends'])}"
                + (f", {entry['unresolved']} unresolved" if entry["unresolved"] else "")
                + ")"
                for name, entry in links.items()
            )
            or "metacooler links add, or a tool (metator host)",
        )
    )
    dendrograms = summary["dendrograms"]
    lines.append(
        (
            "Dendrograms",
            _mark(dendrograms is not None),
            "metacooler dendrogram"
            if dendrograms is None
            else ", ".join(
                part
                for part in (
                    "of the genomes" if dendrograms["genomes"] else "",
                    f"of the contigs of {dendrograms['contigs']} genome(s)"
                    if dendrograms["contigs"]
                    else "",
                )
                if part
            ),
        )
    )
    scaffolds = summary["scaffolds"]
    lines.append(
        (
            "Scaffolds",
            _mark(scaffolds is not None),
            "metacooler scaffolds add, or a tool (metator scaffolds)"
            if scaffolds is None
            else f"{scaffolds['scaffolds']:,} scaffolds of {scaffolds['genomes']:,} genome(s)",
        )
    )
    markers = summary["markers"]
    lines.append(
        (
            "Markers",
            _mark(markers is not None),
            "metacooler markers add, or a tool (metator markers)"
            if markers is None
            else f"{markers['high']:,} genome(s) ≥90% complete ≤5% redundant, "
            f"{markers['medium']:,} more ≥50% ≤10% ({', '.join(markers['sets'])})",
        )
    )
    taxonomy = summary["taxonomy"]
    lines.append(
        (
            "Taxonomy",
            _mark(taxonomy is not None),
            "metacooler taxonomy add"
            if taxonomy is None
            else f"{taxonomy['classified']:,} of {genomes['genomes']:,} genomes"
            + (f" ({', '.join(taxonomy['tools'])})" if taxonomy["tools"] else ""),
        )
    )
    sequences = summary["sequences"]
    lines.append(
        (
            "Sequences",
            _mark(sequences is not None),
            "metacooler sequences add, or create --fasta"
            if sequences is None
            else f"the bases of its {sequences['contigs']:,} contigs"
            if sequences["bases"]
            else f"the md5s of its {sequences['contigs']:,} contigs, not their bases",
        )
    )
    aggregates = summary["aggregates"]
    lines.append(
        (
            "Aggregates",
            _mark(bool(aggregates)),
            ", ".join(
                f"{column} ({', '.join(kinds)})" for column, kinds in aggregates.items()
            )
            or "metacooler annotate --aggregate",
        )
    )
    weights = summary["weights"]
    lines.append(
        ("Weights", _mark(bool(weights)), ", ".join(weights) or "metacooler normalize")
    )
    qc = summary["qc"]
    lines.append(
        (
            "QC",
            _mark(qc is not None),
            "metacooler qc --store"
            if qc is None
            else f"{_percent(_sum(qc, 'intra_contig_short_fraction', 'intra_contig_long_fraction'))} "
            f"within contigs, {_percent(qc['inter_contig_intra_genome_fraction'])} "
            f"between the contigs of a genome, {_percent(qc['inter_genome_fraction'])} "
            "between genomes",
        )
    )
    for path, ends in summary["not_shown"].items():
        lines.append(
            (
                "Not shown",
                NOT_SHOWN,
                f"/{path}: {', '.join(ends)} changed since it was written",
            )
        )
    return lines


def _mark(held: bool) -> str:
    return HELD if held else ABSENT


def _sum(block: dict, *keys: str) -> float | None:
    """The sum of the fractions *keys* of a QC block; ``None`` if one is."""
    values = [block.get(key) for key in keys]
    if any(value is None for value in values):
        return None
    return float(sum(float(value) for value in values if value is not None))
