"""metacooler sequences command: store, check, export or drop the sequences of
a map's contigs."""

from __future__ import annotations

import logging
from pathlib import Path

import rich_click as click

from metacooler.cli._options import (
    check_output,
    filter_option,
    option_given,
    parse_comma_list,
    quiet_option,
    verbose_option,
)
from metacooler.cli.main import MetaCoolURI, cli

logger = logging.getLogger("metacooler")

# Every subcommand reads or writes the sequences of exactly one map.
_ENTRY_URI = MetaCoolURI(require_entry=True)

_ASSEMBLY = click.Path(exists=True, dir_okay=False, path_type=Path)

_TEMP_DIR = click.option(
    "--temp-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help=(
        "Directory for the plain copy of a gzip-compressed or piped assembly "
        "(default: the system temporary directory), created if missing."
    ),
)


@cli.group(
    name="sequences",
    help="Store, check, export or drop the sequences of a map's contigs.",
)
def sequences() -> None:
    """Store, check, export or drop the sequences of a map's contigs
    (``/sequences``, see docs/format.md#sequences)."""


@sequences.command(name="add", help="Store the sequences of the contigs.")
@click.argument("metacool_path", type=_ENTRY_URI)
@click.option(
    "--fasta",
    type=_ASSEMBLY,
    required=True,
    help=(
        "The assembly the map was made from (FASTA, plain or gzip-compressed, "
        "or a pipe)."
    ),
)
@click.option(
    "--md5-only",
    is_flag=True,
    help="Store only the md5s of the contigs, not their sequences.",
)
@_TEMP_DIR
@verbose_option
@quiet_option
def sequences_add(
    metacool_path: str,
    fasta: Path,
    md5_only: bool,
    temp_dir: Path | None,
    verbose: bool,
    quiet: bool,
) -> None:
    """Store the sequences of the map's contigs from the assembly, in place.

    \b
    They replace the map's sequences, if any. The map is written anew beside
    it, its sequences left out, which replaces it once it validates, under its
    lock: no byte of the sequences replaced is left in it.
    """
    from metacooler.cli._provenance import reconstruct_command
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.sequences import write_sequences

    setup_logging(verbose, command_name="metacooler sequences add", quiet=quiet)
    write_sequences(
        metacool_path,
        fasta,
        bases=not md5_only,
        temp_dir=temp_dir,
        commands=[reconstruct_command()],
    )


@sequences.command(name="drop", help="Remove the sequences of a map.")
@click.argument("metacool_path", type=_ENTRY_URI)
@verbose_option
@quiet_option
def sequences_drop(metacool_path: str, verbose: bool, quiet: bool) -> None:
    """Remove the sequences of a map's contigs, in place: those that no longer
    match it too, or that keep it from validating. The map is written anew
    without them: no byte of them is left in it."""
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.sequences import drop_sequences

    setup_logging(verbose, command_name="metacooler sequences drop", quiet=quiet)
    if drop_sequences(metacool_path):
        logger.info("Dropped the sequences of %s", metacool_path)
    else:
        logger.warning("%s holds no sequences: nothing to drop.", metacool_path)


@sequences.command(
    name="check",
    help="Check the sequences a map stores, or an assembly against them.",
)
@click.argument("metacool_path", type=_ENTRY_URI)
@click.option(
    "--fasta",
    type=_ASSEMBLY,
    default=None,
    help="Check this assembly against the map instead.",
)
@_TEMP_DIR
@verbose_option
@quiet_option
def sequences_check(
    metacool_path: str,
    fasta: Path | None,
    temp_dir: Path | None,
    verbose: bool,
    quiet: bool,
) -> None:
    """Check that the bases the map stores have the md5s it records, or, with
    --fasta, that an assembly holds those bases: exits non-zero if not."""
    from metacooler.api import MetaCooler
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.sequences import check_assembly, sequence_problems
    from metacooler.uri import parse_uri

    setup_logging(verbose, command_name="metacooler sequences check", quiet=quiet)
    mc = MetaCooler(metacool_path)
    stored = mc.sequences
    if stored is None:
        raise click.ClickException(
            f"{metacool_path} holds no sequences of its contigs: store them with "
            "'metacooler sequences add'."
        )
    if fasta is not None:
        wrong = check_assembly(metacool_path, fasta, temp_dir=temp_dir)
        if wrong:
            shown = ", ".join(wrong[:5]) + (", ..." if len(wrong) > 5 else "")
            raise click.ClickException(
                f"{len(wrong)} contig(s) have other bases in {fasta} than those "
                f"of {metacool_path}: {shown}."
            )
        click.secho(
            f"{fasta} holds the bases of the {len(stored):,} contig(s) of "
            f"{metacool_path}.",
            fg="green",
        )
        return
    if not stored.has_bases:
        raise click.ClickException(
            f"{metacool_path} holds the md5s of its contigs alone: give the "
            "assembly to check against them with --fasta."
        )
    path, group = parse_uri(metacool_path)
    problems = sequence_problems(path, group) or []
    if problems:
        raise click.ClickException(" ".join(problems))
    click.secho(
        f"The bases of the {len(stored):,} contig(s) of {metacool_path} have the "
        "md5s it records.",
        fg="green",
    )


@sequences.command(
    name="export",
    help="Write contigs, ranges, loci, scaffolds or genomes as FASTA or 2bit.",
)
@click.argument("metacool_path", type=_ENTRY_URI)
@click.option(
    "-o",
    "--output",
    type=click.Path(path_type=Path),
    default=None,
    help=(
        "The file to write (default: the standard output, as FASTA); with "
        "[cyan]--split[/cyan], the directory to write one "
        "[cyan]<name>.fa[/cyan] per genome or cluster into, created if missing."
    ),
)
@click.option(
    "--contigs",
    type=str,
    multiple=True,
    callback=parse_comma_list,
    help=(
        "Contigs to write, or ranges of contigs, [cyan]name:start-end[/cyan] "
        "(from 0, the end excluded, as BED), in the order given "
        "(comma-separated or repeated). Default: every contig."
    ),
)
@click.option(
    "--scaffolds",
    type=str,
    multiple=True,
    callback=parse_comma_list,
    help=(
        "Scaffolds to write, or ranges of scaffolds, "
        "[cyan]name:start-end[/cyan] (comma-separated or repeated)."
    ),
)
@click.option(
    "--regions",
    type=_ASSEMBLY,
    default=None,
    help=(
        "A BED file of the regions of contigs or scaffolds to write, "
        "reverse-complemented on the - strand: each a record "
        "[cyan]name:start-end[/cyan]."
    ),
)
@click.option(
    "--genomes",
    type=str,
    multiple=True,
    callback=parse_comma_list,
    help=(
        "Genomes whose contigs to write (comma-separated or repeated); with "
        "[cyan]--layout[/cyan], [cyan]--split[/cyan] or [cyan]--unbinned[/cyan], "
        "the genomes to write (default: every genome but __unbinned__)."
    ),
)
@filter_option(tables=("genomes", "contigs", "clusters"))
@click.option(
    "--round",
    "round_name",
    type=str,
    default=None,
    metavar="NAME",
    help=(
        "Write the clusters of this clustering round of the map "
        "([cyan]dump -t clusters[/cyan] lists them) instead of its genomes."
    ),
)
@click.option(
    "--clusters",
    type=str,
    multiple=True,
    callback=parse_comma_list,
    help=(
        "The clusters of [cyan]--round[/cyan] to write (comma-separated or "
        "repeated). Default: every one."
    ),
)
@click.option(
    "--unbinned",
    is_flag=True,
    help=(
        "Also write the contigs in no genome (in no cluster of "
        "[cyan]--round[/cyan]) as [cyan]__unbinned__[/cyan], as they are."
    ),
)
@click.option(
    "--layout",
    type=click.Choice(["contigs", "stitched", "scaffolds"]),
    default="contigs",
    show_default=True,
    help=(
        "How to write each genome or cluster: its contigs; one record of them, "
        "longest first, joined by [cyan]--spacer[/cyan] N "
        "([cyan]stitched[/cyan]); or its scaffolds, then what no scaffold "
        "holds of its contigs ([cyan]scaffolds[/cyan])."
    ),
)
@click.option(
    "--spacer",
    type=click.IntRange(min=0),
    default=100,
    show_default=True,
    help="Number of N between two contigs of a stitched record.",
)
@click.option(
    "--split",
    is_flag=True,
    help="Write each genome or cluster to its own file, in the directory -o.",
)
@click.option(
    "--prefix",
    is_flag=True,
    help=(
        "Name each record after its genome or cluster too: "
        "[cyan]<genome>|<name>[/cyan]."
    ),
)
@click.option(
    "--format",
    "format_",
    type=click.Choice(["fasta", "2bit"]),
    default=None,
    help=(
        "fasta or 2bit. Default: 2bit for a [cyan].2bit[/cyan] output, fasta otherwise."
    ),
)
@click.option(
    "--fasta",
    "assembly",
    type=_ASSEMBLY,
    default=None,
    help=(
        "The assembly the map was made from, to read the bases from (FASTA, "
        "plain or gzip-compressed, or a pipe). Default: the sequences the map "
        "stores."
    ),
)
@_TEMP_DIR
@click.option(
    "-f",
    "--force",
    is_flag=True,
    help="Overwrite the output file(s) if they already exist.",
)
@verbose_option
@quiet_option
def sequences_export(
    metacool_path: str,
    output: Path | None,
    contigs: list[str],
    scaffolds: list[str],
    regions: Path | None,
    genomes: list[str],
    filters: list[str],
    round_name: str | None,
    clusters: list[str],
    unbinned: bool,
    layout: str,
    spacer: int,
    split: bool,
    prefix: bool,
    format_: str | None,
    assembly: Path | None,
    temp_dir: Path | None,
    force: bool,
    verbose: bool,
    quiet: bool,
) -> None:
    """Write sequences of the map, from the sequences it stores or the
    assembly it was made from: by default every contig, in map order.

    \b
    Name the records with --contigs, --scaffolds or --regions (a contig or a
    scaffold, or a range of one), or select contigs with --genomes and
    --filter. Write genomes, or the clusters of a --round, with --layout,
    --split or --unbinned: each as its contigs, stitched into one record, or
    as its scaffolds.
    """
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.export import export_sequences

    setup_logging(verbose, command_name="metacooler sequences export", quiet=quiet)
    if option_given("spacer") and layout != "stitched":
        raise click.UsageError(
            "--spacer separates stitched contigs: add --layout stitched."
        )
    if split and output is None:
        raise click.UsageError(
            "--split writes a file per genome or cluster into a directory: give "
            "it with -o."
        )
    if output is not None and not split:
        inputs = [p for p in (metacool_path, assembly, regions) if p is not None]
        check_output(output, force, inputs=inputs, defer_removal=True)
    export_sequences(
        metacool_path,
        output,
        contigs=contigs or None,
        regions=regions,
        scaffolds=scaffolds or None,
        genomes=genomes or None,
        filters=filters or None,
        round=round_name,
        clusters=clusters or None,
        unbinned=unbinned,
        layout=layout,
        spacer=spacer if layout == "stitched" else None,
        split=split,
        prefix=prefix,
        format=format_,
        fasta=assembly,
        temp_dir=temp_dir,
        force=force,
    )
