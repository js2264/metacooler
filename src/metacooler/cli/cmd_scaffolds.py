"""metacooler scaffolds command: store, drop or export the scaffolds of a map."""

from __future__ import annotations

import logging
from pathlib import Path

import rich_click as click

from metacooler.cli._options import (
    force_option,
    parse_comma_list,
    quiet_option,
    verbose_option,
)
from metacooler.cli.main import MetaCoolURI, cli

logger = logging.getLogger("metacooler")

# Every subcommand reads or writes the scaffolds of exactly one map.
_ENTRY_URI = MetaCoolURI(require_entry=True)


@cli.group(
    name="scaffolds",
    help="Store, drop or export the scaffolds of a map's genomes.",
)
def scaffolds() -> None:
    """Store, drop or export the scaffolds of a map's genomes (``/scaffolds``,
    see docs/format.md#scaffolds)."""


@scaffolds.command(name="add", help="Store the scaffolds of an AGP file.")
@click.argument("metacool_path", type=_ENTRY_URI)
@click.option(
    "--agp",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
    help=(
        "The AGP file (2.1, 2.0 or 1.1) that lays out the scaffolds: each "
        "object a scaffold, of contigs of the map, all of one genome; each "
        "gap line a gap between two of its pieces."
    ),
)
@click.option(
    "--circular",
    type=str,
    multiple=True,
    callback=parse_comma_list,
    metavar="NAME",
    help=(
        "The scaffolds that close on themselves (comma-separated or "
        "repeated), which AGP does not say."
    ),
)
@click.option(
    "--depends-on",
    "depends_on",
    type=str,
    multiple=True,
    callback=parse_comma_list,
    metavar="ENTRY",
    help=(
        "What else than the genomes' contigs the scaffolds were found from "
        "(comma-separated or repeated), so that an edit that changes one drops "
        "them: [cyan]pixels[/cyan] (the contacts), [cyan]bins.<name>[/cyan] (a "
        "weight the contacts were balanced with) or [cyan]contigs.<name>[/cyan] "
        "(a column of the map). An edit that changes the contigs of a genome "
        "drops its scaffolds in any case."
    ),
)
@click.option(
    "--tool",
    type=str,
    default=None,
    metavar="TEXT",
    help=(
        "The tool that found the scaffolds, such as 'metator scaffolds': the "
        "warning names it when an edit drops them."
    ),
)
@verbose_option
@quiet_option
def scaffolds_add(
    metacool_path: str,
    agp: Path,
    circular: list[str],
    depends_on: list[str],
    tool: str | None,
    verbose: bool,
    quiet: bool,
) -> None:
    """Store the scaffolds an AGP file lays out in the map, in place.

    \b
    They replace the map's scaffolds, if any. The map is written through a
    copy beside it, which replaces it once it validates, under its lock.
    """
    from metacooler.cli._provenance import reconstruct_command
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.scaffolds import read_agp, write_scaffolds

    setup_logging(verbose, command_name="metacooler scaffolds add", quiet=quiet)
    write_scaffolds(
        metacool_path,
        read_agp(agp),
        circular=circular,
        parameters={"tool": tool} if tool else None,
        depends_on=[_entry(value) for value in depends_on],
        commands=[reconstruct_command()],
    )


@scaffolds.command(name="drop", help="Remove the scaffolds of a map.")
@click.argument("metacool_path", type=_ENTRY_URI)
@verbose_option
@quiet_option
def scaffolds_drop(metacool_path: str, verbose: bool, quiet: bool) -> None:
    """Remove the scaffolds of a map, in place: those that no longer match it
    too, which keep it from validating."""
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.scaffolds import drop_scaffolds

    setup_logging(verbose, command_name="metacooler scaffolds drop", quiet=quiet)
    if drop_scaffolds(metacool_path):
        logger.info("Dropped the scaffolds of %s", metacool_path)
    else:
        logger.warning("%s holds no scaffolds: nothing to drop.", metacool_path)


@scaffolds.command(
    name="export",
    help="Write the scaffolds as AGP, or their sequences as FASTA.",
)
@click.argument("metacool_path", type=_ENTRY_URI)
@click.option(
    "--agp",
    type=click.Path(dir_okay=False, path_type=Path),
    default=None,
    help=(
        "Write the scaffolds to this AGP 2.1 file; a gap is of type scaffold, "
        "its evidence proximity_ligation for scaffolds found from the contacts."
    ),
)
@click.option(
    "--fasta",
    "assembly",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help=(
        "The assembly the map was made from, to write the scaffolds' sequences "
        "from, to [cyan]-o[/cyan]: FASTA, plain or gzip-compressed, or a pipe "
        "([cyan]<(zcat ...)[/cyan]). Every contig of a scaffold must be in it, "
        "with the map's length. Default: the sequences the map stores."
    ),
)
@click.option(
    "-o",
    "--output",
    type=click.Path(dir_okay=False, path_type=Path),
    default=None,
    help=(
        "The FASTA file to write: one record per scaffold, its gaps as N, "
        "wrapped at 80 columns; [cyan]\\[topology=circular][/cyan] after the "
        "name of a circular one. From [cyan]--fasta[/cyan], or the sequences "
        "the map stores."
    ),
)
@click.option(
    "--genomes",
    type=str,
    multiple=True,
    callback=parse_comma_list,
    help=(
        "Write the scaffolds of these genomes alone (comma-separated or "
        "repeated). Default: every scaffold."
    ),
)
@click.option(
    "--temp-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help=(
        "Directory for the plain copy of a gzip-compressed or piped assembly "
        "(default: the system temporary directory), created if missing."
    ),
)
@force_option
@verbose_option
@quiet_option
def scaffolds_export(
    metacool_path: str,
    agp: Path | None,
    assembly: Path | None,
    output: Path | None,
    genomes: list[str],
    temp_dir: Path | None,
    force: bool,
    verbose: bool,
    quiet: bool,
) -> None:
    """Write the scaffolds of a map's genomes as AGP, their sequences as FASTA,
    or both."""
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.scaffolds import export_scaffolds

    setup_logging(verbose, command_name="metacooler scaffolds export", quiet=quiet)
    if assembly is not None and output is None:
        raise click.UsageError(
            "--fasta is the assembly to read the scaffolds' sequences from, and "
            "-o the FASTA file to write them to: pass -o too."
        )
    if agp is None and output is None:
        raise click.UsageError("Nothing to write: pass --agp, or -o, or both.")
    export_scaffolds(
        metacool_path,
        agp=agp,
        fasta=output,
        assembly=assembly,
        genomes=genomes or None,
        force=force,
        temp_dir=temp_dir,
    )


def _entry(value: str) -> str:
    """A ``--depends-on`` value as the entry ``write_scaffolds`` takes: a
    column named ``contigs.<name>`` or a weight ``bins.<name>`` is
    ``contigs/<name>`` or ``bins/<name>``; the other forms are taken as they
    are."""
    table, dot, column = value.partition(".")
    if dot and table in ("contigs", "bins") and column:
        return f"{table}/{column}"
    return value
