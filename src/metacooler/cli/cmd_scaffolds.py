"""metacooler scaffolds command: store, drop or export the scaffolds of a map."""

from __future__ import annotations

import logging
from pathlib import Path

import rich_click as click

from metacooler.cli._options import (
    check_output,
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


@scaffolds.command(name="export", help="Write the scaffolds as AGP.")
@click.argument("metacool_path", type=_ENTRY_URI)
@click.option(
    "-o",
    "--output",
    type=click.Path(dir_okay=False, path_type=Path),
    default=None,
    help=(
        "The AGP 2.1 file to write (default: the standard output); a gap is of "
        "type scaffold, its evidence proximity_ligation for scaffolds found "
        "from the contacts."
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
@force_option
@verbose_option
@quiet_option
def scaffolds_export(
    metacool_path: str,
    output: Path | None,
    genomes: list[str],
    force: bool,
    verbose: bool,
    quiet: bool,
) -> None:
    """Write the scaffolds of a map's genomes as AGP.

    \b
    Their sequences are written by 'metacooler sequences export': a scaffold
    or a range of one with --scaffolds, whole genomes with --layout scaffolds.
    """
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.scaffolds import export_scaffolds

    setup_logging(verbose, command_name="metacooler scaffolds export", quiet=quiet)
    if output is not None:
        check_output(output, force, inputs=[metacool_path], defer_removal=True)
    export_scaffolds(metacool_path, output, genomes=genomes or None, force=force)


def _entry(value: str) -> str:
    """A ``--depends-on`` value as the entry ``write_scaffolds`` takes: a
    column named ``contigs.<name>`` or a weight ``bins.<name>`` is
    ``contigs/<name>`` or ``bins/<name>``; the other forms are taken as they
    are."""
    table, dot, column = value.partition(".")
    if dot and table in ("contigs", "bins") and column:
        return f"{table}/{column}"
    return value
