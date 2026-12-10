"""metacooler taxonomy command: store, list or drop the lineages of a map's
genomes."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import rich_click as click

from metacooler.cli._options import map_name, quiet_option, verbose_option
from metacooler.cli.main import MetaCoolURI, cli

logger = logging.getLogger("metacooler")

# Every subcommand reads or writes the lineages of exactly one map.
_ENTRY_URI = MetaCoolURI(require_entry=True)

#: The formats of ``taxonomy add`` (metacooler.io.taxonomy.FORMATS).
_FORMATS = ("gtdbtk", "genomad", "table")


@cli.group(
    name="taxonomy",
    help="Store, list or drop the lineages of a map's genomes.",
)
def taxonomy() -> None:
    """Store, list or drop the lineages of a map's genomes (``/taxonomy``, see
    docs/format.md#taxonomy)."""


@taxonomy.command(name="add", help="Store the lineages a tool found.")
@click.argument("metacool_path", type=_ENTRY_URI)
@click.argument(
    "tables",
    nargs=-1,
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "-f",
    "--format",
    "fmt",
    type=click.Choice(_FORMATS),
    required=True,
    help=(
        "What the tables are: [cyan]gtdbtk[/cyan], GTDB-Tk's summaries "
        "(gtdbtk.bac120.summary.tsv, gtdbtk.ar53.summary.tsv); "
        "[cyan]genomad[/cyan], geNomad's virus summaries, which classify "
        "contigs: a genome takes the deepest lineage its contigs agree on; "
        "[cyan]table[/cyan], a table with a header line and two columns, the "
        "genome and its lineage (d__Bacteria;p__Bacillota;...)."
    ),
)
@click.option(
    "--tool",
    type=str,
    default=None,
    metavar="TEXT",
    help=(
        "The tool that classified the genomes: GTDB-Tk for --format gtdbtk "
        "and geNomad for --format genomad without it; required with --format "
        "table."
    ),
)
@click.option(
    "--tool-version",
    type=str,
    default="",
    metavar="TEXT",
    help="Its version, such as 2.4.0.",
)
@click.option(
    "--database",
    type=str,
    default="",
    metavar="TEXT",
    help="Its database and release, such as R220.",
)
@verbose_option
@quiet_option
def taxonomy_add(
    metacool_path: str,
    tables: tuple[Path, ...],
    fmt: str,
    tool: str | None,
    tool_version: str,
    database: str,
    verbose: bool,
    quiet: bool,
) -> None:
    """Store the lineages a tool found for the map's genomes, in place.

    \b
    Each genome the tables classify takes its lineage, in place of the one it
    had; the others keep theirs. The map is written through a copy beside it,
    which replaces it once it validates, under its lock.
    """
    from metacooler.cli._provenance import reconstruct_command
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.taxonomy import FORMAT_TOOLS, read_lineages, write_taxonomy

    setup_logging(verbose, command_name="metacooler taxonomy add", quiet=quiet)
    tool = tool or FORMAT_TOOLS.get(fmt)
    if not tool:
        raise click.UsageError(
            "--format table needs --tool: the tool that classified the genomes."
        )
    lineages = read_lineages(tables, fmt, uri=metacool_path)
    write_taxonomy(
        metacool_path,
        lineages,
        tool=tool,
        version=tool_version,
        database=database,
        commands=[reconstruct_command()],
    )


@taxonomy.command(
    name="list", help="List the tools that found the lineages of a map's genomes."
)
@click.argument("metacool_path", type=_ENTRY_URI)
@click.option("--json", "as_json", is_flag=True, help="Print the tools as JSON.")
@verbose_option
@quiet_option
def taxonomy_list(
    metacool_path: str, as_json: bool, verbose: bool, quiet: bool
) -> None:
    """List the tools that found the lineages of a map's genomes: each with
    its version and database, and the genomes it classified."""
    from rich.console import Console
    from rich.table import Table

    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.taxonomy import describe_sources

    setup_logging(verbose, command_name="metacooler taxonomy list", quiet=quiet)
    sources = describe_sources(metacool_path)
    if as_json:
        click.echo(json.dumps(sources, indent=2))
        return
    if not sources:
        click.echo(
            f"No lineages in {metacool_path}; store them with 'metacooler "
            "taxonomy add'."
        )
        return
    table = Table(title=f"Lineage sources: {map_name(metacool_path)}")
    # Fold rather than truncate: a listing that cuts names is no listing.
    for column in ("Tool", "Version", "Database"):
        table.add_column(column, overflow="fold")
    table.add_column("Genomes", justify="right")
    for entry in sources:
        table.add_row(
            str(entry["tool"]),
            str(entry["version"] or "-"),
            str(entry["database"] or "-"),
            f"{entry['n_genomes']:,}",
        )
    Console().print(table)


@taxonomy.command(name="drop", help="Remove the lineages of a map's genomes.")
@click.argument("metacool_path", type=_ENTRY_URI)
@verbose_option
@quiet_option
def taxonomy_drop(metacool_path: str, verbose: bool, quiet: bool) -> None:
    """Remove the lineages of a map's genomes, in place: those that keep it
    from validating too."""
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.taxonomy import drop_taxonomy

    setup_logging(verbose, command_name="metacooler taxonomy drop", quiet=quiet)
    if drop_taxonomy(metacool_path):
        logger.info("Dropped the lineages of the genomes of %s", metacool_path)
    else:
        logger.warning("%s holds no lineages: nothing to drop.", metacool_path)
