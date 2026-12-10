"""metacooler markers command: store, list or drop the marker genes of a map."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import rich_click as click

from metacooler.cli._options import map_name, quiet_option, verbose_option
from metacooler.cli.main import MetaCoolURI, cli

logger = logging.getLogger("metacooler")

# Every subcommand reads or writes the markers of exactly one map.
_ENTRY_URI = MetaCoolURI(require_entry=True)

_TABLE = click.Path(exists=True, dir_okay=False, path_type=Path)


@cli.group(
    name="markers",
    help="Store, list or drop the marker genes found on a map's contigs.",
)
def markers() -> None:
    """Store, list or drop the marker genes found on a map's contigs
    (``/markers``, see docs/format.md#markers)."""


@markers.command(name="add", help="Store the marker genes of tables.")
@click.argument("metacool_path", type=_ENTRY_URI)
@click.option(
    "--sets",
    type=_TABLE,
    required=True,
    help=(
        "Every marker of each marker set the contigs were searched for: a TSV "
        "with the columns [cyan]set[/cyan], [cyan]marker[/cyan] and, optional, "
        "[cyan]weight[/cyan] (1 without). The sets in the order a tie keeps "
        "them: a group's quality is that of the set of the highest weighted "
        "completeness, the first on a tie."
    ),
)
@click.option(
    "--hits",
    type=_TABLE,
    required=True,
    help=(
        "The markers found on the contigs: a TSV with the columns "
        "[cyan]contig[/cyan], [cyan]set[/cyan], [cyan]marker[/cyan] and, "
        "optional, [cyan]count[/cyan], the copies found (1 without; 0 for a "
        "marker seen whose every copy was dropped)."
    ),
)
@click.option(
    "--genes",
    type=_TABLE,
    default=None,
    help=(
        "How the genes of the contigs were called, optional: a TSV with the "
        "columns [cyan]contig[/cyan] and, optional, [cyan]n_genes[/cyan] and "
        "[cyan]called_in[/cyan] (a number shared by the contigs whose genes "
        "were called together, as one genome; -1 for a contig called alone)."
    ),
)
@click.option(
    "--tool",
    type=str,
    default=None,
    metavar="TEXT",
    help=(
        "The tool that found the markers, such as 'metator markers': the "
        "warnings name it when an edit drops them."
    ),
)
@verbose_option
@quiet_option
def markers_add(
    metacool_path: str,
    sets: Path,
    hits: Path,
    genes: Path | None,
    tool: str | None,
    verbose: bool,
    quiet: bool,
) -> None:
    """Store the marker genes that tables list in the map, in place.

    \b
    They replace the map's markers, if any. The map is written through a
    copy beside it, which replaces it once it validates, under its lock.
    """
    from metacooler.cli._provenance import reconstruct_command
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.markers import read_marker_tables, write_markers

    setup_logging(verbose, command_name="metacooler markers add", quiet=quiet)
    sets_table, hits_table, genes_table = read_marker_tables(sets, hits, genes)
    write_markers(
        metacool_path,
        sets_table,
        hits_table,
        genes=genes_table,
        parameters={"tool": tool} if tool else None,
        commands=[reconstruct_command()],
    )


@markers.command(name="list", help="List the marker sets of a map.")
@click.argument("metacool_path", type=_ENTRY_URI)
@click.option(
    "--json",
    "as_json",
    is_flag=True,
    help="Print the sets as JSON, with all of how the markers were found.",
)
@verbose_option
@quiet_option
def markers_list(metacool_path: str, as_json: bool, verbose: bool, quiet: bool) -> None:
    """List the marker sets of a map, in the order a tie keeps them.

    \b
    For each, how it makes a quality, its markers, the contigs they were
    found on and the genomes whose quality it gives; and the tool that found
    them.
    """
    from rich.console import Console
    from rich.table import Table

    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.markers import describe_marker_sets

    setup_logging(verbose, command_name="metacooler markers list", quiet=quiet)
    sets = describe_marker_sets(metacool_path)
    if as_json:
        click.echo(json.dumps(sets, indent=2))
        return
    if not sets:
        click.echo(
            f"No marker genes in {metacool_path}; store them with 'metacooler "
            "markers add', or a tool's (metator markers)."
        )
        return
    table = Table(title=f"Marker sets: {map_name(metacool_path)}")
    # Fold rather than truncate: a listing that cuts names is no listing.
    table.add_column("Set", overflow="fold")
    table.add_column("Formula")
    for column in ("Markers", "Contigs", "Genomes"):
        table.add_column(column, justify="right")
    table.add_column("Tool", overflow="fold")
    for entry in sets:
        tool = " ".join(
            str(entry[key]) for key in ("tool", "version") if entry[key] is not None
        )
        table.add_row(
            str(entry["name"]),
            str(entry["formula"]),
            f"{entry['n_markers']:,}",
            f"{entry['n_contigs']:,}",
            f"{entry['n_genomes']:,}",
            tool or "-",
        )
    Console().print(table)


@markers.command(name="drop", help="Remove the marker genes of a map.")
@click.argument("metacool_path", type=_ENTRY_URI)
@verbose_option
@quiet_option
def markers_drop(metacool_path: str, verbose: bool, quiet: bool) -> None:
    """Remove the marker genes of a map, in place: those that no longer match
    it too, or that keep it from validating."""
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.markers import drop_markers

    setup_logging(verbose, command_name="metacooler markers drop", quiet=quiet)
    if drop_markers(metacool_path):
        logger.info("Dropped the marker genes of %s", metacool_path)
    else:
        logger.warning("%s holds no marker genes: nothing to drop.", metacool_path)
