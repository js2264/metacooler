"""metacooler links command: add link sets to a map from tables, list them, or
drop them."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import rich_click as click

from metacooler.cli._options import map_name, quiet_option, verbose_option
from metacooler.cli.main import MetaCoolURI, cli

logger = logging.getLogger("metacooler")

# Every subcommand reads or writes the link sets of exactly one map.
_ENTRY_URI = MetaCoolURI(require_entry=True)

_TABLE = click.Path(exists=True, dir_okay=False, path_type=Path)


@cli.group(
    name="links",
    help="Add sets of links between a map's units from tables, list them, or drop them.",
)
def links() -> None:
    """Add sets of links between a map's genomes, contigs and clusters from
    tables, list them, or drop them (``/links``, see docs/format.md#links)."""


@links.command(name="add", help="Add a link set from a table.")
@click.argument("metacool_path", type=_ENTRY_URI)
@click.argument("name")
@click.option(
    "--table",
    type=_TABLE,
    required=True,
    help=(
        "The links: one row per link, its source and its target named as "
        "the map names them (a genome, a contig, a cluster of the round), and "
        "any other column, stored as given (a signal, a share, a flag)."
    ),
)
@click.option(
    "--columns",
    default="source,target",
    show_default=True,
    metavar="SOURCE,TARGET",
    help=(
        "Which columns of [cyan]--table[/cyan] hold the source and the "
        "target: each a 1-based position or a header name, plus "
        "[cyan],noheader[/cyan] for a table without a header line."
    ),
)
@click.option(
    "--ends",
    required=True,
    metavar="SOURCE,TARGET",
    help=(
        "What the sources and the targets are, each [cyan]genomes[/cyan], "
        "[cyan]contigs[/cyan] or [cyan]clusters/ROUND[/cyan] (the clusters "
        "of a round of the map): e.g. [cyan]clusters/mge,genomes[/cyan]."
    ),
)
@click.option(
    "--undirected",
    is_flag=True,
    help=(
        "The links go both ways: the two ends are the same, and each link is "
        "stored once."
    ),
)
@click.option(
    "--depends-on",
    "depends_on",
    multiple=True,
    metavar="ENTRY",
    help=(
        "What the links were found from, repeatable: [cyan]pixels[/cyan] (the "
        "contacts), [cyan]genome_id[/cyan] (the assignment), "
        "[cyan]contigs/COLUMN[/cyan], [cyan]bins/WEIGHT[/cyan] or "
        "[cyan]clusters/ROUND[/cyan]. What the ends are made of is added. An "
        "edit that changes one drops the set, or the links that no longer "
        "hold."
    ),
)
@click.option(
    "--tool",
    type=str,
    default=None,
    metavar="TEXT",
    help=(
        "The tool that found the links: the warnings name it when an edit drops them."
    ),
)
@click.option(
    "--replace",
    is_flag=True,
    help="Replace the map's set of that name, rather than refuse it.",
)
@verbose_option
@quiet_option
def links_add(
    metacool_path: str,
    name: str,
    table: Path,
    columns: str,
    ends: str,
    undirected: bool,
    depends_on: tuple[str, ...],
    tool: str | None,
    replace: bool,
    verbose: bool,
    quiet: bool,
) -> None:
    """Add the set of links NAME, of a table, to a map, in place.

    \b
    The map is written through a copy beside it, which replaces it once it
    validates, under its lock.
    """
    from metacooler.api import MetaCooler
    from metacooler.cli._provenance import reconstruct_command
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.links import read_links_table, write_links

    setup_logging(verbose, command_name="metacooler links add", quiet=quiet)
    if name in MetaCooler(metacool_path).link_sets and not replace:
        raise click.UsageError(
            f"{metacool_path} has a link set {name!r} already: name this one "
            "otherwise, or pass --replace to replace it."
        )
    pair = [end.strip() for end in ends.split(",")]
    if len(pair) != 2 or not all(pair):
        raise click.UsageError(f"--ends names two ends, SOURCE,TARGET: got {ends!r}.")
    write_links(
        metacool_path,
        name,
        read_links_table(table, columns, name),
        ends=pair,
        directed=not undirected,
        parameters={"tool": tool} if tool else None,
        depends_on=list(depends_on),
        commands=[reconstruct_command()],
    )


@links.command(name="list", help="List the link sets of a map.")
@click.argument("metacool_path", type=_ENTRY_URI)
@click.option(
    "--json",
    "as_json",
    is_flag=True,
    help="Print the sets as JSON, with their parameters and their unresolved units.",
)
@verbose_option
@quiet_option
def links_list(metacool_path: str, as_json: bool, verbose: bool, quiet: bool) -> None:
    """List the link sets of a map, by name.

    \b
    For each, what its sources and targets are (-> one way, <-> both), its
    links and its own columns, the tool that found them and what from; and,
    if an edit dropped some, how many units it left unresolved.
    """
    from rich.console import Console
    from rich.table import Table

    from metacooler.api import MetaCooler
    from metacooler.cli.logging_utils import setup_logging

    setup_logging(verbose, command_name="metacooler links list", quiet=quiet)
    sets = MetaCooler(metacool_path).link_sets
    if as_json:
        listed = [{"name": name, **entry} for name, entry in sets.items()]
        click.echo(json.dumps(listed, indent=2))
        return
    if not sets:
        click.echo(
            f"No link sets in {metacool_path}; add one with 'metacooler links "
            "add', or a tool's (metator host)."
        )
        return
    unresolved = any(entry["unresolved"] for entry in sets.values())
    table = Table(title=f"Link sets: {map_name(metacool_path)}")
    # Fold rather than truncate: a listing that cuts names is no listing.
    for column in ("Set", "Ends"):
        table.add_column(column, overflow="fold")
    table.add_column("Links", justify="right")
    for column in ("Columns", "Tool", "Depends on"):
        table.add_column(column, overflow="fold")
    if unresolved:
        table.add_column("Unresolved", justify="right")
    for name, entry in sets.items():
        table.add_row(
            name,
            (" → " if entry["directed"] else " ↔ ").join(entry["ends"]),
            f"{entry['n_links']:,}",
            ", ".join(entry["columns"]) or "-",
            str(entry["parameters"].get("tool") or "-"),
            ", ".join(entry["depends_on"]) or "-",
            *([f"{len(entry['unresolved']):,}"] if unresolved else []),
        )
    Console().print(table)


@links.command(name="drop", help="Remove link sets of a map.")
@click.argument("metacool_path", type=_ENTRY_URI)
@click.argument("names", nargs=-1, metavar="[NAME]...")
@click.option("--all", "every", is_flag=True, help="Remove every link set.")
@verbose_option
@quiet_option
def links_drop(
    metacool_path: str, names: tuple[str, ...], every: bool, verbose: bool, quiet: bool
) -> None:
    """Remove the link sets NAME... of a map, in place, or all of them: those
    that no longer match it too, or that keep it from validating."""
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.links import drop_links

    setup_logging(verbose, command_name="metacooler links drop", quiet=quiet)
    if bool(names) == every:
        raise click.UsageError(
            "Name the link sets to remove, or pass --all to remove every one, "
            "and not both."
        )
    if every:
        if drop_links(metacool_path):
            logger.info("Dropped every link set of %s", metacool_path)
        else:
            logger.warning("%s holds no link set: nothing to drop.", metacool_path)
        return
    for name in dict.fromkeys(names):
        if drop_links(metacool_path, name):
            logger.info("Dropped the link set %r of %s", name, metacool_path)
        else:
            logger.warning(
                "%s holds no link set %r: nothing to drop.", metacool_path, name
            )
