"""metacooler clusters command: add clustering rounds to a map, list them, or
drop them."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import rich_click as click

from metacooler.cli._options import (
    contigs_format_option,
    map_name,
    option_given,
    quiet_option,
    verbose_option,
)
from metacooler.cli.main import MetaCoolURI, cli

logger = logging.getLogger("metacooler")

# Every subcommand reads or writes the clusters of exactly one map.
_ENTRY_URI = MetaCoolURI(require_entry=True)

_TABLE = click.Path(exists=True, dir_okay=False, path_type=Path)


@cli.group(
    name="clusters",
    help="Add clustering rounds to a map from tables, list them, or drop them.",
)
def clusters() -> None:
    """Add clustering rounds to a map from tables, list them, or drop them
    (``/clusters``, see docs/format.md#clusters)."""


@clusters.command(name="add", help="Add a clustering round from tables.")
@click.argument("metacool_path", type=_ENTRY_URI)
@click.option(
    "--round",
    "round_name",
    required=True,
    metavar="NAME",
    help="The round's name: non-empty ASCII, not a round of the map.",
)
@click.option(
    "--contigs",
    "contigs_table",
    type=_TABLE,
    default=None,
    help=(
        "Contig-to-cluster table: each contig in one cluster, as [cyan]reassign"
        "[/cyan] reads one (the bins of a binner); a contig of no cluster "
        "(NA, -1, ...) is in none. Give it or [cyan]--members[/cyan]."
    ),
)
@contigs_format_option
@click.option(
    "--members",
    "members_table",
    type=_TABLE,
    default=None,
    help=(
        "Members table: one row per membership, a contig in as many clusters "
        "as it is listed with ([cyan]dump -t members[/cyan] writes one)."
    ),
)
@click.option(
    "--members-format",
    default="cluster,contig",
    show_default=True,
    metavar="CLUSTER,CONTIG",
    help=(
        "Which columns of [cyan]--members[/cyan] hold the cluster and the "
        "contig: each a 1-based position or a header name, plus "
        "[cyan],noheader[/cyan] for a table without a header line."
    ),
)
@click.option(
    "--clusters",
    "clusters_table",
    type=_TABLE,
    default=None,
    help=(
        "The clusters' own columns (completeness, contamination, ...; "
        "parent_round and parent for the cluster each was split from), one "
        "row per cluster, named in the column [cyan]--clusters-format[/cyan] "
        "names. What metacooler computes of a cluster is not read."
    ),
)
@click.option(
    "--clusters-format",
    default="cluster",
    show_default=True,
    metavar="COLUMN",
    help="Which column of [cyan]--clusters[/cyan] names the clusters.",
)
@click.option(
    "--tool",
    type=str,
    default=None,
    metavar="TEXT",
    help="The tool that made the clusters, such as 'vamb', stored with the round.",
)
@click.option(
    "--replace",
    is_flag=True,
    help="Replace the map's round of that name, rather than refuse it.",
)
@verbose_option
@quiet_option
def clusters_add(
    metacool_path: str,
    round_name: str,
    contigs_table: Path | None,
    contigs_format: str,
    members_table: Path | None,
    members_format: str,
    clusters_table: Path | None,
    clusters_format: str,
    tool: str | None,
    replace: bool,
    verbose: bool,
    quiet: bool,
) -> None:
    """Add a clustering round to a map from tables, in place.

    \b
    The round goes after the map's rounds, as a curation round, which a
    binning tool's next run keeps. The map is written through a copy beside
    it, which replaces it once it validates, under its lock.
    """
    from metacooler._version import __version__
    from metacooler.api import MetaCooler
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.clusters import read_round, write_clusters
    from metacooler.schema import CURATION_KEY

    setup_logging(verbose, command_name="metacooler clusters add", quiet=quiet)
    if (contigs_table is None) == (members_table is None):
        raise click.UsageError(
            "Give the round's members as a --contigs table or a --members "
            "table, and not both."
        )
    if members_table is not None and option_given("contigs_format"):
        raise click.UsageError(
            "--contigs-format says how to read a --contigs table; give "
            "--members-format for a --members table."
        )
    if contigs_table is not None and option_given("members_format"):
        raise click.UsageError(
            "--members-format says how to read a --members table; give "
            "--contigs-format for a --contigs table."
        )
    if clusters_table is None and option_given("clusters_format"):
        raise click.UsageError("--clusters-format says how to read a --clusters table.")
    held = [str(entry["name"]) for entry in MetaCooler(metacool_path).cluster_rounds]
    if round_name in held and not replace:
        raise click.UsageError(
            f"{metacool_path} has a round {round_name!r} already: name this one "
            "otherwise, or pass --replace to replace it."
        )
    table, members = read_round(
        round_name,
        contigs=contigs_table,
        contigs_format=contigs_format,
        members=members_table,
        members_format=members_format,
        clusters=clusters_table,
        clusters_format=clusters_format,
    )
    parameters = {
        key: str(value)
        for key, value in (
            ("contigs", contigs_table),
            ("members", members_table),
            ("clusters", clusters_table),
        )
        if value is not None
    }
    write_clusters(
        metacool_path,
        [
            {
                "name": round_name,
                "tool": tool or "metacooler clusters add",
                **({} if tool else {"version": __version__}),
                CURATION_KEY: True,
                "parameters": parameters,
            }
        ],
        table,
        members,
        replace=False,
    )


@clusters.command(name="list", help="List the clustering rounds of a map.")
@click.argument("metacool_path", type=_ENTRY_URI)
@click.option(
    "--json",
    "as_json",
    is_flag=True,
    help="Print the rounds as JSON, with all that each stores (its parameters).",
)
@verbose_option
@quiet_option
def clusters_list(
    metacool_path: str, as_json: bool, verbose: bool, quiet: bool
) -> None:
    """List the clustering rounds of a map, in the order they were made.

    \b
    For each, the tool that made it, its clusters, the contigs they hold and
    their length, whether it is a curation round, and whether its clusters
    are the map's genomes.
    """
    from rich.console import Console
    from rich.table import Table

    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.clusters import describe_rounds
    from metacooler.ops.summary import bp

    setup_logging(verbose, command_name="metacooler clusters list", quiet=quiet)
    rounds = describe_rounds(metacool_path)
    if as_json:
        click.echo(json.dumps(rounds, indent=2))
        return
    if not rounds:
        click.echo(
            f"No clustering rounds in {metacool_path}; add one with "
            "'metacooler clusters add', or a binner's."
        )
        return
    dated = any(entry["date"] is not None for entry in rounds)
    table = Table(title=f"Clustering rounds: {map_name(metacool_path)}")
    # Fold rather than truncate: a listing that cuts names is no listing.
    table.add_column("Round", overflow="fold")
    table.add_column("Tool", overflow="fold")
    if dated:
        table.add_column("Date", overflow="fold")
    for column in ("Clusters", "Contigs", "Length"):
        table.add_column(column, justify="right")
    table.add_column("Curation")
    table.add_column("Genomes")
    for entry in rounds:
        tool = " ".join(
            str(entry[key]) for key in ("tool", "version") if entry[key] is not None
        )
        length = entry["length"]
        assert isinstance(length, int)
        table.add_row(
            str(entry["name"]),
            tool or "-",
            *([str(entry["date"] or "-")] if dated else []),
            f"{entry['n_clusters']:,}",
            f"{entry['n_contigs']:,}",
            bp(length),
            "yes" if entry["curation"] else "no",
            "yes" if entry["genomes"] else "no",
        )
    Console().print(table)


@clusters.command(name="drop", help="Remove clustering rounds of a map.")
@click.argument("metacool_path", type=_ENTRY_URI)
@click.argument("rounds", nargs=-1, metavar="[ROUND]...")
@click.option(
    "--all",
    "every",
    is_flag=True,
    help="Remove every round, curation rounds included, and the group.",
)
@verbose_option
@quiet_option
def clusters_drop(
    metacool_path: str, rounds: tuple[str, ...], every: bool, verbose: bool, quiet: bool
) -> None:
    """Remove the clustering rounds ROUND... of a map, in place, or all of
    them: the link sets that depend on one go with it, and the parents of the
    clusters split from its clusters."""
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.clusters import drop_clusters

    setup_logging(verbose, command_name="metacooler clusters drop", quiet=quiet)
    if bool(rounds) == every:
        raise click.UsageError(
            "Name the rounds to remove, or pass --all to remove every one, and "
            "not both."
        )
    try:
        dropped = drop_clusters(metacool_path, None if every else list(rounds))
    except KeyError as exc:
        raise click.UsageError(str(exc.args[0])) from exc
    if dropped:
        logger.info(
            "Dropped %s of %s",
            "every clustering round" if every else f"the round(s) {', '.join(rounds)}",
            metacool_path,
        )
    else:
        logger.warning("%s holds no clustering rounds: nothing to drop.", metacool_path)
