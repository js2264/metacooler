"""metacooler summary command: what a map holds, a line for each part."""

from __future__ import annotations

import json

import rich_click as click

from metacooler.cli._options import quiet_option, verbose_option
from metacooler.cli.main import MetaCoolURI, cli


@cli.command(
    name="summary",
    help="Summarize what a map holds: its assembly, genomes and each optional part.",
)
@click.argument("metacool_path", type=MetaCoolURI(require_entry=True))
@click.option(
    "--json",
    "as_json",
    is_flag=True,
    help="Print the summary as JSON, the numbers unrounded.",
)
@verbose_option
@quiet_option
def cmd_summary(metacool_path: str, as_json: bool, verbose: bool, quiet: bool) -> None:
    """Summarize what a map holds, a line for each part.

    \b
    The assembly, the contacts and the genomes (and the clustering round they
    are, if one is); then, marked held or not, the clustering rounds, link
    sets, dendrograms, scaffolds, marker genes (the genomes' quality),
    lineages, aggregates of contig columns, normalization weights and
    contact-quality block -- for a part the map does not hold, the command
    that adds it.
    """
    from rich.console import Console
    from rich.table import Table

    from metacooler.api import MetaCooler
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.ops.summary import ABSENT, HELD, summarize, summary_lines

    setup_logging(verbose, command_name="metacooler summary", quiet=quiet)
    summary = summarize(MetaCooler(metacool_path))
    if as_json:
        click.echo(json.dumps(summary, indent=2))
        return
    table = Table(
        title=metacool_path,
        title_justify="left",
        show_header=False,
        box=None,
        padding=(0, 1),
    )
    table.add_column("part", style="bold")
    table.add_column("mark")
    table.add_column("holds", overflow="fold")
    styles = {HELD: "green", ABSENT: "dim"}
    for part, mark, text in summary_lines(summary):
        style = styles.get(mark, "yellow" if mark else "")
        table.add_row(
            part,
            f"[{style}]{mark}[/{style}]" if mark and style else mark,
            f"[dim]{text}[/dim]" if mark == ABSENT else text,
        )
    Console(soft_wrap=False).print(table)
