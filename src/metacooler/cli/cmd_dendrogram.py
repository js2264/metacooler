"""metacooler dendrogram command."""

from __future__ import annotations

from pathlib import Path

import rich_click as click

from metacooler._defaults import DEFAULT_CHUNKSIZE
from metacooler.cli._options import (
    check_output,
    filter_option,
    force_option,
    parse_comma_list,
    quiet_option,
    verbose_option,
)
from metacooler.cli.main import MetaCoolURI, cli

#: Defaults shown in ``--help``; the API's own live in metacooler.dendrogram,
#: which is not imported here so that ``--help`` stays fast.
_LEVELS = ("genome", "contig")
_METHODS = ("average", "complete", "single", "weighted")
_MAX_LEAVES = 5000


@cli.command(
    name="dendrogram",
    help="Cluster the genomes, and each genome's contigs, hierarchically.",
)
@click.argument("metacool_path", type=MetaCoolURI(require_entry=True))
@click.option(
    "--level",
    "levels",
    type=click.Choice(_LEVELS),
    multiple=True,
    help="[yellow]genome[/yellow]: one dendrogram of the genomes; "
    "[yellow]contig[/yellow]: one of the contigs of each genome. Repeat for "
    "both, the default. [cyan]__unbinned__[/cyan] is in neither.",
)
@click.option(
    "--genomes",
    type=str,
    multiple=True,
    callback=parse_comma_list,
    help="Cluster only these genome(s) and their contigs (comma-separated or "
    "repeated).",
)
@click.option(
    "--contigs",
    type=str,
    multiple=True,
    callback=parse_comma_list,
    help="Cluster only these contig(s), on top of those of "
    "[cyan]--genomes[/cyan]; a genome stands for its selected contigs "
    "(comma-separated or repeated).",
)
@filter_option
@click.option(
    "--method",
    type=click.Choice(_METHODS),
    default="average",
    show_default=True,
    help="Linkage: the height of a merge is the mean "
    "([yellow]average[/yellow]), largest ([yellow]complete[/yellow]) or "
    "smallest ([yellow]single[/yellow]) distance between its two sides.",
)
@click.option(
    "--balance",
    type=str,
    default=None,
    metavar="NAME",
    help="Sum the contacts balanced with this weight column of "
    "[cyan]/bins[/cyan] rather than the raw counts.",
)
@click.option(
    "--optimal-ordering/--no-optimal-ordering",
    default=True,
    show_default=True,
    help="Flip the branches so that neighbouring leaves are as close as the "
    "tree allows (dendrograms of 1,000 leaves or fewer).",
)
@click.option(
    "--max-leaves",
    type=click.IntRange(min=2),
    default=_MAX_LEAVES,
    show_default=True,
    help="Leave out a dendrogram of more genomes, or of a genome of more contigs.",
)
@click.option(
    "--newick",
    type=click.Path(path_type=Path),
    default=None,
    help="Also write the dendrograms as Newick, one per line.",
)
@click.option(
    "--chunksize",
    type=click.IntRange(min=1),
    default=DEFAULT_CHUNKSIZE,
    show_default=True,
    help="Pixels read per chunk.",
)
@force_option
@verbose_option
@quiet_option
def dendrogram_cmd(
    metacool_path: str,
    levels: tuple[str, ...],
    genomes: list[str],
    contigs: list[str],
    filters: list[str],
    method: str,
    balance: str | None,
    optimal_ordering: bool,
    max_leaves: int,
    newick: Path | None,
    chunksize: int,
    force: bool,
    verbose: bool,
    quiet: bool,
) -> None:
    """Compute a map's dendrograms and store them in ``/dendrograms``.

    The distance between two genomes, or two contigs of a genome, is ``-log10``
    of their contacts divided by the geometric mean of their hits (metaTOR's
    ``empirical_hit``); the map's previous dendrograms are replaced. With
    ``--genomes``/``--contigs``/``--filter``, the dendrograms of the selected
    contigs, each genome standing for its selected contigs.
    """
    from metacooler.cli._provenance import reconstruct_command
    from metacooler.cli.logging_utils import setup_logging

    setup_logging(verbose, command_name="metacooler dendrogram", quiet=quiet)
    check_output(newick, force, inputs=[metacool_path])
    from metacooler.ops.dendrogram import compute_dendrograms

    dendrograms = compute_dendrograms(
        metacool_path,
        levels=levels or _LEVELS,
        method=method,
        balance=balance,
        optimal_ordering=optimal_ordering,
        max_leaves=max_leaves,
        chunksize=chunksize,
        commands=[reconstruct_command()],
        genomes=genomes or None,
        contigs=contigs or None,
        filters=filters or None,
    )
    if newick is not None:
        newick.write_text("".join(f"{d.to_newick()}\n" for d in dendrograms))
