"""metacooler sequences command: store, check, export or drop the sequences of
a map's contigs."""

from __future__ import annotations

import logging
from pathlib import Path

import rich_click as click

from metacooler.cli._options import (
    check_output,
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
        "The assembly the map was made from: FASTA, plain or gzip-compressed, "
        "or a pipe ([cyan]<(zcat ...)[/cyan]). Every contig of the map must be "
        "in it, once, with as many bases as its length in the map; it may hold "
        "others, which are not stored."
    ),
)
@click.option(
    "--md5-only",
    is_flag=True,
    help=(
        "Store the md5 of each contig's bases alone, not the bases: a few "
        "bytes per contig, which name the assembly without holding it."
    ),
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
    help=(
        "Check this assembly against the map instead: each contig of the map "
        "must be in it, with the bases whose md5 the map records."
    ),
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
    name="export", help="Write the sequences a map stores as FASTA or 2bit."
)
@click.argument("metacool_path", type=_ENTRY_URI)
@click.option(
    "-o",
    "--output",
    type=click.Path(dir_okay=False, path_type=Path),
    required=True,
    help=(
        "The file to write: FASTA, or UCSC's 2bit for a [cyan].2bit[/cyan] "
        "name (see [cyan]--format[/cyan])."
    ),
)
@click.option(
    "--format",
    "format_",
    type=click.Choice(["fasta", "2bit"]),
    default=None,
    help=(
        "The format to write: FASTA, its records named after the contigs and "
        "wrapped at 80 columns, or 2bit. Default: 2bit for a "
        "[cyan].2bit[/cyan] output, FASTA otherwise."
    ),
)
@click.option(
    "--contigs",
    type=str,
    multiple=True,
    callback=parse_comma_list,
    help=(
        "Contig name(s) to write (comma-separated or repeated), in the order "
        "given. Default: every contig, in map order."
    ),
)
@click.option(
    "-f",
    "--force",
    is_flag=True,
    help="Overwrite the output file if it already exists.",
)
@verbose_option
@quiet_option
def sequences_export(
    metacool_path: str,
    output: Path,
    format_: str | None,
    contigs: list[str],
    force: bool,
    verbose: bool,
    quiet: bool,
) -> None:
    """Write the sequences the map stores, of every contig or of those named,
    as one FASTA or 2bit file."""
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.sequences import export_sequences

    setup_logging(verbose, command_name="metacooler sequences export", quiet=quiet)
    check_output(output, force, inputs=[metacool_path], defer_removal=True)
    export_sequences(
        metacool_path,
        output,
        contigs=contigs or None,
        format=format_,
        force=force,
    )
