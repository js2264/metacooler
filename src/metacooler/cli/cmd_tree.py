"""metacooler tree command - Display the data hierarchy."""

from __future__ import annotations

import rich_click as click

from metacooler.cli._options import quiet_option, verbose_option
from metacooler.cli.main import MetaCoolURI, cli


@cli.command(name="tree", help="Display the data hierarchy.")
@click.argument("metacool_path", type=MetaCoolURI())
@verbose_option
@quiet_option
def cmd_tree(metacool_path: str, verbose: bool, quiet: bool) -> None:
    """Display the HDF5 hierarchy as a tree.

    A map's tables are shown as ``dump`` shows them: ``/genomes`` without its
    fingerprint, which only metacooler reads, and ``/genomes``,
    ``/clusters/table`` and ``/scaffolds/sequences`` ending with the columns
    that ``dump`` computes for them each time it reads the map, starred and
    in italics (:func:`metacooler.io.dump.computed_columns`).
    """
    import logging

    import h5py
    from rich.console import Console
    from rich.markup import escape
    from rich.tree import Tree

    from metacooler.api import MetaCooler
    from metacooler.cli.logging_utils import setup_logging
    from metacooler.io.dump import computed_columns
    from metacooler.schema import GENOME_FINGERPRINT, is_metacooler, is_mmetacooler
    from metacooler.uri import parse_uri

    setup_logging(verbose, command_name="metacooler tree", quiet=quiet)
    logger = logging.getLogger("metacooler")
    console = Console()

    file_path, group_path = parse_uri(metacool_path)

    # The groups of a map, in this order; chroms is a shim (soft link to
    # contigs) and is omitted. Those after indexes are optional.
    _MAP_GROUPS = (
        "genomes",
        "contigs",
        "bins",
        "pixels",
        "indexes",
        "clusters",
        "dendrograms",
        "links",
        "scaffolds",
        "markers",
        "taxonomy",
        "sequences",
    )
    # What dump leaves out of a map's tables, and the tree too: the genomes'
    # fingerprint, and the index of the markers that development versions
    # wrote, which every reader ignores.
    _HIDDEN = {f"genomes/{GENOME_FINGERPRINT}", "markers/indexes"}

    def _computed(uri: str) -> dict[str, list[str]]:
        """The columns computed on read of the map *uri*: none, said, for a
        map that cannot give them."""
        try:
            return computed_columns(MetaCooler(uri))
        except (ValueError, KeyError, OSError) as error:
            logger.warning(
                "%s: the columns computed on read are not listed (%s).", uri, error
            )
            return {}

    def _build_tree(
        name: str,
        obj,
        parent: Tree,
        path: str = "",
        computed: dict[str, list[str]] | None = None,
    ) -> None:
        path = f"{path}/{name}" if path else name
        if isinstance(obj, h5py.Group):
            node = parent.add(f"[bold]{name}/[/bold]")
            for key, child in obj.items():
                if computed is not None and f"{path}/{key}" in _HIDDEN:
                    continue
                _build_tree(key, child, node, path, computed)
            if computed and path in computed:
                columns = escape(", ".join(computed[path]))
                node.add(f"[italic]* {columns}[/italic] [dim](computed on read)[/dim]")
        elif isinstance(obj, h5py.Dataset):
            shape = " × ".join(str(s) for s in obj.shape)
            dtype = str(obj.dtype)
            parent.add(f"{name} [dim]({shape}, {dtype})[/dim]")

    def _map_tree(entry, parent: Tree, uri: str) -> None:
        computed = _computed(uri)
        for key in _MAP_GROUPS:
            if key in entry:
                _build_tree(key, entry[key], parent, computed=computed)

    with h5py.File(file_path, "r") as f:
        tree = Tree(f"[bold]{file_path.name}[/bold]")

        if group_path != "/":
            # URI points to a specific entry — show its tree
            _map_tree(f[group_path], tree, metacool_path)
        elif is_mmetacooler(file_path):
            # Show top-level entries, then tree of each entry
            if "entries" in f:
                entries_node = tree.add("[bold]entries/[/bold]")
                for entry_name in f["entries"]:
                    entry_node = entries_node.add(f"[bold]{entry_name}/[/bold]")
                    _map_tree(
                        f["entries"][entry_name],
                        entry_node,
                        f"{file_path}::entries/{entry_name}",
                    )
        elif is_metacooler(file_path):
            # Metacool file: show its groups in a fixed order.
            _map_tree(f, tree, str(file_path))
        else:
            # Plain cooler or other HDF5: show all top-level groups.
            for key in f:
                _build_tree(key, f[key], tree)

        console.print(tree)
