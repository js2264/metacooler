"""metacooler attrs command - Display HDF5 attributes."""

from __future__ import annotations

from typing import TYPE_CHECKING

import rich_click as click

if TYPE_CHECKING:
    import h5py

from metacooler.cli._options import quiet_option, verbose_option
from metacooler.cli.main import MetaCoolURI, cli


def _plain(val: object) -> object:
    """*val* with numpy's arrays as lists and its scalars as Python's, bytes
    decoded, at any depth."""
    import numpy as np

    if isinstance(val, np.ndarray):
        val = val.tolist()
    if isinstance(val, list | tuple):
        return [_plain(v) for v in val]
    if isinstance(val, np.generic):
        val = val.item()
    if isinstance(val, bytes):
        return val.decode(errors="replace")
    return val


def _convert_attr(val: object) -> object:
    """Convert an HDF5 attribute value to a YAML-friendly Python type.

    Handles numpy scalars (→ bool/int/float), arrays (→ lists, such as
    ``depends_on``, whose strings are kept as they are), bytes (→ str), and
    strings that encode JSON objects, ISO datetimes, or the literal
    ``"null"`` / ``"{}"``. Anything else (``h5py.Empty``) is shown as its
    ``str``, so that the YAML holds no Python object.

    Args:
        val: Raw attribute value as returned by h5py.

    Returns:
        A plain Python bool, int, float, str, dict, list, datetime, or
        ``None``.
    """
    import json
    from datetime import datetime

    import numpy as np

    if isinstance(val, np.ndarray):
        return _plain(val)
    val = _plain(val)
    if isinstance(val, str):
        if val == "null":
            return None
        if val == "{}":
            return {}

        try:
            return json.loads(val)
        except ValueError:
            pass
        try:
            return datetime.fromisoformat(val)
        except ValueError:
            pass
    if val is None or isinstance(val, bool | int | float | str | list):
        return val
    return str(val)


def _collect_attrs_tree(obj: h5py.HLObject) -> dict:
    """Recursively build a nested dict of HDF5 attributes.

    Mirrors the output format of ``cooler attrs``: each node in the tree
    has an ``"@attrs"`` key containing its attribute dictionary, and child
    groups are nested under their HDF5 key names.

    Args:
        obj: An open ``h5py.Group`` or ``h5py.Dataset``.

    Returns:
        Nested dict suitable for YAML serialisation.  Inaccessible
        children (broken soft-links, permission errors) are represented
        as ``{"@error": "inaccessible"}``.
    """
    import h5py as _h5py

    result: dict = {}
    result["@attrs"] = {k: _convert_attr(v) for k, v in obj.attrs.items()}
    if isinstance(obj, _h5py.Group):
        for key in obj:
            try:
                child = obj[key]
                result[key] = _collect_attrs_tree(child)
            except Exception:
                # Skip broken soft links or inaccessible objects
                result[key] = {"@error": "inaccessible"}
    return result


@cli.command(
    name="attrs", help="Display HDF5 attributes (YAML, same format as cooler attrs)."
)
@click.argument("metacool_path", type=MetaCoolURI())
@click.argument(
    "group_path",
    type=str,
    default="/",
    metavar="GROUP_PATH",
    help="HDF5 group path to inspect (default: [cyan]/[/cyan] — the file root).",
)
@verbose_option
@quiet_option
def cmd_attrs(metacool_path: str, group_path: str, verbose: bool, quiet: bool) -> None:
    """Dump HDF5 attributes as YAML, matching cooler attrs output format.

    \b
    GROUP_PATH    HDF5 group path (default: /)

    The group may be given either as the ``::group`` part of the URI or as the
    positional GROUP_PATH argument, but not both.
    """
    import h5py
    import yaml

    from metacooler.cli.logging_utils import setup_logging
    from metacooler.schema import is_mmetacooler
    from metacooler.uri import parse_uri

    setup_logging(verbose, command_name="metacooler attrs", quiet=quiet)

    file_path, uri_group = parse_uri(metacool_path)
    # Two ways to say the same thing: the URI group used to be silently
    # discarded here, sending every lookup to the file root.
    if uri_group != "/" and group_path != "/":
        raise click.ClickException(
            f"Group given twice: URI group {uri_group!r} and GROUP_PATH "
            f"{group_path!r}. Specify the group only once."
        )
    resolved_group = uri_group if group_path == "/" else group_path

    with h5py.File(file_path, "r") as f:
        if is_mmetacooler(file_path) and resolved_group == "/":
            # Show attrs for ALL contained metacoolers
            all_data = {}
            all_data["@attrs"] = {k: _convert_attr(v) for k, v in f.attrs.items()}
            if "entries" in f:
                entries_data = {}
                for entry_name in f["entries"]:
                    entry = f["entries"][entry_name]
                    entries_data[entry_name] = _collect_attrs_tree(entry)
                all_data["entries"] = entries_data
            click.echo(
                yaml.safe_dump(all_data, default_flow_style=False, allow_unicode=True),
                nl=False,
            )
        else:
            grp = f[resolved_group]
            data = _collect_attrs_tree(grp)
            click.echo(
                yaml.safe_dump(data, default_flow_style=False, allow_unicode=True),
                nl=False,
            )
