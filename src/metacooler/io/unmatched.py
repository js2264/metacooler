"""Groups that no longer match a map's units (see ``docs/format.md#digests``).

The link sets, ``/clusters``, ``/dendrograms``, ``/scaffolds`` and
``/markers`` name the map's genomes, contigs and clusters by their rows, and
record the digests of what those were when they were written
(:func:`metacooler.schema.unmatched_groups`). A writer that knows nothing of
such a group -- metacooler 0.6 or earlier, another tool -- may keep it as it
was while it renames, moves or reorders those units: its ids then name other
units. :class:`metacooler.MetaCooler` does not show it, with a warning; a
writer that carries it to a new map (:func:`dropped_unmatched`) or renumbers
it in place (:func:`drop_unmatched`) drops it instead, with a warning, since
renumbered with the digests of the map it writes, it would look current.
"""

from __future__ import annotations

import json
import logging
from collections.abc import Collection, Mapping, Sequence

import h5py

from metacooler.schema import (
    LINKS_GROUP,
    changed_ends,
    link_end_words,
    unmatched_groups,
)

logger = logging.getLogger("metacooler")


def _tool(node: h5py.Group) -> str:
    """The tool that wrote a group, as its ``parameters`` name it (for
    ``/clusters``, its first round), for a warning: `` (TOOL)`` or nothing."""
    try:
        if "parameters" in node.attrs:
            tool = json.loads(str(node.attrs["parameters"])).get("tool")
        else:
            rounds = json.loads(str(node.attrs.get("rounds", "[]")))
            tool = rounds[0].get("tool") if rounds else None
    except (AttributeError, IndexError, TypeError, ValueError):
        return ""
    return f" ({tool})" if isinstance(tool, str) and tool else ""


def warn_unmatched(path: str, ends: Sequence[str], node: h5py.Group) -> None:
    """Say that the group */path* is dropped: *ends* changed since it was
    written."""
    logger.warning(
        "Dropped /%s: %s changed since it was written, by a writer that does "
        "not know it, so its ids no longer name what they named. Write it "
        "again with the tool that wrote it%s.",
        path,
        " and ".join(link_end_words(end) for end in ends),
        _tool(node),
    )


def dropped_unmatched(
    source: h5py.Group,
    path: str,
    digests: Mapping[str, str],
    cache: dict[str, str] | None = None,
) -> bool:
    """Whether a writer that carries the group *path* of *source* to a new map
    drops it, since it no longer matches *source*: its *digests* are not the
    map's (:func:`metacooler.schema.changed_ends`). Says so.

    Args:
        source: The source map's group, as it was read.
        path: The group's path in it (``clusters``, ``links/<name>``, ...).
        digests: The digests the group records; none for a group written by
            metacooler 0.6 or earlier, which is carried.
        cache: Digests of *source* computed already, by end, filled with
            those computed here.
    """
    changed = changed_ends(source, digests, cache)
    if changed:
        warn_unmatched(path, changed, source[path])
    return bool(changed)


def drop_unmatched(grp: h5py.Group, groups: Collection[str] | None = None) -> list[str]:
    """Delete, from a map open for writing, what no longer matches its units,
    and say so: for a writer about to renumber them in place.

    Args:
        grp: The map's group, open for writing, before the edit.
        groups: The groups to look at (``links``, ``clusters``, ...);
            ``None`` for every one.

    Returns:
        The paths deleted; ``/links`` goes with its last set.
    """
    dropped = []
    for path, ends in unmatched_groups(grp).items():
        if groups is not None and path.split("/", 1)[0] not in groups:
            continue
        warn_unmatched(path, ends, grp[path])
        del grp[path]
        dropped.append(path)
    links = grp.get(LINKS_GROUP)
    if (
        isinstance(links, h5py.Group)
        and not len(links)
        and any(path.startswith(f"{LINKS_GROUP}/") for path in dropped)
    ):
        del grp[LINKS_GROUP]
    return dropped
