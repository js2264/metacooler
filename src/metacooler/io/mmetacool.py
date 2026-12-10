"""MMetaCooler I/O operations — create, add, remove, copy, move, list.

An edit of a collection is staged under its lock, and the staged file replaces
it (see :mod:`metacooler.io.staging`).  An edit that removes or replaces an
entry writes the collection anew without it, so that no byte of the entry is
left in the file, as a deletion would leave them, as space the file no longer
uses; one that only adds an entry writes it to the staged file as it is, as it
frees nothing.
"""

from __future__ import annotations

import contextlib
import logging
import os
from collections.abc import Generator, Sequence
from pathlib import Path

import h5py

from metacooler.io.staging import (
    check_unchanged,
    copy_fresh,
    lock,
    staged_inplace,
    writing_output,
)
from metacooler.schema import (
    MMETACOOLER_FORMAT,
    MMETACOOLER_FORMAT_VERSION,
    list_entry_names,
)

logger = logging.getLogger("metacooler")


def init_mmetacool_attrs(f: h5py.File) -> None:
    """Initialise an open HDF5 file as an empty ``.mmetacool`` collection.

    Sets ``format`` to ``HDF5::MMetaCooler`` and ``format-version`` to the
    current :data:`~metacooler.schema.MMETACOOLER_FORMAT_VERSION`, and
    creates the top-level ``/entries`` group.  Both are required by
    :func:`metacooler.schema.is_mmetacooler`, so a file initialised through
    this function is a valid (empty) mmetacool.

    Args:
        f: Open ``h5py.File`` in write or append mode.  Attributes are
            written directly to the file root (``f.attrs``).
    """
    f.attrs["format"] = MMETACOOLER_FORMAT
    f.attrs["format-version"] = MMETACOOLER_FORMAT_VERSION
    f.require_group("entries")


#: Deprecated private alias kept so existing importers keep working.
_init_mmetacool_attrs = init_mmetacool_attrs


def _require_mmetacool(path: Path) -> Path:
    """Check that *path* is an existing, valid ``.mmetacool`` file.

    Every mutating helper below opens its target in HDF5 append mode, which
    happily *creates* a missing file — leaving behind a stray file that has
    none of the mmetacool attributes and that
    :func:`metacooler.schema.is_mmetacooler` then rejects.  This guard is
    called first so a bad path fails cleanly instead.

    Args:
        path: Path to the ``.mmetacool`` file to check.

    Returns:
        The path as a :class:`pathlib.Path`.

    Raises:
        FileNotFoundError: If *path* does not exist.
        ValueError: If *path* exists but is not a valid mmetacool file.
    """
    from metacooler.schema import is_mmetacooler

    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(
            f"mmetacool file not found: {path}. "
            "Create it first (e.g. with create_mmetacool() or 'metacooler stack')."
        )
    if not is_mmetacooler(path):
        raise ValueError(
            f"Not a valid .mmetacool file: {path} (expected format attribute "
            f"{MMETACOOLER_FORMAT!r} and a top-level 'entries' group)."
        )
    return path


def _check_entry_name(name: str) -> str:
    """Refuse an entry name HDF5 would read as a path.

    ``--names x/y`` used to create ``/entries/x/y``: a nested group that
    ``list_metacoolers`` reports as an entry named ``x``, which is no map at
    all, while the command exited 0.

    Args:
        name: Proposed entry name.

    Returns:
        *name*, unchanged.

    Raises:
        ValueError: If *name* is empty, ``.``/``..``, or contains ``/``.
    """
    if not name or name in (".", "..") or "/" in name:
        raise ValueError(
            f"Invalid entry name {name!r}: entry names must be non-empty, "
            "contain no '/', and not be '.' or '..'."
        )
    return name


def _copy_map(src: h5py.Group, dst_parent: h5py.Group, name: str) -> None:
    """Copy one validated map into *dst_parent* as *name*.

    The ``/chroms`` link is rewritten to the relative ``contigs`` afterwards: an
    absolute ``/contigs`` (legal in a standalone file written by another tool)
    is copied verbatim and then dangles inside ``/entries/<name>``.

    Args:
        src: Group holding the source map (a file root or an entry).
        dst_parent: Destination ``entries`` group.
        name: Entry name, already checked.
    """
    src.file.copy(src, dst_parent, name=name)
    entry = dst_parent[name]
    if "chroms" in entry or entry.get("chroms", getlink=True) is not None:
        del entry["chroms"]
    entry["chroms"] = h5py.SoftLink("contigs")


def _require_metacool_source(uri: str) -> None:
    """Validate a source map before it is copied into a collection.

    A plain ``.cool``, or a whole ``.mmetacool``, used to be copied in as an
    "entry" with exit status 0, for ``check`` to report afterwards that
    cooler could not open it.

    Args:
        uri: ``file.metacool`` or ``file.mmetacool::entries/<name>``.

    Raises:
        MetaCoolerFormatError: If *uri* is not a valid metacool map.
    """
    from metacooler.schema import validate

    validate(uri)


def create_mmetacool(
    output: Path,
    entries: dict[str, Path],
    force: bool = False,
) -> None:
    """Create a new ``.mmetacool`` file from a dict of ``{name: metacool_path}``.

    Each entry is a full metacooler stored as an HDF5 group under
    ``/entries/<name>``.

    Args:
        output: Destination path for the ``.mmetacool`` file.
        entries: Mapping of entry names to ``.metacool`` file paths.
        force: If ``True``, overwrite an existing output file.

    Without *force*, the file is created exclusively: one another writer
    created meanwhile is refused, never truncated.  A symbolic link at
    *output* is replaced (with *force*), never written through.

    Raises:
        FileExistsError: If *output* already exists (a symbolic link included)
            and *force* is ``False``.
        FileNotFoundError: If any source metacool file does not exist.
    """
    output = Path(output)
    if os.path.lexists(output) and not force:
        raise FileExistsError(
            f"Output file already exists: {output}. Pass force=True to overwrite."
        )
    for name, src in entries.items():
        _check_entry_name(name)
        if not Path(src).exists():
            raise FileNotFoundError(f"Source file not found for entry {name!r}: {src}")
        _require_metacool_source(str(src))

    with (
        writing_output(output, force=force),
        h5py.File(output, "w" if force else "w-") as dst,
    ):
        init_mmetacool_attrs(dst)
        for name, src in entries.items():
            logger.info("Adding entry %r from %s", name, src)
            with h5py.File(src, "r") as src_f:
                _copy_map(src_f["/"], dst["entries"], name)

    logger.info("Created mmetacool with %d entries: %s", len(entries), output)


def add_entry(
    mmetacool: Path,
    name: str,
    metacool: Path,
    overwrite: bool = False,
) -> None:
    """Add a metacooler entry to an existing ``.mmetacool`` file.

    Args:
        mmetacool: Path to the ``.mmetacool`` file.
        name: Name for the new entry (stored under ``/entries/<name>``).
        metacool: Path to the source ``.metacool`` file.
        overwrite: If True, replace an existing entry with the same name.

    Raises:
        FileNotFoundError: If *metacool* or *mmetacool* does not exist.
        ValueError: If *mmetacool* is not a valid mmetacool file.
        KeyError: If *name* already exists and *overwrite* is False.
    """
    from metacooler.api import MetaCooler

    _check_entry_name(name)
    if not Path(metacool).exists():
        raise FileNotFoundError(f"Source file not found: {metacool}")
    _require_metacool_source(str(metacool))
    mmetacool = _require_mmetacool(mmetacool)

    source = MetaCooler(metacool)
    with lock(mmetacool):
        if name in list_entry_names(mmetacool) and not overwrite:
            raise KeyError(
                f"Entry {name!r} already exists. Use overwrite=True to replace."
            )
        with (
            _staged_for(mmetacool, name, [f"entries/{name}"]) as staged,
            h5py.File(staged, "a") as dst,
        ):
            with h5py.File(metacool, "r") as src_f:
                _copy_map(src_f["/"], dst.require_group("entries"), name)
            # The source copied is the source checked (MapChangedError otherwise).
            check_unchanged(source)
    logger.info("Added entry %r to %s", name, mmetacool)


@contextlib.contextmanager
def _staged_for(
    mmetacool: Path, name: str, validate_groups: Sequence[str]
) -> Generator[Path, None, None]:
    """Stage *mmetacool*, whose lock this thread holds, for a write of its entry
    *name* (see :func:`metacooler.io.staging.staged_inplace`): written anew
    without the entry when it has one, which the write replaces, so that no
    byte of it is left in the file, as a deletion would leave them, as space
    the file no longer uses; as it is otherwise, as an entry added frees
    nothing (and the staged file of an edit session is then written itself,
    not copied)."""
    replaced = name in list_entry_names(mmetacool)
    with staged_inplace(
        mmetacool, copy=not replaced, validate_groups=validate_groups
    ) as staged:
        if replaced:
            copy_fresh(mmetacool, staged, without=[f"entries/{name}"])
        yield staged


def remove_entry(mmetacool: Path, name: str) -> None:
    """Remove an entry from an ``.mmetacool`` file.

    Args:
        mmetacool: Path to the ``.mmetacool`` file.
        name: Name of the entry to remove.

    Raises:
        FileNotFoundError: If *mmetacool* does not exist.
        ValueError: If *mmetacool* is not a valid mmetacool file.
        KeyError: If *name* does not exist.
    """
    mmetacool = _require_mmetacool(mmetacool)
    with lock(mmetacool):
        if name not in list_entry_names(mmetacool):
            raise KeyError(f"Entry {name!r} not found in {mmetacool}")
        # The other entries are copied as they are: nothing to validate anew.
        with staged_inplace(mmetacool, copy=False, validate_groups=[]) as staged:
            copy_fresh(mmetacool, staged, without=[f"entries/{name}"])
    logger.info("Removed entry %r from %s", name, mmetacool)


def copy_entry(
    mmetacool: Path,
    src: str,
    dst: str,
    overwrite: bool = False,
) -> None:
    """Copy an entry within the same ``.mmetacool`` file.

    Args:
        mmetacool: Path to the ``.mmetacool`` file.
        src: Source entry name.
        dst: Destination entry name.
        overwrite: If True, replace an existing destination entry.

    Raises:
        FileNotFoundError: If *mmetacool* does not exist.
        KeyError: If *src* does not exist or *dst* exists and *overwrite* is False.
        ValueError: If *src* and *dst* are the same, or *mmetacool* is not a
            valid mmetacool file.
    """
    _check_entry_name(dst)
    if src == dst:
        raise ValueError("Source and destination cannot be the same.")
    mmetacool = _require_mmetacool(mmetacool)

    with lock(mmetacool):
        _check_source_and_destination(mmetacool, src, dst, overwrite)
        with (
            _staged_for(mmetacool, dst, [f"entries/{dst}"]) as staged,
            h5py.File(staged, "a") as f,
        ):
            grp = f["entries"]
            _copy_map(grp[src], grp, dst)
    logger.info("Copied entry %r → %r in %s", src, dst, mmetacool)


def _check_source_and_destination(
    mmetacool: Path, src: str, dst: str, overwrite: bool
) -> None:
    """Refuse a copy or a move of the entry *src* of *mmetacool* to *dst* when
    *src* is not one of its entries, or *dst* is and *overwrite* is False.

    Raises:
        KeyError: If so.
    """
    names = list_entry_names(mmetacool)
    if src not in names:
        raise KeyError(f"Source entry {src!r} not found.")
    if dst in names and not overwrite:
        raise KeyError(f"Destination entry {dst!r} already exists. Use overwrite=True.")


def move_entry(
    mmetacool: Path,
    src: str,
    dst: str,
    overwrite: bool = False,
) -> None:
    """Move (rename) an entry within the same ``.mmetacool`` file.

    An HDF5 link rename (:meth:`h5py.Group.move`) in a staged copy of the
    collection, which replaces it, under its lock (see
    :mod:`metacooler.io.staging`): the collection is copied once, fresh, as
    by every in-place edit, so a failure leaves it as it was, and an entry it
    replaces is left out of the copy.

    Args:
        mmetacool: Path to the ``.mmetacool`` file.
        src: Source entry name.
        dst: Destination entry name.
        overwrite: If True, replace an existing destination entry.

    Raises:
        FileNotFoundError: If *mmetacool* does not exist.
        KeyError: If *src* does not exist or *dst* exists and *overwrite* is False.
        ValueError: If *src* and *dst* are the same, or *mmetacool* is not a
            valid mmetacool file.
    """
    _check_entry_name(dst)
    if src == dst:
        raise ValueError("Source and destination cannot be the same.")
    mmetacool = _require_mmetacool(mmetacool)

    with lock(mmetacool):
        _check_source_and_destination(mmetacool, src, dst, overwrite)
        with (
            _staged_for(mmetacool, dst, [f"entries/{dst}"]) as staged,
            h5py.File(staged, "a") as f,
        ):
            f["entries"].move(src, dst)
    logger.info("Moved entry %r → %r in %s", src, dst, mmetacool)


def list_entries(mmetacool: Path) -> list[str]:
    """List all entry names in an ``.mmetacool`` file.

    Both this and :func:`metacooler.schema.list_metacoolers` are thin
    conventions over the single scan in
    :func:`metacooler.schema.list_entry_names`: this one yields bare entry
    names (``"sample1"``), that one yields URI-ready group paths
    (``"/entries/sample1"``).

    Args:
        mmetacool: Path to the ``.mmetacool`` file.

    Returns:
        A list of entry names (keys under ``/entries``), or an empty list if
        the file has no ``entries`` group.
    """
    return list_entry_names(mmetacool)


def copy_entry_cross_file(
    src_file: Path,
    src_name: str,
    dst_file: Path,
    dst_name: str,
    overwrite: bool = False,
) -> None:
    """Copy an entry from one ``.mmetacool`` file to another.

    Args:
        src_file: Source ``.mmetacool`` file path.
        src_name: Entry name in the source file.
        dst_file: Destination ``.mmetacool`` file path.
        dst_name: Entry name in the destination file.
        overwrite: If True, replace an existing destination entry.

    Raises:
        FileNotFoundError: If *src_file* or *dst_file* does not exist.
        KeyError: If source entry does not exist or destination exists
            and *overwrite* is False.
        ValueError: If source and destination resolve to the same file, or
            either is not a valid mmetacool file.
    """
    _check_entry_name(dst_name)
    if Path(src_file).resolve() == Path(dst_file).resolve():
        raise ValueError(
            f"Source and destination are the same file: {src_file}. "
            "Use rename_entry() to rename entries within a file."
        )
    from metacooler.api import MetaCooler

    src_file = _require_mmetacool(src_file)
    dst_file = _require_mmetacool(dst_file)
    if src_name not in list_entry_names(src_file):
        raise KeyError(f"Source entry {src_name!r} not found in {src_file}")
    source = MetaCooler(f"{src_file}::entries/{src_name}")
    with lock(dst_file):
        if dst_name in list_entry_names(dst_file) and not overwrite:
            raise KeyError(
                f"Destination entry {dst_name!r} already exists in {dst_file}."
            )
        with (
            _staged_for(dst_file, dst_name, [f"entries/{dst_name}"]) as staged,
            h5py.File(src_file, "r") as sf,
            h5py.File(staged, "a") as df,
        ):
            grp = df.require_group("entries")
            _copy_map(sf[f"entries/{src_name}"], grp, dst_name)
            # The source copied is the source checked (MapChangedError otherwise).
            check_unchanged(source)

    logger.info("Copied %s::%s → %s::%s", src_file, src_name, dst_file, dst_name)
