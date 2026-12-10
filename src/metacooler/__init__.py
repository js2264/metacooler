"""metacooler: Hi-C contact maps for metagenomes.

Public names are loaded lazily on first access via ``__getattr__`` to keep
import time fast and avoid circular dependencies.  All symbols listed in
``__all__`` are importable directly from ``metacooler``:

.. code-block:: python

    import metacooler
    mc = metacooler.MetaCooler("file.metacool")
    metacooler.from_pairs(...)

Each ``if name == "..."`` branch inside :func:`__getattr__` imports the real
symbol from its submodule and returns it; Python then caches the resolved
attribute on the module object so subsequent accesses skip the lookup.
"""

from metacooler._version import __version__

# For type checkers only.  They type every lazily exported name as what
# __getattr__ returns, `object`, so a call such as `metacooler.from_pairs(...)`
# in client code was "not callable".  The block below names each public symbol
# of __all__ at its source, and never runs: it is NOT a runtime barrel import
# (those stay forbidden -- see __getattr__), so the import time and the lazy
# dispatch are unchanged.  A module constant rather than typing.TYPE_CHECKING,
# which type checkers honour all the same: importing typing alone would make
# `import metacooler` several times slower.
TYPE_CHECKING = False
if TYPE_CHECKING:
    from metacooler.api import MetaCooler
    from metacooler.dendrogram import Dendrogram
    from metacooler.fingerprints import genome_fingerprints
    from metacooler.io.annotate import annotate
    from metacooler.io.clusters import drop_clusters, write_clusters
    from metacooler.io.collect import collect
    from metacooler.io.create import from_cool, from_pairs
    from metacooler.io.dendrograms import drop_dendrograms, write_dendrograms
    from metacooler.io.dump import dump_table
    from metacooler.io.extract import extract
    from metacooler.io.fasta import write_fasta
    from metacooler.io.flatten import flatten
    from metacooler.io.links import drop_links, write_links
    from metacooler.io.markers import Markers, drop_markers, write_markers
    from metacooler.io.merge import merge
    from metacooler.io.mmetacool import (
        add_entry,
        copy_entry,
        copy_entry_cross_file,
        create_mmetacool,
        list_entries,
        move_entry,
        remove_entry,
    )
    from metacooler.io.network import network
    from metacooler.io.reassign import reassign
    from metacooler.io.report import read_report, write_report
    from metacooler.io.scaffolds import (
        Scaffolds,
        drop_scaffolds,
        export_scaffolds,
        read_agp,
        write_scaffolds,
    )
    from metacooler.io.sequences import (
        Sequences,
        check_assembly,
        drop_sequences,
        export_sequences,
        write_sequences,
    )
    from metacooler.io.staging import (
        MapChangedError,
        MapLockedError,
        MapLockError,
        lock,
        staged_edit,
    )
    from metacooler.io.taxonomy import drop_taxonomy, read_lineages, write_taxonomy
    from metacooler.io.weights import read_weights, store_weights
    from metacooler.ops.aggregate import aggregate
    from metacooler.ops.binnify import binnify
    from metacooler.ops.dendrogram import compute_dendrograms
    from metacooler.ops.normalize import (
        normalize_hiczin,
        normalize_ice,
        normalize_normcc,
    )
    from metacooler.ops.ps import contact_probability, plot_ps
    from metacooler.ops.qc import qc as contact_qc
    from metacooler.ops.zoomify import zoomify
    from metacooler.schema import (
        CheckResult,
        check,
        is_metacooler,
        is_mmetacooler,
        validate,
        validate_mmetacooler,
    )
    from metacooler.uri import parse_uri

__all__ = [  # noqa: RUF022 - grouped by subject, as its comments say
    "__version__",
    "MetaCooler",
    # creation
    "from_pairs",
    "from_cool",
    "collect",
    # transforms and readers
    "reassign",
    "annotate",
    "write_clusters",
    "drop_clusters",
    # hierarchical clustering (dendrograms stored in /dendrograms)
    "compute_dendrograms",
    "write_dendrograms",
    "drop_dendrograms",
    "Dendrogram",
    # links between units of a map (sets stored in /links)
    "write_links",
    "drop_links",
    # the scaffolds of the genomes (stored in /scaffolds)
    "write_scaffolds",
    "drop_scaffolds",
    "export_scaffolds",
    "read_agp",
    "Scaffolds",
    # the marker genes found on the contigs (stored in /markers)
    "write_markers",
    "drop_markers",
    "Markers",
    # the sequences of the contigs (stored in /sequences)
    "write_sequences",
    "drop_sequences",
    "export_sequences",
    "check_assembly",
    "Sequences",
    # the lineages of the genomes (stored in /taxonomy)
    "write_taxonomy",
    "drop_taxonomy",
    "read_lineages",
    "extract",
    "write_fasta",
    "flatten",
    "merge",
    "binnify",
    "zoomify",
    "aggregate",
    "network",
    "dump_table",
    # normalization (weights stored in /bins)
    "normalize_ice",
    "normalize_normcc",
    "normalize_hiczin",
    "store_weights",
    "read_weights",
    # quality control
    # Spelled ``contact_qc``, not ``qc``: ``metacooler.qc`` is the tally engine
    # *module*, and importing it anywhere (``io.create`` does, at import time)
    # binds that name on the package — which would shadow a lazily-exported
    # function of the same name, making ``metacooler.qc`` mean different things
    # depending on what had been imported first.
    "contact_qc",
    "contact_probability",
    "plot_ps",
    # the report of a map
    "write_report",
    "read_report",
    # format
    "genome_fingerprints",
    "is_metacooler",
    "is_mmetacooler",
    "validate",
    "validate_mmetacooler",
    "check",
    "CheckResult",
    "parse_uri",
    # in-place writes
    "lock",
    "staged_edit",
    "MapLockError",
    "MapLockedError",
    "MapChangedError",
    # mmetacool collections
    "create_mmetacool",
    "add_entry",
    "remove_entry",
    "copy_entry",
    "move_entry",
    "list_entries",
    "copy_entry_cross_file",
]


def __getattr__(name: str) -> object:
    """Lazily import public symbols from their submodules on first access.

    Args:
        name: Attribute name requested from the ``metacooler`` package.

    Returns:
        The resolved symbol from its source submodule.

    Raises:
        AttributeError: If *name* is not a recognised public attribute.
    """
    if name == "MetaCooler":
        from metacooler.api import MetaCooler as _MetaCooler

        return _MetaCooler
    if name == "from_pairs":
        from metacooler.io.create import from_pairs as _from_pairs

        return _from_pairs
    if name == "reassign":
        from metacooler.io.reassign import reassign as _reassign

        return _reassign
    if name == "write_clusters":
        from metacooler.io.clusters import write_clusters as _write_clusters

        return _write_clusters
    if name == "drop_clusters":
        from metacooler.io.clusters import drop_clusters as _drop_clusters

        return _drop_clusters
    if name == "compute_dendrograms":
        from metacooler.ops.dendrogram import (
            compute_dendrograms as _compute_dendrograms,
        )

        return _compute_dendrograms
    if name == "write_dendrograms":
        from metacooler.io.dendrograms import write_dendrograms as _write_dendrograms

        return _write_dendrograms
    if name == "drop_dendrograms":
        from metacooler.io.dendrograms import drop_dendrograms as _drop_dendrograms

        return _drop_dendrograms
    if name == "Dendrogram":
        from metacooler.dendrogram import Dendrogram as _Dendrogram

        return _Dendrogram
    if name == "write_links":
        from metacooler.io.links import write_links as _write_links

        return _write_links
    if name == "drop_links":
        from metacooler.io.links import drop_links as _drop_links

        return _drop_links
    if name == "write_scaffolds":
        from metacooler.io.scaffolds import write_scaffolds as _write_scaffolds

        return _write_scaffolds
    if name == "drop_scaffolds":
        from metacooler.io.scaffolds import drop_scaffolds as _drop_scaffolds

        return _drop_scaffolds
    if name == "export_scaffolds":
        from metacooler.io.scaffolds import export_scaffolds as _export_scaffolds

        return _export_scaffolds
    if name == "read_agp":
        from metacooler.io.scaffolds import read_agp as _read_agp

        return _read_agp
    if name == "Scaffolds":
        from metacooler.io.scaffolds import Scaffolds as _Scaffolds

        return _Scaffolds
    if name == "write_markers":
        from metacooler.io.markers import write_markers as _write_markers

        return _write_markers
    if name == "drop_markers":
        from metacooler.io.markers import drop_markers as _drop_markers

        return _drop_markers
    if name == "Markers":
        from metacooler.io.markers import Markers as _Markers

        return _Markers
    if name == "write_sequences":
        from metacooler.io.sequences import write_sequences as _write_sequences

        return _write_sequences
    if name == "drop_sequences":
        from metacooler.io.sequences import drop_sequences as _drop_sequences

        return _drop_sequences
    if name == "export_sequences":
        from metacooler.io.sequences import export_sequences as _export_sequences

        return _export_sequences
    if name == "check_assembly":
        from metacooler.io.sequences import check_assembly as _check_assembly

        return _check_assembly
    if name == "Sequences":
        from metacooler.io.sequences import Sequences as _Sequences

        return _Sequences
    if name == "write_taxonomy":
        from metacooler.io.taxonomy import write_taxonomy as _write_taxonomy

        return _write_taxonomy
    if name == "drop_taxonomy":
        from metacooler.io.taxonomy import drop_taxonomy as _drop_taxonomy

        return _drop_taxonomy
    if name == "read_lineages":
        from metacooler.io.taxonomy import read_lineages as _read_lineages

        return _read_lineages
    if name == "annotate":
        from metacooler.io.annotate import annotate as _annotate

        return _annotate
    if name == "from_cool":
        from metacooler.io.create import from_cool as _from_cool

        return _from_cool
    if name == "collect":
        from metacooler.io.collect import collect as _collect

        return _collect
    if name == "extract":
        from metacooler.io.extract import extract as _extract

        return _extract
    if name == "write_report":
        from metacooler.io.report import write_report as _write_report

        return _write_report
    if name == "read_report":
        from metacooler.io.report import read_report as _read_report

        return _read_report
    if name == "write_fasta":
        from metacooler.io.fasta import write_fasta as _write_fasta

        return _write_fasta
    if name == "flatten":
        from metacooler.io.flatten import flatten as _flatten

        return _flatten
    if name == "merge":
        from metacooler.io.merge import merge as _merge

        return _merge
    if name == "network":
        from metacooler.io.network import network as _network

        return _network
    if name == "dump_table":
        from metacooler.io.dump import dump_table as _dump_table

        return _dump_table
    if name == "binnify":
        from metacooler.ops.binnify import binnify as _binnify

        return _binnify
    if name == "zoomify":
        from metacooler.ops.zoomify import zoomify as _zoomify

        return _zoomify
    if name == "aggregate":
        from metacooler.ops.aggregate import aggregate as _aggregate

        return _aggregate
    if name == "normalize_ice":
        from metacooler.ops.normalize import normalize_ice as _normalize_ice

        return _normalize_ice
    if name == "normalize_normcc":
        from metacooler.ops.normalize import normalize_normcc as _normalize_normcc

        return _normalize_normcc
    if name == "normalize_hiczin":
        from metacooler.ops.normalize import normalize_hiczin as _normalize_hiczin

        return _normalize_hiczin
    if name == "store_weights":
        from metacooler.io.weights import store_weights as _store_weights

        return _store_weights
    if name == "read_weights":
        from metacooler.io.weights import read_weights as _read_weights

        return _read_weights
    if name == "contact_qc":
        from metacooler.ops.qc import qc as _qc

        return _qc
    if name == "contact_probability":
        from metacooler.ops.ps import contact_probability as _contact_probability

        return _contact_probability
    if name == "plot_ps":
        from metacooler.ops.ps import plot_ps as _plot_ps

        return _plot_ps
    if name == "genome_fingerprints":
        from metacooler.fingerprints import (
            genome_fingerprints as _genome_fingerprints,
        )

        return _genome_fingerprints
    if name == "validate":
        from metacooler.schema import validate as _validate

        return _validate
    if name == "validate_mmetacooler":
        from metacooler.schema import validate_mmetacooler as _validate_mmetacooler

        return _validate_mmetacooler
    if name == "check":
        from metacooler.schema import check as _check

        return _check
    if name == "CheckResult":
        from metacooler.schema import CheckResult as _CheckResult

        return _CheckResult
    if name == "is_metacooler":
        from metacooler.schema import is_metacooler as _is_metacooler

        return _is_metacooler
    if name == "is_mmetacooler":
        from metacooler.schema import is_mmetacooler as _is_mmetacooler

        return _is_mmetacooler
    if name == "parse_uri":
        from metacooler.uri import parse_uri as _parse_uri

        return _parse_uri
    if name == "create_mmetacool":
        from metacooler.io.mmetacool import create_mmetacool as _create_mmetacool

        return _create_mmetacool
    if name == "add_entry":
        from metacooler.io.mmetacool import add_entry as _add_entry

        return _add_entry
    if name == "remove_entry":
        from metacooler.io.mmetacool import remove_entry as _remove_entry

        return _remove_entry
    if name == "copy_entry":
        from metacooler.io.mmetacool import copy_entry as _copy_entry

        return _copy_entry
    if name == "move_entry":
        from metacooler.io.mmetacool import move_entry as _move_entry

        return _move_entry
    if name == "list_entries":
        from metacooler.io.mmetacool import list_entries as _list_entries

        return _list_entries
    if name == "copy_entry_cross_file":
        from metacooler.io.mmetacool import (
            copy_entry_cross_file as _copy_entry_cross_file,
        )

        return _copy_entry_cross_file
    if name == "lock":
        from metacooler.io.staging import lock as _lock

        return _lock
    if name == "staged_edit":
        from metacooler.io.staging import staged_edit as _staged_edit

        return _staged_edit
    if name == "MapLockError":
        from metacooler.io.staging import MapLockError as _MapLockError

        return _MapLockError
    if name == "MapLockedError":
        from metacooler.io.staging import MapLockedError as _MapLockedError

        return _MapLockedError
    if name == "MapChangedError":
        from metacooler.io.staging import MapChangedError as _MapChangedError

        return _MapChangedError
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
