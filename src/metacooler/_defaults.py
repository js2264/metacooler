"""The defaults the command line shows in its help.

A command reads them as its module is imported, to build its options, and
``metacooler --help`` imports every command's module: here, in a module that
imports nothing, they cost none of numpy, pandas, h5py and cooler, whose
imports made every help page wait half a second (``tests/test_cli_imports.py``
keeps them out). Each is re-exported where it belongs, the name to use
anywhere but in :mod:`metacooler.cli`: :data:`metacooler.schema.DEFAULT_CHUNKSIZE`,
``metacooler.schema.Layout`` and :data:`metacooler.schema.LAYOUT_CHOICES`,
:data:`metacooler.qc.DEFAULT_DISTANCE_THRESHOLD` and
:data:`metacooler.qc.PAIRS_DISTANCE_THRESHOLD`, and
:data:`metacooler.ps.DEFAULT_BINS_PER_DECADE`.
"""

from __future__ import annotations

from typing import Literal

# Rows (pixels, or pairs on the ``create`` path) handled per chunk by every
# streaming operation.  High on purpose: any writer that hands cooler an
# unordered chunk stream pays a fresh ``cooler.create`` call *per chunk* plus
# one per merge pass, and that call's cost scales with contig count -- on a
# metagenome it dominates everything else (docs/internals.md#write-cooler).
# Chunk count, not chunk size, is what makes a metagenomic run intractable, so
# the default favours few large chunks.  The cost is peak memory: roughly 24
# bytes per buffered pixel, so ~1.2 GB at this size.  Lower it on a
# memory-capped host.
DEFAULT_CHUNKSIZE = 50_000_000

# The ``--layout`` vocabulary of ``reassign``: the two orderings it can lay a
# file out with, plus the two policy words that choose between re-ordering and
# leaving the rows alone.
Layout = Literal["auto", "keep", "genome-then-alpha", "genome-then-length"]
LAYOUT_CHOICES: tuple[str, ...] = (
    "auto",
    "keep",
    "genome-then-alpha",
    "genome-then-length",
)

# The distance that splits the intra-contig contacts of a QC tally into
# short- and long-range (``distance >= threshold``); its default depends on
# what the distances are measured between, hence two constants (see
# :mod:`metacooler.qc`).
#
# Default split of a tally measured between bin midpoints (``source="pixels"``):
# ``create cool``, ``collect``, ``qc``, and ``reassign`` when it recomputes a
# block that records no threshold.  10 kb is the convention in the metaHi-C
# literature: below it the signal is dominated by the polymer's local contacts
# (and by undigested/religated fragments), above it by genuine long-range 3D
# proximity.  Two neighbouring bins are a bin size apart, so such a split only
# means something above the bin size (see
# :meth:`metacooler.qc.ContactQC.warn_if_split_within_bin`).
DEFAULT_DISTANCE_THRESHOLD = 10_000

# Default split of a tally measured on read positions (``source="pairs"``):
# ``create pairs``, and :func:`metacooler.io.create.from_pairs` as hicstuff
# calls it.  1001 bp makes ``intra_contig_long`` exactly the pairs MetaTOR's
# ``mge`` step counts within a contig, those more than 1 kb apart
# (``abs(pos1 - pos2) > 1000``), so a map tallied from pairs serves it as the
# pairs themselves did; 10 kb, this default before 0.4.0, left nothing
# long-range in the short contigs a metagenome is mostly made of -- the mobile
# elements MetaTOR clusters among them.  Read positions resolve any distance,
# so this split holds at every bin size; between bin midpoints, 1001 bp would
# leave little but the diagonal short-range on a map binned at 1001 bp or more,
# which is why the pixel tallies keep 10 kb.
PAIRS_DISTANCE_THRESHOLD = 1001

# Distance bins per decade of a P(s) curve when the caller does not say.  Ten
# is the usual resolution for a log-log P(s): fine enough to see the shoulder
# where short-range polymer contacts give way to genuine 3D signal, coarse
# enough that a shallow library still has counts in every bin.
DEFAULT_BINS_PER_DECADE = 10
