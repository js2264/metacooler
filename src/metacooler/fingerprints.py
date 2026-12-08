"""Genome fingerprints: which contigs the values of a genome describe.

A row of ``/genomes`` holds values computed from the genome's contigs -- a
completeness, a taxonomy, the contact tallies of the QC block -- which hold
only as long as the genome holds the same contigs. Its *fingerprint* names
that set of contigs: the XOR, over the genome's contigs, of the first eight
bytes of the SHA-256 of the contig's name (UTF-8), read as a little-endian
unsigned 64-bit integer; ``0`` for a genome without contigs.

A function of the set alone: the order the contigs are stored in, which a
re-grouping changes, does not matter, and moving one contig changes the
fingerprint of both genomes it moves between. It is no cryptographic
commitment, only a check that two sets of contigs are the same: two
different sets share a fingerprint with a chance of one in 2**64.

Every metacooler writer of ``/genomes`` stores the fingerprint of each genome
(``/genomes/fingerprint``, see docs/format.md#fingerprints) next to the values
it writes for it, and a reader compares it with the fingerprint of the
genome's contigs as ``/contigs`` assigns them: a row whose fingerprint differs
was computed for other contigs, and its values are not shown
(:attr:`metacooler.MetaCooler.stale_genomes`).
"""

from __future__ import annotations

import hashlib
from collections.abc import Iterable

import numpy as np

#: Bytes of a name's SHA-256 a contig's hash keeps.
_HASH_BYTES = 8


def contig_hashes(names: Iterable[str | bytes]) -> np.ndarray:
    """The hash of each contig, from its name: the first eight bytes of the
    SHA-256 of the name (UTF-8), as a little-endian ``uint64``.

    Args:
        names: Contig names, as text or as the bytes a map stores.

    Returns:
        One ``uint64`` per name, in order.
    """
    if isinstance(names, np.ndarray):
        names = names.tolist()
    raw = b"".join(
        hashlib.sha256(
            name if isinstance(name, bytes) else str(name).encode("utf-8")
        ).digest()[:_HASH_BYTES]
        for name in names
    )
    return np.frombuffer(raw, dtype="<u8").astype(np.uint64)


def genome_fingerprints(
    names: Iterable[str | bytes], genome_ids: Iterable[int], n_genomes: int
) -> np.ndarray:
    """The fingerprint of each genome: the XOR of the hashes of its contigs
    (:func:`contig_hashes`), ``0`` for a genome without contigs.

    Args:
        names: The contig names, row by row, as ``/contigs/name`` holds them.
        genome_ids: The genome of each contig, as ``/contigs/genome_id``
            holds it.
        n_genomes: How many genomes there are.

    Returns:
        One ``uint64`` per genome, by genome id.

    Raises:
        ValueError: If there are not as many genome ids as names, or one is
            not a genome.
    """
    hashes = contig_hashes(names)
    if not isinstance(genome_ids, np.ndarray):
        genome_ids = list(genome_ids)
    ids: np.ndarray = np.asarray(genome_ids, dtype=np.int64)
    if len(ids) != len(hashes):
        raise ValueError(
            f"{len(hashes)} contig name(s) but {len(ids)} genome id(s): each "
            "contig needs its genome."
        )
    if len(ids) and (ids.min() < 0 or ids.max() >= n_genomes):
        raise ValueError(
            f"A genome id is not one of the {n_genomes} genome(s): the ids run "
            f"from {ids.min()} to {ids.max()}."
        )
    out = np.zeros(n_genomes, dtype=np.uint64)
    np.bitwise_xor.at(out, ids, hashes)
    return out
