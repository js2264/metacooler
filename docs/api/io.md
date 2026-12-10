# I/O functions

Functions that read and write metacooler files. All of the entry points below
are re-exported at the top level, so `metacooler.from_pairs(...)` and
`metacooler.io.create.from_pairs(...)` are equivalent:

| Top-level name | Defined in |
|----------------|------------|
| `from_pairs`, `from_cool` | `metacooler.io.create` |
| `collect` | `metacooler.io.collect` |
| `reassign` | `metacooler.io.reassign` |
| `annotate` | `metacooler.io.annotate` |
| `extract` | `metacooler.io.extract` |
| `flatten` | `metacooler.io.flatten` |
| `merge` | `metacooler.io.merge` |
| `network` | `metacooler.io.network` |
| `dump_table` | `metacooler.io.dump` |
| `write_dendrograms`, `drop_dendrograms` | `metacooler.io.dendrograms` |
| `write_links`, `drop_links` | `metacooler.io.links` |
| `write_scaffolds`, `drop_scaffolds`, `export_scaffolds`, `read_agp` | `metacooler.io.scaffolds` |
| `write_markers`, `drop_markers`, `Markers` | `metacooler.io.markers` |
| `write_taxonomy`, `drop_taxonomy`, `read_lineages` | `metacooler.io.taxonomy` |
| `write_sequences`, `drop_sequences`, `check_assembly`, `Sequences` | `metacooler.io.sequences` |
| `export_sequences` | `metacooler.io.export` |
| `create_mmetacool`, `add_entry`, `remove_entry`, `copy_entry`, `copy_entry_cross_file`, `move_entry`, `list_entries` | `metacooler.io.mmetacool` |
| `is_metacooler`, `is_mmetacooler`, `validate`, `validate_mmetacooler` | `metacooler.schema` |
| `parse_uri` | `metacooler.uri` |

`extract`, `flatten`, `merge`, `network`, `dump_table`, `validate`, and
`validate_mmetacooler` were previously reachable only through their submodules.

Note that `network` and `dump_table` name their output parameter `out`, not
`output`.

## In-place writes { #in-place }

`annotate(inplace=True)`, `reassign(inplace=True)`, `store_weights`,
`write_clusters`, `drop_clusters`, `contact_qc(store=True)`, the
`normalize_*` functions, `write_dendrograms`, `drop_dendrograms`,
`compute_dendrograms` (unless `store=False`), `write_links`, `drop_links`,
`write_scaffolds`, `drop_scaffolds`, `write_markers`, `drop_markers`,
`write_taxonomy`, `drop_taxonomy`, `write_sequences`, `drop_sequences` and the
entry functions edit a
file through a staged
copy, under its lock taken before their first read, and replace it once the
copy validates (see [In-place writes](../format.md#in-place-writes)). A caller
that computes from a map and writes it holds the lock from before its read to
after its last write, and hands the map it read to `store_weights`:

```python
import metacooler

# MapLockedError if another process or thread writes it
with metacooler.lock("sample.metacool"):
    mc = metacooler.MetaCooler("sample.metacool")
    weights = my_weights(mc)
    metacooler.store_weights(
        "sample.metacool", "w", weights, method="tool", depends_on="pixels", source=mc
    )
    metacooler.annotate("sample.metacool", contigs_table="depth.tsv", inplace=True)
```

A `MetaCooler` opened before a replacement refuses to read on
(`metacooler.MapChangedError`): open the map again. Both errors, and
`MapLockError`, are `OSError`s.

Several edits in a row go through one staged copy, validated and renamed once,
with `metacooler.staged_edit` (see [Several edits at once](../cli.md#staged-edit)):

```python
with metacooler.staged_edit("sample.metacool") as staged:
    metacooler.store_weights(staged, "w", weights, method="tool", depends_on="pixels")
    metacooler.annotate(staged, contigs_table="depth.tsv", inplace=True)

# An entry of a collection, edited into a standalone map:
entry = "run.mmetacool::entries/r1"
with metacooler.staged_edit(entry, output="r1.metacool") as staged:
    metacooler.write_clusters(staged, rounds, clusters, members)
```

## A failed write { #keep-partial }

`from_pairs`, `from_cool`, `collect`, `reassign` and `annotate` (the last two
without `inplace`) build their output as `<output>.partial` and move it into
place only once it has validated, so a failed run never leaves a half-written
file at the name asked for, nor touches a file already there. `from_pairs`
stages its `.ps.tsv` table the same way and moves it into place just before the
map, the previous table set aside (as `<name>.ps.tsv.previous`) until the map is
in place and put back if the map cannot be moved. Once the map is in place the
set-aside table is removed; if that fails, it is left where it is, with a
warning, and not put back: the new map and table match, and the run succeeds
unless it was interrupted. Only a process killed during those moves can leave
them half done: the previous table still set aside, or the new table beside the
previous map. Either way, `from_pairs` refuses to start while a
`<name>.ps.tsv.previous` exists, before it reads anything: check which table
matches the map, keep it as `<name>.ps.tsv`, and remove the other (a file of
your own of that name is refused alike: rename it). `reassign`
measures the QC block before it writes anything. What becomes of
`<output>.partial` is `keep_partial`'s choice:

| `keep_partial` | When the write fails |
|----------------|----------------------|
| `True` (default) | The partial file stays, for inspection, and an ERROR line says where. Interrupted with Ctrl-C (`KeyboardInterrupt`), it stays without a word. |
| `False` | The partial file is removed whatever stopped the run, `KeyboardInterrupt` included, and an INFO line says so. For a caller that stages its own output and wants the finished file or nothing. |

A run that fails before its partial file exists has nothing to keep or remove,
and says nothing about one.

```python
import metacooler

try:
    metacooler.reassign(
        "sample.metacool", "bins.tsv", "sample.binned.metacool", keep_partial=False
    )
except Exception:
    ...  # neither sample.binned.metacool nor its .partial exists
```

::: metacooler.io.create
    options:
      heading: "Create metacool files"
      toc_label: "Create metacool files"

::: metacooler.io.collect
    options:
      heading: "Collecting single-genome cool files"
      toc_label: "Collecting single-genome cool files"
      members:
        - collect
        - collected_contig_name
        - CONTIG_NAME_SEPARATOR
        - COLLECT_ORDERINGS

::: metacooler.io.reassign.reassign
    options:
      heading: "Reassigning contigs to genomes"
      toc_label: "Reassigning contigs to genomes"

::: metacooler.io.annotate.annotate
    options:
      heading: "Annotating genomes and contigs"
      toc_label: "Annotating genomes and contigs"

::: metacooler.io.merge.merge
    options:
      heading: "Merging metacool files"
      toc_label: "Merging metacool files"

::: metacooler.io.mmetacool
    options:
      heading: "Metacooler collections"
      toc_label: "Metacooler collections"

::: metacooler.io.staging
    options:
      heading: "Locks and edit sessions"
      toc_label: "Locks and edit sessions"
      members:
        - lock
        - staged_edit
        - MapLockError
        - MapLockedError
        - MapChangedError

::: metacooler.io.extract
    options:
      heading: "Extracting subsets"
      toc_label: "Extracting subsets"

::: metacooler.io.dump
    options:
      heading: "Dumping tables"
      toc_label: "Dumping tables"

::: metacooler.io.flatten
    options:
      heading: "Flattening to a cooler"
      toc_label: "Flattening to a cooler"

::: metacooler.io.network
    options:
      heading: "Exporting network"
      toc_label: "Exporting network"

::: metacooler.io.contigs
    options:
      heading: "Parsing contigs tables"
      toc_label: "Parsing contigs tables"

::: metacooler.io.genomes
    options:
      heading: "Parsing genomes tables"
      toc_label: "Parsing genomes tables"

::: metacooler.io.dendrograms
    options:
      toc_label: "Dendrograms"
      heading: "Dendrograms"
      members:
        - write_dendrograms
        - drop_dendrograms
        - read_dendrograms

`write_dendrograms` and `drop_dendrograms` are re-exported at the top level:
the way another tool stores its own hierarchical clustering of a map's genomes,
or of a genome's contigs, read back with `MetaCooler.dendrograms` (see
[the format](../format.md#dendrograms)).

::: metacooler.io.links
    options:
      toc_label: "Link sets"
      heading: "Link sets"
      members:
        - write_links
        - drop_links

`write_links` and `drop_links` are re-exported at the top level: the way a tool
stores the links it finds between a map's units — genomes, contigs, the
clusters of a clustering round — one named set each, read back with
`MetaCooler.link_sets` and `MetaCooler.links(name)` (see
[the format](../format.md#links)):

```python
import pandas as pd

import metacooler

hosts = pd.DataFrame(
    {
        "source": ["MGE_1", "MGE_1"],  # clusters of the round "mge"
        "target": ["MAG_3", "MAG_7"],  # genomes
        "signal": [120.0, 4.0],
        "host": [True, False],
    }
)
metacooler.write_links(
    "sample.metacool",
    "mge_hosts",
    hosts,
    ends=("clusters/mge", "genomes"),
    depends_on="pixels",
    parameters={"tool": "my-tool", "version": "1.0"},
)
metacooler.MetaCooler("sample.metacool").links("mge_hosts")
```

::: metacooler.io.scaffolds
    options:
      toc_label: "Scaffolds"
      heading: "Scaffolds"
      members:
        - write_scaffolds
        - drop_scaffolds
        - export_scaffolds
        - read_agp
        - Scaffolds

`write_scaffolds`, `drop_scaffolds`, `export_scaffolds`, `read_agp` and
`Scaffolds` are re-exported at the top level: the way a tool stores the
scaffolds it finds of a map's genomes — the pieces of their contigs, in order
and oriented, with the gaps between them —, read back with
`MetaCooler.scaffolds` (see [the format](../format.md#scaffolds)):

```python
import pandas as pd

import metacooler

pieces = pd.DataFrame(
    {
        "scaffold": ["MAG_3_s1", "MAG_3_s1", "MAG_3_s2"],
        "contig": ["c12", "c40", "c7"],  # contigs of MAG_3
        "orientation": [1, -1, 1],  # c40 reverse-complemented
        "gap": [0, 100, 0],  # 100 N between c12 and c40
    }
)
metacooler.write_scaffolds(
    "sample.metacool",
    pieces,
    circular=["MAG_3_s2"],
    depends_on="pixels",
    parameters={"tool": "my-tool scaffold", "version": "1.0"},
)
scaffolds = metacooler.MetaCooler("sample.metacool").scaffolds
scaffolds.genomes  # genome, n_scaffolds, length, n50, largest, n_circular
scaffolds.contigs  # contig, genome, scaffold, rank, orientation
metacooler.export_scaffolds("sample.metacool", agp="sample.agp")
```

A piece is a whole contig unless `start` and `end` (from 0, the end excluded)
cut it; `metacooler.read_agp(path)` reads the pieces of an AGP file in this
form.

::: metacooler.io.markers
    options:
      toc_label: "Marker genes"
      heading: "Marker genes"
      members:
        - write_markers
        - drop_markers
        - Markers

`write_markers`, `drop_markers` and `Markers` are re-exported at the top
level: the way a tool stores the marker genes it finds on a map's contigs,
read back with `MetaCooler.markers`. metacooler computes from them the quality
of every genome, every cluster and any group of contigs each time it is read
(see [the format](../format.md#markers)):

```python
import pandas as pd

import metacooler

sets = pd.DataFrame(
    {
        "set": ["Bact105", "Bact105", "Arch131"],
        "marker": ["TIGR00001", "TIGR00002", "TIGR00003"],
        "weight": [0.8, 1.2, 1.0],
    }
)
hits = pd.DataFrame(
    {
        "contig": ["c12", "c40"],
        "set": ["Bact105", "Bact105"],
        "marker": ["TIGR00001", "TIGR00002"],
        "count": [1, 2],
    }
)
metacooler.write_markers(
    "sample.metacool", sets, hits, parameters={"tool": "my-tool", "version": "1.0"}
)
mc = metacooler.MetaCooler("sample.metacool")
mc.genome_stats()  # n50, ..., completeness, redundancy, ... per genome
mc.group_stats({"bin_1": ["c12", "c40"]})  # any group of contigs
```

::: metacooler.io.taxonomy
    options:
      toc_label: "Taxonomy"
      heading: "Taxonomy"
      members:
        - write_taxonomy
        - drop_taxonomy
        - read_lineages
        - parse_lineage

`write_taxonomy`, `drop_taxonomy` and `read_lineages` are re-exported at the
top level: the way a tool stores the lineage it finds for each genome of a
map, read back with `MetaCooler.taxonomy`. A lineage follows the contigs it
was found for, and is not shown once they change (see
[the format](../format.md#taxonomy)):

```python
import pandas as pd

import metacooler

lineages = pd.DataFrame(
    {
        "genome": ["MAG_3", "MAG_7"],
        "domain": ["Bacteria", "Bacteria"],
        "phylum": ["Bacillota", "Bacteroidota"],
        "genus": ["Bacillus", ""],  # MAG_7 not placed in a genus
    }
)
metacooler.write_taxonomy(
    "sample.metacool", lineages, tool="GTDB-Tk", version="2.4.0", database="R220"
)
# Or from the tool's own tables:
lineages = metacooler.read_lineages(["gtdbtk.bac120.summary.tsv"], "gtdbtk")
metacooler.MetaCooler("sample.metacool").taxonomy  # genome, ranks, tool, ...
```

::: metacooler.io.sequences
    options:
      toc_label: "Sequences"
      heading: "Sequences"
      members:
        - write_sequences
        - drop_sequences
        - check_assembly
        - Sequences

`write_sequences`, `drop_sequences`, `check_assembly` and `Sequences` are
re-exported at the top level: the sequences of a map's contigs, which
`from_pairs(fasta=...)` and `from_cool(fasta=...)` store by default
(`sequences=False` for their md5s alone), read back with
`MetaCooler.sequences`. A map that stores them needs no assembly beside it:
[`export_sequences`](#metacooler.io.export) writes from them (see
[the format](../format.md#sequences)):

```python
import metacooler

metacooler.write_sequences("sample.metacool", "assembly.fa.gz")
sequences = metacooler.MetaCooler("sample.metacool").sequences
sequences.contigs  # contig, length, md5
sequences.fetch(["NODE_12", "NODE_3:0-500"])  # {name: bases}, as the assembly has them
for name, bases in sequences.items():  # every contig, a batch read at a time
    ...
metacooler.check_assembly("sample.metacool", "other.fa")  # contigs of other bases
metacooler.export_sequences("sample.metacool", "assembly.2bit")
metacooler.export_sequences("sample.metacool", "mags", split=True)  # a FASTA per genome
metacooler.drop_sequences("sample.metacool")
```

::: metacooler.io.export
    options:
      heading: "Writing sequences"
      toc_label: "Writing sequences"
      members:
        - export_sequences
        - LINE_WIDTH
        - DEFAULT_SPACER
        - PREFIX_SEPARATOR
        - LAYOUTS

`export_sequences` is re-exported at the top level: the one writer of
sequences, `metacooler sequences export`. It writes contigs, ranges of them,
the loci of a BED file, scaffolds, and genomes or the clusters of a round —
each as its contigs, stitched into one record or as its scaffolds —, from the
sequences the map stores or from the assembly (`fasta=`), to one FASTA or
`.2bit` file, a stream, or a file per genome or cluster (`split=True`); it
returns the number of records written. `groups` writes groups of contigs the
map does not hold yet, each in the order given:

```python
import metacooler

metacooler.export_sequences("sample.metacool", "loci.fa", contigs=["NODE_3:0-500"])
metacooler.export_sequences("sample.metacool", "loci.fa", regions="genes.bed")
metacooler.export_sequences(
    "sample.metacool",
    "bins",
    groups={"bin_1": ["NODE_12", "NODE_3"], "bin_2": ["NODE_7"]},
    split=True,
    fasta="assembly.fa.gz",
)
```

## Results and labels { #results-and-labels }

A column a tool or a user adds to `/genomes` is a **result**, computed from the
genome's contigs — the completeness CheckM2 estimates of a MAG — unless it is a
**label**, what you call the genome — a sample, a colour, a note. `annotate`
marks labels; `reassign` empties the results of a genome whose contigs it
changes and keeps its labels; and a reader of a map whose `/genomes` row was
written for other contigs than its genome holds now — its fingerprint says so —
does not show that row's results (see
[the format](../format.md#results-and-labels)):

```python
import metacooler

metacooler.annotate(
    "sample.metacool",
    genomes_table="checkm2.tsv",  # completeness, contamination: results
    inplace=True,
)
metacooler.annotate(
    "sample.metacool", genomes_table="samples.tsv", labels=["sample"], inplace=True
)
mc = metacooler.MetaCooler("sample.metacool")
mc.labels  # ['sample']
mc.stale_genomes  # [] unless another tool changed the contigs of a genome
metacooler.genome_fingerprints(
    mc.contigs["name"], mc.contigs["genome_id"], len(mc.genomes)
)  # what /genomes/fingerprint holds, one uint64 per genome
```

::: metacooler.fingerprints
    options:
      toc_label: "Fingerprints"
      heading: "Fingerprints"
      members:
        - genome_fingerprints
        - contig_hashes
