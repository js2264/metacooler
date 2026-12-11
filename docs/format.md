# Format specification

This page is the authoritative reference for the `.metacool` and `.mmetacool`
HDF5 formats. It is intended for developers integrating with metacooler, not
for end users.

## `.metacool` — single-sample file

A `.metacool` file is a valid HDF5 file that is simultaneously a valid cooler
file. Any software that reads cooler files (cooltools, HiGlass, the cooler CLI)
will open a `.metacool` file without modification.

### Top-level structure

```
file.metacool  (HDF5)
├── @attrs
│   ├── format                    = "HDF5::Cooler"         ← cooler compat
│   ├── format-url                = "https://github.com/open2c/cooler"
│   ├── format-version            = 3                      ← cooler format version
│   ├── storage-mode              = "symmetric-upper"
│   ├── metacooler-format         = "HDF5::MetaCooler"     ← identity marker
│   ├── metacooler-format-url     = "https://github.com/js2264/metacooler"
│   ├── metacooler-format-version = 1
│   ├── contig-ordering           = "genome-then-length"   ← ordering strategy
│   ├── genome-assembly           = <str>                  ← "unknown" if unset (CLI: --assembly-name)
│   ├── bin-size                  = <int | null>           ← null for variable bins
│   ├── bin-type                  = "fixed" | "variable"
│   ├── creation-date             = <ISO 8601>
│   ├── generated-by              = "metacooler-<version>"
│   ├── nchroms                   = <int>                  ← = number of contigs
│   ├── ngenomes                  = <int>
│   ├── nbins                     = <int>
│   ├── nnz                       = <int>                  ← number of non-zero pixels
│   ├── sum                       = <int>                  ← total contact count
│   └── metadata                  = <JSON string>          ← user metadata + reserved keys (see below)
│
├── /genomes    ← MAG / genome table
├── /contigs    ← contig table (canonical chromosome reference)
├── /bins       ← genomic bins
├── /pixels     ← contacts
├── /indexes    ← fast-access offset arrays
├── /clusters   ← optional: the clustering rounds that led to /genomes
├── /dendrograms ← optional: hierarchical clusterings of the genomes and of each genome's contigs
├── /links      ← optional: sets of links between genomes, contigs and clusters
├── /scaffolds  ← optional: the scaffolds of the genomes, as pieces of their contigs
├── /markers    ← optional: the marker genes found on the contigs
├── /taxonomy   ← optional: the lineages of the genomes
├── /sequences  ← optional: the sequences of the contigs, or their md5s
└── /chroms     → soft link to /contigs               ← cooler compat
```

### `/genomes` group

One row per genome / MAG.

| Dataset | dtype | Description |
|---------|-------|-------------|
| `name` | `S<n>` (fixed bytes) | Genome name, ASCII only (see [Names must be ASCII](#names-must-be-ascii)). `__unbinned__` is reserved for unassigned contigs. |
| `length` | `int64` | Total length in bp (sum of assigned contig lengths). |
| `n_contigs` | `int32` | Number of contigs assigned to this genome. |
| `n_bins` | `int64` | Number of bins across all contigs of this genome. |
| `fingerprint` | `uint64` | The [fingerprint](#fingerprints) of the genome's contigs: the contigs the row was written for. Absent from a map metacooler 0.6 or earlier wrote. |
| `qc_*` | `int64` / `float64` | Optional per-genome contact-quality columns (see [Contact-quality block](#qc-block)). Present when the file was created with `--qc` (the default) or annotated with `metacooler qc --store`. |
| *extra columns* | any | Optional columns from the `--genomes` table (e.g. `phylum`, `completeness`, `sample`), at creation or later with `metacooler annotate`: each a [result or a label](#results-and-labels). Stored as fixed-length bytes or numeric arrays. A column called `genome` is stored as `user_genome`: `genome` is the key `dump` prints this table under. |

The columns are listed in this order: metacooler's own first (`name`,
`length`, `n_contigs`, `n_bins`, `fingerprint`, then the `qc_*` columns), then
the extra columns in the order they were added. A reader lists them so
whatever order a file holds them in.

The row *set* is derived from the contig-to-genome assignments: one row per
distinct genome name in `/contigs`. A `--genomes` metadata table only supplies
the extra columns, left-joined on `name`; it cannot add a genome that owns no
contig, nor suppress one that does.

Row order: `__unbinned__` first (index 0), then remaining genomes sorted
alphabetically by name. This order defines the `genome_id` integers used in
`/contigs`. For genome-grouped orderings (`genome-then-length`,
`genome-then-alpha`) the contigs in `/contigs` are laid out in ascending
`genome_id` order, so `genome_offset` delimits each genome's contig block.

### `/contigs` group

One row per contig. This is the canonical chromosome reference table. The soft
link `/chroms → /contigs` makes it transparent to the cooler ecosystem.

| Dataset | dtype | Description |
|---------|-------|-------------|
| `name` | `S<n>` (fixed bytes) | Contig name, unique within the file, ASCII only (see [Names must be ASCII](#names-must-be-ascii)). |
| `length` | `int32` | Contig length in bp. |
| `genome_id` | `int32` | Zero-based index into `/genomes`. |
| `qc_intra_contig_short`, `qc_intra_contig_long` | `int64` / `float64` | Optional per-contig contact-quality columns (see [Contact-quality block](#qc-block)), present whenever the `metadata["qc"]` block was stored with them. |
| *extra columns* | any | Optional columns from the `--contigs` table (e.g. `gc`, `depth`), at creation or later with `metacooler annotate`: what was measured of each contig, which holds whatever genome it is in. ASCII only: cooler reads every column of this group. Every member of the group must be a dataset; a `/` in a user column name is stored as `_`, since HDF5 would read it as a nested group. A column called `contig` or `genome` is stored as `user_contig` / `user_genome`: those are the keys `dump` prints this table under. |

Row order is determined by the `--contig-order` strategy chosen at creation time
and stored in the `contig-ordering` attribute. The columns are listed
metacooler's first (`name`, `length`, `genome_id`, then the two `qc_*`
columns), then the extra columns in the order they were added.

### Results and labels { #results-and-labels }

An extra column of `/genomes` is one of two kinds:

- A **result** describes the genome's contigs: a completeness, a
  contamination, a classification, a mean depth. It holds of the contigs it
  was computed from, and no longer once one enters or leaves the genome.
  Every extra column is a result unless it is a label.
- A **label** names the genome: the sample it comes from, a colour, a note, its
  name in another catalogue. No change of its contigs makes it wrong. A label
  carries the HDF5 attribute `label = True`.

`metacooler annotate --label COLUMN` (from Python, `annotate(..., labels=[...])`)
makes a column a label, one the run adds or one the map holds. A label stays one
until it is dropped, even when a later run gives it other values; `annotate`
without `--label` adds results. `MetaCooler.labels` lists the labels.

A value no longer true is worse than no value, because nothing about it looks
wrong. So when the contigs of a genome change, its results are emptied (`NaN`
for a number, an integer column becoming a float one; an empty text for text),
for that genome alone, and its labels kept:

| Writer | Empties the results of |
|--------|------------------------|
| `reassign` | Each genome whose contigs change: a contig enters or leaves it. A genome renamed or renumbered keeps its contigs, and its results. A `--genomes` table gives the genomes all their columns: nothing is carried then, labels included. With a `--round`, the round's clusters bring their own columns, and a genome it leaves in place (`--missing keep`) is carried as any other. |
| Any other writer of `/genomes` (`annotate`, `qc --store`, `merge`) | Each [stale](#fingerprints) row, which another tool left: but the columns the writer itself computes. |

The QC columns follow the contacts and the assignment: `reassign` computes
them again (see [Contact-quality block](#qc-block)). `/contigs` has no results
to empty: its rows are the contigs, and what was measured of a contig holds of
it whatever genome it is in. metacooler 0.6 and earlier know no labels: their
`reassign` keeps every column of a genome that survives, whatever happened to
its contigs.

### Fingerprints { #fingerprints }

The `fingerprint` of a genome says which contigs its `/genomes` row was written
for. It is the bitwise XOR, over the genome's contigs, of a hash of each
contig's name: the first 8 bytes, read as a little-endian unsigned 64-bit
integer, of the SHA-256 digest of the name in UTF-8. A genome without contigs
has fingerprint 0. It depends on the set of contigs alone, not on their order;
a contig that enters or leaves the genome changes it.
`metacooler.genome_fingerprints(names, genome_ids, n_genomes)` computes them.

Every metacooler writer of `/genomes` stores the fingerprint of the contigs it
wrote each row for, and a reader (`MetaCooler.genomes`, `dump`, `show`) checks
the table against the contigs `/contigs` gives each genome now:

- `length`, `n_contigs` and `n_bins` are counted from `/contigs` and
  `indexes/chrom_offset` where they differ from what is stored, with a warning.
- A row whose fingerprint is not that of its genome's contigs is **stale**: a
  tool other than metacooler moved a contig without writing `/genomes` again.
  Its results and its QC columns are not shown (read empty), with a warning
  that names its genome; its labels are. `MetaCooler.stale_genomes` lists
  them, and `metacooler check` reports them (its `genome rows` check).
- In a map without fingerprints, a row is stale when its `length` or
  `n_contigs` is not what its contigs count.

The next metacooler writer of `/genomes` writes the table as a reader reads it:
the results of a stale row empty and its fingerprint that of its contigs. A
stale row leaves the map well-formed: `validate()` does not refuse it. Stored
sizes that are not what the contigs count, which no metacooler writer leaves,
it does refuse (and `metacooler check` reports them under `structure`).

Each lineage of [`/taxonomy`](#taxonomy) records the fingerprint of the contigs
it was found for, and is read the same way: one whose fingerprint is no longer
that of its genome's contigs is not shown.

### `/bins` group

One row per genomic bin. Identical to the cooler `bins` table, except the
`chrom` column stores an integer contig ID (the row index into `/contigs`)
rather than a string chromosome name or categorical code.

| Dataset | dtype | Description |
|---------|-------|-------------|
| `chrom` | `int32` | Index into `/contigs`. |
| `start` | `int32` | Zero-based start position (inclusive). |
| `end` | `int32` | Zero-based end position (exclusive). |
| *weight columns* | `float64` | Optional normalization weights, one per bin — see [Normalization weights](#weights). |

#### Normalization weights { #weights }

A normalization is stored as cooler stores a balancing vector: one `float64`
column of `/bins`, one **multiplicative** weight per bin, `NaN` for a masked
bin. The normalized value of a pixel is `count × w[bin1_id] × w[bin2_id]`, which
is what `cooler.Cooler.matrix(balance=NAME)` computes. Several columns may
coexist. `metacooler normalize ice` writes one (`weight`, by default), any
other tool stores its own with `metacooler.store_weights`, and `show`, `dump`
and `network --balance NAME` read them. Pixels are never rewritten.

A column written by `normalize ice` or `store_weights` carries HDF5 attributes:

| Attribute | Description |
|-----------|-------------|
| `normalization` | The method: `ice`, `normcc` or `hiczin`, or the name the writer gave its own (`store_weights(method=...)`). |
| `divisive_weights` | Always `false`, as `cooler balance` writes it. |
| `depends_on` | What the weights were computed from, a list of: `pixels`; `genome_id`, the contig-to-genome assignment, for a weight computed per genome (or fitted on the pairs of contigs of one genome); `contigs/<column>` for each `/contigs` column read (a coverage, a site count). `normalize ice` writes `pixels`, plus `genome_id` at its default `genome` scope; `hiczin` writes `genome_id` and its coverage column. |
| `spurious_cutoff`, `spurious_rule` | Optional: a contig pair whose normalized contact is below the cutoff (`<`) or at most the cutoff (`<=`) is spurious. NormCC and HiCzin store one; `network --drop-spurious` applies it. |
| *parameters* | The method's parameters and fit statistics — `scope`, `converged`, `coefficients`, … — or the writer's own (`store_weights(parameters=...)`). |
| `metacooler_version` | The version that stored them. |

A column without these attributes — one `cooler balance` wrote — is read as
depending on the pixels alone. Names cooler reads as divisive (`KR`, `VC`,
`VC_SQRT`) are inverted on read, and refused as names for a metacooler weight.

Weights are derived data: `reassign` drops the columns whose `depends_on`
includes `genome_id` when a contig changes genome, and `annotate` those that
name a `/contigs` column it changes. Writers that rebuild the pixels or the
bins (`binnify`, `merge`, `collect`, `extract`, `flatten`) write none.

### `/pixels` group

One row per non-zero contact, stored in upper-triangular form
(`bin1_id ≤ bin2_id`).

| Dataset | dtype | Description |
|---------|-------|-------------|
| `bin1_id` | `int64` | Row bin index (upper-triangular: always ≤ `bin2_id`). |
| `bin2_id` | `int64` | Column bin index. |
| `count` | `int32` or `int64` | Number of contacts. `int32` at base resolution; `int64` wherever counts are summed (`binnify`, `merge`), since aggregation readily exceeds the `int32` range. Readers must not assume `int32`. |

Pixels are sorted by `(bin1_id, bin2_id)` to allow the `bin1_offset` index to
work correctly, and strictly so: a `(bin1_id, bin2_id)` pair appears at most
once. `validate()` and `check --deep` refuse a repeated pair, which cooler would
sum on some reads and not on others.

### `/indexes` group

| Dataset | dtype | Length | Description |
|---------|-------|--------|-------------|
| `chrom_offset` | `int64` | `n_contigs + 1` | `chrom_offset[i]` is the index of the first bin belonging to contig `i`. |
| `bin1_offset` | `int64` | `n_bins + 1` | `bin1_offset[i]` is the index of the first pixel with `bin1_id == i`. Written by cooler. |
| `genome_offset` | `int64` | `n_genomes + 1` | `genome_offset[i]` is the index of the first contig belonging to genome `i`. metacooler-specific. |

`genome_offset` is written for every file, but it only *delimits* contiguous
per-genome blocks under a genome-grouped `contig-ordering` (`genome-then-length`,
`genome-then-alpha`). Under `fasta`, `alpha`, `cool` or `custom` ordering a
genome's contigs may be scattered, so readers must fall back to filtering
`/contigs/genome_id` rather than slicing with `genome_offset`.

### `/clusters` group { #clusters }

Optional. The clustering rounds of the latest run of a method that groups
contigs into genomes, whatever the method: the successive steps of one binner
([metaTOR](https://github.com/koszullab/metaTOR) writes its overlapping,
recursive and final clusters), the bin sets of several binners and the bins a
refiner keeps from them, or clusters that share contigs. Next to them, the
curation rounds ([below](#curation-rounds)): the genomes each `reassign`
made, and the rounds added from a table. They are kept without being written
into `/genomes` and `/contigs`, which hold the current assignment:
`/clusters` says how the map reached one, and nothing requires them to agree
(`reassign --round` makes a round the map's genomes). A cluster is a set of
contigs; a contig may be a member of several clusters, of one round or of
several.

```
/clusters
├── @rounds                  ← JSON list, one object per round, in order
├── @digests                 ← JSON object: what the contig ids were rows of
├── table/                   ← one row per cluster, every round
├── members/                 ← one row per (cluster, contig)
└── indexes/
    ├── cluster_offset       ← members/ rows of each cluster
    ├── contig_offset        ← contig_clusters rows of each contig
    └── contig_clusters      ← members/cluster_id, ordered by contig, then cluster
```

**`@rounds`**, a JSON list of objects, one per round, in the order the tool
made them. Each has a `name` — non-empty, ASCII, unique — and any other keys:
by convention `tool`, `version`, `parameters` and `date`; `"curation": true`
marks a curation round.

**`@digests`**, a JSON object: the digest of `contigs` when the group was
written (see [Digests](#digests)). A group whose contigs changed since is not
shown. metacooler 0.6.0 and earlier wrote none: such a group is read as
before, unchecked.

**`table/`**, one row per cluster:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `round` | `int32` | Zero-based index into `@rounds`. Rows come round by round, in the order of `@rounds`. |
| `name` | `S<n>` (fixed bytes) | Cluster name, non-empty, ASCII, unique within its round. |
| `parent` | `int32` | Row of `table/` of the cluster it was split from, in an earlier round; `-1` for none. |
| `n_contigs` | `int32` | Number of member contigs. |
| `length` | `int64` | Total length of its member contigs, in bp. |
| *extra columns* | any | Optional per-cluster columns (completeness, contamination, …), named anything but `genome` (below), `parent_round` (the round of `parent`, which `MetaCooler.clusters` computes) and `cluster` (what `dump` calls `name`). |

Not stored: **`genome`**, the genome of the map whose contigs a cluster holds
exactly, which `MetaCooler.clusters` and `dump -t clusters` add after
`length`. It is computed from `/contigs/genome_id` whenever a map is read, so
it always says which clusters the map's current genomes are, whatever made
them, and follows a `reassign`; `__unbinned__` is no genome. A stored
`table/genome` is refused. Likewise **the round the genomes are**
(`MetaCooler.genome_round`, which `metacooler summary` and `clusters list`
show): the last round that holds one cluster per genome with contigs, with
exactly its contigs. No pointer from `/genomes` to a round is stored: it would
repeat `/contigs/genome_id`, and an edit by a tool that knows nothing of it
would make it wrong.

**`members/`**, one row per membership, sorted by `(cluster_id, contig_id)`,
each pair at most once:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `cluster_id` | `int32` | Row of `table/`. |
| `contig_id` | `int32` | Row of `/contigs`. |

**`indexes/`** looks the memberships up both ways, each in one slice:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `cluster_offset` | `int64`, `n_clusters + 1` | The members of cluster `i` are the rows `cluster_offset[i]` to `cluster_offset[i + 1]` of `members/`. |
| `contig_offset` | `int64`, `n_contigs + 1` | The clusters of contig `j` are the rows `contig_offset[j]` to `contig_offset[j + 1]` of `contig_clusters`. |
| `contig_clusters` | `int32`, one per member | `members/cluster_id`, ordered by `contig_id`, then `cluster_id`: the members transposed. Clusters are numbered round by round, so a contig's clusters come in the order of the rounds. |

Both are derived from `members/`, and `validate()` checks them against it.

The group holds a tool's last run: writing clusters
(`metacooler.write_clusters`) replaces its rounds, but for the curation rounds
([below](#curation-rounds)), and earlier runs are kept only as the provenance
their tool leaves in the metadata. The commands that write a map from a map
keep the group:
`annotate` and the `.mmetacool` entries as stored; `reassign` too, with the
contig ids renumbered when it re-groups the contigs; `binnify` by contig and
`zoomify`, whose contigs are those of their source (`binnify --level genome`
makes other contigs, and warns that it drops the group); `merge`, which keeps the first
input's and warns about an input whose clusters differ. `create` and `collect`
write maps without clusters, and `extract`, `aggregate` and `flatten` write
plain cooler files. A writer that carries the group to a new map, or writes it
again with the contigs renumbered, drops it when it no longer matches the
source ([Digests](#digests)). metacooler 0.3.0 and earlier read a map with
this group. Of the maps they write from it, those they copy keep it as stored —
`annotate`, a relabelling `reassign`, the `.mmetacool` entries, and the base
level of `zoomify`, a copy of the map — and those they rewrite drop it: a
re-grouping `reassign`, `binnify`, `merge`, and the coarser levels of
`zoomify`.

#### Curation rounds { #curation-rounds }

A curation round is one the user made or brought rather than a tool's run,
marked `"curation": true` in `@rounds`. `metacooler reassign` records one per
reassignment that moves a contig: the genomes it made, one cluster per
genome, named after it, with its contigs (`__unbinned__` is none), as the
round `curation_<k>` (the next number; `--record-as NAME` names it, `--no-record`
records none), its parameters the table or round the assignment came from.
It records none when a round of the map holds the new genomes already — after
`reassign --round`, say, or a revert. The curation then stays in the map:
`dump -t clusters` compares each step with the binning, and
`reassign --round curation_1` brings one back. `metacooler clusters add`
adds a round from a table as a curation round too.

A tool writes the rounds of its run (`metacooler.write_clusters`): they
replace the map's rounds, but for its curation rounds, which the run does not
name; those are kept, first, as they were. So the next run of a binner on a
curated map — `metator pipeline` again — starts its own rounds from scratch,
as it does its genomes, and keeps the curation. `write_clusters(...,
replace=False)` adds rounds to the map's instead, a round of the same name
replaced. A round kept whose clusters were split from those of a round that
goes loses those parents, with a warning; `drop_clusters` removes some
rounds, or all of them.

### `/dendrograms` group { #dendrograms }

Optional. Hierarchical clusterings of the map's units, at two levels: one
dendrogram of its **genomes**, and one of the **contigs of each genome**.
`metacooler dendrogram` (`metacooler.compute_dendrograms`) computes them from
the map's contacts; any tool may store its own with
`metacooler.write_dendrograms`. `__unbinned__` is no genome: neither it nor
its contigs are leaves of a dendrogram, and a genome of one contig has none.

```
/dendrograms
├── @parameters              ← JSON object: how they were computed
├── @depends_on              ← list of text: what they were computed from
├── @digests                 ← JSON object: what the ids were rows of
├── table/                   ← one row per dendrogram
├── leaves/                  ← one row per leaf, dendrogram by dendrogram, left to right
├── merges/                  ← one row per merge, dendrogram by dendrogram (scipy's linkage matrix)
└── indexes/
    ├── leaf_offset          ← leaves/ rows of each dendrogram
    └── merge_offset         ← merges/ rows of each dendrogram
```

**`@parameters`**, a JSON object: `metacooler dendrogram` stores the `levels`
computed, the linkage `method`, the `distance`, the weight the contacts were
`balance`d with (`null` for raw counts), `optimal_ordering` and its bound,
`max_leaves`, the selection the units were taken from — the `genomes` and
`contigs` named and the `filters` (lists, `null` when not given: the whole
map) — and the `metacooler_version`. A map written before the selection keys
has none of them, and holds the dendrograms of the whole map.

**`@depends_on`**, what the dendrograms were computed from, as a weight's
`depends_on` says it: `pixels`, `genome_id` (the contig-to-genome assignment),
`bins/<weight>` (the weight the contacts were balanced with) and
`contigs/<column>`: `metacooler dendrogram` names each `/contigs` column a
`contigs.*` filter reads when it clusters the genomes, since each genome then
stands for the contigs the filter selects. A writer that changes one of them
drops the group (below).

**`@digests`**, a JSON object: the digests of `contigs` and of `genomes` when
the dendrograms were written (see [Digests](#digests)). Dendrograms whose
genomes or contigs changed since are not shown. metacooler 0.6.0 and earlier
wrote none: such a group is read as before, unchecked.

**`table/`**, one row per dendrogram: the dendrogram of the genomes first, if
any, then those of the contigs of a genome, by ascending genome, each genome
once:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `level` | `S<n>` (fixed bytes) | `genome` (the dendrogram of the genomes) or `contig` (of one genome's contigs). |
| `genome` | `int32` | Row of `/genomes` whose contigs the leaves are; `-1` at the `genome` level. |
| `n_leaves` | `int32` | Number of leaves, two or more. |

**`leaves/`**, one row per leaf, dendrogram after dendrogram, each one's in
the order it is drawn, left to right:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `dendrogram_id` | `int32` | Row of `table/`. |
| `unit` | `int32` | Row of `/genomes` (in the dendrogram of the genomes) or of `/contigs` (a contig of the dendrogram's genome), each once per dendrogram. |

**`merges/`**, one row per merge, `n_leaves - 1` per dendrogram, in the order
they were made: scipy's linkage matrix `Z`, with a dendrogram's leaves
numbered `0` to `n - 1` in the order of `leaves/`, and the merge of its row
`r` numbered `n + r`:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `dendrogram_id` | `int32` | Row of `table/`. |
| `left`, `right` | `int32` | The two nodes merged: a leaf, or an earlier merge of the dendrogram. |
| `height` | `float64` | Height of the merge, no lower than either child's (a leaf's is 0). |
| `size` | `int32` | Number of leaves under it. |

The leaves are stored **in the order the dendrogram is drawn**: each merge's
left child's leaves come just before its right child's, so
`scipy.cluster.hierarchy.leaves_list(Z)` is `0, 1, ..., n - 1`, and a viewer
draws a dendrogram over its leaves in the order they are stored. `validate()`
checks it, with the rest: each merge joins two nodes made before it, no node
is merged twice, each `size` is its children's sum, and each `height` is
finite and no lower than its children's.

**`indexes/`** reads a dendrogram in two slices:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `leaf_offset` | `int64`, `n_dendrograms + 1` | The leaves of dendrogram `i` are the rows `leaf_offset[i]` to `leaf_offset[i + 1]` of `leaves/`. |
| `merge_offset` | `int64`, `n_dendrograms + 1` | Its merges, the rows `merge_offset[i]` to `merge_offset[i + 1]` of `merges/`. |

**The distance** `metacooler dendrogram` clusters with is that of
`metacooler.dendrogram`: between two units (genomes, or two contigs of a
genome), `-log10(C_ij / sqrt(H_i * H_j))`, where `C_ij` sums their contacts
and `H_i` is the *hits* of unit `i`, the read ends its contacts in the whole
map put on it (a contact within the unit counts twice): metaTOR's
`empirical_hit` normalization, of whole units. Two units without a contact
are a decade past the weakest contact of the dendrogram. The linkage is
`average` (UPGMA) by default, and up to 1,000 leaves scipy's
`optimal_leaf_ordering` flips the branches so that neighbouring leaves are as
close as the tree allows.

The group holds one run: `metacooler dendrogram` and `write_dendrograms`
replace it whole. It is derived data, as a weight is, and the writers that
make a map from a map keep it only where it still holds: `annotate`, `qc`,
the `.mmetacool` entries and every in-place edit keep it as stored, unless an
edit changes what it `depends_on` (a `/contigs` column it names, a weight it
was balanced with replaced by `store_weights` or dropped with the
assignment); `reassign` keeps those whose genomes kept their contigs,
genomes and contigs renumbered — the dendrogram of the genomes when each of
its genomes did, and that of a genome's contigs when the genome did, since a
distance is of the two units' contacts and hits alone — and drops the others,
naming them. The dendrogram of all the genomes also goes when a genome is
made, which it would not place; one of genomes chosen by name
(`dendrogram --genomes`) stays. `binnify` by contig and
`zoomify` keep it (a re-binning keeps every contact between two contigs)
unless it was balanced, since no weight is carried; `binnify --level genome`
and `merge` drop it, saying so. `create` and `collect` write maps without
dendrograms, and `extract`, `aggregate` and `flatten` write plain cooler
files. A writer that carries the group or renumbers it drops it when it no
longer matches the source ([Digests](#digests)). metacooler 0.5.1 and
earlier, which know nothing of this group, read a map that holds it and keep
it as stored through every edit that keeps the map's other groups, whether or
not it still holds; their `reassign`, when it re-groups the contigs, drops
it, naming it.

### `/links` group { #links }

Optional. Sets of links between the map's units — its genomes, its contigs and
the clusters of its [clustering rounds](#clusters) — each found by a tool and
stored with what it found of each link. [metaTOR](https://github.com/koszullab/metaTOR)'s
`host` stores one: the contacts between each mobile element, a cluster of its
`mge` round, and each genome, the share of the element's contacts each genome
takes, and whether the genome hosts it. A tool stores each of its sets with
`metacooler.write_links` and removes one with `metacooler.drop_links`
(`metacooler.io.links`); they are read back with `MetaCooler.link_sets` and
`MetaCooler.links(name)`, the units named, printed by
`metacooler dump -t links`, and listed by `metacooler links list`.

```
/links
└── <name>/                  ← one group per set: non-empty ASCII, without '/', not starting with '.'
    ├── @ends                ← list of two texts: what the sources and the targets are
    ├── @directed            ← boolean
    ├── @depends_on          ← list of text: what the links were found from
    ├── @parameters          ← JSON object: how they were found
    ├── @digests             ← JSON object: what the ids of each end were rows of
    ├── table/               ← one row per link
    └── unresolved           ← optional: the sources an edit dropped the links of
```

**`@ends`**, what the sources of the links are, then what their targets are,
each one of:

| End | The ids are |
|-----|-------------|
| `genomes` | rows of `/genomes`. |
| `contigs` | rows of `/contigs`. |
| `clusters/<round>` | the clusters of the round `<round>` of `/clusters`, numbered within the round in the order of `/clusters/table`: its first cluster is `0`. |

**`@directed`**, whether a link goes from its source to its target. An
undirected set joins units of one kind, its two ends the same, and stores each
link once, from the lower of its two ids.

**`@depends_on`**, what the links were found from, as a weight's
`depends_on` says it: `pixels`, `genome_id` (the contig-to-genome
assignment), `bins/<weight>` (the weight the contacts were balanced with),
`contigs/<column>` (a `/contigs` column read) and `clusters/<round>` (a
clustering round read). It names what the ends are made of too: `genome_id`
for an end of `genomes`, `clusters/<round>` for an end of that round's
clusters (an end of `contigs` depends on nothing). A writer that changes one
of them drops the set (below).

**`@parameters`**, a JSON object: how the links were found. By convention,
`tool`, the command that finds them, which a writer that drops the set names
in its warning, and `version`.

**`@digests`**, a JSON object, one key per end: what the end's ids were rows
of when the set was written, as `metacooler.schema.link_end_digest`
computes it — the SHA-256, in hexadecimal, of the end's name and a NUL byte,
the number of names in each list below (little-endian 64-bit integers), each
name of each list followed by a NUL byte, and the integers after them
(little-endian 64-bit):

| End | Names | Integers |
|-----|-------|----------|
| `genomes` | the genomes, in row order; the contigs, by name | the genome row of each contig, by contig name |
| `contigs` | the contigs, in row order | — |
| `clusters/<round>` | the clusters of the round, in row order; the contig of each of its members, by cluster, then contig name | the cluster of each member (its number within the round), in the same order |

So the digest of `genomes` stays what it was whatever the order of the
contigs, and changes once a genome is renamed or moves to another row, or a
contig changes genome. A set whose digests are not the map's — its units were
moved by a writer that does not know link sets (below) — is not shown, rather
than naming other units ([Digests](#digests)); nor is a set of a round of
`/clusters` that is not shown.

**`table/`**, one row per link, sorted by `(source, target)`, each pair at
most once:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `source` | `int32` | Id of the source: a row of its end (`@ends[0]`). |
| `target` | `int32` | Id of the target: a row of its end (`@ends[1]`). |
| *extra columns* | any | The tool's own columns, one value per link: a signal, a share, a flag, a text. Stored as numbers, booleans or fixed bytes. |

**`unresolved`**, optional, `int32`: the sources — the units of `@ends[0]`,
or of the one end of an undirected set — whose links an edit dropped, as rows
of their end, ascending, each once. The set says nothing of them: neither
that they have links nor that they have none. `reassign` writes it when it
keeps some of the links of a set (below); a set without it is whole, and
`write_links` writes a set whole. `MetaCooler.link_sets` names them
(`unresolved`), and `MetaCooler.links` names them in a warning.

A map holds as many sets as its tools found: `write_links` replaces the set of
its name, and leaves the others as they are. A set is derived data, as a
weight is, and the writers that make a map from a map keep it only where it
still holds: `annotate`, `qc`, the `.mmetacool` entries and every in-place
edit keep it as stored, unless the edit changes what it `depends_on` (a
`/contigs` column it names, a weight it was balanced with, replaced by
`store_weights` or dropped with the assignment, a clustering round it reads).
`reassign` keeps the sets whose units it only renumbers or renames (a
genome renamed keeps its contigs, and its links; `__unbinned__` is no
genome, so its contigs making a genome whole make a new one); of a set that depends on
the assignment — every set with an end of genomes — it keeps the links that
still hold ([below](#links-reassign)).
`write_clusters` keeps the sets of a round it writes again with the same
clusters, by name, each with the same contigs (renumbered if the round's
clusters come in another order), and drops those of a round it changes or
leaves out; `drop_clusters` drops every set of a round. `binnify` by contig and
`zoomify` keep the sets (a re-binning keeps every contact between two
contigs) unless one was balanced, since no weight is carried;
`binnify --level genome`, which makes other contigs, drops them; `merge`, which
sums other contacts, drops those found from the contacts, keeps the first
input's others, and warns about an input whose others differ. Each set dropped
is named in a warning, with the tool that found it. `create` and `collect`
write maps without link sets, and `extract`, `aggregate` and `flatten` write
plain cooler files. metacooler 0.6.0 and earlier, which know nothing of this
group, read a map that holds it, and keep it as stored through every edit
that keeps the map's other groups, whether or not it still holds: a set
whose units such an edit moved is not shown ([Digests](#digests)), and the
writers that carry or renumber the sets drop it; their `reassign`, when it
re-groups the contigs, drops the group, naming it.

#### What a reassignment keeps of a set { #links-reassign }

A genome *changed* when a reassignment changed its contigs: one renamed or
renumbered, or whose contigs only moved to other rows, did not.
`__unbinned__` is no genome: its contigs making a genome whole make a new
genome, and a genome whose contigs all go to `__unbinned__` changed. A unit is
*touched* when it holds a contig of a genome that changed, and so is a source
of a set found from the contacts (`pixels`; either unit of an undirected
set) that holds a contig in contact with such a contig, or with a member of a
cluster of the set that holds one. metacooler takes a link to say something
of its two units — the contigs each holds, and the genomes those are in —
and, for a set found from the contacts, of its source's contacts with the
units of the target end (a share of them, as metaTOR's `host` stores), and
nothing of the target's other contacts. So of a set that depends on the
assignment, `reassign` keeps each link whose two units it did not touch,
renumbered, and records as `unresolved` the sources it touched and those that
lost a link, the new genomes among them, with a warning that names them: a
mobile element in contact with neither the genomes that changed nor their
contigs keeps its hosts. A set not found from the contacts whose targets it
touched is dropped — a source may now be linked to one of them, or no longer,
and nothing bounds which —, as is a set left without a link, or found from a
weight the reassignment drops; each with a warning. The contacts of the
contigs touched are read in one pass over the pixels, only when a set found
from the contacts needs them.

### `/scaffolds` group { #scaffolds }

Optional. The scaffolds of the map's genomes: each orders and orients pieces
of the contigs of one genome, with the gaps between them, as an
[AGP](https://www.ncbi.nlm.nih.gov/genbank/genome_agp_specification/) file
lays out the objects of an assembly.
[metaTOR](https://github.com/koszullab/metaTOR)'s `scaffold` stores those it
finds from the contacts between the contigs of each MAG, cutting a contig
where it was misjoined and closing a circular genome. A tool stores them with
`metacooler.write_scaffolds` and removes them with
`metacooler.drop_scaffolds` (`metacooler.io.scaffolds`); `metacooler scaffolds
add --agp FILE` stores those of an AGP file (`metacooler.read_agp`). They are
read back with `MetaCooler.scaffolds`, the genomes and contigs named, printed by
`metacooler dump -t scaffolds` and `-t pieces`, written as AGP by
`metacooler scaffolds export` (`metacooler.export_scaffolds`), and their
sequences as FASTA or 2bit, from the map's sequences or from the assembly, by
`metacooler sequences export --scaffolds` or `--layout scaffolds`
(`metacooler.export_sequences`).

```
/scaffolds
├── @depends_on              ← list of text: what the scaffolds were found from
├── @parameters              ← JSON object: how they were found
├── @digests                 ← JSON object: what the ids were rows of
├── sequences/               ← one row per scaffold, by genome
├── pieces/                  ← one row per piece of a contig, scaffold by scaffold, in order along each
└── genomes/                 ← optional: the tool's own table, one row per genome it reports on
```

**`@depends_on`**, what the scaffolds were found from, as a weight's
`depends_on` says it: `genome_id`, always — a scaffold joins contigs of its
genome —, then `pixels`, `bins/<weight>` (the weight the contacts were
balanced with) or `contigs/<column>` (a `/contigs` column read).

**`@parameters`**, a JSON object: how the scaffolds were found. By
convention, `tool`, the command that finds them, which a writer that drops
them names in its warning, and `version`.

**`@digests`**, a JSON object: what the ids were rows of when the scaffolds
were written, the digests of `contigs` and of `genomes` that a link set
records (see [`/links`](#links)). Scaffolds whose genomes or contigs a writer
that does not know them moved are not shown, rather than naming other contigs
([Digests](#digests)).

**`sequences/`**, one row per scaffold, sorted by genome:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `name` | `S` | The scaffold's name: unique, ASCII, without whitespace, as an AGP or FASTA file names it. |
| `genome_id` | `int32` | Its genome: a row of `/genomes`. Non-decreasing. |
| `circular` | `bool` | Whether the scaffold closes on itself (AGP does not say). |

**`pieces/`**, one row per piece of a contig, sorted by scaffold, then along
the scaffold; every scaffold has one piece or more:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `scaffold_id` | `int32` | Its scaffold: a row of `sequences/`. Non-decreasing. |
| `contig_id` | `int32` | Its contig: a row of `/contigs`, of the scaffold's genome. |
| `start`, `end` | `int64` | The piece on the contig, from 0, the end excluded: `0 <= start < end <=` the contig's length. |
| `orientation` | `int8` | `1`, as the assembly holds it; `-1`, reverse-complemented; `0`, unknown. |
| `gap` | `int64` | The number of `N` before the piece, `0` or more; `0` for the first piece of a scaffold. |

No two pieces of a contig overlap. A contig may be cut into pieces of several
scaffolds, and a contig of a genome need not be in any.

**`genomes/`**, optional: what the tool reports of each genome, scaffolded or
not (a status, a reason it was skipped), one row per genome, sorted:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `genome_id` | `int32` | A row of `/genomes`, each once. Increasing. |
| *extra columns* | any | The tool's own columns. Stored as numbers, booleans or fixed bytes. |

`sequences/` and `pieces/` hold their columns alone, and the group nothing
but its three tables. `MetaCooler.scaffolds` computes the rest: each
scaffold's length (its pieces and its gaps) and number of pieces, each
contig's place along the scaffolds of its genome (its `rank`, the order to
draw a genome's contigs in), and each genome's number of scaffolds, their
length, N50, largest and circular ones, before the tool's columns.

The scaffolds are derived data, of each genome alone: those of a genome hold
as long as it has the same contigs. `reassign` keeps the scaffolds of each
genome whose contigs are, in the map it writes, every contig of one genome —
renamed or moved to another row, renumbered when it re-groups the contigs —
with its row of `genomes/`, and drops, with a warning naming them and the
tool, those of a genome that loses or gains a contig; it drops the group once
nothing of it is left (and one of no scaffold, whose tool found none, once
any genome changes its contigs). Every writer drops them all when it changes
what else they `depends_on`: `annotate` a `/contigs` column they read,
`store_weights` and `normalize` a weight they were balanced with that they
replace, `reassign` such a weight it drops with the assignment, and `merge`,
which sums other contacts, those found from the contacts — it keeps the first
input's others, and warns about an input whose others differ. `binnify` by
contig and `zoomify` keep them (a re-binning keeps every contact between two
contigs) unless they were balanced, since no weight is carried;
`binnify --level genome`, which makes other contigs, drops them, with a
warning. `qc`, `dendrogram`, `write_clusters`, `write_links` and the
`.mmetacool` entries keep them as stored. `create` and `collect` write maps
without scaffolds, and `extract`, `aggregate` and `flatten` write plain cooler
files. metacooler 0.6.0 and earlier, which know nothing of this group, keep it
as stored through every edit that keeps the map's other groups, whether or not
it still holds: scaffolds whose genomes or contigs such an edit moved are not
shown ([Digests](#digests)), and the writers that carry or renumber them drop
them; their `reassign`, when it re-groups the contigs, drops the group, naming
it.

### `/markers` group { #markers }

Optional. The marker genes found on the map's contigs: genes found once in
nearly every genome of a clade, whose copies in a group of contigs say how
much of a genome it holds (its completeness) and how much of more than one
(its redundancy). [metaTOR](https://github.com/koszullab/metaTOR)'s `markers`
stores those it finds as miComplete finds those of a bin, in its sets of 105
bacterial and 131 archaeal markers. A tool stores them with
`metacooler.write_markers` and removes them with `metacooler.drop_markers`
(`metacooler.io.markers`); `metacooler markers add` stores those that tables
list. They are read back with `MetaCooler.markers`, the contigs named,
printed by `metacooler dump -t markers`, and their sets listed by
`metacooler markers list`.

The markers are stored by contig, so that those of a group of contigs are
those of its contigs, summed: the quality of any group — a genome, a cluster
of a round, a group of one's own — is computed when it is read, never stored,
and so never out of date (see [Statistics](#statistics)).

```
/markers
├── @sets                    ← JSON list: the marker sets, in order
├── @parameters              ← JSON object: how the markers were found
├── @digests                 ← JSON object: what the contig ids were rows of
├── table/                   ← one row per marker of a set, set by set
├── hits/                    ← one row per marker found on a contig, by contig
└── contigs/                 ← one row per contig of the map
```

**`@sets`**, a JSON list of one or more objects, one per marker set, in the
order a tie keeps them: `name`, the set's name (non-empty, each once), and
`formula`, how its markers make a quality — `micomplete`, the only one, as
miComplete computes it (see [Statistics](#statistics)). For instance
`[{"name": "Bact105", "formula": "micomplete"}, {"name": "Arch131",
"formula": "micomplete"}]`.

**`@parameters`**, a JSON object: how the markers were found. By convention,
`tool`, the command that finds them, which a writer that drops them names in
its warning, and `version`.

**`@digests`**, a JSON object: the digest of `contigs` when the markers were
written, as a link set records it (see [`/links`](#links)). Markers whose
contigs a writer that does not know them renamed or moved are not shown,
rather than named wrong ([Digests](#digests)).

**`table/`**, one row per marker of each set, the sets in their order, each
one's markers consecutive, in its order:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `set` | `int32` | Its set: an entry of `@sets`. Non-decreasing; every set has a marker. |
| `name` | `S` | The marker's name (an HMM's, such as `TIGR00001`): non-empty, once in its set. |
| `weight` | `float64` | Its weight in the weighted completeness and redundancy: finite, greater than 0. |

**`hits/`**, one row per marker found on a contig, sorted by contig, then
marker, each pair once:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `contig_id` | `int32` | The contig: a row of `/contigs`. |
| `marker_id` | `int32` | The marker: a row of `table/`. |
| `count` | `int32` | The copies kept, `1` or more; `0` for a marker seen whose every hit the tool dropped (miComplete drops a hit whose bias is too high for its score, or whose best domain is much less significant than the whole protein), which weighs in the weighted completeness alone. |

**`contigs/`**, one row per contig of the map, in its order: how its genes
were called, which says whether a group's quality is the one the tool found:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `n_genes` | `int32` | The genes called on the contig, `-1` unknown. |
| `called_in` | `int32` | The batch its genes were called in: a number shared by the contigs whose genes were called together, as one genome (a gene caller trains on the genome it is given); `-1` for a contig called alone, or unknown. |

The tables hold their columns alone, and the group nothing else: an
`indexes/` group, which development versions of the format wrote and
nothing read, is ignored, and a write of the markers leaves it out. The markers
are of the contigs, whatever genome they are in: every writer that keeps the
contigs keeps them — `reassign`, which changes the genomes, as they are, or
renumbered when it re-groups the contigs; `binnify` by contig and `zoomify`;
`merge`, the first input's, with a warning about an input whose markers
differ — and a writer that makes other contigs drops them, with a warning
(`binnify --level genome`). `annotate`, `normalize`, `qc`, `dendrogram`,
`write_clusters`, `write_links`, `write_scaffolds` and the `.mmetacool`
entries keep them as stored. `create` and `collect` write maps without
markers, and `extract`, `aggregate` and `flatten` write plain cooler files.
metacooler 0.6.0 and earlier, which know nothing of this group, keep it as
stored: markers whose contigs such an edit renamed or moved are not shown
([Digests](#digests)).

### Statistics { #statistics }

metacooler computes the statistics of a group of contigs from its contigs as
they are, each time it is read, and never stores them: `MetaCooler.genome_stats()`,
`cluster_stats(round)` and `group_stats(groups)` give them, one row per
genome, cluster or group, and `metacooler dump -t genomes` and `-t clusters`
end with them (a stored column of the same name is shown instead): those of
the lengths, those of the markers, and the [aggregates](#aggregates) of the
contig columns that declare some. The arithmetic is `metacooler.stats`'.

| Column | Description |
|--------|-------------|
| `n50`, `l50` | The length of the contig at which the group's contigs, the longest first, reach half of its length, and how many contigs that takes. |
| `n90`, `l90` | The same, at 90 %. |

With markers (`/markers`, shown), in each marker set, with `P` the markers
present in the group (a count of one or more, its contigs' summed) and `N`
the markers of the set, as miComplete computes them, each rounded to 4
decimals as Python's `round` does:

| Column | Description |
|--------|-------------|
| `marker_set` | The set kept: the one of the highest weighted completeness, the first of `@sets` on a tie. The numbers below are its. |
| `present_markers` | `P`. |
| `completeness` | `P / N`. |
| `redundancy` | The sum of the counts of the present markers, over `P`. |
| `weighted_completeness` | `WC`, the sum of the weights of the markers seen (present, or of a count of 0), summed in the set's order; `0.0001` if it rounds to 0. |
| `weighted_redundancy` | (the sum of the weights of the markers of more than one copy + `WC`) / `WC`, `WC` not rounded. |
| `n_genes` | The genes called on the group's contigs, `-1` when one's is unknown. |
| `markers_exact` | Whether the group's contigs were called together, as one genome, with no other contig (one `called_in`, which no other contig shares): its quality is then the one the tool found, whose gene caller trained on exactly those contigs. |

A group without a present marker has 0 for the four numbers.

#### Aggregates { #aggregates }

A `/contigs` column of numbers may say how metacooler aggregates it per
group, in its HDF5 attribute **`aggregate`**, a list of text: `mean`, the
mean of the group's contigs weighted by their lengths (a GC content, a
depth), or `sum`, their sum (a count of sites); and `share`, besides, the
group's share of the map's total, in percent — of length × value for a mean,
so that a depth's share is the group's relative abundance, of the value for a
sum. The statistics then end with them, a column each, in the order of
`/contigs`:

| Column | Description |
|--------|-------------|
| `<column>` | The mean (weighted by length) or the sum of the group's contigs. |
| `<column>_share` | The group's part of the map's total, in percent, for a `share`. |

A contig without a value (`NaN`) counts for nothing, nor does its length; a
group without a value has none, nor a share of a map whose total is not
positive. `annotate --aggregate COLUMN=HOW` declares them
(`annotate(aggregates={...})`), `MetaCooler.aggregates` reads them back, and
`dump`, the `--filter` of every command and `tree` read the columns they
make. A column keeps its aggregates when `annotate` replaces its values, and
loses them when it is dropped; every writer that copies `/contigs` keeps the
attribute, and those that write it anew from its values (a re-grouping
`reassign`, `binnify` by contig, `zoomify`) declare it again. `validate()`
refuses an aggregate of a column of metacooler's own (`name`, `length`,
`genome_id`, the QC columns) or of text, one that is neither a mean nor a
sum, or one that would compute a column named as another statistic.

### `/taxonomy` group { #taxonomy }

Optional. The lineages of the map's genomes: for each genome a tool
classified, the taxon it placed the genome in at each rank, from its domain
down, and the tool that did — [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk)
for the genomes of bacteria and archaea,
[geNomad](https://github.com/apcamargo/genomad) for viruses, or any other. A
genome has one lineage at most, a MAG or a mobile element alike. A tool stores
them with `metacooler.write_taxonomy` and removes them with
`metacooler.drop_taxonomy` (`metacooler.io.taxonomy`); `metacooler taxonomy
add` stores those of a tool's tables, which `metacooler.read_lineages` reads.
They are read back with `MetaCooler.taxonomy`, the genomes named, printed by
`metacooler dump -t taxonomy`, and the tools that found them listed by
`metacooler taxonomy list`.

```
/taxonomy
├── @sources                 ← JSON list: the tools that found the lineages
└── table/                   ← one row per genome classified
```

**`@sources`**, a JSON list of one or more objects, one per tool, version and
database that found a lineage of the table, each once: `tool`, the tool's name
(non-empty, such as `GTDB-Tk`), `version`, and `database`, its database and
release (such as `R220`), each empty if unknown. For instance
`[{"tool": "GTDB-Tk", "version": "2.4.0", "database": "R220"}]`.

**`table/`**, one row per genome classified, sorted by genome, each once:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `genome_id` | `int32` | The genome: a row of `/genomes`. |
| `source` | `int32` | What found its lineage: an entry of `@sources`, each the source of a row. |
| `fingerprint` | `uint64` | The [fingerprint](#fingerprints) of the contigs the genome held when its lineage was found. |
| `domain`, `realm`, `kingdom`, `phylum`, `class`, `order`, `family`, `genus`, `species` | `S` | The taxon at each rank, without its prefix (`Bacillota`, not `p__Bacillota`): ASCII, empty where the tool assigned none, and given at one rank at least. `realm` and `kingdom` are ranks of viruses, which GTDB has not. |

The table holds its columns alone, and the group nothing else.

A lineage describes the contigs the genome held when the tool classified it:
a contig that enters or leaves the genome may make it wrong. So, as a
[stale](#fingerprints) row of `/genomes`, a row whose fingerprint is not that
of its genome's contigs, or whose genome the map no longer has, is not shown:
`MetaCooler.taxonomy` and `dump` skip it, with a warning that names its genome,
and `metacooler check` reports it (its `genome rows` check). `validate()` does
not refuse it, and the next `write_taxonomy` drops it.

The writers that change the genomes carry the lineages by their contigs: each
goes to the genome that holds the contigs it was found for — the same genome,
or the one it became when renamed or renumbered — and is dropped, with a
warning, when no genome holds them any more (a genome that lost or gained a
contig, or `__unbinned__`, which takes none). So do `reassign`, in place or
not, whatever its `--genomes` table gives; `binnify` by contig and `zoomify`;
and `merge`, the first input's, with a warning about an input whose lineages
differ. `binnify --level genome`, whose contigs are the genomes, gives each
genome the lineage it had, unless stale. `annotate`, `normalize`, `qc`,
`dendrogram`, `write_clusters`, `write_links`, `write_scaffolds`,
`write_markers` and the `.mmetacool` entries keep them as stored. `create` and
`collect` write maps without lineages, and `extract`, `aggregate` and `flatten`
write plain cooler files. metacooler 0.6.0 and earlier, which know nothing of
this group, keep it as stored: lineages whose contigs such an edit moved are
not shown, and those of the genomes it renumbered neither.

### `/sequences` group { #sequences }

Optional. The sequences of the map's contigs: the bases of each, as the
assembly the map was made from has them, or the md5 of each alone. `create`
stores them from the assembly it is given (`--fasta`): their bases, or with
`--no-sequences` their md5s alone. `metacooler.write_sequences` stores them in
a map from its assembly, and `metacooler.drop_sequences` removes them
(`metacooler.io.sequences`; `metacooler sequences add` and `drop`). They are
read back with `MetaCooler.sequences`, the contigs or ranges of them named
(`"c1:100-200"`, from 0, the end excluded), and `metacooler sequences export`
(`metacooler.export_sequences`) writes them as FASTA or UCSC 2bit: contigs,
ranges of them, loci, scaffolds, and the contigs of each genome or cluster, as
they are, stitched or scaffolded. A map that holds them needs no assembly
beside it.

The bases are packed four to a byte, as a `.2bit` file packs them: a quarter
of a byte per base (44 MB for an assembly of 174 Mbp). Their md5s alone name
the assembly without holding it, in a few bytes per contig: an assembly given
later is checked against them (`metacooler sequences check --fasta`,
`metacooler.check_assembly`; `metacooler sequences export --fasta` refuses an
assembly whose bases are not the map's).

```
/sequences
├── @digests                 ← JSON object: what the rows were the contigs of
├── contigs/                 ← one row per contig of the map
├── packed                   ← with the bases: the bases, four to a byte
├── nblocks/                 ← with the bases: the runs of N
├── maskblocks/              ← with the bases: the runs of lower-case bases
└── exceptions/              ← with the bases: every other symbol
```

**`@digests`**, a JSON object: the digest of `contigs` when the sequences were
written, as a link set records it (see [`/links`](#links)). Sequences whose
contigs a writer that does not know them renamed or moved are not shown,
rather than named wrong ([Digests](#digests)).

**`contigs/`**, one row per contig of the map, in its order:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `length` | `int64` | Its number of bases: the contig's `/contigs/length`. |
| `md5` | `S32` | The md5 of its bases, upper-cased, in 32 lower-case hexadecimal digits: the `M5` of a SAM header. |
| `offset` | `int64` | With the bases: the byte of `packed` its bases start at. |

**`packed`**, `uint8`, one-dimensional: the bases of every contig, each
contig's from a byte boundary, at its `offset`, four to a byte, the first in
the highest two bits: T is 0, C 1, A 2 and G 3, as in a `.2bit` file. A
position of `packed` is a base of a contig: base `i` of the contig of row `r`
is position `4 × offset[r] + i`, the two bits of byte `p // 4` from bit
`6 − 2 × (p mod 4)` for position `p`, so that a run or an exception does not
move when the rows of the contigs do. A base that is none of A, C, G and T is
packed as T, and said by a run of N or an exception; so are the positions past
a contig's last base to its next byte boundary, which are no base. `packed` is
stored as it is, unfiltered ([Storage filters](#storage-filters)).

**`nblocks/`** and **`maskblocks/`**, the runs of N, and of lower-case bases,
sorted by start, each past the end of the one before, and each within one
contig (an `n` is in both):

| Dataset | dtype | Description |
|---------|-------|-------------|
| `start` | `int64` | Its first base: a position of `packed`. |
| `length` | `int64` | Its number of bases: 1 or more. |

**`exceptions/`**, every base that is none of A, C, G, T and N, in either
case — an IUPAC code such as R or Y, a gap (`-`), a pad (`*`) or any other
printable symbol — sorted by position, each once, none in a run of N:

| Dataset | dtype | Description |
|---------|-------|-------------|
| `position` | `int64` | The base: a position of `packed`. |
| `symbol` | `S1` | The symbol, upper-cased: printable ASCII (`!` to `~`), but none of A, C, G, T, N, a lower-case letter and `>`. A lower-case symbol is its upper-case one in a run of `maskblocks/`. |

With the md5s alone, `contigs/` holds `length` and `md5`, and the group
nothing else; with the bases, `contigs/` holds `offset` too, and the group the
four other members. The tables hold their columns alone. A `.2bit` file has no
exceptions: `metacooler sequences export` writes each as an N.

The bases of a contig are those of its record in the assembly, every
whitespace (spaces, tabs and line ends) removed. A contig that the assembly
gives another number of bases than its length in the map, or a byte that is
none of a base, N and a printable symbol, is refused: `create` then writes the
map without sequences, with a warning. An assembly may hold other records than
the map's contigs: only the map's are stored.

The sequences are of the contigs, whatever genome they are in: every writer
that keeps the contigs keeps them — `reassign`, which changes the genomes, as
they are, or their rows moved when it re-groups the contigs (their bases stay
where they are in `packed`); `binnify` by contig and `zoomify`, each level of
which holds its own; `merge`, whose inputs share their contigs, those of the
first input that holds their bases, or else their md5s, and it refuses inputs
whose md5s differ. `binnify --level genome`, whose contigs are the genomes,
gives each the bases of its genome's contigs joined end to end, longest first
(contigs of one length in map order), and their md5: as `metacooler sequences
export --layout stitched --spacer 0` writes them. It cannot compute those from
md5s alone, and a map that stores no more gives none, with a warning.
`annotate`, `normalize`, `qc`,
`dendrogram`, `write_clusters`, `write_links`, `write_scaffolds`,
`write_markers`, `write_taxonomy` and the `.mmetacool` entries keep them as
stored: each entry of a collection holds its own. `collect` writes maps
without sequences, and `extract`, `aggregate` and `flatten` write plain cooler
files. metacooler 0.6.0 and earlier, which know nothing of this group, keep
it as stored: sequences whose contigs such an edit renamed or moved are not
shown ([Digests](#digests)).

`write_sequences` and `drop_sequences` write the map anew beside it, the group
left out, rather than editing it in place: an HDF5 file keeps the bytes of a
dataset it deletes until it is repacked, and no byte of the sequences they
replace or drop is left in the map. `validate()` checks the tables, and that
the bases of each contig lie in `packed`; `metacooler check --deep` reads the
bases and checks the md5 of each (its `sequences` check), as `metacooler
sequences check` does.

### Digests { #digests }

The link sets, `/clusters`, `/dendrograms`, `/scaffolds`, `/markers` and
`/sequences` name the map's genomes, contigs and clusters by their rows. Each records, in its `@digests`
attribute, the digest of what its ids were rows of when it was written —
`genomes`, `contigs` or `clusters/<round>`, as
`metacooler.schema.link_end_digest` computes it (see [`/links`](#links)):

| Group | Digests |
|-------|---------|
| a link set | one per end |
| `/clusters` | `contigs` |
| `/dendrograms` | `contigs`, `genomes` |
| `/scaffolds` | `contigs`, `genomes` |
| `/markers` | `contigs` |
| `/sequences` | `contigs` |

A writer that knows nothing of a group — metacooler 0.6.0 or earlier, another
tool — may keep it as it was while it renames, moves or reorders those units:
its ids then name other units. Such a group **no longer matches the map**, and
it is not refused, but not shown either: blank rather than wrong.

- The readers do as if the map did not hold it — `MetaCooler.link_sets`,
  `clusters`, `cluster_rounds`, `dendrograms`, `scaffolds`, `markers`,
  `sequences` and `dump` — and
  say so once, in a warning; `MetaCooler.links(name)` raises a `KeyError`
  that says why. `MetaCooler.unmatched_groups` lists them, with what changed.
  A link set of a round of `/clusters` is not shown when `/clusters` is not.
- `validate()` checks their structure, not their ids against the map; and
  `metacooler check` names them (its `group ids` check).
- The writers that carry them to a new map (`binnify`, `merge`, `reassign`)
  or renumber them in place (`reassign`, and `write_clusters` for the link
  sets of a round) drop them, with a warning naming the tool that wrote them:
  renumbered with the digests of the map written, they would look current.
  Every other writer keeps them as they are, still not shown.

Write such a group again with the tool that wrote it, or remove it
(`metacooler.drop_links`, `drop_clusters`, `drop_dendrograms`,
`drop_scaffolds`, `drop_markers`, `drop_sequences`). A `/clusters` or `/dendrograms` group written by
metacooler 0.6.0 or earlier records no digest, and is read as it is.

### Storage filters { #storage-filters }

Every dataset is chunked and compressed with gzip (level 6) behind the shuffle
filter: cooler's defaults, which it applies to `/bins` and `/pixels`, and which
metacooler applies to the datasets it writes itself (`/genomes`, `/contigs`,
`/bins/chrom`, `indexes/chrom_offset`, `indexes/genome_offset`). HDF5 filters
are transparent to readers, so this is not part of the format's contract: a
file whose metacooler tables are stored uncompressed (as every file written
before this change is) reads and validates exactly the same.

`/sequences/packed` is the exception: stored as it is, contiguous and
unfiltered. Its bases are packed four to a byte already, and gzip would save
3% of them, for a second per 170 Mbp written and a third of one per read of
them all.

### Identity check

A file is a valid `.metacool` if and only if:

1. It is a valid HDF5 file.
2. `f.attrs["metacooler-format"] == "HDF5::MetaCooler"`.
3. The `/genomes` group exists.
4. It passes `metacooler.schema.validate()` without raising.

```python
import metacooler

print(metacooler.is_metacooler("gut_T0.metacool"))  # True
```

---

## `.mmetacool` — multi-sample collection

A `.mmetacool` file is a container for multiple `.metacool` datasets, stored
as HDF5 groups. It is **not** itself a valid cooler file.

### Top-level structure

```
file.mmetacool  (HDF5)
├── @attrs
│   ├── format          = "HDF5::MMetaCooler"
│   └── format-version  = 1
│
└── /entries
    ├── <entry_name_1>   ← full metacooler (same layout as a .metacool root)
    ├── <entry_name_2>
    └── ...
```

Each entry under `/entries` contains a complete metacooler: its own `/genomes`,
`/contigs`, `/bins`, `/pixels`, `/indexes`, and top-level attributes. Entries
are independent; they do not share data.

### Addressing entries

Use the `::` URI syntax to address a specific entry:

```bash
metacooler info gut_T0.mmetacool::entries/rep1
```

```python
mc = metacooler.MetaCooler("gut_T0.mmetacool::entries/rep1")
```

A plain path, `gut_T0.metacool`, is the map at the root of its file (the
group `/`). `gut_T0.mmetacool::`, or the bare path, is the collection itself,
which only the commands that describe it take (`ls`, `tree`, `attrs`, and
`annotate`, on every entry).

### Multi-resolution files (zoomify output)

`metacooler zoomify` produces a `.mmetacool` file where each entry is named
after its bin size:

```
gut_T0_multireso.mmetacool
└── /entries
    ├── 1000    ← base resolution
    ├── 2000
    ├── 4000
    └── 8000
```

### Identity check

```python
print(metacooler.is_mmetacooler("gut_T0.mmetacool"))  # True
```

---

## Contig ordering strategies

The order of contigs in `/contigs` and `/bins` is fixed at creation time and
stored in the `contig-ordering` attribute. Merging two files requires identical
ordering. `reassign` is the one command that can change it after the fact: a
re-grouping rewrites the rows into the named strategy, and `--layout keep`
downgrades the attribute to `custom` rather than let the file keep claiming a
grouping its rows no longer have.

| Strategy | Description |
|----------|-------------|
| `genome-then-length` | Group by genome (alphabetical), longest contig first within each genome. **Default.** |
| `genome-then-alpha` | Group by genome (alphabetical), contigs alphabetical within each genome. |
| `fasta` | Preserve the order of contigs as they appear in the FASTA or pairs header. |
| `alpha` | All contigs sorted alphabetically, ignoring genome assignment. |
| `cool` | Preserve the exact contig order of the input cooler. `create cool`, and `collect` — where every input is one genome, genomes are laid out in `genome_id` order, and each keeps its input's contig order, so the layout is genome-grouped even though `cool` is not declared as such (until a `reassign` scatters a genome — see [`reassign`](cli.md#reassign-layout)). |
| `custom` | Row order inherited from an earlier layout and no longer described by any strategy. Written by `reassign --layout keep` when the new assignment breaks genome grouping; not a value `create` can produce. |

---

## The `metadata` attribute { #metadata }

The root `metadata` attribute is a JSON object. Every key in it is user
metadata — from `--metadata` files, `metadata add`/`load` — except four that
metacooler writes itself. `--metadata` and `metadata add`/`load`/`remove` refuse
to set or remove those four; `metadata list`/`get` read them like any other key.

| Key | Written by | Content |
|-----|------------|---------|
| `commands` | every command that writes a map | List of the command lines that produced the file, oldest first, the last 16 ([below](#history)). Carried forward by every derived map. |
| `qc` | `create`, `collect`, `qc --store`, `reassign`, `merge` | The contact-quality block ([below](#qc-block)). |
| `reassign` | `reassign` | List, one entry per run, oldest first, the last 16, a run that moves nothing again adding none ([below](#history)): `source` (the map reassigned), `table` (the assignment table; empty when the API was given a mapping), `round` (the clustering round the assignment came from, when it came from one), `layout` (the `contig-ordering` written) and `n_contigs_reassigned`. |
| `annotate` | `annotate` | List, one entry per run that changed the map, oldest first, the last 16 ([below](#history)): `genomes_table` and `contigs_table` (the tables given, or `null`), `replace` and `missing` (the options used), and `added`, `replaced`, `dropped` — the columns affected, each as `<table>.<column>` (e.g. `contigs.gc`). A run that changes nothing records nothing. |

### The history is bounded { #history }

`commands`, `reassign` and `annotate` each keep their last 16 entries
(`metacooler.schema.HISTORY_LENGTH`): a run that adds one drops the oldest
beyond 16. And a reassignment run again, which moves no contig, adds no
`reassign` entry when the last one records it — the same `source`, `table`,
`round` and `layout` —, as a map re-binned in place from the same assignment
run after run is: the entry is there, and the run changed nothing. A map
updated in place again and again so holds a history of constant size, where
it held every run's entries and grew with them. A map written by
metacooler 0.5.0 or earlier may hold longer lists, which its next run trims
to their last 16 entries.

## Contact-quality block { #qc-block }

`create` records where the library's contacts landed, and `metacooler qc`
recomputes it on demand. It occupies three places in the file, all optional —
a file written with `--no-qc` has none of them.

**`metadata["qc"]`**, a JSON object inside the root `metadata` attribute,
alongside the `commands` provenance list:

| Key | Meaning |
|-----|---------|
| `version` | Block schema version (currently `2`; version 1 counted a contact between two different `__unbinned__` contigs as intra-genome rather than inter-genome). |
| `source` | `"pairs"` — measured on read positions by `create pairs`, before binning — or `"pixels"`, measured between bin midpoints. |
| `distance_threshold` | Short/long intra-contig split, in bp: a contact is long-range when its ends are at least this far apart. The default depends on `source`: 1001 for `"pairs"` (more than 1 kb apart, as MetaTOR's `mge` counts the pairs within a contig; 10 000 before metacooler 0.4.0), 10 000 for `"pixels"`: its distances run between bin midpoints, and at or below the bin size little but the diagonal is short-range. A block keeps the threshold it was tallied at. |
| `n_contacts` | Total contacts classified. |
| `intra_contig_short`, `intra_contig_long`, `inter_contig_intra_genome`, `inter_genome` | The four mutually exclusive categories; they sum to `n_contacts`. |
| `intra_contig`, `inter_contig`, `intra_genome` | Convenience sums of the above. |
| `trans_contig_ratio` | The "3D ratio": `inter_contig / n_contacts`. |
| `*_fraction` | Each category's share of `n_contacts`. `null` on an empty file. |
| `binsize` | Bin size at measurement time (pixel source). |
| `n_pairs_read`, `n_pairs_discarded` | Pairs seen and dropped while binning (pairs source), so the denominator the ratio does *not* use stays visible. Summed over every pairs file when `create pairs` reads several, and over the inputs of `merge`. |

**`/genomes` columns**, one row per genome:
`qc_intra_contig_short`, `qc_intra_contig_long`,
`qc_inter_contig_intra_genome`, `qc_inter_genome` (`int64`), and
`qc_intra_genome_ratio` (`float64`, `NaN` for a genome with no contact). An
inter-genome contact is credited to both genomes involved, so these columns sum
to more than the file-level totals.

**`/contigs` columns**, one row per contig: `qc_intra_contig_short` and
`qc_intra_contig_long` (`int64`; `float64` on a map with float counts), the
same split contig by contig. A contig's contacts with itself are credited to
its genome, so each `/genomes` column of that name is the sum of this one over
the genome's contigs, and the column totals are the block's
`intra_contig_short` and `intra_contig_long`. Written with the block by every
command that stores one (`create`, `collect`, `qc --store`, `reassign`, and
`merge` when every input has both, as numbers adding up to its block); maps
written by metacooler 0.2.0 and earlier do not have them. These two are the
only `qc_*` columns metacooler writes to `/contigs`: any other (`qc_pass`,
from a `--contigs` table) is user metadata — every writer keeps it, `annotate`
can drop it, and `merge` compares it like any metadata column.

These two categories are the only ones that do not depend on the
contig-to-genome assignment, which is why they are kept per contig:
[`reassign`](cli.md#reassign) carries them over, sums them per new genome and
re-measures only the two inter-contig categories from the pixels — exactly, at
any bin size — so a `source="pairs"` block keeps its split measured on read
positions, and every other key of the block (`source`, `distance_threshold`,
`binsize`, `n_pairs_read`, `n_pairs_discarded`) is kept as it was. A source
without these columns (or whose columns no longer add up to its block) has
its block recomputed from the pixels instead, and loses the split measured on
read positions.

All three are statements about one specific pixel table, so `binnify` drops
them from its output instead of carrying them forward. `merge` sums them
instead: a merged map's contacts are its inputs' put together, every count of
the block, of `/genomes` and of `/contigs` adds up over libraries, and every
fraction and ratio is recomputed from the sums. The result is what a single
tally of every input's contacts gives — `create pairs` given every library's
pairs at once or, for blocks measured on pixels, `qc --store` on the merged
map. That takes blocks counted alike: the same `version`, `source` and
`distance_threshold`, and the same keys, `binsize` aside (kept when every input
records the same value), with each block holding together with its columns.
Otherwise `merge` drops them, with a warning that says why (see
[`merge`](cli.md#merge-qc)). It ignores `qc_*` columns when it compares the
inputs' `/genomes` and `/contigs` tables for compatibility — two libraries over
one assembly legitimately differ there. The names are reserved: a user table
column called `qc_intra_contig_short`, say, is stored as
`user_qc_intra_contig_short`.

!!! note "P(s) is a companion file, not part of the format"
    `create pairs` also writes a per-MAG P(s) curve, but as a plain TSV beside
    the map (`gut_T0.metacool` → `gut_T0.ps.tsv`), never inside the HDF5. It is
    measured at base-pair resolution from the read positions, so it holds
    detail the binned file cannot represent, and it is a plotting input rather
    than something any reader of the map needs. See [`ps`](cli.md#ps).

## In-place writes { #in-place-writes }

A writer that edits a map in place — `annotate --inplace`, `reassign
--inplace`, `normalize`, `metadata add|remove|load`, `qc --store`, the
collection commands `cp`, `mv` and `rm`, and from Python
`metacooler.store_weights`, `write_clusters`, `drop_clusters` and the entry
functions — takes the map's lock before it reads the map, and writes through a
staged copy beside it:

| File | What it is |
|------|------------|
| `<map>.lock` | The map's lock, a JSON object naming its holder: `pid`, `host`, `machine_id` and `pid_ns` (where the process runs: a machine id and a PID namespace tell two machines, or containers, that share a host name), `boot_id` and `pid_start` (to know a process from a later one of the same pid), `start` (ISO 8601), `command` and `uuid` — each where the system tells it. Created exclusively (`O_EXCL`) and written whole, removed when the edit ends, by its holder only. Beside the map's real file: an edit through a symbolic link locks, and replaces, its target. An entry of a `.mmetacool` shares its collection's lock. |
| `<map>.lock.takeover` | The guard a process holds while it takes over a stale lock, naming it as a lock does. |
| `.<map>.<uuid>.<n>.d/` | A private directory (mode `0700`, keeping the set-group-id bit its directory gives it) holding the edited map: a fresh copy of the map (every object copied as stored, so the space earlier edits left in the map is left behind), edited, validated in full, given the map's owner and group (where the process may: a warning names what it may not), mode and extended attributes (POSIX ACLs included), synced, then renamed over the map. cooler's temporary files (`tmp*.multi.cool`, when a re-grouping writes a new map) are written there too. `<uuid>` is the lock's, `<n>` numbers the edits made under it. The edit removes it when it ends, whatever ends it; a process killed outright cannot, and the next holder of the lock removes it. In an edit session, it also holds the staged map's own lock, `<map>.lock`, which names the session's process and, as `staged_for`, the file the session writes. |

- **Holders.** A lock held by a live process, or by another thread of the
  same process, is refused, by name. A lock of this host is *stale* when its
  holder is gone: its `pid` runs no process, or a later one (another
  `pid_start`), or it is of an earlier boot (another `boot_id`), or it names
  this very process but none of its locks. A stale lock is taken over, with a
  warning, by one process exactly: under the takeover guard, created
  exclusively, the lock is read again and removed only if it is still the
  stale one, then every contender creates the lock exclusively. A guard whose
  holder is gone, or that says nothing, is refused by name: delete it once no
  process writes the map. A lock of another host — or of another machine or
  PID namespace under the same host name, or one that does not say where its
  holder runs — is never broken, nor any lock on Windows, where a process
  cannot be checked without stopping it: the refusal names the lock and the
  staging directories to delete once that process is gone. A lock file that
  holds no JSON object (after a moment: its creator may be writing it) is
  refused too.
- **What a killed writer leaves.** A process killed outright, or by `SIGTERM`
  (metacooler sets no signal handler), leaves its lock and its staging
  directory. Whoever takes the lock next — by a takeover, or after the lock
  was deleted by hand — removes every `.<map>.<uuid>.<n>...` of another uuid
  than its own, naming each (and naming any it cannot remove): whoever left
  it no longer holds the lock.
- **Re-entrant.** The thread that holds a map's lock (`metacooler.lock(path)`,
  as metaTOR holds it for a whole run) calls the writers, which take the lock
  unless their caller holds it. Another thread is refused, and so is the same
  thread through another path to the same lock file (a bind mount: a map has
  one path while its lock is held). A forked child holds none of its parent's
  locks, and neither releases them nor removes what its parent staged.
- **Interrupts.** A lock or a takeover guard is removed by whatever stops its
  holder as soon as it is created, `KeyboardInterrupt` included, if it is
  still its own. Only an interrupt in the instant between a lock's creation
  and the start of the block it guards — a few bytecodes — leaves it held by
  the live process until it ends; the lock is then stale, and taken over.
- **What was read, and what was written meanwhile.** A writer refuses to copy
  a map that changed since it read it for the edit (`MapChangedError`);
  `store_weights(source=...)` names the map weights were computed from, which,
  when it is not the map written (another file or entry, or the map as it was
  before an edit session began), must have the bins of the map written: the
  same contig name, start and end, bin by bin. A copy that a program writing
  the map without metacooler's lock (`cooler balance`, say) tore is refused as
  soon as it is made, and the map is checked once more just before the
  rename: such a write while the copy is edited makes the edit fail
  (`MapChangedError`), and the map keeps that program's write. Only a write in
  the instant between that check and the rename goes unseen.
- **Outputs.** A writer of a new map at a path — `create`, `collect`,
  `reassign -o`, `annotate -o`, `binnify`, `zoomify`, `aggregate`, `extract`,
  `merge`, `flatten`, `stack`, `to_cooler`, `cp` into a new collection —
  takes no lock. It checks the lock of that path, `PATH.lock` beside the path
  (the lock `metacooler.lock(PATH, follow_symlinks=False)` takes, a link
  there not followed), before it writes, and again right before it renames
  its output into place where it stages one: it refuses (`MapLockedError`,
  naming the holder) a lock that another thread, a live process, or a
  process this host cannot check (another host, machine or PID namespace)
  holds — an edit session writing there (`staged_edit(output=PATH)`, which
  takes that lock), or a run that holds it (as metaTOR holds its
  `--output-map`'s) —, and writes past a lock whose holder is gone and a
  file under that name that names no process (another tool's lock file).
  So a writer killed outright leaves nothing that stops the next one, from
  any host. Two writers of one new path are not serialized: both write it;
  where each stages its output (`create`, `collect`, `reassign -o`,
  `annotate -o`, `zoomify`, `stack`) the last rename wins, and the others,
  which write their output in place as cooler does, may leave a file mixing
  both — give two runs two paths, or hold the path's lock around each.
- **Symbolic links.** An in-place edit through a symbolic link edits its
  target — lock, staging directory and replacement are beside the target —
  and the link keeps pointing at the edited map. An output path (`-o`,
  `output=`) that is a link — dangling or not — is an existing output:
  replaced, never written through. With `--force` (and from a writer that
  has no such option, which replaces its output anyway: `flatten`,
  `aggregate`, `extract`, `merge`, `to_cooler`) the link is removed before
  anything writes there, its target left as it is — or, by a writer that
  renames its output into place (`create`, `collect`, `reassign -o`,
  `annotate -o`, `zoomify`, `stack`), replaced by that rename, so that a run
  that fails leaves it as it was; without `--force`, it is refused.
  An output that is a directory, a device or a FIFO — or a link to one, such
  as `/dev/stdout` — is refused by every writer, with `--force` or without:
  it is never removed.
  A new collection (`cp` into one, `create_mmetacool` without `force`) is
  created exclusively: one another writer created meanwhile is never
  truncated.
- **Hard links.** An in-place edit replaces the map with a new file, so a hard
  link to it is split: the name edited holds the edited map, every other name
  the map as it was. Each name has a lock of its own; give a map one name.
- **Edit sessions.** `metacooler.staged_edit(map)` opens one staged copy for
  several edits: every writer given its path, from the same thread, writes
  into it directly — no copy, no validation and no lock of its own — and the
  session validates it once and renames it once (see
  [Several edits at once](cli.md#staged-edit)); a session whose staged map is
  as it was copied — its inode, size, and times of modification and change —
  leaves the map as it is, whatever ran. A writer that records a map (`reassign`'s history, `binnify`'s)
  names the session's map — the map edited, an entry's URI included, or the
  map copied out — never the staged path. The staged map's own lock, held by
  the session's thread as any lock it holds, refuses it to any other process,
  a forked child included, and to another thread; the session's thread may
  write it whole, as an output (`reassign(map, table, output=staged,
  force=True)`, or a session with `output=` the staged map). A write of the
  map itself from the session's thread is refused, and so is an output
  written over the map a session of that thread edits or copies out, or over
  its output. A writer that fails once
  it has the staged map fails the session: even if its error is caught, the
  session writes nothing when it ends (`RuntimeError`), since the staged map
  may hold part of that write. With `output=PATH` the edited map goes to
  `PATH` instead, an entry of a `.mmetacool` as a standalone `.metacool`: the
  session then holds `PATH`'s lock (`PATH.lock`, beside the path itself: a
  link there is replaced; the lock `metacooler.lock(PATH,
  follow_symlinks=False)` takes, which the session re-enters) and stages
  beside `PATH` — so that whoever takes that lock next removes what a killed
  session left there —, and takes no lock of the map, which it only reads:
  the map's state is taken before `planned` is checked, and its copy checked
  untorn against it, so that what was planned on is what is copied; a map
  opened on it as it was copied stays current for the session, whatever is
  written to the map since. Without `force`, a file created at `PATH` while
  the session ran is kept: checked right before the rename, it fails the
  session (`FileExistsError`).
- **What a weight depends on, in a session.** Each write of a session is
  logged with the entry it wrote (the whole file, for a plain map) and what
  it changed of what a weight may depend on (`depends_on`): `store_weights`,
  `write_clusters`, `drop_clusters` and `metadata` change none of it;
  `annotate`, the `/contigs` columns it adds, replaces or drops; `qc
  --store`, its `qc_*` columns; a relabelling `reassign`, `genome_id` and
  its `qc_*` columns; anything else — a re-grouping, a new map written over
  the staged map, a raw `h5py` write — anything, in the whole file.
  `store_weights(source=mc)` is then refused (`MapChangedError`) when `mc`
  holds the map as it was before a write of the weight's own entry that
  changed what the weight depends on: `mc` opened on the staged map, a
  write after it was read (so several weights may be computed from one
  read, and stored one after the other); `mc` opened on the map the
  session copied, any write of the session, whenever `mc` was opened and
  whatever was written to that map since (none of the session's writes is
  ever in it); `mc` of another file, a write after it was opened.
- **Reads.** `MetaCooler` records the file it opened (device, inode, size,
  modification time) and checks it before and after every read — each chunk
  cooler reads, cooler's own opens (`balance_cooler`'s chunks), `info`, each
  table — refusing (`MapChangedError`) a file that was replaced or written
  meanwhile: metacooler reads the pixels a chunk at a time, so a read across a
  replacement would mix the bins of one map with the pixels of the other.
  What it reads once and keeps — its tables (`genomes`, `contigs`,
  `clusters`, ...), `bins()`, the offset indexes behind `contig_extent` and
  `genome_extent`, what cooler keeps (`chromnames`) — is checked on every read
  of it as well. What a map writes through its own `open("r+")` (under the
  lock, unstaged) is not a change: what it kept is read again. Open the map
  again to read the new one. `merge` and
  `collect`, which read their inputs by path, check them unchanged once they
  are read, and write nothing otherwise.
- **The cost.** An edit copies the file once, so it needs a writable
  directory, room for one copy of the map beside it (the map and its copy, at
  the peak), and the time of the copy and of a full validation — once per
  edit, or once per edit session. The copy is made object by object, so it
  leaves behind the space that earlier edits left in the map (HDF5 never
  reclaims what an edit replaces): a map holds at most what its last edit, or
  session, replaced, and does not grow from one edit to the next — its
  history is bounded too ([above](#history)), and its `metadata` attribute
  is rewritten where it is stored, so that a value of the same size takes
  the same space (with HDF5 1.14 or newer: HDF5 1.12 leaves the old value
  behind however it is rewritten, within what one edit replaces).

## The report of a map { #the-report-of-a-map }

[`metacooler report`](cli.md#report) writes the report of one map, named after
its sample (the map's name without `.metacool`, or the entry's name for an
entry of a collection), in its output directory:

- `<sample>.report.txt`: every number of the report, for scripts;
- `<sample>.report_mqc.yaml`: the map's row of MultiQC's General Statistics
  table;
- `<sample>.report.html`: a page to read the map with, whose plots plotly.js
  draws, loaded from its CDN: offline, it keeps its numbers and tables.

They are written by [chromokit](https://github.com/js2264/chromokit)'s report
kit, as every tool of the project writes its own, metaTOR's included.

### `<sample>.report.txt` { #reporttxt }

A header of comments, then sections, `[name]`, each a key and its value per
line, then tables, `[table: name]`, each a header and a row per line, their
fields aligned on spaces. `NA` is a missing value. An integer is written as
one, a `_pct` with 2 decimals, a `_ratio` with 4; lengths are in `_bp`; a text
holds on one line, and a table's field writes its spaces as `_`.
`metacooler.read_report` reads it back, its values as text.

Its `format_version`, now 1, is raised when a key, a column, a unit or a
MultiQC column changes or goes; one that comes does not raise it.

| Section | Key | Unit, or what it is | MultiQC column |
|---|---|---|---|
| `report` | `format_version` | the format of this file and of `report_mqc.yaml` | |
| | `sample` | the sample's name | the row's name |
| | `map` | the map's path, or its entry's URI | |
| | `metacooler_version` | the version that wrote the report | |
| | `written` | when, in local time (`YYYY-MM-DDTHH:MM:SS`) | |
| `run` | `generated_by` | what wrote the map (`metacooler-0.4.0`) | |
| | `created` | when it was written | |
| | `assembly` | its assembly's name (`unknown` if none was given) | |
| | `bin_type` | `fixed` or `variable` | |
| | `bin_size_bp` | bp; `NA` for bins of variable sizes | |
| | `contig_ordering` | the order of its contigs (`genome-then-length`, …) | |
| | `storage_mode` | cooler's, `symmetric-upper` | |
| `commands` | `command_1`, `command_2`, … | the command lines that wrote the map, in order (its `metadata.commands`) | |
| `genomes` | `genomes` | genomes, `__unbinned__` aside | **Genomes** |
| | `genomes_bp` | bp: their length | |
| | `unbinned_contigs` | contigs that no genome has | |
| | `unbinned_bp` | bp: their length | |
| | `binned_pct` | % of the contigs' length in a genome | |
| `contigs` | `contigs` | contigs | **Contigs** |
| | `contigs_bp` | bp: their length | |
| | `contig_n50_bp` | bp: N50 | |
| | `contig_l50` | contigs: L50 | |
| | `longest_contig_bp` | bp | |
| `bins` | `bins` | bins | |
| `contacts` | `contacts` | contacts: the sum of the pixels' counts | **Contacts** |
| | `pixels` | pixels | |
| `qc` | `stored` | `true` for the [QC block](#qc-block) the map stores; `false` for one computed from its pixels | |
| | `source` | `pairs` or `pixels`: where its distances were measured | |
| | `distance_threshold_bp` | bp: from it on, a contact within a contig is long-range | |
| | `classified_contacts` | contacts it counts | |
| | `intra_contig_short`, `intra_contig_long`, `inter_contig_intra_genome`, `inter_genome` | contacts in each of [the four categories](#qc-block) | |
| | `trans_contig_ratio` | the share of the contacts between two contigs, the "3D ratio" | |
| | `intra_genome_pct` | % of the contacts within a genome | |
| | `inter_genome_pct` | % of the contacts between two genomes | **Inter-genome** |

| Table | Columns |
|---|---|
| `genomes` | one row per genome of `/genomes`, `__unbinned__` included: `name`; `length_bp`; `contigs`; `bins`; its contacts in each of the four categories (`intra_contig_short`, `intra_contig_long`, `inter_contig_intra_genome`, `inter_genome`), each unbinned contig counting as a genome of its own; and `intra_genome_ratio`, the share of its contacts that stay within it |
| `ps` | the contact probability by distance, the map's contigs pooled, between bins: `distance_bp`, the geometric middle of a distance bin; `contacts` in it; `bin_pairs` that could hold them; `probability` |

### `<sample>.report_mqc.yaml` { #report_mqcyaml }

[MultiQC](https://multiqc.info)'s custom content (`id: metacooler`,
`plot_type: generalstats`): the map's row of its General Statistics table,
with the four columns above. Every map's file carries the same `id`, so
`multiqc DIR` merges the maps whose reports it finds into one table, and a
sample that hicstuff and metaTOR report under the same name gets their columns
on the same row.

## Cooler compatibility detail

The compatibility mechanism relies on two things written by metacooler at file
creation time:

1. **Soft link** `/chroms → /contigs`: cooler looks up `/chroms` for the
   chromosome reference table. The soft link redirects it transparently to
   `/contigs`. metacooler writes it *relative* (`contigs`), so it keeps
   resolving when a map is copied into an `.mmetacool` entry, and `validate()`
   requires it to resolve to the map's own `/contigs`.
2. **`format = "HDF5::Cooler"` attribute**: cooler's `is_cooler()` check passes.

The consequence is that `cooler.Cooler("gut_T0.metacool").chroms()[:]` returns
the contigs table, and all cooler range queries work at contig resolution.
The genome hierarchy is invisible to cooler.

### Names must be ASCII

Because `/contigs` *is* cooler's `/chroms`, it inherits cooler's assumption
about the text it holds: cooler decodes those byte columns with an ASCII
`.astype("U")`. A single non-ASCII byte anywhere in the group — in `name` or in
any extra metadata column — therefore yields a file that satisfies every
structural rule above and still raises `UnicodeDecodeError` in
`cooler.Cooler()`, and so in `MetaCooler()`, which opens through it. Genome
names are subject to the same rule for the opposite reason: cooler never reads
`/genomes`, but `aggregate --level genome` writes those names into a `.cool` as
chrom names, where the encode fails instead of the decode.

So, in both directions:

| Where | Rule |
|-------|------|
| `/contigs`, every string column | ASCII only |
| `/genomes/name` | ASCII only |
| `/genomes`, extra metadata columns | any UTF-8 — cooler never sees them |
| HDF5 attributes, metadata JSON | any UTF-8 |

`create` refuses non-ASCII names before it bins anything, `validate()` refuses
them on read, and `check` reports them; the limitation is upstream, in cooler,
but a file that breaks it is one metacooler can write and then not open, which
is the one thing this format promises never to do.
