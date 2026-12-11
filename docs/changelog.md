# Changelog

Every change a user can notice, by version, in
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/)'s format. Versions
follow [semantic versioning](https://semver.org): before 1.0, a minor release
may break the interface, a patch release never does.

## Unreleased

## [0.7.1] - 2026-12-11

### Added

- **Release candidates**: a version can come first as `X.Y.ZrcN`
  (`bump-my-version bump --new-version X.Y.Zrc1`), on PyPI, where pip and uv
  install it only when asked (`pip install --pre metacooler`).
  ([#52](https://github.com/js2264/metacooler/pull/52))
- **One command writes every sequence of a map: `metacooler sequences
  export`.** From the sequences the map stores, or from the assembly it was
  made from (`--fasta`), it writes as FASTA or `.2bit`: every contig, or those
  of `--contigs`; a range of a contig, `name:start-end` (from 0, the end
  excluded, as BED, cooler and `dump --range` count them); the loci of a BED
  file (`--regions`), reverse-complemented on the `-` strand; scaffolds, or
  ranges of them (`--scaffolds`); the contigs of genomes (`--genomes`,
  `--filter`); and genomes, or the clusters of a clustering round (`--round`,
  `--clusters`, new), each as its contigs, as one stitched record
  (`--layout stitched`, `--spacer`) or as its scaffolds then what no scaffold
  holds of its contigs (`--layout scaffolds`), with the contigs in none
  (`--unbinned`). It writes to `-o`, to the standard output when `-o` is left
  out, or one `<name>.fa` per genome or cluster (`--split`); `--prefix` names
  each record `<genome>|<name>`, which lets one file hold clusters that share
  contigs. `metacooler.export_sequences` takes the same, and `groups=` for
  groups of contigs the map does not hold yet; it returns the number of
  records written. `MetaCooler.sequences.fetch` reads ranges too. See
  [`sequences export`](cli.md#sequences-export).
  ([#53](https://github.com/js2264/metacooler/pull/53))
- **`clusters list`, `links list`, `markers list` and `taxonomy list`**, as
  `normalize list` lists the weights: a row per clustering round (the tool
  that made it, its clusters, the contigs they hold and their length, whether
  it is a curation round, whether its clusters are the map's genomes), per
  link set (its ends, its links and columns, its tool, what it was found
  from, the units it left unresolved), per marker set (its markers, the
  contigs they were found on, the genomes whose quality it gives) and per
  tool that found the lineages (its version and database, the genomes it
  classified). `--json` prints them for a script, with what each stores.
  `metacooler.io.clusters.describe_rounds`,
  `metacooler.io.markers.describe_marker_sets` and
  `metacooler.io.taxonomy.describe_sources` return the same, and
  `MetaCooler.link_sets` the link sets. Their titles, and `normalize list`'s,
  name a map by its file, and its entry in a collection.
  ([#53](https://github.com/js2264/metacooler/pull/53))

### Changed

- **`metacooler --help` answers in a fifth of the time** (0.2 s rather than
  0.9 s), each command's help too: no help page imports numpy, pandas, h5py
  or cooler any more, which the defaults of a few commands' options had
  loaded. ([#53](https://github.com/js2264/metacooler/pull/53))
- **`binnify --level genome` stores the sequences of its contigs, the
  genomes:** each genome's contigs joined end to end, longest first, as
  `sequences export --layout stitched --spacer 0` writes them, with their
  md5. It dropped them, with a warning; it still does for a map that stores
  the md5s of its contigs alone, from which those of the joined contigs
  cannot be computed. ([#53](https://github.com/js2264/metacooler/pull/53))
- **`scaffolds export` writes AGP alone, to `-o` or the standard output:**
  the sequences of the scaffolds are written by `sequences export
  --scaffolds` (named scaffolds, or ranges of them) or `--layout scaffolds`
  (the scaffolds of genomes, then the rest of their contigs). Its `--agp`,
  `--fasta` and `--temp-dir` options are gone, `-o` naming the AGP file as it
  does for every command; `metacooler.export_scaffolds(MAP, out)` writes to a
  file, a stream, or the standard output (`out=None`), and returns the number
  of scaffolds written. ([#53](https://github.com/js2264/metacooler/pull/53))
- **A whole contig is checked as its map counts it, a range as bases:**
  reading an assembly, `sequences export` takes a contig written whole, as it
  is or stitched, as the map's when either its bases or every byte but its
  line breaks (as `create --fasta` counted it up to 0.6.0) make its length;
  a range, a locus or a piece of a scaffold must hold the map's number of
  bases, since its coordinates count bases.
  ([#53](https://github.com/js2264/metacooler/pull/53))

### Removed

- **`metacooler fasta` and `metacooler.write_fasta`**, which `sequences
  export` and `metacooler.export_sequences` replace: `--stitch` is `--layout
  stitched`, `--single-file` is one file (`-o`), with `--prefix` to name each
  record after its genome, and a directory of one file per genome is
  `--split -o DIR`. `metacooler.write_fasta(MAP, FASTA, OUT, ...)` is
  `metacooler.export_sequences(MAP, OUT, split=True, fasta=FASTA, ...)`,
  which returns the number of records written rather than the file of each
  genome; the staged files are named `.sequences-*.tmp`. The module
  `metacooler.io.fasta` is gone, and `export_sequences` is defined in
  `metacooler.io.export` (`metacooler.export_sequences` is unchanged).
  ([#53](https://github.com/js2264/metacooler/pull/53))

## [0.7.0] - 2026-12-10

### Added

- **The sequences of the contigs, stored in the map: a map needs no assembly
  beside it.** `create pairs --fasta` and `create cool --fasta` (new) store
  the bases of the map's contigs in a new optional group, `/sequences`: as
  the assembly has them — upper and lower case, N and every other symbol —
  packed four to a byte as a UCSC `.2bit` file packs them (44 MB for an
  assembly of 174 Mbp), with the md5 of each contig, the contigs of the map
  alone. `--no-sequences` stores the md5s alone, a few bytes per contig,
  which name the assembly without holding it. `MetaCooler.sequences` reads
  them back by name (`fetch`, `items`); `metacooler fasta` writes the contigs
  of each genome or cluster from them when it is given no `--fasta`, which is
  no longer required, and checks an assembly it is given against their md5s.
  A new command, `metacooler sequences`, stores them in a map from its
  assembly (`add`, `--md5-only`; `metacooler.write_sequences`), checks them
  or an assembly against them (`check [--fasta]`;
  `metacooler.check_assembly`), writes them as one FASTA or `.2bit` file
  (`export`; `metacooler.export_sequences`) and removes them (`drop`;
  `metacooler.drop_sequences`); `add` and `drop` write the map anew, so that
  no byte of the bases they replace or remove is left in it. `metacooler
  check --deep` checks the md5 of each contig's bases. `reassign`,
  `binnify --level contig`, `zoomify` (each level holds its own) and `merge`
  (which refuses inputs whose sequences differ) carry them with the contigs.
  `scaffolds export -o` writes the sequences of the scaffolds from them when
  it is given no `--fasta`, and `summary` and `tree` show them. `from_pairs`
  and `from_cool` take `fasta=`, `sequences=` and `temp_dir=` (where a
  compressed assembly is copied plain). A map without the group is read and
  written as before. See [the format](format.md#sequences).
  ([#51](https://github.com/js2264/metacooler/pull/51))
- **Link sets: links between a map's genomes, contigs and clusters, stored in
  the map.** A tool that finds links between the units of a map — the
  genomes that host a mobile element, a cluster of a clustering round
  (metaTOR's `host`), pairs of genomes, contigs and the clusters they touch —
  stores each set it finds with `metacooler.write_links(MAP, NAME, LINKS,
  ends=...)`, in a new optional group, `/links`: one row per link, its two
  units as rows of `/genomes`, `/contigs` or of a round of `/clusters`, and
  the tool's own columns (a signal, a share, a flag), directed or not.
  `MetaCooler.link_sets` lists them, `MetaCooler.links(NAME)` reads one back
  with its units named, `metacooler dump -t links` prints them (and `-t all`
  writes `<prefix>.links.tsv`), and `metacooler.drop_links` removes them.
  Each set records what it was found from, and every command that edits a map
  keeps it true: `reassign` renumbers a set with its genomes and contigs and
  drops, with a warning naming the tool that found it, a set of genomes once
  a contig changes genome; `write_clusters` keeps a set of a round it writes
  again with the same clusters, and drops one of a round it changes;
  `annotate`, `normalize`, `store_weights` and `drop_clusters` drop a set only
  when they change what it was found from; `binnify --level contig` and
  `zoomify` carry the sets; `merge` keeps those not found from the contacts.
  A set records what its ids were rows of, so one that an earlier metacooler
  kept as it was while it moved the units is not shown instead of naming
  other units (see below). A map without the group is read and written as
  before. See [the format](format.md#links).
  ([#46](https://github.com/js2264/metacooler/pull/46))
- **Results and labels: `reassign` no longer carries a value computed from a
  genome's old contigs.** A column added to `/genomes` is a result of the
  genome's contigs (a completeness, a contamination, a classification) unless
  `metacooler annotate --label COLUMN` (`annotate(labels=[...])`) makes it a
  label, which names the genome (a sample, a note) and carries the HDF5
  attribute `label`. When `reassign` changes the contigs of a genome, it
  empties that genome's results (`NaN`, or an empty text) and keeps its
  labels, with a warning naming the genomes; a genome renamed or renumbered
  keeps every value. Before, it kept them all, completeness and contamination
  computed for other contigs included. `MetaCooler.labels` lists the labels.
  See [the format](format.md#results-and-labels).
  ([#46](https://github.com/js2264/metacooler/pull/46))
- **Fingerprints: each `/genomes` row says which contigs it was written
  for.** A new column, `/genomes/fingerprint` (`uint64`), holds the XOR of a
  hash of the names of the genome's contigs
  (`metacooler.genome_fingerprints`). Every writer stores it; a reader
  (`MetaCooler.genomes`, `dump`, `show`) counts `length`, `n_contigs` and
  `n_bins` from `/contigs`, and does not show the results and QC columns of a
  row written for other contigs than its genome holds — a tool other than
  metacooler moved a contig — with a warning; `MetaCooler.stale_genomes` names
  those genomes and `metacooler check` reports them (`genome rows`). The next
  `annotate`, `qc --store` or `merge` writes the table as it is read. A map
  without fingerprints is checked by its sizes. A genome-grouped map whose
  contigs are not laid out genome by genome is read as a map in a custom
  order, with a warning, rather than with wrong genome blocks. See
  [the format](format.md#fingerprints).
  ([#46](https://github.com/js2264/metacooler/pull/46))
- **metacooler's columns come first.** `/genomes` lists `name`, `length`,
  `n_contigs`, `n_bins`, `fingerprint` and the QC columns before any other,
  and `/contigs` `name`, `length`, `genome_id` and its QC columns, on disk and
  as read, whatever order an older map holds them in; `qc --store` no longer
  appends its columns after a user's.
  ([#46](https://github.com/js2264/metacooler/pull/46))
- **Scaffolds: the scaffolds of a map's genomes, stored in the map.** A tool
  that scaffolds the genomes of a map — metaTOR's `scaffold`, which orders
  and orients the contigs of each MAG from their contacts — stores them with
  `metacooler.write_scaffolds(MAP, PIECES, circular=..., genomes=...)`, in a
  new optional group, `/scaffolds`: the scaffolds of each genome, circular
  or not, the pieces of its contigs each joins, in order and oriented, with
  the gaps between them, as an AGP file lays them out, and the tool's own
  table of the genomes (a status, a reason a genome was skipped). `metacooler
  scaffolds add MAP --agp FILE` stores those of an AGP file
  (`metacooler.read_agp`), `metacooler scaffolds export` writes them as AGP,
  or as FASTA from the assembly (`metacooler.export_scaffolds`), and
  `metacooler scaffolds drop` (`metacooler.drop_scaffolds`) removes them.
  `MetaCooler.scaffolds` reads them back, with each scaffold's length, each
  contig's rank along the scaffolds of its genome — the order to draw its
  contigs in — and each genome's number of scaffolds, their length, N50,
  largest and circular ones; `metacooler dump -t scaffolds` and `-t pieces`
  print them (and `-t all` writes `<prefix>.scaffolds.tsv` and
  `<prefix>.pieces.tsv`). The group records what the scaffolds were found
  from, and every command that edits a map keeps it true: `reassign` keeps
  the scaffolds of each genome that keeps its contigs, renumbered, and drops,
  with a warning naming the tool that found them, those of a genome that
  loses or gains a contig; `annotate`, `normalize`, `store_weights` and
  `merge` drop them only when they change what they were found from;
  `binnify --level contig` and `zoomify` carry them. Scaffolds whose genomes
  or contigs an earlier metacooler moved are not shown instead of naming
  other contigs (see below). A map without the group is read and written as
  before. See [the format](format.md#scaffolds).
  ([#46](https://github.com/js2264/metacooler/pull/46))
- **Marker genes, and the quality of any group of contigs computed from
  them.** A tool that finds the marker genes of the contigs — metaTOR's
  `markers`, which finds them as miComplete does — stores them with
  `metacooler.write_markers(MAP, SETS, HITS, genes=...)` in a new optional
  group, `/markers`: the markers of each marker set and their weights, the
  markers found on each contig and their copies, and how the genes of each
  contig were called; `metacooler markers add MAP --sets --hits [--genes]`
  stores those that tables list, `metacooler markers drop` (`drop_markers`)
  removes them, `MetaCooler.markers` reads them back,
  `metacooler dump -t markers` prints them and `metacooler tree` lists them.
  Stored by contig, they make the
  quality of every genome, every cluster and any group of contigs, computed
  each time it is read and never stored, so that it follows every
  `reassign`: `MetaCooler.genome_stats()`, `cluster_stats(round)` and
  `group_stats(groups)` give miComplete's completeness, redundancy and their
  weighted forms in the set of the highest weighted completeness, the genes
  called, and whether the quality is the one the tool found, with the N50,
  L50, N90 and L90 of each group's contigs, which a map without markers gets
  too. `metacooler dump -t genomes` and `-t clusters` now end with these
  columns (a stored column of the same name is printed instead), and a dump
  read back as a table of the genomes drops them. `reassign`, `binnify
  --level contig`, `zoomify` and `merge` carry the markers with the contigs.
  A map without the group is read and written as before. See
  [the format](format.md#markers).
  ([#46](https://github.com/js2264/metacooler/pull/46))
- **Taxonomy: the lineage of each genome, stored in the map.** A tool that
  classifies genomes stores the lineage it finds for each — the taxon at each
  rank, `domain`, `realm`, `kingdom`, `phylum`, `class`, `order`, `family`,
  `genus` and `species` — with `metacooler.write_taxonomy(MAP, LINEAGES,
  tool=..., version=..., database=...)`, in a new optional group,
  `/taxonomy`: one lineage per genome, a MAG or a mobile element alike, with
  the tool, version and database that found it. `metacooler taxonomy add MAP
  TABLE... -f gtdbtk|genomad|table` stores those of GTDB-Tk's summaries, of
  geNomad's virus summaries (which classify contigs: a genome takes the
  deepest lineage its contigs all agree on) or of any two-column table
  (`metacooler.read_lineages`); `metacooler taxonomy drop` (`drop_taxonomy`)
  removes them, `MetaCooler.taxonomy` reads them back, `metacooler dump -t
  taxonomy` prints them (and `-t all` writes `<prefix>.taxonomy.tsv`) and
  `metacooler tree` lists them. Each lineage records the fingerprint of the
  contigs it was found for: `reassign`, `binnify`, `zoomify` and `merge`
  carry it to the genome that holds them, renamed or renumbered, and drop it,
  with a warning, when a contig enters or leaves the genome; a lineage whose
  contigs another tool moved is not shown, and `metacooler check` reports it
  (`genome rows`). A map without the group is read and written as before. See
  [the format](format.md#taxonomy).
  ([#46](https://github.com/js2264/metacooler/pull/46))
- **A group whose units changed is not shown, rather than refused or read
  wrong.** `/clusters` now records the digest of the contigs it names, and
  `/dendrograms` those of the contigs and the genomes, as the link sets and
  the scaffolds do. When a tool that knows nothing of such a group — an
  earlier metacooler, a script — renames, moves or reorders those units and
  keeps the group as it was, its ids name other units: the readers
  (`MetaCooler.link_sets`, `clusters`, `dendrograms`, `scaffolds`, `dump`)
  now do as if the map did not hold it, with one warning, and
  `MetaCooler.unmatched_groups` lists it; `validate()` no longer refuses the
  map, and `metacooler check` names the group (`group ids`). `binnify`,
  `merge` and `reassign` drop it rather than carry it with fresh digests,
  and `write_clusters` drops such a link set rather than renumber it; every
  other writer keeps it, still not shown. A group written by metacooler 0.6
  records no digest and is read as before. See
  [the format](format.md#digests).
  ([#46](https://github.com/js2264/metacooler/pull/46))
- **`tree` shows a map's tables as `dump` shows them.** It leaves out
  `/genomes/fingerprint`, which only metacooler reads, and ends `/genomes`,
  `/clusters/table` and `/scaffolds/sequences` with the columns that `dump`
  computes for them each time it reads the map, in italics:
  `* n50, l50, n90, l90, … (computed on read)`.
  ([#46](https://github.com/js2264/metacooler/pull/46))
- **`--filter` reads the statistics that `dump` prints**, which the map
  does not store: `--filter "genomes.completeness >= 0.9"`,
  `"genomes.n50 > 50kb"`, and `"clusters.n50 >= 1Mb"` with `fasta --round`,
  as `dump -t genomes` and `-t clusters` end with them. A stored column of
  the same name is read instead, as `dump` shows it.
  ([#46](https://github.com/js2264/metacooler/pull/46))
- **`network`, `aggregate` and `dendrogram` take a selection: `--genomes`,
  `--contigs` and `--filter`**, as `dump`, `extract`, `ps` and `show` do
  (`genomes=`, `contigs=`, `filters=` from Python). Each then works on the
  selected contigs alone: a contact counts when both its contigs are
  selected, and a genome stands for its selected contigs, so
  `network --level genome --filter "genomes.Completeness > 90" --filter
  "contigs.length >= 1kb"` is the network of the complete MAGs, their short
  contigs left out. `network` keeps the nodes' names, ids and bin ids, the
  whole map's weights for `--balance` and its cutoff for `--drop-spurious`,
  and reads only the selected contigs' pixels; `extract` and then `network`
  could not do this, since `extract` writes a plain cooler, with neither
  genomes nor weights. `aggregate` writes a chromosome per selected contig,
  or per genome with a selected contig, as long as its selected contigs, and
  a genome too long for a cooler (`__unbinned__`, on a large assembly) can
  now be left out with `--filter "genomes.genome != __unbinned__"`, which its
  error says. `dendrogram` clusters the selection, the hits of its units still
  the whole map's, and `--max-leaves` counts the selected units, so a length
  filter brings a genome of too many short contigs back under the bound; the
  selection is stored in `/dendrograms`' `@parameters` (`genomes`, `contigs`,
  `filters`), and a `/contigs` column a filter reads in its `@depends_on`
  when the genomes are clustered, so that an `annotate` replacing it drops
  them. See [Filtering with `--filter`](cli.md#filter).
  ([#47](https://github.com/js2264/metacooler/pull/47))
- **`reassign` records the curation in the map: each reassignment that moves
  a contig stores the genomes it made as a curation round of `/clusters`**,
  `curation_1`, `curation_2`, …, one cluster per genome with its contigs,
  marked `"curation": true`, with the table or round it came from
  (`--record-as NAME` names it, `--no-record` records none; `record=` from
  Python). `dump -t clusters` compares each step with the binning, and
  `reassign --round curation_1` brings one back. A binning tool that writes
  its run's rounds again with `write_clusters` — `metator pipeline` on the
  curated map — replaces its own rounds and keeps the curation rounds, first;
  `write_clusters(..., replace=False)` adds rounds to the map's instead, and
  `drop_clusters(MAP, rounds=[...])` removes some. `MetaCooler.genome_round`
  names the round the genomes are, computed on read: no pointer is stored. A
  round kept whose clusters were split from those of a round that goes loses
  those parents, with a warning. See
  [the format](format.md#curation-rounds).
  ([#46](https://github.com/js2264/metacooler/pull/46))

- **`metacooler clusters add|drop` and `metacooler links add|drop`: clustering
  rounds and link sets from tables.** `clusters add MAP --round NAME` adds a
  round from a contig-to-bin table (`--contigs`, read as `reassign` reads one,
  with its aliases: `vamb`, `semibin`, `dastool`, …) or a members table
  (`--members`, which `dump -t members` writes), with the clusters' own
  columns (`--clusters`: completeness, parents, …), as a curation round that a
  binner's next run keeps; `clusters drop MAP ROUND...` (or `--all`) removes
  rounds. `links add MAP NAME --table T --ends SOURCE,TARGET` adds a link set
  (`--columns`, `--undirected`, `--depends-on`, `--tool`); `links drop`
  removes sets. Each refuses a name the map holds unless `--replace`. From
  Python: `metacooler.io.clusters.read_round` and
  `metacooler.io.links.read_links_table` read the tables. See
  [the commands](cli.md#results).
  ([#46](https://github.com/js2264/metacooler/pull/46))

- **Aggregates: a genome's and a cluster's GC content, depth and relative
  abundance, computed from the columns of its contigs.** A `/contigs` column
  of numbers may say how metacooler aggregates it, in its HDF5 attribute
  `aggregate`: `mean`, weighted by length (a GC content, a depth), or `sum`
  (a count of sites), and `share`, the group's share of the map's total, in
  percent (of length × depth: its relative abundance). `annotate --aggregate
  gc=mean --aggregate depth=mean,share` (`annotate(aggregates={...})`)
  declares them, `MetaCooler.aggregates` reads them back, and
  `genome_stats()`, `cluster_stats()` and `group_stats()` end with them
  (`gc`, `depth`, `depth_share`), as `dump -t genomes` and `-t clusters` do;
  `--filter "genomes.gc > 0.6"` reads them and `tree` lists them. Computed
  from the contigs each time the map is read, they follow a `reassign`.
  A column keeps its aggregates when `annotate` replaces its values, and the
  writers that write `/contigs` anew declare them again; `validate()` checks
  them. Before, only metaTOR's own readers computed a genome's GC content and
  abundance. See [the format](format.md#aggregates).
  ([#46](https://github.com/js2264/metacooler/pull/46))

- **`metacooler summary`: what a map holds, a line for each part.** Its
  assembly (length, contigs, N50), contacts and genomes — how much of the
  assembly they hold, what is unbinned, and the clustering round they are —;
  then, marked `✔` or `✗`, its clustering rounds (curation rounds starred),
  link sets, dendrograms, scaffolds, marker genes (the genomes ≥90 % complete
  and ≤5 % redundant, and ≥50 % and ≤10 %), lineages, aggregates, weights and
  QC block, with the command that adds a part it lacks; a group that no
  longer matches the map is marked `!`. `--json` prints it as JSON
  (`metacooler.ops.summary.summarize`). See [the command](cli.md#summary).
  ([#46](https://github.com/js2264/metacooler/pull/46))

### Changed

- **The help groups the commands that store results in a map**: *Edit an
  existing map* holds `reassign`, `annotate`, `normalize` and `metadata`, and
  a new group, *Store results in a map*, holds `clusters`, `links`,
  `dendrogram`, `scaffolds`, `markers` and `taxonomy` (and `sequences`,
  [#51](https://github.com/js2264/metacooler/pull/51)); the command reference
  follows. ([#46](https://github.com/js2264/metacooler/pull/46))
- **`create pairs --fasta` stores the sequences of the contigs by default**
  (see above): a map grows by a quarter of a byte per base of its contigs.
  `--no-sequences` stores their md5s alone; a map made without `--fasta`
  stores neither. An assembly whose sequences cannot be stored (a contig with
  another number of bases than its length in the map, a byte that is no base)
  leaves the map without them, with a warning.
  ([#51](https://github.com/js2264/metacooler/pull/51))
- **`reassign` keeps the dendrograms and the links that still hold.** It
  dropped every dendrogram, and every link set found from the assignment, once
  a contig changed genome. It now keeps the dendrograms of the genomes that
  keep their contigs (that of the genomes when each of its genomes does, and
  no genome is made that it would not place), and,
  of a link set, each link whose two units the reassignment does not touch: a
  mobile element in contact with neither the genomes that changed nor their
  contigs keeps its hosts (metaTOR's `host`). The set records the sources it
  then says nothing of — those touched, and those that lost a link — in a new
  optional dataset, `/links/<name>/unresolved`, which
  `MetaCooler.link_sets[NAME]["unresolved"]` names, and `MetaCooler.links`
  in a warning (`__unbinned__` is no genome: its contigs making a genome
  whole are a genome made, not a genome renamed); a set not found from the
  contacts whose targets changed, or
  left without a link, is dropped as before. A genome renamed keeps its
  contigs, and with them its dendrograms and links, which it lost before.
  The contacts of the contigs touched are read in one pass over the pixels,
  only when a set found from the contacts needs them. See
  [the format](format.md#links-reassign).
  ([#46](https://github.com/js2264/metacooler/pull/46))
- `reassign`'s help says what it does: "Move contigs between genomes, from a
  table or a clustering round; the contacts are kept as they are." It read
  "without re-binning contacts", where binning meant making MAGs.
  ([#46](https://github.com/js2264/metacooler/pull/46))
- **A comma after a backslash is part of a name**, not a separator, in
  `--genomes`, `--contigs` and the other options that take a list of names,
  `stack --names` excepted: a contig named `a,b`, legal in FASTA, is
  `--contigs 'a\,b'`, where no option could name it.
  ([#51](https://github.com/js2264/metacooler/pull/51))

### Fixed

- `merge` no longer fails with HDF5 1.12 (h5py 3.8 and 3.9) when `/genomes`
  holds its QC columns and six other columns or more. It copied the table
  whole, then deleted the QC columns of the copy, and HDF5 1.12 then failed
  to copy `/contigs` ("can't insert duplicate key"), leaving the library in
  a state that crashed the next write. It now copies both tables column by
  column, without their QC columns.
  ([#46](https://github.com/js2264/metacooler/pull/46))
- **`attrs` shows an array or a boolean attribute as YAML's list or boolean**,
  not as a serialized numpy object: the dendrograms' and the normalizations'
  `depends_on`, `normcc`'s `covariates` and `coefficients`, and the weights'
  boolean flags were unreadable, and no YAML reader but PyYAML's unsafe one
  could load them. ([#47](https://github.com/js2264/metacooler/pull/47))
- **A gzip-compressed or piped assembly leaves no plain copy behind, and a
  copy that cannot be written says where and what to do.** `fasta`,
  `scaffolds export`, `sequences` and `create --fasta` copy such an assembly
  plain to read it, into a temporary directory that a command killed while it
  read (SIGKILL, the out-of-memory killer) left behind, the whole plain
  assembly in it; the copy is now a file with no name, which the system
  removes with the command, however it ends. A copy that cannot be written (a
  full disk) still fails the command, rather than give a map without its
  sequences, with a message that names the directory and says to free space
  there, or to give another temporary directory or set `TMPDIR`: it named
  `--temp-dir`, which `create` does not have.
  ([#51](https://github.com/js2264/metacooler/pull/51))
- **`create pairs --fasta` reads the contigs' lengths as the map stores their
  sequences, not through pyfaidx.** A contig's length is its number of bases:
  a space at the end of a line counted as one, so the map's contigs were
  longer than their sequences. An assembly with blank lines or lines of
  several widths, a gzip-compressed one whatever its name, a plain one named
  `.gz`, and a pipe are read, where they failed the command; a byte of a
  sequence that is not text gives a map without its sequences and a warning,
  as any byte that is no base does, where it failed the command; a name given
  to two records is refused by name. The assembly is read once, for the
  contigs' lengths, their order and their sequences, and no index (`.fai`) is
  written beside it any more.
  ([#51](https://github.com/js2264/metacooler/pull/51))
- **`rm` shrinks a collection by the entry it removes**, and `mv` by an entry
  it replaces: they deleted the entry in place, which left its bytes in the
  file as space it no longer used (removing a 56 MB entry took 74 bytes off
  the file). The collection is now written anew without the entry, as `cp`
  now writes it without an entry it replaces.
  ([#51](https://github.com/js2264/metacooler/pull/51))

## [0.6.0] - 2026-12-06

### Added

- **Dendrograms: a hierarchical clustering of the genomes, and of each
  genome's contigs.** `metacooler dendrogram MAP` (`metacooler.compute_dendrograms`
  from Python) clusters the genomes of a map from the contacts between them,
  and the contigs of each genome from the contacts within it, and stores the
  trees in the map, in a new optional group, `/dendrograms`. The distance
  between two genomes, or two contigs, is `-log10` of their contacts divided
  by the geometric mean of their hits — metaTOR's `empirical_hit`
  normalization —, merged with average linkage by default (`--method`), the
  branches flipped so that neighbouring leaves are as close as the tree
  allows (`--no-optimal-ordering` to keep scipy's order), optionally from
  contacts balanced with a weight (`--balance`); `--newick FILE` also writes
  the trees as Newick. `__unbinned__` is in no tree, and a level or genome of
  more than 5,000 leaves (`--max-leaves`) gets none, with a warning.
  `MetaCooler.dendrograms`, `MetaCooler.dendrogram(genome)` and
  `MetaCooler.dendrogram_parameters` read them back as `Dendrogram`s (names
  of the leaves in the order they are drawn, scipy's linkage matrix,
  `to_newick()`), and `metacooler.write_dendrograms`/`drop_dendrograms` store
  or remove another tool's. The group records what the trees were computed
  from, and every command that edits a map keeps it true: `reassign`
  renumbers the trees with the genomes and contigs, and drops them, with a
  warning, when it moves a contig; `annotate`, `normalize` and
  `store_weights` drop them only when they replace what they were computed
  from; `binnify --level contig` carries them; `merge` drops them. A map
  without the group is read and written as before. See
  [the format](format.md#dendrograms) and [the command](cli.md#dendrogram).
  ([#45](https://github.com/js2264/metacooler/pull/45))

## [0.5.1] - 2026-12-01

### Changed

- **A map's history keeps its last 16 entries.** The lists of the `metadata`
  attribute that each run adds to — `commands`, `reassign` and `annotate` —
  keep their last 16 entries each (`metacooler.schema.HISTORY_LENGTH`), the
  oldest dropped as a run adds one, and a reassignment run again, which moves
  no contig, adds no entry when the last one records it: a map re-binned in
  place from the same assignment again and again keeps one entry for it.
  They kept every run's entries, so a map
  updated in place grew with every run (see Fixed). The lists are what they
  were, in the same file, so every version reads every map; a map written
  before keeps its longer lists until a run adds an entry, which trims them.
  See [the format](format.md#history).
  ([#42](https://github.com/js2264/metacooler/pull/42))

### Fixed

- **A map updated in place run after run no longer grows.** It grew by about
  2 KB a run — 56 KB over 25 runs of metaTOR's re-binning in place, and more
  with long paths — for two reasons: its history held every run's entries,
  each naming a path (see Changed), and every write of the `metadata`
  attribute left its previous value behind as dead space, since h5py's
  attribute assignment creates the new attribute before it deletes the old
  one — three copies of the whole history per metaTOR run. The attribute is
  now rewritten where it is stored, so that a value of the same size takes
  the same space (with HDF5 1.14 or newer, which h5py's wheels bundle from
  3.10 on: HDF5 1.12 leaves the old value behind however it is rewritten),
  and the copy `reassign` relabels is given its new value as it is made. A map updated again and again stops growing once its history
  is full: it holds a fresh copy of itself and what one run's writes
  replaced, as [In-place writes](format.md#in-place-writes) promised.
  ([#42](https://github.com/js2264/metacooler/pull/42))

## [0.5.0] - 2026-11-30

### Added

- **`create pairs` without `--bins` makes one bin per contig** — the map of
  contigs a contig binner such as MetaTOR reads, which used to need a BED file
  of the contigs. The contig lengths come from the pairs `#chromsize:` headers
  or `--fasta`, as for an integer `--bins`. From Python,
  `from_pairs(bins=None, binsize=None)` does the same, where it used to raise
  `binsize required when bins is None` once it had built the tables. With
  `--contigs` left out too, `metacooler create pairs --pairs P -o OUT` makes
  the map a MetaTOR run starts from.
- **`metacooler report` writes the report of a map**, in an output directory
  (`-o`): `<sample>.report.txt`, every number of it, for scripts;
  `<sample>.report_mqc.yaml`, its row of MultiQC's General Statistics table
  (genomes, contigs, contacts, the inter-genome share); and
  `<sample>.report.html`, a page with its genomes, contigs and contacts, where
  its contacts land (the QC block it stores, or one computed from its pixels),
  each genome, and its P(s). `<sample>` is the map's name, or its entry's.
  From Python, `metacooler.write_report`, and `metacooler.read_report` reads a
  `report.txt` back. jinja2 (3.1 or newer) is a new dependency, for the page.
  ([#35](https://github.com/js2264/metacooler/pull/35))

### Changed

- **The sdist ships the pairs files of the tests' data**,
  `tests/data/contacts_*.pairs.gz`, which `.gitignore` kept out although the
  tests read them, and leaves out `benchmarks/`, a tool of the repository.
  ([#35](https://github.com/js2264/metacooler/pull/35))

### Removed

- **The `docs` extra.** The documentation's tools are the `docs` dependency
  group, which PyPI does not publish: `uv run --only-group docs zensical
  serve` in a clone, or `pip install --group docs` with pip 25.1 or newer.
  `pip install "metacooler[docs]"` now warns that the extra does not exist,
  and installs metacooler. ([#35](https://github.com/js2264/metacooler/pull/35))

### Performance

- **One bin per contig is binned without a binary search.** When every contig
  is one bin — without `--bins`, or from a BED file or a table of the contigs,
  as MetaTOR passes them — a read's bin is its contig's, looked up directly
  instead of searched for among the bin starts: 13–20 times faster for that
  step (10 M positions over 2 M contigs: 0.86 s to 0.06 s), the output
  unchanged.

## [0.4.0] - 2026-11-23

### Added

- **Locked, staged in-place writes.** Every edit of a map in place — `annotate
  --inplace`, `reassign --inplace`, `normalize`, `metadata add|remove|load`,
  `qc --store`, the collection commands `cp`, `mv` and `rm`, and from Python
  `store_weights`, `write_clusters`, `drop_clusters` and the entry functions —
  takes the map's lock before it reads the map, writes a fresh copy in a
  private directory beside it (object by object, leaving behind the space
  earlier edits left), validates it in full, and renames it over the map: the
  map is whole whatever stops the edit (an error, a failed validation,
  `KeyboardInterrupt`, `SystemExit`) and does not grow from one edit to the
  next (`reassign -o` and `annotate -o` no longer carry over the space their
  source's earlier edits left, either). The map keeps its owner and group where the process may set them (a
  member of a shared map's group keeps its group; a warning names what cannot
  be kept), its mode and its extended attributes, POSIX ACLs included; an
  edit through a symbolic link edits its target, the link left pointing at it.
  A program that writes the map without the lock while its copy is edited
  (`cooler balance`, say) makes the edit fail rather than lose that write. The
  lock, `<map>.lock`, names its holder (pid, host, machine id, PID namespace,
  boot id, process start, command, uuid): a live holder — another process, or
  another thread — is refused by name; the lock of a process of this host
  that is gone (`kill -9`, or a scheduler's `SIGTERM`: metacooler sets no
  signal handler) is taken over by one process exactly, under a guard; a lock
  of another host, machine or PID namespace is never broken. Whoever takes a
  lock removes what killed writers staged beside the map, naming it. A
  writer of a new map — `create`, `collect`, `reassign -o`, `annotate -o`,
  `binnify`, `zoomify`, `aggregate`, `extract`, `merge`, `flatten`, `stack`,
  `cp` into a new collection — takes no lock, so one killed outright leaves
  nothing in the way of the next: it refuses an output whose lock,
  `<output>.lock`, a live process holds (an edit session writing there, a
  run holding it), before it writes and again before it renames its output
  into place. Python:
  `metacooler.lock(path)` holds a map's lock for a whole run (re-entrant for
  its thread, so the writers called meanwhile take it on; with
  `follow_symlinks=False`, the lock of a path itself, a link there not
  followed: an output's) and refuses with
  `metacooler.MapLockedError` (a `MapLockError`, an `OSError`);
  `store_weights(source=mc)` refuses weights computed from a map that changed
  since, or, when `mc` is not the map written, whose bins are not its bins
  (contig name, start and end, bin by bin). An in-place edit splits a hard
  link to the map (the other names keep the map as it was). See
  [In-place writes](format.md#in-place-writes).
- **`metacooler.staged_edit`**: several edits of a map through one staged
  copy, validated and renamed once. Every writer given its staged map by the
  session's thread writes it directly — no copy, no validation, no lock of its
  own — and a failure of any kind leaves the map as it was, a writer's failure
  whose error was caught included (`RuntimeError` when the session ends). The
  staged map has a lock of its own, refusing it to any other thread or
  process, but its thread may write it whole as an output
  (`reassign(map, table, output=staged, force=True)`); an output written over
  the session's map or its output is refused. A session whose staged map is as
  it was copied leaves the map as it is. A writer in a session records the
  session's map in its history (`reassign`'s `source`), never the staged path,
  and each write is logged with the entry it wrote and what it changed of what
  a weight may depend on, so that `store_weights(source=mc)` refuses a weight
  computed from a map holding what a write of that entry changed — the
  assignment after a relabelling, a column after `annotate`, anything after a
  re-grouping — and accepts several weights computed from one read of the
  staged map, when no write between changed what each depends on. With
  `output=PATH`, the edited map goes to a new file instead, an entry of a
  `.mmetacool` as a standalone `.metacool`, under the lock of `PATH` (the map,
  only read, is not locked: what was read from it as copied stays current).
  See [Several edits at once](cli.md#staged-edit).
- **A read across a replacement is refused.** `MetaCooler` checks, before and
  after every read — each chunk of pixels cooler reads, `info`, each table —
  that its file is still the one it opened, and raises
  `metacooler.MapChangedError` (an `OSError`) once it was replaced or written
  by someone else: a read that spanned a replacement mixed the bins of one map
  with the pixels of another. `merge` and `collect`, which read their inputs
  by path, write nothing when an input changed while they read it.
- **`fasta`**: the contig sequences of each genome, or of each cluster of a
  clustering round (`--round`), as FASTA, from the assembly the map was made
  from: plain, gzip-compressed or piped; nothing is written next to it, and a
  compressed or piped one is copied plain into `--temp-dir`. By default one
  `<name>.fa` per genome, each contig's record copied byte for byte — header
  line and line breaks included — in map order. `--stitch` writes one record
  per genome or cluster, its contigs longest first, joined by `--spacer` N
  (100) and wrapped at 80 columns; `--single-file` puts every record in one
  file, a contig's header line prefixed with its genome (`<genome>|<header>`);
  `--unbinned` adds the contigs in no genome, as `__unbinned__`, never
  stitched. `--genomes` and `--filter` narrow the selection; with `--round`,
  `--filter` also reads the round's clusters (`clusters.<column>`, as
  `dump -t clusters` prints them), which every other command refuses by name.
  Every output and every contig is checked before a file is written, and the
  files are renamed into place only once all of them are written. Python:
  `metacooler.write_fasta`, whose `groups` writes groups of contigs the map
  does not hold yet, each in the order given.
- **`normalize`** (alias `normalise`): normalization weights for metagenomic
  Hi-C, stored as a column of `/bins` the way `cooler balance` stores one —
  multiplicative, `NaN` for a masked bin, the pixels untouched — so cooler,
  cooltools and HiGlass read them too.
  - `normalize ice`: iterative correction, by default **per genome** (each
    MAG's block balanced on its own, contacts between genomes out of the fit,
    the MAD filter's medians taken per genome); `--scope contig|global` are
    cooler's. Where the groupings coincide the weights are cooler's, bit for
    bit.
  - `normalize normcc`: MetaCC's negative binomial regression (Du & Sun
    2023).
  - `normalize hiczin`: HiCzin's zero-inflated negative binomial regression
    (Du et al. 2022), fitted on the pairs of contigs of one genome.
  - `normalize list`: the weight columns of a map and how they were computed,
    whoever stored them.

  Restriction sites come from a `/contigs` column (`--sites`) or are counted
  from `--enzyme` in `--fasta`. Any other tool stores its own normalization the
  same way with **`metacooler.store_weights`**, naming what the weights were
  computed from (`depends_on`: the pixels, the genome assignment, `/contigs`
  columns), and `metacooler.read_weights` reads a column back. Python:
  `metacooler.normalize_ice`, `normalize_normcc`, `normalize_hiczin`.
- **`--balance NAME`** on `show`, `dump` (a `balanced` column, as
  `cooler dump --balanced`) and `network`, for any weight column;
  **`network --drop-spurious`** drops the contig pairs below the
  spurious-contact cutoff NormCC and HiCzin store.
- **`network --ids`** (API: `network(..., ids=True)`): at contig and genome
  level, each node is the contig's or genome's id, its row in `/contigs` or
  `/genomes` (`int64`), instead of its name: the same edges, in the same
  order. The edges are summed by id either way, so a tool that works in ids,
  as metaTOR does, no longer has a name put on every edge only to look it up
  again: on a map of 200 k contigs and 10 M pixels (5.6 M contig edges),
  metaTOR's round trip took 6.4 s where `ids=True` takes 2.2 s. At
  `--level bin`, whose nodes are bin ids already, `--ids` changes nothing.
  Without it, `network` writes what it wrote, but sums the edges without
  reading the bin table, and reads the names only at the end.
- **Normalization weights are dropped when they go stale.** `reassign` drops
  the weights that depend on the genome assignment when a contig changes genome
  — and, when it rewrites the map, restores the attributes of the weights it
  carries, which cooler does not write — and `annotate` drops those that depend
  on a `/contigs` column it changes. A weight `cooler balance` wrote depends on
  the pixels alone, and is kept.
- **Clustering rounds: the `/clusters` group** (see
  [the format](format.md#clusters)). A tool that groups contigs into genomes
  can store the rounds of its latest run in the map, whatever the method: one
  table of every cluster of every round (`round`, `name`, `parent`,
  `n_contigs`, `length` and its own columns, such as completeness), and the
  contigs of each cluster, a contig possibly in several, indexed both ways:
  the contigs of a cluster and the clusters of a contig are each one slice.
  metaTOR, for one, keeps its overlapping, recursive and final clusters there,
  so the intermediate clusters stay out of `/genomes` and `/contigs`, which
  hold the current assignment. Python:
  `metacooler.write_clusters` (replaces the group whole: one run at a time) and
  `drop_clusters`; `MetaCooler.cluster_rounds`, `clusters`,
  `cluster_members(round=)` (one round's slice), `cluster_contigs(round,
  name)` (one cluster's contigs) and `contig_clusters(contigs)` (each
  contig's clusters, round by round), each reading only the memberships it
  returns. `clusters` has a `genome` column, computed whenever the map is
  read and never stored: the genome of the map whose contigs a cluster holds
  exactly, so it always says which clusters the current genomes are, and
  follows a `reassign`. `dump -t clusters` and `-t members` write them out,
  `validate()` and `check` check them, and the commands that write a map from a
  map keep them: `reassign` (renumbering their contigs when it re-groups them),
  `annotate`, `merge` (the first input's, with a warning about an input whose
  rounds differ), `binnify` by contig, `zoomify` and the `.mmetacool`
  entries (`binnify --level genome` makes other contigs, and warns that it
  drops them). The group is optional: a map without it is unchanged. metacooler
  0.3.0 reads a map with it; of the maps it writes from that map, those it
  copies keep the group (`annotate`, a relabelling `reassign`, the
  `.mmetacool` entries, the base level of `zoomify`) and those it rewrites
  drop it (a re-grouping `reassign`, `binnify`, `merge`, the coarser levels
  of `zoomify`).
- **`reassign --round NAME`** (API: `reassign(uri, round=...)`) makes a
  clustering round of the map its genomes: each contig of the round goes to
  the genome named after its cluster, and the clusters' columns become the
  genomes' metadata. The contigs the round does not hold go to
  `__unbinned__` by default (`--missing keep` leaves them where they were, in
  genomes that keep their metadata), and a round in which a contig is in two
  clusters is refused. `--contigs` is no longer required: one of the two is.

### Changed

- **Breaking, for a metacooler user: what the locks and the staged writes
  change** (see Added and [In-place writes](format.md#in-place-writes)):
  - an in-place edit needs a writable directory and room for a copy of the
    map, and refuses a map without write permission (below);
  - a `MetaCooler` held across an in-place edit stops reading (below);
  - a writer — in place or of an output — refuses a map or an output whose
    lock a live metacooler process, another thread, or a process this host
    cannot check holds, by name (`MapLockedError`); a lock left by a process
    of another host, machine or PID namespace (a container) is never broken:
    delete it once that process is gone. A writer of an output creates no
    lock, so only edit sessions, in-place edits and `metacooler.lock` leave
    one when killed outright;
  - an output that is a symbolic link is replaced, never written through:
    with `--force` (or `force=True`, and from `flatten`, `aggregate`,
    `extract`, `merge` and `to_cooler`, which replace their output anyway)
    the link is removed and a new file written in its place, its target left
    as it was; without, a link — even a dangling one — is an existing
    output (`FileExistsError`). A workflow that wrote through a `latest.cool`
    link now replaces the link;
  - an output that is a directory, a device or a FIFO — or a link to one —
    is refused by every writer, with `--force` or without, and never
    removed: `-o /dev/stdout --force` removed the system's `/dev/stdout` (a
    link to a descriptor), and `flatten`, `aggregate`, `extract` and
    `to_cooler`, from Python, replaced a FIFO at their output;
  - from an edit session's thread, an output written over the map the
    session edits or copies out, or over its output, is refused
    (`ValueError`);
  - `create_mmetacool(force=False)` and `cp` into a new collection create
    it exclusively: one created meanwhile is refused (`create_mmetacool`)
    or copied into (`cp`), never truncated;
  - a lock that cannot be created raises a `MapLockError` that is also a
    `PermissionError` (an unwritable directory) or a `FileNotFoundError` (a
    missing one); an output in a missing directory raises
    `FileNotFoundError` naming it; the command line prints an `OSError`'s
    message without its `[Errno N]`.
- **Breaking: a `MetaCooler` held across an in-place edit stops reading.**
  It raises `MapChangedError` at its next read once the map is replaced or
  written by another writer (or another `MetaCooler`) — a read of what it
  kept included (`contigs`, `genomes`, `bins()`, `contig_extent`, ...): open
  the map again. `MetaCooler.open("r+")` now takes the map's lock, and refuses
  a map changed since it was opened; it still writes the file itself,
  unstaged, and what the object kept is read again after it.
- **Breaking: in-place edits cost a copy of the map.** Every in-place edit
  (see Added) copies the map, so it needs a writable directory, room for a
  copy of the map beside it, and the time of the copy and of a full
  validation: `annotate --inplace` on a large map took seconds and now takes
  as long as a copy (several edits in a row cost that once through
  `metacooler.staged_edit`). A map without write permission is refused (it
  was refused by the edit in place, and would otherwise have been replaced in
  a writable directory).
- **`reassign --inplace` re-groups too**: a reassignment that has to move
  contigs to keep the genomes contiguous wrote only to a new file (`-o`); in
  place, it now writes the new map beside the old one and replaces it. It is
  refused, naming them, when the map holds what a re-grouping does not carry
  (another group or dataset at its root, a root attribute, another pixel
  column or index, attributes of a table or of its columns but a weight's),
  and with `-o` a warning names them; it is refused for an entry of a
  collection, as before. A Ctrl-C during a relabelling leaves the map as it
  was, where the swap of the tables used to finish first. An output given as
  a URI naming a group inside a file (`out.mmetacool::entries/x`) is refused by
  `reassign` and `annotate`; `file::/` is the file.
- **The `metator` alias of `--contigs-format` reads `Name,Final_cluster`**,
  the columns of metaTOR 2.0's `contig_data_final.txt` that hold a contig's
  name and its final cluster, so that the table feeds `create` and
  `reassign`. A table with `Final_bin`, MetaTOR 1.x's name, and no
  `Final_cluster` is read through `Final_bin`, which the log says; an error
  for a table with neither names both. Only the alias falls back: a spec
  spelled out (`Name,Final_cluster`) is read as written.
- **Breaking: `metacooler.network(...)` returns the edges** when it is given
  no `out`, as a DataFrame (`node1`, `node2`, `value`), and prints nothing,
  where it printed them to stdout as TSV: a tool that reads a map's contig
  network (MetaTOR does) sums no pixel itself. A Python caller that relied on
  the printed edges passes `out=sys.stdout`, which gives them as before. `out`
  takes a path as before, or an open text stream, written to and left open;
  the `network` command passes stdout, so its output is unchanged.
- **Breaking: a QC block tallied from pairs splits short and long contacts at
  1001 bp**, where it split them at 10 kb: the default of
  `create pairs --qc-threshold`, and of `metacooler.from_pairs`
  (`qc_distance_threshold`, `PAIRS_DISTANCE_THRESHOLD`), which hicstuff calls
  without one. A contact is long-range when its reads are at least the
  threshold apart, so `intra_contig_long` now counts the pairs more than 1 kb
  apart within a contig: those MetaTOR's `mge` step counts, which a map
  tallied from pairs (as hicstuff writes them) now gives it. At 10 kb, every
  contig shorter than 10 kb had no long-range contact at all.
  `--qc-threshold 10kb` gives the former split. A block measured between bin
  midpoints keeps the 10 kb default (`DEFAULT_DISTANCE_THRESHOLD`):
  `create cool`, `collect`, `qc`, and `reassign` when it recomputes a block
  that records no threshold. Two neighbouring bins are a bin size apart, so at
  1001 bp such a split would leave little but the diagonal short-range on any
  map binned at 1001 bp or more. A map written before keeps the threshold its
  block records (`metadata.qc.distance_threshold`), and `reassign` keeps it
  too. `merge` keeps it only when every input records the same one; otherwise
  it drops the QC block and the `qc_*` columns, with a warning. Merging a map
  made by `create pairs` before 0.4.0 with one made since therefore drops
  them, unless the newer one was made with `--qc-threshold 10kb`.
- **Every dump is keyed by name**, so the dumps join on their key columns.
  `dump -t contigs` prints `contig`, `genome` (the name of the genome the contig
  is in) and `length`, then the other columns; it no longer prints `name`, nor
  the internal `genome_id`, a row number that every `reassign` renumbers.
  `dump -t genomes` prints `genome` where it printed `name`, and `dump -t
  clusters` calls a cluster `cluster`, as `-t members` does. `-t chroms` keeps
  cooler's own `name` and `length`. A script that reads `name` or `genome_id`
  from a dump needs updating. `--filter` reads the dump's names
  (`contigs.contig`, `contigs.genome`, `genomes.genome`), and still the names
  the file stores the keys under (`contigs.name`, `contigs.genome_id`,
  `genomes.name`). And a dump reads back: the default `--contigs-format` and
  `--genomes-format` also read the `contig` and `genome` columns of a table
  `dump -H` wrote, when it has none of `contig_name` and `genome_name` (only
  both, for an assignment table: one with `contig_name` and no `genome_name`
  is refused as before), so `reassign --contigs <dump>` needs no format. A
  table that starts as a dump does is read as one, by every command: the
  columns `dump` computed from the map (`length`, `n_contigs`, `n_bins`, the
  QC columns) are left out rather than stored as `user_` metadata, and a
  contigs dump's `genome` column is checked by `annotate` and `collect`, as a
  `genome_name` column is.
- **A pairs file's compression is read from its content**, whatever its name:
  gzip and bgzip, bzip2, zstd and lz4, from the file's first bytes, and plain
  text otherwise. It was read from the file's suffix, so a gzip file named
  `lib.pairs` was parsed as raw compressed bytes, and a plain file named
  `lib.pairs.gz` failed to decompress. A zip archive, an xz file or a legacy
  LZ4 file, which metacooler cannot read, is refused by name.

### Fixed

- **`qc`'s warning about a bin size at or above its threshold advised
  lowering `--threshold`**, which only made it worse. Distances are measured
  between bin midpoints, two neighbouring bins a bin size apart, so a useful
  split needs a threshold above the bin size, or a map made from pairs
  (`create pairs` measures the split on read positions). The warning says so
  now, and `create cool` and `collect` give it too when they store a block
  tallied at such a threshold.
- **`contigs.genome` means one thing.** `dump -t contigs` printed the name of
  each contig's genome in its `genome` column, but a user column called
  `genome` (a taxonomy, say), which `/contigs` stored as given, took its place
  under `--filter contigs.genome` on an existing map, and not during `create`.
  `contig` and `genome` are now reserved like `name` and `length`: a user
  column of either name is stored as `user_contig` / `user_genome` (in
  `/genomes` too, for `genome`), and one that a map written before holds is
  printed and filtered as `user_contig` / `user_genome`, and `annotate` drops
  or replaces it by that name (storing it under that name then). So
  `contigs.genome` is always the contig's genome, in a dump and in a filter.
- **`reassign` writes the same tables whichever path it takes.** When the
  contigs keep their rows (the relabel path), `/contigs` now lists its columns
  in the order `create` and the regroup path write them: `genome_id` third,
  after `name` and `length`. The relabel path deleted and wrote again
  `genome_id`, and each QC column it changed, in a group listed in creation
  order, so they moved after every other column. The columns it does not
  change are kept as stored, without a copy, so a relabelling in place no
  longer grows the file by them. Both tables are built aside and swapped in
  together, so a relabelling stopped while writing them (`--inplace` included)
  leaves the map's tables as they were, where `/genomes` used to be rewritten
  already; a Ctrl-C during the swap itself is held until the map is whole
  again.
- **Pairs files concatenated with `cat`.** The header lines below the top of a
  pairs file (those of the files concatenated after the first) are skipped, so
  the files read as if given one after the other (`--pairs a --pairs b`).
  `create pairs` and `ps` stopped on the first of them, parsed as a pair. At no
  cost for most files: pyarrow skips those lines itself, as rows with another
  number of fields than a pair, which every standard header line is. A header
  line with as many tab-separated fields as a pair (a `#samheader: @RG` line
  with every tag, say) is skipped too when the top header holds one, the file
  then filtered before parsing (about a fifth more CPU time to read it, 12%
  more for `create pairs` as a whole); when only a header below the top holds
  one, it is parsed as a pair: the read stops with an error that says so,
  as it does for a header line below the top that is not UTF-8 text, unless
  the line holds integers where a pair's positions go (a commented-out pair),
  which is then counted as a pair. The `#chromsize` lines below the top must
  agree with the top header's, as numbers, wherever the contig lengths come
  from: pairs files of other assemblies are refused rather than read with the
  first one's lengths. That is stricter than the files given one by one,
  whose headers are not checked when the lengths come from `--fasta` or a
  bins BED. A line of white space only is a blank line, below the top too.
- **A `"` in a pairs file.** Pairs are read without quoting: a field starting
  with `"` (a read name, or a header line below the top) made the reader take
  every line up to the next `"` as one field, and the pairs among them were
  lost without a word.
- **`merge` of maps that hold no pixel.** It failed with "No objects to
  concatenate", inside cooler, when no input had a pixel (libraries with no
  contact left, say). Their merge is a map without pixels, with the inputs'
  bins, contigs, genomes, storage mode and summed QC block, laid out as any
  merge. Inputs of two storage modes (`symmetric-upper` and `square`) are
  refused before anything is written, with or without pixels: cooler refused
  them only with pixels.

## [0.3.0] - 2026-11-18

### Added

- **Per-contig QC columns.** Every command that stores the contact-quality
  block — `create pairs`, `create cool`, `collect`, `qc --store`, `reassign` —
  now also writes `qc_intra_contig_short` and `qc_intra_contig_long` to
  `/contigs` (`int64`, or `float64` on a map with float counts), from the same
  tally: read positions for `create pairs`, bin midpoints for a pixel tally.
  They are the two categories that do not depend on the genome assignment,
  counted contig by contig; the `/genomes` columns of the same names are their
  per-genome sums. The block's `version` stays `2`: no existing key changes
  meaning. Like the `/genomes` ones, the names are reserved (a user table
  column of that name is stored as `user_qc_intra_contig_short`), `binnify`
  drops them, `merge` sums them, and `annotate` cannot drop or replace them.
  Python: `ContactQC(..., n_contigs=)`, `ContactQC.contig_table()`,
  `ContactQC.set_intra_contig()`, `metacooler.ops.qc.tally_map()` (the pixel
  pass of `qc`, with the bins' genomes as an option), and a `per_contig`
  argument to `store_qc`.
- **`annotate --unmatched warn|ignore|error`** (API: `annotate(...,
  unmatched=)`): what to do with the rows of a genomes or contigs table that
  name no genome or contig of the map. `warn`, the default, keeps the warning
  `annotate` always gave; `ignore` says nothing about them (a debug line);
  `error` refuses the tables before anything is written. A table that matches
  nothing at all is still refused in every case.
- **`keep_partial`** on every writer that stages its output — `from_pairs`,
  `from_cool`, `collect`, `reassign` and `annotate`. When the write fails,
  `keep_partial=False` removes `<output>.partial`, whatever stopped the run
  (`KeyboardInterrupt` included), and logs that at INFO, where the default,
  `True`, leaves it for inspection and logs at ERROR as before. For callers
  that stage their own output; see [A failed write](api/io.md#keep-partial).
  `from_pairs` now stages its `.ps.tsv` table with the map and moves it into
  place just before it, the previous table set aside until the map is in place
  and put back if the map cannot be moved: written after the map was in place, a
  failure there left the new map behind. Once the map is in place the set-aside
  table is removed, and one that cannot be is left, with a warning, not put
  back: the new map and table match, and the run succeeds unless it was
  interrupted. A `<name>.ps.tsv.previous` left behind, by that failure or by a
  run killed during the moves, makes `from_pairs` refuse to start, before it
  reads anything, until someone checks which table matches the map (a file
  of the user's own of that name is refused alike: rename it).
  `reassign` and `annotate` are now in the I/O API reference.
- **`MetaCooler.iter_pixels(chunksize=, contig_ids=False)`** yields the pixel
  table in consecutive chunks of at most `chunksize` rows, read with cooler's
  selector, so a caller can stream a large map without `pixels()` reading all
  of it at once. `contig_ids=True` adds `contig1_id`/`contig2_id`, looked up
  through `indexes/chrom_offset`. See
  [Reading pixels in chunks](api/metacooler.md#reading-pixels-in-chunks).

### Changed

- **`merge` sums the inputs' QC instead of dropping it.** The `metadata.qc`
  block and the `qc_*` columns of `/genomes` and `/contigs` are summed when
  every input has a block, all counted alike: the same `version`, `source` and
  `distance_threshold`, and the same keys. `binsize` need not agree, since the
  inputs share one bin grid: it is kept when every input records the same
  value. Every count adds up — the four categories, in total, per MAG and per
  contig, and `n_pairs_read`/`n_pairs_discarded` — and every fraction and
  ratio is recomputed from the sums, so one map per library, merged, now holds
  exactly the block and columns that `create pairs` stores when given every
  library's pairs at once (for blocks measured on pixels, those that `qc
  --store` measures on the merged map; float counts agree up to rounding).
  This is the route for a run with several Hi-C libraries built as one map
  each. Otherwise — an input without a block, another threshold or source, a
  block that cannot be read back, `/genomes` `qc_*` columns that do not add
  up to their block or hold negative counts — the merged map has no QC block,
  as before, and a warning says why, pointing to `create pairs` for blocks
  measured on read positions; maps none of which has a block merge without a
  word. An input written by 0.2.0 has no per-contig columns: its block and
  `/genomes` columns are summed all the same, without `/contigs` ones, with a
  warning when another input had them — and so when an input's `/contigs`
  QC columns are incomplete, hold text (a user's column of that name, which
  0.2.0 stored as given) or no longer add up to its block. Only the summed
  counts are held through the pixel merge.
  `metacooler merge` keeps the summed block in the metadata it rewrites.
  Python: `ContactQC.from_stored()` rebuilds a tally from a stored block and
  its columns, refusing counts that are not those of one tally, and
  `ContactQC.add()` adds two tallies of one map.
- **`reassign` keeps the QC block instead of recomputing it from the pixels.**
  The per-contig intra-contig counts are carried over and summed per new
  genome, only the two inter-contig categories are re-measured from the pixels
  (exact at any bin size), and every other key — `source`,
  `distance_threshold`, `binsize`, `n_pairs_read`, `n_pairs_discarded` — is
  kept. So `create pairs` with a first table (or none), then `reassign` with a
  second, now stores the very block, `/genomes` and `/contigs` `qc_*` columns
  that `create pairs` with the second table gives. It used to recompute the
  block from bin midpoints: on a map at one bin per contig that turned every
  intra-contig contact into `intra_contig_short`, and it lost
  `n_pairs_read`/`n_pairs_discarded` and `source="pairs"` — on every map
  binned after creation, which is how MetaTOR works. A source without the
  per-contig columns (written by 0.2.0 or earlier), or whose columns no longer
  add up to its block, is still recomputed from the pixels, with a warning
  naming what is lost when the block was measured on read positions (an INFO
  line otherwise). `--no-qc` still drops the block, and its two `/contigs`
  columns with it. The new block is measured from the source's pixels before
  anything is written, and written with the rest of the map, so a run stopped
  meanwhile — `--inplace` included — leaves the source's block and per-contig
  counts as they were; it used to be stored after the relabelling.
- **In `/contigs`, only the two QC columns go with the QC block.** `merge`
  sums them with the block, or drops them (it copied the first input's
  `/contigs` verbatim); `binnify` drops them, and `reassign` replaces or drops
  them with the block, whether it moves the contigs or not. A user column that
  merely starts with `qc_` (`qc_pass`, from a `--contigs` table) is contig
  metadata, kept by every writer: `binnify` and a re-grouping `reassign` used
  to drop every `qc_*` column of `/contigs`. `annotate --drop` now accepts it,
  and `merge` reports it when inputs differ, as for any metadata column; both
  treated every `qc_*` column of `/contigs` as metacooler's.
- **`merge` refuses the same map given twice.** `merge A A` summed every
  contact of `A` with itself and exited 0. Inputs are now identified by file
  (device and inode) and group, so an alias or a hard link of a listed input
  is refused too; two different entries of one `.mmetacool` still merge.
  `create pairs`' refusal of a pairs file given twice is keyed the same way, so
  a hard link no longer slips past it.
- **Faster genome and name selections on large maps.** On a map whose genomes
  are not stored contiguously (`--contig-order alpha` or `fasta`, or a
  `reassign --layout keep`), each of a genome's bin ranges was read with
  cooler's selector naming every contig of the map: at 200 k contigs,
  `bins_for_genome` of a 97-contig genome took 7.7 s (now 0.3 s) and
  `extract --genomes` 15 s (now 1 s). Lists of names (`dump`/`extract`
  `--contigs` and `--genomes`, `show`) scanned the contigs table once per name:
  5 000 contigs took 7 s, now 0.16 s. Output is unchanged.

### Fixed

- **`reassign` no longer crashes on a non-object `qc` metadata value** when it
  recomputes the block; it measures at the default distance threshold, as
  `qc --store` does without `--threshold`.
- **Type checkers see what every top-level name is.** `metacooler.from_pairs`,
  `metacooler.MetaCooler` and the rest of `__all__` are loaded lazily through
  the module's `__getattr__`, so pyright and ty typed each of them as `object`
  and flagged every call in client code as not callable, while mypy typed each
  as `Any` (`import-untyped`). An `if TYPE_CHECKING:` block in
  `metacooler/__init__.py` now names each one at its source for type checkers
  only: nothing more is imported at run time, so
  `import metacooler` costs what it did. The package also ships a `py.typed`
  marker, without which mypy does not read an installed metacooler at all
  (`import-untyped`).
- **`reassign` no longer claims that only provenance differs when no contig
  moves** although the output differs in more: a `--genomes` table, a
  re-grouped layout or a new `contig-ordering`, `--no-qc`, `--metadata` keys,
  or the QC block it recomputes. The message names each, and is an INFO line
  rather than a warning when the caller asked for one of them; a table that
  moves nothing, and nothing else asked for, still warns.
- **A left-over `<output>.partial` given as the input is no longer deleted.**
  Every writer that stages its output removes a stale `<output>.partial`
  before it starts, and it did so even when that file was its input:
  `reassign out.metacool.partial -o out.metacool`, rescuing a partial run,
  deleted the map before reading it (as did `annotate`, `collect`,
  `create cool` and `create pairs` given such an input). It is now refused
  before anything is read, as an output that is an input always was.
- **A `"` in a user table no longer swallows rows.** Genomes and contigs
  tables were read with CSV quote handling, so `"draft` on one row and
  `curated"` a few rows later became one field spanning every row between them:
  those rows vanished without a warning (in `create`, their contigs went to
  `__unbinned__`). Every user table, and the bins BED, is now read with quoting
  off; a quote is stored verbatim.
- **`network` no longer wraps large integer weights.** Edge weights were summed
  in the stored `int32`, so a node pair with more than 2³¹ contacts (the
  `__unbinned__` self-edge of a deep library) printed a negative weight. They
  are summed in `int64`.
- **`collect -f` can no longer delete one of its own inputs**, nor the previous
  output when the run then fails: `collect A.cool B.cool --genomes g.tsv -o
  g.tsv -f` deleted `g.tsv` before reading it. Every command now names its
  inputs to the output guard (checked by a test over every `cmd_*.py`).
- **A user's `qc_*` genome column survives.** Every `qc_*` column of `/genomes`
  is metacooler's, but only the five exact QC names were renamed on the way
  in, so a `qc_pass` from a `--genomes` table was stored as is and then dropped
  by the next `reassign`, `binnify` or `merge`. It is now stored as
  `user_qc_pass`, with the usual warning.
- **A column named `.` or `..`** (which HDF5 cannot store) is stored as `colN`
  with a warning, instead of failing after `create`'s whole pairs pass.
- **`annotate --inplace` is all or nothing.** It swapped each rebuilt table in
  as soon as it was built, so a failure on `/contigs` left `/genomes` already
  edited, no history recorded and the scratch group behind. Every table is now
  built before any is swapped in, and a failure leaves the map as it was.
- **Pairs files: upper-case suffixes and blank header lines.** The codec was
  chosen by pyarrow's case-sensitive suffix match, so `R1.PAIRS.GZ` was parsed
  as raw gzip bytes into an empty map; suffixes are now matched
  case-insensitively, and `.zstd` is read as `.zst`. A blank line inside the
  `#` header made the read fail on the first pair (and hid the `#chromsize`
  lines after it); blank lines are now part of the header.
- **One contigs table gives one column type, whichever command stores it.**
  `create` types a metadata column over every row of the table, so one `N/A` —
  even on a row naming a contig the map lacks — keeps it text; `collect` and
  `annotate` typed only the matched rows and stored the same column as
  numbers, and `reassign` re-typed a stored text column the same way. The
  table is now typed once, as read, by every command.
- **`collect` accepts an input whose every contig is a single bin** (a phage, a
  few short plasmids). cooler infers no bin size for it and calls it variable,
  but its bins are the grid of any bin size at least as long as its longest
  contig, so it joins such a collection instead of being refused.
- **Docs:** `metacooler validate` (which never existed) is `metacooler check`;
  `contact_qc`, `contact_probability` and `plot_ps` are in the API reference;
  the `reassign` and `annotate` history blocks of the `metadata` attribute are
  in the format specification; `network` and `aggregate` `--chunksize`
  defaults read 50 000 000, as they are.

## [0.2.0] - 2026-11-16

### Breaking

- **The default `--contigs-format` (`contigs`) finds `contig_name` and
  `genome_name` by name, wherever they are**, instead of requiring them to be
  columns 1 and 2; likewise `--genomes`' `genome_name` and `collect --contigs`'
  `contig_name`.
- **`--contigs-format contig_genome` keeps a table's extra columns**, as `col3`,
  `col4`, …, like every other headerless spec; it used to drop them.
- **A genome named `-1` in a contig table means `__unbinned__`**, as `NA` and
  `ND` already did: it is SemiBin2's label for unbinned contigs.
- **`merge` compares only what makes two maps the same map** — contig names and
  lengths, the contig-to-genome assignment, genome sizes. Metadata columns may
  now differ between inputs: the output keeps the first input's, and each
  difference is a warning. Integer width no longer matters either (`int32`
  lengths from `create cool` against `int64` ones).
- **`show` takes a positional input path.** The required `-f/--file` option is
  gone; `metacooler show FILE.metacool -o out.png` replaces
  `metacooler show -f FILE.metacool -o out.png`. `-f` now means `--force`, as in
  every other command.
- **`binnify` rejects a target bin size that is not an exact multiple of the
  source bin size.** A non-multiple target produced a systematic ±14 %
  checkerboard while advertising a uniform bin size. For variable-bin sources
  the median source bin width is used as the effective resolution and a target
  at or below it is refused.
- **`zoomify` rejects a resolution ladder that is not divisible by the base bin
  size**, and stops early instead of emitting duplicate levels.
- **`dump` errors instead of silently ignoring incompatible combinations**:
  `--weight`/`--join` with a non-pixels table, `--genomes`/`--contigs` with
  `-t indexes`, `-o` with `-t all`, `--prefix` with a non-`all` table.
- **An explicitly empty `--genomes ''` / `--contigs ''` is rejected** rather
  than silently disabling the filter.
- **A bare `.mmetacool` path is rejected** by every command that needs a single
  map, with a message listing the entry URIs. `ls`, `tree`, and `attrs` still
  accept a collection.
- **`metadata add/get/remove/load` on a collection root is rejected**; they used
  to write to the root, invisibly from every entry.
- **`create pairs --contig-order fasta` requires a FASTA or a `#chromsize:`
  pairs header.** It used to fall back to alphabetical order while still
  recording `contig-ordering="fasta"`.
- **`--metadata` files may not contain a `commands` key** (reserved for the
  provenance record).
- **The assembly name is stored in the standard `genome-assembly` HDF5
  attribute**, not `assembly-name`. `info` now reports it, so `assembly` reads
  `"unknown"` where it previously read `null`.
- **Declining a `cp`/`mv`/`rm` confirmation prompt exits non-zero** (it used to
  exit 0).
- **`attrs` rejects a group given twice** (URI group *and* `GROUP_PATH`); the
  URI group used to be silently discarded.
- **`show --genomes` is a comma-separated/repeatable list, not `nargs=2`.**
  `--genomes MAG_01,MAG_02` (or `--genomes MAG_01 --genomes MAG_02`) replaces
  `--genomes MAG_01 MAG_02`, bringing it in line with `--genomes` everywhere
  else. The old space-separated form now fails with a usage error, because the
  second name would fall through to the positional `METACOOL_PATH` slot. An
  explicitly empty `--genomes ''` is rejected, as on every other command.
- **`show --genomes` is symmetric for *any* number of names**, including two:
  every name goes on **both** axes, so the figure holds all the intra- *and*
  inter-genome blocks between them. `--genomes A,B` used to mean "A on the rows,
  B on the columns" — for that, use `-r A -r2 B`, now the only asymmetric form.
- **`show --genome` (singular) is gone.** `--genomes MAG_01` with one name is
  exactly the same thing, and the near-identical pair meant
  `--genome MAG_01,MAG_02` looked for a genome literally named
  `MAG_01,MAG_02`. `show` was also the only command in the CLI with a singular
  form.
- **Contig and genome names must be ASCII.** `create` refuses a non-ASCII name
  before it bins anything, `validate()` refuses one on read, and `check`
  reports it. `/contigs` is cooler's `/chroms`, and cooler decodes those columns
  with an ASCII `.astype("U")`, so an accented contig name — or an accented
  value in any *extra* `/contigs` column, which cooler reads just the same —
  produced a file that passed every metacooler check and then raised
  `UnicodeDecodeError` in `cooler.Cooler()`, and therefore in `MetaCooler()`.
  Genome names hit the mirror image of the same assumption on the way out,
  where `aggregate --level genome` writes them into a `.cool` as chrom names
  (`UnicodeEncodeError`). Extra `/genomes` metadata columns are unaffected and
  still take any UTF-8: cooler never reads that group. The limitation is
  upstream, but writing a file metacooler itself cannot open breaks the one
  invariant the format is built on, so it is now a named refusal instead of a
  crash three commands later.
- **A `--contigs` or `--genomes` table whose header and data rows disagree on
  the number of fields is rejected.** `pandas.read_csv` used to resolve the
  mismatch silently, and in opposite directions depending on which side was
  wider — a wider header pads the trailing columns, wider rows absorb the
  surplus leading fields into the row index — so in both cases every value was
  stored under the name of a neighbouring column. A trailing tab on the header
  line is still accepted, and no longer becomes an empty `Unnamed: N` column in
  `/genomes` or `/contigs`.

- **`ps` from a binned map counts opportunities in position pairs.** Each bin
  pair of widths `w_i`, `w_j` contributes `w_i × w_j` (the diagonal
  `w (w + 1) / 2`) — the unit the `--pairs` path already used — so
  `n_bin_pairs`, `avg_contacts` and `prob` change on the pixel path and now
  mean the same thing on both. Counting bin pairs weighed the diagonal as a
  full opportunity though it holds half as many position pairs, halving the
  first point. `prob` also no longer depends on `--bins-per-decade`: it was
  normalised over the full width of every log bin, though a binned map only
  realises separations at bin-distance steps, so the pixel/pairs ratio at
  10 kb drifted from 1.07 to 1.52 as the grid got finer. `dist` now sits on
  the separations a distance bin can actually hold (`[1, 2)` is plotted at 1,
  not 1.41).
- **QC counts a contact between two different `__unbinned__` contigs as
  `inter_genome`.** The unbinned bucket is not a genome, and treating it as
  one inflated `intra_genome_fraction` by every contact among unassigned
  contigs. The `metadata.qc` block is now `version: 2`.
- **`create cool` refuses a `square` cooler.** Both triangles were folded into
  the upper one and summed, doubling every off-diagonal count.
- **`create pairs` drops pairs at or past their contig's end** instead of
  folding them into the last bin (as `cooler cload` does); they are counted
  in the discard report and in `qc.n_pairs_discarded`.
- **Zero-width bins in `--bins`, and a `--drop-unassigned` that removes every
  contig, are refused before binning** rather than failing after the whole
  pairs pass.
- **`create pairs` and `create cool` refuse a `--contigs` table that names no
  contig of the assembly**, or has no row, before anything is binned. Every
  contig used to land in `__unbinned__`, and the command exited 0 with nothing
  logged above INFO — the signature of the wrong table, or of the wrong
  `--contigs-format` (a leading ID column read as `1,2` takes the IDs for
  contig names). The error shows a few names from each side and points at
  `--contigs-format`. A table naming contigs the assembly does not have is
  still accepted, now with a warning naming up to 10 of them. See
  [The contig table](cli.md#create-contig-table).
- **`--metadata` files may not contain a `qc` key**, which `create` overwrote.
- **`validate()` is stricter:** it refuses a repeated `(bin1_id, bin2_id)`
  pixel, a `/chroms` link that does not resolve to the map's own `/contigs`,
  and a table member that is a group rather than a column.
- **`stack`, `create_mmetacool` and `add_entry` validate their sources**, so a
  plain `.cool` or a whole `.mmetacool` is refused, and entry names containing
  `/` are rejected (also by `cp`/`mv`).
- **An output that is one of the command's inputs is refused, even with
  `-f`.** `binnify a.metacool -o a.metacool -f` deleted the input, then failed.
- **Distance options must be finite, non-negative and at most 2^53 bp**
  (`qc --threshold`, `ps --min-distance`/`--max-distance`,
  `create --qc-threshold`); `inf` and `1e30` used to escape as tracebacks.

### Added

- **`metacooler annotate`** adds, replaces or drops metadata columns of
  `/genomes` and `/contigs` in an existing map (API `metacooler.annotate`):
  CheckM2, GTDB-Tk or depth tables that arrive after the map was built. Rows
  are matched by name; the assignment, bins and pixels are never touched, so it
  is cheap enough to run `--inplace`. Columns get the names, values and types
  the same table would have given `create`. A changed column needs
  `--replace` (`--missing keep|na` chooses between a patch and an authoritative
  table); derived columns cannot be dropped or replaced; a contig table's
  `genome_name` is checked, never applied; non-ASCII `/contigs` values are
  refused. A bare `.mmetacool` path annotates every entry.
- **One grammar for table columns.** `--contigs-format CONTIG,GENOME[,noheader]`
  takes 1-based positions or header names (`Name,Final_bin`, `2,5`), and
  aliases for common binners: `metator`, `dastool`, `binette`, `semibin`,
  `vamb` (besides `contigs` and `contig_genome`). `collect` gets a
  `--contigs-format` of its own, for its per-contig metadata table (see its
  section).
- **A map with no binning yet**: `--contigs` is optional on `create pairs` and
  `create cool`. Without it the map is the cooler plus the genome layer, every
  contig in `__unbinned__`, ready for `reassign` (`create cool --contig-order
  cool` then keeps the cool file's contigs, bins and pixels unchanged). To keep
  a table's other columns as contig metadata meanwhile, `--contigs-format
  CONTIG,NA` says the table has no genome column; with `reassign`, the same
  spec unbins the contigs the table lists.
- **`--genomes-format`** on `create pairs`, `create cool`, `collect`, `reassign`
  and `annotate`: which column of `--genomes` holds the genome names, so a
  CheckM2 (`Name`) or GTDB-Tk (`user_genome`) report needs no editing.
- **`create pairs` reads several pairs files in one pass** — one per Hi-C
  library of the same assembly: repeat `--pairs` (not comma-split, since a path
  may contain a comma), or pass a list as `from_pairs(pairs=[...])`; a single
  path works as before. The files are streamed back to back in the given order,
  so the map, the QC block and `/genomes` `qc_*` columns, the `.ps.tsv` P(s)
  table and the dropped-pairs report (`n_pairs_read`, `n_pairs_discarded`) are
  exactly those of the files' concatenation — which per-library maps joined by
  `merge` cannot give, since `merge` drops the QC block. Chunk folding, the sort
  strategy, `--nproc` (output identical to `--nproc 1`) and memory behaviour are
  unchanged; a chunk may span two files. The files' `#chromsize:` headers are
  united in file order; a file without one still works with `--fasta` or
  another file's header, and one contig given two different lengths is an error
  naming both files. The same file given twice, and a missing file, are refused
  before any pairs file is read. The `commands` provenance lists every
  `--pairs`.

- **`--nproc` on `create pairs` and `zoomify`** (default 1, which keeps the
  serial behaviour). `create pairs --nproc N` bins pairs batches on N threads
  while the file is read and decompressed; per-batch drop tallies, QC and P(s)
  are folded in file order, so every output is identical to `--nproc 1`
  (`_PairsDropStats.unknown_names` keeps insertion order for that). On a
  200 k-contig, 30 M-pair library: 23.9 s → 20.3 s with 2 threads, ~20 s with 4
  — one gzip stream is then the critical path. `zoomify --nproc N` builds
  independent levels in N processes, each as soon as the level it is coarsened
  from exists, and appends them in ladder order: `-r 1000,2000,5000,10000` on the
  same map goes from 24.9 s to 15.6 s with 2 processes (peak memory per
  process unchanged, so the total roughly doubles).

- **`collect`**: zip single-genome cool files — one per species, strain, or
  MAG — into one `.metacool` file, **one genome per input**, with no
  contig-to-genome table to write. Inputs are `.cool` files or one resolution
  of an `.mcool` each (`E_coli.mcool::resolutions/1000`); a genome is named
  after its file stem, or by `--names`. Every contig is renamed
  `<genome>__<contig>`, so the `chromosome` or `contig_1` that many assemblies
  share cannot collide — without stacking a second prefix on a contig that
  already carries its genome's, so `collect → extract → collect` is stable.
  `--genomes` decorates the genome rows as in `create`; `--contigs` attaches
  per-contig metadata, naming a contig as in its input or as collected, with an
  optional `genome_name` column that disambiguates a shared name and is checked
  rather than used to re-assign a contig; `--metadata`, `--filter` (including
  `genomes.n_bins`, since the bins come with the inputs), `--assembly-name`,
  and `--qc` work as in `create cool`. Inputs must share one bin size, or all be
  variable-binned; a metacool, an `.mcool` root, and a `square` cooler are
  refused with a message saying what to use instead. Every input occupies one
  contiguous block of bins, so under the default `--contig-order cool` (each
  input keeps its own contig order) the pixels are streamed into place **with no
  sort at all**, and `extract --genomes X` gives back input X bin for bin and
  pixel for pixel. `genome-then-length` and `genome-then-alpha` re-sort only
  the inputs whose contigs they move, one at a time, falling back to cooler's
  external sort past 100 M pixels. The inter-genome blocks of a collected map
  are empty by construction — no contact between two inputs was ever observed —
  which the docs spell out. Exposed as `metacooler.collect`. See
  [`collect`](cli.md#collect) and the new guide,
  [Collecting single-genome cools](guides/collect.md).
- **`reassign`**: re-attribute the contigs of an existing map to genomes from a
  new contig-to-genome table — a re-binning, a curation pass, a merge of two
  MAGs — without re-binning a pair. Every count is kept; `/genomes` is rebuilt
  from the new assignment (genomes created and emptied, every `genome_id`
  renumbered, `length`/`n_contigs`/`n_bins` recomputed). Under a genome-grouped
  `contig-ordering` a moved contig breaks the layout `genome_offset` and
  `genome_extent` rely on, so `--layout auto` re-groups such a file (bins
  permuted, pixels remapped and re-sorted, balancing weights carried) and only
  relabels any other, skipping the rewrite when the new grouping reproduces the
  old order; `--layout keep` never moves a row and records
  `contig-ordering="custom"`, a new value `validate()` does not hold to a
  grouping. A relabel copies the file and rewrites four datasets, so it can also
  run `--inplace`. `--missing keep|unbinned` makes the table an incremental edit
  or authoritative; neither drops a contig. The QC block is recomputed (or, with
  `--no-qc`, dropped), per-genome metadata is carried with a warning naming the
  genomes whose contig set changed, and a table matching no contig is refused.
  A `square` map is only ever relabelled, and a `collect`ed map's genomes,
  contiguous although `cool` does not promise it, are named in a warning if the
  new assignment scatters them. Exposed as `metacooler.reassign`. See
  [`reassign`](cli.md#reassign).
- **`qc`**: contact-quality statistics — where a library's contacts actually
  land. Every contact is classified into one of four categories
  (`intra_contig_short` / `intra_contig_long`, split at `--threshold`, default
  10 kb; `inter_contig_intra_genome`; `inter_genome`), from which the headline
  **3D ratio** (`trans_contig_ratio`, the share of contacts joining two
  different contigs) and the intra-/inter-MAG breakdown follow. `create pairs`
  and `create cool` now compute the block during creation at essentially no
  cost — they are already streaming every pair or pixel — and store it in
  `metadata.qc` plus five per-genome `qc_*` columns of `/genomes`, including
  `qc_intra_genome_ratio`, a per-MAG "how self-contained is this bin?" score.
  Pass `--no-qc` to skip it. The standalone `metacooler qc` command recomputes
  the same block from any existing file's pixel table (`--table`,
  `--per-genome FILE.tsv`, `--store`). The two sources agree on every total;
  only the intra-contig short/long split differs, because binning discards the
  sub-bin distances — which is why `create pairs` measures it on raw read
  positions and records `source="pairs"`. `binnify` and `merge` drop the block
  and the columns rather than carry stale numbers onto a different pixel table,
  and `merge` ignores `qc_*` when comparing input `/genomes` tables, so two
  libraries over one assembly still merge. See [`qc`](cli.md#qc).
- **`ps`**: P(s), contact probability as a function of genomic distance, as a
  TSV (`-o`) and/or a log-log figure (`--plot`), pooled or one curve per MAG
  (`--by genome`), with the usual `--genomes`/`--contigs`/`--filter`
  selection. Columns are `genome`, `dist`, `n_contacts`, `n_bin_pairs`,
  `avg_contacts`, `prob`. Each log-spaced distance bin reports the contacts
  observed *and* the number of opportunities that could have produced one, so
  the decay is not confounded by the shrinking number of long-range pairs a
  contig offers, and a normalised `prob` column that integrates to 1 makes
  libraries of different depth comparable. Only intra-contig contacts take
  part — the ones a genomic distance is defined for. The bin-pair denominator
  is counted with a single global `searchsorted` per distance edge over a
  contig-folded key, and the position-pair one in closed form per contig, so
  neither costs a per-contig Python loop on a metagenome. See
  [`ps`](cli.md#ps).
- **P(s) at base-pair resolution, measured during creation.** A curve read off
  a binned map cannot resolve anything below one bin, which is precisely where
  a metaHi-C library shows its undigested fragments and self-religation. So
  `create pairs` now accumulates a **per-MAG** curve from the raw read
  positions during the pass it already makes over the pairs, and writes it
  beside the output as `<output>.ps.tsv` (`--no-ps` opts out,
  `--ps-bins-per-decade` sets the grid). No plot is drawn. Measured cost on
  4 M pairs: none outside run-to-run noise — one `searchsorted` and one
  `bincount` per chunk over the intra-contig rows, and a closed-form
  denominator computed once.
- **`ps --pairs`** recomputes that fine-grained curve for a file created
  earlier, with a different grid or selection. The pairs file goes through the
  same reader `create pairs` uses, so compression and column handling are
  identical by construction, and the output is byte-for-byte the table
  `create` wrote. The map still supplies the contig→genome assignment, the
  contig lengths, and the selection.
- **`--filter`**, a repeatable predicate selector on `create pairs`,
  `create cool`, `extract`, `dump`, and `show`, for choosing genomes and contigs
  by *property* rather than by name: `--filter "genomes.length > 1Mb"`,
  `--filter "contigs.length >= 10kb"`, `--filter "genomes.Completeness > 90"`.
  One comparison per flag — `> >= < <= == != =~ !~`, with `bp/kb/Mb/Gb`
  suffixes on numbers — and repeating the flag ANDs them. The `genomes.` /
  `contigs.` prefix is mandatory, since both tables have a `length` and a
  `name`. Any column of either table can be used, including the ones a
  `--contigs`/`--genomes` metadata table added, plus a derived
  `contigs.genome` holding the genome name. Names choose the candidates and
  filters narrow them, so `--genomes MAG_01 --filter "contigs.length > 50kb"`
  is an intersection, not a union. Because the column names in real MetaTOR
  tables contain spaces and dashes (`Present Markers`, `GC-content`), the first
  operator terminates the column name and no quoting or backticking is needed;
  the cost is that there is no `or`. Selecting nothing is an error that reports
  what each filter would have kept on its own, and an unknown column suggests
  the closest one. In `create` the filter runs before anything is tiled, so a
  dropped contig costs no bin, no pixel, and no `cooler.create` overhead — see
  [Filtering with `--filter`](cli.md#filter).
- **`check`**: an integrity report over the existing validators. Prints one line
  per check — `readable`, `format`, `structure`, `dtypes`, `cooler-compat` —
  instead of raising on the first problem, so every failure is visible in one
  pass, and repeats the per-map checks for each entry of an `.mmetacool`. Two
  checks go beyond what runs on every file open: the on-disk dtype *kind* of the
  16 core columns (`validate` casts on read, so a float64 `bins/start` used to
  pass it and fail later inside cooler), and, under `--deep`, a full O(nnz) pixel
  scan that also reconciles `attrs['sum']` with the stored counts. Exposed as
  `metacooler.check` / `metacooler.CheckResult`.
- **`show --genomes` accepts any number of genomes**, with one uniform rule:
  every name goes on both axes, so N names give all N against all N — intra and
  inter blocks alike — laid out in the order the names were given, with a
  heavier boundary line between blocks.
- **`show --contigs`**, the same selector in contig space: bare contig names,
  comma-separated or repeated, on both axes. It closes the one gap `-r` could
  not — more than one contig on the same axis — and upgrades `--level genome`
  (where a contig has no row of its own) to `--level contig`. Mutually
  exclusive with `--genomes`.
- **`show` figures are titled and their axes labelled.** The title names the
  selection and the level (`MAG_01 vs MAG_02 — contig level`), truncating a long
  genome list to `(+N more)`; axis labels name the selection and its size
  (`MAG_01 (12 contigs)`).
- **`show --level bin` ticks the axes in base pairs**, not bin indices. A bin
  index starts at 0 even when the selection does not, so `-r contig:20000-50000`
  used to read as though it began at the start of the contig. A selection
  spanning several contigs has no single coordinate system, so there the ticks
  name the contigs, one at the first bin of each.
- `-q/--quiet` on every command: suppresses INFO logging, keeps warnings and
  errors.
- `-f/--force` on `dump`, `network`, and `show`, which previously clobbered
  their output silently.
- `binnify --chunksize` to bound peak memory during pixel remapping.
- `zoomify --temp-dir` for the intermediate per-level files; peak scratch use is
  now one level rather than a second copy of the pyramid.
- `MetaCooler(..., validate=False)` fast path for very large, known-good files.
- Top-level exports: `metacooler.extract`, `.flatten`, `.merge`, `.binnify`,
  `.zoomify`, `.aggregate`, `.network`, `.dump_table`, `.validate`, and
  `.validate_mmetacooler`.
- `stack` accepts entry URIs and rejects duplicate `--names`.

### Fixed

- **`metadata add` and `metadata remove` refuse the keys metacooler writes
  itself** — `commands`, `qc`, and the `reassign` and `annotate` histories.
  `metadata add -k commands --value '[]'` wiped the provenance record, and
  `metadata remove -k commands` deleted it, both exiting 0, although a
  `--metadata` file was already refused `commands` and `qc`. `--metadata` files
  and `metadata load` now refuse the two history keys as well.
- **`create pairs --sort-strategy external` works on large inputs with cooler
  < 0.12.** Its pixel chunks reached cooler's unordered writer unsorted, and
  cooler before 0.12 indexes each chunk as if it were sorted. Once the merge
  took more than one `mergebuf` epoch (20 M records), the output had
  out-of-order and duplicated pixels, and `validate()` rejected it at the very
  end of the run (`bin1_offset disagrees with pixels/bin1_id`), as it did on
  30 M pairs over 200 k contigs in the benchmarks. `create pairs` past its in-memory
  budget under `auto`, `create cool` with the external sort, and `reassign`'s
  regroup path streamed unsorted chunks in the same way. Every unordered write
  now sorts each chunk that is not sorted already (one vectorised check for
  those that are).
- **`MetaCooler.pixels(join=True)` names the contigs.** `chrom1` and `chrom2`
  held contig *ids* (`0`, `1`, …): `/bins/chrom` is a plain integer column in a
  metacool file, and cooler's join reports such a column as ids where
  `cooler.Cooler.bins()` converts it to names. The coordinates are now joined
  from `MetaCooler.bins()`. Pass `convert_enum=False` to get the ids.
- **`dump … | head` no longer reports a failure.** Closing the pipe early is the
  normal end of a pipeline, but the resulting `BrokenPipeError` is an `OSError`
  and so was rendered in the same red `Error: [Errno 32] Broken pipe` box as a
  bad input — *after* the rows had already been printed, which read as though the
  dump had failed. Every command now exits silently on a closed stdout with
  status `141` (`128 + SIGPIPE`), the same as `yes | head`, and no longer leaks an
  `Exception ignored in: …` from the interpreter's final flush.
- Answering `y` to a `cp`/`mv` overwrite prompt now actually overwrites; `-f`
  used to be the only way through.
- `show --genome`/`--genomes` are honoured at every `--level`, and the
  dense-matrix size guard applies at `--level bin` too.
- Counts are preserved as `int64` through `extract`, `flatten`, and `merge`, so
  re-binned sources no longer truncate.
- `.bgz` pairs files are decompressed correctly instead of being parsed as raw
  binary into an empty file; pairs dropped for an unknown contig or a missing
  position are now counted and reported.
- `mv` renames the HDF5 link in place instead of copying and deleting.
- A `--bins` BED with more than three columns (BED4/BED6) is read correctly
  instead of shifting `chrom`/`start`/`end` one column to the left. Because
  contig lengths are derived from the bins frame itself, the shifted table was
  self-consistent and creation went ahead with contigs named after coordinates.
- `create` reports when the `--contigs` and `--genomes` tables cover different
  sets of genomes: names assigned contigs but absent from the genomes table
  (kept, with derived `length`/`n_contigs`/`n_bins` and empty metadata) and
  names listed in the genomes table with no contigs (absent from `/genomes`).
  Both used to be silent, which made a `/genomes` table larger than the input
  look as though genomes had been invented.

- **cooler ≥ 0.11 no longer brings back the quadratic per-contig write
  cost.** cooler moved `write_bins` into `cooler.create._writer`; metacooler's
  shims looked in the old module and silently did nothing, so on cooler 0.12
  creating an 80 k-contig map took 13.9 s instead of 2.1 s, growing about 3×
  per doubling of contigs.
- **`merge`** ran cooler's writer without those shims (65 s → 3.1 s at 150 k
  contigs), floored float counts, lost `bin-size` when every contig was a
  single bin, crashed on `.mmetacool` entry URIs, and — in the CLI — put back
  the stale `metadata.qc` block it had just removed.
- **`create --force` keeps the previous map (and its `.ps.tsv`) until the new
  one has been written and validated**; it used to delete them before any
  work, so a failed run left nothing.
- A contig table with its own `genome_id` column no longer sends every contig
  to `__unbinned__`, and the same collision in `--genomes` no longer crashes.
- A `/` in a `--contigs`/`--genomes` column name (e.g. `reads/kb`) is stored
  as `_`; it used to create a nested HDF5 group that neither cooler nor
  `MetaCooler()` could open.
- `--contigs-format I,J,noheader` with extra columns no longer crashes after
  the whole pairs pass (they are stored as `col3`, `col4`, …).
- `.zst` pairs (and `.bz2` with an integer `--bins`) are read; the header
  scans used their own openers and failed.
- An empty pixel stream no longer crashes `create` under
  `--sort-strategy external`, nor `binnify`, `zoomify` or `aggregate` on a
  zero-pixel map.
- Fragment-level (`--bins file.bed`) binning is one vectorised lookup instead
  of a loop over contigs (13.1 s → 4.7 s at 80 k contigs; identical output).
- `aggregate --level genome` refuses a genome longer than 2^31 bp instead of
  writing a negative chromosome length.
- `show` keeps float counts at contig/genome level, and
  `show --transform log10` is `log10(1 + count)` as documented (single-count
  pixels used to render as empty).
- `--filter` `!=` / `!~` no longer match a missing text value.
- `extract --split` strips only a trailing `.cool` from `-o`, so
  `-o sample.rep1` and `-o sample.rep2` no longer collide.
- `create cool` keeps the source's `genome-assembly`.
- `MetaCooler.root` is the entry path for an `.mmetacool` entry, `info["sum"]`
  keeps a fractional sum, and `MetaCooler` has a `repr`.
- A `G:start-end` range on a `binnify --level genome` file (where every contig
  is also a genome) selects the contig instead of being refused.
- `qc --store` no longer crashes on a non-object `qc` metadata value.

### Documentation

- **The CLI reference gives editing its own section.** "Create and edit" is
  split into *Create* (`create`, `collect`), *Edit an existing map*
  (`reassign`, `annotate` and `metadata`, moved from *Inspect*, with a table of
  which one to use) and *Combine and re-bin* (`merge`, `binnify`, `zoomify`);
  `metacooler --help` groups the commands the same way.
- **The documentation site is restyled after doc.chromosomix.app.** The
  zensical theme keeps its layout but takes a new header, an in-column page
  footer with previous/next cards (also reached with the ← / → keys), a
  light/dark palette, framed code blocks and Starlight-style asides and tables
  (`overrides/`, `docs/stylesheets/metacooler.css`,
  `docs/javascripts/metacooler.js`). The home page is now the introduction and
  four entry tiles; its motivation, quick look, compatibility table and
  documentation map moved to a new [Why metacooler?](why.md) page, the on-disk
  layout to [Concepts](concepts.md#on-disk), and the `qc`/`ps` commands to the
  [Quickstart](quickstart.md#step-2-inspect-the-file).
- `COMMANDS.md` removed; [`docs/cli.md`](cli.md) is the single CLI reference.
- `_write_rebinned_metacool`: wrong `chrom_offset` caused by calling
  `np.searchsorted` on an unsorted `contig_names` array. Replaced with an
  explicit contig-name → index mapping.
- `_write_rebinned_metacool`: missing `validate()` call after write; corrupt
  files were not caught before being returned to the caller.

### Changed
- `ops/aggregate.py` centralises the accumulation logic in module-level
  helpers (`_aggregate_sparse` / `_aggregate_pixel_stream`) instead of
  duplicating it across call sites.

### Performance

- **Genome and contig retrieval goes through the offset indexes.** A genome
  resolves to its contigs through `indexes/genome_offset` (or, under a
  `fasta`/`alpha`/`cool`/`custom` ordering, `/contigs/genome_id`), a contig to
  its bins through `indexes/chrom_offset`, and a bin range to its pixel rows
  through `indexes/bin1_offset`; those rows are then read with cooler's own bin
  and pixel selectors, and nothing scans the bin table or the pixels outside
  them. `pixels_for_genome_pair`, `genome_bin_ids`, `genome_extent`,
  `contig_extent`, `bins_for_genome`, `bins_for_contig`, `dump -r/-r2` (long
  and wide), `dump -t pixels --genomes/--contigs/--filter` and `extract` all use
  it. On a 200 k-contig map, `dump -t pixels -r <contig>` went from 3.0 s to
  0.8 s (cooler: 1.0 s) and `pixels_for_genome_pair(g, g)` from 119 ms to
  3.5 ms. `genome_extent` still raises for a genome that is not contiguous.
  `extract` of a `symmetric-upper` map now writes in order, without cooler's
  merge. New public `MetaCooler.genome_contig_ids()` and
  `MetaCooler.genome_bin_ranges()`.
- **Opening a file runs only the structural checks.** `MetaCooler()` used to run
  the whole of `schema.validate()`, O(n_bins), on every open (2.8 s on a
  2 M-contig map). It now checks format attributes, required groups and
  columns, column lengths, the `/chroms` link, the count attributes and the
  length and endpoints of every offset index — O(n_columns) reads.
  `schema.validate(uri, full=False)` runs that subset; `metacooler validate`,
  `schema.validate()` and every writer still run the full check. A file
  cooler cannot decode (non-ASCII names) still fails the open with the named
  `MetaCoolerFormatError`. `pixels_for_genome_pair` now returns every pixel
  column, typed, when nothing matches (it returned an untyped three-column
  frame).
- **Pixels are aggregated on one `int64` key.** Every pixel metacooler builds
  itself is summed through `io/_utils.aggregate_pixels`: `(bin1, bin2)` folds
  into `bin1 << 32 | bin2`, which is sorted (a stable, run-detecting sort when
  the inputs are already sorted frames) and reduced with `np.add.reduceat`,
  instead of a pandas `groupby` over two columns. `create pairs` bins each chunk
  by sorting its keys and counting runs, and its in-memory sort frees each
  frame as soon as it is keyed. Count dtypes are kept exactly as before.
  `aggregate` and `network` aggregate their chunks the same way, and every
  caller lets `aggregate_pixels` choose the sort: a stable sort (which merges
  existing runs) when the keys come mostly in order, as a genome-grouped remap
  does, quicksort when they are scrambled.
- **Pair contig names are dictionary-encoded.** `create pairs` and `ps --pairs`
  ask pyarrow for the two chrom columns as `dictionary<int32, string>`, so the
  names are never materialised per pair and are mapped to contig ids once per
  distinct name per batch rather than once per row. The drop report (unknown
  contigs with examples, missing positions, out-of-bounds pairs) is unchanged.
  Together with the key-based aggregation, on a 200 k-contig, 30 M-pair
  library: `create pairs` 76.0 s / 3.54 GB → 28.1 s / 2.56 GB, `--sort-strategy
  external` 78.8 s / 3.67 GB → 39.9 s / 3.50 GB; outputs identical.
- **metacooler's own tables are compressed** like cooler's (gzip level 6,
  shuffle, chunked): `/genomes`, `/contigs`, `/bins/chrom`,
  `indexes/chrom_offset`, `indexes/genome_offset` and the QC columns, through
  one `io/_utils.write_column`, in `create`, `binnify`, `merge`, `reassign` and
  QC storage. They were written uncompressed: on a 200 k-contig map they took
  11.8 of 47.5 MB (`bins/chrom` alone 3.4 MB, against 0.15 MB now), and the
  file shrinks from 48.1 to 38.9 MB. A storage change only: filters are
  transparent to readers, and existing files read as before (see
  [Storage filters](format.md#storage-filters)).
- **`binnify` and `zoomify` stream re-binned pixels in order.** At `--level
  contig` the source-to-target bin map is monotonic, so a source pixel's new
  row is the new row of its `bin1` and the upper triangle is preserved: the
  source is cut at output-row boundaries of its `bin1_offset` into blocks of
  about `--chunksize` pixels, each block is read with cooler's pixel selector,
  mapped, sorted on its pixel key and reduced, and the blocks are written in
  order (`ordered=True`) — no temporary
  coolers, no merge passes, memory proportional to one block. `--level genome`,
  which reorders contigs, and `square` sources keep the unordered path (now
  also key-aggregated). `zoomify` coarsens each level from the coarsest level
  already written whose bin size divides it, as cooler's does (10 kb from 5 kb;
  2 kb and 5 kb from 1 kb); each level's counts are those of re-binning the
  base, and its provenance still names the base. On a 200 k-contig map,
  `zoomify -r 1000,2000,5000,10000`: 82.7 s / 4.23 GB → 27.5 s / 2.62 GB, every
  level identical to before.
- **`create cool` remaps in NumPy and sorts on the pixel key.** The remap of
  each source chunk (`_stream_remapped_pixels`, shared with `reassign`'s
  regroup path) no longer copies the chunk and swaps through `.loc`; and since
  contigs are only reordered, the in-memory sort is one argsort on the pixel
  key whose reduction is a no-op — kept because a cooler written without
  cooler's duplicate check can repeat a pixel, which is summed. On a
  200 k-contig cool: 25.4 s / 2.99 GB → 16.7 s / 2.25 GB (together with the
  key-based aggregation above), output identical.
- **Per-contig overhead cut at metagenome scale.** With two million contigs,
  `create pairs` spent ~25 s on its contig and genome tables alone, before a
  single pair (measured with a pairs file of headers only). The table builders
  (`_build_contig_order`, `_build_genomes_table`, `_build_contigs_table`) now
  resolve each contig's genome once per builder and do the grouping, sorting
  and summing in NumPy (one `lexsort`, one `np.add.at`) instead of a Python
  sort per genome with a per-contig key function; the contig-table parser zips
  object arrays rather than pandas' Arrow-backed columns (4× faster) and
  normalises each distinct genome name once; `validate()` detects repeated
  names with a sort instead of a hash-based `np.unique` (4× faster on byte
  strings); the ASCII checks and `_str_to_hdf5` are vectorised for `str`
  columns (falling back to the per-value path for non-ASCII text); and
  `binnify` hands cooler contig ids rather than two million names, which
  cooler iterated as Arrow strings several times per zoom level. Outputs are
  unchanged.
- **`MetaCooler()` opens cooler lazily.** Building a `cooler.Cooler` reads
  every contig name into a dict (1.4 s at two million contigs), which the
  open, `info`, `metadata`, `binsize`, `shape`, `root` and the genome and
  contig lookups (`genome_extent`, `contig_extent`, `genome_bin_ranges`, ...)
  never need: they read the attributes with cooler's own `info()` and the
  offset indexes. It is now created on first use of anything that reads bins,
  pixels or chroms, or resolves a region (`bins()`, `pixels()`, `matrix()`,
  `extent()`, `chromnames`, `bins_for_*`, `pixels_for_genome_pair`, `dump`,
  ...), all of which go through it. A contig name is found by one vectorised
  comparison over the stored `/contigs` names (or cooler's dict, once open).
  An open still refuses a map cooler could not decode (non-ASCII bytes in
  `/contigs`) with the named error. At XL: opening 1.37 s → 0.055 s. Also,
  the pairs header scans read bytes, and `create pairs` maps each batch's
  name dictionary through an object array, halving that step.
- **The contact-QC tally sums each block with one `bincount`.** Every
  contact gets the index of its category, and one `bincount` keyed on
  `(genome, category)` sums every category of every genome at once, where five
  masked passes used to select each category's contacts first. A chunk is
  classified in blocks of 2¹⁸ contacts, whose temporaries stay in cache,
  rather than 50 M at a time (a float-weighted tally, whose sums do not
  associate, still takes each chunk in one pass, so its bits are unchanged).
  Tallying the 73 M pixels of a 2 M-contig map: 6.4 s → 2.2 s, with a few MB
  of scratch memory instead of ~3 GB per 50 M-pixel chunk (the peak of
  `create cool`); `metacooler qc` on that map: 25.8 s / 5.5 GB → 16.6 s /
  3.6 GB; outputs identical.

### Packaging and CI

- The MIT license text ships as `LICENSE` (PEP 639 metadata).
- Corrected lower bounds: `pyfaidx>=0.7.2.2` (older releases import
  `pkg_resources`) and `rich-click>=1.9` (older releases cannot import the
  CLI). Dropped the unused `bioframe` dependency and `plotly` extra.
- The development toolchain is a `dev` dependency group, so `uv sync` installs
  it; as an extra, the documented `uv sync --dev` installed nothing.
- Python 3.13 and 3.14 are supported and tested. A `dependency-bounds` CI job
  runs the suite at the lowest and the newest versions every dependency range
  allows, and `tests/data/cli_tests.sh` runs in CI.
- Benchmarks against cooler 0.12.1: `benchmarks/benchmarks.qmd` times both tools
  from the command line on four reproducible synthetic metagenomes (10³ to 2 ×
  10⁶ contigs): creating a map from pairs, converting, zoomifying, querying a
  contig, a genome or a genome pair, and genome-level aggregation. The
  `benchmarks` workflow renders it for every release tag and on demand,
  attaches the page and its TSV tables to the release, publishes them on the
  documentation site at `/benchmarks/` (the docs build fetches them from the
  `benchmark-page` release), and keeps the datasets in a `benchmark-data-v<N>`
  release. The page says outright that every dataset is simulated (no
  accessions), and reports, beside wall clock: peak memory (for cooler's
  `dump | awk` pipelines, both stages added up), in the summary figure too,
  against the machine's RAM; the size on disk of the `.metacool` against the
  `.cool` with its binning tables and against one `.cool` per MAG (with what
  those hold); and 3 to 5 runs per command, with their spread drawn and
  tabulated. A run stopped at the time limit is drawn where it was stopped, as
  a lower bound, and no longer joined to the line. `cooler cload pairs` is not
  run on XL, where it has never finished within the time limit
  (`BENCH_SKIP_COOLER_CREATE`).

## [0.1.0]

Initial alpha release.

### Added
- `.metacool` HDF5 format: `genomes/`, `contigs/`, `bins/`, `pixels/`,
  `indexes/` tables with full cooler backward compatibility via `/chroms` soft
  link.
- `.mmetacool` collection format for grouping multiple metacooler entries in a
  single file.
- `MetaCooler` Python class: genome- and contig-aware accessors, aggregation,
  range selectors, and `to_cooler()` export.
- `from_pairs()`: streaming creation from 4DN pairs files with support for
  fixed-size and fragment-level bins.
- `from_cool()`: conversion from existing cooler files.
- `merge()`: merging replicate metacool files.
- CLI commands: `create pairs`, `create cool`, `merge`, `binnify`, `zoomify`,
  `extract`, `flatten`, `dump`, `network`, `aggregate`, `show`, `info`, `tree`,
  `attrs`, `metadata`, `ls`, `stack`, `cp`, `mv`, `rm`.
- Four contig ordering strategies for `create pairs` — `genome-then-length`,
  `genome-then-alpha`, `fasta`, `alpha` — plus `cool` for `create cool`.
- Four contig table input formats: `contigs`, `contig_genome`, `metator`,
  column-index spec.
- `--drop-unassigned` flag for excluding unassigned contigs.
- YAML/JSON metadata ingestion at creation time and via `metadata` subcommand.
- GitHub Actions CI across Python 3.10–3.13.
- Pre-commit hooks: ruff, ty, trailing whitespace, YAML/TOML/JSON validation.
