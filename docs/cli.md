# CLI reference

The `metacooler` command-line tool is the primary way to build, inspect, and
convert `.metacool` files. This page documents every command and option; run any
command with `-h/--help` for the same information in your terminal.

```console
metacooler --help
metacooler <command> --help
```

## Conventions

A few conventions hold across the whole CLI:

| Convention | Meaning |
|------------|---------|
| `METACOOL_PATH` | A **positional** path to a `.metacool` file, or an `.mmetacool` entry URI (`file.mmetacool::entries/<name>`). Every command takes its input this way — there are no input *options*. |
| `-o, --output` | Output path. Required unless the command writes to stdout. |
| `-f, --force` | Overwrite the output if it already exists. Available on **every** command that writes a file, including `dump`, `network`, and `show`. An output that is one of the command's own inputs is refused even with `-f`, and `create`, `reassign` and `annotate` keep the previous file until the new one has been written and validated. |
| `-v, --verbose` | Enable debug logging. Available on every command. Logging goes to stderr: metacooler writes no log file. |
| `-q, --quiet` | Suppress informational logging; warnings and errors are still printed. Available on every command. With both, `-q` wins. |
| `--genomes`, `--contigs` | Multi-value filters: repeat the flag or pass a comma-separated list (`--genomes MAG_01,MAG_02`). A comma after a backslash is part of a name, not a separator: a contig named `a,b` is `--contigs 'a\,b'` (in single quotes, so that the shell keeps the backslash). An explicitly empty value (`--genomes ''`) is **rejected** — it used to silently disable the filter, which turned an unset shell variable into a full dump. |
| `--filter` | Select by *property* rather than by name — see [Filtering with `--filter`](#filter) below. Available on `create pairs`, `create cool`, `collect`, `extract`, `sequences export`, `dump`, `network`, `aggregate`, `ps`, `show`, and `dendrogram`. |

!!! warning "A bare `.mmetacool` path is rejected"
    A `.mmetacool` file is a *collection*, not a single contact map. Every
    command that operates on one map (`dump`, `extract`, `info`, `binnify`,
    `show`, `metadata …`, …) requires an entry URI and refuses a bare collection
    path, listing the available entries in the error message:

    ```console
    $ metacooler dump reps.mmetacool -t genomes
    Error: Invalid value for 'METACOOL_PATH': 'reps.mmetacool' is an mmetacool
    collection; specify an entry, e.g. reps.mmetacool::entries/rep1
    ```

    Only `ls`, `tree`, and `attrs` — which describe the container itself —
    accept a bare `.mmetacool` path, and [`annotate`](#annotate), which then
    annotates every entry of the collection.

!!! warning "Contig and genome names must be ASCII"
    `create` refuses a non-ASCII name before it bins anything:

    ```console
    $ metacooler create pairs --pairs r.pairs --contigs mags.tsv -o out.metacool
    Error: Refusing to write a metacool file that cooler could not open — these
    names are not ASCII:
      /contigs.name: 'contig_é'
    ```

    `/contigs` doubles as cooler's `/chroms`, and cooler decodes every column
    of it as ASCII, so an accented contig name — or an accented value in any
    extra `--contigs` metadata column — makes the finished file unopenable by
    `cooler.Cooler()`, and therefore by `metacooler` itself. Genome names are
    held to the same rule because `aggregate --level genome` writes them into a
    `.cool` as chrom names. Extra `--genomes` metadata columns are exempt:
    cooler never reads that group, so accented taxonomy is fine there. See
    [Names must be ASCII](format.md#names-must-be-ascii).

New to the tool? Start with the [Quickstart](quickstart.md); for the ideas
behind genomes, contigs, bins, and levels, see [Concepts](concepts.md).

## Filtering with `--filter` { #filter }

`--genomes`/`--contigs` select by *name*. `--filter` selects by *property* —
"every genome over 1 Mb", "every contig over 10 kb", "every MAG above 90 %
completeness". One expression per flag; repeat the flag to require several
conditions at once.

```console
--filter "<table>.<column> <op> <value>"
```

| Part | Values |
|------|--------|
| `<table>` | `genomes` or `contigs` — and `clusters`, the clusters of a clustering round, for [`sequences export --round`](#sequences-export-genomes) only. **Always required** — the tables share column names (`length`, `genome`). |
| `<column>` | Any column of that table as `dump -H` prints it — `contigs.contig`, `contigs.genome`, `genomes.genome`, `length`, … — including the extra ones your `--contigs`/`--genomes` metadata tables added, and the [statistics](format.md#statistics) `dump` computes for the genomes and the clusters, which the map does not store: `genomes.n50`, and with markers `genomes.completeness`, `genomes.redundancy`, … (run `dump -t genomes -H` to see them). A stored column of the same name is read instead, as `dump` shows it. Names with spaces, dashes, or dots need no quoting: `genomes.Present Markers >= 50`. |
| `<op>` | `>` `>=` `<` `<=` `==` `!=`, plus `=~` / `!~` for a regular-expression match. A lone `=` means `==`. |
| `<value>` | A number — plain (`1000000`), scientific (`1e6`), underscored (`1_000_000`), or with a size suffix (`10kb`, `2.5Mb`, `1Gb`, case-insensitive) — or, for `==`/`!=`/`=~`, free text. |

`contigs.genome` is the **name of the genome** each contig is in (`/contigs`
stores it as the integer `genome_id`, which `dump` does not print), and it is
available during `create` too, before any id exists. A filter also accepts the
names the file stores the keys under — `contigs.name`, `contigs.genome_id`,
`genomes.name` — so an expression written for an earlier version still works.

```bash
# Genomes above 1 Mb, dumped as a table
metacooler dump gut_T0.metacool -t genomes -H --filter "genomes.length > 1Mb"

# Contigs of MAG_01 longer than 50 kb — names choose the candidates,
# the filter narrows them (this is an intersection, not a union)
metacooler dump gut_T0.metacool -t contigs -H \
    --genomes MAG_01 --filter "contigs.length > 50kb"

# The genomes that their marker genes say are complete and clean
metacooler dump gut_T0.metacool -t genomes -H \
    --filter "genomes.completeness >= 0.9" --filter "genomes.redundancy < 1.05"

# Several conditions at once
metacooler extract gut_T0.metacool -o big_complete.cool \
    --filter "genomes.length > 1Mb" \
    --filter "genomes.Completeness > 90" \
    --filter "contigs.length >= 10kb"

# Drop the sub-5 kb tail at creation time, so it never costs a bin
metacooler create pairs --pairs contacts.pairs.gz --bins 2000 --fasta assembly.fa \
    --contigs contig_data_final.txt --contigs-format metator \
    --filter "contigs.length >= 5kb" -o gut_T0.metacool
```

**Semantics.**

- **Repeating the flag ANDs** the conditions. There is no `or` and no
  parenthesised grammar — that is the price of letting a column be called
  `Weighted completeness` without backticks. For an `or`, run the two filters
  separately.
- **Names choose, filters narrow.** `--genomes MAG_01 --filter
  "contigs.length > 50kb"` is *MAG_01's long contigs*, not "MAG_01 plus every
  long contig in the file". With no `--genomes`/`--contigs` at all, the filter
  selects from the whole file.
- **A `genomes.*` filter selects that genome's contigs**, so it narrows the
  bins, pixels, and contigs tables too — not just the `/genomes` rows.
- **A contact counts when both its contigs are selected**, and **a genome
  stands for its selected contigs** where contacts are summed by genome
  (`network`, `aggregate` and `dendrogram` at the genome level): `network
  --level genome --filter "contigs.length >= 5kb"` sums the contacts between
  the genomes' contigs of 5 kb or more, and leaves the shorter ones out.
- **Missing values never match.** A row whose value is `NA` fails every
  comparison, including the negated `!=` and `!~`: a filter selects rows it can
  positively vouch for.
- **Text columns holding numbers still work.** MetaTOR writes `-` for an absent
  shotgun coverage, so `contigs.Shotgun_coverage > 3` coerces what it can,
  excludes the rest, and logs how many it could not read. A column where
  *nothing* is a number is rejected outright, with a pointer to `==`/`=~`.
- **Nothing selected is an error, not an empty file.** The message reports what
  each filter would have kept on its own, so a mistyped threshold is
  distinguishable from a genuinely empty intersection:

    ```console
    $ metacooler dump gut_T0.metacool -t genomes --filter "genomes.length > 1Gb"
    Error: Nothing passed --filter. On its own, each filter keeps:
      genomes.length > 1Gb  ->  0 of 49 genomes   <-- keeps nothing
    ```

- **Unknown columns are caught, with a suggestion.** `genomes.lenght > 1Mb`
  reports `Did you mean 'length'?` and lists the available columns. A malformed
  expression is rejected before the file is even opened.

!!! note "`--filter` in `create` is not the same as `--filter` in `extract`"
    In `create`, a dropped contig is never tiled into bins and its pairs are
    discarded while binning (counted in the usual drop summary), so the sub-kb
    tail of an assembly costs nothing at all — including the per-chunk
    `cooler.create` overhead, which scales with contig count. The `/genomes`
    rows, lengths, and offsets are then derived from what survives, so a genome
    left with no contigs disappears entirely.

    One column is unavailable there: `genomes.n_bins` does not exist until the
    bins are tiled, and asking for it says so rather than reporting an unknown
    column. Filter on `genomes.length` or `genomes.n_contigs` instead.

---

## Create { #create }

Build a map: from pairs files ([`create pairs`](#create-pairs)), from a cool
file ([`create cool`](#create-cool)), or from single-genome cool files, one
genome each ([`collect`](#collect)).

### `create pairs` { #create-pairs }

Create a `.metacool` file from one or more 4DN pairs files, a set of bins (one
per contig by default), and a contig-to-genome assignment table. **API:**
`metacooler.from_pairs` (`metacooler.io.create.from_pairs`).

```console
metacooler create pairs --pairs P [--pairs P2 ...] [--bins B] [--contigs C] -o OUT.metacool [OPTIONS]
```

| Option | Default | Description |
|--------|---------|-------------|
| `--pairs` | *required* | Pairs file, plain text or compressed with gzip, bgzip, bzip2, zstd or lz4: the compression is read from the file's first bytes, whatever its name (a zip archive, an xz file or a legacy LZ4 file is refused). A blank line inside the `#` header is allowed, and so are header lines below it, such as those of pairs files concatenated with `cat`, whose `#chromsize` lines must agree with the top header's (see [the guide](guides/from-pairs.md)). **Repeatable**: give one `--pairs` per Hi-C library of the same assembly and they are read back to back, in the given order, in one pass — see [Several libraries](#create-pairs-libraries). Not comma-split, since a path may contain a comma. A pair with an end on an unknown contig, with an empty position, or at or past its contig's end is dropped and counted, and a summary is logged; `metadata.qc.n_pairs_discarded` records the total. |
| `--bins` | one bin per contig | BED file of bins (no header), **or** an integer bin size in bp (e.g. `1000`) — one or the other. Left out, every contig is one bin, from 0 to its length: the map of contigs a contig binner such as MetaTOR reads. For an integer, or without `--bins`, contig lengths must come from the pairs `#chromsize:` header(s) or `--fasta`. |
| `-o, --output` | *required* | Output `.metacool` path. |
| `--contigs` | — | Contig-to-genome table; which columns hold the contig and the genome names is set by `--contigs-format`, and its other columns land in `/contigs`. It need not list every contig, but must name at least one contig of the assembly — see [The contig table](#create-contig-table). Leave it out to build a map with no binning yet. |
| `--contigs-format` | `contigs` | `CONTIG,GENOME[,noheader]`, each a 1-based position or a header name, or an alias for a binner's table — see [Contig and genome columns](#contigs-format) below. |
| `--genomes` | — | Optional genome metadata TSV; extra columns land in `/genomes`. It only *decorates* the genome rows derived from `--contigs` — it does not decide which genomes exist. A mismatch between the two tables is reported as a warning. See [Genomes metadata table](guides/from-pairs.md#genomes-metadata-table-optional). |
| `--genomes-format` | `genome_name` | Which column of `--genomes` holds the genome names: a 1-based position or a header name, plus `,noheader` when the table has no header line — e.g. `Name` for CheckM2's `quality_report.tsv`, `user_genome` for GTDB-Tk's summary. The default also reads a `genome` column, as `dump -t genomes -H` names it, in a table without `genome_name`; in a table `dump` wrote, the columns it computed (`length`, `n_contigs`, `n_bins`, the QC columns) are left out. |
| `--metadata` | — | JSON or YAML file of free-form metadata to embed. May **not** contain a key metacooler writes itself: `commands` (the provenance record), `qc` (the contact-quality block), `reassign` or `annotate` (those commands' histories). |
| `--contig-order` | `genome-then-length` | `genome-then-length`, `genome-then-alpha`, `fasta`, or `alpha`. See [Contig ordering](concepts.md#contig-ordering). |
| `--fasta` | — | Assembly FASTA, plain or gzip-compressed whatever its name, or a pipe (`<(zcat ...)`): the contig lengths when `--bins` is an integer or left out, rather than the pairs headers' `#chromsize:` lines, and the sequences the map stores (`--sequences`). A contig's length is its number of bases: a space or a blank line is none. Read once, and nothing is written beside it; a gzip-compressed or piped one is copied plain into the system's temporary directory (`TMPDIR`) to be read, a copy as large as the plain assembly that no run leaves behind, even killed: the map is not written if it has no room for it. |
| `--sequences / --no-sequences` | on | Store the sequences of the contigs from `--fasta` in the map (`/sequences`, see [the format](format.md#sequences)), so that [`sequences export`](#sequences-export) and MetaTOR need no assembly but the map: a quarter of a byte per base. `--no-sequences` stores the md5 of each contig's bases alone, which names the assembly without holding it. Without `--fasta`, neither. An assembly that gives a contig another number of bases than its length in the map, or holds a byte that is no base, is not stored, with a warning: the map is written without it. |
| `--assembly-name` | — | Name for this assembly / metagenome. Stored in the standard cooler `genome-assembly` attribute (reported as `assembly` by `info`). |
| `--drop-unassigned` | off | Drop contigs absent from the contig table instead of collecting them under `__unbinned__`. |
| `--filter` | — | Keep only the genomes/contigs matching an expression, *before* anything is binned — e.g. `--filter "contigs.length >= 5kb"`. Repeatable. See [Filtering with `--filter`](#filter). `genomes.n_bins` is not available here. |
| `--qc / --no-qc` | on | Tally contact-quality statistics while the pairs are binned and store them in `metadata.qc` plus the `qc_*` columns of `/genomes` and `/contigs`. See [`qc`](#qc). Costs a few vectorised operations per chunk, and is the only way to get an *exact* short/long split — binning throws the sub-bin distances away. The per-contig split is what lets a later [`reassign`](#reassign) keep it. |
| `--qc-threshold` | `1001` | Distance separating short- from long-range intra-contig contacts, measured between read positions: long-range from this distance on. The default makes `intra_contig_long` the pairs more than 1 kb apart, which MetaTOR's `mge` step reads. Accepts `bp/kb/Mb/Gb` suffixes. |
| `--ps / --no-ps` | on | Accumulate a **per-MAG P(s) curve** from the same pass and write it beside the output as `<output>.ps.tsv`. Measured on read positions, so it resolves distances the binned map cannot. No plot is drawn. See [`ps`](#ps). |
| `--ps-bins-per-decade` | `10` | Log-grid resolution of the P(s) table. |
| `--chunksize` | `50000000` | Pairs processed per chunk. This is chunk *granularity*, not read memory (the pyarrow read block is capped separately). Under `external` sorting each chunk becomes a temporary cooler at a fixed per-call cost that scales with contig count, so smaller chunks cost disproportionately more. |
| `--sort-strategy` | `auto` | Pixel sort strategy: `auto` (`memory` unless the binned pixels exceed 100 M rows), `memory` (sort in RAM — fast for small files), or `external` (stream to cooler's external sort — scalable). |
| `--nproc` | `1` | Threads binning pairs while the file is read and decompressed (which stays on one thread: one gzip stream). The output, QC block, P(s) table and drop report are identical whatever the value; each thread holds one more batch of pairs. Two threads take ~15 % off a 30 M-pair run; more add little. |
| `-f, --force` | off | Overwrite the output if it already exists. A `<output>.ps.tsv.previous`, which a run leaves when it is killed while it moves the map and its table into place or cannot remove that table afterwards, stops the command before it reads anything, with or without `--ps` and even with `-f`: check which table matches the map, keep it as `<output>.ps.tsv`, and remove the other (a file of your own of that name: rename it). See [A failed write](api/io.md#keep-partial). |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

!!! warning "`--contig-order fasta` needs a source of order"
    `fasta` means *"preserve the order of the input assembly"*, so it now
    **requires** either `--fasta` or a pairs file carrying `#chromsize:` header
    lines. Without one of those there is no assembly order to preserve;
    metacooler used to fall back silently to alphabetical order while still
    recording `contig-ordering="fasta"` in the file, so two files with different
    layouts claimed the same ordering and `merge` would scramble them.

```bash
# One bin per contig, no binning yet: the map a MetaTOR run starts from, the
# contig lengths read from the pairs header
metacooler create pairs --pairs contacts.pairs.gz -o gut_T0.metacool

# No binning yet: every contig in __unbinned__, to be binned with reassign later
metacooler create pairs --pairs contacts.pairs.gz --bins 2000 --fasta assembly.fa \
    -o gut_T0.metacool

# Fragment-level bins from MetaTOR output
metacooler create pairs \
    --pairs contacts.pairs.gz \
    --bins  fragments.bed \
    --contigs contig_data_final.txt --contigs-format metator \
    --genomes mag_table.tsv \
    --assembly-name gut_T0 \
    -o gut_T0.metacool

# Fixed 2 kb bins, contig lengths from FASTA
metacooler create pairs \
    --pairs contacts.pairs.gz \
    --bins  2000 --fasta assembly.fa \
    --contigs contigs2mag.tsv --contigs-format contig_genome \
    -o gut_T0_2kb.metacool
```

#### The contig table { #create-contig-table }

`--contigs` assigns contigs to genomes, and need not cover the whole assembly —
nor only this assembly:

- **A contig the table does not list** is collected under `__unbinned__`, or
  dropped with `--drop-unassigned`. So is one listed with an empty or NA-like
  genome name: `NA`, `N/A`, `nan`, `ND`, `n/d`, or `-1` (SemiBin2's label for
  an unbinned contig).
- **A row naming a contig the assembly does not have** is ignored, with a
  warning naming up to 10 such rows, so one table can serve several
  assemblies.
- **No table at all** — `--contigs` left out — builds a map with **no binning
  yet**: the cooler plus the genome layer, with every contig in a single
  `__unbinned__` genome, to be binned later with [`reassign`](#reassign).
  `--genomes` and `--drop-unassigned` are refused then — there is no genome to
  describe, and every contig would be dropped.
- **A table naming no contig of the assembly at all** — or with no row — is
  **refused**, before anything is binned. Every contig would land in
  `__unbinned__`, and that is never the map you meant: it is the wrong table,
  or the right one read with the wrong `--contigs-format` — typically a leading
  ID column read as `1,2`, which takes the IDs for contig names and the contig
  names for genome names.

```console
$ metacooler create pairs ... --contigs mags.tsv --contigs-format 1,2
Error: None of the 44 contig name(s) in the contig table mags.tsv matches a
contig in the bins file fragments.bed, so no contig would be assigned to a
genome.
  table names:      '1', '2', '3', ...
  assembly contigs: 'contig_1_000', 'contig_1_001', 'contig_1_002', ...
Check that the table describes this assembly and that --contigs-format (here
'1,2') selects its contig-name and genome-name columns.
```

The table is compared with every contig of the assembly — as named by the bins
file, the FASTA or the pairs `#chromsize:` header, whichever supplies the
contig lengths — *before* `--drop-unassigned` and `--filter` narrow them. A
filter that keeps only contigs the table does not list is therefore not a
refusal: those contigs are unbinned, as asked. `create cool` applies the same
rule against the cool file's contigs, and [`reassign`](#reassign) refuses such
a table too.

#### Contig and genome columns { #contigs-format }

`--contigs-format` says which two columns of the `--contigs` table hold the
contig and the genome names, in that order:

```console
--contigs-format CONTIG,GENOME[,noheader]
```

Each column is a **1-based position** (digits only) or a **header name**
(anything else), and the two can be mixed: `2,5`, `Name,Final_cluster`,
`1,Final_cluster`. Add `,noheader` when the table has no header line; only
positions work then. Names are looked up wherever they are in the header, and
every other column of the table is stored in `/contigs` (named `col3`, `col4`,
… in a table without a header). A column whose name metacooler uses itself is
renamed: `name`, `length`, `contig` and `genome` become `user_name`,
`user_length`, `user_contig` and `user_genome` (`contig` and `genome` are the
keys `dump` prints), and a `genome_id` column becomes `genome_id_col<N>`, after
its position (the key columns are relabelled by position, so a `genome_id` of
the table's own is never read as the assignment).

The default, `contigs`, means `contig_name,genome_name`: looked up by name, so a
table given without its format fails with its header listed instead of being
read with the wrong columns. A table that `dump -t contigs -H` wrote reads back
with it too: when a table has neither `contig_name` nor `genome_name` but both
`contig` and `genome`, as `dump` names them, those are read (and logged). Only
both: a table with `contig_name` and no `genome_name` is refused as before,
rather than read through some other column called `genome`. A table that starts
as a dump does (`contig`, `genome`, `length`) is read as one: the columns
`dump` computed from the map (`length`, the QC columns) are left out rather
than stored as `user_` metadata. A dump without a header reads back with
`contig_genome`. Aliases cover the tables common binners
write:

| Alias | Same as | Table |
|-------|---------|-------|
| `contigs` | `contig_name,genome_name` | metacooler's own layout (the default). |
| `contig_genome` | `1,2,noheader` | Two columns, contig then genome, no header. |
| `metator` | `Name,Final_cluster` | metaTOR 2.0's `contig_data_final.txt` (`Name`, `Final_cluster`). A table without `Final_cluster` but with `Final_bin`, as MetaTOR 1.x wrote it, is read through `Final_bin` (and logged); a spec spelled out, `Name,Final_cluster`, is read as written. |
| `dastool` | `1,2,noheader` | DAS Tool's `*_DASTool_contigs2bin.tsv`, and the tables its `Fasta_to_Contigs2Bin.sh` builds from FASTA bins (MetaBAT2, MaxBin2, …). |
| `binette` | `1,2,noheader` | Binette's `final_contig_to_bin.tsv`. |
| `semibin` | `contig,bin` | SemiBin2's `contig_bins.tsv`. |
| `vamb` | `contigname,clustername` | VAMB's `vae_clusters_unsplit.tsv` / `vae_clusters_split.tsv`. |

- **No binning yet, with contig metadata.** Leaving `--contigs` out builds a
  map with no binning yet; to store a table's columns (depth, GC, …) in it
  meanwhile, give the table with `NA` in the genome's place — `contig_name,NA`
  for a table with a header, `1,NA,noheader` for one without. Every contig then
  lands in `__unbinned__`, as without a table. `NA` has to be written out: a
  spec that just leaves the genome column off is an error, so a forgotten
  column cannot pass for "no binning". `--genomes` and `--drop-unassigned` are
  refused with it, as without a table.
- **An alias wins** over a header name it happens to equal; give such a column
  by position.
- **CONCOCT** writes comma-separated tables, which have no alias: convert one
  first (`tr ',' '\t' < clustering_merged.csv > clustering_merged.tsv`), then
  give its columns by position — contig first, cluster second: `1,2`, or
  `1,2,noheader` if the file has no header line.

#### Several libraries { #create-pairs-libraries }

Repeat `--pairs` to build one map from several libraries of the same assembly
(replicates, sequencing runs, restriction enzymes). The files are streamed back
to back, in the given order, as if they were one concatenated file, so
everything a single pass measures covers all of them, **exactly**: the summed
contacts, the QC block and its `qc_*` columns, the `<output>.ps.tsv`
P(s) table, and the dropped-pairs report with `n_pairs_read` /
`n_pairs_discarded`. One map per library joined with [`merge`](#merge) holds the
same contacts, and the same QC block and `qc_*` columns ([`merge` sums
them](#merge-qc)), but no P(s) table comes out of it.

```bash
# Three libraries of one assembly, in one pass: one map, one QC block, one P(s)
metacooler create pairs \
    --pairs gut_T0_DpnII.pairs.gz \
    --pairs gut_T0_HinfI.pairs.gz \
    --pairs gut_T0_rep2.pairs.gz \
    --bins  2000 \
    --contigs contig_data_final.txt --contigs-format metator \
    -o gut_T0.metacool
```

- **Headers.** The files' `#chromsize:` lines are united, in file order (the
  first file's contigs, then each contig new to a later file). A file without a
  header, or with only some of the contigs, is fine; one contig given two
  different lengths is an error naming both files, since the libraries were
  then aligned to different assemblies. The headers are read only where they
  are needed: for the contig lengths (integer or no `--bins`, without `--fasta`) or
  for the order (`--contig-order fasta` without `--fasta`).
- **Refused up front:** the same file given twice (its contacts would count
  twice), and a missing file — before any file is read, rather than after the
  others have been binned.
- **Streaming.** `--chunksize`, `--sort-strategy` and `--nproc` behave as for
  one file; a chunk may span two files, and the output is the same for every
  `--nproc`.
- **Provenance.** The `commands` record lists every `--pairs`, in order.
- **Recomputing P(s).** `ps --pairs` reads one file: to recompute the table of
  a map made from several, give it their concatenation (one header, then every
  file's pairs).

### `create cool` { #create-cool }

Create a `.metacool` file from an existing cooler file by adding the genome
hierarchy on top of its bins and pixels. **API:** `metacooler.from_cool`
(`metacooler.io.create.from_cool`).

```console
metacooler create cool --cool IN.cool [--contigs C] -o OUT.metacool [OPTIONS]
```

| Option | Default | Description |
|--------|---------|-------------|
| `--cool` | *required* | Input `.cool` file to convert. |
| `-o, --output` | *required* | Output `.metacool` path. |
| `--contigs` | — | Contig-to-genome table; which columns hold the names is set by `--contigs-format`. Must name at least one contig of the cool file — see below. Leave it out to build a map with no binning yet. |
| `--contigs-format` | `contigs` | Same grammar and aliases as `create pairs` — see [Contig and genome columns](#contigs-format). |
| `--genomes` | — | Optional genome metadata TSV. Decorates the genome rows derived from `--contigs`; same semantics and warnings as `create pairs`. |
| `--genomes-format` | `genome_name` | Which column of `--genomes` holds the genome names, as in `create pairs`. |
| `--metadata` | — | JSON or YAML metadata file (no key metacooler writes itself — see `create pairs`). |
| `--contig-order` | `genome-then-length` | `genome-then-length`, `genome-then-alpha`, `cool` (preserve the input's order), or `alpha`. |
| `--assembly-name` | — | Assembly / metagenome name, stored as `genome-assembly`. |
| `--drop-unassigned` | off | Drop unassigned contigs. |
| `--filter` | — | Keep only the genomes/contigs matching an expression, *before* the bins are remapped. Repeatable. Same semantics and caveats as `create pairs`. |
| `--qc / --no-qc` | on | Tally contact-quality statistics off the pixel stream being copied, and store them in `metadata.qc` plus the `qc_*` columns of `/genomes` and `/contigs`. A cool file has no read positions left, so intra-contig distances are measured between bin midpoints and the block records `source="pixels"`. See [`qc`](#qc). |
| `--qc-threshold` | `10000` | Distance separating short- from long-range intra-contig contacts, measured between bin midpoints: long-range from this distance on. At or below the bin size little but the diagonal is short-range, and a warning says so. Accepts `bp/kb/Mb/Gb` suffixes. |
| `--fasta` | — | The assembly the cool file is of (FASTA, plain or gzip-compressed): the sequences the map stores (`--sequences`). Every contig of the map must be in it, with as many bases as its length. |
| `--sequences / --no-sequences` | on | As `create pairs`: store the sequences of the contigs from `--fasta`, or with `--no-sequences` their md5s alone. |
| `--nproc` | `1` | Parallel reader threads for pixel remapping. |
| `--sort-strategy` | `auto` | As `create pairs`, but `nnz` is known up front so the 100 M-pixel threshold is compared directly. |
| `-f, --force` | off | Overwrite the output if it already exists. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

- Contig lengths always come from the cool file's own bins table: `--fasta` is
  read for the sequences alone.
- `--contig-order cool` is the only ordering that round-trips row order exactly;
  the default regroups contigs by genome. Without `--contigs`, it gives back the
  cool file's contigs, bins and pixels unchanged, plus the genome layer with one
  `__unbinned__` genome — and a later [`reassign`](#reassign) relabels such a
  map in place instead of rewriting its pixels.
- The `--contigs` table follows the rule of
  [`create pairs`](#create-contig-table), compared with the contigs of the cool
  file (its `chroms` table): unlisted contigs go to `__unbinned__`, rows naming
  a contig the cool file does not have are ignored with a warning, and a table
  naming none of its contigs is refused before a single pixel is read — before
  `--drop-unassigned` and `--filter` narrow anything.

```bash
metacooler create cool \
    --cool existing.cool \
    --contigs contig_data_final.txt --contigs-format metator \
    --genomes mag_quality.tsv \
    -o sample.metacool
```

### `collect` { #collect }

Collect single-genome cool files — one per species, strain, or MAG — into one
`.metacool` file, **one genome per input**. No contig-to-genome table is needed:
the file a contig comes from *is* its genome. **API:** `metacooler.collect`
(`metacooler.io.collect.collect`).

```console
metacooler collect A.cool B.cool [...] -o OUT.metacool [OPTIONS]
```

Inputs are `.cool` files, or one resolution of an `.mcool` each
(`E_coli.mcool::resolutions/1000`). Every input becomes a genome named after its
file stem (`E_coli.cool` → `E_coli`) unless `--names` says otherwise, and
**every contig is renamed `<genome>__<contig>`**, so the `chromosome` or
`contig_1` that so many assemblies share cannot collide.

| Option | Default | Description |
|--------|---------|-------------|
| `-o, --output` | *required* | Output `.metacool` path. It may not be one of the inputs. |
| `--names` | file stems | Genome name for each input, in input order — comma-separated or repeated. Names (or, without `--names`, file stems) must be unique. |
| `--genomes` | — | Optional genome metadata TSV; its genome-name column (`--genomes-format`) is matched against the genome names, and extra columns land in `/genomes`. A genome with no row keeps empty metadata, a row matching no input is ignored, and both are reported as warnings. |
| `--genomes-format` | `genome_name` | Which column of `--genomes` holds the genome names: a 1-based position or a header name, plus `,noheader` when the table has no header line. The default also reads a `genome` column, as `dump` names it, in a table without `genome_name`; in a table `dump` wrote, the columns it computed are left out. |
| `--contigs` | — | Optional per-contig metadata TSV; extra columns land in `/contigs`. See [The contigs table](#collect-contigs-table) below. |
| `--contigs-format` | `contig_name` | Which column of `--contigs` holds the contig names: a 1-based position or a header name, plus `,noheader` when the table has no header line — e.g. `contigName` or `1,noheader`. The default also reads a `contig` column, as `dump -t contigs -H` names it, in a table without `contig_name`; in a table `dump` wrote, its `genome` column is checked like `genome_name`, and the columns `dump` computed (`length`, the QC columns) are left out. |
| `--metadata` | — | JSON or YAML metadata file (no key metacooler writes itself — see `create pairs`). |
| `--filter` | — | Keep only the genomes/contigs matching an expression, before anything is written — e.g. `--filter "contigs.length >= 5kb"`. Repeatable. Unlike in `create`, `genomes.n_bins` is available: the bins come with the inputs. See [Filtering with `--filter`](#filter). |
| `--contig-order` | `cool` | Order of the contigs *within* each genome: `cool` keeps each input's own order, `genome-then-length` puts the longest first, `genome-then-alpha` sorts them by name. Genomes themselves are always laid out alphabetically, in `genome_id` order. |
| `--assembly-name` | — | Name for the collection, stored as `genome-assembly`. |
| `--qc / --no-qc` | on | Tally contact-quality statistics off the pixel stream being copied (`source="pixels"`, as in `create cool`). See [`qc`](#qc). |
| `--qc-threshold` | `10000` | Distance separating short- from long-range intra-contig contacts, measured between bin midpoints: long-range from this distance on. At or below the bin size little but the diagonal is short-range, and a warning says so. Accepts `bp/kb/Mb/Gb` suffixes. |
| `--sort-strategy` | `auto` | Only matters when `--contig-order` reorders an input's contigs: `auto` (in memory unless one such input exceeds 100 M pixels), `memory` (in RAM, one input at a time), or `external` (cooler's external sort). |
| `--chunksize` | `50000000` | Pixels read per chunk (peak-memory control), and the smallest chunk handed to cooler. |
| `-f, --force` | off | Overwrite the output if it already exists. An input is never overwritten. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

!!! warning "The inter-genome blocks are empty"
    Every input was binned on its own, usually from its own library, so no
    contact *between* two inputs was ever observed and the collected map holds
    none. It is not the map you would get by aligning one metagenomic library to
    the combined assembly — that is [`create pairs`](#create-pairs). Sequencing
    depth also differs between genomes exactly as it did between the inputs. In
    the QC block, `inter_genome` is 0 and every genome's `qc_intra_genome_ratio`
    is 1, by construction.

**All inputs must share one bin size** — or all have variable
(restriction-fragment) bins — because a metacool file has a single bin table.
An input whose every contig is a single bin (a phage, or a handful of short
plasmids) has no bin size of its own, and cooler reports it as variable; it
joins a collection of any bin size at least as long as its longest contig,
since its bins are exactly that grid.


```console
$ metacooler collect E_coli_1kb.cool B_subtilis_5kb.cool -o species.metacool
Error: The inputs are not binned alike, but a metacool file has a single bin
table:
  E_coli_1kb.cool: 1000 bp
  B_subtilis_5kb.cool: 5000 bp
Collect maps of one resolution — pick the same resolution from each .mcool
(file.mcool::resolutions/<binsize>), or coarsen the finer ones first ('cooler
coarsen').
```

A few inputs are refused outright, each with a message saying what to do
instead: a `.metacool` file or `.mmetacool` entry (it already holds several
genomes, which collecting would squash into one — `flatten` or
`extract --split` it first), the root of an `.mcool` (the message lists its
resolutions), and a cooler stored as a full `square` matrix.

- **No sort under the default order.** Genomes are laid out one after another,
  so each input is a single block of bins and its pixels only move within it.
  Under `--contig-order cool` every block stays sorted, and the whole collection
  is written in one streaming pass **without sorting anything**. The other
  orderings re-sort only the inputs whose contigs they actually moved, one at a
  time.
- **Round trip.** Under `cool`, `extract --genomes E_coli` gives back
  `E_coli.cool`, bin for bin and pixel for pixel; only the contig names carry
  their `E_coli__` prefix. A contig that already starts with its genome's prefix
  is not prefixed twice, so collecting such an extracted file again keeps its
  names.
- **Contig lengths** come from each input's bins, as in `create cool`.
  Balancing weights (`bins/weight`) are not carried over; re-balance the result
  with [`normalize ice`](#normalize) if you need them.
- **Pixel counts** keep their width: `int32` inputs stay `int32`, and one
  `int64` (or float) input widens the whole column rather than being truncated.

#### The contigs table { #collect-contigs-table }

`--contigs` attaches per-contig metadata — coverage, GC content, taxonomy — to
the collected contigs. It is a TSV whose contig-name column is the one
`--contigs-format` names: a 1-based position or a header name, plus
`,noheader` when the table has no header line (its other columns are then
named `col2`, `col3`, …). By default it is the column called `contig_name`,
wherever it is. Every column other than the contig names and `genome_name` is
stored in `/contigs`.

```text
contig_name	genome_name	coverage	gc
chromosome	E_coli	120.4	0.51
plasmid1	E_coli	310.2	0.47
chromosome	B_subtilis	98.0	0.44
```

- A row may name a contig **as in its input cool** (`chromosome`) or **as
  collected** (`E_coli__chromosome`).
- The `genome_name` column is optional. It says which genome a row describes,
  which is what makes a name several inputs share — `chromosome` above —
  unambiguous. Without it, such a name is an error rather than a guess.
- A `genome_name` is **checked, never used to re-assign**: a row placing a
  contig under a genome it does not come from is an error, since `collect`
  assigns every contig to the genome of its input file. A row about a genome
  that is not being collected is simply ignored, so one master table can serve
  several collections.
- Rows matching no contig are ignored and reported; a contig described twice
  keeps its last row. A column named `name`, `length`, `genome_id`, `contig` or
  `genome` is stored as `user_name`, `user_length`, `user_genome_id`,
  `user_contig`, `user_genome`.
- Values must be ASCII: cooler reads every column of `/contigs`. See
  [Names must be ASCII](format.md#names-must-be-ascii).

```bash
# One genome per cool file, named after the files
metacooler collect E_coli.cool B_subtilis.cool S_aureus.cool -o species.metacool

# One resolution from each .mcool, with explicit genome names
metacooler collect \
    E_coli.mcool::resolutions/1000 B_subtilis.mcool::resolutions/1000 \
    --names Escherichia_coli,Bacillus_subtilis \
    -o species_1kb.metacool

# Genome and contig metadata, and no contig under 5 kb
metacooler collect *.cool \
    --genomes species.tsv --contigs contig_metadata.tsv \
    --filter "contigs.length >= 5kb" \
    -o species.metacool
```

---

## Edit an existing map { #edit }

Four commands change what a map says of its genomes and contigs, each a
different part of it, and none re-bins a single contact; those that store the
results of other tools in it — clustering rounds, links, dendrograms,
scaffolds, marker genes, lineages — are [below](#results).

| Command | What it changes | Cost |
|---------|-----------------|------|
| [`reassign`](#reassign) | Which genome each contig belongs to — moving contigs, merging or splitting MAGs, renaming a genome, unbinning contigs — and everything that follows from it: the `/genomes` rows and their ids, the per-genome QC counts, and possibly the contig layout; the new genomes are recorded as a [curation round](#reassign-curation). | Seconds when the contigs keep their places (plus a copy of the file, in place or not); a rewrite of every pixel when restoring a genome-grouped layout means moving them ([why](#reassign-layout)). |
| [`annotate`](#annotate) | The extra columns of `/genomes` and `/contigs` — completeness, taxonomy, depth, sample, … — which columns of `/genomes` are [labels](format.md#results-and-labels), and how `/contigs` columns are [aggregated](format.md#aggregates) per genome; never the assignment or the columns metacooler computes from it. | Seconds, plus a copy of the file in place. |
| [`normalize`](#normalize) | A weight column of `/bins` — ICE (by default genome by genome), NormCC or HiCzin — and never a pixel. Any other tool's normalization is stored the same way, from Python. | One pass over the pixels (tens for `ice`), plus a copy of the file and its full validation. |
| [`metadata`](#metadata) | The free-form `metadata` attribute: sample, enzyme, sequencing run, … | A copy of the file. |

`reassign` and `annotate` write either an edited copy (`-o`) or the map itself
(`--inplace`); `normalize`, `metadata`, `qc --store` and the commands that
[store results](#results) always edit the map itself, as `cooler balance`
does.

An edit of the map itself — `reassign --inplace`, `annotate --inplace`,
`normalize`, `metadata add|remove|load`, `qc --store`, `clusters add|drop`,
`links add|drop`, `dendrogram`, `scaffolds add|drop`, `markers add|drop`,
`taxonomy add|drop`, `sequences add|drop`, the collection commands `cp`, `mv`
and `rm` and, from Python, `store_weights`,
`write_clusters`, `drop_clusters`, `write_dendrograms`, `drop_dendrograms`,
`write_links`, `drop_links`, `write_scaffolds`, `drop_scaffolds`,
`write_markers`, `drop_markers`, `write_taxonomy`, `drop_taxonomy`,
`write_sequences`, `drop_sequences` and the
entry functions — never writes the map: under the map's
lock, taken before it reads the map, it writes a **staged copy** in a private
directory beside it, validates it in full, and renames it over the map. So the
map is whole whatever stops the edit — an error, Ctrl-C, a failed validation.
The staged copy is made object by object, so it leaves behind the space that
earlier edits left in the map (HDF5 never reclaims what an edit replaces): a
map holds at most what its last edit replaced, and does not grow from one edit
to the next. An edit costs one copy of the file, in time and in disk space
beside the map (the map and its copy, at the peak), and a full validation, and
needs a writable directory. The map keeps
its owner and group where the process may set them (a member of a shared
map's group keeps its group, and a warning names what it cannot keep), its
mode and its extended attributes, POSIX ACLs included; a map without write
permission is refused, as editing it in place was. An edit through a symbolic
link edits its target, and the link keeps pointing at it; an output (`-o`)
that is a link is replaced, never written through. A program that writes the
map without metacooler's lock (`cooler balance`, say) while its copy is
edited makes the edit fail rather than lose that program's write.

The lock, `<map>.lock`, keeps a second writer out — another process, or
another thread: it is refused with the pid, host, start and command of the one
writing. A lock left by a process that is gone — killed outright (`kill -9`),
or stopped by a scheduler's `SIGTERM` at its time limit: metacooler sets no
signal handler — is taken over by the next writer on the same host, with a
warning. A lock of another host (or of another machine or PID namespace
under the same host name: a container) is never broken: the error names the
lock file, and what its holder staged there, to delete once that process is
gone. Whoever takes the lock next removes what a killed writer staged, naming
it.

A command that writes a new map — `create`, `collect`, `reassign -o`,
`annotate -o`, `binnify`, `zoomify`, `aggregate`, `extract`, `merge`,
`flatten`, `stack`, `cp` into a new collection — takes no lock: one killed
outright leaves nothing that stops it running again, from any host. It
refuses an output whose lock, `<output>.lock`, a live process (or another
thread, or a process this host cannot check) holds — an edit session that
writes there, or a pipeline that holds it for its run (metaTOR does) —, and
checks that again right before it renames its output into place. Two
commands writing one output at once are not kept apart: give them two
paths. An output that is a symbolic link is replaced, never written
through: with `--force` the link is replaced by the new file (its target is
left as it is; a command that stages its output replaces it only once the
output is complete), and without `--force` a link, even a dangling one, is
an existing output. An output that is a directory, a device or a FIFO
(`-o /dev/stdout`), or a link to one, is refused, and never removed. A
command that reads a map while it is replaced, or a `MetaCooler`
opened before, stops with an error rather than mixing two versions of the map:
open it again. See [In-place writes](format.md#in-place-writes).

`reassign` and `annotate` meet in one place: a reassignment empties the
results of the genomes whose contigs it changes — a completeness, a
classification, computed from their old contigs — and names them, and keeps
their labels (see [Results and labels](format.md#results-and-labels)).
Compute those results again on the new genomes and store them with
`annotate --replace`.

One option of another command also edits a map: [`qc --store`](#qc) writes the
contact-quality block and the `qc_*` columns back into the map it measured.

### Several edits at once, from Python { #staged-edit }

Each in-place edit copies and validates the whole map. A pipeline that makes
several edits in a row opens one **edit session** instead: one staged copy,
written by every writer it is given to, validated once and renamed once.

```python
import metacooler

with metacooler.staged_edit("sample.metacool") as staged:
    metacooler.annotate(staged, contigs_table="depth.tsv", inplace=True)
    metacooler.store_weights(staged, "w", weights, method="tool", depends_on="pixels")
    metacooler.write_clusters(staged, rounds, clusters, members)
# Here, and only here, sample.metacool is replaced: whole, validated.
```

- Every writer — `annotate(inplace=True)`, `reassign(inplace=True)`,
  `store_weights`, `write_clusters`, `drop_clusters`, `write_dendrograms`,
  `drop_dendrograms`, `write_links`, `drop_links`, `write_scaffolds`,
  `drop_scaffolds`, `write_markers`, `drop_markers`, `write_taxonomy`,
  `drop_taxonomy`, `contact_qc(store=True)`, the `normalize_*` functions, the
  entry functions — given the staged map by
  the session's thread writes it directly: no copy, no validation, no lock of
  its own. Another thread is refused it, and so is any other process, a
  forked child included (the staged map has a lock file of its own, naming the
  session's process). The session's thread may also write the staged map
  whole, as an output: `reassign(map, table, output=staged, force=True)`. A
  write of the map itself (not of its staged copy) from the session's thread
  is refused while the session runs, and so is an output written over it, or
  over the session's output.
- On any failure, `KeyboardInterrupt` and `SystemExit` included, the staged
  copy is removed and the map is left as it was; so is a map that another
  program wrote meanwhile (`MapChangedError`). A writer that fails once it has
  the staged map fails the session: even if its error is caught, nothing is
  written when the session ends (`RuntimeError`, from that error), since the
  staged map may hold part of that write. A session whose staged map is as it
  was copied (inode, size, times of modification and change) leaves the map as
  it is, whatever ran; one that did renames the staged map over it, which
  holds at most what the session's writers replaced: the map does not grow
  from one session to the next, and its history is bounded
  ([the format](format.md#history)). A writer's history
  (`reassign`'s `source`) names the session's map, never the staged path.
- `staged_edit(uri, output=PATH)` copies the map to a new file instead, an
  entry of a `.mmetacool` as a standalone `.metacool` (refused if `PATH`
  exists, unless `force=True`; a link at `PATH` is replaced, not followed). It
  holds the lock of `PATH` (`PATH.lock`, the lock `metacooler.lock(PATH,
  follow_symlinks=False)` takes: a link at `PATH` is not followed), stages
  beside `PATH`, and takes no lock of the map, which it only reads: a holder
  of the map's lock does not block it, and the map's directory need not be
  writable. What was read from the map as the session copied it stays
  current, whatever is written to the map since; a map written between the
  check of `planned` and the copy is refused. A write of the map or of `PATH`
  from the session's thread is refused while it runs; without `force`, a file
  created at `PATH` meanwhile is kept, and the session fails
  (`FileExistsError`).
- `planned=mc` refuses a session on a map that changed since `mc` was opened;
  `command=` names the session in the lock it takes. A session in place takes
  the map's lock unless its thread holds it already (`metacooler.lock`), and a
  nested session on the same map joins the open one.
- A map read for an edit that is not the staged map — `store_weights(staged,
  ..., source=mc)` with `mc` opened on the map before the session, or
  `planned=mc` of a nested session — must still have the staged map's bins
  (the same contig name, start and end, bin by bin): after a re-grouping in
  the session it does not, and the write is refused (`MapChangedError`).
  Nor may a weight computed from it depend on what a write of the session
  changed: after a relabelling, `depends_on=["genome_id"]` is refused; after
  `annotate` replaced `coverage`, `depends_on=["contigs/coverage"]` is — `mc`
  opened on the map holds the map as the session found it, whenever it was
  opened, and whatever was written to it since. `store_weights`,
  `write_clusters`, `drop_clusters` and `metadata` change nothing a weight
  depends on; a re-grouping, a new map written over the staged map or a raw
  `h5py` write, anything. A [link set](format.md#links) found from such a map,
  `write_links(staged, ..., source=mc)`, is checked the same way, and it may
  depend on a clustering round, which `write_clusters` and `drop_clusters`
  change. In a session on a collection, only the writes of
  the weight's own entry count. Compute from the staged map instead, read
  after the last write that changed what the weight depends on — several
  weights may come from one read, as long as no write between changes what
  each depends on:

  ```python
  with metacooler.staged_edit("sample.metacool") as staged:
      metacooler.reassign("sample.metacool", "bins.tsv", output=staged, force=True)
      metacooler.annotate(staged, contigs_table="depth.tsv", inplace=True)
      mc = metacooler.MetaCooler(staged)  # after both
      metacooler.store_weights(
          staged,
          "hit",
          weights_from(mc),
          method="tool",
          depends_on=["pixels", "contigs/depth"],
          source=mc,
      )
  ```
- A `MetaCooler` of the staged map, opened before a write of the session,
  stops reading after it (`MapChangedError`), what it keeps (`contigs`,
  `bins()`, ...) included: open it again.

### `reassign` { #reassign }

Move contigs between genomes (MAGs) in a file that already exists, from a
new contig-to-genome table — a re-binning, a curation pass, a merge of two
MAGs — or from one of the map's own [clustering rounds](format.md#clusters).
The contact matrix is **never recomputed**: the contigs, their lengths and
their bins are those of the source file and every pixel keeps its count. The
new genomes are recorded as a [curation round](#reassign-curation) of the
map's clusters.
**API:** `metacooler.reassign` (`metacooler.io.reassign.reassign`).

```console
metacooler reassign METACOOL_PATH --contigs TABLE -o OUT.metacool [OPTIONS]
metacooler reassign METACOOL_PATH --contigs TABLE --inplace [OPTIONS]
metacooler reassign METACOOL_PATH --round NAME -o OUT.metacool [OPTIONS]
```

| Option | Default | Description |
|--------|---------|-------------|
| `--contigs` | — | New contig-to-genome table. It need not list every contig — see `--missing`. Only its two name columns are read; extra columns are ignored. Give it or `--round`. |
| `--contigs-format` | `contigs` | Same grammar and aliases as `create pairs` — see [Contig and genome columns](#contigs-format). `NA` as the genome column moves every contig the table lists to `__unbinned__`. |
| `--round` | — | Take the assignment from a clustering round of the map instead of a table — see [A round as the genomes](#reassign-round). |
| `-o, --output` | *required* | Output `.metacool` path. Required unless `--inplace`. |
| `--inplace` | off | Rewrite `METACOOL_PATH` itself instead of writing a new file: through a staged copy, which replaces it once it validates, under the map's lock (see [Edit an existing map](#edit)). Refused for an entry of a collection whose contigs have to move (see `--layout`). |
| `--genomes` | — | Genome metadata table for the *new* genomes. **Replaces** the metadata columns carried over from the source `/genomes` table rather than merging with them. To add or change a few columns without reassigning anything, use [`annotate`](#annotate). |
| `--genomes-format` | `genome_name` | Which column of `--genomes` holds the genome names, as in `create pairs`. |
| `--missing` | `keep` with `--contigs`, `unbinned` with `--round` | What to do with a contig the table (or the round) does not mention. `keep`: leave it in its current genome, so a short table is an incremental edit. `unbinned`: move it to `__unbinned__`, so the table is authoritative. Neither drops a contig. |
| `--layout` | `auto` | `auto`, `keep`, `genome-then-alpha`, or `genome-then-length` — see below. |
| `--metadata` | — | JSON or YAML metadata file (no key metacooler writes itself — see `create pairs`). |
| `--qc / --no-qc` | on | Keep the contact-quality block when the source carries one, for the new genomes — see [What a reassignment invalidates](#reassign-invalidates). With `--no-qc` the block and its `qc_*` columns are dropped and not replaced. |
| `--record-as` | `curation_<k>` | Name of the [curation round](#reassign-curation) that records the new genomes, replacing a curation round of that name; a tool's round of that name is refused. Recorded whatever; by default, only when a contig moved and no round holds the new genomes already. |
| `--no-record` | off | Record no curation round. |
| `--chunksize` | `50000000` | Pixels read per chunk: remapped on the re-ordering path, and classified when the QC block is stored. |
| `-f, --force` | off | Overwrite the output if it already exists. The previous file is replaced only once the new one has validated, and an input (the map, `--contigs`, `--genomes`, `--metadata`) is never overwritten. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

What is rewritten, and what is not:

- `/genomes` is *derived* from the assignment, so the whole table is rebuilt:
  rows appear and disappear as genomes are created and emptied, every
  `genome_id` is renumbered (`__unbinned__` first, then alphabetical), and
  `length`, `n_contigs` and `n_bins` are recomputed. So is
  `indexes/genome_offset`.
- `/contigs` keeps its rows and every extra column; only `genome_id` changes
  (and its two QC columns, with the QC block — below).
- `/bins` and `/pixels` are untouched unless the layout has to be restored
  (below).

#### A round as the genomes { #reassign-round }

`--round NAME` makes one of the map's [clustering rounds](format.md#clusters)
its genomes, whichever tool wrote it (`dump -t clusters` lists them):

- each contig of the round goes to the genome named after its cluster, and
  the contigs the round does not hold go to `__unbinned__` (`--missing keep`
  leaves them in their genomes instead, which keep their metadata, with a
  warning naming them);
- the clusters' own columns (completeness, contamination, …) become the
  genomes' metadata, replacing those carried over from `/genomes`, as
  `--genomes` does — and a `--genomes` table, if given too, is used instead;
- a cluster named as no genome (`NA`, `ND`, `-1`, …, as in a contigs table)
  sends its contigs to `__unbinned__`, and a cluster without a contig makes no
  genome; both are named in a warning;
- a round in which a contig is in two clusters is refused: an assignment puts
  each contig in one genome;
- the clusters themselves are left as they are, and the reassignment's entry
  in the map's history records the round; the genomes are the round's, so no
  curation round is recorded.

#### The curation, recorded { #reassign-curation }

Each reassignment that moves a contig records the genomes it made as a
[curation round](format.md#curation-rounds) of the map's `/clusters`:
`curation_1`, then `curation_2`, …, one cluster per genome, named after it,
with its contigs (`__unbinned__` is none), marked `"curation": true`, with the
table or round it came from as its parameters. It records none when a round of
the map holds the new genomes already — after `--round`, or a revert.
`--record-as NAME` names the round (and records it whatever moved), and
`--no-record` records none.

The curation then stays in the map, next to the binning it started from:

```bash
metacooler reassign gut.metacool --contigs fixes.tsv --inplace     # curation_1
metacooler reassign gut.metacool --contigs more.tsv --inplace      # curation_2
metacooler dump gut.metacool -t clusters                           # the binning's rounds and both curations
metacooler reassign gut.metacool --round curation_1 --inplace      # back to the first curation
metacooler summary gut.metacool                                    # genomes: ... (round curation_1)
```

`dump -t clusters` gives each cluster's `genome`, the genome of the map whose
contigs it holds exactly, and `summary` and `clusters list`
(`MetaCooler.genome_round`) the round the genomes are: both are computed on
read, never stored. A binning tool that
writes its run's rounds again — `metator pipeline` on the curated map —
replaces its own rounds and keeps the curation rounds.

#### The layout, and why a reassignment can cost a full rewrite { #reassign-layout }

Under a genome-grouped `contig-ordering` (`genome-then-length`,
`genome-then-alpha` — the defaults) the contigs are *physically* laid out in
ascending `genome_id` order. That is what makes `genome_offset` delimit a
genome's contig block and a genome's bins a contiguous range, which
[`show`](#show), [`ps`](#ps) and `MetaCooler.genome_extent()` all rely on. Move
one contig between two non-adjacent MAGs and the layout no longer holds —
[`check`](#check) rejects the file, and it is right to.

Restoring it means permuting the contigs, hence the bins, hence every pixel's
bin ids: an O(nnz) rewrite. `--layout` is the choice between paying that and
giving up the guarantee:

| `--layout` | What it does | Cost |
|------------|--------------|------|
| `auto` | Re-group a file whose `contig-ordering` is genome-grouped; leave the order of any other file (`fasta`, `alpha`, `cool`) alone, since it never made the promise. A file whose genomes were contiguous anyway — every [`collect`](#collect)ed map, under `cool` — is relabelled too, with a warning naming any genome the new assignment scatters. | Whichever of the two below applies. |
| `keep` | Never re-order. The file is recorded as `contig-ordering="custom"`, because it can no longer claim to be grouped. | O(n_contigs) — the file is copied and four datasets are rewritten. |
| `genome-then-alpha`, `genome-then-length` | Re-group with that strategy, whatever the source used. | O(nnz) — bins are permuted and pixels remapped and re-sorted. |

A re-grouping that turns out to reproduce the order the file already has is
detected and skipped, so merging two adjacent MAGs, renaming one, or unbinning
a contig usually costs nothing. `--inplace` re-orders too: the new map is
written beside the old one and replaces it once it validates. An entry of a
collection, which is not a file of its own, can only be relabelled in place: a
re-ordering is refused there, before anything is written.

Re-grouping folds every remapped pixel into the upper triangle, which is only
right for a symmetric matrix. A map stored as `storage-mode="square"` does not
promise one, so re-grouping it is refused; `--layout keep` relabels it without
moving a pixel.

!!! warning "`--layout keep` gives up contiguous genomes"
    Under `contig-ordering="custom"` a genome's contigs may be scattered
    through `/contigs`, so `genome_offset` no longer delimits them and anything
    that needs one bin range per genome fails loudly rather than returning a
    range that includes foreign bins:

    ```console
    $ metacooler show out.metacool --genomes MAG_01 -o mag01.png
    Error: Genome 'MAG_01' is not contiguous in bin space under contig-ordering
    'custom'; a single bin range cannot represent it. […]
    ```

    Selecting by contig *membership* is unaffected: `dump --genomes`,
    `extract --genomes`, `MetaCooler.bins_for_genome()` and
    `MetaCooler.genome_bin_ids()` all still work. Re-run with
    `--layout genome-then-alpha` to get the contiguity back.

#### What a reassignment invalidates { #reassign-invalidates }

- **Half of the QC block.** Two of its four categories
  (`inter_contig_intra_genome` and `inter_genome`), and every per-genome `qc_*`
  count, are defined by the contig-to-genome assignment; the two intra-contig
  categories are not — a contact inside one contig stays inside it whichever
  genome the contig is given to. So with `--qc` (the default) the block is
  *carried*, not recomputed: the per-contig `qc_intra_contig_short` /
  `qc_intra_contig_long` columns of `/contigs` are kept and summed per new
  genome, and only the two inter-contig categories are re-measured from the
  pixels — exactly, at any bin size, since all a pixel needs for them is the
  contig and the genome of each of its bins. Every other key (`source`,
  `distance_threshold`, `binsize`, `n_pairs_read`, `n_pairs_discarded`) is kept,
  so a map made by [`create pairs`](#create-pairs) keeps the short/long split
  it measured on read positions: reassigning it gives the block that
  `create pairs` with the new table would have given. A source without the
  per-contig columns — written by metacooler 0.2.0 or earlier — has its block
  recomputed from the pixels instead, at its own distance threshold, with
  intra-contig distances measured between bin midpoints (`source="pixels"`).
  A warning names what that loses when the block was measured on read
  positions (at one bin per contig, `intra_contig_long` drops to 0); otherwise
  an INFO line says so. The new block is measured before anything is written,
  so a run stopped meanwhile — `--inplace` included — leaves the source's
  block as it was. With `--no-qc` the block is dropped and
  [`qc --store`](#qc) can add one back later.
- **Per-genome columns.** The extra columns of the source `/genomes` are
  carried over for the genomes that survive. A genome whose contigs changed
  has its [results](format.md#results-and-labels) (completeness,
  contamination, …, computed from its old contigs) emptied, with a warning
  that names it, and keeps its labels (`annotate --label`); a genome renamed
  or renumbered keeps its contigs, and every value. Pass `--genomes` with a
  fresh table to give the genomes all their columns instead: nothing is then
  carried. `/contigs` columns are always still true — contigs are not
  modified.
- **Dendrograms and link sets, where they no longer hold.** Of the
  [dendrograms](#dendrogram), those of the genomes that keep their contigs
  stay — that of the genomes when each of its genomes does and no genome is
  made that it would not place —, renumbered, and the others are dropped,
  named in a warning. Of a link set found from the
  assignment (metaTOR's hosts, say), the links whose units the reassignment
  does not touch stay: a mobile element in contact with neither the genomes
  that changed nor their contigs keeps its hosts, and the set records the
  units it then says nothing of, which a warning names
  (`MetaCooler.link_sets[NAME]["unresolved"]`); see
  [the format](format.md#links-reassign). A genome renamed keeps its contigs,
  and with them its dendrograms and links; `__unbinned__` is no genome, and
  its contigs making a genome whole make a new one. Run the tool again to
  find what was dropped.
- **`merge` compatibility.** [`merge`](#merge) requires identical contigs,
  genomes and ordering, so a reassigned file no longer merges with un-reassigned
  replicates. Reassign every replicate with the same table, or merge first and
  reassign the result.

!!! note "`reassign` never adds or removes a contig"
    A name in the table that is not a contig of the file is ignored with a
    warning (and a table matching *no* contig at all is refused — that is a
    wrong table, or a wrong `--contigs-format` — as it is by
    [`create`](#create-contig-table)). To *drop* contigs, and the pixels that
    touch them, use [`extract`](#extract).

```bash
# Incremental: move two contigs into MAG_07, leave everything else alone
metacooler reassign gut_T0.metacool --contigs fixes.tsv -o gut_T0_curated.metacool

# A fresh MetaTOR run is authoritative: anything it does not bin becomes unbinned
metacooler reassign gut_T0.metacool \
    --contigs contig_data_final.txt --contigs-format metator \
    --missing unbinned \
    --genomes mag_quality_v2.tsv \
    -o gut_T0_v2.metacool

# Relabel a 400 GB file without re-sorting its pixels (copied once, as stored)
metacooler reassign huge.metacool --contigs fixes.tsv --layout keep --inplace

# One entry of a collection; the output is a standalone map
metacooler reassign reps.mmetacool::entries/rep1 --contigs fixes.tsv -o rep1_v2.metacool
```

### `annotate` { #annotate }

Add, replace or drop the **extra columns** of `/genomes` and `/contigs` in a
map that already exists — completeness and taxonomy from CheckM2 or GTDB-Tk,
depth from a depth table, the sample of each genome, anything that arrives
after the map was built — and say which columns of `/genomes` are labels.
Rows are matched by name; the genome assignment, the bins and the pixels are
never touched: with `-o`, the cost is a copy of the map; with `--inplace`, a
staged copy that replaces it (see [Edit an existing map](#edit)). **API:**
`metacooler.annotate` (`metacooler.io.annotate.annotate`).

```console
metacooler annotate METACOOL_PATH [--genomes T] [--contigs T] [OPTIONS] (-o OUT | --inplace)
```

| Option | Default | Description |
|--------|---------|-------------|
| `--genomes` | — | Genomes metadata table. Its genome-name column (`--genomes-format`) is matched against `/genomes/name`; every other column is added to `/genomes`. |
| `--genomes-format` | `genome_name` | Which column of `--genomes` holds the genome names: a 1-based position or a header name, plus `,noheader` when the table has no header line — e.g. `Name` for CheckM2's `quality_report.tsv`, `user_genome` for GTDB-Tk's summary. The default also reads a `genome` column, as `dump -t genomes -H` names it, in a table without `genome_name`; in a table `dump` wrote, the columns it computed (`length`, `n_contigs`, `n_bins`, the QC columns) are left out. |
| `--contigs` | — | Per-contig metadata table. Its contig-name column (`--contigs-format`) is matched against `/contigs/name`; every other column is added to `/contigs`. A `genome_name` column is **checked**, never applied: a row placing a contig under another genome than the map's is an error — that is [`reassign`](#reassign)'s job. |
| `--contigs-format` | `contig_name` | Which column of `--contigs` holds the contig names: a 1-based position or a header name, plus `,noheader` when the table has no header line — e.g. `contigName` for a MetaBAT depth table. The default also reads a `contig` column, as `dump -t contigs -H` names it, in a table without `contig_name`; in a table `dump` wrote, its `genome` column is checked like `genome_name`, and the columns `dump` computed (`length`, the QC columns) are left out. |
| `--columns` | all | Take only these columns of the tables, as `genomes.<name>` / `contigs.<name>` (comma-separated or repeated), named as in the tables. |
| `--drop` | — | Remove these metadata columns, as `genomes.<name>` / `contigs.<name>`. |
| `--replace` | off | Allow changing the values of a column the map already has. |
| `--missing` | `keep` | For a replaced column, what the rows the table does not list get. `keep`: their current value, so a short table is a patch. `na`: an empty value, so the table is authoritative. |
| `--unmatched` | `warn` | What to do with the rows of a table that name no genome or contig of the map. `warn`: ignore them with a warning. `ignore`: ignore them silently (logged at debug level). `error`: refuse the tables before anything is written. A table that matches nothing at all is refused whatever this says. |
| `--label` | — | Make these `/genomes` columns labels (comma-separated or repeated, as `<name>` or `genomes.<name>`): what you call the genomes — a sample, a note — which [`reassign`](#reassign) keeps when a genome's contigs change. A column the tables give, or one the map holds. Every other column is a result, which it empties then. See [Results and labels](#annotate-labels). |
| `--aggregate` | — | Aggregate a `/contigs` column of numbers per genome and per cluster, on read (repeatable, `COLUMN=HOW`): `gc=mean`, its mean weighted by length; `sites=sum`, its sum; `depth=mean,share`, and the share of the map's total, in percent (a depth's share is the relative abundance); `gc=none` stops. A column the tables give, or one the map holds; it keeps its aggregates when its values are replaced. See [Aggregates](#annotate-aggregates). |
| `-o, --output` | — | Write an annotated copy here. Required unless `--inplace`. |
| `--inplace` | off | Edit `METACOOL_PATH` itself. |
| `-f, --force` | off | Overwrite the output if it already exists (only once the new file validates). An input is never overwritten. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

A column gets the same name, values and type it would have had if its table
had been given to `create` (or `collect`): a column called `name`, `length`,
`n_contigs`, `n_bins`, `genome_id`, `contig` or `genome` is stored as
`user_<name>`, and a column is
numeric when every non-empty value parses as a number. So `--filter` reads an
annotated column exactly as it reads one added at creation:

```bash
# CheckM2 completeness and contamination, straight from its report
metacooler annotate gut_T0.metacool --inplace \
    --genomes quality_report.tsv --genomes-format Name \
    --columns genomes.Completeness,genomes.Contamination

# ... then use them
metacooler extract gut_T0.metacool --split -o hq \
    --filter "genomes.Completeness >= 90" --filter "genomes.Contamination < 5"

# Per-contig depth from MetaBAT's jgi_summarize_bam_contig_depths
metacooler annotate gut_T0.metacool --inplace \
    --contigs depth.txt --contigs-format contigName --columns contigs.totalAvgDepth

# CheckM2 again, on the bins a reassignment changed: patch only those rows
metacooler annotate gut_T0_v2.metacool --inplace --replace \
    --genomes quality_report_v2.tsv --genomes-format Name

# Every resolution of a zoomified collection at once
metacooler annotate gut_T0.mmetacool --inplace --genomes gtdbtk.bac120.summary.tsv \
    --genomes-format user_genome --columns genomes.classification
```

How rows and columns are matched:

- **Names, not positions.** A table may list its rows in any order and cover
  any subset of the map. A genome or contig it does not list gets an empty
  value in a new column; a table row naming nothing in the map is ignored with
  a warning (`--unmatched ignore` drops the warning, `--unmatched error`
  refuses such a row instead); a table that matches *nothing* is refused — it
  is the wrong table, or the format points at the wrong column. Rows are never
  added or removed.
- **Existing columns.** Giving a column the values it already holds is not a
  change, so re-running a command is harmless. A table that would change an
  existing column is refused unless `--replace`, with the number of rows that
  would change and an example.
- **metacooler's own columns are off limits.** `name`, `length`, `genome_id`,
  `n_contigs`, `n_bins` and the QC columns — every `qc_*` column of `/genomes`,
  `qc_intra_contig_short` and `qc_intra_contig_long` in `/contigs` — cannot be
  dropped or replaced: the assignment changes with [`reassign`](#reassign), the
  QC columns with [`qc --store`](#qc). Any other `qc_*` column of `/contigs`
  (`qc_pass`, say) is metadata like the rest.
- **Contig names.** A row names a contig as the map stores it — or, in a map
  made by [`collect`](#collect), as in its input cool (`chromosome`, with a
  `genome_name` column to say which genome), as `collect` itself accepts. Its
  `genome_name` may use the unbinned labels `create` reads as `__unbinned__`
  (`NA`, `ND`, `-1`, …).
- **ASCII in `/contigs`.** cooler reads every `/contigs` column, so a non-ASCII
  value there is refused before anything is written; `/genomes` metadata may
  hold any text.

#### Aggregates { #annotate-aggregates }

A column of `/contigs` says something of each contig: a GC content, a depth,
a count of restriction sites. `--aggregate` says how to say it of a group of
contigs — a genome, a cluster —, and metacooler then computes it whenever the
map is read, from the contigs as they are: `dump -t genomes` and
`-t clusters` end with it, `--filter "genomes.gc > 0.6"` reads it, `tree`
lists it among the columns computed on read. Never stored, it never goes
stale: a `reassign` moves it with the contigs. See
[the format](format.md#aggregates).

```bash
# GC and depth, from a contigs table; a genome's GC and depth, and its relative abundance
metacooler annotate gut.metacool --inplace --contigs contigs.tsv \
    --aggregate gc=mean --aggregate depth=mean,share
metacooler dump gut.metacool -t genomes      # ... gc  depth  depth_share
```

#### Results and labels { #annotate-labels }

A column of `/genomes` is a **result**, computed from the genome's contigs —
a completeness, a classification — unless it is a **label**, which names the
genome — the sample it comes from, a note (see
[the format](format.md#results-and-labels)). When a genome's contigs change,
[`reassign`](#reassign) empties its results, which describe its old contigs,
and keeps its labels. `--label` makes columns labels: one the run adds, or one
the map holds already, with no table at all.

```bash
# CheckM2's results, and the sample each MAG comes from
metacooler annotate gut_T0.metacool --inplace \
    --genomes mags.tsv --genomes-format Name --label sample

# A column the map holds is a label from now on
metacooler annotate gut_T0.metacool --inplace --label curator_note
```

A label stays one until it is dropped, whatever values a later run gives it.
metacooler's own columns (`name`, `length`, `n_contigs`, `n_bins`,
`fingerprint`, the QC columns) are neither, and a `/contigs` column cannot be
one: what was measured of a contig holds whatever genome it is in. The run's
history records the labels it made, and `MetaCooler.labels` reads them back.

The values the run gives describe the contigs each genome holds now. If a tool
other than metacooler moved contigs since `/genomes` was written (its
[fingerprints](format.md#fingerprints) say so), `annotate` writes `/genomes`
as a reader reads it: the other results of those genomes empty, with a
warning, and their fingerprints those of their contigs.

Where it writes:

| `METACOOL_PATH` | With `--inplace` | With `-o OUT` |
|-----------------|------------------|---------------|
| `x.metacool` | `x` itself | a copy of `x` |
| `c.mmetacool::entries/rep1` | that entry, inside `c`; the other entries are copied as they are | a standalone `.metacool` |
| `c.mmetacool` | **every entry** of `c` | a copy of the whole collection |

In place, the whole file is written through a staged copy, under its lock (see
[Edit an existing map](#edit)), and only when a value changes: a re-run that
changes nothing writes nothing.

Every table is checked against every map before anything is written, and each
annotated map is validated. The run is recorded in the map's metadata: the
command line in `commands`, and the tables and the columns added, replaced and
dropped in `annotate`, each list keeping its last 16 entries (see
[the format](format.md#history)). A run that changes nothing writes nothing. Since
[`merge`](#merge) compares only the identity of two maps, an annotated
replicate still merges with the others.

### `normalize` { #normalize }

Compute a normalization of the map and store it as a weight column of
`/bins`, or list the weight columns it holds. `normalise` is an alias.
**API:** `metacooler.normalize_ice`, `normalize_normcc` and `normalize_hiczin`
(`metacooler.ops.normalize`); for any other tool's normalization,
`metacooler.store_weights` and `metacooler.read_weights`
(`metacooler.io.weights`).

```console
metacooler normalize ice|normcc|hiczin METACOOL_PATH [OPTIONS]
metacooler normalize list METACOOL_PATH
```

A weight column holds what `cooler balance` stores: one weight per bin, `NaN`
for a masked bin, and a normalized contact is the raw count times the weights
of its two bins. The pixels are never rewritten, so several normalizations sit
side by side under different names, and cooler, cooltools and HiGlass read them
as they read a balancing weight (`cooler.Cooler(path).matrix(balance="weight")`).
Read them back with [`show`](#show), [`dump`](#dump) or [`network`](#network)
`--balance NAME`.

metacooler computes three normalizations itself: ICE, and the regressions of
MetaCC (NormCC) and HiCBin (HiCzin). Any other — a binner's network
normalization, say — is computed by the tool that defines it and
[stored](#normalize-store) in the map the same way, to be read back by the same
`--balance NAME`.

| Method | Normalized contact of contigs (bins, for `ice`) *i* and *j* | Needs | Default column |
|--------|---------------------------------------------------------------|-------|----------------|
| `ice` | Iterative correction: every bin's normalized contacts sum to 1, **genome by genome** by default. | — | `weight` |
| `normcc` | NormCC (MetaCC; Du & Sun, *Nat. Commun.* 2023): raw × max(μ) / √(μ<sub>i</sub> μ<sub>j</sub>), μ a negative binomial fit of each contig's inter-contig contacts on its sites, length and intra-contig contacts. | sites (optional) | `normcc` |
| `hiczin` | HiCzin (HiCBin; Du et al., *J. Comput. Biol.* 2022): raw / μ<sub>ij</sub>, μ a zero-inflated negative binomial fit of the contacts between contigs of one genome on their sites, lengths and coverages. | a coverage; sites (optional) | `hiczin` |

**To look at a genome's 3D structure** — its contact map, its domains, the
circularisation signal — use `ice`, per genome. **To weigh contacts between
contigs or genomes** — binning, linking a phage or a plasmid to its host — use
a contig-level method, which corrects each contig's biases (abundance, length,
site density) but keeps the contrast between the contacts inside a genome and
those between genomes: `normcc` (nothing but the map) or `hiczin` (a coverage).
Both give every bin of a contig its contig's weight, so a normalized map summed
back to contigs — `network --level contig --balance NAME` — holds exactly the
contig-level values the method defines.

#### `normalize ice`

Iterative correction: every bin's normalized contacts sum to 1, **genome by
genome** by default. Balancing the whole metagenome at once (`--scope global`)
treats abundance as a bias: it equalises genomes of very different abundance
and inflates the stray contacts of the rare ones. Balanced per genome, each
MAG's block of the matrix is what looking at a genome's 3D structure wants —
its contact map, its domains, the circularisation signal.

| Option | Default | Description |
|--------|---------|-------------|
| `--scope` | `genome` | `genome`: each genome's block of the matrix balanced on its own, the contacts between genomes left out of the fit (they are still weighted when the map is read); an `__unbinned__` contig is a genome of its own. `contig`: cooler's `--cis-only`. `global`: cooler's default, the whole matrix at once. |
| `--ignore-diags` | `2` | Diagonals of each contig left out (cooler's default). |
| `--mad-max` | `5` | Mask bins whose marginal is this many median absolute deviations below the median — of their **genome**; cooler takes it per contig, where a one-bin contig is never filtered. `0` disables. |
| `--min-nnz` | `10` | Mask bins with fewer non-zero pixels. |
| `--min-count` | `0` | Mask bins with a smaller total count. |
| `--tol` | `1e-5` | Variance of the marginals at which balancing has converged. |
| `--max-iters` | `200` | Iteration limit; a genome left unconverged is reported. |
| `--name` | `weight` | The `/bins` column to store the weights as: cooler's own name by default, which `cooler show`, cooltools and HiGlass read without being told. `KR`, `VC` and `VC_SQRT` are refused: cooler reads columns of those names as *divisive*. |
| `-f, --force` | off | Replace an existing column of that name; without it the command refuses before computing anything. |
| `--chunksize` | `50000000` | Pixels read per chunk. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

Where the groupings coincide, the result is cooler's own, to the bit: with every
contig a genome of its own it is `cooler balance --cis-only`, and with a single
genome (and `--mad-max 0`) it is `cooler balance`. That is cooler 0.12's
`--ignore-diags`, which stops at a contig boundary; before 0.12, cooler also
dropped the pixel between the last bin of a contig and the first of the next.

#### `normalize normcc` and `normalize hiczin`

| Option | Default | Description |
|--------|---------|-------------|
| `--coverage COLUMN` | *required* (`hiczin`) | `/contigs` column of shotgun coverages. A zero coverage is raised to the smallest positive one, as HiCzin does. |
| `--sites COLUMN` | — | `/contigs` column holding each contig's restriction-site count, used as is. |
| `--enzyme` | — | Or count the sites of these enzymes in `--fasta`: names such as `DpnII`, `HinfI`, `Arima`, or IUPAC sites such as `GATC`; comma-separated or repeated. Without sites, the site term is left out, as MetaCC and HiCBin do without an enzyme. |
| `--fasta` | — | The assembly (plain or `.gz`). Every contig of the map must be in it, with its length. |
| `--min-length` | `1000` | Shorter contigs are left out (masked). Accepts `bp/kb/Mb` suffixes. |
| `--min-signal` | `2` | Contigs whose largest contact with another contig is smaller are left out. |
| `--spurious` | `0.05` | Quantile of the normalized contig-pair contacts stored as the **spurious-contact cutoff**; [`network --drop-spurious`](#network) drops the pairs below it (NormCC) or at most at it (HiCzin). |
| `--max-pairs` | `1000000` | `hiczin` only: fit on a uniform sample of at most this many pairs (`0`: all of them). |
| `--seed` | `0` | `hiczin` only: seed of that sample. |
| `--name`, `-f, --force`, `--chunksize`, `-v` / `-q` | | As for `ice` (the default column is the method's name). |

The sites of all the enzymes are counted as one regular expression, so a
position two of them cut counts once; MetaCC and HiCBin count with Biopython,
enzyme by enzyme, and count it once per enzyme. The two agree wherever no two
of the enzymes' sites overlap.

HiCzin learns which contig pairs are genuine from a taxonomic labelling; a
metacool file has a better one, its genome assignment, so the regression is
fitted on the pairs of contigs of one genome, zero contacts included
(`__unbinned__` contigs excluded). A `reassign` that moves a contig therefore
drops a HiCzin weight, and an `annotate` that changes its coverage column too.
With no zero contact among those pairs the zero inflation is not identified,
and with contacts no more variable than a Poisson's neither is the dispersion:
the fit then settles on the simpler model (a negative binomial, a Poisson,
whose mean is what the weights use) and says so, where glmmTMB, which HiCzin
calls, can fail to converge.

#### `normalize list`

`normalize list METACOOL_PATH` prints every weight column — one
`cooler balance` wrote, or another tool stored, included — with its method,
its main parameters, how many bins it masks and what it depends on.

#### Storing another tool's normalization { #normalize-store }

Any normalization that factorises — the normalized contact of bins *i* and *j*
is raw × w<sub>i</sub> × w<sub>j</sub> — is stored from Python with
`metacooler.store_weights`. MetaTOR's `empirical_hit`, for instance, divides
the contacts of two contigs by the geometric mean of their Hi-C hits, so it is
`1 / sqrt(hits)` for every bin of a contig:

```python
import metacooler

metacooler.store_weights(
    "gut_T0.metacool",  # or reps.mmetacool::entries/rep1
    "empirical_hit",  # the /bins column
    weights,  # one per bin, NaN for a masked bin
    method="metator",
    depends_on=["pixels"],
    parameters={"mode": "empirical_hit"},
)
```

`method` names the normalization and `parameters` are stored as attributes of
the column, both shown by `normalize list`. `depends_on` says what the weights
were computed from — `pixels`, `genome_id` (the contig-to-genome assignment, for
a weight computed per genome) and `contigs/<column>` for each `/contigs` column
read (a coverage, a site count) — so that the edits that change it drop the
weight; anything else is refused, as is a column the map does not hold.
`metacooler.read_weights(uri, name)` reads a column back as multiplicative
weights, inverting one cooler reads as divisive.

A contig-level normalization gives every bin of a contig its contig's weight,
so a map normalized by it and summed back to contigs —
`network --level contig --balance NAME` — holds exactly the contig-level values
the normalization defines: with the weights above, MetaTOR's contig network. A
tool that calls some contig pairs spurious stores its cutoff as two
parameters, `spurious_cutoff` and `spurious_rule` (`<` or `<=`), for
`network --drop-spurious` to apply.

!!! note "Weights are derived data"
    A weight describes the pixels it was computed from, and possibly the genome
    assignment and named `/contigs` columns; its attributes record which (see
    [Normalization weights](format.md#weights)). An edit that changes one drops
    the weight rather than leave a stale normalization: [`reassign`](#reassign)
    drops those that depend on `genome_id` — `ice --scope genome`, `hiczin` —
    when a contig moves, and [`annotate`](#annotate) those that depend on a
    column it changed (a coverage, a site count). `binnify`, `merge`,
    `collect`, `extract`, `flatten` and the coarser levels of `zoomify` keep
    no weight; the base level of `zoomify`, `cp` and
    `stack` copy them unchanged.

```bash
# Per-genome balancing, for viewing (stored as /bins/weight)
metacooler normalize ice gut_T0.metacool
metacooler show gut_T0.metacool --genomes MAG_01 --level bin \
    --balance weight --transform none -o MAG_01.png

# cooler's whole-matrix balancing, beside it
metacooler normalize ice gut_T0.metacool --scope global --name weight_global

# NormCC with counted sites, then the genome network without spurious contacts
metacooler normalize normcc gut_T0.metacool --enzyme DpnII,HinfI --fasta assembly.fa
metacooler network gut_T0.metacool --level genome --balance normcc --drop-spurious

# HiCzin on a coverage column of /contigs
metacooler normalize hiczin gut_T0.metacool --coverage Shotgun_coverage

# The contig network normalized by weights another tool stored
metacooler network gut_T0.metacool --level contig \
    --balance empirical_hit -o contigs.tsv

# What the map now holds
metacooler normalize list gut_T0.metacool
```

### `metadata` { #metadata }

Read and edit the free-form `metadata` attribute. Subcommands:

```bash
metacooler metadata list   gut_T0.metacool                       # list user keys
metacooler metadata get    gut_T0.metacool -k sample             # one value
metacooler metadata add    gut_T0.metacool -k enzyme --value DpnII
metacooler metadata remove gut_T0.metacool -k enzyme
metacooler metadata load   sample_meta.yaml gut_T0.metacool      # INPUT_FILE first
```

| Option | Subcommands | Description |
|--------|-------------|-------------|
| `-k, --key KEY` | `get`, `add`, `remove` | The key to read, set or remove; *required*. |
| `--value VALUE` | `add` | The value to store under it; *required*. |

!!! note "`metadata load` argument order"
    `load` takes the metadata file **first**, then the target:
    `metacooler metadata load <metadata.yaml> <file.metacool>`.

!!! warning "Collection roots are rejected"
    **All five** subcommands require a single map: pass an entry URI
    (`reps.mmetacool::entries/rep1`), not the collection path. `add`, `get`,
    `remove`, and `load` used to open the `.mmetacool` root and write there —
    exiting 0 while the value stayed invisible from every entry.

Four keys belong to metacooler, which writes them itself: `commands` (the
provenance record of every command that wrote the map), `qc` (the
contact-quality block), and `reassign` and `annotate` (those commands'
histories). `metadata list` and `metadata get` show them, but no `metadata`
subcommand and no `--metadata` file can set or remove them. The three lists
keep their last 16 entries each, so that a map updated again and again keeps
a history of constant size (see [the format](format.md#history)).

---

## Store results in a map { #results }

Seven commands store what other tools found of a map's contigs and genomes,
and the sequences of its contigs, in the map itself, each in an optional group of its own, which every later edit
keeps as long as it holds (see [the format](format.md)); `dump` prints them,
and [`summary`](#summary) says which a map holds. Each edits the map in place,
through a staged copy, under its lock (see [Edit an existing map](#edit)).

| Command | What it stores | From |
|---------|----------------|------|
| [`clusters`](#clusters) | The `/clusters` group: clustering rounds — a binner's bins, the steps of a curation — next to the binning's. | A contig-to-bin table, or a members table. |
| [`links`](#links) | The `/links` group: sets of links between genomes, contigs and clusters — the hosts of mobile elements, say. | A table of links. |
| [`dendrogram`](#dendrogram) | The `/dendrograms` group: hierarchical clusterings of the genomes and of each genome's contigs. | The contacts. |
| [`scaffolds`](#scaffolds) | The `/scaffolds` group: the scaffolds of the genomes, as pieces of their contigs. | An AGP file. |
| [`markers`](#markers) | The `/markers` group: the marker genes found on the contigs, from which metacooler computes the quality of any group of them. | Tables of marker sets and hits. |
| [`taxonomy`](#taxonomy) | The `/taxonomy` group: the lineage of each genome a tool classified. | GTDB-Tk, geNomad or any table. |
| [`sequences`](#sequences) | The `/sequences` group: the bases of the contigs, or their md5s alone. | The assembly. |

### `clusters` { #clusters }

Add a clustering round to a map, from a table, list its rounds, or drop
them (`/clusters`, see [the format](format.md#clusters)): the bins of another
binner to compare with the map's genomes (`dump -t clusters` names the genome
each cluster is), a curation made elsewhere, a round to make the genomes with
[`reassign --round`](#reassign-round). **API:** `metacooler.write_clusters`
(`replace=False`), `metacooler.drop_clusters`,
`metacooler.io.clusters.read_round` for the tables, and
`metacooler.io.clusters.describe_rounds` for the list.

```console
metacooler clusters add METACOOL_PATH --round NAME --contigs TABLE [OPTIONS]
metacooler clusters add METACOOL_PATH --round NAME --members TABLE [OPTIONS]
metacooler clusters list METACOOL_PATH [--json]
metacooler clusters drop METACOOL_PATH ROUND... | --all
```

| Option | Default | Description |
|--------|---------|-------------|
| `--round` | *required* | The round's name. A round of the map is refused, unless `--replace`. |
| `--contigs` | — | Contig-to-cluster table: each contig in one cluster, read as `reassign --contigs` reads one, with the same `--contigs-format` and its aliases (`vamb`, `semibin`, `dastool`, …); a contig given no cluster (`NA`, `-1`, …) is in none. Give it or `--members`. |
| `--contigs-format` | `contigs` | Its two columns, as [`reassign`](#reassign) reads them. |
| `--members` | — | Members table: one row per membership, a contig in as many clusters as it is listed with. `dump -t members` writes one, of every round: of several, the rows of the round named `--round` are read. |
| `--members-format` | `cluster,contig` | Its cluster and contig columns: each a 1-based position or a header name, plus `,noheader`. |
| `--clusters` | — | The clusters' own columns — completeness, contamination, …, and `parent_round` and `parent` for the cluster each was split from, in a round of the map — one row per cluster. A cluster it names without a member is kept, empty. What metacooler computes of a cluster (`n_contigs`, `length`, `genome`, and the statistics of a `dump -t clusters`) is not read; of a dump of several rounds, the rows of the round named `--round` are. |
| `--clusters-format` | `cluster` | Its column of the clusters' names. |
| `--tool` | — | The tool that made the clusters, stored with the round. |
| `--replace` | off | Replace the map's round of that name. |
| `--json` (`list`) | off | Print the rounds as JSON: for each, what the table shows, unrounded, and `stored`, the round as the map holds it, its `parameters` included. |
| `--all` (`drop`) | off | Drop every round, curation rounds included. |

The round goes after the map's rounds, as a [curation
round](format.md#curation-rounds), which a binner's next run of
`write_clusters` keeps. `clusters list` prints the map's rounds in the order
they were made, a row each: the tool that made it and its version, its date
if it stores one, its clusters, the contigs in one of them at least and their
length, whether it is a curation round, and whether its clusters are the
map's genomes (`MetaCooler.genome_round`). `clusters drop` removes the rounds
it names: the link sets found from one go with it, and a cluster split from
one of its clusters loses its parent.

```bash
# The bins of vamb, next to metaTOR's, then each compared with the genomes
metacooler clusters add gut.metacool --round vamb --contigs vamb_clusters.tsv --contigs-format vamb --tool vamb
metacooler clusters list gut.metacool
metacooler dump gut.metacool -t clusters

# The round final of another map, with its clusters' columns, from its dumps
metacooler dump other.metacool -t members -H -o members.tsv
metacooler dump other.metacool -t clusters -H -o clusters.tsv
metacooler clusters add gut.metacool --round final --replace --members members.tsv --clusters clusters.tsv
```

### `links` { #links }

Add a set of links between a map's units, from a table, list the sets, or
drop them (`/links`, see [the format](format.md#links)): each link joins a
source and a target, genomes, contigs or the clusters of a round, with the
columns of the table. **API:** `metacooler.write_links`,
`metacooler.drop_links`, `metacooler.io.links.read_links_table` for the table,
and `MetaCooler.link_sets` for the list.

```console
metacooler links add METACOOL_PATH NAME --table TABLE --ends SOURCE,TARGET [OPTIONS]
metacooler links list METACOOL_PATH [--json]
metacooler links drop METACOOL_PATH NAME... | --all
```

| Option | Default | Description |
|--------|---------|-------------|
| `--table` | *required* | One row per link: its source and its target, named as the map names them, and any other column, stored as given (numbers as numbers). A `dump -t links` table names each link's set: of several, the links of `NAME` are read. |
| `--columns` | `source,target` | The source and target columns: each a 1-based position or a header name, plus `,noheader`. |
| `--ends` | *required* | What the sources and the targets are, each `genomes`, `contigs` or `clusters/ROUND`: e.g. `clusters/mge,genomes`. |
| `--undirected` | off | The links go both ways: the two ends are the same, and each link is stored once. |
| `--depends-on` | — | What the links were found from, repeatable: `pixels`, `genome_id`, `contigs/COLUMN`, `bins/WEIGHT`, `clusters/ROUND`; what the ends are made of is added. An edit that changes one drops the set, or the links that no longer hold ([reassign](format.md#links-reassign)). |
| `--tool` | — | The tool that found the links, which the warnings name. |
| `--replace` | off | Replace the map's set of that name. |
| `--json` (`list`) | off | Print the sets as JSON, with their parameters and, by name, the units each left unresolved. |
| `--all` (`drop`) | off | Drop every set. |

`links list` prints the map's sets by name, a row each: its ends, `→` one way
or `↔` both, its links and its own columns, the tool that found them and what
from (`depends_on`), and, once an edit dropped some of its links, how many
units it says nothing of any more (`unresolved`).

```bash
# metaTOR's table of hosts, found from the contacts
metacooler links add gut.metacool hosts --table mge_hosts.txt --columns mge,mag \
    --ends clusters/mge,genomes --depends-on pixels --tool "metator host"
metacooler links list gut.metacool
```

### `dendrogram` { #dendrogram }

Cluster the map's genomes, and the contigs of each genome, hierarchically,
from the contacts between them, and store the dendrograms in the map's
[`/dendrograms` group](format.md#dendrograms), replacing those it holds.
**API:** `metacooler.compute_dendrograms` (`metacooler.ops.dendrogram`); a
tool's own dendrograms are stored with `metacooler.write_dendrograms` and
removed with `metacooler.drop_dendrograms` (`metacooler.io.dendrograms`); they
are read back with `MetaCooler.dendrograms` and `MetaCooler.dendrogram(genome)`,
each a `metacooler.Dendrogram` (its leaves, its scipy linkage matrix, and
`to_newick()`).

```console
metacooler dendrogram METACOOL_PATH [OPTIONS]
```

Two levels, both by default: **one dendrogram of the genomes**, from the
contacts between them, and **one of the contigs of each genome** of two
contigs or more, from the contacts between its contigs. `__unbinned__` is no
genome: neither it nor its contigs are in a dendrogram (their contacts count
in the hits of what they touch). The distance between two units is
`-log10(C / sqrt(H1 * H2))`: their contacts, divided by the geometric mean of
their *hits* — the read ends their contacts put on each, anywhere in the map —
which is metaTOR's `empirical_hit` normalization of the contacts, applied to
whole units; two units without a contact are a decade past the weakest
contact. The linkage is `average` (UPGMA) by default, and the branches of a
dendrogram of 1,000 leaves or fewer are flipped so that neighbouring leaves
are as close as the tree allows (scipy's `optimal_leaf_ordering`): a viewer
that lays a genome's contigs out in the order of their dendrogram's leaves
draws its contact map with the contigs in contact side by side. Each
dendrogram's leaves are stored in that order.

```bash
metacooler dendrogram gut_T0.metacool                          # both levels
metacooler dendrogram gut_T0.metacool --level genome --newick genomes.nwk
metacooler dendrogram gut_T0.metacool --balance normcc --method complete

# The high-quality MAGs, and their contigs of 2 kb or more
metacooler dendrogram gut_T0.metacool \
    --filter "genomes.Completeness > 90" --filter "contigs.length >= 2kb"
```

**A selection** (`--genomes`, `--contigs`, `--filter`) clusters the selected
contigs alone: the dendrogram of the genomes with a selected contig, each
standing for its selected contigs, and that of the selected contigs of each
genome. The contigs left out are in no dendrogram, as `__unbinned__`'s are,
and their contacts count in the hits of what they touch: the hits are the
whole map's, so two genomes selected whole and in contact are as far apart,
and a genome selected whole has the same dendrogram of its contigs, as
without a selection. `--max-leaves` counts
the selected units, so a length filter brings a genome of too many short
contigs back under the bound. The selection is stored with the dendrograms
(`@parameters`), and the dendrogram of the genomes then depends on the
`/contigs` columns a filter reads (`@depends_on`): an `annotate` that replaces
one drops the dendrograms.

| Option | Default | Description |
|--------|---------|-------------|
| `--level` | both | What to cluster: `genome`, the genomes; `contig`, the contigs of each genome. Repeat for both. |
| `--genomes` | — | Cluster only these genomes and their contigs (comma-separated or repeated). |
| `--contigs` | — | Cluster only these contigs, on top of those of `--genomes`; a genome stands for its selected contigs. |
| `--filter` | — | Narrow the selection by property, e.g. `--filter "contigs.length >= 2kb"`. Repeatable; narrows `--genomes`/`--contigs`, or selects from the whole map on its own. See [Filtering with `--filter`](#filter). |
| `--method` | `average` | The linkage: the height of a merge is the mean (`average`), largest (`complete`) or smallest (`single`) distance between its two sides, or WPGMA's (`weighted`). |
| `--balance NAME` | — | Sum the contacts balanced with this weight column of `/bins` ([`normalize`](#normalize)) rather than the raw counts. The dendrograms then depend on the weight: a later `normalize --force` of it drops them. |
| `--optimal-ordering/--no-optimal-ordering` | on | Order the leaves optimally, for dendrograms of 1,000 leaves or fewer (the cost grows as the cube of the leaves: 1.4 s at 1,000). |
| `--max-leaves N` | `5000` | Leave out, with a warning, the dendrogram of more genomes, or of a genome of more contigs: its distances take `4 × N × (N − 1)` bytes. |
| `--newick FILE` | — | Also write the dendrograms as Newick, one per line: the genomes' first (its root named `genomes`), then each genome's (its root named after the genome), branch lengths as differences of heights. |
| `--chunksize N` | `50000000` | Pixels read per chunk. |
| `-f, --force` | off | Overwrite the `--newick` file. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / warnings and errors only. |

The dendrograms are derived data: they record what they were computed from
(`depends_on`: the pixels, the assignment, the weight they were balanced
with, the `/contigs` columns of a filter), and an edit that changes it drops them, with a warning. A `reassign`
keeps those of the genomes that keep their contigs, renumbered — that of the
genomes when each of its genomes does, and no genome is made that it would
not place (one of genomes chosen with `--genomes` stays) —, and drops the
others, naming them;
`binnify` and `zoomify` keep them unless they were balanced (no weight is
carried); `merge` and `binnify --level genome` drop them. See
[the format](format.md#dendrograms).

### `scaffolds` { #scaffolds }

Store, remove or export the scaffolds of the map's genomes, kept in its
[`/scaffolds` group](format.md#scaffolds): each scaffold orders and orients
pieces of the contigs of one genome, with the gaps between them, as an AGP
file lays them out. **API:** `metacooler.write_scaffolds`,
`metacooler.drop_scaffolds`, `metacooler.export_scaffolds` and
`metacooler.read_agp` (`metacooler.io.scaffolds`); the scaffolds are read back
with `MetaCooler.scaffolds`, a `metacooler.Scaffolds`, and printed by
[`dump -t scaffolds` and `-t pieces`](#dump). Their sequences are written by
[`sequences export`](#sequences-export): `--scaffolds` names scaffolds, or
ranges of them, and `--layout scaffolds` writes the scaffolds of genomes, then
what no scaffold holds of their contigs.

```console
metacooler scaffolds add    METACOOL_PATH --agp FILE [OPTIONS]
metacooler scaffolds drop   METACOOL_PATH [OPTIONS]
metacooler scaffolds export METACOOL_PATH [-o FILE] [OPTIONS]
```

A scaffolder stores the scaffolds it finds from Python, with
`metacooler.write_scaffolds(MAP, PIECES, circular=..., genomes=...)`, as
metaTOR's `scaffold` stores those it finds from the contacts within each MAG.
`scaffolds add` stores those of an AGP file (2.1, 2.0 or 1.1): each object a
scaffold, each sequence component a piece of a contig of the map — of one
genome per scaffold, and a contig may be cut into pieces of several —, each
gap line the gap before the next piece. Either replaces the map's scaffolds,
if any. `scaffolds drop` removes them, even those that no longer match the
map (whose genomes or contigs an earlier metacooler moved), which keep it from
validating. `scaffolds export` writes them as AGP 2.1 — a gap of type
`scaffold`, linked, its evidence `proximity_ligation` for scaffolds found from
the contacts —, to `-o` or the standard output.

```bash
metacooler scaffolds add gut_T0.metacool --agp mag_12.agp \
    --circular mag_12_s1 --depends-on pixels --tool yahs
metacooler scaffolds export gut_T0.metacool -o gut_T0.agp
metacooler sequences export gut_T0.metacool --genomes MAG_12 --layout scaffolds \
    -o mag_12.scaffolds.fa
metacooler scaffolds drop gut_T0.metacool
```

| Option | Subcommands | Description |
|--------|-------------|-------------|
| `--agp FILE` | `add` | The AGP file of the scaffolds; *required*. |
| `--circular NAME` | `add` | The scaffolds that close on themselves (comma-separated or repeated), which AGP does not say. |
| `--depends-on ENTRY` | `add` | What else than the contigs of their genomes the scaffolds were found from (comma-separated or repeated), so that an edit that changes it drops them: `pixels` (the contacts), `bins.<name>` (a weight the contacts were balanced with) or `contigs.<name>` (a column of the map). |
| `--tool TEXT` | `add` | The tool that found the scaffolds, which the warning of an edit that drops them names. |
| `-o, --output FILE` | `export` | The AGP 2.1 file to write. Default: the standard output. |
| `--genomes NAME` | `export` | Write the scaffolds of these genomes alone (comma-separated or repeated). Default: every scaffold. |
| `-f, --force` | `export` | Overwrite the AGP file. |
| `-v, --verbose` / `-q, --quiet` | all | Debug logging / warnings and errors only. |

The scaffolds are derived data, of each genome alone: they record what they
were found from (`depends_on`: the assignment, always, and `--depends-on`),
and an edit that changes it drops them, with a warning naming `--tool`.
[`reassign`](#reassign) keeps the scaffolds of each genome that keeps its
contigs — renamed, renumbered — and drops those of a genome that loses or
gains one; `annotate`, `normalize` and `merge` drop them all when they change
a column, a weight or the contacts they were found from; `binnify` by contig
and `zoomify` keep them, unless they were balanced (no weight is carried);
`binnify --level genome` drops them. See [the format](format.md#scaffolds).

### `markers` { #markers }

Store, list or remove the marker genes found on the map's contigs, kept in
its [`/markers` group](format.md#markers): the markers of each marker set, the
markers found on each contig, and how the genes of each contig were called.
metacooler computes from them the quality of every genome, every cluster and
any group of contigs, each time it is read: their
[statistics](format.md#statistics). **API:** `metacooler.write_markers` and
`metacooler.drop_markers` (`metacooler.io.markers`); the markers are read
back with `MetaCooler.markers`, a `metacooler.Markers`, printed by
[`dump -t markers`](#dump), and their sets listed by
`metacooler.io.markers.describe_marker_sets`; the statistics are `MetaCooler.genome_stats()`,
`cluster_stats()` and `group_stats()`, and [`dump -t genomes` and
`-t clusters`](#dump) print them.

```console
metacooler markers add  METACOOL_PATH --sets FILE --hits FILE [--genes FILE] [OPTIONS]
metacooler markers list METACOOL_PATH [--json]
metacooler markers drop METACOOL_PATH [OPTIONS]
```

A tool stores the markers it finds from Python, with
`metacooler.write_markers(MAP, SETS, HITS, genes=...)`, as metaTOR's `markers`
stores those it finds as miComplete does. `markers add` stores those that
three tab-separated tables list, each with a header line naming its columns:

- `--sets`: every marker of each set — `set`, `marker` and, optional,
  `weight` (1 without) — the sets in the order a tie keeps them;
- `--hits`: the markers found on the contigs — `contig`, `set`, `marker` and,
  optional, `count`, the copies found (1 without; 0 for a marker seen whose
  every hit was dropped);
- `--genes`, optional: how the genes of the contigs were called — `contig`
  and, optional, `n_genes` and `called_in`, a number shared by the contigs
  whose genes were called together, as one genome.

Either replaces the map's markers, if any. `markers list` prints the sets,
in the order a tie keeps them, a row each: how it makes a quality
(`micomplete`), its markers, the contigs they were found on and the genomes
whose quality it gives — the set kept for each, of those with a marker
present —, and the tool that found them. `markers drop` removes them, even
those that no longer match the map (whose contigs an earlier metacooler
renamed or moved).

```bash
metacooler markers add gut_T0.metacool --sets sets.tsv --hits hits.tsv \
    --genes genes.tsv --tool hmmsearch
metacooler markers list gut_T0.metacool
metacooler dump gut_T0.metacool -t genomes -H
metacooler markers drop gut_T0.metacool
```

| Option | Subcommands | Description |
|--------|-------------|-------------|
| `--sets FILE` | `add` | The markers of each set; *required*. |
| `--hits FILE` | `add` | The markers found on the contigs; *required*. |
| `--genes FILE` | `add` | How the genes of the contigs were called. Unknown (`-1`) without. |
| `--tool TEXT` | `add` | The tool that found the markers, which the warning of an edit that drops them names. |
| `--json` | `list` | Print the sets as JSON, with all of how the markers were found (their `parameters`). |
| `-v, --verbose` / `-q, --quiet` | all | Debug logging / warnings and errors only. |

The markers are of the contigs, whatever genome they are in: every writer that
keeps the contigs keeps them — [`reassign`](#reassign) as they are, or
renumbered when it re-groups the contigs, `binnify` by contig, `zoomify` and
`merge` — and `binnify --level genome`, which makes other contigs, drops them,
with a warning. See [the format](format.md#markers).

### `taxonomy` { #taxonomy }

Store, list or remove the lineages of the map's genomes, kept in its
[`/taxonomy` group](format.md#taxonomy): for each genome a tool classified,
the taxon at each rank — `domain`, `realm`, `kingdom`, `phylum`, `class`,
`order`, `family`, `genus`, `species` — and the tool, its version and its
database. A genome has one lineage at most, a MAG or a mobile element alike.
**API:** `metacooler.write_taxonomy`, `metacooler.drop_taxonomy` and
`metacooler.read_lineages` (`metacooler.io.taxonomy`); the lineages are read
back with `MetaCooler.taxonomy`, printed by [`dump -t taxonomy`](#dump), and
the tools that found them listed by `metacooler.io.taxonomy.describe_sources`.

```console
metacooler taxonomy add  METACOOL_PATH TABLE... -f FORMAT [OPTIONS]
metacooler taxonomy list METACOOL_PATH [--json]
metacooler taxonomy drop METACOOL_PATH [OPTIONS]
```

`taxonomy add` reads the lineages of one or more tables of a tool's, of one
format:

- `gtdbtk`: GTDB-Tk's summaries, `gtdbtk.bac120.summary.tsv` and
  `gtdbtk.ar53.summary.tsv`: `user_genome` names the genome, and
  `classification` gives its lineage (`d__Bacteria;p__Bacillota;...;s__`).
  `Unclassified Bacteria`, a genome GTDB-Tk could not place, gives its domain
  alone.
- `genomad`: geNomad's virus summaries, `<prefix>_virus_summary.tsv`, which
  classify contigs (`seq_name`, `taxonomy`): each genome of the map takes the
  deepest lineage all its contigs agree on, which it has not when one of them
  is no virus for geNomad. A provirus, part of a contig, is skipped.
- `table`: any tool's table, with a header line and two columns: the genome,
  and its lineage, its ranks separated by `;`, each with its prefix — `d__`,
  `r__` (realm), `k__` (kingdom), `p__`, `c__`, `o__`, `f__`, `g__`, `s__`.
  `--tool` names the tool.

Each genome the tables classify takes its lineage, in place of the one it had;
the others keep theirs. A genome of the tables the map has not is skipped,
with a warning, as is `__unbinned__`; a genome the tool did not classify keeps
the lineage it had. `taxonomy list` prints the tools that found the lineages,
a row for each tool, version and database, with the genomes it classified.
`taxonomy drop` removes every lineage.

```bash
metacooler taxonomy add gut_T0.metacool gtdbtk.bac120.summary.tsv \
    gtdbtk.ar53.summary.tsv -f gtdbtk --tool-version 2.4.0 --database R220
metacooler taxonomy add gut_T0.metacool genomad/assembly_summary/assembly_virus_summary.tsv \
    -f genomad --tool-version 1.8.0
metacooler taxonomy list gut_T0.metacool
metacooler dump gut_T0.metacool -t taxonomy -H
metacooler taxonomy drop gut_T0.metacool
```

| Option | Subcommands | Description |
|--------|-------------|-------------|
| `-f, --format` | `add` | `gtdbtk`, `genomad` or `table`: what the tables are; *required*. |
| `--tool TEXT` | `add` | The tool that classified the genomes: `GTDB-Tk` for `gtdbtk` and `geNomad` for `genomad` without it; *required* with `table`. |
| `--tool-version TEXT` | `add` | Its version. |
| `--database TEXT` | `add` | Its database and release, such as `R220`. |
| `--json` | `list` | Print the tools as JSON. |
| `-v, --verbose` / `-q, --quiet` | all | Debug logging / warnings and errors only. |

A lineage describes the contigs its genome held when the tool classified it:
a writer that changes the genomes carries it to the genome that holds them —
the same genome, or the one it became when [`reassign`](#reassign) renamed or
renumbered it — and drops it, with a warning, when no genome holds them any
more. A genome whose contigs another tool changed shows none, and
[`check`](#check) reports it. See [the format](format.md#taxonomy).

### `sequences` { #sequences }

Store, check, export or remove the sequences of the map's contigs, kept in its
[`/sequences` group](format.md#sequences): the bases of each contig as the
assembly has them — upper and lower case, N and every other symbol — packed
four to a byte, or the md5 of each alone. A map that stores them needs no
assembly beside it: [`sequences export`](#sequences-export) writes its
contigs, ranges of them, the loci of a BED file, its scaffolds and its genomes
from them, and MetaTOR reads them. `create` stores them from its `--fasta`
(see [`create pairs`](#create-pairs)). **API:** `metacooler.write_sequences`,
`metacooler.drop_sequences` and `metacooler.check_assembly`
(`metacooler.io.sequences`), and `metacooler.export_sequences`
(`metacooler.io.export`); they are read back with `MetaCooler.sequences`, a
`metacooler.Sequences`, whose `fetch` takes ranges too (`"c1:100-200"`).

```console
metacooler sequences add    METACOOL_PATH --fasta ASSEMBLY [--md5-only] [OPTIONS]
metacooler sequences check  METACOOL_PATH [--fasta ASSEMBLY] [OPTIONS]
metacooler sequences export METACOOL_PATH [-o OUT] [WHAT TO WRITE] [OPTIONS]
metacooler sequences drop   METACOOL_PATH [OPTIONS]
```

`sequences add` stores the sequences of the map's contigs from the assembly
the map was made from, in place of those it holds, if any: every contig of
the map must be in it, once, with as many bases as its length in the map (its
other records are not stored). `sequences check` reads the bases the map
stores and checks the md5 of each, or, with `--fasta`, checks that an assembly
holds the bases whose md5s the map records; it exits non-zero, naming the
contigs, when one is not. `sequences export` writes sequences of the map —
contigs, ranges, loci, scaffolds, genomes or clusters — as FASTA or as UCSC
`.2bit`: see [Exporting sequences](#sequences-export). `sequences drop`
removes them, even those that no longer match the map. `add` and `drop` write
the map anew beside it, under its lock, the sequences left out: no byte of
those they replace or remove is left in the map.

```bash
metacooler sequences add gut_T0.metacool --fasta assembly.fa.gz
metacooler sequences check gut_T0.metacool --fasta other_assembly.fa
metacooler sequences export gut_T0.metacool -o assembly.2bit
metacooler sequences drop gut_T0.metacool
```

| Option | Subcommands | Description |
|--------|-------------|-------------|
| `--fasta FILE` | `add`, `check`, `export` | The assembly the map was made from: FASTA, plain or gzip-compressed, or a pipe (`<(zcat assembly.fa.gz)`); *required* with `add`. `export` reads the bases from it instead of the map: every contig written must be in it, once, with the map's length, and with the bases whose md5s the map records, if it records them. |
| `--md5-only` | `add` | Store the md5 of each contig's bases alone, not the bases: a few bytes per contig, which name the assembly without holding it. |
| `--temp-dir DIR` | `add`, `check`, `export` | Where a gzip-compressed or piped assembly is copied, plain, before it is read (default: the system temporary directory, `TMPDIR`); created if missing. It needs room for the whole assembly, decompressed; the copy has no name, so that no run leaves it behind, even killed. |
| `-o, --output PATH` | `export` | The file to write, created with its directory if missing. With `--split`, the directory to write one `<name>.fa` (`<name>.2bit`) into per genome or cluster, created if missing; its other files are left alone. Default: the standard output, as FASTA. |
| `--contigs NAME` | `export` | Contigs to write, each a name, or a range of one, `name:start-end` (comma-separated or repeated; a comma in a name: `'a\,b'`). |
| `--scaffolds NAME` | `export` | Scaffolds to write, each a name, or a range of one, `name:start-end` (comma-separated or repeated). |
| `--regions BED` | `export` | A BED file of the regions of contigs or scaffolds to write, plain or gzip-compressed: its first three fields, and its sixth, the strand, if any. |
| `--genomes NAME` | `export` | Genomes whose contigs to write (comma-separated or repeated); with `--layout`, `--split` or `--unbinned`, the genomes to write (default: every genome but `__unbinned__`). |
| `--filter EXPR` | `export` | Narrow the selection (see [Filtering with `--filter`](#filter)): `genomes.<column>` selects genomes, `contigs.<column>` contigs; with `--round`, `clusters.<column>` selects clusters, over the round's table as `dump -t clusters` prints it (its tool's columns, `length`, `n_contigs`, `genome`, …). |
| `--round NAME` | `export` | Write the clusters of this clustering round of [`/clusters`](format.md#clusters) (metaTOR's `overlapping`, `recursive_<k>`, `final`, `mge`, …) instead of the genomes. |
| `--clusters NAME` | `export` | The clusters of `--round` to write (comma-separated or repeated). Default: every one. |
| `--unbinned` | `export` | Also write the contigs in no genome (in no cluster of `--round`) as `__unbinned__`, last, as they are, in map order, whatever `--layout`. Only `contigs.` filters narrow them. |
| `--layout` | `export` | How to write each genome or cluster: `contigs` (default), `stitched` or `scaffolds` — see [Genomes and clusters](#sequences-export-genomes). |
| `--spacer N` | `export` | The number of N between two contigs of a stitched record; only with `--layout stitched`. Default: 100. |
| `--split` | `export` | Write each genome or cluster to its own file, `<name>.fa` (`<name>.2bit`), in the directory `-o`; `__unbinned__` too. |
| `--prefix` | `export` | Name each record after its genome or cluster too, `<genome>\|<name>`: a stitched record keeps its own name, that of its genome or cluster. One file can then hold clusters that share contigs. |
| `--format` | `export` | `fasta` or `2bit`. Default: `2bit` for a `.2bit` output, `fasta` otherwise. |
| `-f, --force` | `export` | Overwrite the output files that exist. The map, the assembly and the regions are never outputs, even with `-f`. |
| `-v, --verbose` / `-q, --quiet` | all | Debug logging / warnings and errors only. |

The sequences are of the contigs, whatever genome they are in: every writer
that keeps the contigs keeps them — [`reassign`](#reassign) as they are, or
their rows moved when it re-groups the contigs, `binnify` by contig,
`zoomify` (each level holds its own) and `merge`, which refuses inputs whose
sequences differ. [`binnify --level genome`](#binnify), whose contigs are the
genomes, stores the sequence of each: its contigs joined end to end, longest
first, as `sequences export --layout stitched --spacer 0` writes them. See
[the format](format.md#sequences).

#### Exporting sequences { #sequences-export }

`sequences export` writes sequences of the map, from the bases it stores or,
with `--fasta`, from the assembly it was made from. Either the records are
named — contigs, scaffolds, ranges of them and loci —, or the map's genomes or
the clusters of one of its rounds are written, each as its contigs, as one
stitched record or as its scaffolds:

| To write | Give | The records |
|----------|------|-------------|
| Every contig | nothing | One per contig, named after it, in map order. |
| Contigs, or ranges of them | `--contigs c1,c7:1000-2000` | One per contig or range, in the order given: `c1`, `c7:1000-2000`. |
| Scaffolds, or ranges of them | `--scaffolds s1,s2:0-5000` | One per scaffold — its pieces reverse-complemented where they are, its gaps as N, `[topology=circular]` after the name of a circular one — or range of one. |
| Loci | `--regions loci.bed` | One per line of the BED file, in its order: the range of a contig or a scaffold it names, `c7:1000-2000`, then `(+)` or `(-)` on a stranded line, reverse-complemented on the `-` strand. |
| The contigs of some genomes | `--genomes`, `--filter` | One per contig the names choose and the filters keep, in map order: names choose, filters narrow. `--genomes __unbinned__` names the contigs in none. |
| Genomes | `--layout`, `--split` or `--unbinned` | Every genome but `__unbinned__`, those of `--genomes`, narrowed by `--filter`, each as [`--layout`](#sequences-export-genomes) writes it. |
| The clusters of a round | `--round` | Every cluster of the round, those of `--clusters`, narrowed by `--filter`, each as [`--layout`](#sequences-export-genomes) writes it. |

Contigs, scaffolds and loci are written in that order, each once: a record
named twice is written once, and two records of one name but other bases are
refused. With `--genomes` or `--filter`, `--contigs` names whole contigs
alone, which it adds to those of the genomes; ranges, scaffolds and loci
cannot be combined with them. Nothing named can be combined with the options
that write genomes or clusters (`--layout`, `--split`, `--unbinned`,
`--round`, `--clusters`).

**Ranges.** A range is `name:start-end`, the bases from *start*, counted from
0, to *end*, excluded — as BED, cooler and [`dump --range`](#dump) count them:
`c7:0-100` is the first hundred bases of `c7`. Sizes are read as cooler reads
them (`c7:1k-2k`, `c7:1,000-2,000`), and `c7:1000-` runs to the end. A text
that is a contig's or a scaffold's name is that sequence, whatever it holds: a
name with a `:` in it needs nothing else. A range that is empty or passes the
end of its sequence is refused, as is a line of `--regions` that does; a range
of a scaffold holds the bases and the gaps of its pieces from *start* to
*end*.

#### Genomes and clusters { #sequences-export-genomes }

`--layout`, `--split`, `--unbinned` and `--round` write genomes, or the
clusters of a round, each:

- **`contigs`** (the default): as its contigs, each a record named after it, in
  map order (the rows of `/contigs`).
- **`stitched`**: as one record named after it, of its contigs' bases, longest
  first (contigs of one length in map order), joined by `--spacer` N (100 by
  default). A cluster may span genomes (metaTOR's `mge` round does), and their
  order in the map follows the current assignment: longest first keeps the
  record whatever the assignment.
- **`scaffolds`**: as its [scaffolds](#scaffolds), each a record named after it,
  in the order the map stores them, then what no scaffold holds of its contigs: each
  contig in none, whole, and the stretches of the others that no piece covers,
  as ranges (`c3:0-1200`), in map order, along each contig. Only genomes have
  scaffolds, and only `genomes.` filters select them: a scaffold is written
  whole.

The contigs in no genome (in no cluster of `--round`) come last with
`--unbinned`, as `__unbinned__`, as they are: never stitched nor scaffolded.
Every record goes to one file, `-o` or the standard output; with `--split`,
each genome or cluster to its own, `<name>.fa` (`<name>.2bit`), in the
directory `-o`. A contig of two clusters (metaTOR's `mge` round has some) would
be two records of one name in one file: give `--prefix`, which names each
record `<cluster>|<name>`, or `--split`.

**The records.** A FASTA record is `>name`, then its bases as the assembly had
them (case, N and every other symbol), 80 a line. With `--fasta`, a whole
contig's record is copied byte for byte instead: its header line, description
included, and its line breaks, as they are in the assembly, so a tool that
wrote its FASTA files record by record from the same assembly gets the same
bytes (with `--prefix`, `<genome>|` goes before its header line); a range, a
locus, a scaffold and a stitched record are written from the bases, 80 a line.
A `.2bit` file is UCSC's (version 0): it holds the bases, the runs of N and of
lower case, but no other symbol, each written as an N, nor what follows a
name; its index is written where it starts once its records are, so it needs a
file (`-o`, or the standard output sent to one), not a pipe. The last record
of an assembly that ends without a line break gets one.

**Names and lengths.** A record's name is its header up to the first
whitespace, past any space after the `>` (`> c1 desc` is `c1`), as `create`
and metaTOR read it. A contig is the map's when the map's length counts its
sequence as the tool that made the map did: its bases alone (as `create
--fasta` counts them), or every byte but the line breaks (as `create --fasta`
counted it up to metacooler 0.6.0, through pyfaidx: a trailing space a base).
A contig written whole, alone or stitched, may be either; a range, a locus or
a piece of a scaffold must have as many bases as the map counts, since its
coordinates count bases.

**What is checked, and when.** The map is read first, to plan the records.
Then the outputs are checked: names that cannot be file names (`..`, a `/`) or
that would name one file where case is ignored (`Bin` and `bin`, on macOS or
Windows) ask for one file, without `--split`; a name with whitespace cannot
name a record with `--layout stitched` or `--prefix`; the existing files are
refused without `-f`, all of them at once (the error counts them and names the
first five) — a symbolic link there, even a dangling one, is one: `-f`
replaces the link, never its target. Then the assembly is read, and every
contig to write checked. Nothing is written before all of that passes. Every
file is then written to a temporary file beside it (`.sequences-*.tmp`), and
once all of them are written, each is renamed over its destination: a failure
while writing (a full disk, Ctrl-C) leaves no new file and every existing one
as it was; only a failure between two renames could leave the set half
updated. A record of any length is written a batch of about 16 Mbp at a
time.

Each run reads the whole assembly once, and copies a compressed or piped one
first: from Python, give every group of a run to one `export_sequences` call.

```bash
# Every contig, from the sequences the map stores, as .2bit
metacooler sequences export gut_T0.metacool -o assembly.2bit

# Two loci, to the standard output
metacooler sequences export gut_T0.metacool --contigs NODE_12:0-5000,NODE_3:1k-2k

# The loci of a BED file, reverse-complemented on the - strand
metacooler sequences export gut_T0.metacool --regions genes.bed -o genes.fa

# The scaffolds of a genome, then the rest of its contigs
metacooler sequences export gut_T0.metacool --genomes MAG_12 --layout scaffolds \
    -o MAG_12.fa

# One file per MAG, the contigs as they are in the assembly
metacooler sequences export gut_T0.metacool --fasta assembly.fa.gz --split -o mags

# The MAGs above 90 % completeness, each as one stitched sequence
metacooler sequences export gut_T0.metacool --filter "genomes.Completeness >= 90" \
    --layout stitched -o complete.fa

# metaTOR's final clusters and the contigs left out of them, in one file
metacooler sequences export gut_T0.metacool --fasta assembly.fa.gz -o final.fa \
    --round final --unbinned --prefix
```

From Python, `groups` writes groups of contigs that the map does not hold yet,
each in the order given, stitched too:

```python
import metacooler

metacooler.export_sequences(
    "gut_T0.metacool",
    "bins",
    groups={"bin_1": ["NODE_12", "NODE_3"], "bin_2": ["NODE_7"]},
    split=True,
    fasta="assembly.fa.gz",
)
```

## Combine and re-bin { #combine }

Build a new map from the pixels of existing ones: [`merge`](#merge) sums
replicates of one assembly, [`binnify`](#binnify) re-bins to a coarser bin
size, and [`zoomify`](#zoomify) builds a multi-resolution collection.

### `merge` { #merge }

Sum the pixel counts of two or more metacool files that share **identical**
bins, contigs, genomes, and contig ordering (e.g. sequencing replicates of the
same assembly). Inputs may be `.mmetacool` entry URIs. Integer counts are
summed in `int64`, float counts in `float64`. The command merges the inputs'
`metadata` keys too and appends its command line; the API function keeps none
of them but the summed [QC block](#merge-qc). **API:**
`metacooler.merge` (`metacooler.io.merge.merge`).

"Identical" means the same contig names and lengths, the same contig-to-genome
assignment and the same genome sizes — the columns that say what the pixels
are. Metadata columns (completeness, coverage, …, whether from creation or
[`annotate`](#annotate)) and the QC columns may differ: the merged map keeps
the first input's metadata, and each difference in a metadata column is
reported as a warning naming the input and the columns. The QC columns are
summed ([below](#merge-qc)).

```console
metacooler merge A.metacool B.metacool [...] -o merged.metacool [OPTIONS]
```

| Option | Default | Description |
|--------|---------|-------------|
| `-o, --output` | *required* | Output `.metacool` path. |
| `-f, --force` | off | Overwrite the output if it already exists. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

```bash
metacooler merge rep1.metacool rep2.metacool -o merged.metacool
```

#### The QC block { #merge-qc }

The inputs' [contact-quality statistics](#qc) are summed too: the
`metadata.qc` block and the `qc_*` columns of `/genomes` and `/contigs`. Every
count adds up over libraries — the four categories, in total, per MAG and per
contig, and `n_pairs_read` / `n_pairs_discarded` — and every fraction and
ratio (`trans_contig_ratio`, each `*_fraction`, `qc_intra_genome_ratio`) is
recomputed from the sums, as the block itself computes them. One map per
library, merged, therefore holds the very block and columns that
[`create pairs`](#create-pairs-libraries) stores when it is given every
library's pairs at once; for blocks measured on pixels, those that `qc --store`
measures on the merged map.

That takes blocks counted alike: every input must have one, with the same
`version`, `source` and `distance_threshold`, and the same keys. `binsize` is
the exception: the inputs share one bin grid, so it changes no count, and the
merged block keeps it when every input records the same value and leaves it out
otherwise. A key metacooler does not know is carried as the inputs record it,
when they all agree. Each input's block must also hold together with its own
columns: no count negative, `n_pairs_read` and `n_pairs_discarded` whole
numbers, and the `/genomes` columns adding up to the block.

Otherwise the merged map has no QC block, and a warning names the input and the
reason (an input without a block, a different threshold, a block measured on
pixels beside one measured on read positions, a column edited since, …). To
measure the merged map's, give `create pairs` every library's pairs file when
the blocks were measured on read positions; `metacooler qc --store` measures
one from the pixels, without the split on read positions or the pairs counts.
Inputs none of which has a block merge without a word about it.

A map written by metacooler 0.2.0 has a block but no per-contig columns. Its
block and `/genomes` columns are summed all the same, and the merged map has
no `/contigs` QC columns either; a warning says so when another input had them.
So it is, with a warning naming the input, when an input has only one of the
two, holds text under one of their names (a user's column that 0.2.0, which
reserved no QC name in `/contigs`, stored as given), or has two that no longer
add up to its block. A later [`reassign`](#reassign) of such a map recomputes
its whole QC block from the pixels.

Float counts (a block measured on a rescaled map) add up to the values a tally
of the merged map gives, though not always to its last bits: float addition
does not associate.

!!! tip "Libraries you still have as pairs files"
    `merge` has no P(s) table to sum. When the libraries' pairs files are at
    hand, pass them all to [`create pairs`](#create-pairs-libraries) instead —
    one `--pairs` each — for the same map, QC block included, and a P(s) table
    measured on all of them.

### `binnify` { #binnify }

Re-bin a metacool file to a **coarser** fixed bin size, writing a new metacool
file. **API:** `metacooler.binnify` (`metacooler.ops.binnify.binnify`).

```console
metacooler binnify METACOOL_PATH --binsize N -o OUT.metacool [OPTIONS]
```

| Option | Default | Description |
|--------|---------|-------------|
| `-o, --output` | *required* | Output `.metacool` path. |
| `--binsize` | *required* | New bin size in bp. See the constraints below. |
| `--level` | `contig` | Tiling strategy: `contig` (tile each contig independently) or `genome` (ligate a genome's contigs by decreasing length, then tile — the output's contigs become the ligated genomes). |
| `--chunksize` | `50000000` | Source pixels read, remapped, and aggregated per chunk (peak-memory control). |
| `-f, --force` | off | Overwrite the output if it already exists. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

!!! warning "`--binsize` must be an exact multiple of the source bin size"
    For a **fixed-bin** source, the target must be a strict, *exact multiple* of
    the current bin size. A non-multiple target is rejected:

    ```console
    $ metacooler binnify gut_T0_1kb.metacool --binsize 3500 -o out.metacool
    Error: New binsize (3500) must be an exact multiple of the source binsize
    (1000) — 3500 % 1000 = 500. […] Nearest valid multiples: 3000 and 4000.
    ```

    This is not pedantry. Under the midpoint rule a non-multiple target packs an
    *oscillating* number of source bins into each output bin — 1 kb → 3.5 kb
    alternates 3 and 4 source bins, a built-in ±14 % checkerboard — while the
    file advertises a uniform 3500 bp bin size. Earlier versions accepted this
    and produced a silently wrong file. From 1 kb the valid targets are 2000,
    3000, 4000, 5000, …

    For a **variable-bin** source (fragment-level or contig-level files) there is
    no exact multiple to check, so the *median* source bin width is used as the
    effective resolution: the target must be strictly larger than it. A target
    between the median and the widest source bin is accepted with a warning —
    those widest bins each collapse into a single output bin, so the effective
    resolution is uneven across the file.

- At `--level contig`, each contig is tiled independently, the last bin of each
  contig may be shorter, and the contig hierarchy is preserved.
- At `--level genome`, each genome's contigs are ligated (longest first) into one
  artificial sequence which is then tiled, so a bin may span original contig
  boundaries. The output's contigs *are* the genomes (one per genome). Genomes
  with no contigs are skipped.
- The [sequences](#sequences) the map stores follow: at `--level contig` as
  they are; at `--level genome` each output contig's are its genome's contigs
  joined end to end, longest first, as
  [`sequences export --layout stitched --spacer 0`](#sequences-export-genomes)
  writes them. A map that stores the md5s of its contigs alone gives none at
  `--level genome`, with a warning: the md5s of the joined contigs cannot be
  computed from them.
- The extra columns of `/genomes` and `/contigs` are kept, and the
  [labels](format.md#results-and-labels) with them: a re-binning keeps every
  contig of every genome. At `--level genome`, the extra columns of
  `/genomes` are those of the output's contigs too, since its contigs are the
  genomes.
- Pixels are re-assigned and re-aggregated for the new layout; integer counts are
  widened to `int64` so a coarse bin pair cannot overflow.
- At `--level contig` the re-binning keeps every pixel's row order, so the source
  is processed one block of whole output rows at a time (located through
  `bin1_offset`) and the output is written in order, with no temporary files and
  memory proportional to one `--chunksize` block. `--level genome` reorders
  contigs, so it re-aggregates through cooler's external merge.

```bash
# 1 kb → 5 kb (5000 = 5 × 1000 ✓)
metacooler binnify gut_T0.metacool --binsize 5000 -o gut_T0_5kb.metacool

# genome-level: ligate each MAG's contigs, then tile at 10 kb
metacooler binnify gut_T0.metacool --binsize 10000 --level genome -o gut_T0_genome10kb.metacool

# smaller chunks on a memory-constrained machine
metacooler binnify gut_T0.metacool --binsize 5000 --chunksize 200000 -o gut_T0_5kb.metacool
```

### `zoomify` { #zoomify }

Build a multi-resolution `.mmetacool` collection from a fixed-bin metacool file.
By default each level doubles the bin size; `--resolutions` gives cooler-style
control. **API:** `metacooler.zoomify` (`metacooler.ops.zoomify.zoomify`).

```console
metacooler zoomify METACOOL_PATH -o OUT.mmetacool [--levels N | --resolutions R]
```

| Option | Default | Description |
|--------|---------|-------------|
| `-o, --output` | *required* | Output `.mmetacool` path. |
| `--levels` | `5` | Number of bin-size doublings (used when `--resolutions` is not set). |
| `-r, --resolutions` | — | Resolution ladder in cooler's ladder-token grammar (see below). Takes precedence over `--levels`. |
| `--temp-dir` | system temp | Directory for the intermediate per-level files. Mirrors cooler's `zoomify --temp-dir`; point it at fast local scratch with room for **one** level (with `--nproc`, for the levels being built and the levels they are coarsened from). |
| `--nproc` | `1` | Levels built at once, each in its own process; a level waits for the finer level it is coarsened from (with `-r 1000,2000,5000,10000`: 2 kb and 5 kb together, then 10 kb). Levels are appended in ladder order, so the output is identical whatever the value; memory is one level's chunk per process. |
| `-f, --force` | off | Overwrite the output if it already exists. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

Entries are addressed as `file.mmetacool::entries/<binsize>`. Each level is
re-binned from the coarsest level already written whose bin size divides it
(with `-r 1000,2000,5000,10000`: 2 kb and 5 kb from 1 kb, 10 kb from 5 kb), as
cooler's `zoomify` does; since every level nests in the base, the counts are
those of re-binning the base directly.

!!! note "`--resolutions` is a ladder grammar, not a plain list"
    Unlike `--genomes`/`--contigs`, which take a plain comma-separated list,
    `-r/--resolutions` takes cooler's own **ladder-token** grammar. This
    difference is deliberate — it keeps the syntax identical to `cooler zoomify`.
    Accepted forms:

    | Form | Meaning |
    |------|---------|
    | `1000,2000,5000` | An explicit list of resolutions. |
    | `1000N` | "Nice" 1-2-5 progression starting at 1000. |
    | `1000B` | Binary ×2 progression starting at 1000. |
    | `N` / `B` | The same progressions, starting from the base bin size. |
    | `4DN` | The 4DN standard ladder (`1000,2000,5000N`). |

    Tokens are comma-separated and case-insensitive, and may be mixed
    (`1000,2000,5000N`). Anything else is a `ValueError`.

!!! warning "Every level must nest in the base bin size"
    A requested resolution that is not an exact multiple of the base bin size is
    rejected — with a 1 kb base, `--resolutions 1500,3000` fails, because a
    1500 bp level does not nest in the 1 kb binning and the pyramid would not be
    self-consistent:

    ```console
    Error: […] not multiples of the base bin size (1000); such levels would not
    nest in the base binning. Nearest valid resolutions: 1500 -> 2000.
    ```

    Watch out for `1000N`-style tokens against a non-1 kb base: with a 4 kb base
    the nice ladder 5000/10000/20000/50000 contains no valid level at all.

The base resolution is always included, resolutions finer than the base are
ignored, and generation **stops early**: levels that would leave fewer than 2
bins, or that would duplicate an already-written level (once the bin size exceeds
the longest contig, every contig collapses to one bin), are skipped and reported
in the log rather than computed and discarded.

```bash
metacooler zoomify gut_T0.metacool --levels 6 -o gut_T0_multireso.mmetacool

# explicit cooler-style resolutions (all multiples of the 1 kb base)
metacooler zoomify gut_T0.metacool --resolutions 1000,2000,5000,10000 -o gut_T0_multireso.mmetacool

# keep the per-level scratch on a fast local disk
metacooler zoomify gut_T0.metacool --levels 6 --temp-dir /scratch/$USER -o gut_T0_multireso.mmetacool
```

---

## Extract and view

### `extract` { #extract }

Write a standard `.cool` file containing only the selected genomes and/or
contigs, at the original bin resolution. In single-file mode, genome and contig
selections combine. **API:** `metacooler.extract`
(`metacooler.io.extract.extract`).

```console
metacooler extract METACOOL_PATH --genomes G -o OUT.cool [OPTIONS]
```

| Option | Default | Description |
|--------|---------|-------------|
| `-o, --output` | *required* | Output `.cool` path (or filename prefix with `--split`). |
| `--genomes` | — | Genome name(s) to extract. |
| `--contigs` | — | Contig name(s) to extract (single-file mode only). |
| `--filter` | — | Keep only the genomes/contigs matching an expression. Repeatable; narrows `--genomes`/`--contigs`, or selects from the whole file on its own. See [Filtering with `--filter`](#filter). |
| `--split` | off | Write one `.cool` per genome (genome-only); `--output` becomes a prefix (a trailing `.cool` is dropped, nothing else). Cannot be combined with `--contigs`. |
| `-f, --force` | off | Overwrite existing output(s), including per-genome files with `--split`. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

At least one of `--genomes`/`--contigs`/`--filter` is required. The output is a
plain cooler file, readable by cooltools, HiGlass, and anything else that reads
`.cool`.

With `--split`, one file is written per genome that still has a contig, so
`--filter` alone is a complete selection there too.

```bash
# Single MAG
metacooler extract gut_T0.metacool --genomes MAG_01 -o MAG_01.cool

# Multiple MAGs, one file each
metacooler extract gut_T0.metacool --genomes MAG_01,MAG_02 --split -o split

# Every MAG over 1 Mb, one file each — no need to name them
metacooler extract gut_T0.metacool --filter "genomes.length > 1Mb" --split -o big
```

### `flatten` { #flatten }

Drop the genome hierarchy and write a standard `.cool` file in which every
contig is a chromosome. Bins and pixels are preserved exactly. **API:**
`metacooler.flatten` (`metacooler.io.flatten.flatten`).

```console
metacooler flatten METACOOL_PATH -o flat.cool [OPTIONS]
```

| Option | Default | Description |
|--------|---------|-------------|
| `-o, --output` | *required* | Output `.cool` path. |
| `-f, --force` | off | Overwrite the output if it already exists. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

### `dump` { #dump }

Dump any table to TSV (stdout by default). **API:** `metacooler.dump_table`
(`metacooler.io.dump.dump_table`).

```console
metacooler dump METACOOL_PATH -t TABLE [OPTIONS]
```

| Option | Default | Description |
|--------|---------|-------------|
| `-t, --table` | `pixels` | `bins`, `chroms`, `contigs`, `genomes`, `pixels`, `indexes`, `clusters`, `members`, `links`, `scaffolds`, `pieces`, `markers`, `taxonomy`, or `all`. |
| `--genomes` | — | Filter rows to the named genome(s). |
| `--contigs` | — | Filter rows to the named contig(s). |
| `--filter` | — | Filter rows by property, e.g. `--filter "contigs.length >= 10kb"`. Repeatable; narrows `--genomes`/`--contigs`. See [Filtering with `--filter`](#filter). |
| `-H, --header` | off | Include a header row. |
| `-o, --output` | stdout | Output file. |
| `--prefix` | — | Filename prefix; **required** with `-t all`, and rejected with any other table. |
| `--pixels-format` | `long` | `long` (row per pixel) or `wide` (2-D matrix). |
| `--weight` | `count` | Value column for `wide` format (pixels only). |
| `--balance NAME` | — | Normalize the pixels with the `/bins/NAME` weights of [`normalize`](#normalize) (pixels only). The long format gains a `balanced` column — `count` times the weights of both bins, empty for a masked bin — as `cooler dump --balanced` writes it; the wide format holds normalized values, the rows and columns of masked bins `NaN`. |
| `--join` | off | Annotate pixels with contig names + coordinates (pixels only). |
| `-r, --range` | — | Row range (pixels only): genome name, contig name, or `contig:start-end`. |
| `-r2, --range2` | — | Column range (pixels only); defaults to `--range`. |
| `-f, --force` | off | Overwrite `-o/--output` if it already exists (`dump` used to clobber it silently). |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

Every table is keyed by name, so the dumps join on their key columns:
`-t contigs` prints `contig`, `genome` (the name of the genome the contig is
in) and `length`, then the other columns, and `-t genomes` prints `genome`,
then the others. The internal `genome_id`, a row number that every `reassign`
renumbers, is not printed. `-t chroms` stays cooler's own view of the contigs
(`name`, `length`). `-t genomes`/`-t chroms` respect `--genomes`/`--contigs`.
`-t clusters` and `-t members` dump the [clustering rounds](format.md#clusters)
of a map that has them: one row per cluster (`round`, `cluster`,
`parent_round`, `parent`, `n_contigs`, `length`, `genome` — the genome of the
map whose contigs the cluster holds exactly, empty for none — then its tool's
columns), and one row per contig of a cluster (`round`, `cluster`, `contig`); a
contig selection keeps the clusters that hold a selected contig. `-t links`
dumps the [link sets](format.md#links) of a map that has them, one row per
link: `set`, the name of its set, `source` and `target`, the names of the two
units it joins (genomes, contigs or clusters, as the set's ends say), then the
set's own columns, empty in the rows of a set that lacks one; a contig
selection keeps the links with an end that holds a selected contig (a genome
or a cluster it is in, or the contig itself). `-t scaffolds` and `-t pieces`
dump the [scaffolds](format.md#scaffolds) of a map that has them: one row per
scaffold (`scaffold`, `genome`, `length` — its pieces and its gaps —,
`n_pieces`, `circular`), and one row per piece of a contig, in order along
each scaffold (`scaffold`, `contig`, `start` and `end` on the contig, from 0,
the end excluded, `orientation` — `1`, `-1` reverse-complemented, `0`
unknown —, and `gap`, the `N` before the piece); a contig selection keeps the
scaffolds that hold a piece of a selected contig, or those pieces. `-t markers`
dumps the [marker genes](format.md#markers) found on the contigs of a map that
has them, one row per marker found on a contig (`contig`, `set`, `marker`,
`count`); a contig selection keeps those of a selected contig. `-t taxonomy`
dumps the [lineages](format.md#taxonomy) of the genomes of a map that has
them, one row per genome classified (`genome`, `domain`, `realm`, `kingdom`,
`phylum`, `class`, `order`, `family`, `genus`, `species`, `tool`, `version`,
`database`), but those whose contigs changed since; a contig selection keeps
those of the genomes that hold a selected contig. `-t genomes` and
`-t clusters` end with the [statistics](format.md#statistics) metacooler
computes of each genome or cluster from its contigs as they are: `n50`, `l50`,
`n90`, `l90` and, for a map with markers, `marker_set`, `present_markers`,
`completeness`, `redundancy`, `weighted_completeness`, `weighted_redundancy`,
`n_genes` and `markers_exact` — a stored column of the same name is printed
instead, and a dump read back as a table of the genomes drops them, as it
drops `length`. A
`/contigs` or `/genomes` column called `contig` or `genome` that a map written
before those names were reserved still holds is printed as `user_contig` /
`user_genome`, filtered under that name too, and dropped or replaced by it with
[`annotate`](#annotate) (where it is then stored under it). `-t all` writes `<prefix>.genomes.tsv`,
`.contigs.tsv`, `.bins.tsv`, `.pixels.tsv`, and `.indexes.tsv`, and
`.clusters.tsv` and `.members.tsv` for a map with clustering rounds,
`.links.tsv` for a map with link sets, `.scaffolds.tsv` and
`.pieces.tsv` for a map with scaffolds, `.markers.tsv` for a map with
markers, and `.taxonomy.tsv` for a map with lineages; `chroms` is omitted
because it duplicates `contigs`.

!!! note "Incompatible combinations are now errors"
    Options that do not apply to the chosen table used to be accepted and
    silently ignored (exit 0, output quietly unfiltered). They are now rejected
    with a usage error:

    | Combination | Why it fails |
    |-------------|--------------|
    | `--weight` / `--balance` / `--join` with `-t bins/chroms/contigs/genomes/indexes/clusters/members/links/scaffolds/pieces/markers/taxonomy` | Only the pixels table has a value column to weigh or coordinates to join. |
    | `--genomes` / `--contigs` / `--filter` with `-t indexes` | The indexes table has no genome or contig dimension. |
    | `-o/--output` with `-t all` | `all` writes one file per table — use `--prefix`. |
    | `--prefix` with any table other than `all` | Single-table dumps go to `-o/--output`. |
    | `--genomes ''` / `--contigs ''` | An explicitly empty filter is rejected rather than treated as "no filter". |

!!! note "`dump … | head` is not an error"
    Piping a dump into a program that stops reading early (`head`, `less`, a
    `grep -m`) closes the pipe under `dump`. That used to surface as a red
    `Error: [Errno 32] Broken pipe` box after the rows had already been printed,
    which read as though the dump had failed. It is now silent, as in any other
    Unix tool: nothing is written to stderr, and the exit status is `141`
    (`128 + SIGPIPE`) — the same status `yes | head` gives. A plain pipeline
    still reports the *last* command's status, so `metacooler dump … | head`
    exits `0`; only `set -o pipefail` surfaces the `141`.

```bash
# Genomes table with header
metacooler dump gut_T0.metacool -t genomes -H

# Contigs of one MAG (the `genome` column holds the MAG name)
metacooler dump gut_T0.metacool -t contigs --genomes MAG_01 -H

# Pixels within a genomic range
metacooler dump gut_T0.metacool -t pixels --range contig_0_0:0-50000

# Pixels annotated with contig names + coordinates (cooler --join style)
# → contig1  start1  end1  contig2  start2  end2  count
metacooler dump gut_T0.metacool -t pixels --join -H

# Overwrite an existing dump
metacooler dump gut_T0.metacool -t pixels -o pixels.tsv --force

# Every table at once → gut_T0.{genomes,contigs,bins,pixels,indexes}.tsv
metacooler dump gut_T0.metacool -t all --prefix gut_T0

# Pixels with their normalized value (see `normalize`)
metacooler dump gut_T0.metacool -t pixels --balance weight -H
```

### `network` { #network }

Export a contact network as an edge list (TSV: `node1`, `node2`, `value`).
**API:** `metacooler.network` (`metacooler.io.network.network`).

```console
metacooler network METACOOL_PATH --level LEVEL [OPTIONS]
```

| Option | Default | Description |
|--------|---------|-------------|
| `--level` | `contig` | Aggregation level: `bin`, `contig`, or `genome` (singular — not `bins`/`contigs`/`genomes`). |
| `--ids` | off | Write each contig or genome as its id instead of its name: its row in `/contigs` or `/genomes`, counted from 0 (the order in which `dump -t contigs` and `dump -t genomes` list them). The same edges, in the same order. An id is a row of this map, which a `reassign` may renumber. At `--level bin` the nodes are bin ids already, and `--ids` changes nothing. |
| `--genomes` | — | Keep only the contacts between the contigs of these genomes (comma-separated or repeated). |
| `--contigs` | — | Keep only the contacts between these contigs, on top of those of `--genomes`. |
| `--filter` | — | Narrow the selection by property, e.g. `--filter "contigs.length >= 1kb"`. Repeatable; narrows `--genomes`/`--contigs`, or selects from the whole map on its own. See [Filtering with `--filter`](#filter). |
| `--weight` | `count` | Pixel column used as edge weight. |
| `-o, --output` | stdout | Output TSV file. |
| `--header` | off | Write a `node1  node2  value` header line. |
| `--balance NAME` | — | Normalize the edges with the `/bins/NAME` weights — of [`normalize`](#normalize), or [stored](#normalize-store) by another tool: every pixel times the weights of its two bins before it is summed, masked bins left out. At contig level, a contig-level normalization gives its own contig network: MetaTOR's `empirical_hit`, stored as `1 / sqrt(hits)`, gives MetaTOR's. |
| `--drop-spurious` | off | Drop the contig pairs the `--balance` normalization calls spurious — the cutoff `normalize normcc` and `hiczin` store, or another tool's — before the edges are summed to genomes. Contig or genome level. |
| `--chunksize` | `50000000` | Pixels processed per chunk (memory control). |
| `-f, --force` | off | Overwrite `-o/--output` if it already exists (`network` used to clobber it silently). |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

```bash
metacooler network gut_T0.metacool --level genome -o genome_network.tsv

# The contig network normalized by stored weights (see 'normalize')
metacooler network gut_T0.metacool --balance empirical_hit -o contigs.tsv

# The network of the high-quality MAGs, their contigs of 1 kb or more only
metacooler network gut_T0.metacool --level genome \
    --filter "genomes.Completeness > 90" --filter "contigs.length >= 1kb" \
    -o hq_genomes.tsv
```

**A selection** (`--genomes`, `--contigs`, `--filter`) gives the network of the
selected contigs alone, as [`extract`](#extract) would cut them out of the map:
an edge sums the contacts between two selected contigs, and a genome stands
for its selected contigs. The nodes keep their names, their ids and their bin
ids, and `--balance` and `--drop-spurious` use the weights and the cutoff of
the whole map, so the edges kept are those of the whole network, between
selected contigs. Only the pixels of the selected contigs' bins are read.
`extract` followed by `network` cannot do this: `extract` writes a plain
cooler, which has no genome to aggregate to, and no weight.

From Python, `metacooler.network` returns the edges as a pandas DataFrame
(`node1`, `node2`, `value`) when it is given no `out` (`genomes=`, `contigs=`
and `filters=` select, as the options do): at contig level, one row
per pair of contigs, `node1` before `node2` in the map's order, a contig's
contacts with itself included once. `out` takes a path, or an open text stream,
which is written to and left open (the command passes stdout); at bin level the
returned table holds every pixel, where a path or a stream gets them chunk by
chunk. Before metacooler 0.4.0, `network` without `out` printed the edges;
`out=sys.stdout` still does. A map without a pixel gives an empty table with the
dtypes of any other.

With `ids=True` (`--ids`), `node1` and `node2` are the contigs' or genomes'
ids instead of their names: their rows in `MetaCooler.contigs` or
`MetaCooler.genomes`, as `int64` (the type of the bin ids at bin level). The
rows and their order are those of the names, and the edges are summed by id
either way: a tool that works in ids, as metaTOR does, gets them without a name
built for every edge, nor read back to an id.

```python
import metacooler

edges = metacooler.network("gut_T0.metacool", level="contig")
hits = (
    edges.groupby("node1")["value"]
    .sum()
    .add(edges.groupby("node2")["value"].sum(), fill_value=0)
)  # each contig's contacts, a contact with itself counted twice

by_id = metacooler.network("gut_T0.metacool", level="contig", ids=True)
names = metacooler.MetaCooler("gut_T0.metacool").contigs["name"].to_numpy()
names[by_id["node1"]]  # edges["node1"], row for row
```

### `aggregate` { #aggregate }

Aggregate contacts to contig or genome level and write a standard `.cool` file
(one chromosome per contig or per genome). **API:** `metacooler.aggregate`
(`metacooler.ops.aggregate.aggregate`).

```console
metacooler aggregate METACOOL_PATH --level LEVEL -o OUT.cool [OPTIONS]
```

| Option | Default | Description |
|--------|---------|-------------|
| `-o, --output` | *required* | Output `.cool` path. |
| `--level` | `contig` | `contig` (one chromosome per contig) or `genome` (sum contacts per genome pair). |
| `--genomes` | — | Keep only the contigs of these genomes, and the contacts between them (comma-separated or repeated). |
| `--contigs` | — | Keep only these contigs, and the contacts between them, on top of those of `--genomes`. |
| `--filter` | — | Narrow the selection by property, e.g. `--filter "genomes.genome != __unbinned__"`. Repeatable; narrows `--genomes`/`--contigs`, or selects from the whole map on its own. See [Filtering with `--filter`](#filter). |
| `--count-col` | `count` | Pixel value column to aggregate. |
| `--chunksize` | `50000000` | Pixels read per chunk (peak-memory control). |
| `-f, --force` | off | Overwrite the output if it already exists. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

```bash
metacooler aggregate gut_T0.metacool --level genome -o genome_level.cool

# The contigs of 5 kb or more, one chromosome each
metacooler aggregate gut_T0.metacool --filter "contigs.length >= 5kb" -o long_contigs.cool
```

With `--genomes`, `--contigs` or `--filter`, the `.cool` holds the selected
contigs alone: a chromosome per selected contig, or per genome with a selected
contig, in the map's order, each as long as its selected contigs, and the
contacts between two selected contigs. A genome too long for a cooler's
coordinates (2,147,483,647 bp: `__unbinned__` on a large assembly) is refused,
and a selection leaves it out — `--filter "genomes.genome != __unbinned__"`.

### `ps` { #ps }

Export — and optionally plot — **P(s)**, the probability of contact as a
function of genomic distance. **API:** `metacooler.contact_probability` /
`metacooler.plot_ps` (`metacooler.ops.ps`).

```console
metacooler ps METACOOL_PATH [-o table.tsv] [--plot fig.png] [OPTIONS]
```

Only contacts whose two ends sit on the **same contig** take part — those are
the ones a genomic distance is defined for. Contacts between contigs (of the
same MAG or not) are what [`qc`](#qc) counts instead.

| Option | Default | Description |
|--------|---------|-------------|
| `-o, --output` | stdout | TSV destination. |
| `--plot` | — | Also render the curve here (`.png`, `.pdf`, `.svg`). |
| `--pairs` | — | Measure from this pairs file instead of the binned pixel table (any codec `create pairs` reads — read by the same streamer). See [Two sources](#ps-sources). |
| `--by` | `all` | `all` pools every selected contig into one curve; `genome` emits one curve per MAG. |
| `--genomes` | — | Restrict to these genomes, **comma-separated or repeated**. |
| `--contigs` | — | Restrict to these contigs, same syntax. |
| `--filter` | — | Narrow the selection by property. Repeatable. See [Filtering with `--filter`](#filter). |
| `--bins-per-decade` | `10` | Log-grid resolution. |
| `--min-distance` | 1 bp with `--pairs`, else the bin size | Upper edge of the leading `[0, min)` bin, which holds separation 0. Accepts `bp/kb/Mb/Gb` suffixes. |
| `--max-distance` | longest span | Largest separation to report. Same suffixes. |
| `--value` | `prob` | Column plotted on the y axis: `prob` or `avg_contacts`. |
| `--header / --no-header` | header on | Write a header row in the TSV. |
| `--dpi` | `300` | Output image resolution. |
| `--chunksize` | `50000000` | Pixels (or pairs, under `--pairs`) processed per chunk. |
| `-f, --force` | off | Overwrite existing outputs. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

#### The table

| Column | Meaning |
|--------|---------|
| `genome` | The MAG name under `--by genome`; `all` when the curves are pooled. |
| `dist` | Geometric centre of the separations the distance bin can actually hold, in bp — whole base pairs under `--pairs`, multiples of the bin size on a fixed-bin map — and the x coordinate to plot against. The leading bin holds separation 0, which a log axis cannot place, and sits at half its upper edge. |
| `n_contacts` | Contacts observed at that separation. |
| `n_bin_pairs` | Opportunities, in pairs of **positions** (base pairs) that *could* have contributed a contact — on both paths, so the two are directly comparable. A bin pair of widths `w_i`, `w_j` holds `w_i × w_j` of them, a diagonal one `w (w + 1) / 2`. (The column name predates the unit.) |
| `avg_contacts` | `n_contacts / n_bin_pairs`: contacts per position pair. |
| `prob` | `avg_contacts` normalised so the curve integrates to 1 over the reported range. Each distance bin weighs the share of separation it actually represents, so the result does not depend on `--bins-per-decade`. |

`n_bin_pairs` is what makes the curve mean anything: a contig of *L* bp offers
only `L - s` position pairs at separation *s*, so a raw count of long-range
contacts is starved by construction and would look like a decay even on
uniform data. Dividing it out is also what makes `--by genome` curves
comparable between a 5 Mb MAG and a 300 kb one, and `prob` is what makes two
libraries of different depth comparable. Distance bins that nothing could
populate are omitted rather than reported as a rate of zero.

#### Two sources { #ps-sources }

| | distances | `n_bin_pairs` counts | starts at |
|---|---|---|---|
| **pixels** (default) | between bin midpoints | **position** pairs, summed over the bin pairs at that midpoint separation | one bin |
| **pairs** (`--pairs`) | between read positions | **position** pairs, `L - s` per contig | 1 bp |

A binned map cannot say anything below its own resolution: every sub-bin
contact has already been collapsed onto the diagonal. Since the short-range
head of P(s) is exactly where a metaHi-C library shows undigested fragments and
self-religation, `create pairs` measures the curve while it still has the read
positions, and writes it as `<output>.ps.tsv` — the same table `--pairs`
recomputes, byte for byte (for a map read from several pairs files, from their
concatenation: see [Several libraries](#create-pairs-libraries)). Reach for
`--pairs` when you need that resolution on a file created earlier, or with a
different distance grid or selection.

```bash
# The fine-grained curve create pairs already wrote, per MAG
head gut_T0.ps.tsv

# Pooled curve to stdout, from the binned map
metacooler ps gut_T0.metacool

# One curve per MAG, table + figure
metacooler ps gut_T0.metacool --by genome -o ps_by_mag.tsv --plot ps_by_mag.png

# Only the large, well-covered MAGs, on a finer distance grid
metacooler ps gut_T0.metacool --by genome \
    --filter "genomes.length > 1Mb" --bins-per-decade 20 --plot ps_big_mags.pdf

# Raw mean contacts per opportunity instead of the normalised probability
metacooler ps gut_T0.metacool --value avg_contacts --plot ps_raw.png

# Base-pair resolution from the original pairs, for one MAG, plotted
metacooler ps gut_T0.metacool --pairs contacts.pairs.gz \
    --genomes MAG_01 --plot MAG_01_ps.png -o MAG_01_ps.tsv
```

### `show` { #show }

Render a contact-map heatmap to an image file. **API:**
`metacooler.ops.show.show`.

```console
metacooler show METACOOL_PATH -o heatmap.png [OPTIONS]
```

!!! warning "`show` changed its input and `-f` in the 0.2 CLI pass"
    `show` used to be the odd one out: it read its input from a required
    `-f/--file` **option**, so `-f` meant something different there than in
    every other command. It now takes `METACOOL_PATH` as a **positional
    argument** like every other command, and `-f` is `--force`. Old invocations
    such as `metacooler show -f gut_T0.metacool -o out.png` no longer do what
    they used to — drop the `-f`.

| Option | Default | Description |
|--------|---------|-------------|
| `-o, --output` | *required* | Output image path (`.png`, `.pdf`, `.svg`). |
| `--level` | `genome` | `bin` (finest), `contig`, or `genome` (coarsest). |
| `--genomes` | — | Genome names, **comma-separated or repeated** (`--genomes MAG_01,MAG_02`). Every name goes on **both** axes — see below. Honoured at every level. |
| `--contigs` | — | Contig names, same syntax and same rule. Bare names only; for coordinates use `-r`. Upgrades `--level genome` to `contig`. |
| `--filter` | — | Choose the axes by property instead of by name, e.g. `--filter "genomes.length > 1Mb"`. Repeatable; narrows `--genomes`/`--contigs`. A `contigs.*` filter upgrades `--level genome` to `contig`, exactly as `--contigs` does. Cannot be combined with `-r/-r2`. See [Filtering with `--filter`](#filter). |
| `--transform` | `log1p` | Value transform: `log1p`, `log10`, or `none`. |
| `--cmap` | `afmhot_r` | Matplotlib colormap name. |
| `--vmax` | — | Upper colormap bound (default: 99th percentile of the non-zero values). |
| `--separators / --no-separators` | on | Draw lines at genome/contig boundaries. |
| `--dpi` | `500` | Output image resolution. |
| `--balance NAME` | — | Show the map normalized with the `/bins/NAME` weights of [`normalize`](#normalize): masked bins are blank at bin level and left out of the sums at contig and genome level. Normalized values are small, so `--transform none` draws them on a linear scale. |
| `-r, --range` | — | Row range (implies `--level bin`): genome, contig, or `contig:start-end`. |
| `-r2, --range2` | — | Column range; defaults to `--range`. |
| `-f, --force` | off | Overwrite the output image if it already exists (`show` used to clobber it silently). |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

#### Two ways to choose the axes

There are exactly two, and they cannot be combined:

| Selector | Shape | Meaning |
|----------|-------|---------|
| `--genomes` / `--contigs` (± `--filter`) | **symmetric** | Every name goes on **both** axes, so the figure holds all the intra- *and* inter-block contacts between them. Uniform in the number of names: one name is that genome against itself, N names are all N against all N. Blocks appear in the order the names were given — you control the layout — with a heavier boundary line between them. |
| `-r/--range` + `-r2/--range2` | **asymmetric** | A different region per axis, at bin level. This is the only way to get a rectangular image. |

`--genomes` and `--contigs` are mutually exclusive: both put their names on
*both* axes, so combining them would have no single meaning. `--contigs` takes
bare names — a coordinate range is `-r`'s job.

`--filter` belongs to the symmetric side: it narrows whichever list you gave
(or the whole file), keeps the file's order, and is rejected alongside
`-r/-r2` for the same reason `--genomes` is.

!!! note "There is no `--genome` (singular)"
    It was removed: `--genomes MAG_01` with one name is exactly the same thing,
    and the near-identical pair of flags meant `--genome MAG_01,MAG_02` looked
    for a genome literally named `MAG_01,MAG_02`. `show` was also the only
    command in the CLI with a singular form.

#### Titles and axes

Every figure is titled with what it shows and at which resolution —
`MAG_01 — contig level`, `contig_0_0:0-100000 — bin level`, `All genomes — genome
level`. A multi-name selection lists the names, truncating past four:
`5 genomes: MAG_01, MAG_02, MAG_03, MAG_04 (+1 more) — contig level`.

Axis labels name the selection and its size (`MAG_01 (12 contigs)`,
`5 genomes (19 contigs)`), and at `--level bin` the ticks are **base-pair
coordinates**, not bin indices:

- a selection inside one contig is ticked in bp at its true position, so
  `-r contig_0_0:20000-50000` reads `20 kb … 50 kb` rather than starting at 0;
- a selection spanning several contigs has no single coordinate system, so the
  ticks name the contigs instead, one at the first bin of each (lined up with
  the separators) — or the selected genomes, when there are several.

A dense-matrix size guard applies at **every** level, including `--level bin`
and range queries: a selection too large to materialise is refused with an error
rather than attempting a multi-hundred-gigabyte allocation.

```bash
# Genome-level heatmap (default level) — note the positional path
metacooler show gut_T0.metacool --level genome -o genome_heatmap.png

# Intra-genome view at bin resolution
metacooler show gut_T0.metacool --level bin --genomes MAG_01 -o MAG_01.png

# Two genomes: both on both axes, so the image holds both intra blocks and the
# inter block between them
metacooler show gut_T0.metacool --level contig --genomes MAG_01,MAG_02 -o pair.png

# Four genomes, all against all, blocked in this order (repeats accumulate)
metacooler show gut_T0.metacool --level contig \
    --genomes MAG_01,MAG_02 --genomes MAG_03,MAG_04 -o panel.png

# A handful of contigs of interest, against each other
metacooler show gut_T0.metacool --level bin \
    --contigs contig_0_0,contig_3_7,contig_11_2 -o contigs.png

# Rectangular: a different region per axis (the only asymmetric form)
metacooler show gut_T0.metacool -r MAG_01 -r2 MAG_02 -o inter.png

# A specific genomic range, raw counts, custom colormap, overwriting an old image
metacooler show gut_T0.metacool -r contig_0_0:0-100000 \
    --transform none --cmap Reds -f -o range.png
```

---

## Inspect

### `summary` { #summary }

What a map holds, a line for each part: its assembly, its contacts, its
genomes — how much of the assembly they hold, what is left unbinned, and the
clustering round they are, if one is (`MetaCooler.genome_round`) —; then,
marked `✔` held or `✗` not, its clustering rounds (the curation rounds
starred; [`clusters list`](#clusters) details them), link sets, dendrograms, scaffolds, marker genes (how many genomes
are ≥90 % complete and ≤5 % redundant, and ≥50 % and ≤10 %, as the MIMAG
tiers), lineages, the sequences of the contigs (their bases, or their md5s
alone), [aggregates](#annotate-aggregates), normalization weights and
contact-quality block — and, for a part the map does not hold, the command
that adds it. A group that no longer matches the map is marked `!`.
**API:** `metacooler.ops.summary.summarize`.

| Option | Default | Description |
|--------|---------|-------------|
| `--json` | off | Print the summary as JSON, its numbers unrounded. |

```console
$ metacooler summary gut.metacool
gut.metacool
 Assembly       182.4 Mb in 25,113 contigs, N50 12.3 kb
 Contacts       512.3 M in 34.2 M pixels, 1,240,512 bins of 1.0 kb
 Genomes        142 genomes, 121.3 Mb (66.5%); unbinned: 3,102 contigs, 61.1 Mb; the clusters of round curation_2
 Clusters    ✔  6 round(s): overlapping, recursive, final, mge, curation_1*, curation_2* (* curation)
 Links       ✔  mge_hosts (412 links, clusters/mge → genomes, 3 unresolved)
 Dendrograms ✗  metacooler dendrogram
 Scaffolds   ✔  3,210 scaffolds of 140 genome(s)
 Markers     ✔  98 genome(s) ≥90% complete ≤5% redundant, 21 more ≥50% ≤10% (bacteria_odb10)
 Taxonomy    ✔  135 of 142 genomes (GTDB-Tk)
 Sequences   ✔  the bases of its 25,113 contigs
 Aggregates  ✔  gc (mean), depth (mean, share)
 Weights     ✔  ice
 QC          ✔  61.2% within contigs, 8.7% between the contigs of a genome, 30.1% between genomes
```

### `info` { #info }

Print core file metadata and statistics (bin size, counts, ordering, …). Prints
JSON by default; `--table` renders a rich table. Also accepts standard
`.cool`/`.mcool` files and mmetacool entries. **API:** `MetaCooler.info`.

| Option | Default | Description |
|--------|---------|-------------|
| `--table` | off | A rich table rather than JSON. |

The `assembly` field reports the standard cooler `genome-assembly` attribute
(`"unknown"` when `--assembly-name` was not given at creation time); metacooler
no longer writes a separate `assembly-name` attribute.

```bash
metacooler info gut_T0.metacool           # JSON
metacooler info gut_T0.metacool --table   # rich table
metacooler info gut_T0.mmetacool::entries/rep1
```

### `qc` { #qc }

Report where a library's contacts land: the **3D ratio** and its breakdown.
**API:** `metacooler.qc` (`metacooler.ops.qc.qc`).

```console
metacooler qc METACOOL_PATH [OPTIONS]
```

Every contact falls in exactly one of four categories:

| Category | Meaning |
|----------|---------|
| `intra_contig_short` | Same contig, less than `--threshold` apart. |
| `intra_contig_long` | Same contig, at least `--threshold` apart. |
| `inter_contig_intra_genome` | Two contigs of the same MAG. |
| `inter_genome` | Two contigs of different MAGs. |

A contact is long-range from the threshold on: at least `--threshold` apart.
This command measures between bin midpoints, two neighbouring bins a bin size
apart, so its default, 10 kb, suits maps binned below it; at or below the bin
size little but the diagonal is short-range, and it warns. `create pairs`
measures on read positions, at **1001 bp** by default since metacooler 0.4.0
(10 kb before), so that its block's `intra_contig_long` is the pairs more than
1 kb apart within a contig, which MetaTOR's `mge` step reads. That holds for a
block measured on read positions only (`source="pairs"`): between bin
midpoints, `--threshold 1001` does not count those pairs. A block records the
threshold it was tallied at (`distance_threshold`), and `reassign` keeps it.
`merge` keeps it only when every input records the same one; otherwise the
merged map has no QC block and no `qc_*` columns, and a warning says why (see
[its QC block](#merge-qc)).

`__unbinned__` is not a MAG but the absence of one, so each unbinned contig
counts as a genome of its own: a contact between two *different* unbinned
contigs is `inter_genome`. (Before block version 2 it was counted as
intra-genome, which inflated `intra_genome_fraction` by every contact among
the unassigned contigs.)

The headline `trans_contig_ratio` — the "3D ratio" — is the share of contacts
joining two *different* contigs, i.e.
`(inter_contig_intra_genome + inter_genome) / n_contacts`. The block also
reports `intra_genome` / `inter_genome` totals and a fraction for every
category. On an empty file the ratios are `null` rather than `0`.

| Option | Default | Description |
|--------|---------|-------------|
| `-o, --output` | stdout | Write the JSON summary here. |
| `--table` | off | Print a rich table instead of JSON. |
| `--per-genome` | — | Write the per-genome breakdown as a TSV to this path. |
| `--threshold` | `10000` | Short/long intra-contig split, measured between bin midpoints: long-range from this distance on. Warns at or below the bin size. Accepts `bp/kb/Mb/Gb` suffixes. |
| `--store` | off | Write the result back into the file: `metadata.qc` plus the `qc_*` columns of `/genomes` and `/contigs`. |
| `--chunksize` | `50000000` | Pixels processed per chunk. |
| `-f, --force` | off | Overwrite `-o`/`--per-genome` if they exist. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

#### Two sources, one vocabulary

The block records which one produced it:

- **`source="pairs"`** — written by `create pairs` from the raw read positions,
  before binning. Distances are exact, and the block additionally reports
  `n_pairs_read` / `n_pairs_discarded`, so the denominator the ratio does *not*
  use is visible.
- **`source="pixels"`** — what this command computes, and what `create cool`
  stores. Intra-contig distances are gaps between bin midpoints, so the
  short/long split is only as fine as the bin size; at `binsize >= threshold`
  little but the diagonal is "short", and this command, `create cool` and
  `collect` warn. Every other number is identical to the pairs-based one.

`--store` on a file created with `create pairs` therefore *replaces* a more
precise block with a coarser one, and says so.

#### Per-genome columns

`--store` (and `create --qc`) add five columns to `/genomes`, readable with
`metacooler dump --table genomes`:

`qc_intra_contig_short`, `qc_intra_contig_long`,
`qc_inter_contig_intra_genome`, `qc_inter_genome`, and
`qc_intra_genome_ratio` — the share of a MAG's contacts that stay inside it.
That last one is a bin-quality score: a MAG whose contigs really belong
together sits near 1, while a chimeric or over-split one leaks contacts to its
neighbours. An inter-genome contact is credited to *both* genomes, so the
per-genome columns sum to more than the file-level total.

They come with two per-contig columns in `/contigs`, `qc_intra_contig_short`
and `qc_intra_contig_long`: the same split contig by contig, which the
`/genomes` columns of those names sum per genome. Those two categories do not
depend on the genome assignment, so [`reassign`](#reassign) carries them over
to the new genomes rather than re-measuring them (see
[What a reassignment invalidates](#reassign-invalidates)).

Because these columns describe one particular pixel table, `binnify` drops
them (and the `metadata.qc` block) from its output rather than carry stale
numbers forward — re-run `metacooler qc --store` on the result. `merge` sums
them instead, since a merged map's contacts are its inputs' put together (see
[its QC block](#merge-qc)).

```bash
# The 3D ratio and its breakdown, as JSON
metacooler qc gut_T0.metacool

# A 5 kb short/long split, as a table, stored back into the file
metacooler qc gut_T0.metacool --threshold 5kb --table --store

# Per-MAG breakdown for downstream plotting
metacooler qc gut_T0.metacool --per-genome mag_qc.tsv

# What create pairs already recorded, without recomputing anything
metacooler metadata get gut_T0.metacool -k qc
```

### `report` { #report }

Write the report of a map: every number of it in `<sample>.report.txt`, its
row of [MultiQC](https://multiqc.info)'s General Statistics table in
`<sample>.report_mqc.yaml`, and a page to read it with in
`<sample>.report.html`. `<sample>` is the map's name without `.metacool`, or
the entry's name for an entry of a collection, as metaTOR names a map's
sample. The map is read, never written. **API:** `metacooler.write_report`,
and `metacooler.read_report` reads a `report.txt` back.

| Option | Default | Description |
|--------|---------|-------------|
| `-o, --outdir` | `.` | The report's directory, made if missing. |
| `-f, --force` | off | Replace the report of the same sample in the directory. Without it, an earlier report is refused before the map is read. |

The report holds what the map holds (its genomes, contigs, bins and contacts),
how it was made (what wrote it, its bins, the command lines in its metadata),
where its contacts land, each genome, and the map's P(s). Where the contacts
land is the [QC block](format.md#qc-block) the map stores (`create pairs`, or
[`qc --store`](#qc)), or one computed from its pixels when it stores none of
this version. Every key, its unit and its MultiQC column:
[The report of a map](format.md#the-report-of-a-map).

```bash
metacooler report gut_T0.metacool -o reports               # reports/gut_T0.report.*
metacooler report reps.mmetacool::entries/rep1 -o reports  # reports/rep1.report.*
multiqc reports                                            # one row per map
```

The page draws its plots with plotly.js, which it loads from its CDN:
offline, it keeps its numbers and its tables.

### `tree` { #tree }

Print the HDF5 group/dataset hierarchy of a `.metacool` or `.mmetacool` file.

```bash
metacooler tree gut_T0.metacool
```

A map's tables are shown as [`dump`](#dump) shows them:

- `/genomes/fingerprint`, which only metacooler reads (see
  [Fingerprints](format.md#fingerprints)), is left out, and so is the
  `/markers/indexes` group that development versions wrote, which every
  reader ignores.
- `/genomes`, `/clusters/table` and `/scaffolds/sequences` end with the
  columns that `dump` computes for them each time it reads the map, which the
  file does not store, starred and in italics: the
  [statistics](format.md#statistics) of each genome and cluster (those of the
  markers when the map shows markers), the `genome` that holds each cluster's
  contigs, and the `length` and `n_pieces` of each scaffold. A statistic named
  as a stored column is left out, as `dump` shows the stored one.

```
├── genomes/
│   ├── name (181, |S25)
│   ├── …
│   ├── qc_intra_genome_ratio (181, float64)
│   └── * n50, l50, n90, l90, marker_set, present_markers, completeness, redundancy, weighted_completeness, weighted_redundancy, n_genes, markers_exact (computed on read)
```

### `attrs` { #attrs }

Print the HDF5 attributes of a group as YAML (same format as `cooler attrs`). The
`GROUP_PATH` argument is optional and defaults to the file root `/`. Accepts a
bare `.mmetacool` path.

```bash
metacooler attrs gut_T0.metacool           # root attributes
metacooler attrs gut_T0.metacool /genomes  # a specific group
```

Specify the group **once**: giving both a URI group and a `GROUP_PATH`
(`metacooler attrs reps.mmetacool::entries/rep1 /genomes`) is an error. The URI
group used to be silently discarded, so the lookup hit the file root.

The YAML holds plain values only: an attribute that is an array (a
normalization's or the dendrograms' `depends_on`, `normcc`'s `covariates` and
`coefficients`) is a list, a boolean `true` or `false`, and a string that holds
JSON (`metadata`) its object.

### `check` { #check }

Check the integrity of a `.metacool` file (or of every entry in an
`.mmetacool`). **API:** `metacooler.check` (`metacooler.schema.check`).

```console
metacooler check METACOOL_PATH [--deep]
```

| Option | Default | Description |
|--------|---------|-------------|
| `--deep` | off | Also scan the **whole** pixel table instead of the three sampled windows, and reconcile `attrs['sum']` with the stored counts. O(nnz) — slow on large files. And read the bases the map stores, if any, and check the md5 of each. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

This is the reporting front end to the same validators that run on every file
open ([`validate` / `validate_mmetacooler`](api/metacooler.md)): instead of raising
on the first problem it prints one line per check, so every failure is visible in
one pass. Accepts a bare `.mmetacool` path — the per-map checks then repeat once
per entry, tagged with the entry name.

| Check | What it establishes |
|-------|---------------------|
| `readable` | The path exists, opens as HDF5, and contains the group the URI names. |
| `format` | It carries `metacooler-format` / `HDF5::MMetaCooler`. A plain `.cool` is reported as such, with the `create cool` hint. |
| `structure` | `validate()`: required groups and columns, offset lengths, pixel sort order, `genome_id` range, and every declared count against the tables. |
| `dtypes` | The 16 core columns are stored in a usable dtype **kind**. `validate` casts on read, so a `bins/start` written as float64 or a `genome_id` written as a string passes it and fails much later inside cooler. |
| `cooler-compat` | `cooler.Cooler()` opens the file — the central metacooler invariant that a `.metacool` is always also a cooler. |
| `genome rows` | Every `/genomes` row, and every lineage of `/taxonomy`, describes the contigs its genome holds now: its stored fingerprint is theirs ([Fingerprints](format.md#fingerprints)). A stale row's results are not shown, nor a stale lineage. |
| `group ids` | No link set, `/clusters`, `/dendrograms`, `/scaffolds`, `/markers` or `/sequences` names genomes, contigs or clusters that changed since it was written: its recorded digests are the map's ([Digests](format.md#digests)). One that does is not shown. |
| `sequences` (`--deep`) | The bases the map stores have the md5s it records ([`/sequences`](format.md#sequences)): left out for a map that stores none, or their md5s alone. |
| `pixels` (`--deep`) | Every pixel, not a sample: in range, upper-triangular, sorted by `(bin1_id, bin2_id)` across chunk boundaries, in the `bin1_offset` slot that claims it, and summing to `attrs['sum']`. |

Exits `0` when everything passed, `1` otherwise, listing the checks that failed.

```bash
metacooler check gut_T0.metacool
# ✓ readable: gut_T0.metacool opens as HDF5
# ✓ format: HDF5::MetaCooler
# ✓ structure: required groups, columns, indexes and counts are consistent
# ✓ dtypes: 16 core columns are stored in usable types
# ✓ cooler-compat: cooler.Cooler() opens it: 44 chroms (= contigs), 661 bins, 36249 pixels
# ✓ genome rows: every /genomes and /taxonomy row describes the contigs its genome holds
# ✓ group ids: no link set, /clusters, /dendrograms, /scaffolds, /markers or /sequences names units that changed since it was written
# gut_T0.metacool: OK (7 checks passed)

metacooler check --deep gut_T0.metacool        # + a full pixel scan
metacooler check gut_T0.mmetacool              # every entry in a collection
```

---

## Manage collections

### `ls` { #ls }

List the entries in a `.mmetacool` (or `.mcool`, or plain `.metacool`) file.
**API:** `metacooler.list_entries`. The printed URIs can be fed straight back
into any other command.

```bash
metacooler ls gut_T0.mmetacool
# gut_T0.mmetacool::entries/rep1
# gut_T0.mmetacool::entries/rep2

metacooler ls gut_T0.metacool
# gut_T0.metacool::/
```

### `stack` { #stack }

Combine several metacool files into one `.mmetacool` collection. **API:**
`metacooler.create_mmetacool`.

```console
metacooler stack A.metacool B.metacool -o OUT.mmetacool [--names ...]
```

| Option | Default | Description |
|--------|---------|-------------|
| `-o, --output` | *required* | Output `.mmetacool` path. |
| `--names` | see below | Comma-separated entry names (must match the number of inputs, and must be unique — duplicates are rejected up front rather than failing mid-write). |
| `-f, --force` | off | Overwrite the output if it already exists. |
| `-v, --verbose` / `-q, --quiet` | off | Debug logging / suppress INFO logging. |

Inputs may be entry URIs as well as plain files; an entry URI copies **that
entry**, and its default name is the entry name (a plain path defaults to the
file stem, `sample.metacool` → `sample`). Every input is validated first, so a
plain `.cool` or a whole `.mmetacool` is refused, and an entry name may not
contain `/`.

```bash
metacooler stack rep1.metacool rep2.metacool --names "rep1,rep2" -o combined.mmetacool
metacooler stack a.mmetacool::entries/x b.mmetacool::entries/y -o picked.mmetacool
```

### `cp` { #cp }

Copy an entry within or between `.mmetacool` files. Both endpoints are entry
URIs — a bare file path is rejected. **API:** `metacooler.copy_entry` /
`metacooler.copy_entry_cross_file`.

```bash
metacooler cp combined.mmetacool::entries/rep1 combined.mmetacool::entries/rep1_backup
metacooler cp source.mmetacool::entries/rep1 target.mmetacool::entries/rep1
```

### `mv` { #mv }

Rename an entry within a single `.mmetacool` file (an O(1) HDF5 link rename, not
a copy-and-delete). **API:** `metacooler.move_entry`.

```bash
metacooler mv combined.mmetacool::entries/rep1_backup combined.mmetacool::entries/rep1_v2
```

### `rm` { #rm }

Remove an entry from a `.mmetacool` file (asks for confirmation unless `-f`).
The collection is written anew without it, beside it, and replaces it: the file
shrinks by the entry's size, where a deletion would leave its bytes as space
the file no longer uses. An entry that `cp` or `mv` replaces is left out alike.
**API:** `metacooler.remove_entry`.

```bash
metacooler rm combined.mmetacool::entries/rep1_v2
```

!!! note "Confirmation prompts in `cp`, `mv`, and `rm`"
    - Answering **`y`** to an overwrite prompt now actually overwrites the
      destination. It previously fell through and then failed; `-f` was the only
      way through.
    - **Declining** a prompt now exits with a **non-zero** status. It used to
      return 0, so `metacooler rm … && echo ok` printed `ok` after you said no.
