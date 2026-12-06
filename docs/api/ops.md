# Operations

Computation on already-open metacooler files: aggregation, re-binning,
multi-resolution generation, visualisation, range parsing, normalization,
contact QC, contact probability P(s) and hierarchical clustering. These act on files produced by the
[I/O functions](io.md).

`aggregate`, `binnify`, and `zoomify` are re-exported at the top level, so
`metacooler.binnify(...)` and `metacooler.ops.binnify.binnify(...)` are
equivalent.

!!! warning "Resolution constraints"
    `binnify` requires the target bin size to be an **exact multiple** of a
    fixed source bin size (or, for a variable-bin source, strictly larger than
    the median source bin width), and `zoomify` requires every requested
    resolution to be a multiple of the base bin size. Both raise `ValueError`
    otherwise; see the [multi-resolution guide](../guides/multireso.md).

::: metacooler.ops.aggregate
    options:
      toc_label: "Aggregation"
      heading: "Aggregation"

::: metacooler.ops.binnify
    options:
      toc_label: "Re-binning"
      heading: "Re-binning"

::: metacooler.ops.zoomify
    options:
      toc_label: "Multi-resolution"
      heading: "Multi-resolution"

::: metacooler.ops.show
    options:
      toc_label: "Visualisation"
      heading: "Visualisation"

::: metacooler.ops.range
    options:
      toc_label: "Range resolution"
      heading: "Range resolution"

::: metacooler.ops.normalize
    options:
      toc_label: "Normalization"
      heading: "Normalization"
      members:
        - normalize_ice
        - normalize_normcc
        - normalize_hiczin
        - Normalization

The three functions are re-exported at the top level
(`metacooler.normalize_ice(...)`). The arithmetic they share -- cooler's
iterative correction for any grouping of the bins, the negative binomial and
zero-inflated negative binomial fits -- lives in `metacooler.normalize`;
reading and writing the weight columns in `metacooler.io.weights`, and the
restriction-site counts in `metacooler.io.sites`.

::: metacooler.io.weights
    options:
      toc_label: "Weight columns"
      heading: "Weight columns"
      members:
        - store_weights
        - read_weights
        - describe_weights
        - check_depends_on
        - spurious_cutoff

`store_weights` and `read_weights` are re-exported at the top level
(`metacooler.store_weights(...)`): the way any other tool stores its own
normalization in a map, and reads one back.

::: metacooler.ops.qc
    options:
      toc_label: "Contact QC"
      heading: "Contact QC"
      members:
        - qc
        - QCResult

`qc` is re-exported at the top level as `metacooler.contact_qc` —
`metacooler.qc` is the tally module the writers share, not this function.

::: metacooler.ops.ps
    options:
      toc_label: "Contact probability P(s)"
      heading: "Contact probability P(s)"
      members:
        - contact_probability
        - plot_ps

::: metacooler.ops.dendrogram
    options:
      toc_label: "Hierarchical clustering"
      heading: "Hierarchical clustering"
      members:
        - compute_dendrograms

`compute_dendrograms` is re-exported at the top level
(`metacooler.compute_dendrograms(...)`). The clustering itself -- the distances
from the contacts, scipy's linkage, the drawing order and the Newick text --
lives in `metacooler.dendrogram`, and takes any contacts, not only a map's:

::: metacooler.dendrogram
    options:
      heading: "Dendrograms"
      toc_label: "Dendrograms"
      members:
        - Dendrogram
        - cluster
        - unit_hits
        - contact_distances
