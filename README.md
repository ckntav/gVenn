
# gVenn

![Maintainer](https://img.shields.io/badge/maintainer-ckntav-blue)
![Last commit](https://img.shields.io/github/last-commit/ckntav/gVenn)
[![Paper](https://img.shields.io/badge/paper-10.1093%2Fnargab%2Flqag152-blue)](https://doi.org/10.1093/nargab/lqag152)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17918547.svg)](https://doi.org/10.5281/zenodo.17918547)
[![Web app](https://img.shields.io/badge/web%20app-gvenn.com-brightgreen)](https://www.gvenn.com/)

**Proportional Venn diagrams for genomic regions and gene set overlaps**

<p align="center">

<img src="man/figures/gVenn_hex_sticker.png" width="175"/>
</p>

**gVenn** stands for **gene/genomic Venn**.\
It provides tools to compute overlaps between genomic regions or sets of
genes and visualize them as Venn diagrams with areas proportional to the
number of overlapping elements. With seamless support for `GRanges` and
`GRangesList` objects, **gVenn** integrates naturally into Bioconductor
workflows such as ChIP-seq, ATAC-seq, or other interval-based analyses,
and produces clean, publication-ready figures.

<p align="center">

<img src="man/figures/Tav_graphical_abstract_v3_20251029.png" width="800"/>
</p>

> The gVenn hex logo was generated using the
> [hexSticker](https://github.com/GuangchuangYu/hexSticker) R package
> ([code](https://github.com/ckntav/gVenn_manuscript/blob/main/scripts/generate_hex_sticker_logo/02_generate_hex_sticker.R))

## Web application

No R installation needed: gVenn is also available as an interactive web server at
**[www.gvenn.com](https://www.gvenn.com/)**. Upload your genomic regions or gene lists,
compute overlaps, and download publication-ready Venn diagrams and UpSet plots.

## Installation

The gVenn package is available through Bioconductor and GitHub.

You can install it from Bioconductor using:

``` r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("gVenn")
```

To install the development version from GitHub, use:

``` r
# install.packages("pak")  # if not already installed
pak::pak("ckntav/gVenn")

# or, alternatively:
# install.packages("devtools")  # if not already installed
devtools::install_github("ckntav/gVenn")
```

## Documentation

For comprehensive documentation and vignettes, visit the [gVenn
documentation page](https://ckntav.github.io/gVenn/).

## Quick start

This quick example demonstrates how to compute overlaps between ChIP-seq
peaks and visualize them with both a Venn diagram and an UpSet plot.

### 1. Load example ChIP-seq data and compute overlaps

``` r
library(gVenn)

# Example dataset of ChIP-seq peaks (A549 cell line, 3 sets of genomic regions)
data(a549_chipseq_peaks)

# Compute overlaps (mode = "reduce" by default; see ?computeOverlaps for mode = "disjoin")
ov <- computeOverlaps(a549_chipseq_peaks)
#> Loading required namespace: GenomicRanges
```

Genomic regions are first made non-overlapping, either merged into
“reduced regions” (`mode = "reduce"`, the default) or cut at every set
boundary into “disjoint regions” (`mode = "disjoin"`), and each region
is then assigned to an overlap group. Counts are therefore numbers of
regions, not of input peaks.

### 2. Visualize

``` r
# Draw Venn diagram
plotVenn(ov)
#> ✔ Venn diagError = 2.229e-12  (<= 1e-06)
#>   Access fit diagnostics with attr(<plotVenn output>, "fit_diagnostics")
```

<img src="man/figures/README-example_venn-1.png" alt="" width="100%" />

``` r
# Draw UpSet plot (useful for larger numbers of sets)
plotUpSet(ov)
```

<img src="man/figures/README-example_upset-1.png" alt="" width="100%" />

### 3. Extract regions per overlap group

``` r
groups <- extractOverlaps(ov)
```

``` r
# Display the number of genomic regions per overlap group
sapply(groups, length)
#> group_010 group_001 group_100 group_110 group_011 group_101 group_111 
#>       267       125         4        48        46        16       243
```

In this example:

- 243 reduced regions are shared across all three factors (MED1, BRD4,
  and GR)
- 267 reduced regions are unique to BRD4
- 48 reduced regions are shared between MED1 and BRD4 only

#### Overlap group naming

When overlaps are computed, each group of elements or genomic regions is
labeled with a binary code that indicates which sets the element belongs
to.

- Each digit in the code corresponds to one input set (e.g., A, B, C).
- A 1 means the element is present in that set, while 0 means absent.
- The group names in the output are prefixed with “group\_” for clarity.

<div data-align="center">

| Group name  | Meaning                       |
|-------------|-------------------------------|
| `group_100` | Elements only in **A**        |
| `group_010` | Elements only in **B**        |
| `group_001` | Elements only in **C**        |
| `group_110` | Elements in **A ∩ B** (not C) |
| `group_101` | Elements in **A ∩ C** (not B) |
| `group_011` | Elements in **B ∩ C** (not A) |
| `group_111` | Elements in **A ∩ B ∩ C**     |

</div>

#### Retrieve one particular overlap group

Each overlap group can be accessed directly by name for downstream
analyses, including motif enrichment, transcription factor (TF)
enrichment, annotation of peaks to nearby genes, functional enrichment
or visualization.

For example, to extract all regions that are present in **A ∩ B ∩ C**:

``` r
# Extract elements in group_111 (present in all three sets: MED1_Dex_chr7, BRD4_Dex_chr7, GR_Dex_chr7)
regions_in_all_sets <- groups[["group_111"]]

# Display the elements
regions_in_all_sets
#> GRanges object with 243 ranges and 1 metadata column:
#>         seqnames              ranges strand | intersect_category
#>            <Rle>           <IRanges>  <Rle> |        <character>
#>     [1]     chr7     1156721-1157555      * |                111
#>     [2]     chr7     1520256-1521263      * |                111
#>     [3]     chr7     2309811-2310529      * |                111
#>     [4]     chr7     3027924-3028466      * |                111
#>     [5]     chr7     3436651-3437214      * |                111
#>     ...      ...                 ...    ... .                ...
#>   [239]     chr7 158431413-158433728      * |                111
#>   [240]     chr7 158818200-158819318      * |                111
#>   [241]     chr7 158821076-158821876      * |                111
#>   [242]     chr7 158863108-158864616      * |                111
#>   [243]     chr7 159015311-159016245      * |                111
#>   -------
#>   seqinfo: 24 sequences from an unspecified genome; no seqlengths
```

## Citation

If you use gVenn in your research, please cite:

> Tav C, Droit A. gVenn: an R package for proportional Venn diagrams of
> genomic regions and gene set overlaps. *NAR Genomics and Bioinformatics*,
> 2026, 8(4), lqag152. <https://doi.org/10.1093/nargab/lqag152>

```bibtex
@article{gVenn,
  title = {{gVenn}: an {R} package for proportional {Venn} diagrams of genomic regions and gene set overlaps},
  author = {Tav, Christophe and Droit, Arnaud},
  journal = {NAR Genomics and Bioinformatics},
  year = {2026},
  volume = {8},
  number = {4},
  pages = {lqag152},
  doi = {10.1093/nargab/lqag152}
}
```

## Contributing

Pull requests are welcome. If you find a bug, have a suggestion, or want
to add a feature, please open an issue first to discuss what you would
like to change.
