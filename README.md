# MIBS-App

A Shiny app for exploring Multiwell Incidence-based sequencing (MIBS) BCR
datasets. It reads the `sulk1` dataset shipped with the
[MIBS](https://github.com/victoraLab/MIBS) package.

The code dates from 2020-21 (the git history starts in April 2020) and was
recovered in November 2026.

## Screenshots

All four use the bundled `sulk1` dataset with the default filters: at least 5
reads per sequence, clones spanning at least 1 clone-well, in-mouse clones
collapsed.

### Levenshtein distance from a pattern

CDR3 amino-acid Levenshtein distance from `CAREGFAYW`, all 20,649 clones
pooled, y-axis as ratio:

![Levenshtein distance distribution, all clones pooled](img/01-levenshtein-all.png)

The same plot with "Plot group" set to `TISSUE` (MLN, naive, PP):

![Levenshtein distance distribution split by tissue](img/02-levenshtein-by-tissue.png)

### Boxplot and Dunn test

Same split with the table format set to "Plain", then "Run Kruskal-Wallis" for
the pairwise Dunn comparisons (Benjamini-Hochberg adjusted):

![Boxplot of Levenshtein distance by tissue and the Dunn test table](img/03-boxplot-dunn.png)

### Alignment tab

100 random sequences aligned with Clustal Omega, then "Predict clonality" with
the pattern `WGQG` and 8 amino acids of lookahead. 77 of the 100 sequences
contain the pattern; the 23 that do not fall into 23 clones. The bar plot
compares the number of distinct junction amino-acid sequences ("Truth") with
the number of distinct windows the pattern recovers ("Sequenced"). The sample
is random, so the numbers change from run to run, and the default pattern
`GTGTGT` matches nothing in the amino-acid alignment, so change it before
predicting.

![Alignment tab with sequence logo, clonality prediction and missed clones](img/04-alignment.png)

## What it does

**Levenshtein tab**

- Filters: minimum reads per sequence, minimum number of clone-wells a clone
  spans, collapse in-mouse clones, V gene.
- CDR3 amino-acid Levenshtein distance from a chosen pattern (default
  `CAREGFAYW`), plotted as counts or ratio and split by any suitable column.
- Plain or histogram table (Excel download), boxplots, and a Dunn
  (Kruskal-Wallis) multiple-comparison test.
- Plot download as SVG.

**Alignment tab**

- A random sample of sequences, optionally filtered by V and J gene, is
  translated and aligned with Clustal Omega and shown in an interactive
  viewer (`msaR`).
- Nucleotide pattern search with an amino-acid lookahead, and a clonality
  prediction that reports the sequences the pattern missed.

## Requirements

- R >= 4.3 (developed against 4.5).
- **MIBS >= 0.0.0.9004.** Older versions fail on R >= 4.3 and do not import
  `stringdist`; the app stops at start-up with install instructions if the
  version is too old.

  ```r
  remotes::install_github("victoraLab/MIBS")
  ```

- CRAN: `shiny`, `shinythemes`, `bslib`, `plotly`, `DT`, `ggplot2`,
  `stringdist`, `FSA`, `tidyr`, `dplyr`, `htmlwidgets`, `msaR`, `bios2mds`,
  `openxlsx`, `ggpubr`, `ape`, `scales`.
- Bioconductor: `Biostrings`, `msa`.

## Run

```r
shiny::runApp("path/to/MIBS-App")
```

## Known issues

- The database selector offers only `sulk1`; the upload box is commented out.

## License

MIT, see [LICENSE](LICENSE).
