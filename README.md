# LAMPS soil aggregation x microbiome analysis

R scripts and associated data to generate figures, tables, and network analyses for the paper (insert paper details here).

## Repository structure

- `data/` — preprocessed R objects and metadata (RDS / RDA / CSV)  
- `scripts/` — analysis and figure-generation scripts (R)
  - `FIG_1.R`, `FIG_2.R`, `FIG_3.R`, `FIG_4.R`, `FIG_5_6.R` — figure scripts
  - `SUPP_FIGS.R` — supplementary figures
  - `TABLES.R` — table scripts
  - `helper_functions.R` — shared functions
- `output/` — will be created by running scripts, to generate figures, tables, and files from network analyses

## Requirements

- R >= 4.0 (tested on R 4.4.x)
- Recommended packages:
  - Bioconductor: `phyloseq`
  - CRAN: `tidyverse` (or `dplyr`, `tidyr`, `readr`), `here`, `igraph`, `vegan`, `Hmisc`, `ggraph`, `tidygraph`, `cowplot`, `ggpubr`, `rstatix`, `msa`, `readxl`, `phangorn`, `brainGraph`, `bipartite`, `multcompView`, `ggvenn`, `gt`

## Quick setup (run in R)

```r
# Install dependencies (run once)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("phyloseq")
install.packages(c("tidyverse", "igraph", "vegan", "Hmisc", "ggraph", "tidygraph", "here", "cowplot", "ggpubr", "rstatix", "msa", "readxl", "phangorn", "brainGraph", "bipartite", "multcompView", "ggvenn", "gt"))
```