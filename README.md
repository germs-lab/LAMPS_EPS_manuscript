# LAMPS soil aggregation x microbiome analysis

R scripts and associated data to generate figures, tables, and network analyses for the paper "Could microbes be the architects of improved soil structure under *Miscanthus* × *giganteus*?" submitted to *Microbiology Spectrum*.

This project spun out of an investigation of soil physical/chemical properties, including extracellular polymeric subtances (EPS), and the bacterial/AMF communities at the LAMPS experimental sites, hence the 'LAMPS_EPS' abbreviation.

## Repository structure

- `data/` — preprocessed R objects and metadata (RDS / RDA / CSV)  
- `scripts/` — analysis and figure-generation scripts (R)
  - `FIG_1.R`, `FIG_2.R`, `FIG_3.R`, `FIG_4.R`, `FIG_5.R` — figure scripts
  - `SUPP_FIGS.R` — supplementary figures
  - `TABLES.R` — table scripts
  - `helper_functions.R` — shared functions
- `output/` — will be created by running scripts, to generate figures, tables, and files from network analyses

## Setup and Requirements
 
This project uses R (tested on version 4.6.0). To set up dependencies:

### Option 1: Using renv (recommended — pins exact package versions)

1. Clone the repo
```bash
   git clone https://github.com/yourusername/yourrepo.git
   cd yourrepo
```

2. Open R in the project directory and restore the environment
```r
   renv::restore()
```

This installs the exact package versions used for the analysis, as recorded in `renv.lock`.

### Option 2: Installing packages manually

Most packages are on CRAN; `phyloseq` and `msa` are on Bioconductor.

```r
install.packages(c(
  "tidyverse", "vegan", "cowplot", "here", "readxl", "phangorn",
  "rstatix", "ggpubr", "Hmisc", "igraph", "brainGraph", "bipartite",
  "multcompView", "ggvenn", "emmeans", "gt"
))

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("phyloseq", "msa"))
```

Note: this installs current package versions, not the exact versions the analysis was run with. If results differ from what's reported, use Option 1 instead.
