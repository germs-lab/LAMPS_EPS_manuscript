# LAMPS soil aggregation x microbiome analysis

R scripts and associated data to generate figures, tables, and network analyses for the paper "Could microbes be the architects of improved soil structure under *Miscanthus* × *giganteus*?" submitted to *Microbiology Spectrum*.

This project spun out of an investigation of soil physical/chemical properties, including extracellular polymeric substances (EPS), and the bacterial/AMF communities at the LAMPS experimental sites, hence the 'LAMPS_EPS' abbreviation.

## Repository structure

- `data/` — preprocessed R objects and metadata (RDS / RDA / CSV)
  - `LAMPS_EPS_16S.rds`, `LAMPS_EPS_AMF.rds` — phyloseq objects for bacteria (16S) and AMF from the LAMPS sites
  - `LAMPS_EPS_metadata.csv` — sample metadata and soil measurements
  - `WSA_correlated_3_sites.csv`, `WSA_correlated_AMF.csv` — ASVs correlated with soil aggregation
  - `SUPP_correlation.csv` — correlation coefficients of those ASVs (16S and AMF), used in `TABLES.R`
  - `ef_16S_physeq.rda`, `ef_AMF_physeq.rda`, `lamps_2018_16S_physeq.rda` — comparison datasets (Energy Farm, LAMPS 2018)
- `scripts/` — analysis and figure-generation scripts (R)
  - `FIG_1.R` — dbRDA of bacterial and AMF communities against soil variables
  - `FIG_2.R`, `FIG_3.R` — log2 fold change and phylogeny of aggregate-correlated bacterial and AMF ASVs
  - `FIG_4.R` — relative abundance of aggregate-correlated ASVs by site and treatment
  - `FIG_5.R` — co-occurrence networks (bacteria–AMF, bacteria–bacteria, AMF–AMF): builds the networks, draws them in R (igraph and ggplot2, with a ForceAtlas2 layout written in base R), and saves the figure to `output/FIG_5.pdf`
  - `SUPP_FIGS.R` — supplementary Figures S2 and S3 (Figure S1, a conceptual diagram, was not made in R)
  - `TABLES.R` — manuscript tables
  - `helper_functions.R` — shared functions
- `output/` — created when the scripts run: network files and tables (not tracked in git)

## Running the analysis

Open R in the repository root (paths are resolved with `here`). Each figure script can be run on its own and draws its figure. No software outside R is needed: the network drawings in Figure 5 are made in R, with a fixed random seed so they come out the same on every run. Figures are drawn on screen only in an interactive session (e.g. RStudio). With `Rscript`, `FIG_5.R` still saves `output/FIG_5.pdf`; the other figure scripts run but do not save their figures. Run `FIG_5.R` before `TABLES.R`: the network table reads `output/combined_node_data.csv`, which `FIG_5.R` writes.

## Setup and Requirements
 
This project uses R (tested on version 4.6.0). To set up dependencies:

### Option 1: Using renv (recommended — pins exact package versions)

1. Clone the repo
```bash
   git clone https://github.com/germs-lab/LAMPS_EPS_manuscript.git
   cd LAMPS_EPS_manuscript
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
