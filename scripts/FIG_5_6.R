# ==============================================================================
# Figures 5 & 6: Co-occurrence Network Analysis and WSA Correlations
# Purpose: Analyze bacterial-AMF, bacterial-bacterial, and AMF-AMF co-occurrence
#          networks across sites and treatments, then correlate network 
#          complexity with water stable aggregates
# ==============================================================================

# Load required libraries
library(phyloseq)
library(tidyverse)
library(igraph)
library(brainGraph)
library(bipartite)
library(rstatix)
library(multcompView)
library(here)
library(ggpubr)
library(cowplot)

here()

# Source helper functions
source("scripts/helper_functions.R")

# ==============================================================================
# Figure 5: Network Analysis Across Sites and Treatments
# ==============================================================================

# Define analysis parameters
sites <- c("Northwest", "Central", "Southeast")
treatments <- c("Maize", "Miscanthus", "Grass")
network_types <- c("Bacteria-AMF", "Bacteria-Bacteria", "AMF-AMF")

# Construct all networks and collect statistics
all_network_stats <- list()

# NOTE: running the code below will create an /output folder in the project 
#       directory to hold the output files of the network analysis
# NOTE: to see network stats for each combination, use show_stats = TRUE 

for (net_type in network_types) {
  for (site in sites) {
    for (treatment in treatments) {
      # Skip specific combinations where samples were lost
      if (net_type == "AMF-AMF" && site == "Northwest" && treatment == "Grass") {
        next
      }
      
      tryCatch({
        stats <- construct_network(
          site = site,
          treatment = treatment,
          network_type = net_type,
          min_occurrence = 2,
          correlation_cutoff = ifelse(net_type == "AMF-AMF", 0.4, 0.757)
        )
        all_network_stats[[length(all_network_stats) + 1]] <- stats
      }, error = function(e) {
        message(paste("Error processing", site, treatment, net_type, ":", e$message))
      })
    }
  }
}

# ==============================================================================
# Combine Edge Files for FIG_6 Analysis
# ==============================================================================

# Load WSA-correlated ASVs
corr_asvs_16S <- read_csv("data/WSA_correlated_3_sites.csv", show_col_types = FALSE)
corr_asvs_AMF <- read_csv("data/WSA_correlated_AMF.csv", show_col_types = FALSE)
corr_asvs_all <- c(corr_asvs_16S$OTU, corr_asvs_AMF$OTU)

# Function to load edge attributes
load_edge_attributes <- function(site, treatment, network_type) {
  file_suffix <- ifelse(network_type == "Bacteria-AMF", "_Bacteria_AMF",
                        ifelse(network_type == "Bacteria-Bacteria", "_Bacteria_Bacteria",
                               "_AMF_AMF"))
  
  file_path <- paste0("output/", network_type, "/", site, "/",
                      treatment, "_gephi_edge_attribute", file_suffix, ".csv")
  
  if (file.exists(file_path)) {
    data <- read_csv(file_path, show_col_types = FALSE)
    data$Site <- site
    data$Treatment <- treatment
    return(data)
  }
  return(NULL)
}

# Load and combine all edge files by network type
all_bac_bac_edges <- list()
all_bac_amf_edges <- list()
all_amf_amf_edges <- list()

for (site in sites) {
  for (treatment in treatments) {
    # Bacteria-Bacteria edges
    bac_bac <- load_edge_attributes(site, treatment, "Bacteria-Bacteria")
    if (!is.null(bac_bac)) {
      all_bac_bac_edges[[length(all_bac_bac_edges) + 1]] <- bac_bac
    }
    
    # Bacteria-AMF edges
    bac_amf <- load_edge_attributes(site, treatment, "Bacteria-AMF")
    if (!is.null(bac_amf)) {
      all_bac_amf_edges[[length(all_bac_amf_edges) + 1]] <- bac_amf
    }
    
    # AMF-AMF edges
    amf_amf <- load_edge_attributes(site, treatment, "AMF-AMF")
    if (!is.null(amf_amf)) {
      all_amf_amf_edges[[length(all_amf_amf_edges) + 1]] <- amf_amf
    }
  }
}

# Combine edge files
combined_bac_bac <- bind_rows(all_bac_bac_edges)
combined_bac_amf <- bind_rows(all_bac_amf_edges)
combined_amf_amf <- bind_rows(all_amf_amf_edges)

# Add category column indicating if edge involves WSA-correlated ASVs
# Extract ASV IDs from Source and Target (remove amplicon suffix)
mark_aggregate_correlated <- function(edge_df) {
  edge_df %>%
    mutate(
      Source_ASV = str_extract(Source, "^[^_]+"),
      Target_ASV = str_extract(Target, "^[^_]+"),
      category = ifelse(Source_ASV %in% corr_asvs_all | Target_ASV %in% corr_asvs_all, "Y", "N")
    ) %>%
    select(-Source_ASV, -Target_ASV)
}

combined_bac_bac <- mark_aggregate_correlated(combined_bac_bac)
combined_bac_amf <- mark_aggregate_correlated(combined_bac_amf)
combined_amf_amf <- mark_aggregate_correlated(combined_amf_amf)

# ==============================================================================
# Load and Combine Node Attributes for Analysis
# ==============================================================================

# Function to load node attributes
load_node_attributes <- function(site, treatment, network_type) {
  file_suffix <- ifelse(network_type == "Bacteria-AMF", "_Bacteria_AMF",
                        ifelse(network_type == "Bacteria-Bacteria", "_Bacteria_Bacteria",
                               "_AMF_AMF"))
  
  file_path <- paste0("output/", network_type, "/", site, "/",
                      treatment, "_gephi_node_attribute", file_suffix, ".csv")
  
  if (file.exists(file_path)) {
    data <- read_csv(file_path, show_col_types = FALSE)
    data$Site <- site
    data$Treatment <- treatment
    data$Network_Type <- network_type
    return(data)
  }
  return(NULL)
}

# Load all node attributes
all_node_data <- list()

for (net_type in network_types) {
  for (site in sites) {
    for (treatment in treatments) {
      node_data <- load_node_attributes(site, treatment, net_type)
      if (!is.null(node_data)) {
        all_node_data[[length(all_node_data) + 1]] <- node_data
      }
    }
  }
}

combined_node_data <- bind_rows(all_node_data)

# Add WSA-correlated ASV information
corr_asvs_16S <- read_csv("data/WSA_correlated_3_sites.csv", show_col_types = FALSE)
corr_asvs_AMF <- read_csv("data/WSA_correlated_AMF.csv", show_col_types = FALSE)
corr_asvs_all <- c(corr_asvs_16S$OTU, corr_asvs_AMF$OTU)

combined_node_data <- combined_node_data %>%
  mutate(
    ASV = str_extract(Id, "^[^_]+"),
    amplicon = sub(".*(.{3})$", "\\1", Id),
    WSA_correlated = ifelse(ASV %in% corr_asvs_all, "Yes", "No")
  )

# Set factor levels
combined_node_data$Site <- factor(combined_node_data$Site, 
                                  levels = c("Northwest", "Central", "Southeast"))
combined_node_data$Treatment <- factor(combined_node_data$Treatment, 
                                       levels = c("Maize", "Miscanthus", "Grass"))

# ==============================================================================
# Prepare ASV Presence Data
# ==============================================================================
# Load soil metadata
soil_data <- read_csv("data/LAMPS_EPS_metadata.csv", show_col_types = FALSE)
soil_data <- soil_data %>%
  rename(Sample_id = Sample_I.D.)

ps_16S <- readRDS("data/LAMPS_EPS_16S.rds")
ps_AMF <- readRDS("data/LAMPS_EPS_AMF.rds")

df_16S <- psmelt(ps_16S)
df_AMF <- psmelt(ps_AMF)

# Filter for nonzero Abundance and label
df_16S_nz <- df_16S %>%
  filter(Abundance > 0) %>%
  mutate(amplicon = "16S") %>%
  mutate(ASV = paste(OTU, amplicon, sep = "_"))

df_AMF_nz <- df_AMF %>%
  filter(Abundance > 0) %>%
  mutate(amplicon = "AMF") %>%
  mutate(ASV = paste(OTU, amplicon, sep = "_"))

# Combine data frames
df_combined <- bind_rows(df_16S_nz, df_AMF_nz) %>%
  select(Site, Treatment, Sample_id, OTU, amplicon, ASV, WSA)

# Calculate for aggregate-correlated edges
bac_bac_links <- calc_incomplete_links(combined_bac_bac, df_combined, soil_data)
bac_amf_links <- calc_incomplete_links(combined_bac_amf, df_combined, soil_data)
amf_amf_links <- calc_incomplete_links(combined_amf_amf, df_combined, soil_data)

# ==============================================================================
# Generate Figure 5: Barplots of Network Links by Treatment
# ==============================================================================

b1 <- plot_treatment_barplot(bac_bac_links)
b2 <- plot_treatment_barplot(bac_amf_links)
b3 <- plot_treatment_barplot(amf_amf_links)

fig5 <- plot_grid(b1, b2, b3, ncol = 1, align = "v")

# Display figure 5
print(fig5)

# ==============================================================================
# Figure 6: Network Links vs WSA with Power Law Fits
# ==============================================================================

# Generate plots with linear regression
p2 <- plot_links_linear(bac_amf_links)
p3 <- plot_links_linear(amf_amf_links)
p2n <- p2 + theme(legend.position = "none") 
p3n <- p3 + theme(legend.position = "none")

# Generate plots with power law fit
pow1 <- plot_links_wsa(bac_bac_links)
pow2 <- plot_links_wsa(bac_amf_links)
pow3 <- plot_links_wsa(amf_amf_links)

pow1n <- pow1 + theme(legend.position = "none")

# Extract legend from one plot
pow_leg <- get_legend(
  pow1 + theme(legend.position = "right",
               legend.title = element_text(size=10),
               legend.text = element_text(size=9))
)

# Arrange plots with legend
fig6 <- plot_grid(
  plot_grid(pow1n, p2n, p3n, labels = c("a)", "b)", "c)"),
            ncol = 1, align = "v"),
  pow_leg,
  ncol = 2,
  rel_widths = c(1, 0.2)
)

print(fig6)


# troubleshooting


bac_bac_links$`WSA_%` <- as.numeric(bac_bac_links$`WSA_%`)
bac_bac_links$WSA <- bac_bac_links$`WSA_%`


bac_bac_links$n_links <- as.numeric(bac_bac_links$n_links)

stats::nls(WSA ~ a * n_links^b, 
    data = as.data.frame(bac_bac_links), 
    start = list(a = 50, b = 0.5))


sum(!is.finite(bac_bac_links$`WSA_%`))
sum(!is.finite(bac_bac_links$n_links))

