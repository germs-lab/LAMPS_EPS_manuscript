# ==============================================================================
# Figure 5: Co-occurrence Network Analysis
# Purpose: Analyze bacterial-AMF, bacterial-bacterial, and AMF-AMF co-occurrence
#          networks across sites and treatments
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
source(here("scripts", "helper_functions.R"))

# ==============================================================================
# Figure 5a-c: Network Analysis Across Sites and Treatments ----
# ==============================================================================

# Define analysis parameters
sites <- c("Northwest", "Central", "Southeast")
treatments <- c("Maize", "Miscanthus", "Grass")
network_types <- c("Bacteria-AMF", "Bacteria-Bacteria", "AMF-AMF")

# Construct all networks and collect statistics
all_network_stats <- list()

# NOTE: running the code below will create an /output folder in the project 
#       directory to hold the output files of the network analysis
 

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
          correlation_cutoff = ifelse(net_type == "AMF-AMF", 0.4, 0.757),
          show_stats = FALSE    # to see network stats for each combination, use show_stats = TRUE                                        
        )
        all_network_stats[[length(all_network_stats) + 1]] <- stats
      }, error = function(e) {
        message(paste("Error processing", site, treatment, net_type, ":", e$message))
      })
    }
  }
}

# AMF-AMF networks with the three sites pooled, one per treatment. These are
# the AMF-AMF networks drawn in Figure 5c (written to output/AMF-AMF/AllSites/).
for (treatment in treatments) {
  construct_network(
    site = "AllSites",
    treatment = treatment,
    network_type = "AMF-AMF",
    min_occurrence = 2,
    correlation_cutoff = 0.4
  )
}

# ==============================================================================
# Combine Edge Files
# ==============================================================================

# Load WSA-correlated ASVs. Bacterial (16S) and AMF ASVs are numbered
# separately (both have an "ASV6", for example), so IDs are compared with the
# amplicon appended, as in the network files ("ASV6_16S", "ASV6_AMF").
corr_asvs_16S <- read_csv(here("data", "WSA_correlated_3_sites.csv"), show_col_types = FALSE)
corr_asvs_AMF <- read_csv(here("data", "WSA_correlated_AMF.csv"), show_col_types = FALSE)
corr_ids <- c(paste0(corr_asvs_16S$OTU, "_16S"),
              paste0(unique(corr_asvs_AMF$OTU), "_AMF"))

# Function to load edge attributes
load_edge_attributes <- function(site, treatment, network_type) {
  file_suffix <- ifelse(network_type == "Bacteria-AMF", "_Bacteria_AMF",
                        ifelse(network_type == "Bacteria-Bacteria", "_Bacteria_Bacteria",
                               "_AMF_AMF"))
  
  file_path <- here("output", network_type, site, paste0(
                      treatment, "_gephi_edge_attribute", file_suffix, ".csv"))
  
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
mark_aggregate_correlated <- function(edge_df) {
  edge_df %>%
    mutate(category = ifelse(Source %in% corr_ids | Target %in% corr_ids, "Y", "N"))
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
  
  file_path <- here("output", network_type, site, paste0(
                      treatment, "_gephi_node_attribute", file_suffix, ".csv"))
  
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
combined_node_data <- combined_node_data %>%
  mutate(
    ASV = str_extract(Id, "^[^_]+"),
    amplicon = sub(".*(.{3})$", "\\1", Id),
    WSA_correlated = ifelse(Id %in% corr_ids, "Yes", "No")
  )

# Set factor levels
combined_node_data$Site <- factor(combined_node_data$Site, 
                                  levels = c("Northwest", "Central", "Southeast"))
combined_node_data$Treatment <- factor(combined_node_data$Treatment, 
                                       levels = c("Maize", "Miscanthus", "Grass"))

write.csv(combined_node_data, here("output", "combined_node_data.csv"), row.names = FALSE)

# ==============================================================================
# Prepare ASV Presence Data ----
# ==============================================================================
# Load soil metadata
soil_data <- read_csv(here("data", "LAMPS_EPS_metadata.csv"), show_col_types = FALSE)
soil_data <- soil_data %>%
  dplyr::rename(Sample_id = `Sample_I.D.`)

ps_16S <- readRDS(here("data", "LAMPS_EPS_16S.rds"))
ps_AMF <- readRDS(here("data", "LAMPS_EPS_AMF.rds"))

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

# Plots used to build the networks. Networks that include AMF use the plots with
# AMF data (one Northwest Miscanthus plot, A43M4, has none).
get_plots <- function(physeq) {
  data.frame(sample_data(physeq)) %>%
    select(Sample_id, Site, Treatment) %>%
    remove_rownames()
}
plots_16S <- get_plots(ps_16S)
plots_AMF <- get_plots(ps_AMF)

# Count aggregate-correlated links in each plot
bac_bac_links <- calc_links_per_plot(combined_bac_bac, df_combined, plots_16S, soil_data)
bac_amf_links <- calc_links_per_plot(combined_bac_amf, df_combined, plots_AMF, soil_data)
amf_amf_links <- calc_links_per_plot(combined_amf_amf, df_combined, plots_AMF, soil_data)

# ==============================================================================
# Generate Figure 5d-f: Barplots of Network Links by Treatment ----
# ==============================================================================

b1 <- plot_treatment_barplot(bac_bac_links)
b2 <- plot_treatment_barplot(bac_amf_links)
b3 <- plot_treatment_barplot(amf_amf_links)

# ==============================================================================
# Generate Figure 5a-c: Network Drawings ----
# ==============================================================================
# Each panel shows the networks from all three sites for one treatment.
#   a) Bacteria-Bacteria: aggregate-correlated bacterial ASVs (teal).
#   b) Bacteria-AMF: ASVs linked to an aggregate-correlated ASV, leaving out
#      bacteria that are not aggregate-correlated themselves. Teal =
#      aggregate-correlated bacteria, brown = aggregate-correlated AMF,
#      tan = other AMF.
#   c) AMF-AMF (sites pooled): all AMF ASVs. Brown = aggregate-correlated
#      AMF, tan = other AMF.
# Layouts use a fixed random seed, so the drawings are the same on every run.

net_bac_bac <- plot_network_row("Bacteria-Bacteria", sites, corr_ids)
net_bac_amf <- plot_network_row("Bacteria-AMF", sites, corr_ids)
net_amf_amf <- plot_network_row("AMF-AMF", "AllSites", corr_ids)

# ==============================================================================
# Assemble Figure 5 ----
# ==============================================================================
# Left: a grid of networks (rows = network type, columns = treatment).
# Right: barplots of network links per sample (d-f).

assemble_fig5 <- function(network_rows, bar_plots,
                          row_labels = c("Bacteria-\nBacteria", "Bacteria-\nAMF", "AMF-\nAMF"),
                          col_labels = c("Maize", "Miscanthus", "Turfgrass")) {
  # Grid positions, as fractions of the figure width and height
  x_left <- 0.034                    # left edge of the grid
  x_label <- 0.112                   # right edge of the row-label column
  x_right <- 0.724                   # right edge of the grid
  col_w <- (x_right - x_label) / 3   # width of one treatment column
  header <- c(0.922, 0.977)          # bottom and top of the header row
  rows <- list(c(0.640, 0.922), c(0.330, 0.612), c(0.021, 0.302))
  bar_x <- c(0.753, 0.989)

  p <- ggdraw()

  # Header row
  p <- p +
    annotate("rect", xmin = x_left, xmax = x_right, ymin = header[1], ymax = header[2],
             fill = NA, colour = "black", linewidth = 0.6) +
    annotate("segment", x = x_label + col_w * (0:2), xend = x_label + col_w * (0:2),
             y = header[1], yend = header[2], linewidth = 0.6)
  for (j in seq_along(col_labels)) {
    p <- p + draw_label(col_labels[j], x = x_label + col_w * (j - 0.5), y = mean(header),
                        fontface = "bold", size = 16)
  }

  for (i in seq_along(rows)) {
    y <- rows[[i]]
    h <- diff(y)
    top <- if (i == 1) header[1] else y[2]

    # Box around the row, with a line after the row label
    p <- p +
      annotate("rect", xmin = x_left, xmax = x_right, ymin = y[1], ymax = top,
               fill = NA, colour = "black", linewidth = 0.6) +
      annotate("segment", x = x_label, xend = x_label, y = y[1], yend = top,
               linewidth = 0.6) +
      draw_label(row_labels[i], x = (x_left + x_label) / 2, y = mean(y),
                 fontface = "bold", size = 13, lineheight = 0.9) +
      draw_label(paste0(letters[i], ")"), x = 0.004, y = y[2] - 0.03,
                 hjust = 0, fontface = "bold", size = 16)

    # Networks
    for (j in seq_along(network_rows[[i]])) {
      p <- p + draw_plot(network_rows[[i]][[j]],
                         x = x_label + col_w * (j - 1), y = y[1] + 0.03 * h,
                         width = col_w, height = 0.94 * h)
    }

    # Barplot, with a box around it
    bar <- bar_plots[[i]] +
      theme(plot.background = element_rect(colour = "black", linewidth = 0.8),
            plot.margin = margin(8, 8, 4, 4))
    p <- p +
      draw_plot(bar, x = bar_x[1], y = y[1], width = diff(bar_x), height = h) +
      draw_label(paste0(letters[i + 3], ")"), x = 0.731, y = y[2] - 0.03,
                 hjust = 0, fontface = "bold", size = 16)
  }
  p
}

fig5 <- assemble_fig5(
  network_rows = list(net_bac_bac, net_bac_amf, net_amf_amf),
  bar_plots = list(b1, b2, b3)
)

# Display figure 5
if (interactive()) print(fig5)

# Save figure 5 (output/ is created by construct_network())
ggsave(here("output", "FIG_5.pdf"), fig5, width = 15, height = 8.1)
