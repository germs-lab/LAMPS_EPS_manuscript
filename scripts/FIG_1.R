# ==============================================================================
# Figure 1: Distance-based Redundancy Analysis (dbRDA) plots
# Purpose: Visualize relationships between microbial communities (16S and AMF)
#          and environmental variables
# ==============================================================================

# Load required libraries
library(phyloseq)
library(tidyverse)
library(vegan)
library(cowplot)
library(here)

here()

# ==============================================================================
# Panel A: 16S Bacterial Communities (dbRDA2 vs dbRDA3) ----
# ==============================================================================

# Load phyloseq object
ps <- readRDS(here("data", "LAMPS_EPS_16S.rds"))

# Extract sample metadata and OTU table
sample_data <- data.frame(phyloseq::sample_data(ps))
otu_mat <- as(otu_table(ps), "matrix")

# Apply Hellinger transformation
otu_hel <- decostand(otu_mat, method = "hellinger")

# Run dbRDA with environmental predictors
dbrda_model <- dbrda(otu_hel ~ BD + WSA + EPS + Root_Density + Mean_WC_33kPa + MWHC_corrected,
                     distance = "bray", data = sample_data)

# Test significance of environmental variables
summary(dbrda_model)
anova.cca(dbrda_model, by = "margin")

# Extract ordination scores for axes 2 and 3
site_scores <- scores(dbrda_model, display = "sites", choices = 2:3)
env_arrows <- scores(dbrda_model, display = "bp", choices = 2:3)

# Prepare environmental variable arrows for plotting
env_df <- as.data.frame(env_arrows)
env_df$Variable <- rownames(env_df)
env_df$Variable <- recode(env_df$Variable,
                          "BD" = "BD",
                          "WSA" = "WSA",
                          "EPS" = "EPS",
                          "Root_Density" = "RD",
                          "Mean_WC_33kPa" = "GWC",
                          "MWHC_corrected" = "MWHC")

# Prepare site scores with treatment and site information
site_df <- as.data.frame(site_scores)
site_df$Sample_id <- rownames(site_df)
site_df$Treatment <- sample_data$Treatment[match(site_df$Sample_id, sample_data$Sample_id)]
site_df$Site <- sample_data$Site[match(site_df$Sample_id, sample_data$Sample_id)]

# Calculate variance explained by each axis
eig_val <- dbrda_model$CCA$eig
per_explained <- eig_val / sum(eig_val) * 100
perc <- round(per_explained, 1)
x_lab <- paste0("dbRDA2 (", perc[2], "%)")
y_lab <- paste0("dbRDA3 (", perc[3], "%)")

# Create plot for 16S data
p2 <- ggplot() + 
  geom_point(data = site_df, aes(x = dbRDA2, y = dbRDA3, color = Treatment, shape = Site),
             size = 3) + 
  geom_segment(data = env_df,
               aes(x = 0, y = 0, xend = dbRDA2, yend = dbRDA3),
               arrow = arrow(length = unit(0.1, "cm")),
               color = "black") +
  geom_text(data = env_df, 
            aes(x = dbRDA2, y = dbRDA3, label = Variable),
            color = "black",
            nudge_x = c(0, 0.05, 0.16, -0.1, 0.18, 0),
            nudge_y = c(-0.1, 0.05, 0, -0.1, -0.1, 0.05),
            size = 4) +
  xlab(x_lab) +
  ylab(y_lab) + 
  theme_bw() +
  # geom_hline(yintercept = 0, linewidth = 1, alpha = 0.5) +
  # geom_vline(xintercept = 0, linewidth = 1, alpha = 0.5) +
  scale_color_manual(values = c("Grass" = '#1b9e77', "Maize" = '#d95f02', "Miscanthus" = '#7570b3'),
                     breaks = c("Maize", "Miscanthus", "Grass"),
                     labels = c("Maize", "Miscanthus", "Turfgrass"),
                     guide = guide_legend(
                       override.aes = list(
                         shape = 22,
                         fill = c('#d95f02', '#7570b3', '#1b9e77'),
                         color = NA,
                         size = 6
                       )
                     )) + 
  scale_shape_manual(values = c("Northwest" = 17, "Central" = 16, "Southeast" = 15),
                     breaks = c("Northwest", "Central", "Southeast"))

# ==============================================================================
# Panel B: AMF Communities (dbRDA1 vs dbRDA2) ----
# ==============================================================================

# Load phyloseq object
ps <- readRDS(here("data", "LAMPS_EPS_AMF.rds"))

# Extract sample metadata and OTU table
sample_data <- data.frame(phyloseq::sample_data(ps))
otu_mat <- as(otu_table(ps), "matrix")

# Remove samples with zero reads
otu_mat <- otu_mat[rowSums(otu_mat) > 0, ]
sample_data <- sample_data[match(rownames(otu_mat), sample_data$Sample_id), ]

# Apply Hellinger transformation
otu_hel <- decostand(otu_mat, method = "hellinger")

# Run dbRDA with environmental predictors
dbrda_model <- dbrda(otu_hel ~ BD + WSA + EPS + Root_Density + Mean_WC_33kPa + MWHC_corrected,
                     distance = "bray", data = sample_data)

# Test significance of environmental variables
summary(dbrda_model)
anova.cca(dbrda_model, by = "margin")

# Extract ordination scores for axes 1 and 2
site_scores <- scores(dbrda_model, display = "sites")
env_arrows <- scores(dbrda_model, display = "bp")

# Prepare environmental variable arrows for plotting
env_df <- as.data.frame(env_arrows)
env_df$Variable <- rownames(env_df)
env_df$Variable <- recode(env_df$Variable,
                          "BD" = "BD",
                          "WSA" = "WSA",
                          "EPS" = "EPS",
                          "Root_Density" = "RD",
                          "Mean_WC_33kPa" = "GWC",
                          "MWHC_corrected" = "MWHC")

# Prepare site scores with treatment and site information
site_df <- as.data.frame(site_scores)
site_df$Sample_id <- rownames(site_df)
site_df$Treatment <- sample_data$Treatment[match(site_df$Sample_id, sample_data$Sample_id)]
site_df$Site <- sample_data$Site[match(site_df$Sample_id, sample_data$Sample_id)]

# Calculate variance explained by each axis
eig_val <- dbrda_model$CCA$eig
per_explained <- eig_val / sum(eig_val) * 100
perc <- round(per_explained, 1)
x_lab <- paste0("dbRDA1 (", perc[1], "%)")
y_lab <- paste0("dbRDA2 (", perc[2], "%)")

# Create plot for AMF data
amf_1 <- ggplot() + 
  geom_point(data = site_df, aes(x = dbRDA1, y = dbRDA2, color = Treatment, shape = Site),
             size = 3) + 
  geom_segment(data = env_df,
               aes(x = 0, y = 0, xend = dbRDA1, yend = dbRDA2),
               arrow = arrow(length = unit(0.1, "cm")),
               color = "black") +
  geom_text(data = env_df, 
            aes(x = dbRDA1, y = dbRDA2, label = Variable),
            color = "black",
            nudge_x = c(-0.15, -0.1, 0.05, 0.12, -0.15, -0.15),
            nudge_y = c(0, -0.1, 0.08, 0, -0.1, 0.1),
            size = 4) +
  xlab(x_lab) +
  ylab(y_lab) + 
  theme_bw() +
  # geom_hline(yintercept = 0, linewidth = 1, alpha = 0.5) +
  # geom_vline(xintercept = 0, linewidth = 1, alpha = 0.5) +
  scale_color_manual(values = c("Grass" = '#1b9e77', "Maize" = '#d95f02', "Miscanthus" = '#7570b3'),
                     breaks = c("Maize", "Miscanthus", "Grass"),
                     labels = c("Maize", "Miscanthus", "Turfgrass"),
                     guide = guide_legend(
                       override.aes = list(
                         shape = 22,
                         fill = c('#d95f02', '#7570b3', '#1b9e77'),
                         color = NA,
                         size = 6
                       )
                     )) + 
  scale_shape_manual(values = c("Northwest" = 17, "Central" = 16, "Southeast" = 15),
                     breaks = c("Northwest", "Central", "Southeast"))

# ==============================================================================
# Combine panels into final figure ----
# ==============================================================================

p <- plot_grid(p2 + theme(legend.position = "none"),
               amf_1 + theme(legend.position = "right"),
               rel_widths = c(1, 1.3),
               labels = c("a)", "b)"),
               ncol = 2,
               align = 'h')

# Display figure
if (interactive()) print(p)
