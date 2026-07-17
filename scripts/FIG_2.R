# ==============================================================================
# Figure 2: Bacterial ASVs - Log2 Fold Change and Phylogenetic Analysis
# Purpose: Compare enrichment of aggregate-correlated bacterial ASVs in 
#          perennial vs annual systems and visualize phylogenetic relationships
# ==============================================================================

# SETUP: Load required libraries ----

library(tidyverse)
library(phyloseq)
library(readxl)
library(msa)
library(phangorn)
library(cowplot)
library(here)

here()

# Source helper functions
source(here("scripts", "helper_functions.R"))

# ==============================================================================
# Panel A: Bacterial ASVs - Log2 Fold Change (Perennial vs Annual) ----
# ==============================================================================

# Load phyloseq object and filter for ASVs present at all sites
ps <- readRDS(here("data", "LAMPS_EPS_16S.rds"))
sig_asvs_all_sites <- read_csv(here("data", "WSA_correlated_3_sites.csv"))

# Prepare data for log fold change analysis
ps_df <- psmelt(ps)

# Calculate relative abundances
ps_df <- ps_df %>%
  group_by(Sample_id) %>%
  mutate(Relative_Abundance = Abundance / sum(Abundance)) %>%
  ungroup()

# Extract taxonomy information
taxa <- as.data.frame(tax_table(ps))
taxa <- taxa %>%
  tibble::rownames_to_column("rowname")

# Assign taxonomic labels at lowest known level
ps_df <- ps_df %>%
  mutate(
    last_known_assignment = case_when(
      !is.na(Genus) ~ Genus,
      !is.na(Family) ~ Family,
      !is.na(Order) ~ Order,
      !is.na(Class) ~ Class,
      !is.na(Phylum) ~ Phylum,
      !is.na(Kingdom) ~ Kingdom,
      TRUE ~ "Unassigned"
    ),
    last_known_level = case_when(
      !is.na(Genus) ~ "Genus", 
      !is.na(Family) ~ "Family",
      !is.na(Order) ~ "Order",
      !is.na(Class) ~ "Class",
      !is.na(Phylum) ~ "Phylum",
      !is.na(Kingdom) ~ "Kingdom",
      TRUE ~ "Unassigned"
    )
  )

# Calculate mean relative abundance by system (Annual vs Perennial)
lfc_all <- ps_df %>%
  filter(OTU %in% sig_asvs_all_sites$OTU) %>%
  mutate(System = case_when(
    Treatment == "Maize" ~ "Annual",
    Treatment %in% c("Grass", "Miscanthus") ~ "Perennial"
  )) %>%
  group_by(OTU, last_known_assignment, Site, Phylum, System) %>%
  summarise(Relative_Abundance = mean(Relative_Abundance, na.rm = TRUE),
            .groups = "drop") %>%
  pivot_wider(names_from = System,
              values_from = Relative_Abundance,
              values_fn = mean,
              values_fill = 0)

# Calculate log2 fold change with pseudocount
pseudocount <- 1e-6

lfc_all_plot <- lfc_all %>%
  mutate(log2_fold_change = log2((Perennial + pseudocount) / (Annual + pseudocount))) %>%
  group_by(OTU) %>%
  summarise(mean_log2_fold_change = mean(log2_fold_change, na.rm = TRUE),
            se_log2_fold_change = sd(log2_fold_change, na.rm = TRUE) / sqrt(n()),
            Phylum = dplyr::first(Phylum),
            .groups = "drop")

# Order ASVs by fold change and add enrichment direction
lfc_all_plot <- lfc_all_plot %>%
  arrange(mean_log2_fold_change) %>%
  mutate(OTU = factor(OTU, levels = unique(OTU)),
         sign = case_when(
           mean_log2_fold_change > 0 ~ "positive",
           mean_log2_fold_change <= 0 ~ "negative"
         ))

# Create log fold change plot for bacteria
bac_lfc <- lfc_all_plot %>%
  ggplot(aes(x = OTU, y = mean_log2_fold_change)) + 
  geom_col(aes(fill = sign)) +
  coord_flip() +
  scale_fill_manual(values = c("positive" = "#a6cee3",
                               "negative" = "#fdc086"),
                    guide = "none") +
  scale_x_discrete(expand = c(0, 0)) +  # Remove axis expansion for alignment
  labs(x = NULL,
       y = "Mean Log2 Fold Change (Mxg + Turf vs. Maize)") +
  theme_bw() +
  theme(legend.position = c(0.8, 0.3),
        legend.background = element_rect(fill = "white", color = "gray50"),
        text = element_text(size = 18),
      axis.text.y = element_text(size = 9))

# Show plot
print(bac_lfc)

# ==============================================================================
# Panel B: Bacterial ASVs - Presence/Absence Heatmaps Across Sites ----
# ==============================================================================
# Maize heatmap
maize_heatmap <- ps_df %>%
  filter(OTU %in% sig_asvs_all_sites$OTU) %>%
  filter(Treatment == "Maize") %>%
  group_by(Site, OTU) %>%
  summarise(Presence = ifelse(mean(Relative_Abundance) > 0, 1, 0),
            .groups = 'drop') %>%
  mutate(OTU = factor(OTU, levels = levels(lfc_all_plot$OTU))) %>%
  ggplot(aes(x = OTU, y = Site, fill = factor(Presence))) +
  geom_tile(color = "black", linewidth = 0.5) +
  scale_fill_manual(values = c("0" = "white", "1" = "#d95f02"),
                    guide = "none") +
  scale_y_discrete(limits = c("Northwest", "Central", "Southeast"),
                   labels = c("Northwest" = "N", "Central" = "C", "Southeast" = "S")) +
  scale_x_discrete(drop = FALSE, expand = c(0, 0)) +
  coord_flip() +
  theme_bw() +
  labs(title = "Maize") +
  theme(axis.title = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_text(angle = 0, size = 11, vjust = 0.5),
        plot.title = element_text(hjust = 0.5, size = 12),
        panel.grid = element_blank(),
        plot.margin = margin(5, 2, 5, 0),
        aspect.ratio = length(levels(lfc_all_plot$OTU)) / 3)

# Miscanthus heatmap
mxg_heatmap <- ps_df %>%
  filter(OTU %in% sig_asvs_all_sites$OTU) %>%
  filter(Treatment == "Miscanthus") %>%
  group_by(Site, OTU) %>%
  summarise(Presence = ifelse(mean(Relative_Abundance) > 0, 1, 0),
            .groups = 'drop') %>%
  mutate(OTU = factor(OTU, levels = levels(lfc_all_plot$OTU))) %>%
  ggplot(aes(x = OTU, y = Site, fill = factor(Presence))) +
  geom_tile(color = "black", linewidth = 0.5) +
  scale_fill_manual(values = c("0" = "white", "1" = "#7570b3"),
                    guide = "none") +
  scale_y_discrete(limits = c("Northwest", "Central", "Southeast"),
                   labels = c("Northwest" = "N", "Central" = "C", "Southeast" = "S")) +
  scale_x_discrete(drop = FALSE, expand = c(0, 0)) +
  coord_flip() +
  theme_bw() +
  labs(title = "Mxg") +
  theme(axis.title = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_text(angle = 0 , size = 11, vjust = 0.5),
        plot.title = element_text(hjust = 0.5, size = 12),
        panel.grid = element_blank(),
        plot.margin = margin(5, 2, 5, 0),
        aspect.ratio = length(levels(lfc_all_plot$OTU)) / 3)

# Turfgrass heatmap
grass_heatmap <- ps_df %>%
  filter(OTU %in% sig_asvs_all_sites$OTU) %>%
  filter(Treatment == "Grass") %>%
  group_by(Site, OTU) %>%
  summarise(Presence = ifelse(mean(Relative_Abundance) > 0, 1, 0),
            .groups = 'drop') %>%
  mutate(OTU = factor(OTU, levels = levels(lfc_all_plot$OTU))) %>%
  ggplot(aes(x = OTU, y = Site, fill = factor(Presence))) +
  geom_tile(color = "black", linewidth = 0.5) +
  scale_fill_manual(values = c("0" = "white", "1" = "#1b9e77"),
                    guide = "none") +
  scale_y_discrete(limits = c("Northwest", "Central", "Southeast"),
                   labels = c("Northwest" = "N", "Central" = "C", "Southeast" = "S")) +
  scale_x_discrete(drop = FALSE, expand = c(0, 0)) +
  coord_flip() +
  theme_bw() +
  labs(title = "Turf") +
  theme(axis.title = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_text(angle = 0, size = 11, vjust = 0.5),
        plot.title = element_text(hjust = 0.5, size = 12),
        panel.grid = element_blank(),
        plot.margin = margin(5, 2, 5, 0),
      aspect.ratio = length(levels(lfc_all_plot$OTU)) / 3)

# Combine the three heatmaps side by side
site_heatmaps <- plot_grid(maize_heatmap, mxg_heatmap, grass_heatmap,
                           ncol = 3,
                           align = "v",
                           axis = "lr")

# ==============================================================================
# Panel C: Bacterial ASVs - Phylogenetic Tree ----
# ==============================================================================

# Load data
lamps_22_16S <- readRDS(here("data", "LAMPS_EPS_16S.rds"))
load(here("data", "ef_16S_physeq.rda"))
load(here("data", "lamps_2018_16S_physeq.rda"))
WSA_corr_16S <- read_csv(here("data", "WSA_correlated_3_sites.csv"))

# Extract sequences for matching
lamps_22_16S_seq <- as.character(refseq(lamps_22_16S))
ef_16S_seq <- as.character(refseq(ef_16S_physeq))
lamps_18_16S_seq <- as.character(refseq(lamps_2018_16S_physeq))

names_lamps_22 <- taxa_names(lamps_22_16S)
names_ef <- taxa_names(ef_16S_physeq)
names_lamps_18 <- taxa_names(lamps_2018_16S_physeq)

# Match Energy Farm sequences to LAMPS 2022
matches_ef <- lapply(seq_along(ef_16S_seq), function(i) {
  matched_idx <- which(grepl(ef_16S_seq[i], lamps_22_16S_seq, fixed = TRUE))
  
  if (length(matched_idx) > 0) {
    data.frame(
      ASV_EF = names_ef[i],
      ASV_LAMPS_22 = names_lamps_22[matched_idx],
      ef_seq_length = nchar(ef_16S_seq[i]),
      lamps_22_seq_length = nchar(lamps_22_16S_seq[matched_idx])
    )
  }
})

match_df_ef <- do.call(rbind, matches_ef[!sapply(matches_ef, is.null)])

ef_corr_taxa <- match_df_ef %>%
  filter(ASV_LAMPS_22 %in% WSA_corr_16S$OTU) %>%
  select(ASV_EF, ASV_LAMPS_22)

# Match LAMPS 2018 sequences to LAMPS 2022
matches_18 <- lapply(seq_along(lamps_18_16S_seq), function(i) {
  matched_idx <- which(grepl(lamps_18_16S_seq[i], lamps_22_16S_seq, fixed = TRUE))
  
  if (length(matched_idx) > 0) {
    data.frame(
      ASV_LAMPS_18 = names_lamps_18[i],
      ASV_LAMPS_22 = names_lamps_22[matched_idx],
      lamps_18_seq_length = nchar(lamps_18_16S_seq[i]),
      lamps_22_seq_length = nchar(lamps_22_16S_seq[matched_idx])
    )
  }
})

match_df_18 <- do.call(rbind, matches_18[!sapply(matches_18, is.null)])

lamps_18_corr_taxa <- match_df_18 %>%
  filter(ASV_LAMPS_22 %in% WSA_corr_16S$OTU) %>%
  select(ASV_LAMPS_18, ASV_LAMPS_22)

# Build phylogenetic tree for bacterial ASVs
WSA_corr_16S_ASVs <- unique(WSA_corr_16S$OTU)

# Remove problematic ASVs (ASV4726 and ASV3615)
WSA_corr_16S_ASVs <- WSA_corr_16S_ASVs[!WSA_corr_16S_ASVs %in% c("ASV4726", "ASV3615")]

# Perform multiple sequence alignment
seqs_subset_16S <- refseq(lamps_22_16S)[WSA_corr_16S_ASVs]
msa_16S <- msa(seqs_subset_16S, method = "ClustalW", type = "dna", order = "input")

# Build phylogenetic tree using maximum likelihood
phang_align_16S <- as.phyDat(msa_16S, type = "DNA")
dm_16S <- dist.ml(phang_align_16S)
nj_16S <- NJ(dm_16S)
fit_16S <- pml(nj_16S, data = phang_align_16S)
fitGTR_16S <- update(fit_16S, k = 4, inv = 0.2)

set.seed(123)
fitGTR_16S <- optim.pml(fitGTR_16S, 
                        model = "GTR", 
                        optInv = TRUE, 
                        optGamma = TRUE,
                        rearrangement = "stochastic", 
                        control = pml.control(trace = 0))

# Create phyloseq object with tree
lamps_22_16S_subset <- prune_taxa(WSA_corr_16S_ASVs, lamps_22_16S)
lamps_22_16S_subset <- update_phylum_names(lamps_22_16S_subset)
phy_tree(lamps_22_16S_subset) <- fitGTR_16S$tree

# Plot phylogenetic tree
p <- plot_tree(lamps_22_16S_subset, 
               label.tips = "taxa_names", 
               ladderize = TRUE, 
               color = "Phylum",
               nodelabf = nodeplotblank) + 
  theme(legend.position = "left",
        plot.margin = margin(5, 0, 5, 5),
      text = element_text(size = 20))

# Extract tip order and colors for consistent plotting
plot_data <- p$data
tip_order <- plot_data$OTU[order(plot_data$y)]
tip_order <- tip_order[!is.na(tip_order)]

colors <- ggplot_build(p)$data[[4]]
colors <- colors %>%
  filter(!is.na(label)) %>%
  select(label, colour) %>%
  distinct()

# ==============================================================================
# Panel D: Bacterial ASVs - Presence/Absence Across Studies ----
# ==============================================================================

# Create presence/absence heatmap for cross-study comparison
lamps_22_16S_df <- psmelt(lamps_22_16S)

lamps_22_16S_pa <- lamps_22_16S_df %>%
  filter(OTU %in% WSA_corr_16S_ASVs) %>%
  group_by(OTU) %>%
  summarise(PA = ifelse(any(Abundance > 0), 1, 0),
            .groups = "drop") %>%
  dplyr::rename(ASV = OTU) %>%
  mutate(Study = "LAMPS 2022")

ef_16S_df <- psmelt(ef_16S_physeq)
ef_16S_pa <- ef_16S_df %>%
  filter(crop == "MXG",
         OTU %in% ef_corr_taxa$ASV_EF) %>%
  group_by(OTU) %>%
  summarise(PA = ifelse(any(Abundance > 0), 1, 0),
            .groups = "drop") %>%
  left_join(ef_corr_taxa, by = c("OTU" = "ASV_EF")) %>%
  select(ASV_LAMPS_22, PA) %>%
  dplyr::rename(ASV = ASV_LAMPS_22) %>%
  mutate(Study = "Energy Farm")

lamps_2018_16S_physeq <- transform_sample_counts(lamps_2018_16S_physeq, 
                                                 function(x) x / sum(x))
lamps_18_corr_taxa <- lamps_18_corr_taxa %>%
  filter(ASV_LAMPS_22 %in% WSA_corr_16S_ASVs)

lamps_2018_16S_subset <- prune_taxa(lamps_18_corr_taxa$ASV_LAMPS_18, 
                                    lamps_2018_16S_physeq)
lamps_18_df <- psmelt(lamps_2018_16S_subset)
lamps_18_pa <- lamps_18_df %>%
  left_join(lamps_18_corr_taxa, by = c("OTU" = "ASV_LAMPS_18")) %>%
  group_by(ASV_LAMPS_22) %>%
  summarise(PA = ifelse(any(Abundance > 0), 1, 0),
            .groups = "drop") %>%
  dplyr::rename(ASV = ASV_LAMPS_22) %>%
  mutate(Study = "LAMPS 2018")

# Combine and add missing ASVs
combined_pa <- bind_rows(lamps_22_16S_pa, ef_16S_pa, lamps_18_pa)

all_studies <- c("LAMPS 2022", "Energy Farm", "LAMPS 2018")
missing_rows <- expand.grid(
  ASV = setdiff(WSA_corr_16S_ASVs, combined_pa$ASV),
  Study = all_studies,
  PA = 0,
  stringsAsFactors = FALSE
)

combined_pa <- rbind(combined_pa, missing_rows) %>%
  left_join(colors, by = c("ASV" = "label")) %>%
  mutate(fill_color = ifelse(PA == 1, colour, "white"),
         ASV = factor(ASV, levels = tip_order))

# Create presence/absence heatmap
pa_16S <- ggplot(combined_pa, aes(x = Study, y = ASV, fill = fill_color)) +
  geom_tile(color = "black", linewidth = 0.5) +
  scale_fill_identity() +
  scale_x_discrete(expand = c(0, 0),
                   limits = c("LAMPS 2022", "Energy Farm", "LAMPS 2018"),
                   labels = c("LAMPS 2022" = "L22", "Energy Farm" = "EF", "LAMPS 2018" = "L18")) +
  scale_y_discrete(expand = c(0, 0)) +
  theme_bw() +
  theme(legend.position = "none",
        axis.title = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_text(angle = 90, size = 10, vjust = 0.5),
        panel.grid = element_blank(),
        plot.margin = margin(5, 5, 5, 0),
        aspect.ratio = length(levels(lfc_all_plot$OTU)) / 3)

# ==============================================================================
# Assemble Final Figure
# ==============================================================================

fig2 <- plot_grid(
  plot_grid(bac_lfc, site_heatmaps,
    ncol = 2,
    labels = c("a)", "b)"),
    rel_widths = c(1, 0.8),
    align = "hv",
    axis = "tblr"
  ),
  plot_grid(p, pa_16S,
  ncol = 2,
  labels = c("c)", "d)"),
  rel_widths = c(0.9, 0.1),
  align = "h",
  axis = "tb"),
  ncol = 1
)

print(fig2)
