# ==============================================================================
# Figure 3: Log2 Fold Change and Presence/Absence of Aggregate-Correlated ASVs
# Purpose: Compare enrichment of aggregate-correlated ASVs in perennial vs 
#          annual systems and visualize their presence across sites
# ==============================================================================

# Load required libraries
library(tidyverse)
library(phyloseq)
library(readxl)
library(pheatmap)
library(here)

here()

# ==============================================================================
# Panel A: Bacterial ASVs - Log2 Fold Change (Perennial vs Annual)
# ==============================================================================

# Load phyloseq object and filter for ASVs present at all sites
ps <- readRDS("data/LAMPS_EPS_16S.rds")
sig_asvs_all_sites <- read_csv("data/WSA_correlated_3_sites.csv")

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
            Phylum = first(Phylum),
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
  labs(x = "ASV",
       y = "Mean Log2 Fold Change (Perennial vs. Annual)") +
  theme_bw() +
  theme(legend.position = c(0.8, 0.3),
        legend.background = element_rect(fill = "white", color = "gray50"),
        text = element_text(size = 14))

# Show plot
print(bac_lfc)

# write.csv(lfc_all_plot, 
#           "data/lfc_plot_bacteria.csv", 
#           row.names = FALSE)

# ==============================================================================
# Panel B: Bacterial ASVs - Presence/Absence Heatmaps
# ==============================================================================

# Create presence/absence matrix for Miscanthus
taxa_pa_mat_mxg <- ps_df %>%
  filter(OTU %in% sig_asvs_all_sites$OTU) %>%
  filter(Treatment == "Miscanthus") %>%
  group_by(Site, OTU) %>%
  summarise(Presence = ifelse(mean(Relative_Abundance) > 0, 1, 0),
            .groups = 'drop') %>%
  pivot_wider(names_from = Site,
              values_from = Presence,
              values_fill = 0)

# Order rows to match LFC plot
taxa_pa_mat_mxg <- taxa_pa_mat_mxg %>%
  mutate(OTU = factor(OTU, levels = levels(lfc_all_plot$OTU))) %>%
  arrange(desc(OTU)) %>%
  select(OTU, Northwest, Central, Southeast)

# Prepare matrix for heatmap
rownames(taxa_pa_mat_mxg) <- taxa_pa_mat_mxg$OTU
pa_heat_mat_mxg <- taxa_pa_mat_mxg %>%
  select(-OTU) %>%
  as.matrix()

# Create Miscanthus presence/absence heatmap
pheatmap(
  mat = pa_heat_mat_mxg,
  color = c("white", "#7570b3"),
  border_color = "black",
  legend_breaks = c(0, 1),
  cluster_rows = FALSE, 
  cluster_cols = FALSE,
  show_rownames = FALSE,
  show_colnames = TRUE,
  fontsize = 10,
  fontsize_row = 8,
  angle_col = 90,
  legend = FALSE,
  cellwidth = 10,
  cellheight = 10
)

# Create presence/absence matrix for Turfgrass
taxa_pa_mat_grass <- ps_df %>%
  filter(OTU %in% sig_asvs_all_sites$OTU) %>%
  filter(Treatment == "Grass") %>%
  group_by(Site, OTU) %>%
  summarise(Presence = ifelse(mean(Relative_Abundance) > 0, 1, 0),
            .groups = 'drop') %>%
  pivot_wider(names_from = Site,
              values_from = Presence,
              values_fill = 0)

# Order rows to match LFC plot
taxa_pa_mat_grass <- taxa_pa_mat_grass %>%
  mutate(OTU = factor(OTU, levels = levels(lfc_all_plot$OTU))) %>%
  arrange(desc(OTU)) %>%
  select(OTU, Northwest, Central, Southeast)

# Prepare matrix for heatmap
rownames(taxa_pa_mat_grass) <- taxa_pa_mat_grass$OTU
pa_heat_mat_grass <- taxa_pa_mat_grass %>%
  select(-OTU) %>%
  as.matrix()

# Create Turfgrass presence/absence heatmap
pheatmap(
  mat = pa_heat_mat_grass,
  color = c("white", "#1b9e77"),
  border_color = "black",
  legend_breaks = c(0, 1),
  cluster_rows = FALSE, 
  cluster_cols = FALSE,
  show_rownames = FALSE,
  show_colnames = TRUE,
  fontsize = 10,
  fontsize_row = 8,
  angle_col = 90,
  legend = FALSE,
  cellwidth = 10,
  cellheight = 10
)

# ==============================================================================
# Panel C: AMF - Log2 Fold Change (Perennial vs Annual)
# ==============================================================================

# Load AMF phyloseq object
ps <- readRDS("data/LAMPS_EPS_AMF.rds")

# Extract OTU table and environmental data
taxa_df_all <- as.data.frame(otu_table(ps))
env_df_all <- as.data.frame(sample_data(ps))
env_df_all <- env_df_all[, c(5:37)]
combined_data_all <- cbind(taxa_df_all, env_df_all)

# Calculate Spearman correlations
cor_results_all <- Hmisc::rcorr(as.matrix(combined_data_all), type = "spearman")
cor_matrix_all <- cor_results_all$r
pval_matrix_all <- cor_results_all$P

# Extract correlations between ASVs and environmental variables
asv_names_all <- colnames(taxa_df_all)
env_names_all <- colnames(env_df_all)
cor_asv_env_all <- cor_matrix_all[asv_names_all, env_names_all]
pval_asv_env_all <- pval_matrix_all[asv_names_all, env_names_all]

# Convert to tidy format
results_all <- as.data.frame(as.table(cor_asv_env_all))
colnames(results_all) <- c("ASV", "Env_Var", "Correlation")
results_all$p_value <- as.vector(pval_asv_env_all)
results_all <- results_all %>%
  mutate(adj_p_value = p.adjust(p_value, method = "BH"))

# Filter for ASVs with strong positive correlations to aggregation metrics
sig_results <- results_all %>%
  filter(Env_Var %in% c("WSA", "MWD", "MWHC")) %>%
  filter(Correlation > 0.4) %>%
  filter(p_value < 0.1)

# Prepare AMF data
ps_df <- psmelt(ps)
sig_asvs_mxg <- ps_df %>%
  filter(OTU %in% sig_results$ASV) %>%
  filter(Abundance > 0)

# Calculate relative abundances
ps_df <- ps_df %>%
  group_by(Sample_id) %>%
  mutate(Relative_Abundance = Abundance / sum(Abundance)) %>%
  ungroup()

# Assign taxonomic labels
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

# Calculate mean relative abundance by system
lfc_all <- ps_df %>%
  filter(OTU %in% sig_asvs_mxg$OTU) %>%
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

# Calculate log2 fold change
lfc_all_plot <- lfc_all %>%
  mutate(log2_fold_change = log2((Perennial + pseudocount) / (Annual + pseudocount))) %>%
  group_by(OTU) %>%
  summarise(mean_log2_fold_change = mean(log2_fold_change, na.rm = TRUE),
            se_log2_fold_change = sd(log2_fold_change, na.rm = TRUE) / sqrt(n()),
            Phylum = first(Phylum),
            .groups = "drop")

# Order ASVs by fold change
lfc_all_plot <- lfc_all_plot %>%
  arrange(mean_log2_fold_change) %>%
  mutate(OTU = factor(OTU, levels = unique(OTU)),
         sign = case_when(
           mean_log2_fold_change > 0 ~ "positive",
           mean_log2_fold_change <= 0 ~ "negative"
         ))

# Create log fold change plot for AMF
amf_lfc <- lfc_all_plot %>%
  ggplot(aes(x = OTU, y = mean_log2_fold_change)) + 
  geom_col(aes(fill = sign)) +
  coord_flip() +
  scale_fill_manual(values = c("positive" = "#a6cee3",
                               "negative" = "#fdc086"),
                    guide = "none") +
  labs(x = "ASV",
       y = "Mean Log2 Fold Change (Perennial vs. Annual)") +
  theme_bw() +
  theme(legend.position = c(0.8, 0.3),
        legend.background = element_rect(fill = "white", color = "gray50"),
        text = element_text(size = 14))

# Show results
print(amf_lfc)

# write.csv(lfc_all_plot, 
#           "data/lfc_plot_amf.csv", 
#           row.names = FALSE)

# ==============================================================================
# Panel D: AMF - Presence/Absence Heatmaps
# ==============================================================================

# Create presence/absence matrix for Miscanthus
taxa_pa_mat_mxg <- ps_df %>%
  filter(OTU %in% sig_asvs_mxg$OTU) %>%
  filter(Treatment == "Miscanthus") %>%
  group_by(Site, OTU) %>%
  summarise(Presence = ifelse(mean(Relative_Abundance) > 0, 1, 0),
            .groups = 'drop') %>%
  pivot_wider(names_from = Site,
              values_from = Presence,
              values_fill = 0)

# Order rows to match LFC plot
taxa_pa_mat_mxg <- taxa_pa_mat_mxg %>%
  mutate(OTU = factor(OTU, levels = levels(lfc_all_plot$OTU))) %>%
  arrange(desc(OTU)) %>%
  select(OTU, Northwest, Central, Southeast)

# Prepare matrix for heatmap
rownames(taxa_pa_mat_mxg) <- taxa_pa_mat_mxg$OTU
pa_heat_mat_mxg <- taxa_pa_mat_mxg %>%
  select(-OTU) %>%
  as.matrix()

# Create Miscanthus presence/absence heatmap
pheatmap(
  mat = pa_heat_mat_mxg,
  color = c("white", "#7570b3"),
  border_color = "black",
  legend_breaks = c(0,1),
  cluster_rows = F, 
  cluster_cols = F,
  show_rownames = F,
  show_colnames = TRUE,
  fontsize = 10,
  fontsize_row = 8,
  angle_col = 90,
  legend = F,
  cellwidth = 10,
  cellheight = 10
)

# Create presence/absence matrix for Turfgrass
taxa_pa_mat_grass <- ps_df %>%
  filter(OTU %in% sig_asvs_mxg$OTU) %>%
  filter(Treatment == "Grass") %>%
  group_by(Site, OTU) %>%
  summarise(Presence = ifelse(mean(Relative_Abundance, na.rm = TRUE) > 0, 1, 0),
            .groups = 'drop') %>%
  pivot_wider(names_from = Site,
              values_from = Presence,
              values_fill = 0)

# Order rows to match LFC plot
taxa_pa_mat_grass <- taxa_pa_mat_grass %>%
  mutate(OTU = factor(OTU, levels = levels(lfc_all_plot$OTU))) %>%
  arrange(desc(OTU)) %>%
  select(OTU, Northwest, Central, Southeast)

# Prepare matrix for heatmap
rownames(taxa_pa_mat_grass) <- taxa_pa_mat_grass$OTU
pa_heat_mat_grass <- taxa_pa_mat_grass %>%
  select(-OTU) %>%
  as.matrix()

# Create Turfgrass presence/absence heatmap
pheatmap(
  mat = pa_heat_mat_grass,
  color = c("white", "#1b9e77"),
  border_color = "black",
  legend_breaks = c(0,1),
  cluster_rows = F, 
  cluster_cols = F,
  show_rownames = F,
  show_colnames = TRUE,
  fontsize = 10,
  fontsize_row = 8,
  angle_col = 90,
  legend = F,
  cellwidth = 10,
  cellheight = 10
)
