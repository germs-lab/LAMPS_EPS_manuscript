# ==============================================================================
# Figure 3: AMF - Log2 Fold Change and Phylogenetic Analysis
# Purpose: Compare enrichment of aggregate-correlated AMF ASVs in perennial 
#          vs annual systems and visualize phylogenetic relationships
# ==============================================================================

# Load required libraries
library(tidyverse)
library(phyloseq)
library(readxl)
library(msa)
library(phangorn)
library(cowplot)
library(here)

here()

# ==============================================================================
# Panel A: AMF - Log2 Fold Change (Perennial vs Annual) ----
# ==============================================================================

# Load AMF phyloseq object
ps <- readRDS(here("data", "LAMPS_EPS_AMF.rds"))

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
pseudocount <- 1e-6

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
            Phylum = dplyr::first(Phylum),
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
  scale_x_discrete(expand = c(0, 0)) +  # Remove axis expansion for alignment
  labs(x = NULL,  
       y = "Mean Log2 Fold Change (Mxg + Turf vs. Maize)") +
  theme_bw() +
  theme(legend.position = c(0.8, 0.3),
        legend.background = element_rect(fill = "white", color = "gray50"),
        text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title.x =  element_text(size = 17))

# Show results
if (interactive()) print(amf_lfc)

# ==============================================================================
# Panel B: AMF - Presence/Absence Heatmaps Across Sites ----
# ==============================================================================

# Maize heatmap
maize_heatmap <- ps_df %>%
  filter(OTU %in% sig_asvs_mxg$OTU) %>%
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
        axis.text.x = element_text(angle = 0, size = 20, vjust = 0.5),
        plot.title = element_text(hjust = 0.5, size = 20),
        panel.grid = element_blank(),
        plot.margin = margin(5, 2, 5, 0),
        aspect.ratio = length(levels(lfc_all_plot$OTU)) / 3)  # Square cells

# Miscanthus heatmap
mxg_heatmap <- ps_df %>%
  filter(OTU %in% sig_asvs_mxg$OTU) %>%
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
        axis.text.x = element_text(angle = 0, size = 20, vjust = 0.5),
        plot.title = element_text(hjust = 0.5, size = 20),
        panel.grid = element_blank(),
        plot.margin = margin(5, 2, 5, 0),
        aspect.ratio = length(levels(lfc_all_plot$OTU)) / 3)  # Square cells

# Turfgrass heatmap
grass_heatmap <- ps_df %>%
  filter(OTU %in% sig_asvs_mxg$OTU) %>%
  filter(Treatment == "Grass") %>%
  group_by(Site, OTU) %>%
  summarise(Presence = ifelse(mean(Relative_Abundance, na.rm = TRUE) > 0, 1, 0),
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
        axis.text.x = element_text(angle = 0, size = 20, vjust = 0.5),
        plot.title = element_text(hjust = 0.5, size = 20),
        panel.grid = element_blank(),
        plot.margin = margin(5, 2, 5, 0),
        aspect.ratio = length(levels(lfc_all_plot$OTU)) / 3)  # Square cells

# Combine the two heatmaps side by side
site_heatmaps <- plot_grid(mxg_heatmap, grass_heatmap, maize_heatmap,
                           ncol = 3,
                           align = "v",
                           axis = "lr")

# ==============================================================================
# Panel C: AMF - Phylogenetic Tree ----
# ==============================================================================

# Load data
lamps_22_amf <- readRDS(here("data", "LAMPS_EPS_AMF.rds"))
load(here("data", "ef_AMF_physeq.rda"))
WSA_corr_amf <- read_csv(here("data", "WSA_correlated_AMF.csv"))

# Extract sequences for matching
lamps_22_amf_seq <- as.character(refseq(lamps_22_amf))
ef_amf_seq <- as.character(refseq(ef_AMF_physeq))

names_lamps_22 <- taxa_names(lamps_22_amf)
names_ef <- taxa_names(ef_AMF_physeq)

# Match Energy Farm sequences to LAMPS 2022
matches_ef <- lapply(seq_along(ef_amf_seq), function(i) {
  matched_idx <- which(grepl(ef_amf_seq[i], lamps_22_amf_seq, fixed = TRUE))
  
  if (length(matched_idx) > 0) {
    data.frame(
      ASV_EF = names_ef[i],
      ASV_LAMPS_22 = names_lamps_22[matched_idx],
      ef_seq_length = nchar(ef_amf_seq[i]),
      lamps_22_seq_length = nchar(lamps_22_amf_seq[matched_idx])
    )
  }
})

match_df_ef <- do.call(rbind, matches_ef[!sapply(matches_ef, is.null)])

ef_corr_taxa <- match_df_ef %>%
  filter(ASV_LAMPS_22 %in% WSA_corr_amf$OTU) %>%
  select(ASV_EF, ASV_LAMPS_22)

# Build phylogenetic tree for AMF
WSA_corr_amf_ASVs <- unique(WSA_corr_amf$OTU)

# Perform multiple sequence alignment
amf_seqs_subset <- refseq(lamps_22_amf)[WSA_corr_amf_ASVs]
amf_msa <- msa(amf_seqs_subset, method = "ClustalW", type = "dna", order = "input")

# Build phylogenetic tree using maximum likelihood
amf_phang_align <- as.phyDat(amf_msa, type = "DNA")
amf_dm <- dist.ml(amf_phang_align)
amf_nj <- NJ(amf_dm)
amf_fit <- pml(amf_nj, data = amf_phang_align)
amf_fitGTR <- update(amf_fit, k = 4, inv = 0.2)

set.seed(456)
amf_fitGTR <- optim.pml(amf_fitGTR, 
                        model = "GTR", 
                        optInv = TRUE, 
                        optGamma = TRUE,
                        rearrangement = "stochastic", 
                        control = pml.control(trace = 0))

# Create phyloseq object with tree
lamps_22_amf_subset <- prune_taxa(WSA_corr_amf_ASVs, lamps_22_amf)
phy_tree(lamps_22_amf_subset) <- amf_fitGTR$tree

# Update genus labels
tax <- as.data.frame(tax_table(lamps_22_amf_subset))
tax$Genus[is.na(tax$Genus)] <- "Unclassified Glomerales"
tax$Genus[tax$Genus == "g__Glomus"] <- "Glomus"
tax_table(lamps_22_amf_subset) <- as.matrix(tax)

# Plot phylogenetic tree
a <- plot_tree(lamps_22_amf_subset, 
               label.tips = "taxa_names", 
               ladderize = TRUE, 
               color = "Genus",
               text.size = 8,
               nodelabf = nodeplotblank) + 
  scale_color_manual(values = c("Glomus" = "#a6cee3",
                                "Unclassified Glomerales" = "#b15928")) + 
  theme(legend.position = "bottom",
        margins = margin(5, 5, 5, 5),
        text = element_text(size = 24))

# Extract tip order and colors
plot_data <- a$data
tip_order <- plot_data$OTU[order(plot_data$y)]
tip_order <- tip_order[!is.na(tip_order)]

colors <- ggplot_build(a)$data[[4]]
colors <- colors %>%
  filter(!is.na(label)) %>%
  select(label, colour) %>%
  distinct()

# ==============================================================================
# Panel D: AMF - Presence/Absence Across Studies ----
# ==============================================================================

# Presence/absence of each ASV in each study, with one column per treatment
# sampled in that study. Treatment codes differ between studies, so each is
# recoded to the labels used in panel b.
lamps_22_amf_df <- psmelt(lamps_22_amf)
ef_amf_df <- psmelt(ef_AMF_physeq)

lamps_22_amf_pa <- lamps_22_amf_df %>%
  filter(OTU %in% WSA_corr_amf_ASVs) %>%
  mutate(Treatment = recode(Treatment, "Miscanthus" = "Mxg", "Grass" = "Turf")) %>%
  group_by(Treatment, OTU) %>%
  summarise(PA = ifelse(any(Abundance > 0), 1, 0),
            .groups = "drop") %>%
  dplyr::rename(ASV = OTU)

ef_amf_pa <- ef_amf_df %>%
  filter(OTU %in% ef_corr_taxa$ASV_EF) %>%
  mutate(Treatment = recode(crop, "MXG" = "Mxg", "ZM" = "Maize")) %>%
  left_join(ef_corr_taxa, by = c("OTU" = "ASV_EF")) %>%
  group_by(Treatment, ASV_LAMPS_22) %>%
  summarise(PA = ifelse(any(Abundance > 0), 1, 0),
            .groups = "drop") %>%
  dplyr::rename(ASV = ASV_LAMPS_22)

# Combine the studies into one heatmap. Drawing them in a single plot keeps the
# cells square and the space between studies small. ASVs not found in a study are
# filled in as absent.
study_gap <- 0.5  # Space between studies, in cell widths

study_columns <- tribble(
  ~Study, ~Treatment,
  "L22", "Mxg",
  "L22", "Maize",
  "L22", "Turf",
  "EF", "Mxg",
  "EF", "Maize"
) %>%
  mutate(Study = fct_inorder(Study),
         x = row_number() + study_gap * (as.integer(Study) - 1))

study_titles <- study_columns %>%
  group_by(Study) %>%
  summarise(x = mean(x))

combined_pa_amf <- bind_rows(list(L22 = lamps_22_amf_pa, EF = ef_amf_pa), .id = "Study") %>%
  right_join(expand_grid(study_columns, ASV = WSA_corr_amf_ASVs),
             by = c("Study", "Treatment", "ASV")) %>%
  left_join(colors, by = c("ASV" = "label")) %>%
  mutate(PA = replace_na(PA, 0),
         fill_color = ifelse(PA == 1, colour, "white"),
         ASV = factor(ASV, levels = tip_order))

# Create presence/absence heatmap, labeled like the panel b heatmaps
pa_amf <- ggplot(combined_pa_amf, aes(x = x, y = ASV, fill = fill_color)) +
  geom_tile(color = "black", linewidth = 0.5) +
  scale_fill_identity() +
  scale_x_continuous(expand = c(0, 0),
                     breaks = study_columns$x,
                     labels = study_columns$Treatment,
                     sec.axis = dup_axis(breaks = study_titles$x,
                                         labels = study_titles$Study)) +
  scale_y_discrete(expand = c(0, 0)) +
  coord_fixed(clip = "off") +  # Square cells
  theme_bw() +
  theme(legend.position = "none",
        axis.title = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.ticks.x.top = element_blank(),
        axis.text.x.bottom = element_text(angle = 90, size = 20, vjust = 0.5, hjust = 1),
        axis.text.x.top = element_text(size = 20, color = "black", margin = margin(b = 4)),
        panel.grid = element_blank(),
        panel.border = element_blank(),
        plot.margin = margin(10, 5, 10, 0))

# ==============================================================================
# Assemble Final Figure ----
# ==============================================================================

# First row: panels a and b - align plot panels, not axis text
top_row <- plot_grid(
  amf_lfc, 
  site_heatmaps,
  ncol = 2,
  labels = c("a)", "b)"),
  rel_widths = c(1, 0.8),
  align = "hv",     # Align both horizontally and vertically
  axis = "tblr"     # Align all four sides of plot panels
)

# Second row: panels c and d  
bottom_row <- plot_grid(
  a, 
  pa_amf,
  ncol = 2,
  labels = c("c)", "d)"),
  rel_widths = c(1, 0.8),
  align = "hv",
  axis = "tblr"
)

# Combine rows
fig3 <- plot_grid(
  top_row,
  bottom_row,
  ncol = 1,
  rel_heights = c(1, 1)
)

if (interactive()) print(fig3)
