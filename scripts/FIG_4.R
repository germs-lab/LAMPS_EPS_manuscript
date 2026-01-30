# ==============================================================================
# Figure 4: Phylogenetic Trees and Cross-Study Presence of Aggregate-Correlated ASVs
# Purpose: Compare presence of aggregate-correlated bacterial and AMF ASVs
#          across three studies (LAMPS 2022, LAMPS 2018, Energy Farm)
# ==============================================================================

# Load required libraries
library(phyloseq)
library(tidyverse)
library(msa)
library(phangorn)
library(cowplot)
library(here)

here()

# Source helper functions
source(here("scripts", "helper_functions.R"))

# ==============================================================================
# Panel A: Bacterial ASVs - Phylogenetic Tree and Cross-Study Presence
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
               color = "Phylum") + 
  theme(legend.position = "left",
        plot.margin = margin(5, 0, 5, 5))

# Extract tip order and colors for consistent plotting
plot_data <- p$data
tip_order <- plot_data$OTU[order(plot_data$y)]
tip_order <- tip_order[!is.na(tip_order)]

colors <- ggplot_build(p)$data[[6]]
colors <- colors %>%
  filter(!is.na(label)) %>%
  select(label, colour) %>%
  distinct()

# Create boxplots of relative abundance for each study

# LAMPS 2022
lamps_22_16S_df <- psmelt(lamps_22_16S)
lamps_22_16S_plot <- lamps_22_16S_df %>%
  group_by(Sample) %>%
  mutate(TotalAbundance = sum(Abundance)) %>%
  ungroup() %>%
  mutate(RelAbund = Abundance / TotalAbundance) %>%
  filter(OTU %in% WSA_corr_16S_ASVs,
         Treatment == "Miscanthus") %>%
  mutate(OTU = factor(OTU, levels = tip_order))

p1 <- ggplot(lamps_22_16S_plot, aes(x = OTU, y = RelAbund, color = Phylum)) +
  geom_boxplot() +
  ylim(0, 0.02) + 
  coord_flip() +
  theme_bw() +
  ylab("Relative Abundance") +
  ggtitle("LAMPS 2022 16S") +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        legend.position = "none")

# Energy Farm
ef_16S_df <- psmelt(ef_16S_physeq)
ef_16S_plot <- ef_16S_df %>%
  group_by(Sample) %>%
  mutate(TotalAbundance = sum(Abundance)) %>%
  ungroup() %>%
  mutate(RelAbund = Abundance / TotalAbundance) %>%
  filter(OTU %in% ef_corr_taxa$ASV_EF) %>%
  left_join(ef_corr_taxa, by = c("OTU" = "ASV_EF")) %>%
  select(ASV_LAMPS_22, RelAbund, phylum)

# Add missing ASVs
missing_ASVs <- setdiff(WSA_corr_16S_ASVs, ef_16S_plot$ASV_LAMPS_22)
missing_df <- data.frame(
  ASV_LAMPS_22 = missing_ASVs,
  RelAbund = rep(NA, length(missing_ASVs)),
  phylum = rep(NA, length(missing_ASVs))
)
ef_16S_plot <- rbind(ef_16S_plot, missing_df) %>%
  mutate(ASV_LAMPS_22 = factor(ASV_LAMPS_22, levels = tip_order))

p2 <- ggplot(ef_16S_plot, aes(x = ASV_LAMPS_22, y = RelAbund, color = phylum)) +
  geom_boxplot() +
  ylim(0, 0.02) + 
  coord_flip() +
  theme_bw() +
  ylab("Relative Abundance") +
  ggtitle("Energy Farm 16S") +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        legend.position = "none")

# LAMPS 2018
lamps_2018_16S_physeq <- transform_sample_counts(lamps_2018_16S_physeq, 
                                                 function(x) x / sum(x))
lamps_18_corr_taxa <- lamps_18_corr_taxa %>%
  filter(ASV_LAMPS_22 %in% WSA_corr_16S_ASVs)

lamps_2018_16S_subset <- prune_taxa(lamps_18_corr_taxa$ASV_LAMPS_18, 
                                    lamps_2018_16S_physeq)
lamps_18_df <- psmelt(lamps_2018_16S_subset)
lamps_18_plot <- lamps_18_df %>%
  left_join(lamps_18_corr_taxa, by = c("OTU" = "ASV_LAMPS_18")) %>%
  select(ASV_LAMPS_22, Abundance, phylum)

# Add missing ASVs
missing_ASVs <- setdiff(WSA_corr_16S_ASVs, lamps_18_plot$ASV_LAMPS_22)
missing_df <- data.frame(
  ASV_LAMPS_22 = missing_ASVs,
  Abundance = rep(NA, length(missing_ASVs)),
  phylum = rep(NA, length(missing_ASVs))
)
lamps_18_plot <- rbind(lamps_18_plot, missing_df) %>%
  mutate(ASV_LAMPS_22 = factor(ASV_LAMPS_22, levels = tip_order))

p3 <- ggplot(lamps_18_plot, aes(x = ASV_LAMPS_22, y = Abundance, color = phylum)) +
  geom_boxplot() +
  ylim(0, 0.02) + 
  coord_flip() +
  theme_bw() +
  ylab("Relative Abundance") +
  ggtitle("LAMPS 2018 16S") +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        legend.position = "none")

# Create presence/absence heatmap
lamps_22_16S_pa <- lamps_22_16S_df %>%
  filter(Treatment == "Miscanthus",
         OTU %in% WSA_corr_16S_ASVs) %>%
  group_by(OTU) %>%
  summarise(PA = ifelse(any(Abundance > 0), 1, 0),
            .groups = "drop") %>%
  dplyr::rename(ASV = OTU) %>%
  mutate(Study = "LAMPS 2022")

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

lamps_18_16S_pa <- lamps_18_df %>%
  filter(crop == "M", 
         OTU %in% lamps_18_corr_taxa$ASV_LAMPS_18) %>%
  group_by(OTU) %>%
  summarise(PA = ifelse(any(Abundance > 0), 1, 0),
            .groups = "drop") %>%
  left_join(lamps_18_corr_taxa, by = c("OTU" = "ASV_LAMPS_18")) %>%
  select(ASV_LAMPS_22, PA) %>%
  dplyr::rename(ASV = ASV_LAMPS_22) %>%
  mutate(Study = "LAMPS 2018")

# Combine and add missing ASVs
combined_pa_16S <- bind_rows(lamps_22_16S_pa, ef_16S_pa, lamps_18_16S_pa)

all_studies <- c("LAMPS 2022", "Energy Farm", "LAMPS 2018")
missing_rows <- expand.grid(
  ASV = setdiff(WSA_corr_16S_ASVs, combined_pa_16S$ASV),
  Study = all_studies,
  PA = 0,
  stringsAsFactors = FALSE
)

combined_pa_16S <- rbind(combined_pa_16S, missing_rows) %>%
  left_join(colors, by = c("ASV" = "label")) %>%
  mutate(ASV = factor(ASV, levels = tip_order))

# Create presence/absence heatmap
pa_16S <- ggplot(combined_pa_16S, aes(x = Study, y = ASV, fill = colour)) +
  geom_tile(color = "black", linewidth = 0) +
  scale_fill_identity() +
  coord_fixed() +
  theme_bw() +
  theme(legend.position = "none",
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.y = element_blank(), 
        axis.text.x = element_text(angle = 90, hjust = 1),
        plot.margin = margin(5, 5, 5, 0),
        panel.grid.major = element_blank())

# Combine bacterial panels
c2 <- plot_grid(p, p2, p3, p1,
                rel_widths = c(0.5, 0.16, 0.16, 0.16),
                nrow = 1)

c3 <- plot_grid(p, pa_16S, 
                ncol = 2,
                align = "h",
                axis = "tb",
                rel_widths = c(0.9, 0.1))

# ==============================================================================
# Panel B: AMF - Phylogenetic Tree and Cross-Study Presence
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
               color = "Genus") + 
  scale_color_manual(values = c("Glomus" = "#a6cee3",
                                "Unclassified Glomerales" = "#b15928")) + 
  theme(legend.position = "left",
        margins = margin(5, 5, 5, 5),
        axis.text = element_text(size = 12))

# Extract tip order and colors
plot_data <- a$data
tip_order <- plot_data$OTU[order(plot_data$y)]
tip_order <- tip_order[!is.na(tip_order)]

colors <- ggplot_build(a)$data[[6]]
colors <- colors %>%
  filter(!is.na(label)) %>%
  select(label, colour) %>%
  distinct()

# Create boxplots of relative abundance for each study

# LAMPS 2022
lamps_22_amf_df <- psmelt(lamps_22_amf)
lamps_22_amf_plot <- lamps_22_amf_df %>%
  group_by(Sample) %>%
  mutate(TotalAbundance = sum(Abundance)) %>%
  ungroup() %>%
  mutate(RelAbund = Abundance / TotalAbundance) %>%
  filter(OTU %in% WSA_corr_amf_ASVs) %>%
  mutate(OTU = factor(OTU, levels = tip_order),
         Genus = ifelse(is.na(Genus), "Unclassified Glomerales", Genus))

a1 <- ggplot(lamps_22_amf_plot, aes(x = OTU, y = RelAbund, color = Genus)) +
  geom_boxplot() +
  coord_flip() +
  scale_color_manual(values = c("g__Glomus" = "#a6cee3",
                                "Unclassified Glomerales" = "#b15928")) +
  ylab("Relative Abundance") +
  ggtitle("LAMPS 2022 AMF") +
  theme_bw() + 
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        legend.position = "none")

# Energy Farm
ef_amf_df <- psmelt(ef_AMF_physeq)
ef_amf_plot <- ef_amf_df %>%
  group_by(Sample) %>%
  mutate(TotalAbundance = sum(Abundance)) %>%
  ungroup() %>%
  mutate(RelAbund = Abundance / TotalAbundance) %>%
  filter(OTU %in% ef_corr_taxa$ASV_EF) %>%
  left_join(ef_corr_taxa, by = c("OTU" = "ASV_EF")) %>%
  select(ASV_LAMPS_22, RelAbund, genus)

# Add missing ASVs
missing_ASVs <- setdiff(WSA_corr_amf_ASVs, ef_amf_plot$ASV_LAMPS_22)
missing_df <- data.frame(
  ASV_LAMPS_22 = missing_ASVs,
  RelAbund = rep(NA, length(missing_ASVs)),
  genus = rep(NA, length(missing_ASVs))
)
ef_amf_plot <- rbind(ef_amf_plot, missing_df) %>%
  mutate(ASV_LAMPS_22 = factor(ASV_LAMPS_22, levels = tip_order))

a2 <- ggplot(ef_amf_plot, aes(x = ASV_LAMPS_22, y = RelAbund, color = genus)) +
  geom_boxplot() +
  coord_flip() +
  ylim(0, 0.5) +
  scale_color_manual(values = c("g__Glomus" = "#a6cee3",
                                "Unclassified Glomerales" = "#b15928")) +
  theme_bw() +
  ylab("Relative Abundance") +
  ggtitle("Energy Farm AMF") +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        legend.position = "none")

# Create presence/absence heatmap
lamps_22_amf_pa <- lamps_22_amf_df %>%
  filter(Treatment == "Miscanthus",
         OTU %in% WSA_corr_amf_ASVs) %>%
  group_by(OTU) %>%
  summarise(PA = ifelse(any(Abundance > 0), 1, 0),
            .groups = "drop") %>%
  dplyr::rename(ASV = OTU) %>%
  mutate(Study = "LAMPS 2022")

ef_amf_pa <- ef_amf_df %>%
  filter(crop == "MXG",
         OTU %in% ef_corr_taxa$ASV_EF) %>%
  group_by(OTU) %>%
  summarise(PA = ifelse(any(Abundance > 0), 1, 0),
            .groups = "drop") %>%
  left_join(ef_corr_taxa, by = c("OTU" = "ASV_EF")) %>%
  select(ASV_LAMPS_22, PA) %>%
  dplyr::rename(ASV = ASV_LAMPS_22) %>%
  mutate(Study = "Energy Farm")

# Combine and add missing ASVs
combined_pa_amf <- bind_rows(lamps_22_amf_pa, ef_amf_pa)

all_studies <- c("LAMPS 2022", "Energy Farm")
missing_rows <- expand.grid(
  ASV = setdiff(WSA_corr_amf_ASVs, combined_pa_amf$ASV),
  Study = all_studies,
  PA = 0,
  stringsAsFactors = FALSE
)

combined_pa_amf <- rbind(combined_pa_amf, missing_rows) %>%
  left_join(colors, by = c("ASV" = "label")) %>%
  mutate(fill_color = ifelse(PA == 1, colour, "white"),
         ASV = factor(ASV, levels = tip_order))

# Create presence/absence heatmap
pa_amf <- ggplot(combined_pa_amf, aes(x = Study, y = ASV, fill = fill_color)) +
  geom_tile(color = "black", linewidth = 0) +
  scale_fill_identity() +
  theme_bw() +
  theme(legend.position = "none",
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.y = element_blank(), 
        axis.text.x = element_text(angle = 90, hjust = 1),
        plot.margin = margin(10, 5, 10, 0),
        panel.grid.major = element_blank())

# Combine AMF panels
c1 <- plot_grid(a, a2, a1,
                rel_widths = c(0.5, 0.25, 0.25),
                nrow = 1)

c4 <- plot_grid(a, pa_amf, 
                ncol = 2,
                align = "h",
                axis = "tb",
                rel_widths = c(0.9, 0.1))

# ==============================================================================
# Combine all panels into final figure
# ==============================================================================

fig4 <- plot_grid(c3, c4,
                  align = "h",
                  ncol = 1,
                  labels = c("a)", "b)"),
                  rel_heights = c(4, 1))

# Display figure
print(fig4)