# SETUP ----

library(phyloseq)
library(tidyverse)
library(ggvenn)
library(cowplot)
library(vegan)
library(multcompView)
library(here)

here()

# Figure S1 (conceptual diagram) was not made in R.

# =============================================================================
# FIG S2: Relative Abundance Plots ----
# =============================================================================

# Load data
ps_16S <- readRDS(here("data", "LAMPS_EPS_16S.rds"))
ps_AMF <- readRDS(here("data", "LAMPS_EPS_AMF.rds"))

# Treatment label mapping
trt_names <- c("Maize" = "Maize", "Miscanthus" = "Miscanthus", "Grass" = "Turfgrass")

# Bacterial colors (top 15 + Other)
bac_colors <- c("#fdb863", "#f46d43", "#4db8ff", "#fee08b", "#b2df8a", "#d8aee6",
                "#1f78b4", "#fdae61", "#1b9e77", "#ffd92f", "#e6ab02", "#66c2a5",
                "#34ebeb", "#17becf", "#e7298a", "#999999")

# Bacterial plot by site
psf_long <- ps_16S %>%
  tax_glom(taxrank = "Genus") %>%
  psmelt() %>%
  as_tibble()

top_genera_bac <- psf_long %>%
  group_by(Site, Treatment, Genus) %>%
  summarise(Total_Abundance = sum(Abundance), .groups = 'drop') %>%
  group_by(Site, Treatment) %>%
  mutate(Relative_Abundance = Total_Abundance / sum(Total_Abundance)) %>%
  group_by(Genus) %>%
  summarise(med_rel = median(Relative_Abundance)) %>%
  slice_max(med_rel, n = 15) %>%
  pull(Genus)

bac_data <- psf_long %>%
  group_by(Site, Treatment, Genus) %>%
  summarise(Total_Abundance = sum(Abundance), .groups = 'drop') %>%
  group_by(Site, Treatment) %>%
  mutate(Relative_Abundance = Total_Abundance / sum(Total_Abundance)) %>%
  mutate(Genus = ifelse(Genus %in% top_genera_bac, Genus, "Other")) %>%
  group_by(Site, Treatment, Genus) %>%
  summarise(Relative_Abundance = sum(Relative_Abundance), .groups = 'drop')

genus_order <- bac_data %>%
  group_by(Genus) %>%
  summarise(Total = sum(Relative_Abundance)) %>%
  arrange(Total) %>%
  pull(Genus)

bac_data$Genus <- factor(bac_data$Genus, levels = genus_order)

bac_gen <- ggplot(bac_data, aes(x = Site, y = Relative_Abundance, fill = Genus)) +
  geom_bar(stat = "identity") +
  facet_wrap(~factor(Treatment, levels = c("Maize", "Miscanthus", "Grass")),
             labeller = as_labeller(trt_names)) +
  theme_minimal() +
  labs(y = "Relative Abundance") +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        text = element_text(size = 16),
        panel.grid = element_blank(),
        legend.position = "none") +
  scale_fill_manual(values = bac_colors)

top_genera_bac_trt <- psf_long %>%
  group_by(Treatment, Genus) %>%
  summarise(Total_Abundance = sum(Abundance), .groups = 'drop') %>%
  group_by(Treatment) %>%
  mutate(Relative_Abundance = Total_Abundance / sum(Total_Abundance)) %>%
  group_by(Genus) %>%
  summarise(med_rel = median(Relative_Abundance)) %>%
  slice_max(med_rel, n = 15) %>%
  pull(Genus)

bac_data_trt <- psf_long %>%
  group_by(Treatment, Genus) %>%
  summarise(Total_Abundance = sum(Abundance), .groups = 'drop') %>%
  group_by(Treatment) %>%
  mutate(Relative_Abundance = Total_Abundance / sum(Total_Abundance)) %>%
  mutate(Genus = ifelse(Genus %in% top_genera_bac_trt, Genus, "Other")) %>%
  group_by(Treatment, Genus) %>%
  summarise(Relative_Abundance = sum(Relative_Abundance), .groups = 'drop')

genus_order_trt <- bac_data_trt %>%
  group_by(Genus) %>%
  summarise(Total = sum(Relative_Abundance)) %>%
  arrange(Total) %>%
  pull(Genus)

bac_data_trt$Genus <- factor(bac_data_trt$Genus, levels = genus_order_trt)

bac_gen_trt <- ggplot(bac_data_trt, aes(x = 1, y = Relative_Abundance, fill = Genus)) +
  geom_bar(stat = "identity", color = NA) +
  facet_wrap(~factor(Treatment, levels = c("Maize", "Miscanthus", "Grass")),
             nrow = 1, labeller = as_labeller(trt_names)) +
  theme_minimal() +
  labs(x = NULL, y = "Relative Abundance") +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        text = element_text(size = 16),
        panel.grid = element_blank(),
        axis.title.y = element_blank()) +
  scale_fill_manual(values = bac_colors) +
  coord_cartesian(ylim = c(0.50, 1.0)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.52, ymax = 0.525,
           fill = "black", alpha = 0.5) +
  annotate("text", x = Inf, y = 0.49, label = "Other below",
           hjust = 1.1, vjust = -0.2, size = 4)

# AMF plot by site
amf_colors <- c("#6baed6", "#cab2d6", "#fdbf6f", "#b15928", "#fb9a99",
                "#33a02c", "#a6cee3")

psm_filt <- prune_samples(sample_sums(ps_AMF) > 0, ps_AMF)

psm_long <- psm_filt %>%
  tax_glom("Genus") %>%
  psmelt() %>%
  as_tibble()

amf_data <- psm_long %>%
  group_by(Site, Treatment, Genus) %>%
  summarise(Total_Abundance = sum(Abundance), .groups = 'drop') %>%
  group_by(Site, Treatment) %>%
  mutate(Relative_Abundance = Total_Abundance / sum(Total_Abundance)) %>%
  mutate(Genus = str_remove(Genus, "^g__"))

genus_order_amf <- amf_data %>%
  group_by(Genus) %>%
  summarise(Total = sum(Relative_Abundance)) %>%
  arrange(Total) %>%
  pull(Genus)

amf_data$Genus <- factor(amf_data$Genus, levels = genus_order_amf)

amf <- ggplot(amf_data, aes(x = Site, y = Relative_Abundance, fill = Genus)) +
  geom_bar(stat = "identity") +
  facet_wrap(~factor(Treatment, levels = c("Maize", "Miscanthus", "Grass")),
             labeller = as_labeller(trt_names)) +
  theme_minimal() +
  labs(y = "Relative Abundance") +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        text = element_text(size = 16),
        panel.grid = element_blank(),
        legend.position = "none") +
  scale_x_discrete(limits = c("Northwest", "Central", "Southeast")) +
  scale_fill_manual(values = amf_colors)

# AMF plot by treatment (collapsed)
amf_data_trt <- psm_long %>%
  group_by(Treatment, Genus) %>%
  summarise(Total_Abundance = sum(Abundance), .groups = 'drop') %>%
  group_by(Treatment) %>%
  mutate(Relative_Abundance = Total_Abundance / sum(Total_Abundance)) %>%
  mutate(Genus = str_remove(Genus, "^g__"))

genus_order_amf_trt <- amf_data_trt %>%
  group_by(Genus) %>%
  summarise(Total = sum(Relative_Abundance)) %>%
  arrange(Total) %>%
  pull(Genus)

amf_data_trt$Genus <- factor(amf_data_trt$Genus, levels = genus_order_amf_trt)

amf_gen_trt <- ggplot(amf_data_trt, aes(x = 1, y = Relative_Abundance, fill = Genus)) +
  geom_bar(stat = "identity") +
  facet_wrap(~factor(Treatment, levels = c("Maize", "Miscanthus", "Grass")),
             nrow = 1, labeller = as_labeller(trt_names)) +
  theme_minimal() +
  labs(x = NULL, y = "Relative Abundance") +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        text = element_text(size = 16),
        panel.grid = element_blank(),
        axis.title.y = element_blank()) +
  scale_fill_manual(values = amf_colors) +
  coord_cartesian(ylim = c(0.52, 1.0)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.54, ymax = 0.545,
           fill = "black", alpha = 0.5) +
  annotate("text", x = Inf, y = 0.51, label = "Glomus below",
           hjust = 1.1, vjust = -0.2, size = 4)

# Combine panels
combined_plot <- plot_grid(bac_gen, bac_gen_trt, amf, amf_gen_trt,
                           labels = c("a)", "b)", "c)", "d)"))
if (interactive()) print(combined_plot)


# =============================================================================
# FIG S3: Venn Diagrams of ASVs by Treatment ----
# =============================================================================

# Function to create ASV lists for Venn diagram
get_asv_lists <- function(ps) {
  ps %>%
    otu_table() %>%
    as.data.frame() %>%
    {if(taxa_are_rows(ps)) t(.) else .} %>%
    as.data.frame() %>%
    mutate(sample = rownames(.)) %>%
    pivot_longer(-sample, names_to = "ASV", values_to = "abundance") %>%
    filter(abundance > 0) %>%
    left_join(data.frame(sample_data(ps)) %>% mutate(sample = rownames(.)), by = "sample") %>%
    group_by(Treatment) %>%
    summarise(ASVs = list(unique(ASV))) %>%
    mutate(Treatment = str_replace(Treatment, "Grass", "Turfgrass")) %>%
    deframe()
}

# Create Venn diagrams
venn_colors <- c("#1b9e77", "#d95f02", "#7570b3")
venn_16S <- ggvenn(get_asv_lists(ps_16S), show_percentage = FALSE, fill_color = venn_colors)
venn_amf <- ggvenn(get_asv_lists(ps_AMF), show_percentage = FALSE, fill_color = venn_colors)

# Combine and display
venn_plot <- plot_grid(venn_16S, venn_amf, labels = c("a)", "b)"))
if (interactive()) print(venn_plot)
