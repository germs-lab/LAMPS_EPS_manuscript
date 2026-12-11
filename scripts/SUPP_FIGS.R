# SETUP ----

library(phyloseq)
library(tidyverse)
library(ggvenn)
library(cowplot)
library(ggpubr)
library(vegan)
library(multcompView)
library(here)

here()

# =============================================================================
# FIG S1: Water-Stable Aggregates ----
# =============================================================================

wsa_data <- read_csv(here("data", "LAMPS_EPS_metadata.csv"), show_col_types = FALSE) %>%
  select(Sample_I.D., Site, Treatment, `WSA_%`) %>%
    mutate(Treatment = str_replace(Treatment, "Grass", "Turfgrass"))

# Set factor levels for plotting
wsa_data$Site <- factor(wsa_data$Site, 
                         levels = c("Northwest", "Central", "Southeast"))
wsa_data$Treatment <- factor(wsa_data$Treatment, 
                              levels = c("Maize", "Miscanthus", "Turfgrass"))

# Calculate significance for each site
sites <- c("Northwest", "Central", "Southeast")
all_comps <- list(c("Maize", "Miscanthus"), 
                  c("Maize", "Turfgrass"), 
                  c("Miscanthus", "Turfgrass"))

sig_comps_list <- lapply(sites, function(site) {
  site_data <- wsa_data[wsa_data$Site == site, ]
  p_vals <- c(
    t.test(site_data$`WSA_%`[site_data$Treatment == "Maize"],
           site_data$`WSA_%`[site_data$Treatment == "Miscanthus"])$p.value,
    t.test(site_data$`WSA_%`[site_data$Treatment == "Maize"],
           site_data$`WSA_%`[site_data$Treatment == "Turfgrass"])$p.value,
    t.test(site_data$`WSA_%`[site_data$Treatment == "Miscanthus"],
           site_data$`WSA_%`[site_data$Treatment == "Turfgrass"])$p.value
  )
  p_adj <- p.adjust(p_vals, method = "BH")
  all_comps[p_adj < 0.05]
})

wsa_plot <- ggplot(wsa_data, aes(x = Treatment, y = `WSA_%`, fill = Treatment)) +
  geom_boxplot(alpha = 0.5, outliers = FALSE) +
  geom_jitter(aes(color = Treatment), width = 0.2, alpha = 0.7, size = 4) +
  facet_wrap(~Site) +
  scale_fill_manual(values = c("Maize" = "#d95f02", 
                               "Miscanthus" = "#7570b3", 
                               "Turfgrass" = "#1b9e77")) + 
  scale_color_manual(values = c("Maize" = "#d95f02", 
                                "Miscanthus" = "#7570b3", 
                                "Turfgrass" = "#1b9e77")) +
  xlab("Plant Cover") +
  ylab("Water-Stable Aggregates (%)") +
  labs(fill = "Plant Cover", color = "Plant Cover") +
  theme_bw() +
  theme(text = element_text(size = 16),
        axis.text.x = element_text(angle = 45, hjust = 1))

for (i in seq_along(sites)) {
  if (length(sig_comps_list[[i]]) > 0) {
    wsa_plot <- wsa_plot + 
      stat_compare_means(
        data = wsa_data[wsa_data$Site == sites[i], ],
        comparisons = sig_comps_list[[i]],
        method = "t.test",
        label = "p.signif",
        size = 5,
        fontface = "bold")
  }
}

if (interactive()) print(wsa_plot)

# =============================================================================
# FIG S3: Relative Abundance Plots ----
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

# Combine and save
combined_plot <- plot_grid(bac_gen, bac_gen_trt, amf, amf_gen_trt,
                           labels = c("a)", "b)", "c)", "d)"))
if (interactive()) print(combined_plot)


# =============================================================================
# FIG S4: Venn Diagrams of ASVs by Treatment ----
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

# =============================================================================
# FIG S5: qPCR plots ----
# =============================================================================

# read in data
qpcr_data <- read_csv(here("data", "LAMPS_EPS_metadata.csv"), show_col_types = FALSE) %>%
  select(Sample_I.D., Site, Treatment, `16S_copies_per_g`, ITS_copies_per_g, AMF_copies_per_g)

# Set factor levels for proper ordering
qpcr_data$Treatment <- factor(qpcr_data$Treatment, 
                              levels = c("Maize", "Miscanthus", "Grass"))
qpcr_data$Site <- factor(qpcr_data$Site,
                        levels = c("Northwest", "Central", "Southeast"))

# Prepare plot data
df_all_plot <- qpcr_data %>%
  select(`16S_copies_per_g`, ITS_copies_per_g, AMF_copies_per_g, Site, Treatment) %>%
  pivot_longer(cols = c(`16S_copies_per_g`, ITS_copies_per_g, AMF_copies_per_g), 
               names_to = "gene",
               values_to = "copies_per_g") %>%
  mutate(gene = str_remove(gene, "_copies_per_g"))

# Calculate p-values for each Site x gene combination
comparison_list <- list()

for (site_val in levels(df_all_plot$Site)) {
  for (gene_val in unique(df_all_plot$gene)) {
    df <- df_all_plot %>% filter(Site == site_val, gene == gene_val)
    
    if (nrow(df) > 0) {
# Set max_y manually for each gene due to scale differences
      max_y_val <- switch(gene_val,
                          "16S" = 2e12,
                          "ITS" = 7.5e10,
                          "AMF" = 1.8e8,
                          1e10)      
      p_vals <- c(
        t.test(df$copies_per_g[df$Treatment == "Maize"],
               df$copies_per_g[df$Treatment == "Miscanthus"])$p.value,
        t.test(df$copies_per_g[df$Treatment == "Maize"],
               df$copies_per_g[df$Treatment == "Grass"])$p.value,
        t.test(df$copies_per_g[df$Treatment == "Miscanthus"],
               df$copies_per_g[df$Treatment == "Grass"])$p.value
      )
      
      sig_comps <- list(c("Maize", "Miscanthus"), 
                        c("Maize", "Grass"), 
                        c("Miscanthus", "Grass"))
      sig_y <- c(max_y_val * 1.1, max_y_val * 1.25, max_y_val * 1.4)
      
      sig_comps_filtered <- sig_comps[p_vals < 0.05]
      sig_y_filtered <- sig_y[p_vals < 0.05]
      
      if (length(sig_comps_filtered) > 0) {
        comparison_list[[length(comparison_list) + 1]] <- list(
          Site = site_val,
          gene = gene_val,
          sig_comps = sig_comps_filtered,
          sig_y = sig_y_filtered
        )
      }
    }
  }
}

# Relabel Treatment for plotting
df_all_plot <- df_all_plot %>%
  mutate(Treatment_label = factor(case_when(
    Treatment == "Grass" ~ "Turfgrass",
    TRUE ~ as.character(Treatment)
  ), levels = c("Maize", "Miscanthus", "Turfgrass")))

# Create plot
figs5 <- ggplot(df_all_plot, aes(x = Treatment_label, y = copies_per_g, fill = Treatment)) +
  stat_summary(fun = "mean", geom = "bar", position = "dodge") +
  stat_summary(fun.data = "mean_se", geom = "errorbar", width = 0.2) +
  facet_grid(rows = vars(gene),
             cols = vars(Site),
             scales = "free_y") +
  theme_bw() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  xlab("Plant Cover") +
  ylab("Gene copies per gram soil") +
  scale_fill_manual(values = c("Maize" = "#d95f02", 
                               "Miscanthus" = "#7570b3", 
                               "Grass" = "#1b9e77"))

# Add comparison brackets for each facet
for (i in seq_along(comparison_list)) {
  comp <- comparison_list[[i]]
  
  # Convert comparisons to use Treatment_label
  sig_comps_labeled <- lapply(comp$sig_comps, function(pair) {
    c(ifelse(pair[1] == "Grass", "Turfgrass", pair[1]),
      ifelse(pair[2] == "Grass", "Turfgrass", pair[2]))
  })
  
  figs5 <- figs5 + 
    stat_compare_means(
      data = df_all_plot %>% filter(Site == comp$Site, gene == comp$gene),
      comparisons = sig_comps_labeled,
      method = "t.test",
      label = "p.signif",
      label.y = comp$sig_y
    )
}

if (interactive()) print(figs5)
