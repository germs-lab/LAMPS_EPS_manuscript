# ==============================================================================
# Figure 4: Relative Abundance of Aggregate-Correlated ASVs by Site and Treatment
# Purpose: Compare relative abundance of ASVs positively correlated with soil
#          aggregation metrics (WSA, MWD, MWHC) between treatments and sites
#          for both bacterial (16S) and AMF communities
# ==============================================================================

# SETUP: Load required libraries ----
library(tidyverse)
library(phyloseq)
library(rstatix)
library(ggpubr)
library(Hmisc)
library(cowplot)
library(here)

here()

# ==============================================================================
# Panel A: 16S Bacterial Communities ----
# ==============================================================================

# Load phyloseq object
ps <- readRDS(here("data", "LAMPS_EPS_16S.rds"))

# Extract OTU table and environmental data
taxa_df_all <- as.data.frame(otu_table(ps))
env_df_all <- as.data.frame(sample_data(ps))
env_df_all <- env_df_all[, c(5:37)]  # Select environmental variables
combined_data_all <- cbind(taxa_df_all, env_df_all)

# Calculate Spearman correlations between ASVs and environmental variables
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
  distinct(ASV, .keep_all = TRUE)

# Prepare data for plotting
ps_df <- psmelt(ps)
sig_asvs_mxg <- ps_df %>%
  filter(OTU %in% sig_results$ASV) %>%
  filter(Abundance > 0) %>%
  distinct(OTU, .keep_all = TRUE)

# Calculate relative abundances
ps_df <- ps_df %>%
  group_by(Sample_id) %>%
  mutate(Relative_Abundance = Abundance / sum(Abundance)) %>%
  ungroup()

# Aggregate data by sample for analysis
ps_df_anova <- ps_df %>%
  filter(OTU %in% sig_asvs_mxg$OTU) %>%
  group_by(Sample_id, Treatment, Site) %>%
  summarise(Mean_Relative_Abundance = mean(Relative_Abundance),
            SE_Relative_Abundance = sd(Relative_Abundance) / sqrt(n()),
            .groups = 'drop')

# Set factor levels for plotting
ps_df_anova$Site <- factor(ps_df_anova$Site, 
                           levels = c("Northwest", "Central", "Southeast"))
ps_df_anova$Treatment <- factor(ps_df_anova$Treatment, 
                                levels = c("Maize", "Miscanthus", "Grass"))

# Calculate significance for each site
sites <- c("Northwest", "Central", "Southeast")
all_comps <- list(c("Maize", "Miscanthus"), 
                  c("Maize", "Grass"), 
                  c("Miscanthus", "Grass"))

sig_comps_list <- lapply(sites, function(site) {
  site_data <- ps_df_anova[ps_df_anova$Site == site, ]
  p_vals <- c(
    t.test(site_data$Mean_Relative_Abundance[site_data$Treatment == "Maize"],
           site_data$Mean_Relative_Abundance[site_data$Treatment == "Miscanthus"])$p.value,
    t.test(site_data$Mean_Relative_Abundance[site_data$Treatment == "Maize"],
           site_data$Mean_Relative_Abundance[site_data$Treatment == "Grass"])$p.value,
    t.test(site_data$Mean_Relative_Abundance[site_data$Treatment == "Miscanthus"],
           site_data$Mean_Relative_Abundance[site_data$Treatment == "Grass"])$p.value
  )
  all_comps[p_vals < 0.05]
})

# Create bacterial plot
bac <- ggplot(ps_df_anova, aes(x = Treatment, y = Mean_Relative_Abundance, fill = Treatment)) +
  geom_boxplot(alpha = 0.5, outliers = FALSE) +
  geom_jitter(aes(shape = Site, color = Treatment), size = 4, alpha = 0.7, width = 0.2) +
  facet_wrap(~Site, nrow = 1) +
  scale_fill_manual(name = "Treatment",
                    values = c("Grass" = '#1b9e77',
                               "Maize" = '#d95f02',
                               "Miscanthus" = '#7570b3'),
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
  scale_color_manual(values = c("Grass" = '#1b9e77',
                                "Maize" = '#d95f02',
                                "Miscanthus" = '#7570b3'),
                     labels = c("Maize", "Miscanthus", "Turfgrass"),
                     guide = "none") +
  scale_x_discrete(labels = c("Maize", "Miscanthus", "Turfgrass")) +
  scale_shape_manual(values = c("Northwest" = 17,
                                "Central" = 16,
                                "Southeast" = 15)) +
  labs(x = "Treatment",
       y = "Relative Abundance of Aggregate-Correlated ASVs",
       fill = "Treatment") +
  theme_bw() +
  theme(text = element_text(size = 16),
        axis.text.x = element_text(angle = 45, hjust = 1))

# Add significance annotations for each site
for (i in seq_along(sites)) {
  if (length(sig_comps_list[[i]]) > 0) {
    bac <- bac + stat_compare_means(
      data = ps_df_anova[ps_df_anova$Site == sites[i], ],
      comparisons = sig_comps_list[[i]],
      method = "t.test",
      label = "p.signif",
      size = 6,
      fontface = "bold"
    )
  }
}

# ==============================================================================
# Panel B: AMF Communities ----
# ==============================================================================

# Load phyloseq object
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

# Prepare data for plotting
ps_df <- psmelt(ps)
sig_asvs_mxg <- ps_df %>%
  filter(OTU %in% sig_results$ASV) %>%
  filter(Abundance > 0)

# Calculate relative abundances
ps_df <- ps_df %>%
  group_by(Sample_id) %>%
  mutate(Relative_Abundance = Abundance / sum(Abundance)) %>%
  ungroup()

# Aggregate data by sample for analysis
ps_df_anova <- ps_df %>%
  filter(OTU %in% sig_asvs_mxg$OTU) %>%
  group_by(Sample_id, Treatment, Site) %>%
  summarise(Mean_Relative_Abundance = mean(Relative_Abundance),
            SE_Relative_Abundance = sd(Relative_Abundance) / sqrt(n()),
            .groups = 'drop')

# Set factor levels for plotting
ps_df_anova$Site <- factor(ps_df_anova$Site, 
                           levels = c("Northwest", "Central", "Southeast"))
ps_df_anova$Treatment <- factor(ps_df_anova$Treatment, 
                                levels = c("Maize", "Miscanthus", "Grass"))

# Calculate significance for each site
sig_comps_list <- lapply(sites, function(site) {
  site_data <- ps_df_anova[ps_df_anova$Site == site, ]
  p_vals <- c(
    t.test(site_data$Mean_Relative_Abundance[site_data$Treatment == "Maize"],
           site_data$Mean_Relative_Abundance[site_data$Treatment == "Miscanthus"])$p.value,
    t.test(site_data$Mean_Relative_Abundance[site_data$Treatment == "Maize"],
           site_data$Mean_Relative_Abundance[site_data$Treatment == "Grass"])$p.value,
    t.test(site_data$Mean_Relative_Abundance[site_data$Treatment == "Miscanthus"],
           site_data$Mean_Relative_Abundance[site_data$Treatment == "Grass"])$p.value
  )
  all_comps[p_vals < 0.05]
})

# Create AMF plot
amf <- ggplot(ps_df_anova, aes(x = Treatment, y = Mean_Relative_Abundance, fill = Treatment)) +
  geom_boxplot(alpha = 0.5, outliers = FALSE) +
  geom_jitter(aes(shape = Site, color = Treatment), size = 4, alpha = 0.7, width = 0.2) +
  facet_wrap(~Site, nrow = 1) +
  scale_fill_manual(name = "Treatment",
                    values = c("Grass" = '#1b9e77',
                               "Maize" = '#d95f02',
                               "Miscanthus" = '#7570b3'),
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
  scale_color_manual(values = c("Grass" = '#1b9e77',
                                "Maize" = '#d95f02',
                                "Miscanthus" = '#7570b3'),
                     labels = c("Maize", "Miscanthus", "Turfgrass"),
                     guide = "none") +
  scale_x_discrete(labels = c("Maize", "Miscanthus", "Turfgrass")) +
  scale_shape_manual(values = c("Northwest" = 17,
                                "Central" = 16,
                                "Southeast" = 15)) +
  labs(x = "Treatment",
       y = "Relative Abundance of Aggregate-Correlated ASVs",
       fill = "Treatment") +
  theme_bw() +
  theme(text = element_text(size = 16),
        axis.text.x = element_text(angle = 45, hjust = 1))

# Add significance annotations for each site
for (i in seq_along(sites)) {
  if (length(sig_comps_list[[i]]) > 0) {
    amf <- amf + stat_compare_means(
      data = ps_df_anova[ps_df_anova$Site == sites[i], ],
      comparisons = sig_comps_list[[i]],
      method = "t.test",
      label = "p.signif",
      size = 6,
      fontface = "bold"
    )
  }
}

# ==============================================================================
# Combine panels into final figure ----
# ==============================================================================

fig4 <- plot_grid(
  bac + labs(y = "Relative Abundance\nof Aggregate-Correlated ASVs") +
    theme(axis.title.x = element_blank(),
          legend.position = "none"),
  amf + theme(axis.title.y = element_blank(),
              axis.title.x = element_blank()),
  rel_widths = c(1, 1.2), 
  labels = c("a)", "b)")
)

# Display figure
if (interactive()) print(fig4)
