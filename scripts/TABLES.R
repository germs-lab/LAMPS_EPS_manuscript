library(phyloseq)
library(tidyverse)
library(vegan)
library(emmeans)
library(gt)
library(here)

# Create output/tables directory if it doesn't exist
if (!dir.exists(here("output", "tables"))) {
  dir.create(here("output", "tables"), recursive = TRUE)
}

# ==============================================================================
# Load and prepare data (shared across all tables)
# ==============================================================================

ps_bac <- readRDS(here("data", "LAMPS_EPS_16S.rds"))
ps_amf <- readRDS(here("data", "LAMPS_EPS_AMF.rds"))
ps_amf_filt <- prune_samples(sample_sums(ps_amf) > 0, ps_amf)

# Sample data
sample_data_bac <- data.frame(phyloseq::sample_data(ps_bac))
sample_data_amf <- data.frame(phyloseq::sample_data(ps_amf_filt))

# Scaled soil data
soil_data_bac <- sample_data_bac %>%
  select(WSA, EPS, Mean_WC_33kPa, MWHC_corrected, BD, Root_Density) %>%
  scale()

soil_data_amf <- sample_data_amf %>%
  select(WSA, EPS, Mean_WC_33kPa, MWHC_corrected, BD, Root_Density) %>%
  scale()

# Factors
site_bac <- factor(sample_data_bac$Site)
site_amf <- factor(sample_data_amf$Site)
treatment_bac <- factor(sample_data_bac$Treatment)
treatment_amf <- factor(sample_data_amf$Treatment)

# Distance matrices
otu_mat_bac <- as(otu_table(ps_bac), "matrix")
otu_mat_amf <- as(otu_table(ps_amf_filt), "matrix")
otu_hel_bac <- decostand(otu_mat_bac, method = "hellinger")
otu_hel_amf <- decostand(otu_mat_amf, method = "hellinger")
dist_bac <- vegdist(otu_hel_bac, method = "bray")
dist_amf <- vegdist(otu_hel_amf, method = "bray")

# ==============================================================================
# TABLE 2: PERMANOVA Results
# ==============================================================================

# Fixed seed so permutation p-values are the same on every run
set.seed(123)
bac_perm <- adonis2(dist_bac ~ Site * Treatment, by = "terms",
                    data = sample_data_bac, permutations = 999)
amf_perm <- adonis2(dist_amf ~ Site * Treatment, by = "terms",
                    data = sample_data_amf, permutations = 999)

table_2 <- rbind(
  cbind(Community = "Bacteria",
        Factor = c("Site", "Treatment", "Site:Treatment", "Residual"),
        Df = bac_perm$Df[1:4],
        SumOfSqs = round(bac_perm$SumOfSqs[1:4], 4),
        R2 = round(bac_perm$R2[1:4], 4),
        `F` = c(round(bac_perm$F[1:3], 4), NA),
        `p.value` = c(round(bac_perm$`Pr(>F)`[1:3], 4), NA)),
  cbind(Community = "AMF",
        Factor = c("Site", "Treatment", "Site:Treatment", "Residual"),
        Df = amf_perm$Df[1:4],
        SumOfSqs = round(amf_perm$SumOfSqs[1:4], 4),
        R2 = round(amf_perm$R2[1:4], 4),
        `F` = c(round(amf_perm$F[1:3], 4), NA),
        `p.value` = c(round(amf_perm$`Pr(>F)`[1:3], 4), NA))
) %>%
  as.data.frame() %>%
  mutate(across(c(Df, SumOfSqs, R2, F, p.value), as.numeric),
         `F` = replace(`F`, is.na(`F`), ""),
         p.value = replace(p.value, is.na(p.value), ""))

gt(table_2) %>% gtsave(here("output", "tables", "table_2.rtf"))

# ==============================================================================
# TABLE 3: dbRDA Results
# ==============================================================================

dbrda_bac <- dbrda(otu_hel_bac ~ BD + WSA + EPS + Root_Density + 
                   Mean_WC_33kPa + MWHC_corrected,
                   distance = "bray", data = sample_data_bac)
dbrda_amf <- dbrda(otu_hel_amf ~ BD + WSA + EPS + Root_Density + 
                   Mean_WC_33kPa + MWHC_corrected,
                   distance = "bray", data = sample_data_amf)

# Fixed seed so permutation p-values are the same on every run
set.seed(123)
bac_anova_overall <- anova.cca(dbrda_bac, permutations = 999)
bac_anova_terms <- anova.cca(dbrda_bac, by = "terms", permutations = 999)
amf_anova_overall <- anova.cca(dbrda_amf, permutations = 999)
amf_anova_terms <- anova.cca(dbrda_amf, by = "terms", permutations = 999)

table_3 <- data.frame(
  Component = c("Overall model", "Total constrained variance",
                "Bulk Density", "Water Stable Aggregate", "EPS",
                "Root Density", "GWC", "MWHC"),
  `Bacteria F Statistic` = c(
    bac_anova_overall$F[1],
    RsquareAdj(dbrda_bac)$r.squared * 100,
    bac_anova_terms$F[1:6]
  ),
  `Bacteria p-value` = c(
    bac_anova_overall$`Pr(>F)`[1],
    "",
    bac_anova_terms$`Pr(>F)`[1:6]
  ),
  `AMF F Statistic` = c(
    amf_anova_overall$F[1],
    RsquareAdj(dbrda_amf)$r.squared * 100,
    amf_anova_terms$F[1:6]
  ),
  `AMF p-value` = c(
    amf_anova_overall$`Pr(>F)`[1],
    "",
    amf_anova_terms$`Pr(>F)`[1:6]
  )
) %>%
  mutate(across(c(`Bacteria.F.Statistic`, `AMF.F.Statistic`), 
                ~round(as.numeric(.), 4)),
         across(c(`Bacteria.p.value`, `AMF.p.value`), 
                ~ifelse(. == "", "", round(as.numeric(.), 4))))

gt(table_3) %>% gtsave(here("output", "tables", "table_3.rtf"))

# ==============================================================================
# TABLE 4: ASV counts by treatment
# ==============================================================================

# Samples, total ASVs, and ASVs found in no other treatment
summarize_asvs <- function(ps, marker) {
  otu <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) otu <- t(otu)
  treatment <- factor(data.frame(phyloseq::sample_data(ps))$Treatment,
                      levels = c("Maize", "Miscanthus", "Grass"),
                      labels = c("Maize", "Miscanthus", "Turfgrass"))

  # Treatment x ASV matrix: is the ASV present in any sample of the treatment?
  present <- rowsum(otu, treatment) > 0
  unique_asv <- colSums(present) == 1

  data.frame(
    Marker = marker,
    Treatment = rownames(present),
    Samples = as.vector(table(treatment)[rownames(present)]),
    `Total ASVs` = rowSums(present),
    `Unique ASVs` = rowSums(present[, unique_asv, drop = FALSE]),
    check.names = FALSE,
    row.names = NULL
  )
}

table_4 <- rbind(
  summarize_asvs(ps_bac, "Bacteria"),
  summarize_asvs(ps_amf_filt, "AMF")
)

gt(table_4) %>% gtsave(here("output", "tables", "table_4.rtf"))

# ==============================================================================
# TABLE S2: Taxonomy of WSA-correlated ASVs
# ==============================================================================

asv_bacteria <- read_csv(here("data", "WSA_correlated_3_sites.csv"))
asv_amf <- read_csv(here("data", "WSA_correlated_AMF.csv"))

bacteria_corr <- read_csv(here("data", "SUPP_correlation.csv")) %>%
  filter(Amplicon == "16S") %>%
  mutate(Correlation = round(Correlation, 3))

# SUPP_correlation.csv lists ASV95, ASV131, ASV194 and ASV205 twice (rho with
# WSA, then with MWD). Keep the first row, as was done for the bacterial ASVs.
amf_corr <- read_csv(here("data", "SUPP_correlation.csv")) %>%
  filter(Amplicon == "AMF") %>%
  distinct(ASV, .keep_all = TRUE) %>%
  mutate(Correlation = round(Correlation, 3))

tax_bacteria <- tax_table(ps_bac) %>%
  as.data.frame() %>%
  rownames_to_column(var = "OTU") %>%
  filter(OTU %in% asv_bacteria$OTU) %>%
  mutate(Species = NA)

tax_bacteria <- left_join(tax_bacteria, bacteria_corr %>% select(ASV, Correlation), by = c("OTU" = "ASV")) %>%
  select(OTU, Correlation, Kingdom, Phylum, Class, Order, Family, Genus, Species)

tax_amf <- tax_table(ps_amf) %>%
  as.data.frame() %>%
  rownames_to_column(var = "OTU") %>%
  filter(OTU %in% asv_amf$OTU) %>%
  mutate(across(c(Kingdom, Phylum, Class, Order, Family, Genus, Species), 
                ~sub("^[kpcofgs]__", "", .)))

tax_amf <- left_join(tax_amf, amf_corr %>% select(ASV, Correlation), by = c("OTU" = "ASV")) %>%
  select(OTU, Correlation, Kingdom, Phylum, Class, Order, Family, Genus, Species)

tax_combined <- rbind(tax_bacteria, tax_amf) %>%
  mutate(across(everything(), ~replace(., is.na(.), "-")))

gt(tax_combined) %>% gtsave(here("output", "tables", "TABLE_S2.rtf"))

# ==============================================================================
# TABLE S3: Network Analysis Metrics
# ==============================================================================

combined_node_data <- read_csv(here("output", "combined_node_data.csv"), show_col_types = FALSE) %>%
  # Order treatments so contrasts read Maize - Mxg, Maize - Turf, Mxg - Turf
  mutate(Treatment = factor(Treatment, levels = c("Maize", "Miscanthus", "Grass")))

response_vars <- c("pi", "zi")
network_types <- c("Bacteria-Bacteria", "Bacteria-AMF", "AMF-AMF")

results <- list()

for (rv in response_vars) {
  for (nt in network_types) {
    df <- combined_node_data %>%
      filter(Network_Type == nt)
    
    if (nt %in% c("Bacteria-AMF", "AMF-AMF")) {
      df <- df %>%
        filter(!(amplicon == "16S" & WSA_correlated == "No"))
    } else {
      df <- df %>%
        filter(WSA_correlated == "Yes")
    }
    
    lm_fit <- lm(as.formula(paste(rv, "~ Treatment")), data = df)
    emm <- emmeans(lm_fit, pairwise ~ Treatment)
    ctr <- as.data.frame(emm$contrasts)
    ctr$Metric <- str_to_title(rv)
    ctr$Network <- nt
    
    results[[paste(rv, nt, sep = "_")]] <- ctr
  }
}

# Round first and add 0 so values like -1e-17 print as 0.000, not -0.000
fmt3 <- function(x) sprintf("%.3f", round(x, 3) + 0)

table_s3 <- bind_rows(results) %>%
  mutate(
    Contrast = contrast %>%
      str_replace_all("Miscanthus", "Mxg") %>%
      str_replace_all("Grass", "Turf"),
    Estimate = fmt3(estimate),
    "Standard error" = fmt3(SE),
    "Degrees of freedom" = as.character(round(df)),
    "t-ratio" = fmt3(t.ratio),
    "p-value" = ifelse(p.value < 0.001, "< 0.001", fmt3(p.value))
  ) %>%
  # Show each metric and network only on its first row
  mutate(
    Network = ifelse(Network == lag(Network, default = ""), "", Network),
    Metric = ifelse(Metric == lag(Metric, default = ""), "", Metric)
  ) %>%
  select(Metric, Network, Contrast, Estimate, "Standard error",
         "Degrees of freedom", "t-ratio", "p-value")

gt(table_s3) %>%
  gtsave(here("output", "tables", "Table_S3.rtf"))
