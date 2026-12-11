# ==============================================================================
# Helper functions for LAMPS_EPS Manuscript
# ==============================================================================

# ==============================================================================
# Miscellaneous
# ==============================================================================

# Function to update phylum names to reflect new prokaryotic taxonomic guidelines.
# For more information, see:
# https://ftp.ncbi.nih.gov/pub/taxonomy/Major_taxonomic_updates_2023.txt

update_phylum_names <- function(physeq) {
  taxonomy_updates <- c(
    "Bacteroidetes" = "Bacteroidota",
    "Planctomycetes" = "Planctomycetota",
    "Acidobacteria" = "Acidobacteriota",
    "Actinobacteria" = "Actinomycetota",
    "Aquificae" = "Aquificota",
    "Armatimonadetes" = "Armatimonadota",
    "Balneolaeota" = "Balneolota",
    "Caldiserica" = "Caldisericota",
    "Calditrichaeota" = "Calditrichota",
    "Chlamydiae" = "Chlamydiota",
    "Chlorobi" = "Chlorobiota",
    "Chloroflexi" = "Chloroflexota",
    "Chrysiogenetes" = "Chrysiogenota",
    "Crenarchaeota" = "Thermoproteota",
    "Deferribacteres" = "Deferribacterota",
    "Deinococcus-Thermus" = "Deinococcota",
    "Dictyoglomi" = "Dictyoglomota",
    "Elusimicrobia" = "Elusimicrobiota",
    "Fibrobacteres" = "Fibrobacterota",
    "Firmicutes" = "Bacillota",
    "Fusobacteria" = "Fusobacteriota",
    "Gemmatimonadetes" = "Gemmatimonadota",
    "Ignavibacteriae" = "Ignavibacteriota",
    "Kiritimatiellaeota" = "Kiritimatiellota",
    "Lentisphaerae" = "Lentisphaerota",
    "Nitrospinae" = "Nitrospinota",
    "Nitrospirae" = "Nitrospirota",
    "Proteobacteria" = "Pseudomonadota",
    "Rhodothermaeota" = "Rhodothermota",
    "Spirochaetes" = "Spirochaetota",
    "Synergistetes" = "Synergistota",
    "Tenericutes" = "Mycoplasmatota",
    "Thaumarchaeota" = "Nitrososphaerota",
    "Thermodesulfobacteria" = "Thermodesulfobacteriota",
    "Thermotogae" = "Thermotogota",
    "Verrucomicrobia" = "Verrucomicrobiota",
    "Epsilonproteobacteria" = "Campylobacterota",
    "Thermomicrobia" = "Thermomicrobiota",
    "Oligoflexia" = "Bdellovibrionota",
    "Deltaproteobacteria" = "Desulfobacterota"
  )
  
  tax <- as.data.frame(tax_table(physeq))
  phyla <- tax$Phylum
  tax$Phylum <- ifelse(phyla %in% names(taxonomy_updates),
                       taxonomy_updates[phyla],
                       phyla)
  tax_table(physeq) <- as.matrix(tax)
  
  return(physeq)
}

# ==============================================================================
# Network Analysis Functions
# ==============================================================================

# Convert correlation matrix to transition matrix
cor2tran <- function(cormatx, cutoff, keep = c(), rmv = c()) {
  tranmat <- cormatx
  diag(tranmat) <- 0
  tranmat[abs(tranmat) < cutoff] <- 0
  nod_id_tranmat <- which(rowSums(tranmat) != 0)
  tranmat_noiso <- tranmat[nod_id_tranmat, nod_id_tranmat]
  
  keep_id <- which(names(tranmat_noiso) %in% keep)
  rmv_id <- which(names(tranmat_noiso) %in% rmv)
  
  if (length(rmv) > 0 & length(keep) > 0) {
    print("Do not accept keep and remove at the same time")
  } else {
    if (length(keep) > 0 & length(keep_id) == 0) {
      print("Cannot find node to keep.")
    } else {
      if (length(keep_id) > 0) {
        nb_id <- c()
        for (i in 1:length(keep_id)) {
          check_col <- tranmat_noiso[, keep_id[i]]
          nb_id <- c(nb_id, which(check_col != 0))
        }
        keep_id <- unique(c(keep_id, nb_id))
        tranmat_sub <- tranmat_noiso[keep_id, keep_id]
      }
      
      if (length(rmv_id) > 0) {
        tranmat_sub <- tranmat_noiso[-rmv_id, -rmv_id]
      }
      
      if (length(rmv) > 0 & length(rmv_id) == 0) {
        tranmat_sub <- tranmat_noiso
      }
      
      if (length(rmv) == 0 & length(keep) == 0) {
        tranmat_sub <- tranmat_noiso
      }
      
      nod_id <- which(rowSums(tranmat_sub) != 0)
      tranmat_sub_noiso <- tranmat_sub[nod_id, nod_id]
    }
  }
  return(tranmat_sub_noiso)
}

# Fit power law to degree distribution
fit_power_law <- function(graph) {
  d <- centr_degree(graph)$res
  dd <- degree_distribution(graph)
  degree <- 1:max(d)
  probability <- dd[-1]
  
  nonzero.position <- which(probability != 0)
  probability <- probability[nonzero.position]
  degree <- degree[nonzero.position]
  
  reg <- lm(log(probability) ~ log(degree))
  cozf <- coef(reg)
  R.square <- summary(reg)$r.squared
  
  return(round(R.square, 3))
}

# Add node attributes to graph
add_node_attribute <- function(graph) {
  biomarker <- gsub("OTU_.*_", "", vertex_attr(graph)$name)
  OTU_name <- vertex_attr(graph)$name
  node_degree <- centr_degree(graph)$res
  
  module_separation <- cluster_fast_greedy(graph)
  module_membership <- membership(module_separation)
  pi <- part_coeff(g = graph, memb = module_membership)
  zi <- within_module_deg_z_score(g = graph, memb = module_membership)
  
  role <- rep("peripherals", gorder(graph))
  role[which(pi >= 6.2 & zi < 2.5)] <- "connector"
  role[which(pi >= 6.2 & zi >= 2.5)] <- "network_hub"
  role[which(pi < 6.2 & zi >= 2.5)] <- "module_hub"
  
  graph <- set_vertex_attr(graph, "biomarker", index = V(graph), biomarker)
  graph <- set_vertex_attr(graph, "node_degree", index = V(graph), node_degree)
  graph <- set_vertex_attr(graph, "module_membership", index = V(graph), module_membership)
  graph <- set_vertex_attr(graph, "pi", index = V(graph), pi)
  graph <- set_vertex_attr(graph, "zi", index = V(graph), zi)
  graph <- set_vertex_attr(graph, "vertex_role", index = V(graph), role)
  
  return(graph)
}

# Add link attributes to graph
add_link_attribute <- function(graph, tranmatx) {
  # Keep original matrix for sign determination
  edge_names <- unlist(strsplit(attr(E(graph), "vnames"), "|", fixed = TRUE))
  edge_rownames <- edge_names[seq(1, (length(edge_names) - 1), by = 2)]
  edge_colnames <- edge_names[seq(2, length(edge_names), by = 2)]
  
  edge_dir <- sapply(1:length(edge_rownames), function(i) {
    row_idx <- which(rownames(tranmatx) == edge_rownames[i])
    col_idx <- which(colnames(tranmatx) == edge_colnames[i])
    
    if (length(row_idx) == 0 || length(col_idx) == 0) {
      return(NA)
    }
    
    val <- tranmatx[row_idx, col_idx]
    if (val > 0) {
      return("positive")
    } else if (val < 0) {
      return("negative")
    } else {
      return(NA)
    }
  })
  
  graph <- set_edge_attr(graph, "link_sign", index = E(graph), edge_dir)
  return(graph)
}

# Output files for Gephi visualization
cyto_gephi_output <- function(graph_with_all_attributes, out_path, treatment, network_type) {
  node_table <- as.data.frame(vertex.attributes(graph_with_all_attributes))
  edge_table <- as.data.frame(edge.attributes(graph_with_all_attributes))
  
  edge_names <- unlist(strsplit(attr(E(graph_with_all_attributes), "vnames"), "|", fixed = TRUE))
  edge_table$node1 <- edge_names[seq(from = 1, to = (length(edge_names) - 1), by = 2)]
  edge_table$node2 <- edge_names[seq(from = 2, to = length(edge_names), by = 2)]
  
  gephi_node_table <- node_table
  names(gephi_node_table)[1] <- "Id"
  
  gephi_edge_table <- edge_table
  names(gephi_edge_table)[names(gephi_edge_table) == "node1"] <- "Source"
  names(gephi_edge_table)[names(gephi_edge_table) == "node2"] <- "Target"
  gephi_edge_table$Type <- rep("Undirected", nrow(gephi_edge_table))
  
  write.table(
    gephi_node_table,
    file = paste0(out_path, treatment, "_gephi_node_attribute_", network_type, ".csv"),
    sep = ",",
    row.names = FALSE,
    quote = FALSE
  )
  
  write.table(
    gephi_edge_table,
    file = paste0(out_path, treatment, "_gephi_edge_attribute_", network_type, ".csv"),
    sep = ",",
    row.names = FALSE,
    quote = FALSE
  )
}

# ==============================================================================
# Network Construction Function
# ==============================================================================

# Keep the samples from one site and treatment. site = "AllSites" pools the
# three sites (used for the AMF-AMF networks drawn in Figure 5c).
subset_site_treatment <- function(physeq, site, treatment) {
  sd <- data.frame(sample_data(physeq))
  keep <- sd$Treatment == treatment & (site == "AllSites" | sd$Site == site)
  prune_samples(keep, physeq)
}

construct_network <- function(site, treatment, network_type = "Bacteria-AMF", 
                              min_occurrence = 2, correlation_cutoff = 0.757,
                              show_stats = FALSE) {
  
  # Set output directory
  out_dir <- here("output", network_type, site)
  out_path <- paste0(out_dir, "/")
  
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  # Load data based on network type
  if (network_type == "Bacteria-AMF") {
    # Load both 16S and AMF data
    ps_16S <- readRDS(here("data", "LAMPS_EPS_16S.rds"))
    ps_16S <- subset_site_treatment(ps_16S, site, treatment)
    otu_16S <- t(data.frame(otu_table(ps_16S)))
    rownames(otu_16S) <- paste0(rownames(otu_16S), "_16S")
    
    # Special case: for Northwest Miscanthus, remove A43M4 sample
    if (site == "Northwest" && treatment == "Miscanthus") {
      otu_16S <- otu_16S[, colnames(otu_16S) != "A43M4", drop = FALSE]
    }
    
    ps_AMF <- readRDS(here("data", "LAMPS_EPS_AMF.rds"))
    ps_AMF <- subset_site_treatment(ps_AMF, site, treatment)
    otu_AMF <- t(data.frame(otu_table(ps_AMF)))
    rownames(otu_AMF) <- paste0(rownames(otu_AMF), "_AMF")
    
    otu_combined <- rbind(otu_16S, otu_AMF)
    
  } else if (network_type == "Bacteria-Bacteria") {
    # Load only 16S data
    ps_16S <- readRDS(here("data", "LAMPS_EPS_16S.rds"))
    ps_16S <- subset_site_treatment(ps_16S, site, treatment)
    otu_combined <- t(data.frame(otu_table(ps_16S)))
    rownames(otu_combined) <- paste0(rownames(otu_combined), "_16S")
    
  } else if (network_type == "AMF-AMF") {
    # Load only AMF data
    ps_AMF <- readRDS(here("data", "LAMPS_EPS_AMF.rds"))
    ps_AMF <- subset_site_treatment(ps_AMF, site, treatment)
    otu_combined <- t(data.frame(otu_table(ps_AMF)))
    rownames(otu_combined) <- paste0(rownames(otu_combined), "_AMF")
  }
  
  # Filter for minimum occurrence
  counts <- rowSums(otu_combined > 0)
  abd <- otu_combined[counts >= min_occurrence, ]
  
  # Central log-ratio transformation and correlation
  clr <- apply((abd + 1), 2, function(xc) {
    log(xc, 2) - sum(log(xc, 2)) / length(xc)
  })
  abd_cor <- cor(t(clr), method = "pearson")
  
  write.table(
    abd_cor,
    file = paste0(out_path, treatment, "_correlation_matrix_", network_type, ".txt"),
    sep = "\t",
    quote = FALSE
  )
  
  # For bipartite networks, zero out within-group correlations
  if (network_type == "Bacteria-AMF") {
    id_16s <- which(grepl("16S", colnames(abd_cor)))
    id_amf <- which(grepl("AMF", colnames(abd_cor)))
    
    sub_cor_matrix <- abd_cor
    sub_cor_matrix[id_16s, id_16s] <- 0
    sub_cor_matrix[id_amf, id_amf] <- 0
    
    write.table(
      sub_cor_matrix,
      file = paste0(out_path, treatment, "_correlation_matrix_bipartite.txt"),
      sep = "\t",
      quote = FALSE
    )
    
    my_cor_matrix <- sub_cor_matrix
  } else {
    my_cor_matrix <- abd_cor
  }
  
  # Convert to transition matrix
  tran_matrix <- cor2tran(cormatx = my_cor_matrix, cutoff = correlation_cutoff)
  write.table(
    tran_matrix,
    file = paste0(out_path, treatment, "_transition-matrix_", network_type, ".txt"),
    sep = "\t",
    quote = FALSE
  )
  
  # Calculate network properties
  p_link <- sum(tran_matrix > 0) / 2
  n_link <- sum(tran_matrix < 0) / 2
  prop_p_link <- p_link / (p_link + n_link)
  
  adj_mat <- tran_matrix
  adj_mat[adj_mat != 0] <- 1
  
  write.table(
    adj_mat,
    file = paste0(out_path, treatment, "_adjacency-matrix_", network_type, ".txt"),
    sep = "\t"
  )
  
  # Construct graph
  my_graph <- graph_from_adjacency_matrix(
    as.matrix(adj_mat),
    mode = "undirected",
    weighted = NULL,
    diag = FALSE,
    add.colnames = NULL
  )
  
  # Calculate graph properties
  conn_nodes <- gorder(my_graph)
  links <- ecount(my_graph)
  r2 <- fit_power_law(my_graph)
  avgK <- mean(centr_degree(my_graph)$res)
  avgCC <- transitivity(my_graph, type = "average", isolates = "zero")
  GD <- mean_distance(my_graph, directed = FALSE, unconnected = TRUE)
  gd <- cluster_fast_greedy(my_graph)
  modules <- length(gd)
  M <- modularity(gd)
  largest_connected <- round(max(component_distribution(my_graph) * conn_nodes), 0)
  
  # For bipartite networks, calculate additional properties
  if (network_type == "Bacteria-AMF") {
    # Get indices for 16S (bacteria) and AMF nodes
    # Since adj_mat is symmetric, rownames == colnames
    id_16s <- which(grepl("16S", colnames(adj_mat)))
    id_amf <- which(grepl("AMF", colnames(adj_mat)))
    
    # Only calculate if we have both 16S and AMF nodes
    if (length(id_16s) > 0 && length(id_amf) > 0) {
      bpt_matx <- adj_mat[id_16s, id_amf, drop = FALSE]
      
      # Only calculate networklevel if matrix has appropriate dimensions and edges
      if (nrow(bpt_matx) > 0 && ncol(bpt_matx) > 0 && sum(bpt_matx) > 0) {
        tryCatch({
          bipartite_result <- networklevel(
            index = c("connectance", "nestedness", "NODF", "weighted connectance",
                      "number of species", "cluster coefficient", "niche overlap",
                      "partner diversity"),
            bpt_matx
          )
        }, error = function(e) {
          message("Warning: Could not calculate bipartite network properties: ", e$message)
        })
      } else {
        message("Warning: Bipartite matrix is empty or has no edges for ", site, " ", treatment)
      }
    }
  }
  
  # Add graph attributes
  my_graph <- add_node_attribute(graph = my_graph)
  my_graph <- add_link_attribute(graph = my_graph, tranmatx = tran_matrix)
  
  # Output files for visualization
  cyto_gephi_output(
    graph_with_all_attributes = my_graph,
    out_path = out_path,
    treatment = treatment,
    network_type = gsub("-", "_", network_type)
  )
  
  # Return network statistics
  network_stats <- list(
    Site = site,
    Treatment = treatment,
    Network_Type = network_type,
    Nodes = conn_nodes,
    Links = links,
    Positive_Links = p_link,
    Negative_Links = n_link,
    Prop_Positive = prop_p_link,
    R2_PowerLaw = r2,
    Avg_Degree = avgK,
    Avg_Clustering = avgCC,
    Geodesic_Distance = GD,
    Modules = modules,
    Modularity = M,
    Largest_Component = largest_connected
  )
  if (show_stats == TRUE) {
    return(network_stats)  
  }
  
}

# ==============================================================================
# Network Links Analysis and Plotting Functions (FIG_5)
# ==============================================================================

# Count the network links present in each plot. A link is present in a plot if
# both of its ASVs were detected there, and each link counts once per plot.
# plots: one row per plot (Sample_id, Site, Treatment) used to build the
#        networks. Plots whose network has no links of interest get a count of
#        0; site x treatment combinations with no network are left out.
calc_links_per_plot <- function(edge_df, df_combined, plots, soil_data,
                                filter_agg_corr = TRUE) {
  # Combinations with a network, taken before filtering for aggregate-correlated
  # links so that networks without any still contribute zeros
  networks <- edge_df %>% distinct(Site, Treatment)
  
  links <- edge_df
  if (filter_agg_corr) {
    links <- links %>% filter(category == "Y")
  }
  
  presence <- df_combined %>% distinct(ASV, Sample_id, Site, Treatment)
  
  counts <- links %>%
    distinct(Site, Treatment, Source, Target) %>%
    inner_join(presence, by = c("Source" = "ASV", "Site", "Treatment"),
               relationship = "many-to-many") %>%
    inner_join(presence, by = c("Target" = "ASV", "Site", "Treatment", "Sample_id")) %>%
    count(Sample_id, name = "n_links")
  
  plots %>%
    semi_join(networks, by = c("Site", "Treatment")) %>%
    left_join(counts, by = "Sample_id") %>%
    mutate(n_links = replace_na(n_links, 0L)) %>%
    left_join(soil_data, by = "Sample_id")
}

# Function to plot links vs WSA with linear regression
plot_links_linear <- function(data) {
    ggplot(data, aes(x = n_links, y = `WSA_%`)) +
      geom_point(aes(color = Treatment.x, shape = Site.x), size = 4) +
      geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 1) +
      stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~")),
               label.x.npc = "left", label.y.npc = "top", size = 4) +
      scale_color_manual(name = "Treatment",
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
      scale_shape_manual(name = "Site",
                         values = c("Northwest" = 17,
                                    "Central" = 16,
                                    "Southeast" = 15),
                         breaks = c("Northwest", "Central", "Southeast")) +
      labs(x = "Number of Network Links",
           y = "WSA (%)") +
      ylim(20, 90) +
      theme_bw() +
      theme(text = element_text(size = 14))
  }

# Function to plot links vs WSA with power law fit
plot_links_wsa <- function(data) {
  
  # Force use of base qr method to avoid brainGraph conflict
  assignInNamespace("qr.array", base::qr.default, ns = asNamespace("brainGraph"))

  data <- as.data.frame(data)
  data$WSA <- data$`WSA_%`
  
  # Fit power model: WSA ~ a * links^b
  power_model <- nls(WSA ~ a * n_links^b, 
                     data = data, 
                     start = list(a = 50, b = 0.5))
  
  # Get R²
  r_squared <- 1 - sum(residuals(power_model)^2) / sum((data$WSA - mean(data$WSA))^2)
  
  # Get p-value from F-test comparing to null model (intercept only)
  null_model <- lm(WSA ~ 1, data = data)
  f_stat <- ((deviance(null_model) - deviance(power_model)) / 2) / 
    (deviance(power_model) / df.residual(power_model))
  p_value <- pf(f_stat, 2, df.residual(power_model), lower.tail = FALSE)
  
  stat_label <- bquote(italic(R)^2 ~ "=" ~ .(round(r_squared, 3)) * ", " ~ italic(p) ~ .(if(p_value < 0.001) "< 0.001" else paste("=", round(p_value, 3))))  
  
  # Generate predictions for smooth curve
  pred_data <- data.frame(
    n_links = seq(min(data$n_links), 
                  max(data$n_links), 
                  length.out = 100)
  )
  pred_data$predicted <- predict(power_model, newdata = pred_data)
  
  ggplot(data, aes(x = n_links, y = WSA)) + 
    geom_point(aes(color = Treatment.x, shape = Site.x), size = 4) + 
    geom_line(data = pred_data, aes(x = n_links, y = predicted),
              color = "black", linewidth = 1) +
    annotate("text", x = -Inf, y = Inf, 
             label = deparse(stat_label), parse = TRUE,
             hjust = -0.1, vjust = 1.5, size = 4) +
    scale_color_manual(name = "Treatment",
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
    scale_shape_manual(name = "Site",
                       values = c("Northwest" = 17,
                                  "Central" = 16,
                                  "Southeast" = 15),
                       breaks = c("Northwest", "Central", "Southeast")) +
    labs(x = "Number of Network Links",
         y = "WSA (%)") +
    ylim(20, 90) +
    theme_bw() +
    theme(text = element_text(size = 14))
}

# Function to plot barplots by treatment
plot_treatment_barplot <- function(data) {
  # Calculate means and standard errors
  summary_data <- data %>% 
    group_by(Treatment.x) %>%
    summarise(
      mean_links = mean(n_links, na.rm = TRUE),
      se_links = sd(n_links, na.rm = TRUE) / sqrt(n()),
      .groups = "drop"
    ) %>%
    mutate(Treatment.x = factor(Treatment.x, levels = c("Maize", "Miscanthus", "Grass")))
  
  max_y <- max(summary_data$mean_links + summary_data$se_links)
  
  # Calculate p-values
  p_vals <- c(
    t.test(data$n_links[data$Treatment.x == "Maize"],
           data$n_links[data$Treatment.x == "Miscanthus"])$p.value,
    t.test(data$n_links[data$Treatment.x == "Maize"],
           data$n_links[data$Treatment.x == "Grass"])$p.value,
    t.test(data$n_links[data$Treatment.x == "Miscanthus"],
           data$n_links[data$Treatment.x == "Grass"])$p.value
  )
  
  # Filter for significant comparisons
  sig_comps <- list(c("Maize", "Miscanthus"), 
                    c("Maize", "Grass"), 
                    c("Miscanthus", "Grass"))
  sig_y <- c(max_y * 1.1, max_y * 1.25, max_y * 1.4)
  
  sig_comps <- sig_comps[p_vals < 0.05]
  sig_y <- sig_y[p_vals < 0.05]
  
  # Build base plot
  plot <- ggplot(data, aes(x = Treatment.x, y = n_links)) + 
    geom_col(data = summary_data, aes(y = mean_links, fill = Treatment.x)) +
    geom_errorbar(data = summary_data,
                  aes(y = mean_links, ymin = mean_links - se_links, ymax = mean_links + se_links),
                  width = 0.2) +
    scale_x_discrete(limits = c("Maize", "Miscanthus", "Grass"),
                     labels = c("Maize", "Miscanthus", "Turfgrass")) +
    scale_fill_manual(values = c("Grass" = "#1b9e77",
                                 "Maize" = "#d95f02",
                                 "Miscanthus" = "#7570b3")) +
    labs(x = "Treatment",
         y = "Network Links to\nAggregate-Correlated ASVs") +
    theme_bw() +
    theme(legend.position = "none",
          axis.title.x = element_blank()) +
    coord_cartesian(ylim = c(0, max_y * 1.55))
  
  # Add significant comparisons if any exist
  if(length(sig_comps) > 0) {
    plot <- plot + stat_compare_means(
      comparisons = sig_comps,
      method = "t.test",
      label = "p.signif",
      label.y = sig_y
    )
  }
  
  plot
}

# ==============================================================================
# Network Plotting Functions (FIG_5a-c)
# ==============================================================================
# These draw the co-occurrence networks with igraph and ggplot2, in place of
# the Gephi drawings used earlier. They read the node and edge tables that
# construct_network() writes to output/.

# Node fill colours (the colours used in the Gephi version of the figure)
network_node_colours <- c(
  "bacteria_corr" = "#018571",  # aggregate-correlated bacterial ASV
  "amf_corr"      = "#A6611A",  # aggregate-correlated AMF ASV
  "amf_other"     = "#DFC27D"   # other AMF ASV
)

# Darker shade of a colour, used for node outlines
darken_colour <- function(colour, factor = 0.7) {
  rgb_vals <- grDevices::col2rgb(colour) * factor
  grDevices::rgb(rgb_vals[1, ], rgb_vals[2, ], rgb_vals[3, ], maxColorValue = 255)
}

# Read the node and edge tables of one network written by construct_network().
# Node IDs get the site appended so that networks from different sites stay
# separate when they are drawn together.
read_network_tables <- function(site, treatment, network_type) {
  file_suffix <- gsub("-", "_", network_type)
  dir_path <- here("output", network_type, site)
  node_file <- file.path(dir_path, paste0(treatment, "_gephi_node_attribute_", file_suffix, ".csv"))
  edge_file <- file.path(dir_path, paste0(treatment, "_gephi_edge_attribute_", file_suffix, ".csv"))
  
  if (!file.exists(node_file) || !file.exists(edge_file)) {
    return(NULL)
  }
  
  nodes <- read_csv(node_file, show_col_types = FALSE) %>%
    select(ASV_id = Id)
  edges <- read_csv(edge_file, show_col_types = FALSE) %>%
    select(Source, Target, link_sign)
  
  list(nodes = nodes %>% mutate(Site = site),
       edges = edges %>% mutate(Site = site))
}

# Build the network drawn in one panel of Figure 5a-c: the networks from all
# sites for one treatment, with nodes filtered and coloured as follows.
#   Bacteria-Bacteria: aggregate-correlated bacterial ASVs only.
#   Bacteria-AMF:      ASVs with at least one link that involves an
#                      aggregate-correlated ASV, leaving out bacterial ASVs
#                      that are not themselves aggregate-correlated.
#   AMF-AMF:           all ASVs.
# In every network, aggregate-correlated AMF ASVs are brown and all other AMF
# ASVs are tan.
# corr_ids: aggregate-correlated ASVs with the amplicon appended
#           (e.g. "ASV63_16S", "ASV6_AMF").
build_network_panel_data <- function(treatment, network_type, sites, corr_ids) {
  tables <- lapply(sites, read_network_tables,
                   treatment = treatment, network_type = network_type)
  tables <- tables[!vapply(tables, is.null, logical(1))]
  if (length(tables) == 0) {
    stop("No network files found for ", treatment, " ", network_type,
         ". Run construct_network() first.")
  }
  
  nodes <- bind_rows(lapply(tables, function(tb) {
    # ASVs in a link with an aggregate-correlated ASV, at this site
    agg_edges <- tb$edges %>% filter(Source %in% corr_ids | Target %in% corr_ids)
    tb$nodes %>%
      mutate(on_agg_link = ASV_id %in% c(agg_edges$Source, agg_edges$Target))
  })) %>%
    mutate(
      name = paste(ASV_id, Site, sep = "_"),
      amplicon = sub(".*_", "", ASV_id),
      is_corr = ASV_id %in% corr_ids
    )
  
  edges <- bind_rows(lapply(tables, `[[`, "edges")) %>%
    mutate(from = paste(Source, Site, sep = "_"),
           to = paste(Target, Site, sep = "_"))
  
  if (network_type == "Bacteria-Bacteria") {
    nodes <- nodes %>%
      filter(is_corr) %>%
      mutate(group = "bacteria_corr")
  } else if (network_type == "Bacteria-AMF") {
    nodes <- nodes %>%
      filter(on_agg_link, !(amplicon == "16S" & !is_corr)) %>%
      mutate(group = case_when(amplicon == "16S" ~ "bacteria_corr",
                               is_corr ~ "amf_corr",
                               TRUE ~ "amf_other"))
  } else if (network_type == "AMF-AMF") {
    nodes <- nodes %>%
      mutate(group = ifelse(is_corr, "amf_corr", "amf_other"))
  }
  
  edges <- edges %>%
    filter(from %in% nodes$name, to %in% nodes$name) %>%
    select(from, to, link_sign)
  
  igraph::graph_from_data_frame(edges, directed = FALSE,
                        vertices = nodes %>% select(name, group))
}

# ForceAtlas2 layout (Jacomy et al. 2014, PLoS ONE 9:e98679), written in base R
# so the drawings need no software outside R. It uses the settings of the
# Gephi drawings this replaces: scaling 2, strong gravity 1, and "prevent
# overlap" (adjustSizes), with nodes of radius node_radius. Nodes repel each
# other in proportion to (degree + 1), linked nodes attract, and gravity pulls
# every node toward the centre, so separate components (e.g. one per site)
# pack into one round cluster. Movement per step is capped by a temperature
# that falls linearly to zero. Returns an n x 2 matrix of coordinates.
# Sum the rows of a two-column matrix by node index (helper for the layout)
sum_by_node <- function(values, node, n) {
  out <- matrix(0, n, 2)
  sums <- rowsum(values, node)
  out[as.integer(rownames(sums)), ] <- sums
  out
}

layout_forceatlas2 <- function(graph, iterations = 1500, scaling = 2,
                               gravity = 1, node_radius = 1, seed = 1) {
  n <- igraph::vcount(graph)
  set.seed(seed)
  pos <- matrix(runif(2 * n, -1, 1) * 2 * sqrt(n), ncol = 2)
  if (n < 2) return(pos * 0)
  
  mass <- igraph::degree(graph) + 1
  mass_prod <- outer(mass, mass)
  el <- igraph::as_edgelist(graph, names = FALSE)
  min_dist <- 2 * node_radius
  temp <- seq(2 * sqrt(n), 0, length.out = iterations)
  
  for (it in seq_len(iterations)) {
    # Repulsion between all pairs, much stronger when nodes overlap
    dx <- outer(pos[, 1], pos[, 1], "-")
    dy <- outer(pos[, 2], pos[, 2], "-")
    d <- sqrt(dx^2 + dy^2)
    diag(d) <- Inf
    d[d < 1e-9] <- 1e-9
    gap <- d - min_dist
    f_rep <- ifelse(gap > 0, scaling * mass_prod / gap, 100 * scaling * mass_prod)
    diag(f_rep) <- 0
    force <- cbind(rowSums(f_rep * dx / d), rowSums(f_rep * dy / d))
    
    # Attraction along edges, proportional to the gap between the two nodes
    if (nrow(el) > 0) {
      ex <- pos[el[, 2], 1] - pos[el[, 1], 1]
      ey <- pos[el[, 2], 2] - pos[el[, 1], 2]
      ed <- pmax(sqrt(ex^2 + ey^2), 1e-9)
      f_att <- pmax(ed - min_dist, 0) / ed
      att <- cbind(ex * f_att, ey * f_att)
      force <- force + sum_by_node(att, el[, 1], n) - sum_by_node(att, el[, 2], n)
    }
    
    # Strong gravity: proportional to distance from the centre
    force <- force - gravity * mass * pos
    
    # Move, capping each node's step at the current temperature
    len <- sqrt(rowSums(force^2))
    step <- pmin(1, temp[it] / pmax(len, 1e-9))
    pos <- pos + force * step
  }
  pos
}

# Lay out a network with layout_forceatlas2() and return node and edge tables
# for plotting. Coordinates are in units of the node radius, so networks with
# more nodes are drawn larger, as in Gephi.
layout_network <- function(graph, seed = 1) {
  xy <- layout_forceatlas2(graph, seed = seed)
  xy <- sweep(xy, 2, colMeans(xy))
  
  nodes <- tibble(name = igraph::V(graph)$name, group = igraph::V(graph)$group,
                  x = xy[, 1], y = xy[, 2])
  ends <- igraph::ends(graph, igraph::E(graph), names = FALSE)
  edges <- tibble(x = xy[ends[, 1], 1], y = xy[ends[, 1], 2],
                  xend = xy[ends[, 2], 1], yend = xy[ends[, 2], 2])
  list(nodes = nodes, edges = edges)
}

# Draw one laid-out network. lim is the half-width of the plotting area, so
# networks drawn with the same lim share a scale.
plot_network_panel <- function(net, lim, node_size = 2.6, edge_width = 0.15,
                               edge_alpha = 0.6) {
  # Draw the less common colours on top
  node_order <- names(sort(table(net$nodes$group), decreasing = TRUE))
  nodes <- net$nodes %>% arrange(match(group, node_order))
  
  ggplot() +
    geom_segment(data = net$edges,
                 aes(x = x, y = y, xend = xend, yend = yend),
                 colour = "black", linewidth = edge_width, alpha = edge_alpha) +
    geom_point(data = nodes,
               aes(x = x, y = y, fill = group, colour = group),
               shape = 21, size = node_size, stroke = 0.3) +
    scale_fill_manual(values = network_node_colours) +
    scale_colour_manual(values = darken_colour(network_node_colours) %>%
                          setNames(names(network_node_colours))) +
    coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim), expand = FALSE) +
    theme_void() +
    theme(legend.position = "none")
}

# Draw the three treatment networks (Maize, Miscanthus, Grass) of one network
# type on a shared scale. Returns a list of three ggplots.
plot_network_row <- function(network_type, sites, corr_ids,
                             treatments = c("Maize", "Miscanthus", "Grass"),
                             seed = 1, ...) {
  nets <- lapply(treatments, function(trt) {
    graph <- build_network_panel_data(trt, network_type, sites, corr_ids)
    layout_network(graph, seed = seed)
  })
  lim <- max(sapply(nets, function(n) max(abs(c(n$nodes$x, n$nodes$y))))) + 1.5
  lapply(nets, plot_network_panel, lim = lim, ...)
}
