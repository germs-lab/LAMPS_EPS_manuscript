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

construct_network <- function(site, treatment, network_type = "Bacteria-AMF", 
                              min_occurrence = 2, correlation_cutoff = 0.757,
                              show_stats = FALSE) {
  
  # Set output directory
  out_dir <- here("output/", network_type, "/", site)
  out_path <- paste0(out_dir, "/")
  
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  # Load data based on network type
  if (network_type == "Bacteria-AMF") {
    # Load both 16S and AMF data
    ps_16S <- readRDS(here("data", "LAMPS_EPS_16S.rds"))
    ps_16S <- subset_samples(ps_16S, Site == site & Treatment == treatment)
    otu_16S <- t(data.frame(otu_table(ps_16S)))
    rownames(otu_16S) <- paste0(rownames(otu_16S), "_16S")
    
    # Special case: for Northwest Miscanthus, remove A43M4 sample
    if (site == "Northwest" && treatment == "Miscanthus") {
      otu_16S <- otu_16S[, colnames(otu_16S) != "A43M4", drop = FALSE]
    }
    
    ps_AMF <- readRDS(here("data", "LAMPS_EPS_AMF.rds"))
    ps_AMF <- subset_samples(ps_AMF, Site == site & Treatment == treatment)
    otu_AMF <- t(data.frame(otu_table(ps_AMF)))
    rownames(otu_AMF) <- paste0(rownames(otu_AMF), "_AMF")
    
    otu_combined <- rbind(otu_16S, otu_AMF)
    
  } else if (network_type == "Bacteria-Bacteria") {
    # Load only 16S data
    ps_16S <- readRDS(here("data", "LAMPS_EPS_16S.rds"))
    ps_16S <- subset_samples(ps_16S, Site == site & Treatment == treatment)
    otu_combined <- t(data.frame(otu_table(ps_16S)))
    rownames(otu_combined) <- paste0(rownames(otu_combined), "_16S")
    
  } else if (network_type == "AMF-AMF") {
    # Load only AMF data
    ps_AMF <- readRDS(here("data", "LAMPS_EPS_AMF.rds"))
    ps_AMF <- subset_samples(ps_AMF, Site == site & Treatment == treatment)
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

# Calculate incomplete links (at least one ASV present in sample)
calc_incomplete_links <- function(edge_df, df_combined, soil_data, filter_agg_corr = TRUE) {
  data <- edge_df
  if (filter_agg_corr) {
    data <- data %>% filter(category == "Y")
  }
  
  data %>%
    left_join(df_combined %>% select(ASV, Sample_id, Site, Treatment),
              by = c("Source" = "ASV", "Site", "Treatment"),
              relationship = "many-to-many") %>%
    dplyr::rename(Sample_Source = Sample_id) %>%
    left_join(df_combined %>% select(ASV, Sample_id, Site, Treatment),
              by = c("Target" = "ASV", "Site", "Treatment"),
              relationship = "many-to-many") %>%
    dplyr::rename(Sample_Target = Sample_id) %>%
    mutate(
      matched_sample = coalesce(Sample_Source, Sample_Target),
      link_type = case_when(
        !is.na(Sample_Source) & !is.na(Sample_Target) ~ "complete",
        !is.na(Sample_Source) | !is.na(Sample_Target) ~ "incomplete",
        TRUE ~ "absent"
      )
    ) %>%
    filter(!is.na(matched_sample)) %>%
    group_by(matched_sample, Site, Treatment, link_type) %>%
    summarise(n_links = n(), .groups = "drop") %>%
    rename(Sample_id = matched_sample) %>%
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
         y = "Network Links") +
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
