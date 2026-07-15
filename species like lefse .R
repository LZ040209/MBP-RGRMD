# ==============================================================================
# Species-level LEfSe-like Differential Abundance Analysis with FDR Correction
#
# Description:
#   This script performs a LEfSe-inspired differential abundance analysis using 
#   non-parametric statistical tests (Kruskal-Wallis and Wilcoxon rank-sum tests) 
#   combined with Benjamin-Hochberg (BH) False Discovery Rate (FDR) correction and 
#   LDA-like effect size estimation.
#
# Inputs:
#   - k_abd.xls  (Kraken2 abundance profiling table)
#   - nr_abd.xls (RefSeq non-redundant database mapping abundance table)
#   - s_abd.xls  (RGRMD database mapping abundance table)
#
# Statistical Thresholds:
#   - Adjusted Kruskal-Wallis p-value < 0.05
#   - Adjusted Wilcoxon p-value < 0.05
#   - Absolute LDA Score >= 2.0
# ==============================================================================

rm(list = ls())
options(bitmapType = "cairo")

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readxl)
  library(readr)
  library(tibble)
})

# ==============================================================================
# 0. Global Parameters
# ==============================================================================

input_files <- list(
  Kraken2 = "k_abd.xls",
  NR      = "nr_abd.xls",
  S       = "s_abd.xls"
)

output_dir <- "LEfSe_species_only_results_FDR"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

lda_threshold <- 2.0
p_threshold <- 0.05
fdr_threshold <- 0.05

# Use BH FDR-adjusted p-values as the formal screening criteria
use_fdr_filter <- TRUE

# Number of top differentially abundant species to plot for each breed
top_n_each_group <- 10

# Set to TRUE if input contains raw reads count instead of relative abundance
renormalize_to_relative_abundance <- FALSE

# Toggle to filter out viral taxonomic assignments
filter_virus_flag <- TRUE

# Toggle to save output figures as SVG format
save_svg <- FALSE

# ==============================================================================
# 1. Experimental Design (Metadata / Group Info)
# ==============================================================================

group_info <- data.frame(
  Sample = c(
    "SRR21118933", "SRR21118932", "SRR21118921", "SRR21118916", "SRR21118915",
    "SRR21118914", "SRR21118913", "SRR21118912", "SRR21118911", "SRR21118910",
    "SRR21118931", "SRR21118930", "SRR21118929", "SRR21118928", "SRR21118927",
    "SRR21118926", "SRR21118925", "SRR21118924", "SRR21118923", "SRR21118922",
    "SRR21118920", "SRR21118919", "SRR21118918", "SRR21118917"
  ),
  Group = c(
    "Jersey", "Jersey", "Jersey", "Jersey", "Jersey", "Jersey", "Jersey", 
    "Jersey", "Jersey", "Jersey", "Jersey", "Jersey", "Holstein", "Holstein", 
    "Holstein", "Holstein", "Holstein", "Holstein", "Holstein", "Holstein", 
    "Holstein", "Holstein", "Holstein", "Holstein"
  ),
  stringsAsFactors = FALSE
)

group_info$Group <- factor(group_info$Group, levels = c("Jersey", "Holstein"))

# ==============================================================================
# 2. File Ingestion Function
# ==============================================================================

read_abundance_file <- function(file_path) {
  message("Ingesting abundance file: ", file_path)
  
  # Stepwise attempt to read Excel, TSV, or CSV
  dat <- tryCatch({
    as.data.frame(readxl::read_excel(file_path), check.names = FALSE)
  }, error = function(e) {
    tryCatch({
      read.delim(file_path, header = TRUE, sep = "\t", check.names = FALSE, quote = "", comment.char = "")
    }, error = function(e2) {
      read.csv(file_path, header = TRUE, check.names = FALSE)
    })
  })
  
  if (is.null(dat) || ncol(dat) <= 1) {
    stop("Failed to parse file: ", file_path)
  }
  
  # Standardize first column name
  colnames(dat)[1] <- "classification"
  dat$classification <- as.character(dat$classification)
  
  # Remove empty or NA rows
  dat <- dat %>% 
    filter(!is.na(classification), classification != "")
  
  message("Parsed dimensions: ", nrow(dat), " features x ", ncol(dat) - 1, " samples.")
  return(dat)
}

# ==============================================================================
# 3. Virus Filtering Module
# ==============================================================================

filter_viruses <- function(dat) {
  virus_keywords <- c(
    "Viruses", "virus", "viral", "Virion", "Phage", "phage", "Bacteriophage", 
    "bacteriophage", "Caudovirales", "Uroviricota", "Duplodnaviria", 
    "Monodnaviria", "Riboviria", "Varidnaviria", "Mimiviridae", 
    "Phycodnaviridae", "Herpesviridae", "Retroviridae", "Orthomyxoviridae", 
    "Paramyxoviridae", "Adenoviridae", "Papillomaviridae", "Polyomaviridae", 
    "Poxviridae", "Picornaviridae", "Coronaviridae", "Flaviviridae", 
    "Togaviridae", "Rhabdoviridae", "Siphoviridae", "Myoviridae", "Podoviridae"
  )
  
  pattern <- paste(virus_keywords, collapse = "|")
  virus_rows <- grep(pattern, dat$classification, ignore.case = TRUE)
  
  if (length(virus_rows) > 0) {
    message("Identified and removing ", length(virus_rows), " virus-associated features.")
    dat <- dat[-virus_rows, , drop = FALSE]
  } else {
    message("No virus-associated features detected.")
  }
  
  return(dat)
}

# ==============================================================================
# 4. High-Performance Taxonomy Parser (Tidyverse-optimized)
# ==============================================================================

parse_taxonomy_table <- function(classification_vec) {
  # Direct vectorized parsing using tidyr::separate for faster execution and clearer code
  tax_df <- data.frame(Raw = classification_vec, stringsAsFactors = FALSE) %>%
    mutate(Clean = gsub("[|]", ";", Raw)) %>%
    separate(
      Clean, 
      into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
      sep = ";", 
      fill = "right", 
      remove = FALSE
    ) %>%
    mutate(across(c(Kingdom, Phylum, Class, Order, Family, Genus, Species), ~ {
      val <- sub("^[dpcofgs]__", "", .x)
      val <- trimws(val)
      ifelse(val == "" | is.na(val), NA_character_, val)
    })) %>%
    select(Kingdom, Phylum, Class, Order, Family, Genus, Species)
  
  return(as.data.frame(tax_df))
}

# ==============================================================================
# 5. Species-Level Extraction
# ==============================================================================

filter_species_level <- function(dat, method_name) {
  tax <- parse_taxonomy_table(dat$classification)
  dat_with_tax <- cbind(dat, tax)
  
  n_before <- nrow(dat_with_tax)
  dat_species <- dat_with_tax %>% filter(!is.na(Species), Species != "")
  n_after <- nrow(dat_species)
  
  message(method_name, " Species-Level Filtering Summary:")
  message("  Input features: ", n_before)
  message("  Retained species: ", n_after)
  message("  Discarded non-species: ", n_before - n_after)
  
  if (n_after == 0) {
    stop("No species-level taxonomy ('s__') detected in workflow: ", method_name)
  }
  
  return(dat_species)
}

# ==============================================================================
# 6. Abundance Matrix Stabilization
# ==============================================================================

prepare_species_abundance_table <- function(file_path, method_name) {
  message("\n", paste(rep("#", 60), collapse = ""))
  message("Processing pipeline: ", method_name)
  message("Input path: ", file_path)
  message(paste(rep("#", 60), collapse = ""))
  
  dat <- read_abundance_file(file_path)
  
  if (filter_virus_flag) {
    dat <- filter_viruses(dat)
  }
  
  dat <- filter_species_level(dat, method_name)
  sample_cols <- intersect(group_info$Sample, colnames(dat))
  
  missing_samples <- setdiff(group_info$Sample, colnames(dat))
  if (length(missing_samples) > 0) {
    warning("Following samples are missing in dataset ", method_name, ": ", paste(missing_samples, collapse = ", "))
  }
  
  if (length(sample_cols) < 2) {
    stop("Insufficient overlapping samples in dataset: ", method_name)
  }
  
  # Extract and force numeric conversion of abundance matrix
  abundance <- as.data.frame(lapply(dat[, sample_cols, drop = FALSE], function(x) as.numeric(as.character(x))))
  colnames(abundance) <- sample_cols
  
  # Handle NA or negative values safely
  abundance[is.na(abundance)] <- 0
  abundance[abundance < 0] <- 0
  
  # Perform normalization if toggled
  if (renormalize_to_relative_abundance) {
    abundance <- as.data.frame(apply(abundance, 2, function(x) {
      total <- sum(x, na.rm = TRUE)
      if (total == 0) rep(0, length(x)) else x / total
    }))
    colnames(abundance) <- sample_cols
  }
  
  # Eliminate inactive features
  active_rows <- rowSums(abundance, na.rm = TRUE) > 0
  dat <- dat[active_rows, , drop = FALSE]
  abundance <- abundance[active_rows, , drop = FALSE]
  
  feature_id <- make.unique(dat$classification, sep = "_dup")
  species_label <- make.unique(dat$Species, sep = "_dup")
  rownames(abundance) <- feature_id
  
  meta_tax <- data.frame(
    Method = method_name,
    Feature_ID = feature_id,
    Species = species_label,
    Species_raw = dat$Species,
    classification = dat$classification,
    Kingdom = dat$Kingdom,
    Phylum = dat$Phylum,
    Class = dat$Class,
    Order = dat$Order,
    Family = dat$Family,
    Genus = dat$Genus,
    stringsAsFactors = FALSE
  )
  rownames(meta_tax) <- feature_id
  
  message("Cleaned species dataset dimensions: ", nrow(abundance), " species x ", ncol(abundance), " samples.")
  
  write.csv(
    cbind(meta_tax, abundance),
    file.path(output_dir, paste0(method_name, "_species_abundance_table.csv")),
    row.names = FALSE
  )
  
  return(list(abundance = abundance, taxonomy = meta_tax))
}

# ==============================================================
# 7. Non-parametric Statistical Computations
# ==============================================================

safe_kw_test <- function(x, groups) {
  tryCatch({
    if (length(unique(x)) <= 1) return(1.0)
    kruskal.test(x ~ groups)$p.value
  }, error = function(e) 1.0)
}

safe_wilcox_test <- function(x, groups) {
  tryCatch({
    holstein_vals <- x[groups == "Holstein"]
    jersey_vals <- x[groups == "Jersey"]
    if (length(unique(holstein_vals)) <= 1 && length(unique(jersey_vals)) <= 1) return(1.0)
    wilcox.test(holstein_vals, jersey_vals, exact = FALSE)$p.value
  }, error = function(e) 1.0)
}

calculate_log2fc <- function(x, groups) {
  mean_holstein <- mean(x[groups == "Holstein"], na.rm = TRUE)
  mean_jersey <- mean(x[groups == "Jersey"], na.rm = TRUE)
  log2((mean_holstein + 1e-10) / (mean_jersey + 1e-10))
}

# ==============================================================
# 8. LDA Effect Size Estimation
# ==============================================================

calculate_lda_score <- function(x, groups) {
  x_log <- log10(x + 1e-10)
  holstein_vals <- x_log[groups == "Holstein"]
  jersey_vals <- x_log[groups == "Jersey"]
  
  mean_holstein <- mean(holstein_vals, na.rm = TRUE)
  mean_jersey <- mean(jersey_vals, na.rm = TRUE)
  var_holstein <- var(holstein_vals, na.rm = TRUE)
  var_jersey <- var(jersey_vals, na.rm = TRUE)
  
  if (is.na(var_holstein)) var_holstein <- 0
  if (is.na(var_jersey)) var_jersey <- 0
  
  n_holstein <- length(holstein_vals)
  n_jersey <- length(jersey_vals)
  
  pooled_sd <- sqrt(
    ((n_holstein - 1) * var_holstein + (n_jersey - 1) * var_jersey) / 
      max((n_holstein + n_jersey - 2), 1)
  )
  if (is.na(pooled_sd) || pooled_sd == 0) pooled_sd <- 1e-6
  
  effect_size <- abs(mean_holstein - mean_jersey) / pooled_sd
  lda_score <- log10(effect_size + 1) * 3
  direction <- ifelse(mean_holstein > mean_jersey, 1, -1)
  
  return(direction * lda_score)
}

# ==============================================================
# 9. Execution Core: LEfSe Analysis Pipeline
# ==============================================================

run_species_lefse_analysis <- function(prepared_obj, method_name) {
  abundance <- prepared_obj$abundance
  taxonomy  <- prepared_obj$taxonomy
  sample_cols <- colnames(abundance)
  
  group_df <- group_info %>%
    filter(Sample %in% sample_cols) %>%
    arrange(match(Sample, sample_cols))
  
  abundance <- abundance[, group_df$Sample, drop = FALSE]
  groups <- group_df$Group
  
  message("\nLaunching Species-Level Differential Analysis for: ", method_name)
  print(table(groups))
  
  result <- data.frame(
    Method = method_name,
    Feature_ID = rownames(abundance),
    Species = taxonomy[rownames(abundance), "Species"],
    Species_raw = taxonomy[rownames(abundance), "Species_raw"],
    classification = taxonomy[rownames(abundance), "classification"],
    Kingdom = taxonomy[rownames(abundance), "Kingdom"],
    Phylum = taxonomy[rownames(abundance), "Phylum"],
    Class = taxonomy[rownames(abundance), "Class"],
    Order = taxonomy[rownames(abundance), "Order"],
    Family = taxonomy[rownames(abundance), "Family"],
    Genus = taxonomy[rownames(abundance), "Genus"],
    Mean_Holstein = apply(abundance, 1, function(x) mean(x[groups == "Holstein"], na.rm = TRUE)),
    Mean_Jersey = apply(abundance, 1, function(x) mean(x[groups == "Jersey"], na.rm = TRUE)),
    Log2FC_Holstein_vs_Jersey = apply(abundance, 1, function(x) calculate_log2fc(x, groups)),
    KW_p_value = apply(abundance, 1, function(x) safe_kw_test(x, groups)),
    Wilcoxon_p_value = apply(abundance, 1, function(x) safe_wilcox_test(x, groups)),
    LDA_Score = apply(abundance, 1, function(x) calculate_lda_score(x, groups)),
    stringsAsFactors = FALSE
  )
  
  # Apply FDR adjustment
  result$KW_p_adjusted <- p.adjust(result$KW_p_value, method = "BH")
  result$Wilcoxon_p_adjusted <- p.adjust(result$Wilcoxon_p_value, method = "BH")
  result$Enriched_in <- ifelse(result$LDA_Score > 0, "Holstein", "Jersey")
  
  # Apply Significance Toggles (FDR vs Raw p-values)
  if (use_fdr_filter) {
    result$Significant <- result$KW_p_adjusted < fdr_threshold &
      result$Wilcoxon_p_adjusted < fdr_threshold &
      abs(result$LDA_Score) >= lda_threshold
  } else {
    result$Significant <- result$KW_p_value < p_threshold &
      result$Wilcoxon_p_value < p_threshold &
      abs(result$LDA_Score) >= lda_threshold
  }
  
  result <- result %>% arrange(desc(Significant), desc(abs(LDA_Score)))
  significant_result <- result %>% filter(Significant) %>% arrange(desc(abs(LDA_Score)))
  
  message("Differential Species Identified: ", nrow(significant_result))
  message("  Holstein enriched: ", sum(significant_result$Enriched_in == "Holstein"))
  message("  Jersey enriched: ", sum(significant_result$Enriched_in == "Jersey"))
  
  write.csv(result, file.path(output_dir, paste0(method_name, "_species_lefse_full_results.csv")), row.names = FALSE)
  write.csv(significant_result, file.path(output_dir, paste0(method_name, "_species_lefse_significant_results.csv")), row.names = FALSE)
  
  return(list(
    full_results = result,
    significant_results = significant_result,
    abundance = abundance,
    groups = groups
  ))
}

# ==============================================================
# 10. Visual Representation: LDA Score Barplots
# ==============================================================

plot_lda_bar_top10_each_group <- function(sig_result, method_name) {
  if (nrow(sig_result) == 0) {
    message("No significant features for ", method_name, ". Skipping plotting phase.")
    return(NULL)
  }
  
  holstein_top <- sig_result %>%
    filter(Enriched_in == "Holstein") %>%
    arrange(desc(abs(LDA_Score))) %>%
    slice_head(n = top_n_each_group)
  
  jersey_top <- sig_result %>%
    filter(Enriched_in == "Jersey") %>%
    arrange(desc(abs(LDA_Score))) %>%
    slice_head(n = top_n_each_group)
  
  plot_df <- bind_rows(jersey_top, holstein_top)
  if (nrow(plot_df) == 0) return(NULL)
  
  plot_df <- plot_df %>% mutate(Species_plot = make.unique(Species, sep = "_dup"))
  plot_df$Species_plot <- factor(plot_df$Species_plot, levels = plot_df$Species_plot[order(plot_df$LDA_Score)])
  
  p <- ggplot(plot_df, aes(x = Species_plot, y = LDA_Score, fill = Enriched_in)) +
    geom_col(width = 0.7) +
    coord_flip() +
    scale_fill_manual(values = c("Jersey" = "#2f2f2f", "Holstein" = "#972b1d")) +
    geom_hline(yintercept = 0, linewidth = 0.4, color = "black") +
    labs(x = NULL, y = "LDA score", fill = "Enriched in") +
    theme_bw() +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      axis.text.y = element_text(size = 8, face = "bold"),
      axis.text.x = element_text(size = 9),
      axis.title.x = element_text(size = 11, face = "bold"),
      legend.position = "bottom",
      legend.title = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 9),
      plot.margin = margin(0.5, 0.8, 0.5, 0.5, "cm")
    )
  
  ggsave(file.path(output_dir, paste0(method_name, "_species_LDA_top10_Holstein_Jersey.png")), p, width = 7.5, height = 8, dpi = 300, bg = "white")
  ggsave(file.path(output_dir, paste0(method_name, "_species_LDA_top10_Holstein_Jersey.pdf")), p, width = 7.5, height = 8, bg = "white")
  
  if (save_svg) {
    ggsave(file.path(output_dir, paste0(method_name, "_species_LDA_top10_Holstein_Jersey.svg")), p, width = 7.5, height = 8, bg = "white")
  }
  
  write.csv(plot_df, file.path(output_dir, paste0(method_name, "_species_LDA_top10_Holstein_Jersey_plot_data.csv")), row.names = FALSE)
  return(p)
}

# ==============================================================
# 11. Individual Pipeline Metrics Consolidation
# ==============================================================

summarize_species_one_method <- function(sig_result, method_name) {
  holstein_species <- unique(sig_result$Species_raw[sig_result$Enriched_in == "Holstein"])
  jersey_species <- unique(sig_result$Species_raw[sig_result$Enriched_in == "Jersey"])
  
  holstein_species <- holstein_species[!is.na(holstein_species) & holstein_species != ""]
  jersey_species <- jersey_species[!is.na(jersey_species) & jersey_species != ""]
  shared_breed_species <- intersect(holstein_species, jersey_species)
  
  summary_df <- data.frame(
    Method = method_name,
    Holstein_Feature_Count = nrow(sig_result %>% filter(Enriched_in == "Holstein")),
    Jersey_Feature_Count = nrow(sig_result %>% filter(Enriched_in == "Jersey")),
    Total_Feature_Count = nrow(sig_result),
    Holstein_Unique_Species_Count = length(holstein_species),
    Jersey_Unique_Species_Count = length(jersey_species),
    Total_Unique_Species_Count = length(unique(c(holstein_species, jersey_species))),
    Shared_Holstein_Jersey_Species_Count = length(shared_breed_species),
    stringsAsFactors = FALSE
  )
  
  write.csv(summary_df, file.path(output_dir, paste0(method_name, "_species_summary.csv")), row.names = FALSE)
  return(summary_df)
}

# ==============================================================
# 12. Tri-Pipeline Shared Differential Species Profiling
# ==============================================================

analyze_shared_species_three_methods <- function(all_sig_results) {
  methods <- names(all_sig_results)
  shared_summary <- data.frame()
  shared_detail <- data.frame()
  
  for (direction in c("Holstein", "Jersey")) {
    species_list <- lapply(methods, function(m) {
      df <- all_sig_results[[m]]
      sp <- unique(df$Species_raw[df$Enriched_in == direction])
      sp[!is.na(sp) & sp != ""]
    })
    names(species_list) <- methods
    shared_species <- Reduce(intersect, species_list)
    
    tmp_sum <- data.frame(
      Enriched_in = direction,
      Kraken2_Unique_Species_Count = length(species_list[["Kraken2"]]),
      NR_Unique_Species_Count = length(species_list[["NR"]]),
      S_Unique_Species_Count = length(species_list[["S"]]),
      Shared_by_Three_Methods = length(shared_species),
      stringsAsFactors = FALSE
    )
    shared_summary <- rbind(shared_summary, tmp_sum)
    
    if (length(shared_species) > 0) {
      for (sp in shared_species) {
        detail_row <- data.frame(
          Enriched_in = direction, Species = sp,
          Kraken2_LDA = NA_real_, Kraken2_KW_p_adjusted = NA_real_, Kraken2_Wilcoxon_p_adjusted = NA_real_, Kraken2_Log2FC = NA_real_,
          NR_LDA = NA_real_, NR_KW_p_adjusted = NA_real_, NR_Wilcoxon_p_adjusted = NA_real_, NR_Log2FC = NA_real_,
          S_LDA = NA_real_, S_KW_p_adjusted = NA_real_, S_Wilcoxon_p_adjusted = NA_real_, S_Log2FC = NA_real_,
          stringsAsFactors = FALSE
        )
        
        for (m in methods) {
          df <- all_sig_results[[m]]
          sub_df <- df %>% filter(Enriched_in == direction, Species_raw == sp)
          
          if (nrow(sub_df) > 0) {
            sub_df <- sub_df[which.max(abs(sub_df$LDA_Score)), , drop = FALSE]
            detail_row[[paste0(m, "_LDA")]] <- sub_df$LDA_Score
            detail_row[[paste0(m, "_KW_p_adjusted")]] <- sub_df$KW_p_adjusted
            detail_row[[paste0(m, "_Wilcoxon_p_adjusted")]] <- sub_df$Wilcoxon_p_adjusted
            detail_row[[paste0(m, "_Log2FC")]] <- sub_df$Log2FC_Holstein_vs_Jersey
          }
        }
        shared_detail <- rbind(shared_detail, detail_row)
      }
    }
  }
  
  write.csv(shared_summary, file.path(output_dir, "shared_species_summary_three_methods.csv"), row.names = FALSE)
  write.csv(shared_detail, file.path(output_dir, "shared_species_detail_three_methods.csv"), row.names = FALSE)
  return(list(summary = shared_summary, detail = shared_detail))
}

# ==============================================================
# 13. Pairwise Shared Differential Species Profiling
# ==============================================================

analyze_pairwise_shared_species <- function(all_sig_results) {
  methods <- names(all_sig_results)
  method_pairs <- combn(methods, 2, simplify = FALSE)
  pairwise_summary <- data.frame()
  pairwise_detail <- data.frame()
  
  for (pair in method_pairs) {
    m1 <- pair[1]
    m2 <- pair[2]
    
    for (direction in c("Holstein", "Jersey")) {
      df1 <- all_sig_results[[m1]]
      df2 <- all_sig_results[[m2]]
      
      species1 <- unique(df1$Species_raw[df1$Enriched_in == direction])
      species2 <- unique(df2$Species_raw[df2$Enriched_in == direction])
      species1 <- species1[!is.na(species1) & species1 != ""]
      species2 <- species2[!is.na(species2) & species2 != ""]
      
      shared_species <- intersect(species1, species2)
      
      pairwise_summary <- rbind(
        pairwise_summary,
        data.frame(
          Method_1 = m1, Method_2 = m2, Enriched_in = direction,
          Method_1_Unique_Species_Count = length(species1),
          Method_2_Unique_Species_Count = length(species2),
          Shared_Unique_Species_Count = length(shared_species),
          stringsAsFactors = FALSE
        )
      )
      
      if (length(shared_species) > 0) {
        pairwise_detail <- rbind(
          pairwise_detail,
          data.frame(Method_1 = m1, Method_2 = m2, Enriched_in = direction, Species = shared_species, stringsAsFactors = FALSE)
        )
      }
    }
  }
  
  write.csv(pairwise_summary, file.path(output_dir, "pairwise_shared_species_summary.csv"), row.names = FALSE)
  write.csv(pairwise_detail, file.path(output_dir, "pairwise_shared_species_detail.csv"), row.names = FALSE)
  return(list(summary = pairwise_summary, detail = pairwise_detail))
}

# ==============================================================
# 14. Execution Pipeline Trigger
# ==============================================================

prepared_list <- list()
lefse_results <- list()
species_summaries <- list()

for (method_name in names(input_files)) {
  file_path <- input_files[[method_name]]
  
  prepared_obj <- prepare_species_abundance_table(file_path = file_path, method_name = method_name)
  prepared_list[[method_name]] <- prepared_obj
  
  lefse_obj <- run_species_lefse_analysis(prepared_obj = prepared_obj, method_name = method_name)
  lefse_results[[method_name]] <- lefse_obj
  
  plot_lda_bar_top10_each_group(sig_result = lefse_obj$significant_results, method_name = method_name)
  species_summaries[[method_name]] <- summarize_species_one_method(sig_result = lefse_obj$significant_results, method_name = method_name)
}

# ==============================================================
# 15. Combined Analytical Outputs & Statistics Export
# ==============================================================

all_full <- bind_rows(lapply(lefse_results, function(x) x$full_results))
all_sig  <- bind_rows(lapply(lefse_results, function(x) x$significant_results))

write.csv(all_full, file.path(output_dir, "ALL_methods_species_lefse_full_results.csv"), row.names = FALSE)
write.csv(all_sig, file.path(output_dir, "ALL_methods_species_lefse_significant_results.csv"), row.names = FALSE)

all_species_summary <- bind_rows(species_summaries)
write.csv(all_species_summary, file.path(output_dir, "ALL_methods_species_summary.csv"), row.names = FALSE)

all_sig_results <- lapply(lefse_results, function(x) x$significant_results)
shared_three <- analyze_shared_species_three_methods(all_sig_results)
pairwise_shared <- analyze_pairwise_shared_species(all_sig_results)

# ==============================================================
# 16. Execution Diagnostics & Log Console
# ==============================================================

message("\n", paste(rep("=", 60), collapse = ""))
message("Species-level FDR-based LEfSe-like Differential Abundance Analysis Complete!")
message("Target output directory: ", output_dir)
message(paste(rep("=", 60), collapse = ""))

message("\nConfigured Thresholds:")
message("  Adjusted Kruskal-Wallis p-value < ", fdr_threshold)
message("  Adjusted Wilcoxon p-value < ", fdr_threshold)
message("  Absolute LDA Score >= ", lda_threshold)

message("\nSignificant Differential Species Feature Count by Pipeline:")
for (m in names(lefse_results)) {
  sig <- lefse_results[[m]]$significant_results
  message("  ", m, ": Total = ", nrow(sig), " | Holstein Enriched = ", sum(sig$Enriched_in == "Holstein"), " | Jersey Enriched = ", sum(sig$Enriched_in == "Jersey"))
}

message("\nSummary Statistics Across Pipelines:")
print(all_species_summary)

message("\nOverlap Metrics Across All Three Pipelines:")
print(shared_three$summary)

message("\nExported Core Files:")
message("  1. *_species_abundance_table.csv")
message("  2. *_species_lefse_full_results.csv")
message("  3. *_species_lefse_significant_results.csv")
message("  4. *_species_LDA_top10_Holstein_Jersey.png/pdf")
if (save_svg) {
  message("  5. *_species_LDA_top10_Holstein_Jersey.svg")
}
message("  5. *_species_LDA_top10_Holstein_Jersey_plot_data.csv")
message("  6. ALL_methods_species_lefse_full_results.csv")
message("  7. ALL_methods_species_lefse_significant_results.csv")
message("  8. ALL_methods_species_summary.csv")
message("  9. shared_species_summary_three_methods.csv")
message("  10. shared_species_detail_three_methods.csv")
message("  11. pairwise_shared_species_summary.csv")
message("  12. pairwise_shared_species_detail.csv")
