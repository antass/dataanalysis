library(tidyverse)

# ============================================================================
# DATA LOADING (your existing code)
# ============================================================================
crispr_data <- read_csv("~/Desktop/Desktop Purgatory/CRISPRGeneEffect_processed_25Q3.csv")
ania_targets <- read_csv("~/Desktop/Desktop Purgatory/ania_targetid.csv") |>
  select(1:50) |>
  distinct() |>
  filter(
    CRISPR_depCL_frac < 0.4,
    is.na(CRISPR_PanDependency) | CRISPR_PanDependency == FALSE,
    is.na(RNAi_PanDependency) | RNAi_PanDependency == FALSE
  ) |>
  arrange(desc(CRISPR_Predictive_Accuracy))

ania_targets <- ania_targets |>
  bind_rows(tibble(symbol = "CSF2RB", name = "colony stimulating factor 2 receptor subunit beta"))

das_meta <- read_csv("~/Desktop/Desktop Purgatory/model_processed_subset_das.csv") |>
  filter(node_level == 0, node_source == "Oncotree") |>
  select(model_id, DAS_code, DAS_name, primary_disease, subtype_code, oncotree_lineage) |>
  distinct()

model_meta <- read_csv("~/Desktop/Desktop Purgatory/Model_processed_25Q3.csv") |>
  filter(node_level == 0, node_source == "Oncotree") |>
  select(model_id:oncotree_subtype, cell_line = model_id, oncotree_lineage,
         ccle_name, lineage = primary_disease, subtype_code, node_name) |>
  distinct()

your_data <- crispr_data |>
  left_join(model_meta) |>
  mutate(
    is_das = cell_line %in% das_meta$model_id,
    is_mine = gene %in% ania_targets$symbol
  ) |>
  filter(!is.na(oncotree_lineage))  # Remove NA lineages for cleaner analysis

# ============================================================================
# NEW: SINGLE-LINEAGE SPECIFICITY PIPELINE
# ============================================================================

# Step 1: Calculate per-lineage statistics for each gene
lineage_stats <- your_data %>%
  group_by(gene, oncotree_lineage) %>%
  summarise(
    n_lines = n(),
    mean_effect = mean(gene_effect, na.rm = TRUE),
    median_effect = median(gene_effect, na.rm = TRUE),
    sd_effect = sd(gene_effect, na.rm = TRUE),
    iqr_effect = IQR(gene_effect, na.rm = TRUE),
    n_dependent = sum(gene_effect < -0.5, na.rm = TRUE),  # Strong dependency threshold
    .groups = "drop"
  ) %>%
  filter(n_lines >= 3)  # Minimum sample size per lineage

# Step 2: Identify "hit" lineages (those with meaningful dependency)
# NOTE: RELAXED criteria to increase pool of candidates
hit_lineages <- lineage_stats %>%
  mutate(
    is_hit = (mean_effect < -0.4 & n_dependent >= 2) |  # RELAXED: was -0.5 & 3
             (median_effect < -0.5) |                    # RELAXED: was -0.6
             (n_dependent >= 4)                          # RELAXED: was 5
  )

# Step 3: Count how many lineages are "hits" per gene
lineage_hit_counts <- hit_lineages %>%
  group_by(gene) %>%
  summarise(
    n_hit_lineages = sum(is_hit),
    n_total_lineages = n(),
    .groups = "drop"
  )

# Step 4: For genes with exactly 1 hit lineage, calculate specificity metrics
single_lineage_genes <- lineage_hit_counts %>%
  filter(n_hit_lineages == 1) %>%
  pull(gene)

specificity_metrics <- hit_lineages %>%
  filter(gene %in% single_lineage_genes) %>%
  group_by(gene) %>%
  mutate(
    rank_by_mean = rank(mean_effect),
    is_best = rank_by_mean == 1
  ) %>%
  summarise(
    # Best (most dependent) lineage
    best_lineage = oncotree_lineage[is_best],
    best_mean = mean_effect[is_best],
    best_median = median_effect[is_best],
    best_iqr = iqr_effect[is_best],
    best_n_dependent = n_dependent[is_best],
    best_n_lines = n_lines[is_best],

    # Second-best lineage (for ratio calculation)
    second_mean = nth(mean_effect[rank_by_mean == 2], 1, default = 0),

    # All other lineages (background)
    median_of_others = median(mean_effect[!is_best]),
    max_of_others = max(mean_effect[!is_best]),
    sd_of_others = sd(mean_effect[!is_best]),

    # Specificity metrics
    ratio_best_to_second = best_mean / second_mean,  # Should be << 1 (both negative)
    separation_from_median = abs(best_mean - median_of_others),
    spread_ratio = best_iqr / median(iqr_effect[!is_best], na.rm = TRUE),

    .groups = "drop"
  )

# ============================================================================
# DIAGNOSTIC: Check candidates before applying stringent filters
# ============================================================================

diagnostic_genes <- specificity_metrics %>%
  filter(
    gene %in% ania_targets$symbol,
    best_lineage %in% das_meta$oncotree_lineage
  ) %>%
  arrange(desc(separation_from_median))

cat("\n=== DIAGNOSTIC: Ania targets in DAS lineages (BEFORE stringency filters) ===\n")
cat("Total candidates:", nrow(diagnostic_genes), "\n\n")
if (nrow(diagnostic_genes) > 0) {
  print(diagnostic_genes %>%
    select(gene, best_lineage, best_mean, best_n_dependent,
           median_of_others, separation_from_median,
           ratio_best_to_second, spread_ratio) %>%
    head(30), n = 30)
} else {
  cat("⚠️  WARNING: No genes found in both ania_targets AND DAS lineages!\n")
  cat("    Check if DAS lineages match oncotree_lineage values.\n")
}

# ============================================================================
# Step 5: Apply RELAXED filters for single-lineage specificity
# ============================================================================

highly_selective_targets <- specificity_metrics %>%
  filter(
    # Core biological filters (Tier 1 - RELAXED)
    best_mean < -0.25,              # RELAXED from -0.3 (allows slightly weaker dependencies)
    best_n_dependent >= 2,          # RELAXED from 3 (allows fewer dependent lines)
    median_of_others > -0.25,       # RELAXED from -0.3 (other lineages still non-dependent)

    # Specificity filters (Tier 2 - RELAXED)
    separation_from_median > 0.25,  # RELAXED from 0.4 (smaller gap acceptable)
    spread_ratio > 1.2,             # RELAXED from 1.5 (less emphasis on spread differences)

  ) %>%
  arrange(desc(separation_from_median))

# Step 6: Calculate effect size (RELAXED threshold)
selective_with_effect_size <- highly_selective_targets %>%
  left_join(
    lineage_stats %>%
      group_by(gene) %>%
      summarise(
        global_mad = mad(median_effect, na.rm = TRUE),
        global_median = median(median_effect, na.rm = TRUE),
        .groups = "drop"
      ),
    by = "gene"
  ) %>%
  mutate(
    effect_size = abs(best_median - global_median) / global_mad
  ) %>%
  filter(
    effect_size > 1.5 |  # RELAXED from 2.0
    (best_mean < -0.4 & separation_from_median > 0.3)  # OR strong dependency + good separation
  ) %>%
  arrange(desc(effect_size))

# ============================================================================
# ADDITIONAL QUALITY CHECKS
# ============================================================================

# Check for problematic genes (e.g., both Lymphoid and Myeloid hitting)
quality_check <- hit_lineages %>%
  filter(gene %in% selective_with_effect_size$gene, is_hit) %>%
  group_by(gene) %>%
  summarise(
    hit_lineages = paste(oncotree_lineage, collapse = ", "),
    n_hits = n(),
    .groups = "drop"
  ) %>%
  filter(n_hits > 1)  # Should be empty if filters work!

if (nrow(quality_check) > 0) {
  cat("⚠️  WARNING: These genes still have multiple hit lineages:\n")
  print(quality_check)
}

# ============================================================================
# FILTER FOR YOUR TARGETS & DAS LINEAGES
# ============================================================================

final_selective_targets <- selective_with_effect_size %>%
  filter(
    gene %in% ania_targets$symbol,
    best_lineage %in% das_meta$oncotree_lineage
  ) %>%
  left_join(
    ania_targets %>% select(symbol, name),
    by = c("gene" = "symbol")
  ) %>%
  select(
    gene, name, best_lineage,
    best_mean, best_n_dependent, best_n_lines,
    median_of_others, separation_from_median,
    ratio_best_to_second, effect_size,
    everything()
  )

# ============================================================================
# VISUALIZATION HELPER
# ============================================================================

# Function to plot a gene like your CSF2RB example
plot_lineage_specificity <- function(gene_name) {
  plot_data <- your_data %>%
    filter(gene == gene_name, !is.na(oncotree_lineage)) %>%
    mutate(
      oncotree_lineage = fct_reorder(oncotree_lineage, gene_effect, .fun = median)
    )

  ggplot(plot_data, aes(x = gene_effect, y = oncotree_lineage)) +
    geom_violin(aes(fill = oncotree_lineage), alpha = 0.6, scale = "width") +
    geom_jitter(width = 0, height = 0.1, alpha = 0.4, size = 1) +
    geom_vline(xintercept = c(-0.5, 0), linetype = "dashed", alpha = 0.3) +
    labs(
      title = paste(gene_name, "- Lineage Specificity"),
      x = "CRISPR Gene Effect (Chronos)",
      y = "Oncotree Lineage"
    ) +
    theme_minimal() +
    theme(legend.position = "none")
}

# Example usage:
# plot_lineage_specificity("CSF2RB")

# ============================================================================
# SUMMARY OUTPUT
# ============================================================================

cat("\n=== SINGLE-LINEAGE SPECIFICITY RESULTS (RELAXED FILTERS) ===\n")
cat("Total genes analyzed:", n_distinct(your_data$gene), "\n")
cat("Genes with exactly 1 hit lineage:", length(single_lineage_genes), "\n")
cat("Highly selective targets (post-filter):", nrow(selective_with_effect_size), "\n")
cat("Your targets in DAS lineages:", nrow(final_selective_targets), "\n\n")

# Print top results
print(final_selective_targets %>% select(1:8), n = 20)

# ============================================================================
# CUTOFF SUMMARY
# ============================================================================
cat("\n=== APPLIED CUTOFFS (RELAXED FROM ORIGINAL) ===\n")
cat("Hit lineage definition:\n")
cat("  - mean_effect < -0.4 (was -0.5) & n_dependent >= 2 (was 3)\n")
cat("  - OR median_effect < -0.5 (was -0.6)\n")
cat("  - OR n_dependent >= 4 (was 5)\n\n")
cat("Specificity filters:\n")
cat("  - best_mean < -0.25 (was -0.3)\n")
cat("  - best_n_dependent >= 2 (was 3)\n")
cat("  - median_of_others > -0.25 (was -0.3)\n")
cat("  - separation_from_median > 0.25 (was 0.4)\n")
cat("  - spread_ratio > 1.2 (was 1.5)\n")
cat("  - effect_size > 1.5 (was 2.0) OR strong dependency\n")
