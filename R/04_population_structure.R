# =============================================================================
# Population structure and autozygosity
#
# Thesis: Chapter II, 2.3.5 (FROH and PHET vs. genome-wide PCs) and the
#         sensitivity analysis excluding donors whose self-reported ethnicity
#         differs from their genetically assigned group (Supplementary Table S.2)
#
# Inputs : cfg$array_pca_eigenvec, cfg$plink_roh_segments, cfg$donor_table,
#          cfg$array_covariates_51k, cfg$exome_population_pca_54k, cfg$id_linkage,
#          cfg$consortium_roh_donors
# Outputs: FIG_DIR/Fig_2.3.5_*.png, OUT_DIR/r2_7f_sensitivity_ethnicity*.csv
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

hom_data <- read.table(cfg$plink_roh_segments, header = TRUE, stringsAsFactors = FALSE)
ind_data_complete <- read.csv(cfg$donor_table)

# ---- Genome-wide PCA of the array data (PLINK --pca on the IBD-pruned SNP set) ----
pca_data <- fread(cfg$array_pca_eigenvec, header = FALSE)
colnames(pca_data) <- c("FID", "IID", paste0("PC", 1:(ncol(pca_data) - 2)))
pca_data <- merge(pca_data, ind_data_complete[, c("IID", "ethnicity")], by = "IID", all.x = TRUE)

ibd_pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, color = ethnicity)) +
  geom_point(alpha = 0.4) +
  scale_color_manual(values = c("Other" = "gray", "British - Pakistani" = "#0088CC", "British - Bangladeshi" = "#9BC83D")) +
  labs(title = "PCA - Genetic Structure by IBD (All G&H Donors)", x = "PC1", y = "PC2", color = "Ethnicity") +
  theme_minimal()+
  theme(
    axis.text.x = element_text(size = 20),
    axis.text.y = element_text(size = 20),
    panel.grid = element_blank(),
    legend.position = "right",
    
    plot.title = element_text(
      size = 26,
      face = "bold"
    ),
    legend.title = element_text(
      size = 22,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 22
    ),
    
    axis.title.x = element_text(
      size = 22
    ),
    axis.title.y = element_text(
      size = 22
    )
  ) 

ggsave(file.path(FIG_DIR, "Fig_2.3.5_array_PCA_by_ethnicity.png"), plot = ibd_pca_plot, width = 7.5, height = 6, dpi = 300, bg = "white")

# ---- FROH and PHET in relation to population structure -----------------------
# ------------------------------------------------------------
# 1. Helper function to clean IDs
# ------------------------------------------------------------

clean_id <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("\\s+", "", x)
  x <- gsub("-", "", x)
  x[x == ""] <- NA
}

# ------------------------------------------------------------
# 2. Clean PCA data
# pca_data contains: FID, IID, ethnicity, PC1, PC2, ..., PC20
# ------------------------------------------------------------

pc_cols <- paste0("PC", 1:20)
pc_cols <- pc_cols[pc_cols %in% names(pca_data)]

pca_clean <- pca_data %>%
  dplyr::mutate(
    FID = clean_id(FID),
    IID = clean_id(IID),
    ethnicity = as.character(ethnicity)
  ) %>%
  dplyr::mutate(
    dplyr::across(dplyr::all_of(pc_cols), as.numeric)
  )

cat("\nPCA donors:", dplyr::n_distinct(pca_clean$IID), "\n")
cat("PC columns found:", paste(pc_cols, collapse = ", "), "\n")
cat("\nEthnicity counts in PCA data:\n")
print(table(pca_clean$ethnicity, useNA = "ifany"))

# ------------------------------------------------------------
# 3. Clean hom_data
# hom_data contains: FID, IID, KB, NSNP, Density, PHOM, PHET
# One row = one ROH segment
# ------------------------------------------------------------

hom_clean <- hom_data %>%
  dplyr::mutate(
    FID = clean_id(FID),
    IID = clean_id(IID),
    KB = as.numeric(KB),
    NSNP = as.numeric(NSNP),
    DENSITY = as.numeric(DENSITY),
    PHOM = as.numeric(PHOM),
    PHET = as.numeric(PHET)
  )

cat("\nROH segments:", nrow(hom_clean), "\n")
cat("Donors in hom_data:", dplyr::n_distinct(hom_clean$IID), "\n")

# ------------------------------------------------------------
# 4. Aggregate ROH/PHET data per donor
# ------------------------------------------------------------

hom_by_donor <- hom_clean %>%
  dplyr::group_by(FID, IID) %>%
  dplyr::summarise(
    NSEG_from_hom = dplyr::n(),
    total_ROH_KB_from_hom = sum(KB, na.rm = TRUE),
    total_ROH_MB_from_hom = sum(KB, na.rm = TRUE) / 1000,
    mean_ROH_KB_from_hom = mean(KB, na.rm = TRUE),
    median_ROH_KB_from_hom = median(KB, na.rm = TRUE),
    
    total_NSNP_from_hom = sum(NSNP, na.rm = TRUE),
    mean_NSNP_from_hom = mean(NSNP, na.rm = TRUE),
    
    mean_density_from_hom = mean(DENSITY, na.rm = TRUE),
    median_density_from_hom = median(DENSITY, na.rm = TRUE),
    
    mean_PHOM_per_donor = mean(PHOM, na.rm = TRUE),
    median_PHOM_per_donor = median(PHOM, na.rm = TRUE),
    
    mean_PHET_per_donor = mean(PHET, na.rm = TRUE),
    median_PHET_per_donor = median(PHET, na.rm = TRUE),
    
    weighted_PHET_per_donor = weighted.mean(PHET, w = KB, na.rm = TRUE),
    weighted_PHOM_per_donor = weighted.mean(PHOM, w = KB, na.rm = TRUE),
    
    .groups = "drop"
  )

# Fallback aggregation by IID only
hom_by_donor_iid <- hom_clean %>%
  dplyr::group_by(IID) %>%
  dplyr::summarise(
    NSEG_from_hom = dplyr::n(),
    total_ROH_KB_from_hom = sum(KB, na.rm = TRUE),
    total_ROH_MB_from_hom = sum(KB, na.rm = TRUE) / 1000,
    mean_ROH_KB_from_hom = mean(KB, na.rm = TRUE),
    median_ROH_KB_from_hom = median(KB, na.rm = TRUE),
    
    total_NSNP_from_hom = sum(NSNP, na.rm = TRUE),
    mean_NSNP_from_hom = mean(NSNP, na.rm = TRUE),
    
    mean_density_from_hom = mean(DENSITY, na.rm = TRUE),
    median_density_from_hom = median(DENSITY, na.rm = TRUE),
    
    mean_PHOM_per_donor = mean(PHOM, na.rm = TRUE),
    median_PHOM_per_donor = median(PHOM, na.rm = TRUE),
    
    mean_PHET_per_donor = mean(PHET, na.rm = TRUE),
    median_PHET_per_donor = median(PHET, na.rm = TRUE),
    
    weighted_PHET_per_donor = weighted.mean(PHET, w = KB, na.rm = TRUE),
    weighted_PHOM_per_donor = weighted.mean(PHOM, w = KB, na.rm = TRUE),
    
    .groups = "drop"
  )

# ------------------------------------------------------------
# 5. Clean individual-level ROH data
# ind_data_complete contains: IID, FROH, NSEG, KB, KBAVG, avg_density, age, sex
# Ethnicity now comes from pca_data, so we do not import it here.
# ------------------------------------------------------------

ind_clean <- ind_data_complete %>%
  dplyr::mutate(
    IID = clean_id(IID),
    FROH = as.numeric(FROH),
    NSEG = as.numeric(NSEG),
    KB = as.numeric(KB),
    KBAVG = as.numeric(KBAVG),
    avg_density = as.numeric(avg_density),
    age = as.numeric(age),
    sex = as.character(sex)
  )

cat("\nDonors in ind_data_complete:", dplyr::n_distinct(ind_clean$IID), "\n")

# ------------------------------------------------------------
# 6. Join PCA + PHET from hom_data + FROH from ind_data_complete
# ------------------------------------------------------------

ibd_froh_data <- pca_clean %>%
  dplyr::left_join(hom_by_donor, by = c("FID", "IID")) %>%
  dplyr::left_join(
    ind_clean %>%
      dplyr::select(
        dplyr::any_of(c(
          "IID", "FROH", "NSEG", "KB", "KBAVG",
          "avg_density", "age", "sex"
        ))
      ),
    by = "IID"
  )

# If FID + IID join fails for PHET, redo PHET join by IID only
n_with_phet <- sum(!is.na(ibd_froh_data$mean_PHET_per_donor))

if (n_with_phet == 0) {
  cat("\nNo PHET matched using FID + IID. Rejoining hom_data by IID only.\n")
  
  ibd_froh_data <- pca_clean %>%
    dplyr::left_join(hom_by_donor_iid, by = "IID") %>%
    dplyr::left_join(
      ind_clean %>%
        dplyr::select(
          dplyr::any_of(c(
            "IID", "FROH", "NSEG", "KB", "KBAVG",
            "avg_density", "age", "sex"
          ))
        ),
      by = "IID"
    )
}

# ------------------------------------------------------------
# 7. Matching summary
# ------------------------------------------------------------

cat("\n--- MATCHING SUMMARY ---\n")
cat("PCA donors:", dplyr::n_distinct(pca_clean$IID), "\n")
cat("PCA donors with PHET from hom_data:", sum(!is.na(ibd_froh_data$mean_PHET_per_donor)), "\n")
cat("PCA donors with FROH from ind_data_complete:", sum(!is.na(ibd_froh_data$FROH)), "\n")
cat("PCA donors with both PHET and FROH:",
    sum(!is.na(ibd_froh_data$mean_PHET_per_donor) & !is.na(ibd_froh_data$FROH)), "\n")

cat("\nEthnicity counts among joined donors:\n")
print(table(ibd_froh_data$ethnicity, useNA = "ifany"))

# ------------------------------------------------------------
# 8. Overall summary table
# ------------------------------------------------------------

ibd_summary <- ibd_froh_data %>%
  dplyr::summarise(
    n_donors = dplyr::n(),
    n_with_FROH = sum(!is.na(FROH)),
    n_with_PHET = sum(!is.na(mean_PHET_per_donor)),
    
    mean_FROH = mean(FROH, na.rm = TRUE),
    median_FROH = median(FROH, na.rm = TRUE),
    IQR_FROH = IQR(FROH, na.rm = TRUE),
    min_FROH = min(FROH, na.rm = TRUE),
    max_FROH = max(FROH, na.rm = TRUE),
    
    mean_PHET = mean(mean_PHET_per_donor, na.rm = TRUE),
    median_PHET = median(mean_PHET_per_donor, na.rm = TRUE),
    IQR_PHET = IQR(mean_PHET_per_donor, na.rm = TRUE),
    
    mean_weighted_PHET = mean(weighted_PHET_per_donor, na.rm = TRUE),
    median_weighted_PHET = median(weighted_PHET_per_donor, na.rm = TRUE),
    
    mean_NSEG = mean(NSEG, na.rm = TRUE),
    median_NSEG = median(NSEG, na.rm = TRUE),
    
    mean_total_ROH_MB = mean(KB, na.rm = TRUE) / 1000,
    median_total_ROH_MB = median(KB, na.rm = TRUE) / 1000
  )

cat("\n--- IBD/FROH/PHET SUMMARY ---\n")
print(ibd_summary)

# ------------------------------------------------------------
# 9. Summary by ethnicity from pca_data
# ------------------------------------------------------------

ibd_summary_by_ethnicity <- ibd_froh_data %>%
  dplyr::filter(!is.na(ethnicity)) %>%
  dplyr::group_by(ethnicity) %>%
  dplyr::summarise(
    n = dplyr::n(),
    
    median_FROH = median(FROH, na.rm = TRUE),
    IQR_FROH = IQR(FROH, na.rm = TRUE),
    mean_FROH = mean(FROH, na.rm = TRUE),
    
    median_PHET = median(mean_PHET_per_donor, na.rm = TRUE),
    IQR_PHET = IQR(mean_PHET_per_donor, na.rm = TRUE),
    mean_PHET = mean(mean_PHET_per_donor, na.rm = TRUE),
    
    median_weighted_PHET = median(weighted_PHET_per_donor, na.rm = TRUE),
    mean_weighted_PHET = mean(weighted_PHET_per_donor, na.rm = TRUE),
    
    median_NSEG = median(NSEG, na.rm = TRUE),
    median_total_ROH_MB = median(KB, na.rm = TRUE) / 1000,
    median_KBAVG_MB = median(KBAVG, na.rm = TRUE) / 1000,
    
    .groups = "drop"
  )

cat("\n--- SUMMARY BY ETHNICITY ---\n")
print(ibd_summary_by_ethnicity)

# ------------------------------------------------------------
# 10. Safe Spearman correlation helper
# ------------------------------------------------------------

safe_spearman <- function(x, y) {
  keep <- complete.cases(x, y)
  
  if (sum(keep) < 3) {
    return(tibble::tibble(
      n = sum(keep),
      rho = NA_real_,
      p_value = NA_real_
    ))
  }
  
  test <- suppressWarnings(cor.test(x[keep], y[keep], method = "spearman", exact = FALSE))
  
  tibble::tibble(
    n = sum(keep),
    rho = unname(test$estimate),
    p_value = test$p.value
  )
}

# ------------------------------------------------------------
# 11. Correlation of FROH with PC1-PC20
# ------------------------------------------------------------

pc_froh_correlations <- purrr::map_dfr(pc_cols, function(pc) {
  out$PC <- pc
}) %>%
  dplyr::select(PC, n, rho, p_value) %>%
  dplyr::mutate(p_adj_BH = p.adjust(p_value, method = "BH")) %>%
  dplyr::arrange(p_adj_BH)

cat("\n--- Spearman correlations: PCs vs FROH ---\n")
print(pc_froh_correlations)

# ------------------------------------------------------------
# 12. Correlation of PHET with PC1-PC20
# ------------------------------------------------------------

pc_phet_correlations <- purrr::map_dfr(pc_cols, function(pc) {
  out$PC <- pc
}) %>%
  dplyr::select(PC, n, rho, p_value) %>%
  dplyr::mutate(p_adj_BH = p.adjust(p_value, method = "BH")) %>%
  dplyr::arrange(p_adj_BH)

cat("\n--- Spearman correlations: PCs vs mean PHET per donor ---\n")
print(pc_phet_correlations)

# ------------------------------------------------------------
# 13. FROH vs PHET
# ------------------------------------------------------------

cat("\n--- Spearman correlation: FROH vs mean PHET ---\n")
print(safe_spearman(ibd_froh_data$FROH, ibd_froh_data$mean_PHET_per_donor))

cat("\n--- Spearman correlation: FROH vs weighted PHET ---\n")
print(safe_spearman(ibd_froh_data$FROH, ibd_froh_data$weighted_PHET_per_donor))

# ------------------------------------------------------------
# 14. PC1/PC2 vs FROH and PHET by ethnicity
# ------------------------------------------------------------

pc_froh_by_ethnicity <- ibd_froh_data %>%
  dplyr::filter(!is.na(ethnicity)) %>%
  dplyr::group_by(ethnicity) %>%
  dplyr::group_modify(~{
    dplyr::bind_rows(
      safe_spearman(.x$PC1, .x$FROH) %>% dplyr::mutate(comparison = "PC1 vs FROH"),
      safe_spearman(.x$PC2, .x$FROH) %>% dplyr::mutate(comparison = "PC2 vs FROH"),
      safe_spearman(.x$PC1, .x$mean_PHET_per_donor) %>% dplyr::mutate(comparison = "PC1 vs PHET"),
      safe_spearman(.x$PC2, .x$mean_PHET_per_donor) %>% dplyr::mutate(comparison = "PC2 vs PHET")
    )
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(p_adj_BH = p.adjust(p_value, method = "BH")) %>%
  dplyr::select(ethnicity, comparison, n, rho, p_value, p_adj_BH)

cat("\n--- PC/FROH/PHET correlations by ethnicity ---\n")
print(pc_froh_by_ethnicity)

# ------------------------------------------------------------
# 15. Define high-FROH donors: top 5%
# ------------------------------------------------------------

froh_cutoff_95 <- quantile(ibd_froh_data$FROH, 0.95, na.rm = TRUE)

ibd_froh_data <- ibd_froh_data %>%
  dplyr::mutate(
    high_FROH_top5 = FROH >= froh_cutoff_95
  )

cat("\nFROH top 5% cutoff:", froh_cutoff_95, "\n")

cat("\nHigh-FROH counts by ethnicity:\n")
print(table(ibd_froh_data$high_FROH_top5, ibd_froh_data$ethnicity, useNA = "ifany"))

high_froh_summary <- ibd_froh_data %>%
  dplyr::group_by(high_FROH_top5) %>%
  dplyr::summarise(
    n = dplyr::n(),
    
    median_FROH = median(FROH, na.rm = TRUE),
    IQR_FROH = IQR(FROH, na.rm = TRUE),
    
    median_PC1 = median(PC1, na.rm = TRUE),
    IQR_PC1 = IQR(PC1, na.rm = TRUE),
    
    median_PC2 = median(PC2, na.rm = TRUE),
    IQR_PC2 = IQR(PC2, na.rm = TRUE),
    
    median_PHET = median(mean_PHET_per_donor, na.rm = TRUE),
    IQR_PHET = IQR(mean_PHET_per_donor, na.rm = TRUE),
    
    median_weighted_PHET = median(weighted_PHET_per_donor, na.rm = TRUE),
    IQR_weighted_PHET = IQR(weighted_PHET_per_donor, na.rm = TRUE),
    
    median_NSEG = median(NSEG, na.rm = TRUE),
    median_total_ROH_MB = median(KB, na.rm = TRUE) / 1000,
    median_KBAVG_MB = median(KBAVG, na.rm = TRUE) / 1000,
    
    .groups = "drop"
  )

cat("\n--- High-FROH vs rest summary ---\n")
print(high_froh_summary)

# ------------------------------------------------------------
# 16. Wilcoxon tests: high-FROH top 5% vs rest
# ------------------------------------------------------------

high_test_data <- ibd_froh_data %>%
  dplyr::filter(!is.na(high_FROH_top5))

wilcox_high_froh_tests <- tibble::tibble(
  variable = c(
    "PC1",
    "PC2",
    "mean_PHET_per_donor",
    "weighted_PHET_per_donor",
    "NSEG",
    "KBAVG",
    "KB"
  ),
  p_value = c(
    wilcox.test(PC1 ~ high_FROH_top5, data = high_test_data, exact = FALSE)$p.value,
    wilcox.test(PC2 ~ high_FROH_top5, data = high_test_data, exact = FALSE)$p.value,
    wilcox.test(mean_PHET_per_donor ~ high_FROH_top5, data = high_test_data, exact = FALSE)$p.value,
    wilcox.test(weighted_PHET_per_donor ~ high_FROH_top5, data = high_test_data, exact = FALSE)$p.value,
    wilcox.test(NSEG ~ high_FROH_top5, data = high_test_data, exact = FALSE)$p.value,
    wilcox.test(KBAVG ~ high_FROH_top5, data = high_test_data, exact = FALSE)$p.value,
    wilcox.test(KB ~ high_FROH_top5, data = high_test_data, exact = FALSE)$p.value
  )
) %>%
  dplyr::mutate(p_adj_BH = p.adjust(p_value, method = "BH"))

cat("\n--- Wilcoxon tests: high-FROH top 5% vs rest ---\n")
print(wilcox_high_froh_tests)

# ------------------------------------------------------------
# 17. Adjusted regression
# Ethnicity comes from pca_data
# ------------------------------------------------------------

model_vars <- c("PC1", "PC2", "ethnicity", "age", "sex", "mean_PHET_per_donor")
model_vars <- model_vars[model_vars %in% names(ibd_froh_data)]

analysis_model_data <- ibd_froh_data %>%
  dplyr::filter(!is.na(FROH)) %>%
  dplyr::select(dplyr::all_of(c("FROH", model_vars))) %>%
  tidyr::drop_na()

formula_froh <- as.formula(
  paste("FROH ~", paste(model_vars, collapse = " + "))
)

fit_froh_pca <- lm(formula_froh, data = analysis_model_data)

cat("\n--- Adjusted regression: FROH ~ PCs + ethnicity + covariates ---\n")
print(summary(fit_froh_pca))
cat("\nAdjusted R-squared:", summary(fit_froh_pca)$adj.r.squared, "\n")

analysis_model_data <- analysis_model_data %>%
  dplyr::mutate(log1p_FROH = log1p(FROH))

formula_log_froh <- as.formula(
  paste("log1p_FROH ~", paste(model_vars, collapse = " + "))
)

fit_log_froh_pca <- lm(formula_log_froh, data = analysis_model_data)

cat("\n--- Adjusted regression: log1p(FROH) ~ PCs + ethnicity + covariates ---\n")
print(summary(fit_log_froh_pca))
cat("\nAdjusted R-squared:", summary(fit_log_froh_pca)$adj.r.squared, "\n")

# ------------------------------------------------------------
# 18. Clean output tables
# ------------------------------------------------------------

table_pc_froh <- pc_froh_correlations %>%
  dplyr::arrange(p_adj_BH)

table_pc_phet <- pc_phet_correlations %>%
  dplyr::arrange(p_adj_BH)

table_ethnicity_summary <- ibd_summary_by_ethnicity

table_high_froh <- high_froh_summary

cat("\n--- Table: PC vs FROH correlations ---\n")
print(table_pc_froh)

cat("\n--- Table: PC vs PHET correlations ---\n")
print(table_pc_phet)

cat("\n--- Table: Ethnicity summary ---\n")
print(table_ethnicity_summary)

cat("\n--- Table: High-FROH summary ---\n")
print(table_high_froh)

# ------------------------------------------------------------
# 19. Plots
# ------------------------------------------------------------

p_pca_froh <- ggplot(
  ibd_froh_data,
  aes(x = PC1, y = PC2, color = FROH)
) +
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_viridis_c(option = "plasma", na.value = "grey80") +
  labs(
    title = "IBD-derived PCA coloured by FROH",
    x = "IBD-PC1",
    y = "IBD-PC2",
    color = "FROH"
  ) +
  theme_minimal(base_size = 14)

ggsave(file.path(FIG_DIR, "Fig_2.3.5_PCA_by_FROH.png"), p_pca_froh, width = 9, height = 6.5, dpi = 300, bg = "white")

p_pca_phet <- ggplot(
  ibd_froh_data,
  aes(x = PC1, y = PC2, color = mean_PHET_per_donor)
) +
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_viridis_c(option = "magma", na.value = "grey80") +
  labs(
    title = "IBD-derived PCA coloured by mean PHET within ROHs",
    x = "IBD-PC1",
    y = "IBD-PC2",
    color = "Mean PHET"
  ) +
  theme_minimal(base_size = 14)

ggsave(file.path(FIG_DIR, "Fig_2.3.5_PCA_by_PHET.png"), p_pca_phet, width = 9, height = 6.5, dpi = 300, bg = "white")

p_pca_ethnicity_froh <- ggplot(
  ibd_froh_data,
  aes(x = PC1, y = PC2, color = ethnicity, size = FROH)
) +
  geom_point(alpha = 0.6) +
  labs(
    title = "IBD-derived PCA by ethnicity and FROH",
    x = "IBD-PC1",
    y = "IBD-PC2",
    color = "Ethnicity",
    size = "FROH"
  ) +
  theme_minimal(base_size = 14)

ggsave(file.path(FIG_DIR, "Fig_2.3.5_PCA_by_ethnicity_FROH.png"), p_pca_ethnicity_froh, width = 9, height = 6.5, dpi = 300, bg = "white")

p_pc1_froh <- ggplot(
  ibd_froh_data,
  aes(x = PC1, y = FROH, color = ethnicity)
) +
  geom_point(alpha = 0.5, size = 1.1) +
  geom_smooth(method = "loess", se = TRUE, alpha = 0.25) +
  labs(
    title = "Relationship between IBD-PC1 and FROH",
    x = "IBD-PC1",
    y = "FROH",
    color = "Ethnicity"
  ) +
  theme_minimal(base_size = 14)

ggsave(file.path(FIG_DIR, "Fig_2.3.5_PC1_vs_FROH.png"), p_pc1_froh, width = 9, height = 6.5, dpi = 300, bg = "white")

p_pc1_phet <- ggplot(
  ibd_froh_data,
  aes(x = PC1, y = mean_PHET_per_donor, color = ethnicity)
) +
  geom_point(alpha = 0.5, size = 1.1) +
  geom_smooth(method = "loess", se = TRUE, alpha = 0.25) +
  labs(
    title = "Relationship between IBD-PC1 and mean PHET",
    x = "IBD-PC1",
    y = "Mean PHET within ROHs",
    color = "Ethnicity"
  ) +
  theme_minimal(base_size = 14)

ggsave(file.path(FIG_DIR, "Fig_2.3.5_PC1_vs_PHET.png"), p_pc1_phet, width = 9, height = 6.5, dpi = 300, bg = "white")

p_froh_phet <- ggplot(
  ibd_froh_data,
  aes(x = mean_PHET_per_donor, y = FROH, color = ethnicity)
) +
  geom_point(alpha = 0.5, size = 1.1) +
  geom_smooth(method = "loess", se = TRUE, alpha = 0.25) +
  labs(
    title = "FROH vs mean PHET within ROHs",
    x = "Mean PHET within ROHs",
    y = "FROH",
    color = "Ethnicity"
  ) +
  theme_minimal(base_size = 14)

ggsave(file.path(FIG_DIR, "Fig_2.3.5_FROH_vs_PHET.png"), p_froh_phet, width = 9, height = 6.5, dpi = 300, bg = "white")

# ---- Sensitivity: Pakistani vs Bangladeshi comparisons excluding ethnicity-discordant donors ----
c51 <- fread(cfg$array_covariates_51k,
             select = c("IID", "OrageneID", "pop.GSA.44k", "pop.GSA.51k"))
p54 <- fread(cfg$exome_population_pca_54k)
ml  <- fread(cfg$id_linkage)
print(table(c51$pop.GSA.51k, useNA = "ifany"))
print(table(p54$PCAexome_assigned_population, useNA = "ifany"))

# ============================================================
# Sensitivity: Pakistani vs Bangladeshi ROH comparisons excluding
#     ethnicity-discordant and non-South Asian donors
# ============================================================
strip <- function(x) sub("^GNH-", "", as.character(x))
indiv <- fread(cfg$consortium_roh_donors)   
setnames(ml, c("51170GSA-TOPMedr3_Jan2024release", "55273exomes_release_2024-OCT-08"), c("array_id", "exome_id"), skip_absent = TRUE)

d <- indiv[, .(array_id = as.character(IID), NSEG, SROH_kb = KB, KBAVG, FROH = KB / 3e6)]
d <- merge(d, c51[, .(array_id = IID, self = tolower(pop.GSA.51k))], by = "array_id")
d <- merge(d, ml[!is.na(exome_id) & exome_id != "", .(array_id = as.character(array_id), exome_id = strip(exome_id))],
           by = "array_id", all.x = TRUE)
d <- merge(d, p54[, .(exome_id = strip(BroadInstituteID), assigned = PCAexome_assigned_population)], by = "exome_id", all.x = TRUE)
d <- d[self %in% c("pakistani", "bangladeshi")]              # groups compared in Chapter II (self-reported)
d[, flag := fcase(is.na(assigned), "no exome assignment",
                  assigned == "non-sas", "non-South Asian",
                  assigned %in% c("pakistani", "bangladeshi") & assigned != self, "discordant",
                  assigned == "other-sas", "other South Asian",
                  default = "concordant")]
print(d[, .N, by = .(self, flag)][order(self, flag)])

cmp <- function(x, label) rbindlist(lapply(c("FROH", "SROH_kb", "NSEG", "KBAVG"), function(m) {
  pk <- x[self == "pakistani", get(m)]; bd <- x[self == "bangladeshi", get(m)]
  data.table(set = label, metric = m, n_pak = length(pk), n_bang = length(bd),
             median_pak = signif(median(pk), 4), median_bang = signif(median(bd), 4),
             ratio = round(median(pk) / median(bd), 2), wilcox_p = signif(wilcox.test(pk, bd)$p.value, 3))
}))
res7f <- rbind(cmp(d, "all donors"),
               cmp(d[!flag %in% c("discordant", "non-South Asian")], "excl. discordant + non-South Asian"),
               cmp(d[flag == "concordant"], "concordant only (also excl. other-SAS, no assignment)"))
print(res7f[order(metric, set)])
fwrite(res7f, file.path(OUT_DIR, "r2_7f_sensitivity_ethnicity.csv"))

# ---- Same comparison on the Chapter II donor set (donor table) ----
res7f_51k <- res7f                                      # keep the 51k version
ch2 <- as.data.table(ind_data_complete)

link <- ml[!is.na(exome_id) & exome_id != "" & !is.na(`pseudonhs_2024-07-10`) & `pseudonhs_2024-07-10` != "",
           .(pseudo_nhs_number = `pseudonhs_2024-07-10`, exome_id = strip(exome_id))]
link <- merge(link, p54[, .(exome_id = strip(BroadInstituteID), assigned = PCAexome_assigned_population)], by = "exome_id")
link <- unique(link[, .(pseudo_nhs_number, assigned)])[, .(assigned = if (uniqueN(assigned) == 1) assigned[1] else "conflicting"),
                                                       by = pseudo_nhs_number]

d2 <- merge(ch2[, .(pseudo_nhs_number, self = tolower(ethnicity), FROH, SROH_kb = KB, NSEG, KBAVG)],
            link, by = "pseudo_nhs_number", all.x = TRUE)
d2[grepl("pak", self), self := "pakistani"]; d2[grepl("bang", self), self := "bangladeshi"]
d2 <- d2[self %in% c("pakistani", "bangladeshi")]
d2[, flag := fcase(is.na(assigned) | assigned == "conflicting", "no exome assignment",
                   assigned == "non-sas", "non-South Asian",
                   assigned %in% c("pakistani", "bangladeshi") & assigned != self, "discordant",
                   assigned == "other-sas", "other South Asian",
                   default = "concordant")]
cat("Chapter II donors (Pak + Bang):", nrow(d2), "\n")
print(d2[, .N, by = .(self, flag)][order(self, flag)])

d <- d2
res7f_ch2 <- rbind(cmp(d, "all donors"),
                   cmp(d[!flag %in% c("discordant", "non-South Asian")], "excl. discordant + non-South Asian"),
                   cmp(d[flag == "concordant"], "concordant only (also excl. other-SAS, no assignment)"))
res7f_ch2[, wilcox_p := fifelse(wilcox_p < 0.001, "P < 0.001", sprintf("%.3f", wilcox_p))]
print(res7f_ch2[order(metric, set)])
fwrite(res7f_ch2, file.path(OUT_DIR, "r2_7f_sensitivity_ethnicity_ch2.csv"))
