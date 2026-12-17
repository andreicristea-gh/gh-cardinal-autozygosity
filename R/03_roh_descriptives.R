# =============================================================================
# ROH descriptives: donor- and segment-level summaries, correlations,
# adjusted models, chromosome-size relationship and ancestry comparison
#
# Thesis: Chapter II, 2.3.2-2.3.4
#   Figures 2.3.2-2 to 2.3.2-4 and 2.3.2-7, 2.3.3-1, 2.3.4-1, 2.3.4-2
#
# Inputs : cfg$plink_roh_segments (PLINK --homozyg segments), cfg$donor_table
# Outputs: printed summary statistics and model results; FIG_DIR/Fig_2.3.*.png
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(broom)
  library(gridExtra)
  library(MASS)
})
select <- dplyr::select   # MASS masks dplyr::select
options(scipen = 999)

hom_data <- read.table(cfg$plink_roh_segments, header = TRUE, stringsAsFactors = FALSE)
ind_data_complete <- read.csv(cfg$donor_table)

save_fig <- function(name, width = 9, height = 6) {
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), last_plot(), width = width, height = height, dpi = 300, bg = "white")
}
# ---- Donor-level vs. segment-level ROH summaries (consistency check) --------
roh_by_ind <- hom_data %>%
  group_by(IID) %>%
  summarise(
    NSEG_from_roh = n(),
    total_KB_from_roh = sum(KB, na.rm = TRUE),
    KBAVG_from_roh = mean(KB, na.rm = TRUE),
    total_NSNP = sum(NSNP, na.rm = TRUE),
    avg_NSNP_per_roh = mean(NSNP, na.rm = TRUE),
    avg_density_from_roh = mean(DENSITY, na.rm = TRUE),
    avg_PHOM = mean(PHOM, na.rm = TRUE),
    avg_PHET = mean(PHET, na.rm = TRUE),
    .groups = "drop"
  )

qc_data <- ind_data_complete %>%
  left_join(roh_by_ind, by = "IID")

cor(qc_data$KB, qc_data$total_KB_from_roh, use = "complete.obs")
cor(qc_data$NSEG, qc_data$NSEG_from_roh, use = "complete.obs")
cor(qc_data$KBAVG, qc_data$KBAVG_from_roh, use = "complete.obs")

# ---- Total ROH length vs. number of homozygous SNPs -------------------------
qc_fit <- lm(total_NSNP ~ total_KB_from_roh, data = qc_data)

pearson_qc <- cor.test(
  qc_data$total_KB_from_roh,
  qc_data$total_NSNP,
  method = "pearson"
)

spearman_qc <- cor.test(
  qc_data$total_KB_from_roh,
  qc_data$total_NSNP,
  method = "spearman"
)

print(pearson_qc); print(spearman_qc)
print(coef(qc_fit)); cat("R2:", summary(qc_fit)$r.squared, "| SNPs per Mb:", coef(qc_fit)[2] * 1000, "\n")

# ---- Summary statistics, whole cohort and by ethnicity ----------------------
summary_table <- ind_data_complete %>%
  summarise(
    n_donors = n(),
    median_NSEG = median(NSEG, na.rm = TRUE),
    IQR_NSEG = IQR(NSEG, na.rm = TRUE),
    median_total_KB = median(KB, na.rm = TRUE),
    IQR_total_KB = IQR(KB, na.rm = TRUE),
    median_KBAVG = median(KBAVG, na.rm = TRUE),
    IQR_KBAVG = IQR(KBAVG, na.rm = TRUE),
    median_FROH = median(FROH, na.rm = TRUE),
    IQR_FROH = IQR(FROH, na.rm = TRUE),
    median_avg_density = median(avg_density, na.rm = TRUE),
    IQR_avg_density = IQR(avg_density, na.rm = TRUE)
  )

print(summary_table)

summary_by_ethnicity <- ind_data_complete %>%
  group_by(ethnicity) %>%
  summarise(
    n = n(),
    median_NSEG = median(NSEG, na.rm = TRUE),
    IQR_NSEG = IQR(NSEG, na.rm = TRUE),
    median_total_KB = median(KB, na.rm = TRUE),
    IQR_total_KB = IQR(KB, na.rm = TRUE),
    median_KBAVG = median(KBAVG, na.rm = TRUE),
    IQR_KBAVG = IQR(KBAVG, na.rm = TRUE),
    median_FROH = median(FROH, na.rm = TRUE),
    IQR_FROH = IQR(FROH, na.rm = TRUE),
    median_avg_density = median(avg_density, na.rm = TRUE),
    IQR_avg_density = IQR(avg_density, na.rm = TRUE),
    .groups = "drop"
  )

print(summary_by_ethnicity, width = Inf)

# ---- Correlations among ROH burden variables --------------------------------
roh_vars <- ind_data_complete %>%
  select(NSEG, KB, KBAVG, FROH, avg_density)

cor_matrix_spearman <- cor(
  roh_vars,
  use = "pairwise.complete.obs",
  method = "spearman"
)

cor_matrix_pearson <- cor(
  roh_vars,
  use = "pairwise.complete.obs",
  method = "pearson"
)

print(cor_matrix_spearman); print(cor_matrix_pearson)
print(cor.test(ind_data_complete$FROH, ind_data_complete$KBAVG, method = "spearman"))
print(cor.test(ind_data_complete$FROH, ind_data_complete$NSEG, method = "spearman"))
print(cor.test(ind_data_complete$NSEG, ind_data_complete$KBAVG, method = "spearman"))
print(cor.test(ind_data_complete$FROH, ind_data_complete$KB, method = "spearman"))

# ---- Adjusted models: ROH burden ~ ethnicity + age + sex + SNP density ------
fit_froh <- lm(FROH ~ ethnicity + age + sex + avg_density, data = ind_data_complete)
fit_total_kb <- lm(log1p(KB) ~ ethnicity + age + sex + avg_density, data = ind_data_complete)
fit_kbavg <- lm(log1p(KBAVG) ~ ethnicity + age + sex + avg_density, data = ind_data_complete)
fit_nseg_pois <- glm(NSEG ~ ethnicity + age + sex + avg_density,
                     family = poisson(),
                     data = ind_data_complete)
fit_nseg_nb <- glm.nb(NSEG ~ ethnicity + age + sex + avg_density,
                      data = ind_data_complete)
for (m in list(fit_froh, fit_total_kb, fit_kbavg, fit_nseg_pois, fit_nseg_nb)) print(summary(m))

# ---- Segment-level ROH properties -------------------------------------------
segment_summary <- hom_data %>%
  summarise(
    n_roh_segments = n(),
    median_roh_KB = median(KB, na.rm = TRUE),
    IQR_roh_KB = IQR(KB, na.rm = TRUE),
    median_NSNP = median(NSNP, na.rm = TRUE),
    IQR_NSNP = IQR(NSNP, na.rm = TRUE),
    median_density = median(DENSITY, na.rm = TRUE),
    IQR_density = IQR(DENSITY, na.rm = TRUE),
    median_PHOM = median(PHOM, na.rm = TRUE),
    median_PHET = median(PHET, na.rm = TRUE)
  )

print(segment_summary)

# ---- Figure 2.3.2-2: total ROH length vs. homozygous SNPs per donor -------
ggplot(qc_data, aes(x = total_KB_from_roh / 1000, y = total_NSNP)) +
  geom_point(alpha = 0.25, size = 0.8) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    title = "Total ROH length vs. number of homozygous SNPs",
    subtitle = "Pearson r = 0.997, R² = 0.994, slope = 32.2 SNPs/Mb",
    x = "Total ROH length per donor (Mb)",
    y = "Total homozygous SNPs within ROHs"
  ) +
  theme_bw()
save_fig("Fig_2.3.2-2_ROH_length_vs_SNPs")

# ---- Figures 2.3.2-3 and 2.3.2-4: FROH, segment number and segment size ----
plot_data <- ind_data_complete %>%
  mutate(
    total_ROH_MB = KB / 1000,
    KBAVG_MB = KBAVG / 1000
  )

plot_data_two_eth <- plot_data %>%
  dplyr::filter(
    ethnicity %in% c("British - Bangladeshi", "British - Pakistani")
  ) %>%
  dplyr::mutate(
    ethnicity = factor(
      ethnicity,
      levels = c("British - Bangladeshi", "British - Pakistani")
    )
  )

ggplot(plot_data_two_eth, aes(x = NSEG, y = FROH, color = ethnicity)) +
  geom_point(alpha = 0.35, size = 0.8) +
  geom_smooth(method = "loess", se = TRUE) +
  labs(
    title = "FROH increases with the number of ROH segments",
    subtitle = "Spearman rho = 0.950",
    x = "Number of ROH segments",
    y = "FROH",
    color = "Ethnicity"
  ) +
  theme_bw()

save_fig("Fig_2.3.2-3a_FROH_vs_NSEG")

ggplot(plot_data_two_eth, aes(x = KBAVG_MB, y = FROH, color = ethnicity)) +
  geom_point(alpha = 0.35, size = 0.8) +
  geom_smooth(method = "loess", se = TRUE) +
  geom_vline(xintercept = 4.7, linetype = "dashed") +
  labs(
    title = "FROH increases with average ROH segment size",
    subtitle = "Dashed line indicates 4.7 Mb average segment size",
    x = "Average ROH segment size per donor (Mb)",
    y = "FROH"
  ) +
  theme_bw()
save_fig("Fig_2.3.2-3b_FROH_vs_KBAVG")

ggplot(plot_data_two_eth, aes(x = KBAVG_MB, y = NSEG, color = ethnicity)) +
  geom_point(alpha = 0.35, size = 0.8) +
  geom_smooth(method = "loess", se = TRUE) +
  geom_vline(xintercept = 4.7, linetype = "dashed") +
  labs(
    title = "ROH segment number / average segment size",
    subtitle = "Spearman rho = 0.625",
    x = "Average ROH segment size per donor (Mb)",
    y = "Number of ROH segments"
  ) +
  theme_bw()
save_fig("Fig_2.3.2-4_NSEG_vs_KBAVG")

# ---- Segment length distribution ------------------------------------------
hom_plot <- hom_data %>%
  mutate(ROH_MB = KB / 1000)

ggplot(hom_plot, aes(x = ROH_MB)) +
  geom_histogram(bins = 100) +
  scale_x_log10() +
  labs(
    title = "Distribution of ROH segment lengths",
    subtitle = "Median ROH length = 2.37 Mb",
    x = "ROH segment length (Mb, log10 scale)",
    y = "Number of ROH segments"
  ) +
  theme_bw()
save_fig("Fig_ROH_segment_length_distribution")

# ---- Figure 2.3.4-2: adjusted model coefficients ---------------------------
coef_froh <- tidy(fit_froh, conf.int = TRUE) %>%
  filter(term != "(Intercept)") %>%
  mutate(model = "FROH")

coef_kb <- tidy(fit_total_kb, conf.int = TRUE) %>%
  filter(term != "(Intercept)") %>%
  mutate(model = "Total ROH length")

coef_kbavg <- tidy(fit_kbavg, conf.int = TRUE) %>%
  filter(term != "(Intercept)") %>%
  mutate(model = "Average ROH size")

coef_plot_data <- bind_rows(coef_froh, coef_kb, coef_kbavg)

ggplot(coef_plot_data, aes(x = estimate, y = term)) +
  geom_point() +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_wrap(~ model, scales = "free_x") +
  labs(
    title = "Adjusted associations with ROH burden metrics",
    x = "Regression coefficient",
    y = NULL
  ) +
  theme_bw()
save_fig("Fig_2.3.4-2_adjusted_coefficients", width = 11)

# ---- Reporting values: segment and donor-level ROH summaries ---------------
hom_data_clean <- hom_data %>%
  dplyr::mutate(
    KB = as.numeric(KB),
    NSNP = as.numeric(NSNP),
    Density = as.numeric(DENSITY),
    PHOM = as.numeric(PHOM),
    PHET = as.numeric(PHET)
  )

roh_segment_summary <- hom_data_clean %>%
  dplyr::summarise(
    n_roh_segments = dplyr::n(),
    
    mean_roh_KB = mean(KB, na.rm = TRUE),
    median_roh_KB = median(KB, na.rm = TRUE),
    sd_roh_KB = sd(KB, na.rm = TRUE),
    IQR_roh_KB = IQR(KB, na.rm = TRUE),
    
    mean_roh_MB = mean(KB, na.rm = TRUE) / 1000,
    median_roh_MB = median(KB, na.rm = TRUE) / 1000,
    
    mean_density = mean(Density, na.rm = TRUE),
    median_density = median(Density, na.rm = TRUE),
    sd_density = sd(Density, na.rm = TRUE),
    IQR_density = IQR(Density, na.rm = TRUE),
    
    mean_NSNP = mean(NSNP, na.rm = TRUE),
    median_NSNP = median(NSNP, na.rm = TRUE)
  )
print(roh_segment_summary, width = Inf)

roh_by_donor <- hom_data_clean %>%
  dplyr::group_by(IID) %>%
  dplyr::summarise(
    NSEG_from_roh = dplyr::n(),
    total_KB_from_roh = sum(KB, na.rm = TRUE),
    total_MB_from_roh = sum(KB, na.rm = TRUE) / 1000,
    mean_roh_KB_per_donor = mean(KB, na.rm = TRUE),
    median_roh_KB_per_donor = median(KB, na.rm = TRUE),
    mean_roh_MB_per_donor = mean(KB, na.rm = TRUE) / 1000,
    mean_density_per_donor = mean(Density, na.rm = TRUE),
    median_density_per_donor = median(Density, na.rm = TRUE),
    total_NSNP_from_roh = sum(NSNP, na.rm = TRUE),
    .groups = "drop"
  )

donor_level_roh_summary <- roh_by_donor %>%
  dplyr::summarise(
    n_donors_with_roh = dplyr::n(),
    
    mean_total_ROH_MB_per_donor = mean(total_MB_from_roh, na.rm = TRUE),
    median_total_ROH_MB_per_donor = median(total_MB_from_roh, na.rm = TRUE),
    sd_total_ROH_MB_per_donor = sd(total_MB_from_roh, na.rm = TRUE),
    IQR_total_ROH_MB_per_donor = IQR(total_MB_from_roh, na.rm = TRUE),
    
    mean_avg_ROH_length_MB_per_donor = mean(mean_roh_MB_per_donor, na.rm = TRUE),
    median_avg_ROH_length_MB_per_donor = median(mean_roh_MB_per_donor, na.rm = TRUE),
    IQR_avg_ROH_length_MB_per_donor = IQR(mean_roh_MB_per_donor, na.rm = TRUE),
    
    mean_density_per_donor = mean(mean_density_per_donor, na.rm = TRUE),
    median_density_per_donor = median(mean_density_per_donor, na.rm = TRUE),
    IQR_density_per_donor = IQR(mean_density_per_donor, na.rm = TRUE)
  )
print(donor_level_roh_summary, width = Inf)

total_roh_coverage_summary_ind <- ind_data_complete %>%
  dplyr::mutate(
    total_ROH_MB = KB / 1000
  ) %>%
  dplyr::summarise(
    n_donors = dplyr::n(),
    mean_total_ROH_MB = mean(total_ROH_MB, na.rm = TRUE),
    median_total_ROH_MB = median(total_ROH_MB, na.rm = TRUE),
    sd_total_ROH_MB = sd(total_ROH_MB, na.rm = TRUE),
    IQR_total_ROH_MB = IQR(total_ROH_MB, na.rm = TRUE),
    min_total_ROH_MB = min(total_ROH_MB, na.rm = TRUE),
    max_total_ROH_MB = max(total_ROH_MB, na.rm = TRUE),
    
    mean_FROH = mean(FROH, na.rm = TRUE),
    median_FROH = median(FROH, na.rm = TRUE),
    IQR_FROH = IQR(FROH, na.rm = TRUE),
    
    mean_percent_genome_in_ROH = mean(FROH, na.rm = TRUE) * 100,
    median_percent_genome_in_ROH = median(FROH, na.rm = TRUE) * 100
  )
print(total_roh_coverage_summary_ind, width = Inf)

qc_recomputed <- ind_data_complete %>%
  dplyr::select(IID, NSEG, KB, KBAVG, FROH, avg_density) %>%
  dplyr::left_join(roh_by_donor, by = "IID") %>%
  dplyr::mutate(
    total_KB_difference = KB - total_KB_from_roh,
    NSEG_difference = NSEG - NSEG_from_roh,
    KBAVG_difference = KBAVG - mean_roh_KB_per_donor
  )

qc_checks <- qc_recomputed %>%
  dplyr::summarise(
    cor_total_KB = cor(KB, total_KB_from_roh, use = "complete.obs"),
    cor_NSEG = cor(NSEG, NSEG_from_roh, use = "complete.obs"),
    cor_KBAVG = cor(KBAVG, mean_roh_KB_per_donor, use = "complete.obs"),
    
    max_abs_total_KB_difference = max(abs(total_KB_difference), na.rm = TRUE),
    max_abs_NSEG_difference = max(abs(NSEG_difference), na.rm = TRUE),
    max_abs_KBAVG_difference = max(abs(KBAVG_difference), na.rm = TRUE)
  )

print(qc_checks, width = Inf)

# Segment-level min and max ROH length
roh_length_range <- hom_data_clean %>%
  dplyr::summarise(
    min_roh_KB = min(KB, na.rm = TRUE),
    max_roh_KB = max(KB, na.rm = TRUE),
    min_roh_MB = min(KB, na.rm = TRUE) / 1000,
    max_roh_MB = max(KB, na.rm = TRUE) / 1000
  )

print(roh_length_range)

# Donor-level maximum total ROH length
max_total_roh_donor <- ind_data_clean %>%
  dplyr::mutate(total_ROH_MB = KB / 1000) %>%
  dplyr::arrange(desc(total_ROH_MB)) %>%
  dplyr::select(KB, total_ROH_MB, FROH, NSEG, KBAVG) %>%
  dplyr::slice(1)

print(max_total_roh_donor)

# Compact manuscript-style output
cat("\n--- ROH LENGTH RANGE ---\n")
cat("Minimum ROH segment length:",
    round(roh_length_range$min_roh_MB, 3), "Mb\n")

cat("Maximum ROH segment length:",
    round(roh_length_range$max_roh_MB, 3), "Mb\n")

cat("\n--- MAXIMUM TOTAL ROH LENGTH PER DONOR ---\n")
cat("Maximum total ROH length in a donor:",
    round(max_total_roh_donor$total_ROH_MB, 3), "Mb\n")

cat("FROH of this donor:",
    round(max_total_roh_donor$FROH, 5), "\n")

cat("Number of ROH segments in this donor:",
    max_total_roh_donor$NSEG, "\n")

cat("Average ROH segment length in this donor:",
    round(max_total_roh_donor$KBAVG / 1000, 3), "Mb\n")

# ---- Chromosome size and ROH burden (Figure 2.3.3-1) -----------------------
# 1. Autosomal chromosome lengths
# GRCh38 autosome lengths (bp)

chr_lengths <- tibble(
  CHR = 1:22,
  chromosome_length_bp = c(
    248956422, 242193529, 198295559, 190214555, 181538259,
    170805979, 159345973, 145138636, 138394717, 133797422,
    135086622, 133275309, 114364328, 107043718, 101991189,
    90338345, 83257441, 80373285, 58617616, 64444167,
    46709983, 50818468
  )
) %>%
  mutate(
    chromosome_length_kb = chromosome_length_bp / 1000,
    chromosome_length_mb = chromosome_length_bp / 1e6
  )

# 2. Clean hom_data and keep autosomes only

hom_data_auto <- hom_data %>%
  mutate(
    CHR = as.integer(CHR),
    KB = as.numeric(KB),
    NSNP = as.numeric(NSNP),
    DENSITY = as.numeric(DENSITY)
  ) %>%
  filter(CHR %in% 1:22)

# 3. Segment-level chromosome summary
# This summarizes ROH properties on each chromosome across all ROH segments.

roh_chr_segment_summary <- hom_data_auto %>%
  group_by(CHR) %>%
  summarise(
    n_roh_segments = n(),
    total_roh_KB_across_segments = sum(KB, na.rm = TRUE),
    mean_roh_KB = mean(KB, na.rm = TRUE),
    median_roh_KB = median(KB, na.rm = TRUE),
    max_roh_KB = max(KB, na.rm = TRUE),
    mean_density = mean(DENSITY, na.rm = TRUE),
    median_density = median(DENSITY, na.rm = TRUE),
    mean_NSNP = mean(NSNP, na.rm = TRUE),
    median_NSNP = median(NSNP, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(chr_lengths, by = "CHR") %>%
  mutate(
    total_roh_MB_across_segments = total_roh_KB_across_segments / 1000,
    mean_roh_MB = mean_roh_KB / 1000,
    median_roh_MB = median_roh_KB / 1000,
    max_roh_MB = max_roh_KB / 1000,
    
    mean_roh_percent_of_chr = 100 * mean_roh_KB / chromosome_length_kb,
    median_roh_percent_of_chr = 100 * median_roh_KB / chromosome_length_kb,
    max_roh_percent_of_chr = 100 * max_roh_KB / chromosome_length_kb
  )

print(roh_chr_segment_summary)

# 4. Donor-level chromosome-normalized ROH burden

donor_chr_roh <- hom_data_auto %>%
  group_by(IID, CHR) %>%
  summarise(
    donor_chr_total_roh_KB = sum(KB, na.rm = TRUE),
    donor_chr_NSEG = n(),
    .groups = "drop"
  )

# Include donor-chromosome combinations with zero ROH
all_donor_chr <- expand_grid(
  IID = unique(hom_data_auto$IID),
  CHR = 1:22
)

donor_chr_roh_complete <- all_donor_chr %>%
  left_join(donor_chr_roh, by = c("IID", "CHR")) %>%
  mutate(
    donor_chr_total_roh_KB = ifelse(is.na(donor_chr_total_roh_KB), 0, donor_chr_total_roh_KB),
    donor_chr_NSEG = ifelse(is.na(donor_chr_NSEG), 0, donor_chr_NSEG)
  ) %>%
  left_join(chr_lengths, by = "CHR") %>%
  mutate(
    donor_chr_total_roh_MB = donor_chr_total_roh_KB / 1000,
    donor_chr_roh_percent = 100 * donor_chr_total_roh_KB / chromosome_length_kb
  )

# 5. Final chromosome-level summary
# This gives the average percentage of each chromosome covered by ROHs per donor.

roh_chr_summary <- donor_chr_roh_complete %>%
  dplyr::group_by(CHR) %>%
  dplyr::summarise(
    n_donors = dplyr::n_distinct(IID),
    chromosome_length_mb = unique(chromosome_length_mb)[1],
    
    mean_roh_MB_per_donor = mean(donor_chr_total_roh_MB, na.rm = TRUE),
    median_roh_MB_per_donor = median(donor_chr_total_roh_MB, na.rm = TRUE),
    max_roh_MB_in_one_donor = max(donor_chr_total_roh_MB, na.rm = TRUE),
    
    mean_roh_percent_per_donor = mean(donor_chr_roh_percent, na.rm = TRUE),
    median_roh_percent_per_donor = median(donor_chr_roh_percent, na.rm = TRUE),
    max_roh_percent_in_one_donor = max(donor_chr_roh_percent, na.rm = TRUE),
    
    mean_NSEG_per_donor = mean(donor_chr_NSEG, na.rm = TRUE),
    median_NSEG_per_donor = median(donor_chr_NSEG, na.rm = TRUE),
    max_NSEG_in_one_donor = max(donor_chr_NSEG, na.rm = TRUE),
    
    .groups = "drop"
  ) %>%
  dplyr::left_join(
    roh_chr_segment_summary %>%
      dplyr::select(
        CHR,
        n_roh_segments,
        mean_roh_MB,
        median_roh_MB,
        max_roh_MB,
        mean_roh_percent_of_chr,
        median_roh_percent_of_chr,
        max_roh_percent_of_chr
      ),
    by = "CHR"
  ) %>%
  dplyr::arrange(CHR)

print(roh_chr_summary)

# 6. Spearman correlations with chromosome size

cor_mean_percent <- cor.test(
  roh_chr_summary$chromosome_length_mb,
  roh_chr_summary$mean_roh_percent_per_donor,
  method = "spearman",
  exact = FALSE
)

cor_max_percent <- cor.test(
  roh_chr_summary$chromosome_length_mb,
  roh_chr_summary$max_roh_percent_in_one_donor,
  method = "spearman",
  exact = FALSE
)

cor_mean_roh_size <- cor.test(
  roh_chr_summary$chromosome_length_mb,
  roh_chr_summary$mean_roh_MB,
  method = "spearman",
  exact = FALSE
)

cor_n_segments <- cor.test(
  roh_chr_summary$chromosome_length_mb,
  roh_chr_summary$n_roh_segments,
  method = "spearman",
  exact = FALSE
)

# 7. Print compact correlation results

cat("\n--- Correlation: chromosome size vs mean ROH % per donor ---\n")
print(cor_mean_percent)

cat("\n--- Correlation: chromosome size vs maximum ROH % in one donor ---\n")
print(cor_max_percent)

cat("\n--- Correlation: chromosome size vs mean ROH segment size ---\n")
print(cor_mean_roh_size)

cat("\n--- Correlation: chromosome size vs number of ROH segments ---\n")
print(cor_n_segments)

# 8. Compact table for reporting

roh_chr_summary_reporting <- roh_chr_summary %>%
  dplyr::select(
    CHR,
    chromosome_length_mb,
    n_roh_segments,
    mean_roh_MB,
    median_roh_MB,
    max_roh_MB,
    mean_roh_percent_per_donor,
    median_roh_percent_per_donor,
    max_roh_percent_in_one_donor,
    mean_roh_percent_of_chr,
    max_roh_percent_of_chr
  )

print(roh_chr_summary_reporting)

# 9. Plot: chromosome size vs mean ROH percentage per donor

# Create consistent chromosome factor and colours
roh_chr_plot <- roh_chr_summary %>%
  dplyr::mutate(
    CHR = as.integer(CHR),
    CHR_f = factor(CHR, levels = 1:22)
  )

# One fixed colour per chromosome
chr_cols <- setNames(
  hcl.colors(22, palette = "Dark 3"),
  as.character(1:22)
)

p1 <- ggplot(
  roh_chr_plot,
  aes(
    x = chromosome_length_mb,
    y = mean_roh_percent_per_donor
  )
) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    color = "#E07A5F",
    fill = "#E07A5F",
    alpha = 0.2,
    linewidth = 1.2
  ) +
  geom_point(
    aes(color = CHR_f),
    size = 3,
    alpha = 0.9
  ) +
  geom_text(
    aes(label = CHR, color = CHR_f),
    vjust = -0.8,
    size = 3.5,
    show.legend = FALSE
  ) +
  scale_color_manual(values = chr_cols, name = "Chromosome") +
  labs(
    title = "Chromosome size vs chromosome-normalized ROH burden",
    x = "Chromosome length (Mb)",
    y = "Mean % of chromosome covered by ROHs per donor"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

# 10. Plot: chromosome number vs mean ROH percentage per donor

p2 <- ggplot(
  roh_chr_plot,
  aes(
    x = CHR_f,
    y = mean_roh_percent_per_donor,
    fill = CHR_f
  )
) +
  geom_col(alpha = 0.6) +
  scale_fill_manual(values = chr_cols, guide = "none") +
  labs(
    title = "Chromosome-normalized ROH burden across autosomes",
    x = "Chromosome",
    y = "Mean % of chromosome covered by ROHs per donor"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank()
  )

# 11. Plot: chromosome number vs maximum ROH percentage observed in one donor

p3 <- ggplot(
  roh_chr_plot,
  aes(
    x = CHR_f,
    y = max_roh_percent_in_one_donor,
    fill = CHR_f
  )
) +
  geom_col(alpha = 0.6) +
  scale_fill_manual(values = chr_cols, guide = "none") +
  labs(
    title = "Maximum chromosome-normalized ROH burden observed per chromosome",
    x = "Chromosome",
    y = "Maximum % of chromosome covered by ROHs in one donor"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank()
  )

# 12. Identify chromosomes with highest normalized ROH burden

top_mean_roh_percent <- roh_chr_summary %>%
  dplyr::arrange(desc(mean_roh_percent_per_donor)) %>%
  dplyr::select(
    CHR,
    chromosome_length_mb,
    mean_roh_percent_per_donor,
    mean_roh_MB_per_donor,
    n_roh_segments
  )

top_max_roh_percent <- roh_chr_summary %>%
  dplyr::arrange(desc(max_roh_percent_in_one_donor)) %>%
  dplyr::select(
    CHR,
    chromosome_length_mb,
    max_roh_percent_in_one_donor,
    max_roh_MB_in_one_donor,
    n_roh_segments
  )

cat("\n--- Top chromosomes by mean ROH % per donor ---\n")
print(top_mean_roh_percent)

cat("\n--- Top chromosomes by maximum ROH % observed in one donor ---\n")
print(top_max_roh_percent)
ggsave(file.path(FIG_DIR, "Fig_2.3.3-1a_chr_size_vs_ROH.png"), p1, width = 9, height = 6, dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Fig_2.3.3-1b_mean_ROH_pct_by_chr.png"), p2, width = 9, height = 6, dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Fig_2.3.3-1c_max_ROH_pct_by_chr.png"), p3, width = 9, height = 6, dpi = 300, bg = "white")

# ---- Figures 2.3.2-7 and 2.3.4-1: Bangladeshi vs. Pakistani donors --------
bangladeshi <- ind_data_complete %>% filter(ethnicity == 'British - Bangladeshi')
pakistani <- ind_data_complete %>% filter(ethnicity == 'British - Pakistani')

b_p <- rbind(pakistani, bangladeshi)

# Define different alphas for each ethnicity
alpha_values <- c("British - Pakistani" = 0.6, "British - Bangladeshi" = 0.8)

ggplot(b_p, aes(x = FROH)) +
  geom_histogram(aes(y = ..density.., fill = ethnicity, alpha = ethnicity), 
                 binwidth = 0.001, color = "#F8F4F9", position = "identity") +
  geom_density(aes(color = ethnicity), alpha = 1, fill = NA) +
  geom_vline(xintercept = c(0.06, 0.02), color = "red", linetype = "dashed") +
  theme_minimal() +
  labs(title = "FROH Distribution Stratified by Ancestry",
       x = "FROH",
       y = "Density",
       fill = "Ancestry",
       color = "Ancestry") +
  scale_fill_manual(values = c("British - Pakistani" = "#ADF5FF", "British - Bangladeshi" = "#FFD6AF")) +
  scale_color_manual(values = c("British - Pakistani" = "#6665DD", "British - Bangladeshi" = "#6B4B3E")) +
  scale_alpha_manual(values = alpha_values)

save_fig("Fig_2.3.2-7_FROH_by_ancestry")

# Autozygosity parameters by ancestry (Figure 2.3.4-1)

# KB
p1 <- ggplot(b_p, aes(x = ethnicity, y = KB, color = ethnicity)) +
  geom_boxplot(outlier.shape = NA, color = "black") +  # Box outlines in black
  geom_jitter(width = 0.2, alpha = 0.2) +  # Dots with jitter
  stat_summary(fun.data = "median_hilow", geom = "errorbar", width = 0.5, color = "black") +  # Min and Max lines
  stat_summary(fun = median, geom = "point", color = "black", size = 3) +  # Median point
  scale_color_manual(values = c("British - Pakistani" = "#00B2CA", "British - Bangladeshi" = "#FFA69E")) +  # Custom colors for the groups
  labs(title = "Total ROH Length", 
       x = "Ancestry",
       y = "KB") +
  theme_minimal() +
  theme(legend.title = element_blank())  

# KBAVG
p2 <- ggplot(b_p, aes(x = ethnicity, y = KBAVG, color = ethnicity)) +
  geom_boxplot(outlier.shape = NA, color = "black") +  # Box outlines in black
  geom_jitter(width = 0.2, alpha = 0.2) +  # Dots with jitter
  stat_summary(fun.data = "median_hilow", geom = "errorbar", width = 0.5, color = "black") +  # Min and Max lines
  stat_summary(fun = median, geom = "point", color = "black", size = 3) +  # Median point
  scale_color_manual(values = c("British - Pakistani" = "#00B2CA", "British - Bangladeshi" = "#FFA69E")) +  # Custom colors for the groups
  labs(title = "Average ROH Length",
       x = "Ancestry",
       y = "KB") +
  theme_minimal() +
  theme(legend.title = element_blank()) 

# NSeg
p3 <- ggplot(b_p, aes(x = ethnicity, y = NSEG, color = ethnicity)) +
  geom_boxplot(outlier.shape = NA, color = "black") +  # Box outlines in black
  geom_jitter(width = 0.2, alpha = 0.2) +  # Dots with jitter
  stat_summary(fun.data = "median_hilow", geom = "errorbar", width = 0.5, color = "black") +  # Min and Max lines
  stat_summary(fun = median, geom = "point", color = "black", size = 3) +  # Median point
  scale_color_manual(values = c("British - Pakistani" = "#00B2CA", "British - Bangladeshi" = "#FFA69E")) +  # Custom colors for the groups
  labs(title = "Number of ROHs",
       x = "Ancestry",
       y = "Number of Autozygous Segments") +
  theme_minimal() +
  theme(legend.title = element_blank()) 

# avg_density 
p4 <- ggplot(b_p, aes(x = ethnicity, y = avg_density, color = ethnicity)) +
  geom_boxplot(outlier.shape = NA, color = "black") +  # Box outlines in black
  geom_jitter(width = 0.2, alpha = 0.2) +  # Dots with jitter
  stat_summary(fun.data = "median_hilow", geom = "errorbar", width = 0.5, color = "black") +  # Min and Max lines
  stat_summary(fun = median, geom = "point", color = "black", size = 3) +  # Median point
  scale_color_manual(values = c("British - Pakistani" = "#00B2CA", "British - Bangladeshi" = "#FFA69E")) +  # Custom colors for the groups
  labs(title = "ROH: average density",
       x = "Ancestry",
       y = "Autozygous Segments - Average Density") +
  theme_minimal() +
  theme(legend.title = element_blank()) 

p1 <- p1 + theme(legend.position = "none")
p2 <- p2 + theme(legend.position = "none")
p3 <- p3 + theme(legend.position = "none")
p4 <- p4 + theme(legend.position = "none")

all <- grid.arrange(p1, p2, p3, p4, ncol = 4)
ggsave(file.path(FIG_DIR, "Fig_2.3.4-1_autozygosity_parameters.png"), plot = all, width = 15, height = 8, dpi = 450)
