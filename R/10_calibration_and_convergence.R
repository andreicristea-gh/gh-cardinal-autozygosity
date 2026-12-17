# =============================================================================
# Model calibration, dosage (het vs. hom) and convergent genes
#
# Thesis: Chapter III, 3.3.1 (calibration; Supplementary Figure S.4),
#         3.3.2 (het vs. hom pLoF effects), 3.3.4 (genes significant in both
#         the single-variant and the burden analyses)
#
# Requires 08_single_variant_models.R and 09_burden_models.R.
# Outputs: OUT_DIR/r2_lambda_perdonor.csv, FIG_DIR/r2_qq_perdonor_MAF_carriers.png,
#          OUT_DIR/r2_X1_het_vs_hom.rds,
#          OUT_DIR/r2_convergent_genes_rowvariant.rds/.csv,
#          OUT_DIR/r2_convergent_genes_final.rds/.csv
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

set.seed(1)   # thinning of points in the QQ plot

# ---- 1. Genomic inflation by MAF and number of carriers -------------------
lofc <- readRDS(file.path(OUT_DIR, "lof_roh_cardinal.rds")); misc <- readRDS(file.path(OUT_DIR, "missense_roh_cardinal.rds"))

# Variant-level strata: MAF bin and number of Cardinal carriers
strata <- bind_rows(
  lofc %>% group_by(varID) %>% summarise(MAF = first(MAF), n_car = n_distinct(sampleID), .groups = "drop") %>% mutate(type = "pLoF"),
  misc %>% group_by(varID) %>% summarise(MAF = first(MAF), n_car = n_distinct(sampleID), .groups = "drop") %>% mutate(type = "missense")) %>%
  mutate(maf_bin = cut(MAF, c(-Inf, 1e-4, 1e-3, 1e-2), labels = c("A: <0.0001", "B: 0.0001-0.001", "C: 0.001-0.01")),
         car_bin = cut(n_car, c(0, 1, 5, Inf), labels = c("1 carrier", "2-5 carriers", ">5 carriers")))

# All p-values, both models
pv <- bind_rows(
  readRDS(file.path(OUT_DIR, "r2_lof_results_new.rds"))                      %>% transmute(varID, p = carrier_p_value, type = "pLoF",     model = "per-donor"),
  readRDS(file.path(OUT_DIR, "r2_lof_results_rowperplof_ROHcorrected.rds"))  %>% transmute(varID, p = carrier_p_value, type = "pLoF",     model = "row-per-variant"),
  readRDS(file.path(OUT_DIR, "r2_mis_results_new.rds"))                      %>% transmute(varID, p = carrier_p_value, type = "missense", model = "per-donor"),
  readRDS(file.path(OUT_DIR, "r2_mis_results_rowpervariant_ROHcorrected.rds")) %>% transmute(varID, p = carrier_p_value, type = "missense", model = "row-per-variant")) %>%
  filter(!is.na(p), p > 0) %>% left_join(strata, by = c("varID", "type"))

lambda <- function(p) median(qchisq(1 - p, 1)) / qchisq(0.5, 1)

pd <- pv %>% filter(model == "per-donor")

# Stack the two splits into one set of strata
pd_long <- bind_rows(
  pd %>% filter(!is.na(maf_bin)) %>% mutate(stratum = paste("MAF", maf_bin)),
  pd %>% filter(!is.na(car_bin)) %>% mutate(stratum = paste("Carriers:", car_bin))) %>%
  mutate(stratum = factor(stratum, levels = c(paste("MAF", levels(strata$maf_bin)), paste("Carriers:", levels(strata$car_bin)))),
         type = factor(type, levels = c("pLoF", "missense")))

# Lambda per panel (also the table to report)
lam_pd <- pd_long %>% group_by(type, stratum) %>%
  summarise(n_tests = n(), lambda = round(lambda(p), 2), .groups = "drop")
print(lam_pd, n = 20)
fwrite(lam_pd, file.path(OUT_DIR, "r2_lambda_perdonor.csv"))

# QQ data (p > 0.01 thinned for plotting only)
qd <- pd_long %>% group_by(type, stratum) %>% arrange(p, .by_group = TRUE) %>%
  mutate(obs = -log10(p), exp = -log10(ppoints(n()))) %>%
  filter(p < 0.01 | runif(n()) < 0.05) %>% ungroup()

p_qq <- ggplot(qd, aes(exp, obs)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
  geom_point(size = 0.6, alpha = 0.6, colour = "#C0392B") +
  geom_text(data = lam_pd, aes(x = -Inf, y = Inf, label = paste0("lambda == ", lambda, "~~(n == ", n_tests, ")")),
            parse = TRUE, hjust = -0.05, vjust = 1.4, size = 3, inherit.aes = FALSE) +
  facet_grid(stratum ~ type) + theme_bw(base_size = 11) +
  labs(x = expression(Expected~-log[10](p)), y = expression(Observed~-log[10](p)),
       title = "Single-variant expression model (per-donor): QQ plots by MAF and number of carriers")
ggsave(file.path(FIG_DIR, "r2_qq_perdonor_MAF_carriers.png"), p_qq, width = 8, height = 12, dpi = 300, bg = "white")

# ---- 2. Do two lost copies reduce expression more than one? ---------------
rv_l <- as.data.table(readRDS(file.path(OUT_DIR, "r2_lof_results_rowperplof_ROHcorrected.rds")))
pd_l <- as.data.table(readRDS(file.path(OUT_DIR, "r2_lof_results_new.rds")))

dose <- function(d, label) {
  d <- d[!is.na(carrier_beta) & zygosity %in% c("het", "hom", "hemi")]
  d[, copies := fifelse(zygosity == "het", "het", "hom")]
  overall <- d[, .(tests = .N, median_beta = round(median(carrier_beta), 3), mean_beta = round(mean(carrier_beta), 3),
                   pct_negative = round(100 * mean(carrier_beta < 0), 1)), by = copies]
  w <- d[, .(b = mean(carrier_beta)), by = .(Gene, cell_type, copies)]
  w <- as.data.table(data.table::dcast(w, Gene + cell_type ~ copies, value.var = "b"))
  if (!all(c("het", "hom") %in% names(w))) { cat("\n==", label, "== no gene x cell type with both het and hom\n"); print(overall); return(invisible(NULL)) }
  w <- w[!is.na(w$het) & !is.na(w$hom)]
  wt <- wilcox.test(w$hom, w$het, paired = TRUE)
  cat("\n==", label, "==\n"); print(overall)
  cat("Gene x cell-type pairs with both het and hom carriers:", nrow(w),
      "| median (hom - het) beta:", round(median(w$hom - w$het), 3),
      "| hom more negative in", round(100 * mean(w$hom < w$het), 1), "% | paired Wilcoxon p =", signif(wt$p.value, 3), "\n")
  list(overall = overall, within = w, p = wt$p.value)
}
x1_main <- dose(rv_l, "Main model (row-per-variant)")
x1_sens <- dose(pd_l, "Sensitivity (per-donor)")
saveRDS(list(main = x1_main, per_donor = x1_sens), file.path(OUT_DIR, "r2_X1_het_vs_hom.rds"))

# ---- 3. Convergent genes: single-variant and burden support ---------------
sv_lof <- as.data.table(readRDS(file.path(OUT_DIR, "r2_lof_results_rowperplof_ROHcorrected.rds")))[significant == TRUE]
sv_mis <- as.data.table(readRDS(file.path(OUT_DIR, "r2_mis_results_rowpervariant_ROHcorrected.rds")))[significant == TRUE]
bur    <- readRDS(file.path(OUT_DIR, "r2_burden_results_new.rds"))[significant == TRUE]
bur[, class := fifelse(grepl("^pLoF", annotation), "pLoF", "missense")]

gene_sv <- rbind(sv_lof[, .(class = "pLoF", sv_dir = paste(sort(unique(sign(carrier_beta))), collapse = "/"),
                            sv_variants = uniqueN(varID), sv_celltypes = paste(sort(unique(cell_type)), collapse = ", ")), by = .(Gene, SYMBOL)],
                 sv_mis[, .(class = "missense", sv_dir = paste(sort(unique(sign(carrier_beta))), collapse = "/"),
                            sv_variants = uniqueN(varID), sv_celltypes = paste(sort(unique(cell_type)), collapse = ", ")), by = .(Gene, SYMBOL)])
gene_bur <- bur[, .(bur_dir = paste(sort(unique(sign(beta))), collapse = "/"), bur_annotations = uniqueN(annotation),
                    bur_celltypes = paste(sort(unique(celltype)), collapse = ", ")), by = .(Gene, class)]

conv <- merge(gene_sv, gene_bur, by = c("Gene", "class"))           # same variant class in both
conv[, `:=`(direction_agrees = sv_dir == bur_dir,
            shared_celltypes = mapply(function(a, b) length(intersect(strsplit(a, ", ")[[1]], strsplit(b, ", ")[[1]])), sv_celltypes, bur_celltypes))]
mixed <- merge(gene_sv, gene_bur, by = "Gene", suffixes = c("_sv", "_bur"))[class_sv != class_bur & !Gene %in% conv$Gene]

cat("Convergent genes (same class):", uniqueN(conv$Gene), "| pLoF:", conv[class == "pLoF", uniqueN(Gene)],
    "| missense:", conv[class == "missense", uniqueN(Gene)], "\n")
cat("  with consistent direction:", conv[direction_agrees == TRUE, uniqueN(Gene)],
    "| with >= 1 shared cell type:", conv[shared_celltypes > 0, uniqueN(Gene)], "\n")
cat("Mixed-class support only (e.g. pLoF burden + missense single-variant):", uniqueN(mixed$Gene), "\n")
print(conv[order(class, -direction_agrees, -shared_celltypes),
           .(class, SYMBOL, sv_dir, bur_dir, direction_agrees, sv_variants, bur_annotations, shared_celltypes)], nrows = 100)

saveRDS(list(convergent = conv, mixed = mixed), file.path(OUT_DIR, "r2_convergent_genes_rowvariant.rds"))
fwrite(conv[order(class, SYMBOL)], file.path(OUT_DIR, "r2_convergent_genes_rowvariant.csv"))

conv_final <- conv[direction_agrees == TRUE & shared_celltypes > 0]
cat("Final convergent genes:", uniqueN(conv_final$Gene), "| pLoF:", conv_final[class == "pLoF", uniqueN(Gene)],
    "| missense:", conv_final[class == "missense", uniqueN(Gene)], "\n")
saveRDS(conv_final, file.path(OUT_DIR, "r2_convergent_genes_final.rds"))
fwrite(conv_final[order(class, -shared_celltypes, SYMBOL)], file.path(OUT_DIR, "r2_convergent_genes_final.csv"))
