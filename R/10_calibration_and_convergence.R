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
#          OUT_DIR/convergent_genes.rds/.csv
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

# Variant-level strata: MAF bin
strata <- bind_rows(
  lofc %>% group_by(varID) %>% summarise(MAF = first(MAF), .groups = "drop") %>% mutate(type = "pLoF"),
  misc %>% group_by(varID) %>% summarise(MAF = first(MAF), .groups = "drop") %>% mutate(type = "missense")) %>%
  mutate(maf_bin = cut(MAF, c(-Inf, 1e-4, 1e-3, 1e-2), labels = c("A: <0.0001", "B: 0.0001-0.001", "C: 0.001-0.01")))

# Carriers are counted among donors with expression data (Table S.11)
sv_all <- bind_rows(readRDS(file.path(OUT_DIR, "single_variant_pLoF.rds")) %>% transmute(varID, sampleID, p = carrier_p_value, type = "pLoF"),
                    readRDS(file.path(OUT_DIR, "single_variant_missense.rds")) %>% transmute(varID, sampleID, p = carrier_p_value, type = "missense"))
strata <- strata %>% select(varID, type, maf_bin) %>%
  inner_join(sv_all %>% group_by(varID, type) %>% summarise(n_car = n_distinct(sampleID), .groups = "drop"), by = c("varID", "type")) %>%
  mutate(car_bin = cut(n_car, c(0, 1, 2, Inf), labels = c("1 carrier", "2 carriers", "3 or more carriers")))
pd <- sv_all %>% filter(!is.na(p), p > 0) %>% left_join(strata, by = c("varID", "type"))

lambda <- function(p) median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)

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
       title = "Single-variant expression model: QQ plots by MAF and number of carriers")
ggsave(file.path(FIG_DIR, "r2_qq_perdonor_MAF_carriers.png"), p_qq, width = 8, height = 12, dpi = 300, bg = "white")

# ---- 2. Do two lost copies reduce expression more than one? ---------------
sv_l <- as.data.table(readRDS(file.path(OUT_DIR, "single_variant_pLoF.rds")))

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
x1 <- dose(sv_l, "pLoF, heterozygous vs homozygous or hemizygous")
saveRDS(x1, file.path(OUT_DIR, "r2_X1_het_vs_hom.rds"))

# ---- 3. Convergent genes: significant in both analyses ---------------------
# Same variant class and same direction of effect. The two analyses do not have
# to be significant in the same cell type; shared cell types are only counted.
sv <- rbind(as.data.table(readRDS(file.path(OUT_DIR, "single_variant_pLoF.rds")))[significant == TRUE & carrier_beta < 0, .(Gene, SYMBOL, varID, cell_type, carrier_beta, class = "pLoF")],
            as.data.table(readRDS(file.path(OUT_DIR, "single_variant_missense.rds")))[significant == TRUE, .(Gene, SYMBOL, varID, cell_type, carrier_beta, class = "missense")])
bur <- as.data.table(readRDS(file.path(OUT_DIR, "burden_results.rds")))[significant == TRUE]
bur[, class := fifelse(grepl("^pLoF", annotation), "pLoF", "missense")]

gene_sv  <- sv[, .(SYMBOL = SYMBOL[1], sv_variants = uniqueN(varID), sv_celltypes = paste(sort(unique(cell_type)), collapse = ", ")),
               by = .(Gene, class, direction = fifelse(carrier_beta < 0, "decreased", "increased"))]
gene_bur <- bur[, .(bur_annotations = uniqueN(annotation), bur_celltypes = paste(sort(unique(celltype)), collapse = ", ")),
                by = .(Gene, class, direction = fifelse(beta < 0, "decreased", "increased"))]
conv <- merge(gene_sv, gene_bur, by = c("Gene", "class", "direction"))
conv[, shared_celltypes := as.integer(mapply(function(a, b) length(intersect(strsplit(a, ", ")[[1]], strsplit(b, ", ")[[1]])),
                                             sv_celltypes, bur_celltypes))]

cat("Convergent genes | pLoF:", conv[class == "pLoF", uniqueN(Gene)], "| missense:", conv[class == "missense", uniqueN(Gene)], "\n")
cat("  of which with >= 1 shared cell type | pLoF:", conv[class == "pLoF" & shared_celltypes > 0, uniqueN(Gene)],
    "| missense:", conv[class == "missense" & shared_celltypes > 0, uniqueN(Gene)], "\n")
print(conv[order(class, direction, -shared_celltypes), .(class, SYMBOL, direction, sv_variants, bur_annotations, shared_celltypes)], nrows = 100)

saveRDS(conv, file.path(OUT_DIR, "convergent_genes.rds"))
fwrite(conv[order(class, direction, -shared_celltypes, SYMBOL)], file.path(OUT_DIR, "convergent_genes.csv"))
