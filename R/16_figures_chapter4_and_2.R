# =============================================================================
# Chapter IV and Chapter II summary figures and tables
#
#   Fig 4.3.1-1   pLI of genes significant in the burden models
#   Fig 4.3.1-2   carrier effect size across pLI categories (+ Table 4.3.1-1)
#   Fig 4.3.2-1/2 forest plots: pLoF and homozygous missense in pLI-constrained genes
#   Fig 4.3.2-3   MAF vs. carrier effect size by pLI category
#   Table S.10    original vs. revised Chapter III results (CSV)
#   Fig 4.3.3-A   EHR discovery vs. replication by tier (+ formatted table)
#   Fig 4.3.3-B   REST pLoF and menorrhagia: relatedness sensitivity
#   Fig 2.3.5     rare-variant genotypes in ROHs (+ Tables 2.3.5-1/2)
#   Tables S.5 / S.6 formatted
#   Fig 4.2.3-1   EHR overview in the Cardinal discovery donors
#   Fig 4.2.3-2   phenotype prevalence by sex, all Genes & Health participants
#
# pLI-constrained = gnomAD pLI >= 0.999. Variant level: one value per variant =
# mean carrier beta across the cell types where it is significant.
# Requires 05-14. Output: FIG_DIR (PDF + PNG at 300 dpi) and CSV tables.
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

source("R/utils.R")
gnomad_min_pli <- load_gnomad_pli(cfg$gnomad_constraint)
all_lof_variants <- read.csv(cfg$lofs_complete)
missense <- fread(cfg$missense_homs_55k)
figdir <- FIG_DIR
melt <- data.table::melt; dcast <- data.table::dcast
# ---- Part C: constraint ---------------------------------------------------------
pli_cut <- 0.999

L1 <- as.data.table(readRDS(file.path(OUT_DIR, "r2_lof_results_rowperplof_ROHcorrected.rds")))
M1 <- as.data.table(readRDS(file.path(OUT_DIR, "r2_mis_results_rowpervariant_ROHcorrected.rds")))
B1 <- as.data.table(readRDS(file.path(OUT_DIR, "r2_burden_results_new.rds")))
gp <- as.data.table(gnomad_min_pli)
for (d in list(L1, M1, B1)) d[, pLI := gp$lof.pLI[match(Gene, gp$gene_id)]]
pli_cat <- function(p) factor(fcase(p < 0.4, "<0.4", p < 0.7, "0.4-0.7", p < pli_cut, "0.7-<0.999", p >= pli_cut, "\u22650.999"),
                              levels = c("<0.4", "0.4-0.7", "0.7-<0.999", "\u22650.999"))
ct_lab <- function(x) gsub("_", " ", x)

# MAF per variant (cohort, from the called-variant tables)
mafL <- unique(as.data.table(all_lof_variants)[, .(varID, MAF)], by = "varID")
mafM <- unique(as.data.table(missense)[, .(varID, MAF)], by = "varID")

# ---- shared look ----------------------------------------------------
pal <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
pli_pal <- c("#c9dcf3", "#8fb6e6", "#4f8ed8", "#0b4f9c")      # one hue, light -> dark (sequential)
col_txt2 <- "#666666"
th <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        axis.line = element_line(colour = col_txt2, linewidth = 0.3), axis.ticks = element_line(colour = col_txt2, linewidth = 0.3),
        axis.text = element_text(colour = "#191919"), plot.title = element_text(face = "bold", size = 10),
        plot.subtitle = element_text(colour = col_txt2, size = 8), plot.caption = element_text(colour = col_txt2, size = 7, hjust = 0),
        legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 8),
        strip.text = element_text(face = "bold", size = 8, hjust = 0))
sv <- function(p, name, h, w = 16) {
  ggsave(file.path(figdir, paste0(name, ".pdf")), p, width = w, height = h, units = "cm")
  ggsave(file.path(figdir, paste0(name, ".png")), p, width = w, height = h, units = "cm", dpi = 300, bg = "white")
  cat("saved", name, "\n")
}
wrap2 <- function(p, n = 110) {
  for (k in c("subtitle", "caption")) if (!is.null(p$labels[[k]]) && is.character(p$labels[[k]]))
    p$labels[[k]] <- paste(strwrap(p$labels[[k]], n), collapse = "\n")
}
pfmt <- function(p) fifelse(p < 0.001, "P < 0.001", sprintf("P = %.3f", p))

# ---- variant-level tables -------------------------------------------
vL <- L1[significant == TRUE & carrier_beta < 0,
         .(beta = mean(carrier_beta), n_ct = uniqueN(cell_type), best_p = min(adj_p_value),
           carriers = uniqueN(sampleID), in_roh = any(roh_status == "in ROH")), by = .(varID, Gene, SYMBOL, pLI)]
vM <- M1[significant == TRUE,
         .(beta = mean(carrier_beta), n_ct = uniqueN(cell_type), best_p = min(adj_p_value),
           carriers = uniqueN(sampleID)), by = .(varID, Gene, SYMBOL, pLI)]
vL[, MAF := mafL$MAF[match(varID, mafL$varID)]]; vM[, MAF := mafM$MAF[match(varID, mafM$varID)]]
vv <- rbind(vL[, .(class = "pLoF", varID, SYMBOL, pLI, beta, MAF)], vM[, .(class = "Missense (homozygous)", varID, SYMBOL, pLI, beta, MAF)])
vv <- vv[!is.na(pLI)][, cat := pli_cat(pLI)]
vv[, class := factor(class, levels = c("pLoF", "Missense (homozygous)"))]
cat("Variants with pLI:", nrow(vv), "| missing MAF:", sum(is.na(vv$MAF)), "\n"); print(vv[, .N, by = .(class, cat)][order(class, cat)])

# =====================================================================
# Fig 4.3.1-1  pLI of genes significant in burden models
# =====================================================================
main6 <- c("pLoF_count", "missense_CADD", "missense_AlphaMissense", "missense_PolyPhen", "missense_SIFT", "missense_PrimateAI")
mlab  <- c(pLoF_count = "pLoF", missense_CADD = "Missense, CADD", missense_AlphaMissense = "Missense, AlphaMissense",
           missense_PolyPhen = "Missense, PolyPhen", missense_SIFT = "Missense, SIFT", missense_PrimateAI = "Missense, PrimateAI")
bg <- unique(B1[significant == TRUE & annotation %in% main6 & !is.na(pLI), .(annotation, Gene, pLI, dir = fifelse(beta < 0, "Decreased", "Increased"))])
bg <- bg[, .(pLI = pLI[1], dir = if (uniqueN(dir) > 1) "Both" else dir[1]), by = .(annotation, Gene)]
bs <- bg[, .(n = .N, med = median(pLI), pct_c = 100 * mean(pLI >= pli_cut)), by = annotation]
bg[, mod := factor(sprintf("%s\n(n = %d; median %.2f; %.0f%% \u2265%s)", mlab[annotation], bs$n[match(annotation, bs$annotation)],
                           bs$med[match(annotation, bs$annotation)], bs$pct_c[match(annotation, bs$annotation)], pli_cut))]
bg[, mod := factor(mod, levels = unique(bg[order(match(annotation, main6)), mod]))]
p1 <- ggplot(bg, aes(mod, pLI)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, fill = "#f2f2f2", colour = col_txt2, linewidth = 0.3) +
  geom_jitter(aes(colour = dir), width = 0.18, height = 0.005, size = 1.2, alpha = 0.85) +
  geom_hline(yintercept = pli_cut, linetype = "dashed", linewidth = 0.3, colour = col_txt2) +
  scale_colour_manual(values = c(Decreased = pal[1], Increased = pal[2], Both = pal[7])) +
  labs(x = NULL, y = "gnomAD pLI", title = "Loss-of-function constraint of genes with significant burden-expression associations",
       caption = sprintf("One point per gene (significant in any cell type, FDR < 0.05); colour = direction of expression change. Dashed line: pLI = %s.", pli_cut)) +
  th + theme(axis.text.x = element_text(size = 7))
bg[, mod := factor(sprintf("%s\nn = %d, median %.2f\n%.0f%% with pLI \u2265 %s", mlab[annotation], bs$n[match(annotation, bs$annotation)],
                           bs$med[match(annotation, bs$annotation)], bs$pct_c[match(annotation, bs$annotation)], pli_cut))]
bg[, mod := factor(mod, levels = unique(bg[order(match(annotation, main6)), mod]))]
p1 <- p1 %+% bg
sv(wrap2(p1), "Fig_4.3.1-1_pLI_burden_genes", h = 12, w = 20)

# =====================================================================
# Fig 4.3.1-2 + Table 4.3.1-1  effect size across pLI categories
# =====================================================================
pw <- vv[, {
  cats <- levels(cat); r <- list()
  for (i in 1:3) for (j in (i + 1):4) {
    a <- beta[cat == cats[i]]; b <- beta[cat == cats[j]]
    if (length(a) >= 3 && length(b) >= 3) r[[length(r) + 1]] <- data.table(group1 = cats[i], group2 = cats[j], n1 = length(a), n2 = length(b),
                                                                           median1 = median(a), median2 = median(b), p = wilcox.test(a, b)$p.value)
  }
  rbindlist(r)
}, by = class]
pw[, p_BH := p.adjust(p, "BH"), by = class]
pw[, sig := fcase(p_BH <= 0.001, "***", p_BH <= 0.01, "**", p_BH <= 0.05, "*", default = "NS")]
pw[, `:=`(median1 = round(median1, 3), median2 = round(median2, 3), p_BH_txt = pfmt(p_BH))]
print(pw); fwrite(pw, file.path(figdir, "Table_4.3.1-1_pLI_pairwise_wilcoxon.csv"))
sm <- vv[, .(n = .N, med = median(beta)), by = .(class, cat)]
p2 <- ggplot(vv, aes(cat, beta, fill = cat)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = col_txt2) +
  geom_violin(scale = "width", width = 0.85, colour = NA, alpha = 0.9) +
  geom_boxplot(width = 0.14, outlier.shape = NA, fill = "white", colour = "#191919", linewidth = 0.3) +
  geom_text(data = sm, aes(cat, Inf, label = sprintf("n = %s\nmedian %.3f", comma(n), med)), inherit.aes = FALSE,
            vjust = 1.2, size = 2.2, lineheight = 0.9, colour = col_txt2) +
  facet_wrap(~ class, scales = "free_y") +
  scale_fill_manual(values = pli_pal, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(x = "gnomAD pLI category", y = "Carrier effect on expression (mean \u03b2 per variant)",
       title = "Expression effect of significant variants across loss-of-function constraint categories",
       caption = "One value per significant variant (mean carrier \u03b2 across the cell types where it is significant; pLoF: decreased expression only). Pairwise two-sided Wilcoxon tests with BH correction within class: Table 4.3.1-1.") + th
sv(wrap2(p2), "Fig_4.3.1-2_beta_by_pLI_category", h = 11, w = 19)

# =====================================================================
# Fig 4.3.2-1 / 4.3.2-2  forest plots in pLI-constrained genes
# =====================================================================
ci_of <- function(d) {      # 95% CI from beta and two-sided P (normal approximation)
  z <- qnorm(pmax(d$carrier_p_value, 1e-300) / 2, lower.tail = FALSE); se <- abs(d$carrier_beta) / z
  d[, `:=`(lo = carrier_beta - 1.96 * se, hi = carrier_beta + 1.96 * se)]
}
# pLoF: per gene, its most significant decreased association
fL <- L1[significant == TRUE & carrier_beta < 0 & pLI >= pli_cut][order(adj_p_value)][, .SD[1], by = SYMBOL]
nct <- L1[significant == TRUE & carrier_beta < 0 & pLI >= pli_cut, .(n_ct = uniqueN(cell_type), n_var = uniqueN(varID),
                                                                     roh = fifelse(any(roh_status == "in ROH"), "\u22651 carrier in ROH", "All carriers outside ROH")), by = SYMBOL]
fL <- merge(ci_of(fL), nct, by = "SYMBOL")[order(-n_ct, adj_p_value)][1:min(.N, 40)]
fL[, lab := sprintf("%s  (%s; %d ct)", SYMBOL, ct_lab(cell_type), n_ct)]
fL[, lab := factor(lab, levels = rev(lab))]
p3 <- ggplot(fL, aes(carrier_beta, lab, colour = roh)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = col_txt2) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.5) + geom_point(size = 1.8) +
  scale_colour_manual(values = c("All carriers outside ROH" = pal[1], "\u22651 carrier in ROH" = pal[2])) +
  labs(x = "Carrier effect on expression (\u03b2, 95% CI)", y = NULL,
       title = sprintf("pLoF variants in loss-of-function-intolerant genes (pLI \u2265 %s)", pli_cut),
       subtitle = sprintf("%d genes with significant decreased expression; the 40 significant in most cell types are shown", uniqueN(L1[significant == TRUE & carrier_beta < 0 & pLI >= pli_cut, SYMBOL])),
       caption = "Each row: the gene's most significant association (cell type in brackets; ct = number of cell types with significant decreased expression). CI from \u03b2 and P (normal approximation). Full list: Table S.5.") +
  th + theme(axis.text.y = element_text(size = 6.5), panel.grid.major.y = element_blank())

fM <- M1[significant == TRUE & pLI >= pli_cut][order(adj_p_value)][, .SD[1], by = varID]
nctm <- M1[significant == TRUE & pLI >= pli_cut, .(n_ct = uniqueN(cell_type)), by = varID]
fM <- merge(ci_of(fM), nctm, by = "varID")[order(-n_ct, adj_p_value)][1:min(.N, 40)]
fM[, dir := fifelse(carrier_beta < 0, "Decreased", "Increased")]
fM[, lab := sprintf("%s  %s  (%d ct)", SYMBOL, varID, n_ct)]; fM[, lab := factor(lab, levels = rev(lab))]
p4 <- ggplot(fM, aes(carrier_beta, lab, colour = dir)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = col_txt2) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.5) + geom_point(size = 1.8) +
  scale_colour_manual(values = c(Decreased = pal[1], Increased = pal[2])) +
  labs(x = "Carrier effect on expression (\u03b2, 95% CI)", y = NULL,
       title = sprintf("Homozygous missense variants in loss-of-function-intolerant genes (pLI \u2265 %s)", pli_cut),
       subtitle = sprintf("%d significant variants in %d genes (%d decreased, %d increased); the 40 significant in most cell types are shown",
                          uniqueN(vM[pLI >= pli_cut, varID]), uniqueN(vM[pLI >= pli_cut, SYMBOL]), vM[pLI >= pli_cut & beta < 0, .N], vM[pLI >= pli_cut & beta > 0, .N]),
       caption = "Each row: the variant's most significant association; ct = number of cell types where it is significant. CI from \u03b2 and P (normal approximation).") +
  th + theme(axis.text.y = element_text(size = 6.5), panel.grid.major.y = element_blank())

wrap2 <- function(p, n = 110, nt = n) {
  if (!is.null(p$labels$title) && is.character(p$labels$title)) p$labels$title <- paste(strwrap(p$labels$title, nt), collapse = "\n")
  for (k in c("subtitle", "caption")) if (!is.null(p$labels[[k]]) && is.character(p$labels[[k]]))
    p$labels[[k]] <- paste(strwrap(p$labels[[k]], n), collapse = "\n")
}
edge <- theme(plot.title.position = "plot", plot.caption.position = "plot")
sv(wrap2(p4 + edge, 100, 75), "Fig_4.3.2-2_forest_missense_constrained", h = 20, w = 18)
sv(wrap2(p3 + edge, 100, 75), "Fig_4.3.2-1_forest_pLoF_constrained", h = 20, w = 17)

# =====================================================================
# Fig 4.3.2-3  MAF vs effect size by pLI category
# =====================================================================
vf <- vv[!is.na(MAF) & MAF > 0]
fits <- vf[, { f <- lm(beta ~ log10(MAF)); s <- summary(f)
.(n = .N, slope = coef(f)[2], r2 = s$r.squared, p = coef(s)[2, 4]) }, by = .(class, cat)]
fits[, lab := sprintf("n = %s\nslope = %.3f per log10 MAF\nR\u00b2 = %.3f, %s", comma(n), slope, r2, pfmt(p))]
print(fits); fwrite(fits, file.path(figdir, "Fig_4.3.2-3_MAF_beta_fits.csv"))
p5 <- ggplot(vf, aes(MAF, beta)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = col_txt2) +
  geom_point(aes(colour = cat), size = 0.7, alpha = 0.6) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#191919", linewidth = 0.5, fill = "#bdbdbd") +
  geom_text(data = fits, aes(x = Inf, y = Inf, label = lab), hjust = 1.05, vjust = 1.2, size = 2.1, lineheight = 0.9, colour = col_txt2) +
  facet_grid(class ~ cat, scales = "free_y") +
  scale_x_log10(labels = function(x) format(x, scientific = TRUE, digits = 1)) +
  scale_colour_manual(values = pli_pal, guide = "none") +
  labs(x = "Minor allele frequency in Genes & Health (log scale)", y = "Carrier effect on expression (mean \u03b2 per variant)",
       title = "Allele frequency and expression effect of significant variants, by gnomAD pLI category",
       caption = "One point per significant variant. Lines: linear fit of \u03b2 on log10 MAF with 95% CI.") +
  th + theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 6.5))

fits[, `:=`(ypos = fifelse(class == "pLoF", -Inf, Inf), vj = fifelse(class == "pLoF", -0.1, 1.1))]
p5$layers[[4]] <- geom_label(data = fits, aes(x = Inf, y = ypos, label = lab, vjust = vj), hjust = 1.03, size = 2.1, lineheight = 0.9,
                             colour = "#191919", fill = "white", alpha = 0.85, label.size = 0, label.padding = unit(0.12, "lines"))
sv(wrap2(p5, 130), "Fig_4.3.2-3_MAF_vs_beta_by_pLI", h = 13, w = 22)

# ---- Part D: summary tables, EHR, REST, enrichment ----------------------------
pal <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
col_txt2 <- "#666666"
th <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        axis.line = element_line(colour = col_txt2, linewidth = 0.3), axis.ticks = element_line(colour = col_txt2, linewidth = 0.3),
        axis.text = element_text(colour = "#191919"), plot.title = element_text(face = "bold", size = 10),
        plot.subtitle = element_text(colour = col_txt2, size = 8), plot.caption = element_text(colour = col_txt2, size = 7, hjust = 0),
        plot.title.position = "plot", plot.caption.position = "plot",
        legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 8))
sv <- function(p, name, h, w = 16) {
  ggsave(file.path(figdir, paste0(name, ".pdf")), p, width = w, height = h, units = "cm")
  ggsave(file.path(figdir, paste0(name, ".png")), p, width = w, height = h, units = "cm", dpi = 300, bg = "white")
  cat("saved", name, "\n")
}
wrapt <- function(x, n) paste(strwrap(x, n), collapse = "\n")
pfmt <- function(p) fifelse(is.na(p), NA_character_, fifelse(p < 0.001, "P < 0.001", sprintf("%.3f", p)))
ann <- function(p, title = NULL, caption = NULL, n = 115) patchwork::plot_annotation(title = title, caption = if (!is.null(caption)) wrapt(caption, n),
                                                                                     theme = theme(plot.title = element_text(face = "bold", size = 10), plot.caption = element_text(colour = col_txt2, size = 7, hjust = 0)))

# =====================================================================
# Table 1.10  original vs revised
# =====================================================================
s110 <- readRDS(file.path(OUT_DIR, "r2_1.10_old_vs_new.rds"))
rv <- setNames(as.character(s110$summary$revised), s110$summary$metric)
t110 <- data.table(
  Result = c("Significant pLoF variants (genes)", "Significant pLoF variants with a carrier in ROH",
             "Significant missense variants (genes)", "Missense: increased / decreased expression (%)",
             "Significant pLoF burden gene-cell type pairs", "Significant missense burden gene-cell type pairs",
             "Cell types with most pLoF burden genes",
             "pLoF-associated genes with pLI = 1", "Convergent genes, pLoF", "Original convergent genes retained",
             "Convergent genes, missense"),
  Original = c("1,736 (1,386)", "247 (14.2%)", "2,599 (2,026)", "47.6 / 52.4", "not reported", "not reported",
               "CD14+ and CD16+ monocytes 17 each; CD8 EMRA and CD16 NK 11 each", "54", "29", "-", "not defined"),
  Revised = c(sprintf("%s (%s)", comma(as.numeric(rv["Significant pLoF variants"])), comma(as.numeric(rv["Genes (pLoF)"]))),
              rv["Significant pLoF variants in ROH"],
              sprintf("%s (%s)", comma(as.numeric(rv["Significant missense variants"])), comma(as.numeric(rv["Genes (missense)"]))),
              rv["Missense up / down (%)"], rv["Significant burden gene-cell type pairs (pLoF)"],
              rv["Significant burden gene-cell type pairs (missense)"], rv["Top pLoF burden cell types"],
              rv["pLI = 1 genes (pLoF)"], rv["Convergent genes (pLoF)"],
              sprintf("%d of 29", length(intersect(s110$old29, c(s110$conv_any[class == "pLoF", SYMBOL], "DDX58"[("RIGI" %in% s110$conv_any$SYMBOL)])))),
              as.character(s110$conv_any[class == "missense", uniqueN(SYMBOL)])))
print(t110); fwrite(t110, file.path(figdir, "Table_1.10_original_vs_revised.csv"))

# =====================================================================
# EHR: discovery vs replication, tiers
# =====================================================================
er <- as.data.table(readRDS(file.path(OUT_DIR, "r2_ehr_replication.rds")))
tt <- fread(file.path(OUT_DIR, "r2_ehr_three_tier_table.csv"))
er[, tier_lab := sub("^[0-9]+ ", "", tier)]
er[, tier_lab := factor(tier_lab, levels = c("Replicated", "Not supported", "Inconclusive"))]
tc <- er[, .N, by = tier_lab][order(tier_lab)]
tc_inc <- er[tier_lab == "Inconclusive", .N, by = .(why = fifelse(rep_carriers == 0, "no carriers outside Cardinal", "other"))]
print(tc); print(tc_inc)
pe <- er[!is.na(rep_OR) & is.finite(rep_OR) & rep_OR > 0]
lab_e <- pe[tier_lab == "Replicated" | (!is.na(rep_p_one) & rep_p_one < 0.05)]
lab_e[, lab := paste0(SYMBOL, ": ", gsub("_", " ", phenotype))]
pD1a <- ggplot(pe, aes(disc_OR_h, rep_OR, colour = tier_lab)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3, colour = col_txt2) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = col_txt2) +
  geom_linerange(aes(ymin = pmax(rep_CI_low, 1e-2), ymax = pmin(rep_CI_high, 1e3)), linewidth = 0.3, alpha = 0.5) +
  geom_point(size = 1.6) +
  { if (requireNamespace("ggrepel", quietly = TRUE)) ggrepel::geom_text_repel(data = lab_e, aes(label = lab), size = 2.2, colour = "#191919",
                                                                              min.segment.length = 0, segment.size = 0.25, max.overlaps = Inf, seed = 1) else geom_text(data = lab_e, aes(label = lab), size = 2.2, vjust = -0.8, colour = "#191919") } +
  scale_x_log10() + scale_y_log10(labels = function(x) format(x, drop0trailing = TRUE)) +
  scale_colour_manual(values = c(Replicated = pal[6], "Not supported" = "#9a9a9a", Inconclusive = pal[4]), drop = FALSE) +
  labs(x = "Discovery OR (Cardinal, Haldane-corrected)", y = "Replication OR (non-Cardinal, Firth; 95% CI)", title = "A  Discovery vs replication") + th
pD1b <- ggplot(tc, aes(tier_lab, N, fill = tier_lab)) +
  geom_col(width = 0.6, colour = "white", show.legend = FALSE) +
  geom_text(aes(label = N), vjust = -0.3, size = 2.6) +
  scale_fill_manual(values = c(Replicated = pal[6], "Not supported" = "#9a9a9a", Inconclusive = pal[4])) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = "Variant-phenotype pairs", title = "B  Pairs per tier") + th + theme(panel.grid.major.x = element_blank())
capE <- sprintf(paste0("A: one point per pair with carriers in the replication set (%d of %d); dashed line: equal ORs. Labelled: replicated pair and pairs with one-sided P < 0.05 in replication. ",
                       "Tiers: replicated = BH-adjusted one-sided P < 0.05 in 43,764 non-Cardinal participants; not supported = upper 95%% CI of the replication OR below the discovery OR; inconclusive = neither (%d of them with no carriers outside Cardinal)."),
                nrow(pe), nrow(er), tc_inc[why == "no carriers outside Cardinal", N])
pD1 <- (pD1a + pD1b + patchwork::plot_layout(widths = c(2.2, 1))) + ann(NULL, title = "Replication of discovery variant-phenotype pairs", caption = capE)
sv(pD1, "Fig_4.3.3-A_EHR_discovery_vs_replication", h = 13, w = 20)
tt_out <- tt[order(tier, rep_p)][, phenotype := gsub("_", " ", phenotype)]
fwrite(tt_out, file.path(figdir, "Table_4.3.3_EHR_three_tiers.csv"))

# =====================================================================
# REST - menorrhagia: relatedness sensitivity
# =====================================================================
rr <- readRDS(file.path(OUT_DIR, "r2_X2_rest_pruned_replication.rds"))
dq <- rr$draws
fr <- rbind(rr$orig[, .(analysis = "All carriers", carriers, car_affected, OR, lo = CI_low, hi = CI_high, p = p_one_sided)],
            rr$seed1[, .(analysis = "One random carrier per family (seed 1)", carriers, car_affected, OR, lo = CI_low, hi = CI_high, p = p_one_sided)],
            dq[, .(analysis = "1,000 random draws (median; 2.5-97.5th centile of ORs)", carriers = median(carriers), car_affected = median(car_affected),
                   OR = median(OR), lo = quantile(OR, 0.025), hi = quantile(OR, 0.975), p = median(p_one_sided))])
fr[, lab := sprintf("%s\n%d carriers, %d affected; OR %.2f (%.2f-%.2f); %s", analysis, round(carriers), round(car_affected), OR, lo, hi,
                    fifelse(p < 0.001, "P < 0.001", sprintf("P = %.3f", p)))]
fr[, lab := factor(lab, levels = rev(lab))]
pD2a <- ggplot(fr, aes(OR, lab)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = col_txt2) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.6, colour = pal[1]) +
  geom_point(size = 2.4, colour = pal[1]) + scale_x_log10(breaks = c(1, 2, 4, 8, 16)) +
  labs(x = "Odds ratio (log scale)", y = NULL, title = "A  Estimates") + th + theme(axis.text.y = element_text(size = 7))
pD2b <- ggplot(dq, aes(OR)) +
  geom_histogram(bins = 30, fill = pal[1], colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = rr$orig$OR, linetype = "dashed", colour = pal[2], linewidth = 0.4) +
  annotate("text", x = rr$orig$OR, y = Inf, label = "all carriers", vjust = 1.5, hjust = -0.05, size = 2.3, colour = pal[2]) +
  labs(x = "OR across 1,000 draws", y = "Draws", title = "B  Draw-to-draw variation",
       subtitle = sprintf("one-sided P < 0.05 in %.0f%% of draws", 100 * mean(dq$p_one_sided < 0.05))) + th
capR <- "REST pLoF (chr4_56910629_G_T) and menorrhagia/polymenorrhoea in non-Cardinal women; Firth logistic regression, one-sided P. Relatives (KING kinship >= 0.0442, i.e. third degree or closer) grouped into families; one carrier per family kept at random. Related non-carriers were not removed."
pD2 <- (pD2a + pD2b + patchwork::plot_layout(widths = c(1.5, 1))) + ann(NULL, title = "REST pLoF and menorrhagia: robustness to relatedness among carriers", caption = capR)
sv(pD2, "Fig_4.3.3-B_REST_relatedness", h = 9, w = 20)

# =====================================================================
# Chapter II enrichment
# =====================================================================
oe <- fread(file.path(OUT_DIR, "r2_enrichment_OE_callable.csv"))
oe[, grp := factor(paste0(class, ", ", fifelse(zygosity == "hom", "homozygous", "heterozygous")))]
oe[, grp := factor(grp, levels = oe[order(zygosity, class), grp])]
pD3a <- ggplot(oe, aes(OE_target, grp, fill = zygosity)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = col_txt2) +
  geom_col(width = 0.6, colour = "white") +
  geom_text(aes(label = sprintf("%.2f  (%s/%s in ROH)", OE_target, comma(observed_in_roh), comma(n))), hjust = -0.08, size = 2.2) +
  scale_x_log10(expand = expansion(mult = c(0, 0.55))) +
  scale_fill_manual(values = c(het = pal[1], hom = pal[2]), labels = c("heterozygous", "homozygous")) +
  labs(x = "Observed / expected genotypes in ROH (log scale)", y = NULL, title = "A  Enrichment in ROH") + th
hm <- fread(file.path(OUT_DIR, "r2_enrichment_hom_by_MAF.csv"))
hm[, maf_bin := factor(maf_bin, levels = unique(maf_bin))]
hm[, class := factor(class, levels = c("synonymous", "missense", "pLoF"))]
pD3b <- ggplot(hm, aes(maf_bin, pct_in_roh, colour = class, group = class)) +
  geom_line(linewidth = 0.5, position = position_dodge(0.3)) + geom_point(size = 2, position = position_dodge(0.3)) +
  geom_text(aes(label = sprintf("%.0f%%\nn=%s", pct_in_roh, comma(hom_genotypes))), position = position_dodge(0.3), vjust = -0.5, size = 1.9, lineheight = 0.85, show.legend = FALSE) +
  scale_colour_manual(values = c(synonymous = "#9a9a9a", missense = pal[7], pLoF = pal[2])) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(x = "Minor allele frequency", y = "Homozygous genotypes in ROH (%)", title = "B  Rarer homozygous alleles lie in ROH more often") + th
em <- readRDS(file.path(OUT_DIR, "r2_enrichment_model.rds")); print(em)
mm <- as.data.table(em$main); nm <- names(mm)
c_term <- nm[sapply(mm, is.character)][1]
c_est <- grep("^OR$|odds|estimate", nm, ignore.case = TRUE, value = TRUE)[1]
c_lo <- grep("low|lower|2\\.5", nm, ignore.case = TRUE, value = TRUE)[1]; c_hi <- grep("high|upper|97\\.5", nm, ignore.case = TRUE, value = TRUE)[1]
c_p <- grep("^p$|^p_|p\\.value|pr\\(", nm, ignore.case = TRUE, value = TRUE)[1]
cat("Model columns used:", c_term, c_est, c_lo, c_hi, c_p, "\n")
mo <- mm[, .(term = get(c_term), OR = get(c_est), lo = get(c_lo), hi = get(c_hi), p = get(c_p))]
if (any(mo$OR < 0, na.rm = TRUE)) mo[, `:=`(OR = exp(OR), lo = exp(lo), hi = exp(hi))]
mo <- mo[!grepl("Intercept", term)]
mo[, lab := sprintf("%s\nOR %s (%s-%s), %s", term, signif(OR, 3), signif(lo, 3), signif(hi, 3), fifelse(p < 0.001, "P < 0.001", sprintf("P = %.3f", p)))]
mo[, lab := factor(lab, levels = rev(lab))]
pD3c <- ggplot(mo, aes(OR, lab)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = col_txt2) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.5, colour = pal[1]) + geom_point(size = 2, colour = pal[1]) +
  scale_x_log10() + labs(x = "Odds ratio for lying in ROH (log scale)", y = NULL, title = "C  Model: in ROH ~ class + zygosity + log MAF + FROH") +
  th + theme(axis.text.y = element_text(size = 6.5))
capC <- "Genotypes within the callable exome target (Twist capture intersected with analysed genes, low-mappability regions and segmental duplications removed). A: expected = each donor's fraction of the callable target within ROH. B: homozygous genotypes only. C: logistic regression with donor-clustered standard errors; reference class synonymous, reference zygosity heterozygous."
pD3 <- ((pD3a + pD3b) / pD3c + patchwork::plot_layout(heights = c(1, 1.1))) + ann(NULL, title = "Rare variant genotypes in runs of homozygosity", caption = capC)
sv(pD3, "Fig_2.3.5_ROH_enrichment", h = 20, w = 20)
t235 <- oe[, .(Class = class, Zygosity = zygosity, Genotypes = n, `Observed in ROH` = observed_in_roh,
               `Expected (callable target)` = round(exp_target, 1), `Expected (FROH)` = round(exp_FROH, 1),
               `O/E (target)` = OE_target, `O/E (FROH)` = OE_FROH, Donors = donors, `Wilcoxon P` = wilcox_p)]
fwrite(t235, file.path(figdir, "Table_2.3.5-1_enrichment.csv"))
fwrite(mo[, .(term, OR, lo, hi, p)], file.path(figdir, "Table_2.3.5-2_enrichment_model.csv"))

# =====================================================================
# Tables S.5 / S.6 formatted
# =====================================================================
s5 <- fread(file.path(OUT_DIR, "r2_TableS5_freq_zygosity.csv"))
afc <- grep("AF$|_AF", names(s5), value = TRUE); rc <- grep("^ratio", names(s5), value = TRUE)
s5[, (afc) := lapply(.SD, function(x) signif(x, 3)), .SDcols = afc]
s5[, (rc) := lapply(.SD, function(x) round(x, 2)), .SDcols = rc]
s5[, pLI := round(pLI, 4)]
setorder(s5, type, SYMBOL, varID)
fwrite(s5, file.path(figdir, "Table_S.5_formatted.csv"))
s6 <- fread(file.path(OUT_DIR, "r2_TableS6_GWAS_LD_zygosity.csv"))
nc <- names(s6)[sapply(s6, is.numeric) & !grepl("carrier|het|hom|ROH_|n_|count", names(s6), ignore.case = TRUE)]
s6[, (nc) := lapply(.SD, function(x) signif(x, 3)), .SDcols = nc]
fwrite(s6, file.path(figdir, "Table_S.6_formatted.csv"))
cat("Done. Files in", figdir, "\n")

# ---- Fig 4.2.3-1: EHR overview (Cardinal discovery donors) ------------------
ph <- readRDS(file.path(OUT_DIR, "r2_ehr_phenotypes_clean.rds")); pn <- setdiff(names(ph), c("sampleID", "sex"))
rules <- list(
  "Cancer" = "carcinoma|cancer|lymphoma|leukaemia|myeloma|neoplasm|myelodysplastic|malignant|melanoma|sarcoma",
  "Infectious" = "infection|hepatitis|HIV|tuberculosis|sepsis|cystitis|appendicitis|osteomyelitis",
  "Mental and behavioural" = "depress|anxiety|bipolar|schizo|psychos|autism|ADHD|eating|alcohol|substance|dementia|learning_disab|obsessive|personality|PTSD",
  "Nervous system" = "epilep|migraine|sclerosis|parkinson|neuropath|neuron|myasthenia|palsy|intracranial|headache|autonomic|Meniere|neuromuscular|sleep",
  "Circulatory system" = "heart|cardi|atrial|hypertension|aneurysm|thrombo|stroke|cerebrovascular|haemorrhage|vascular|valve|infarction|venous|angio|arteritis|Raynaud",
  "Respiratory system" = "asthma|COPD|bronch|pulmonary|lung|rhinitis|sinusitis|nasal|sarcoid|asbestosis|pneumo|respir|apnoea|turbinates",
  "Digestive system" = "gastr|oesoph|bowel|coeliac|crohn|colitis|liver|cholelith|pancrea|diverticul|hernia|duoden|constipation|haemorrhoid|Barrett|enteropathic|appendic",
  "Genitourinary system" = "renal|kidney|nephr|menorrh|endometriosis|prostat|bladder|erectile|infertil|ovar|polycystic|uterine|genital|dysmenorrh|menopaus|urinary|GNH02",
  "Endocrine and metabolic" = "diabet|thyroid|obesity|gout|hyperparathyroid|adrenal|pituitar|prolactin|lipid|cholesterol|PCOS|metabolic|osteoporosis",
  "Blood" = "anaemia|haemophilia|thrombocyt|splen|immunodeficien|neutropenia|coagul|sickle|thalass|polycyth",
  "Musculoskeletal system" = "arthrit|spondyl|fibromyalgia|disc|osteo|fracture|lupus|enthesopath|synovial|vertebra|back_pain|tendin|muscul|hip|gout",
  "Skin" = "dermat|psoria|acne|alopecia|eczema|urticaria|hidradenitis|lichen|ulcer_of_the_skin|vitiligo|rosacea|JG_|blister|skin",
  "Eye and ear" = "glaucoma|cataract|macular|retin|uveitis|hearing|tinnitus|eye|keratoconus|otitis")
cat_of <- function(x) { for (k in names(rules)) if (grepl(rules[[k]], x, ignore.case = TRUE)) return(k); "Unassigned" }
pc <- data.table(phenotype = pn)[, category := sapply(phenotype, cat_of)]

fix <- c(
  # unassigned -> category
  Chronic_fatigue = "Nervous system", Cystic_Fibrosis = "Respiratory system", Downs_syndrome = "Mental and behavioural",
  Obstructive_and_reflux_uropathy = "Genitourinary system", Peptic_ulcer_disease = "Digestive system",
  Peripheral_arterial_disease = "Circulatory system", Polymyalgia_Rheumatica = "Musculoskeletal system",
  `Post-traumatic_stress_and_stress-related_disorders` = "Mental and behavioural", Scoliosis = "Musculoskeletal system",
  Sick_sinus_syndrome = "Circulatory system", Sjogrens_disease = "Musculoskeletal system",
  Somatoform_and_dissociative_disorders = "Mental and behavioural", Spina_bifida = "Nervous system",
  Spinal_stenosis = "Musculoskeletal system", Subdural_haematoma = "Circulatory system", Trigeminal_neuralgia = "Nervous system",
  Urolithiasis = "Genitourinary system", Visual_impairment_and_blindness = "Eye and ear",
  QOF_BMI30_COD = "Endocrine and metabolic", QOF_CAN_COD = "Cancer", QOF_CKD1AND2_COD = "Genitourinary system",
  QOF_DEM_COD = "Mental and behavioural", QOF_FHYP_COD = "Endocrine and metabolic", QOF_LD_COD = "Mental and behavioural",
  QOF_OSTR_COD = "Musculoskeletal system", QOF_PAD_COD = "Circulatory system", QOF_RARTH_COD = "Musculoskeletal system",
  QOF_REDEJCFRAC_COD = "Circulatory system", QOF_TIA_COD = "Circulatory system",
  # keyword rule got these wrong
  `Non-alcoholic_fatty_liver_disease_and_steatohepatitis` = "Digestive system", GNH0015_AcuteAppendicitis = "Digestive system",
  Gastrointestinal_angiodysplasia = "Digestive system", Enteropathic_arthropathy = "Musculoskeletal system",
  Meniere_disease = "Eye and ear", GNH0248_Preeclampsia_Eclampsia_GestationalHypertension = "Genitourinary system")
pc[grepl("malignan", phenotype, ignore.case = TRUE), category := "Cancer"]
pc[phenotype %in% names(fix), category := fix[phenotype]]
print(pc[, .N, by = category][order(-N)])
print(pc[category == "Unassigned", phenotype])
ofl <- fread(cfg$lof_formatted_info, select = c("FID", "in.cardinal"))
card <- unique(sub("^GNH-", "", ofl[in.cardinal == 1, FID]))
pcd <- ph[sub("^GNH-", "", sampleID) %in% card]
cat("Cardinal donors with EHR:", nrow(pcd), "| sex coding:"); print(table(pcd$sex))
lg <- melt(pcd[, c("sampleID", "sex", pn), with = FALSE], id.vars = c("sampleID", "sex"), variable.name = "phenotype", value.name = "y")[y == 1]
lg[, category := pc$category[match(phenotype, pc$phenotype)]][, Sex := fifelse(sex == 1, "Male", "Female")]
ra <- lg[, .N, by = .(category, Sex)]
pr <- lg[, .(donors = uniqueN(sampleID)), by = .(category, phenotype)][, .(present = .N), by = category]
pr <- merge(pc[, .(phenotypes = .N), by = category], pr, all.x = TRUE)[is.na(present), present := 0L]
ord <- ra[, .(t = sum(N)), by = category][order(t), category]; ra[, category := factor(category, levels = ord)]
pr[, category := factor(category, levels = ord)]
th <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
                                           plot.title = element_text(face = "bold", size = 10), legend.position = "bottom", legend.title = element_blank(),
                                           plot.caption = element_text(colour = "#666666", size = 7, hjust = 0), plot.title.position = "plot", plot.caption.position = "plot")
pE1 <- ggplot(ra, aes(N, category, fill = Sex)) + geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
  scale_fill_manual(values = c(Male = "#257de0", Female = "#f47230")) + scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Donor-phenotype records", y = NULL, title = "A  Records per category, by sex") + th
pE2 <- ggplot(pr, aes(phenotypes, category)) + geom_col(width = 0.7, fill = "#c9dcf3") + geom_col(aes(present), width = 0.7, fill = "#257de0") +
  geom_text(aes(label = sprintf("%d / %d", present, phenotypes)), hjust = -0.15, size = 2.3) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = "Phenotypes (dark: recorded in at least one donor)", y = NULL, title = "B  Phenotypes per category") + th
pE <- (pE1 + pE2) + patchwork::plot_annotation(title = sprintf("Health-record phenotypes in the %s Cardinal donors of the discovery set", comma(nrow(pcd))),
                                               caption = "233 curated phenotypes (Genes & Health 2025 phenotype release) grouped into organ-system categories. A donor contributes one record per phenotype present; sexes stacked.",
                                               theme = theme(plot.title = element_text(face = "bold", size = 10), plot.caption = element_text(colour = "#666666", size = 7, hjust = 0)))
ggsave(file.path(figdir, "Fig_4.2.3-1_EHR_overview.pdf"), pE, width = 20, height = 11, units = "cm")
ggsave(file.path(figdir, "Fig_4.2.3-1_EHR_overview.png"), pE, width = 20, height = 11, units = "cm", dpi = 300, bg = "white")

# ---- Fig 4.2.3-2: phenotype prevalence by sex, all G&H participants --------
ph <- readRDS(file.path(OUT_DIR, "r2_ehr_phenotypes_clean.rds")); pn <- setdiff(names(ph), c("sampleID", "sex"))
pc <- fread(file.path(OUT_DIR, "r2_ehr_phenotype_categories.csv"))
ph[, Sex := fifelse(sex == 1, "Male", fifelse(sex == 2, "Female", NA_character_))]
cat("All G&H participants with EHR:", nrow(ph), "| by sex:"); print(table(ph$Sex, useNA = "ifany"))

# prevalence per phenotype, overall and by sex (denominator = non-missing, so sex-restricted phenotypes use one sex)
pv <- rbindlist(lapply(pn, function(p) {
  y <- ph[[p]]; s <- ph$Sex
  data.table(phenotype = p,
             n = sum(y == 1, na.rm = TRUE), N = sum(!is.na(y)),
             n_F = sum(y == 1 & s == "Female", na.rm = TRUE), N_F = sum(!is.na(y) & s %in% "Female"),
             n_M = sum(y == 1 & s == "Male", na.rm = TRUE),   N_M = sum(!is.na(y) & s %in% "Male"))
}))
pv[, `:=`(pct = 100 * n / N, pct_F = 100 * n_F / pmax(N_F, 1), pct_M = 100 * n_M / pmax(N_M, 1))]
pv[N_F == 0, pct_F := NA]; pv[N_M == 0, pct_M := NA]
pv[, category := pc$category[match(phenotype, pc$phenotype)]]
pv[, name := gsub("_", " ", sub("^(GNH[0-9]+|MGH|JG|QOF)_", "", phenotype))]
tab <- pv[order(category, -pct), .(category, phenotype = name, n, N, pct = round(pct, 2), n_female = n_F, pct_female = round(pct_F, 2),
                                   n_male = n_M, pct_male = round(pct_M, 2))]
fwrite(tab, file.path(figdir, "Table_S_EHR_prevalence_all_GH.csv"))

# figure: top 5 per category, women left, men right
top <- pv[category != "Unassigned"][order(-pct)][, head(.SD, 5), by = category]
cat_ord <- top[, .(m = max(pct)), by = category][order(-m), category]
top[, category := factor(category, levels = cat_ord)]
top[, name := factor(name, levels = rev(top[order(category, -pct), name]))]
lf <- rbind(top[, .(category, name, Sex = "Female", val = -pct_F, pct = pct_F)], top[, .(category, name, Sex = "Male", val = pct_M, pct = pct_M)])[!is.na(val)]
lab <- top[, .(category, name, txt = sprintf("%s (%.1f%%)", comma(n), pct))]
xm <- max(abs(lf$val), na.rm = TRUE) * 1.15
pF <- ggplot(lf, aes(val, name, fill = Sex)) +
  geom_col(width = 0.75, colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "#666666") +
  geom_text(data = lab, aes(x = xm, y = name, label = txt), inherit.aes = FALSE, hjust = 1, size = 2, colour = "#666666") +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(limits = c(-xm, xm), labels = function(x) paste0(abs(x), "%")) +
  scale_fill_manual(values = c(Female = "#f47230", Male = "#257de0")) +
  labs(x = "Prevalence (women left, men right)", y = NULL,
       title = sprintf("Most common health-record phenotypes among %s Genes & Health participants", comma(nrow(ph))),
       caption = paste(strwrap("Five most prevalent phenotypes per organ-system category. Right: participants with the phenotype, n (% of all). Denominators per sex; sex-specific phenotypes are shown for one sex only. All 233 phenotypes with n and % overall and by sex: Supplementary Table.", 130), collapse = "\n")) +
  theme_minimal(base_size = 8) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), legend.position = "bottom", legend.title = element_blank(),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1, size = 7),
        plot.title = element_text(face = "bold", size = 10), plot.title.position = "plot", plot.caption.position = "plot",
        plot.caption = element_text(colour = "#666666", size = 7, hjust = 0))

# three most prevalent phenotypes per category (final version)
preg <- grepl("^GNH02[4-5]|Delivery|Gravidarum|Gestational|Preeclampsia", pv$phenotype, ignore.case = TRUE)
pv[preg, category := "Genitourinary system"]
pc[phenotype %in% pv[preg, phenotype], category := "Genitourinary system"]; fwrite(pc, file.path(OUT_DIR, "r2_ehr_phenotype_categories.csv"))
tab <- pv[order(category, -pct), .(category, phenotype = name, n, N, pct = round(pct, 2), n_female = n_F, pct_female = round(pct_F, 2),
                                   n_male = n_M, pct_male = round(pct_M, 2))]
fwrite(tab, file.path(figdir, "Table_S_EHR_prevalence_all_GH.csv"))

k <- 3
top <- pv[category != "Unassigned"][order(-pct)][, head(.SD, k), by = category]
top[, category := factor(category, levels = top[, .(m = max(pct)), by = category][order(-m), category])]
top[, name := factor(name, levels = rev(top[order(category, -pct), name]))]
lf <- rbind(top[, .(category, name, Sex = "Female", val = -pct_F)], top[, .(category, name, Sex = "Male", val = pct_M)])[!is.na(val)]
lab <- top[, .(category, name, txt = sprintf("%s (%.1f%%)", comma(n), pct))]
xm <- max(abs(lf$val), na.rm = TRUE) * 1.05
pF <- pF %+% lf +
  geom_text(data = lab, aes(x = xm * 1.55, y = name, label = txt), inherit.aes = FALSE, hjust = 1, size = 2.1, colour = "#191919") +
  scale_x_continuous(limits = c(-xm, xm * 1.55), breaks = seq(-40, 40, 20), labels = function(x) paste0(abs(x), "%")) +
  labs(caption = paste(strwrap(sprintf("Three most prevalent phenotypes per organ-system category. Right column: participants with the phenotype, n (%% of all). Denominators per sex; sex-specific phenotypes are shown for one sex only. All 233 phenotypes with n and %% overall and by sex: Supplementary Table."), 130), collapse = "\n"))
pF$layers[[3]] <- NULL   # drop the old label layer
ggsave(file.path(figdir, "Fig_4.2.3-2_EHR_prevalence_by_sex.pdf"), pF, width = 20, height = 17, units = "cm")
ggsave(file.path(figdir, "Fig_4.2.3-2_EHR_prevalence_by_sex.png"), pF, width = 20, height = 17, units = "cm", dpi = 300, bg = "white")
