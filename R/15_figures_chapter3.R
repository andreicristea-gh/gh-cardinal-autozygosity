# =============================================================================
# Chapter III figures and summary tables
#
#   Fig 3.3.1-1   pLoF volcano (ROH status; pLI-constrained genes labelled)
#   Fig 3.3.1-2   significant pLoF variants by LOFTEE class and ROH status,
#                 and the share of called variants that are significant
#   Fig 3.3.1-3   downregulated genes and variants per cell type
#   Fig 3.3.1-4   heatmap: top 25 pLI-constrained genes x cell type
#   Fig 3.3.2-1   missense volcano (homozygous genotypes)
#   Fig 3.3.3-1   burden QQ by model and lambda by cell type
#                 (+ Tables 3.3.3-1 / 3.3.3-2 as CSV)
#   Fig 3.3.3-3   significant genes per burden model x cell type
#   Fig 3.3.3-4   direction of significant burden associations per model
#   Table 3.3.4-1 convergent genes (CSV)
#
# Requires 05, 08 and 09. Output: FIG_DIR (PDF + PNG at 300 dpi).
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

source("R/utils.R")
gnomad_min_pli <- load_gnomad_pli(cfg$gnomad_constraint)
all_lof_variants <- read.csv(cfg$lofs_complete)
missense <- fread(cfg$missense_homs_55k)
figdir <- FIG_DIR
# ---- Part A: single-variant results ------------------------------------------
has_repel <- requireNamespace("ggrepel", quietly = TRUE)
has_patch <- requireNamespace("patchwork", quietly = TRUE)
cat("ggrepel:", has_repel, "| patchwork:", has_patch, "\n")

thr    <- 0.05 / 18                      # BH-adjusted threshold used throughout
pli_cut <- 0.999                         # pLI-constrained (Chapter IV rule)

L1  <- as.data.table(readRDS(file.path(OUT_DIR, "r2_lof_results_rowperplof_ROHcorrected.rds")))
M1  <- as.data.table(readRDS(file.path(OUT_DIR, "r2_mis_results_rowpervariant_ROHcorrected.rds")))
lof <- as.data.table(readRDS(file.path(OUT_DIR, "lof_roh_cardinal.rds")))
gp  <- as.data.table(gnomad_min_pli)
L1[, pLI := gp$lof.pLI[match(Gene, gp$gene_id)]]
M1[, pLI := gp$lof.pLI[match(Gene, gp$gene_id)]]
L1[, LoF := toupper(lof$LoF[match(varID, lof$varID)])]
ct_lab <- function(x) gsub("_", " ", x)

# ---- shared look ----------------------------------------------------
col_out  <- "#257de0"   # decreased, outside ROH   (blue)
col_in   <- "#f47230"   # decreased, inside ROH    (orange)
col_na   <- "#00b894"   # decreased, ROH not assessable (aqua)
col_up   <- "#f47230"   # missense increased
col_dn   <- "#257de0"   # missense decreased
col_ns   <- "#c8c8c8"   # not significant
col_txt2 <- "#666666"
th <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        axis.line  = element_line(colour = col_txt2, linewidth = 0.3),
        axis.ticks = element_line(colour = col_txt2, linewidth = 0.3),
        axis.text  = element_text(colour = "#191919"),
        plot.title = element_text(face = "bold", size = 10),
        plot.subtitle = element_text(colour = col_txt2, size = 8),
        plot.caption  = element_text(colour = col_txt2, size = 7, hjust = 0),
        legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 8))
lab_layer <- function(d, ...) {
  if (has_repel) ggrepel::geom_text_repel(data = d, aes(label = SYMBOL), size = 2.4, colour = "#191919",
                                          min.segment.length = 0, segment.colour = col_txt2, segment.size = 0.25,
                                          max.overlaps = Inf, box.padding = 0.3, seed = 1, ...)
  else geom_text(data = d, aes(label = SYMBOL), size = 2.4, vjust = -0.6, check_overlap = TRUE)
}

# =====================================================================
# Fig 3.3.1-1  pLoF volcano
# =====================================================================
L1[, y := -log10(pmax(adj_p_value, 1e-300))]
L1[, grp := fcase(significant & carrier_beta < 0 & roh_status == "in ROH",      "Decreased, carrier in ROH",
                  significant & carrier_beta < 0 & roh_status == "outside ROH", "Decreased, carrier outside ROH",
                  significant & carrier_beta < 0,                               "Decreased, ROH not assessable",
                  adj_p_value < thr & carrier_beta > 0,                         "Increased (not retained)",
                  default = "Not significant")]
lv <- c("Not significant", "Increased (not retained)", "Decreased, carrier outside ROH",
        "Decreased, ROH not assessable", "Decreased, carrier in ROH")
L1[, grp := factor(grp, levels = lv)]
setorder(L1, grp)
sigL <- L1[significant & carrier_beta < 0]
labL <- sigL[pLI >= pli_cut][order(-y)][, .SD[1], by = SYMBOL][1:min(.N, 20)]
p1 <- ggplot(L1, aes(carrier_beta, y)) +
  geom_hline(yintercept = -log10(thr), linetype = "dashed", linewidth = 0.3, colour = col_txt2) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = col_txt2) +
  geom_point(aes(colour = grp, shape = grp, size = grp), stroke = 0.3) +
  geom_point(data = sigL[pLI >= pli_cut], shape = 21, size = 1.6, stroke = 0.35, colour = "#191919", fill = NA) +
  lab_layer(labL) +
  scale_colour_manual(values = c(col_ns, "#9a9a9a", col_out, col_na, col_in), drop = FALSE) +
  scale_shape_manual(values = c(16, 1, 16, 16, 16), drop = FALSE) +
  scale_size_manual(values = c(0.5, 0.8, 0.8, 0.8, 1.1), drop = FALSE) +
  scale_y_continuous(trans = "sqrt", breaks = c(1, 2.5, 10, 25, 50, 100, 200)) +
  labs(x = "Carrier effect on expression (²)", y = expression(-log[10]~"BH-adjusted P (square-root scale)"),
       title = "Single-variant pLoF associations with expression of the carrier's gene",
       subtitle = sprintf("%s carrier × variant × cell-type tests | %s variants in %s genes significant with decreased expression (BH P < 0.05/18, ² < 0)",
                          comma(nrow(L1)), comma(uniqueN(sigL$varID)), comma(uniqueN(sigL$SYMBOL))),
       caption = sprintf("Dashed line: BH-adjusted P = 0.05/18. Ringed points: genes with gnomAD pLI e %s; the %d most significant are labelled. ROH status is the carrier's own.",
                         pli_cut, nrow(labL))) +
  guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2)), shape = "none", size = "none") + th

# =====================================================================
# Fig 3.3.1-3  downregulated genes and variants per cell type
# =====================================================================
s3 <- sigL[, .(genes = uniqueN(SYMBOL), variants = uniqueN(varID),
               genes_pli = uniqueN(SYMBOL[pLI >= pli_cut])), by = cell_type]
s3 <- merge(data.table(cell_type = unique(L1$cell_type)), s3, all.x = TRUE)
for (k in c("genes", "variants", "genes_pli")) s3[is.na(get(k)), (k) := 0L]
s3[, cell_type := factor(ct_lab(cell_type), levels = ct_lab(cell_type[order(genes)]))]
s3l <- data.table::melt(s3, id.vars = c("cell_type", "variants"), measure.vars = c("genes", "genes_pli"))
s3l[, variable := factor(variable, levels = c("genes", "genes_pli"), labels = c("All genes", sprintf("pLI \u2265 %s genes", pli_cut)))]
p3 <- ggplot(s3l, aes(value, cell_type, fill = variable)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.72, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = value), position = position_dodge(width = 0.8), hjust = -0.25, size = 2.3) +
  geom_text(data = s3, aes(x = max(s3$genes) * 1.22, y = cell_type, label = sprintf("%s variants", comma(variants))),
            inherit.aes = FALSE, hjust = 1, size = 2.3, colour = col_txt2) +
  scale_fill_manual(values = c(col_out, "#6a4ce2")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Genes with significantly decreased expression in pLoF carriers", y = NULL,
       title = "Genes with pLoF-associated decreased expression per immune cell type",
       caption = "Significant = BH P < 0.05/18 and \u03b2 < 0. Right: number of distinct significant pLoF variants per cell type.") +
  th + theme(panel.grid.major.y = element_blank())

# =====================================================================
# Fig 3.3.1-4  heatmap: top 25 pLI-constrained genes x cell type
# =====================================================================
rank_g <- sigL[pLI >= pli_cut, .(n_ct = uniqueN(cell_type), best = max(y)), by = SYMBOL][order(-n_ct, -best)][1:min(.N, 25)]
hm <- L1[SYMBOL %in% rank_g$SYMBOL, .(beta = mean(carrier_beta), sig = any(significant & carrier_beta < 0),
                                      carriers = uniqueN(sampleID)), by = .(SYMBOL, cell_type)]
ncar <- L1[SYMBOL %in% rank_g$SYMBOL, .(carriers = uniqueN(sampleID), variants = uniqueN(varID)), by = SYMBOL]
rank_g <- merge(rank_g, ncar, by = "SYMBOL")[order(-n_ct, -best)]
rank_g[, lab := sprintf("%s  (%d/18 ct; %d var; %d carr.)", SYMBOL, n_ct, variants, carriers)]
hm[, gene := factor(rank_g$lab[match(SYMBOL, rank_g$SYMBOL)], levels = rev(rank_g$lab))]
ct_order <- hm[, .(n = sum(sig)), by = cell_type][order(-n), cell_type]
hm[, ct := factor(ct_lab(cell_type), levels = ct_lab(ct_order))]
lim <- quantile(abs(hm$beta), 0.98, na.rm = TRUE)
p4 <- ggplot(hm, aes(ct, gene, fill = beta)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_point(data = hm[sig == TRUE], shape = 8, size = 0.9, stroke = 0.35, colour = "#191919") +
  scale_fill_gradient2(low = col_out, mid = "#f2f2f2", high = col_in, midpoint = 0,
                       limits = c(-lim, lim), oob = squish, name = "Mean carrier ²") +
  labs(x = NULL, y = NULL, title = sprintf("Top 25 pLI-constrained genes (pLI e %s) by number of cell types with decreased expression", pli_cut),
       caption = "1 significant (BH P < 0.05/18, ² < 0). Blank: gene not tested in that cell type. ct, cell types; var, pLoF variants; carr., carriers.") +
  th + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major = element_blank(),
             legend.position = "right", legend.title = element_text(size = 8), axis.line = element_blank())

# =====================================================================
# Fig 3.3.2-1  missense volcano (homozygous genotypes only)
# =====================================================================
M1[, y := -log10(pmax(adj_p_value, 1e-300))]
M1[, grp := factor(fcase(significant & carrier_beta > 0, "Increased expression",
                         significant & carrier_beta < 0, "Decreased expression", default = "Not significant"),
                   levels = c("Not significant", "Decreased expression", "Increased expression"))]
setorder(M1, grp)
sigM <- M1[significant == TRUE]
dirv <- sigM[, .(up = mean(carrier_beta) > 0), by = varID]
labM <- sigM[pLI >= pli_cut][order(-y)][, .SD[1], by = SYMBOL][1:min(.N, 20)]
p5 <- ggplot(M1, aes(carrier_beta, y)) +
  geom_hline(yintercept = -log10(thr), linetype = "dashed", linewidth = 0.3, colour = col_txt2) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = col_txt2) +
  geom_point(aes(colour = grp), size = 0.8) +
  geom_point(data = sigM[pLI >= pli_cut], shape = 21, size = 1.6, stroke = 0.35, colour = "#191919", fill = NA) +
  lab_layer(labM) +
  scale_colour_manual(values = c(col_ns, col_dn, col_up)) +
  scale_y_continuous(trans = "sqrt", breaks = c(1, 2.5, 10, 25, 50, 100, 200)) +
  labs(x = "Carrier effect on expression (²)", y = expression(-log[10]~"BH-adjusted P (square-root scale)"),
       title = "Single-variant associations of homozygous rare missense genotypes with expression",
       subtitle = sprintf("%s tests | %s variants in %s genes significant: %.1f%% increased, %.1f%% decreased expression",
                          comma(nrow(M1)), comma(uniqueN(sigM$varID)), comma(uniqueN(sigM$SYMBOL)),
                          100 * mean(dirv$up), 100 * mean(!dirv$up)),
       caption = sprintf("Only homozygous missense genotypes were analysed. Dashed line: BH-adjusted P = 0.05/18. Ringed: pLI e %s genes; the %d most significant are labelled.",
                         pli_cut, nrow(labM))) +
  guides(colour = guide_legend(override.aes = list(size = 2))) + th

# counts for the captions
fwrite(s3, file.path(figdir, "Fig_3.3.1-3_counts.csv"))
fwrite(rank_g, file.path(figdir, "Fig_3.3.1-4_genes.csv"))

sv <- function(p, name, h, w = 16) {
  ggsave(file.path(figdir, paste0(name, ".pdf")), p, width = w, height = h, units = "cm")
  ggsave(file.path(figdir, paste0(name, ".png")), p, width = w, height = h, units = "cm", dpi = 300, bg = "white")
  cat("saved", name, "\n")
}
wrap2 <- function(p, n = 110) {
  for (k in c("subtitle", "caption")) if (!is.null(p$labels[[k]]) && is.character(p$labels[[k]]))
    p$labels[[k]] <- paste(strwrap(p$labels[[k]], n), collapse = "\n")
}
p1 <- wrap2(p1); p3 <- wrap2(p3, 100); p4 <- wrap2(p4, 120); p5 <- wrap2(p5)
sv(p1, "Fig_3.3.1-1_pLoF_volcano", h = 14, w = 18)
sv(p3, "Fig_3.3.1-3_pLoF_genes_per_celltype", h = 11, w = 19)
sv(p4, "Fig_3.3.1-4_pLoF_heatmap_top25", h = 15, w = 24)
sv(p5, "Fig_3.3.2-1_missense_volcano", h = 14, w = 18)

# ---- Fig 3.3.1-2: denominators = all called variants -------------------------
L1  <- as.data.table(readRDS(file.path(OUT_DIR, "r2_lof_results_rowperplof_ROHcorrected.rds")))
M1  <- as.data.table(readRDS(file.path(OUT_DIR, "r2_mis_results_rowpervariant_ROHcorrected.rds")))
lof <- as.data.table(readRDS(file.path(OUT_DIR, "lof_roh_cardinal.rds")))
al  <- as.data.table(all_lof_variants)[, .(varID, LoF = toupper(LoF))]; al <- unique(al, by = "varID")
ms  <- as.data.table(missense)
if ("GT" %in% names(ms)) { mh <- unique(ms[GT %in% c("1/1", "1|1"), varID]); how <- "Cardinal homozygous genotypes (GT 1/1)"
} else { mh <- unique(ms[AC_Hom > 0, varID]); how <- "variants with homozygotes in the cohort (AC_Hom > 0)" }
cat("pLoF called:", nrow(al), "| missense called:", uniqueN(ms$varID), "| missense homozygous:", length(mh), "->", how, "\n")

sigL <- unique(L1[significant == TRUE & carrier_beta < 0, varID]); sigM <- unique(M1[significant == TRUE, varID])
L1[, LoF := toupper(lof$LoF[match(varID, lof$varID)])]
vroh <- function(s) fifelse(any(s == "in ROH"), "\u22651 carrier in ROH", fifelse(any(s == "outside ROH"), "All carriers outside ROH", "ROH not assessable"))
tv <- L1[!is.na(LoF) & varID %in% sigL, .(roh = vroh(roh_status)), by = .(varID, LoF)]
tv[, roh := factor(roh, levels = c("All carriers outside ROH", "\u22651 carrier in ROH", "ROH not assessable"))]
tv[, LoF := factor(LoF, levels = c("HC", "LC"), labels = c("High confidence (HC)", "Low confidence (LC)"))]
sA <- tv[, .(significant = .N), by = .(LoF, roh)]
sA[, x := as.integer(LoF) + (as.integer(roh) - 2) * 0.27]

sB <- rbind(data.table(grp = "pLoF, HC",   called = al[LoF == "HC", .N], significant = sum(al[LoF == "HC", varID] %in% sigL)),
            data.table(grp = "pLoF, LC",   called = al[LoF == "LC", .N], significant = sum(al[LoF == "LC", varID] %in% sigL)),
            data.table(grp = "pLoF, all",  called = nrow(al),             significant = sum(al$varID %in% sigL)),
            data.table(grp = "Missense,\nhomozygous", called = length(mh), significant = sum(mh %in% sigM)))
sB[, `:=`(pct = 100 * significant / called, grp = factor(grp, levels = grp), cls = fifelse(grepl("^pLoF", grp), "pLoF", "Missense"))]
print(sB)

col_txt2 <- "#666666"; fills <- c("#257de0", "#f47230", "#00b894")
th <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        panel.grid.major.x = element_blank(), axis.line = element_line(colour = col_txt2, linewidth = 0.3),
        axis.ticks = element_line(colour = col_txt2, linewidth = 0.3), axis.text = element_text(colour = "#191919"),
        plot.title = element_text(face = "bold", size = 10), legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 8))
p2a <- ggplot(sA, aes(x, significant, fill = roh)) +
  geom_col(width = 0.25, colour = "white", linewidth = 0.4) +
  geom_text(aes(label = comma(significant)), vjust = -0.3, size = 2.3) +
  scale_x_continuous(breaks = 1:2, labels = levels(sA$LoF)) +
  scale_fill_manual(values = fills, drop = FALSE) + scale_y_continuous(expand = expansion(mult = c(0, 0.08)), labels = comma) +
  labs(x = NULL, y = "Significant pLoF variants", title = "A  Significant pLoF variants by ROH status") + th
p2b <- ggplot(sB, aes(grp, pct)) +
  geom_col(aes(fill = cls), width = 0.6, colour = "white", linewidth = 0.4, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f%%\n%s / %s", pct, comma(significant), comma(called))), vjust = -0.2, size = 2.2, lineheight = 0.9) +
  scale_fill_manual(values = c(pLoF = "#8c8c8c", Missense = "#6a4ce2")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = NULL, y = "Called variants that are significant (%)", title = "B  Significant among all called variants") + th
cap2 <- paste0("A: variant level; a variant counts as in ROH if at least one carrier's own ROH overlaps it. B: denominators are all variants ",
               "delivered by variant calling in the Cardinal donors (pLoF by LOFTEE class; missense: ", how, ") ",
               ". Significant = BH P < 0.05/18 in \u22651 cell type (pLoF: decreased expression; missense: either direction).")
p2 <- (p2a + p2b + patchwork::plot_layout(widths = c(1.1, 1))) +
  patchwork::plot_annotation(caption = paste(strwrap(cap2, 115), collapse = "\n"),
                             theme = theme(plot.caption = element_text(colour = col_txt2, size = 7, hjust = 0)))

p2b <- ggplot(sB, aes(grp, pct)) +
  geom_col(aes(fill = grp), width = 0.6, colour = "white", linewidth = 0.4, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f%%\n%s / %s", pct, comma(significant), comma(called))), vjust = -0.2, size = 2.2, lineheight = 0.9) +
  scale_fill_manual(values = c("#f2a600", "#ee7fac", "#008a17", "#6a4ce2")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = NULL, y = "Called variants that are significant (%)", title = "B  Significant among all called variants") + th
p2 <- (p2a + p2b + patchwork::plot_layout(widths = c(1.1, 1))) +
  patchwork::plot_annotation(caption = paste(strwrap(cap2, 115), collapse = "\n"),
                             theme = theme(plot.caption = element_text(colour = col_txt2, size = 7, hjust = 0)))
ggsave(file.path(figdir, "Fig_3.3.1-2_pLoF_LOFTEE_by_ROH.pdf"), p2, width = 19, height = 12, units = "cm")
ggsave(file.path(figdir, "Fig_3.3.1-2_pLoF_LOFTEE_by_ROH.png"), p2, width = 19, height = 12, units = "cm", dpi = 300, bg = "white")

# ---- Part B: burden results ------------------------------------------------------
melt <- data.table::melt; dcast <- data.table::dcast
thr    <- 0.05 / 18

B1  <- as.data.table(readRDS(file.path(OUT_DIR, "r2_burden_results_new.rds")))
L1  <- as.data.table(readRDS(file.path(OUT_DIR, "r2_lof_results_rowperplof_ROHcorrected.rds")))
M1  <- as.data.table(readRDS(file.path(OUT_DIR, "r2_mis_results_rowpervariant_ROHcorrected.rds")))
lof <- as.data.table(readRDS(file.path(OUT_DIR, "lof_roh_cardinal.rds")))
mis <- as.data.table(readRDS(file.path(OUT_DIR, "missense_roh_cardinal.rds")))
gp  <- as.data.table(gnomad_min_pli)
smap <- unique(rbind(lof[, .(Gene, SYMBOL)], mis[, .(Gene, SYMBOL)], L1[, .(Gene, SYMBOL)], M1[, .(Gene, SYMBOL)]), by = "Gene")
B1[, SYMBOL := smap$SYMBOL[match(Gene, smap$Gene)]]
B1[is.na(SYMBOL), SYMBOL := Gene]
ct_lab <- function(x) gsub("_", " ", x)

# ---- shared look ----
pal <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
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
lam <- function(p) { p <- p[is.finite(p) & p > 0 & p <= 1]; median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1) }
qq_pts <- function(p, keep_n = 3000) {           # expected/observed, thinned in the bulk
  p <- sort(p[is.finite(p) & p > 0 & p <= 1]); n <- length(p)
  d <- data.table(exp = -log10(ppoints(n)), obs = -log10(p))
  rbind(d[obs >= 2], d[obs < 2][sort(unique(round(seq(1, .N, length.out = min(.N, keep_n)))))])
}

main6 <- c("pLoF_count", "missense_CADD", "missense_AlphaMissense", "missense_PolyPhen", "missense_SIFT", "missense_PrimateAI")
mod_lab <- function(a) {
  x <- a
  x <- sub("_ROH_TRUE$", ", carrier in ROH", x); x <- sub("_ROH_FALSE$", ", carrier outside ROH", x)
  x <- sub("_MAF_binA$", ", MAF < 1e-4", x); x <- sub("_MAF_binB$", ", MAF 1e-4 to 1e-3", x); x <- sub("_MAF_binC$", ", MAF 1e-3 to 1e-2", x)
  x <- sub("^pLoF_count$", "pLoF, all variants", x)
  x <- sub("^pLoF_HC$", "pLoF, high confidence", x); x <- sub("^pLoF_LC$", "pLoF, low confidence", x)
  x <- sub("^pLoF_BayesDel$", "pLoF, BayesDel-weighted", x)
  x <- sub("^pLoF_conseq_", "pLoF, ", x); x <- gsub("_variant", "", x)
  x <- sub("^pLoF_", "pLoF", x); x <- sub("^missense_", "Missense, ", x)
  gsub("_", " ", x)
}
fam_of <- function(a) {
  m <- grepl("^missense", a)
  fifelse(m, fifelse(grepl("ROH", a), "Missense by ROH status", fifelse(grepl("MAF", a), "Missense by MAF bin", "Missense (score-weighted)")),
          fcase(a == "pLoF_count", "pLoF (all)", a %in% c("pLoF_HC", "pLoF_LC"), "pLoF by LOFTEE class",
                grepl("ROH", a), "pLoF by ROH status", grepl("MAF", a), "pLoF by MAF bin",
                grepl("conseq", a), "pLoF by consequence", grepl("BayesDel", a), "pLoF, BayesDel-weighted",
                default = "pLoF, other"))
}
fam_lv <- c("pLoF (all)", "pLoF by LOFTEE class", "pLoF by ROH status", "pLoF by MAF bin", "pLoF by consequence",
            "pLoF, BayesDel-weighted", "pLoF, other", "Missense (score-weighted)", "Missense by ROH status", "Missense by MAF bin")
B1[, model := mod_lab(annotation)]
B1[, family := factor(fam_of(annotation), levels = fam_lv)]
print(unique(B1[, .(family, model)])[order(family)])

# =====================================================================
# Tables 3.3.3-1 / 3.3.3-2 (lambda) and Fig 3.3.3-1 (QQ + lambda)
# =====================================================================
lam_mod <- B1[, .(lambda = round(lam(p), 3), tests = sum(!is.na(p)), significant = sum(significant, na.rm = TRUE)),
              by = .(family, annotation, model)][order(family, -tests)]
lam_ct  <- B1[annotation %in% main6, .(lambda = round(lam(p), 3), tests = sum(!is.na(p))),
              by = .(celltype, class = fifelse(annotation == "pLoF_count", "pLoF", "Missense (5 scores pooled)"))]
fwrite(lam_mod, file.path(figdir, "Table_3.3.3-1_lambda_by_model.csv"))
fwrite(dcast(lam_ct, celltype ~ class, value.var = c("lambda", "tests")), file.path(figdir, "Table_3.3.3-2_lambda_by_celltype.csv"))
print(lam_mod)

qq <- B1[annotation %in% main6, qq_pts(p), 
         by = annotation]

lab6 <- lam_mod[annotation %in% main6, .(
  annotation,
  lab = sprintf("%s (\u03bb = %.2f)", model, lambda)
)]

qq[, mod := factor(
  lab6$lab[match(annotation, lab6$annotation)],
  levels = lab6$lab[match(main6, lab6$annotation)]
)]

mx <- max(qq$exp)

p1a <- ggplot(qq, aes(exp, obs, colour = mod)) +
  geom_abline(slope = 1, intercept = 0, 
              linewidth = 0.3, colour = col_txt2) +
  geom_point(size = 0.6) +
  scale_colour_manual(values = pal[1:6]) +
  coord_cartesian(xlim = c(0, mx * 1.02)) +
  labs(
    x = expression(Expected~-log[10]~P),
    y = expression(Observed~-log[10]~P),
    title = "A  Burden models"
  ) +
  guides(colour = guide_legend(
    ncol = 2, override.aes = list(size = 2)
  )) + th

lam_ct[, ct := factor(
  ct_lab(celltype),
  levels = ct_lab(
    lam_ct[class == "pLoF"][order(lambda), celltype]
  )
)]

p1b <- ggplot(lam_ct, aes(lambda, ct, colour = class)) +
  geom_vline(xintercept = 1, linewidth = 0.3,
             colour = col_txt2) +
  geom_point(size = 2) +
  scale_colour_manual(values = pal[c(1, 7)]) +
  labs(
    x = expression("Genomic inflation factor (lambda)"),
    y = NULL,
    title = "B  \u03bb by cell type"
  ) +
  th +
  theme(panel.grid.major.y = element_line(colour = "#f3f3f3"))

p1 <- (p1a + p1b +
         patchwork::plot_layout(widths = c(1.25, 1))) +
  patchwork::plot_annotation(
    title = "Calibration of gene-level burden tests",
    caption = paste(strwrap(cap1, 120), collapse = "\n"),
    theme = theme(
      plot.title = element_text(face = "bold", size = 10),
      plot.caption = element_text(
        colour = col_txt2, size = 7, hjust = 0
      )
    )
  )

sv(p1, "Fig_3.3.3-1_burden_QQ_lambda",
   h = 12, w = 20)

# =====================================================================
# Fig 3.3.3-3  heatmap: significant genes per burden model x cell type
# =====================================================================
grid <- CJ(annotation = unique(B1$annotation), celltype = unique(B1$celltype))
sg   <- B1[significant == TRUE, .(n = uniqueN(Gene)), by = .(annotation, celltype)]
hm   <- merge(grid, sg, all.x = TRUE)[is.na(n), n := 0L]
hm   <- merge(hm, unique(B1[, .(annotation, model, family)]), by = "annotation")
tot_m <- B1[significant == TRUE, .(tot = uniqueN(Gene)), by = annotation]
hm[, tot := tot_m$tot[match(annotation, tot_m$annotation)]][is.na(tot), tot := 0L]
hm[, ylab := sprintf("%s  [%d genes]", model, tot)]
yl <- unique(hm[, .(ylab, family, tot)])[order(family, -tot), ylab]
hm[, ylab := factor(ylab, levels = rev(yl))]
ct_ord <- hm[annotation == "pLoF_count"][order(-n), celltype]
hm[, ct := factor(ct_lab(celltype), levels = ct_lab(ct_ord))]
p3 <- ggplot(hm, aes(ct, ylab, fill = n)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(data = hm[n > 0], aes(label = n, colour = n > max(hm$n) * 0.55), size = 2.2) +
  scale_colour_manual(values = c("#191919", "white"), guide = "none") +
  scale_fill_gradient(low = "#f4f8fd", high = "#0b4f9c", name = "Significant genes") +
  facet_grid(family ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = NULL, y = NULL, title = "Genes with significant burden-expression association\nper model and immune cell type",
       caption = "FDR < 0.05 within cell type and model. Brackets: distinct significant genes across all cell types. Empty tiles: none significant.") +
  th + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major = element_blank(), axis.line = element_blank(),
             strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", size = 7, hjust = 1),
             legend.position = "right", legend.title = element_text(size = 8))

sv(wrap2(p3 + theme(plot.title.position = "plot", plot.caption.position = "plot"), 130), "Fig_3.3.3-3_burden_heatmap_models_celltypes", h = 21, w = 24)

# =====================================================================
# Fig 3.3.3-4  direction of significant burden associations per model
# =====================================================================
dr <- B1[significant == TRUE, .(Decreased = sum(beta < 0), Increased = sum(beta > 0)), by = .(annotation, model, family)]
dr <- merge(unique(B1[, .(annotation, model, family)]), dr, all.x = TRUE)
for (k in c("Decreased", "Increased")) dr[is.na(get(k)), (k) := 0L]
dl <- melt(dr, id.vars = c("annotation", "model", "family"), variable.name = "dir", value.name = "n")
dl[, val := fifelse(dir == "Decreased", -n, n)]
mord <- dr[order(family, -(Decreased + Increased)), model]
dl[, model := factor(model, levels = rev(mord))]
xm <- max(abs(dl$val)) * 1.18
p4 <- ggplot(dl, aes(val, model, fill = dir)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = col_txt2) +
  geom_text(data = dl[n > 0], aes(label = n, hjust = fifelse(dir == "Decreased", 1.15, -0.15)), size = 2.2) +
  facet_grid(family ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(limits = c(-xm, xm), labels = function(x) comma(abs(x))) +
  scale_fill_manual(values = c(Decreased = pal[1], Increased = pal[2])) +
  labs(x = "Significant gene-cell type pair\n(left: decreased, right: increased expression)", y = NULL,
       title = "Direction of significant burden-expression associations",
       caption = "FDR < 0.05. Each gene-cell type pair is counted once per model.") +
  th + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", size = 7, hjust = 1),
             panel.grid.major.y = element_blank())

sv(wrap2(p4 + theme(plot.title.position = "plot", plot.caption.position = "plot")), "Fig_3.3.3-4_burden_direction_by_model", h = 19, w = 20)

# =====================================================================
# Table 3.3.4-1  convergent genes (pLoF and missense), with direction
# =====================================================================
Ls <- L1[significant == TRUE & carrier_beta < 0]; Ms <- M1[significant == TRUE]
B1[, class := fifelse(grepl("^pLoF", annotation), "pLoF", "missense")]
sv_g <- rbind(Ls[, .(SYMBOL, Gene, ct = cell_type, class = "pLoF", dir = sign(carrier_beta), beta = carrier_beta, padj = adj_p_value, sampleID)],
              Ms[, .(SYMBOL, Gene, ct = cell_type, class = "missense", dir = sign(carrier_beta), beta = carrier_beta, padj = adj_p_value, sampleID)])
bu_g <- B1[significant == TRUE, .(SYMBOL, Gene, ct = celltype, class, dir = sign(beta), beta, FDR, annotation)]
key  <- unique(merge(unique(sv_g[, .(Gene, class, dir)]), unique(bu_g[, .(Gene, class, dir)]), by = c("Gene", "class", "dir")))
tab <- key[, {
  s <- sv_g[Gene == .BY$Gene & class == .BY$class & dir == .BY$dir]
  b <- bu_g[Gene == .BY$Gene & class == .BY$class & dir == .BY$dir]
  .(Gene_symbol = s$SYMBOL[1],
    direction = fifelse(.BY$dir < 0, "decreased", "increased"),
    sv_cell_types = paste(sort(unique(ct_lab(s$ct))), collapse = "; "),
    sv_n_cell_types = uniqueN(s$ct),
    sv_best_beta = round(s$beta[which.min(s$padj)], 3),
    sv_best_padj = signif(min(s$padj), 3),
    sv_carriers = uniqueN(s$sampleID),
    burden_cell_types = paste(sort(unique(ct_lab(b$ct))), collapse = "; "),
    burden_n_cell_types = uniqueN(b$ct),
    burden_models = paste(sort(unique(mod_lab(b$annotation))), collapse = "; "),
    burden_best_beta = round(b$beta[which.min(b$FDR)], 3),
    burden_best_FDR = signif(min(b$FDR), 3),
    shared_cell_types = paste(sort(intersect(unique(ct_lab(s$ct)), unique(ct_lab(b$ct)))), collapse = "; "))
}, by = .(Gene, class, dir)]
tab[, pLI := gp$lof.pLI[match(Gene, gp$gene_id)]]
tab[, both_directions := uniqueN(direction) > 1, by = .(Gene, class)]
setorder(tab, class, direction, -sv_n_cell_types, sv_best_padj)
tab[, dir := NULL]
fwrite(tab, file.path(figdir, "Table_3.3.4-1_convergent_genes.csv"))
print(tab[, .(genes = uniqueN(Gene)), by = .(class, direction)])
cat("Done. Files in", figdir, "\n")
