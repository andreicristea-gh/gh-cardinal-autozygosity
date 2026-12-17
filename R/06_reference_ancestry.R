# =============================================================================
# Genetically inferred ancestry: consortium assignment, projection onto
# reference panels, Pakistani reference groups and FROH
#
# Thesis: Chapter II, 2.2.2 / 2.3.5; Supplementary Figure S.6
#
# Requires 05_variant_tables.R (cfg$lofs_complete).
# Inputs : cfg$exome_population_55k, cfg$exome_pca_1000g_55k, cfg$exome_pca_gnh_55k,
#          cfg$donor_table, cfg$cardinal_master_table, cfg$lofs_complete,
#          cfg$missense_homs_55k, cfg$array_bfile_44k,
#          cfg$reference_panels_dir (1000 Genomes and HGDP+1KG PLINK sets, ref_labels.tsv)
# Outputs: FIG_DIR/Fig_C1_*.png, FIG_DIR/Fig_S6_reference_groups_FROH.png,
#          reference PCA scores under cfg$reference_panels_dir/work
# Only aggregate tables are printed.
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(bigsnpr)
})

pop   <- fread(cfg$exome_population_55k)   # consortium ancestry assignment of the 55k exomes
pc1kg <- fread(cfg$exome_pca_1000g_55k)    # 1000 Genomes + G&H PCs (consortium)
pcgnh <- fread(cfg$exome_pca_gnh_55k)      # within-G&H PCs (consortium)
ind_data_complete <- read.csv(cfg$donor_table)
mastertable <- read.csv(cfg$cardinal_master_table, sep = "\t", header = TRUE)
all_lof_variants <- read.csv(cfg$lofs_complete)
missense <- fread(cfg$missense_homs_55k)

# ---- 1. Genetic assignment vs. self-reported ethnicity (consortium PCs) ----
## ---- 0. labels ----------------------------------------------------------------
pop <- as.data.table(pop)
pop[, exome_id := sub("^GNH-", "", as.character(Sample_ID))]
cat("Check of the self-reported coding in population_55K.tsv (code x assigned):\n")
print(pop[, table(self_code = `Self-reported_population`, assigned = Assigned_population)])
pop[, self_reported := fcase(`Self-reported_population` == "1", "Bangladeshi",
                             `Self-reported_population` == "2", "Pakistani",
                             `Self-reported_population` == "3", "Other",
                             default = "No data")]
pop[, assigned := fcase(Assigned_population == "Bangladeshi", "Bangladeshi cluster",
                        Assigned_population == "Pakistani", "Pakistani cluster",
                        default = "Non-South Asian (excluded)")]
pop[, concordant := (self_reported == "Bangladeshi" & assigned == "Bangladeshi cluster") |
      (self_reported == "Pakistani"   & assigned == "Pakistani cluster")]
pop[, discordant := (self_reported == "Bangladeshi" & assigned == "Pakistani cluster") |
      (self_reported == "Pakistani"   & assigned == "Bangladeshi cluster")]

## ---- 1. the three analysis sets -----------------------------------------------
ind <- as.data.table(ind_data_complete)
ind[, exome_id := as.character(FID)]
geno_set <- merge(ind[, .(exome_id, IID = as.character(IID), ethnicity_used = ethnicity, FROH, KBAVG, NSEG)],
                  pop, by = "exome_id", all.x = TRUE)
mt <- as.data.table(mastertable)
card_ids <- unique(as.character(mt$sampleID))
card_set <- merge(data.table(exome_id = card_ids), pop, by = "exome_id", all.x = TRUE)
card_set <- merge(card_set, ind[, .(exome_id, ethnicity_used = ethnicity, FROH)], by = "exome_id", all.x = TRUE)
cat("\nSet sizes: exomes", nrow(pop), "| genotyped (Chapter II)", nrow(geno_set),
    "with an exome-based assignment", geno_set[!is.na(assigned), .N],
    "| Cardinal donors in mastertable", nrow(card_set), "with assignment", card_set[!is.na(assigned), .N], "\n")

conc_table <- function(d, label) {
  d <- d[!is.na(assigned)]
  tab <- d[, .N, by = .(assigned, self_reported)]
  tab <- dcast(tab, assigned ~ self_reported, value.var = "N", fill = 0)
  bp <- d[self_reported %in% c("Bangladeshi", "Pakistani")]
  cat("\n==", label, "==\n"); print(tab)
  cat(sprintf("Concordance among self-reported Bangladeshi or Pakistani: %d of %d (%.2f%%); discordant %d; self-reported Other %d; no self-report %d; non-South Asian %d\n",
              sum(bp$concordant), nrow(bp), 100 * mean(bp$concordant), sum(bp$discordant),
              d[self_reported == "Other", .N], d[self_reported == "No data", .N],
              d[assigned == "Non-South Asian (excluded)", .N]))
  cat(sprintf("  self-reported Bangladeshi in Bangladeshi cluster: %.2f%%; self-reported Pakistani in Pakistani cluster: %.2f%%\n",
              100 * bp[self_reported == "Bangladeshi", mean(concordant)], 100 * bp[self_reported == "Pakistani", mean(concordant)]))
  invisible(tab)
}
conc_table(pop, "All exomes (population_55K)")
conc_table(geno_set, "Genotyped donors used in Chapter II (with an exome-based assignment)")
conc_table(card_set, "Cardinal analysis donors")

## the ethnicity variable actually used in the models vs the genetic assignment
cat("\nEthnicity variable used in the models (ind_data_complete) vs genetic assignment:\n")
cat("-- genotyped donors\n"); print(geno_set[!is.na(assigned), table(used = ethnicity_used, assigned)])
cat("-- Cardinal donors\n");  print(card_set[!is.na(assigned), table(used = ethnicity_used, assigned, useNA = "ifany")])

## ---- 2. within-group structure, autozygosity and rare-variant burden by assigned group ----
cat("\nAutozygosity by assigned group (genotyped donors):\n")
print(geno_set[!is.na(assigned) & assigned != "Non-South Asian (excluded)",
               .(donors = .N, median_FROH = round(median(FROH), 4),
                 IQR_FROH = paste(round(quantile(FROH, c(.25, .75)), 4), collapse = "-"),
                 pct_FROH_gt_0.0625 = round(100 * mean(FROH > 0.0625), 1),
                 median_mean_ROH_Mb = round(median(KBAVG / 1000), 2), median_nSEG = median(NSEG)), by = assigned])

pcg <- as.data.table(pcgnh); setnames(pcg, sub("^GNH_MAFgt0.01_", "", names(pcg)))
pcg[, exome_id := sub("^GNH-", "", as.character(IID))]
pcg <- merge(pcg, pop[, .(exome_id, assigned, self_reported, discordant)], by = "exome_id")
pcs <- paste0("PC", 1:5)
cat("\nWithin-group spread on the within-Genes & Health PCs (SD of PC1-PC5; mean distance to group centroid):\n")
print(pcg[assigned != "Non-South Asian (excluded)", {
  m <- as.matrix(.SD); ctr <- colMeans(m)
  c(list(donors = .N), as.list(round(apply(m, 2, sd), 4)),
    list(mean_dist_centroid = round(mean(sqrt(rowSums(sweep(m, 2, ctr)^2))), 4)))
}, by = assigned, .SDcols = pcs])

cat("\nRare-variant burden per Cardinal donor by assigned group:\n")
burd <- rbind(unique(as.data.table(all_lof_variants)[, .(exome_id = as.character(sampleID), varID)])[, .(n = .N), by = exome_id][, class := "pLoF"],
              unique(as.data.table(missense)[, .(exome_id = as.character(sampleID), varID)])[, .(n = .N), by = exome_id][, class := "homozygous missense"])
burd <- merge(burd, pop[, .(exome_id, assigned)], by = "exome_id")
print(burd[assigned != "Non-South Asian (excluded)", .(donors = .N, median = median(n), mean = round(mean(n), 2)), by = .(class, assigned)][order(class, assigned)])

## ---- 3. figures ------------------------------------------------------------------
col_grp <- c("Bangladeshi cluster" = "#1baf7a", "Pakistani cluster" = "#6250d6", "Non-South Asian (excluded)" = "#eda100")
theme_c1 <- theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e1e0d9", linewidth = .3),
        axis.line = element_line(colour = "#c3c2b7", linewidth = .4), axis.text = element_text(colour = "#52514e"),
        plot.title = element_text(face = "bold", size = 15), plot.title.position = "plot",
        plot.caption = element_text(colour = "#52514e", size = 9.5, hjust = 0), plot.caption.position = "plot",
        legend.position = "bottom", legend.title = element_blank())
pg <- pcg[assigned != "Non-South Asian (excluded)"]
pdisc <- pg[discordant == TRUE]
f_a <- ggplot(pg, aes(PC1, PC2, colour = assigned)) + geom_point(size = .3, alpha = .25) +
  geom_point(data = pdisc, colour = "#0b0b0b", shape = 4, size = 1.2, stroke = .5) +
  scale_colour_manual(values = col_grp) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(title = "A", x = "PC1", y = "PC2") + theme_c1
f_b <- ggplot(pg, aes(PC3, PC4, colour = assigned)) + geom_point(size = .3, alpha = .25) +
  geom_point(data = pdisc, colour = "#0b0b0b", shape = 4, size = 1.2, stroke = .5) +
  scale_colour_manual(values = col_grp) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(title = "B", x = "PC3", y = "PC4") + theme_c1
fig <- (f_a + f_b) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
fig <- fig + plot_annotation(caption = paste(
  "Principal components computed within Genes & Health exomes (MAF > 0.01). Colour: genetically assigned cluster (Genes & Health consortium, October 2024 release).",
  "Black crosses: donors whose self-reported ethnicity (Bangladeshi or Pakistani) differs from their assigned cluster.", sep = "\n"),
  theme = theme_c1)
ggsave(file.path(FIG_DIR, "Fig_C1_withinGNH_PCA.png"), fig, width = 11, height = 6, dpi = 300, bg = "white")

p1 <- as.data.table(pc1kg); setnames(p1, sub("^1000G\\+GNH_MAFgt0.01_", "", names(p1)))
p1[, exome_id := sub("^GNH-", "", as.character(IID))]
p1 <- merge(p1, pop[, .(exome_id, assigned)], by = "exome_id")
f_c <- ggplot(p1[order(assigned != "Non-South Asian (excluded)", decreasing = TRUE)], aes(PC3, PC1, colour = assigned)) +
  geom_point(size = .4, alpha = .35) + scale_colour_manual(values = col_grp) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(title = "Genes & Health projected onto 1000 Genomes PCs", x = "PC3", y = "PC1",
       caption = "PCs computed in 1000 Genomes and Genes & Health samples projected onto them (Genes & Health consortium QC). Non-South Asian samples (n = 135) were excluded.") + theme_c1
ggsave(file.path(FIG_DIR, "Fig_C1_1000G_projection.png"), f_c, width = 8, height = 6.5, dpi = 300, bg = "white")

# ---- 2. Projection onto reference panels (1000 Genomes, HGDP) --------------
#   A. 1000 Genomes, global PCA
#   B. 1000 Genomes, South Asian PCA (BEB, GIH, ITU, PJL, STU)
#   C. HGDP + 1000 Genomes, South/Central Asian PCA (HGDP Pakistani groups)
#   D. as B with the HGDP+1KG SNP set (check of the SNP selection)
# Reference PCA and OADP projection with bigsnpr::bed_projectPCA; subsetting with plink2.
## ---- 0. CONFIG ----------------------------------------------------------------
ref_dir   <- cfg$reference_panels_dir     # folder holding C1_reference_1KG_upload.tar.gz and C1_reference_upload.tar.gz
gnh_bfile <- cfg$array_bfile_44k   # PLINK prefix (no .bed)
plink2    <- cfg$plink2
ncores    <- 6
k_pcs     <- 10
## -----------------------------------------------------------------------------------
ref_dir <- path.expand(ref_dir); gnh_bfile <- path.expand(gnh_bfile)
wd <- file.path(ref_dir, "work"); dir.create(wd, showWarnings = FALSE)
run <- function(args) { st <- system2(plink2, args, stdout = FALSE); if (st != 0) stop("plink2 failed: ", paste(args, collapse = " ")) }
t0 <- Sys.time(); stamp <- function(x) cat(sprintf("\n[%s, %.0f min] %s\n", format(Sys.time(), "%H:%M"), as.numeric(difftime(Sys.time(), t0, units = "mins")), x))

## ---- 1. unpack both references -------------------------------------------------------
kg_raw <- file.path(ref_dir, "GNH_ref_1KG_GSA"); zn_raw <- file.path(ref_dir, "HGDP+1KG_SNPData")
if (!file.exists(paste0(kg_raw, ".bed"))) untar(file.path(ref_dir, "C1_reference_1KG_upload.tar.gz"), exdir = ref_dir)
if (!file.exists(paste0(zn_raw, ".bed"))) untar(file.path(ref_dir, "C1_reference_upload.tar.gz"), exdir = ref_dir)
lab <- fread(file.path(ref_dir, "ref_labels.tsv"))
lab[, region := fcase(superpop %in% c("SAS", "CSA"), "South / Central Asia", superpop == "AFR", "Africa",
                      superpop == "AMR", "Americas", superpop == "EAS", "East Asia", superpop == "EUR", "Europe",
                      superpop == "MID", "Middle East", default = "Other")]
sas_1kg <- lab[superpop == "SAS", sample]; sas_all <- lab[region == "South / Central Asia", sample]

## ---- 2. SNPs shared with the array (autosomal, same position, compatible alleles, no A/T or C/G) ----
rd_bim <- function(f) fread(f, header = FALSE, col.names = c("chr", "id", "cm", "pos", "a1", "a2"),
                            colClasses = list(character = c(1, 2, 5, 6)))
acgt <- c("A", "C", "G", "T"); amb <- c("AT", "TA", "CG", "GC"); flp <- c(A = "T", T = "A", C = "G", G = "C")
clean <- function(b) {
  b[, chr := sub("^chr", "", chr)]
  b <- b[chr %in% as.character(1:22) & a1 %in% acgt & a2 %in% acgt & !paste0(a1, a2) %in% amb]
  key <- paste(b$chr, b$pos); b[!(duplicated(key) | duplicated(key, fromLast = TRUE))]
}
bim_gnh <- clean(rd_bim(paste0(gnh_bfile, ".bim")))
shared <- function(ref_prefix, tag) {
  b <- clean(rd_bim(paste0(ref_prefix, ".bim")))
  m <- merge(bim_gnh, b, by = c("chr", "pos"), suffixes = c(".g", ".r"))
  m[, ok := (a1.g == a1.r & a2.g == a2.r) | (a1.g == a2.r & a2.g == a1.r) |
      (flp[a1.g] == a1.r & flp[a2.g] == a2.r) | (flp[a1.g] == a2.r & flp[a2.g] == a1.r)]
  cat(sprintf("%-8s reference SNPs (clean) %d | shared position with array %d | compatible alleles %d\n",
              tag, nrow(b), nrow(m), m[ok == TRUE, .N]))
  m[ok == TRUE]
}
stamp("Matching SNPs with the array")
cat("Array SNPs (autosomal, usable):", nrow(bim_gnh), "\n")
m_kg <- shared(kg_raw, "1KG"); m_zn <- shared(zn_raw, "Zenodo")

## ---- 3. subsets (numeric chromosome codes; MAF >= 5% in the reference) ---------------
stamp("Writing subsets with plink2")
sub_ref <- function(prefix, ids, out, keep_ids = NULL) {
  fwrite(data.table(ids), paste0(out, "_ids.txt"), col.names = FALSE)
  args <- c("--bfile", shQuote(prefix), "--extract", paste0(out, "_ids.txt"), "--maf", "0.05", "--output-chr", "26")
  if (!is.null(keep_ids)) {
    fam <- fread(paste0(prefix, ".fam"), header = FALSE, colClasses = "character")
    fwrite(fam[V2 %in% keep_ids, .(V1, V2)], paste0(out, "_keep.txt"), sep = "\t", col.names = FALSE)
    args <- c(args, "--keep", paste0(out, "_keep.txt"))
  }
  run(c(args, "--make-bed", "--out", out)); out
}
kg_all <- sub_ref(kg_raw, m_kg$id.r, file.path(wd, "kg_all"))
kg_sas <- sub_ref(kg_raw, m_kg$id.r, file.path(wd, "kg_sas"), sas_1kg)
zn_1kgsas <- sub_ref(zn_raw, m_zn$id.r, file.path(wd, "zn_1kgsas"), sas_1kg)
zn_sas <- sub_ref(zn_raw, m_zn$id.r, file.path(wd, "zn_sas"), sas_all)
gnh_gsa <- file.path(wd, "gnh_gsa")
if (!file.exists(paste0(gnh_gsa, ".bed"))) {
  fwrite(data.table(unique(c(m_kg$id.g, m_zn$id.g))), file.path(wd, "gnh_ids.txt"), col.names = FALSE)
  run(c("--bfile", shQuote(gnh_bfile), "--extract", file.path(wd, "gnh_ids.txt"), "--output-chr", "26", "--make-bed", "--out", gnh_gsa))
}
obj_gnh <- bed(paste0(gnh_gsa, ".bed"))

## ---- 4. reference PCA + projection -----------------------------------------------------
pcn <- paste0("PC", 1:k_pcs)
ind <- as.data.table(ind_data_complete)[, .(IID = as.character(IID), FROH)]
project <- function(ref_prefix, tag) {
  stamp(paste("Reference PCA + projection:", tag))
  obj <- bed(paste0(ref_prefix, ".bed"))
  pr <- bed_projectPCA(obj, obj_gnh, k = k_pcs, match.min.prop = 0.05, ncores = ncores)
  r <- setnames(data.table(sample = obj$fam$sample.ID, predict(pr$obj.svd.ref)), c("sample", pcn))
  r <- merge(r, lab, by = "sample")
  g <- setnames(data.table(exome_id = as.character(obj_gnh$fam$family.ID), IID = as.character(obj_gnh$fam$sample.ID),
                           pr$OADP_proj), c("exome_id", "IID", pcn))
  g <- merge(g, pop[, .(exome_id, assigned, self_reported, discordant)], by = "exome_id", all.x = TRUE)
  g <- merge(g, ind, by = "IID", all.x = TRUE)
  g[is.na(assigned), assigned := "No exome assignment"]
  d <- pr$obj.svd.ref$d
  cat(sprintf("%s: %d reference samples, %d SNPs after clumping/outlier removal; PC1-4 share of the %d computed: %s\n",
              tag, nrow(r), length(attr(pr$obj.svd.ref, "subset")), k_pcs, paste(round(100 * d[1:4]^2 / sum(d^2), 1), collapse = ", ")))
  list(ref = r, gnh = g, d = d, nsnp = length(attr(pr$obj.svd.ref, "subset")))
}
A <- project(kg_all, "A. 1KG global")
B <- project(kg_sas, "B. 1KG South Asian")
D <- project(zn_1kgsas, "D. 1KG South Asian, Zenodo SNPs")
C <- project(zn_sas, "C. HGDP+1KG South/Central Asian (Zenodo)")
saveRDS(list(A = A, B = B, C = C, D = D), file.path(wd, "C1_reference_PCA_v2_scores.rds"))

## ---- 5. summaries ---------------------------------------------------------------------------
nearest <- function(d, ref, grp, pcs = paste0("PC", 1:4)) {
  ctr <- ref[, lapply(.SD, mean), by = grp, .SDcols = pcs]
  M <- as.matrix(d[, ..pcs]); Cm <- as.matrix(ctr[, ..pcs])
  D2 <- sapply(seq_len(nrow(Cm)), function(j) rowSums(sweep(M, 2, Cm[j, ])^2))
  ctr[[grp]][max.col(-D2, ties.method = "first")]
}
gs <- function(L) L$gnh[assigned %in% c("Bangladeshi cluster", "Pakistani cluster")]
A$gnh$nearest <- nearest(A$gnh, A$ref, "region")
B$gnh$nearest <- nearest(B$gnh, B$ref, "population")
C$gnh$nearest <- nearest(C$gnh, C$ref, "population")
D$gnh$nearest <- nearest(D$gnh, D$ref, "population")

stamp("Results")
cat("\nA. Global (1KG): nearest reference region (centroid, PC1-4) by assigned cluster:\n")
print(dcast(A$gnh[, .N, by = .(assigned, nearest)], assigned ~ nearest, value.var = "N", fill = 0))
cat("\nB. South Asian (1KG): nearest 1KG South Asian population by assigned cluster:\n")
print(dcast(B$gnh[, .N, by = .(assigned, nearest)], nearest ~ assigned, value.var = "N", fill = 0))
cat("\nB. Median position on PC1-PC4: 1KG South Asian populations and Genes & Health clusters:\n")
print(rbind(B$ref[, lapply(.SD, function(x) round(median(x), 4)), by = .(group = population), .SDcols = paste0("PC", 1:4)],
            gs(B)[, lapply(.SD, function(x) round(median(x), 4)), by = .(group = assigned), .SDcols = paste0("PC", 1:4)]))

## D vs B: same 1KG samples, clean vs Zenodo SNP set
procrustes_r <- function(X, Y) {
  X <- scale(X, scale = FALSE); Y <- scale(Y, scale = FALSE)
  X <- X / sqrt(sum(X^2)); Y <- Y / sqrt(sum(Y^2)); sum(svd(crossprod(X, Y))$d)
}
pc4 <- paste0("PC", 1:4)
bd_g <- merge(gs(B)[, c("IID", pc4, "nearest"), with = FALSE], gs(D)[, c("IID", pc4, "nearest"), with = FALSE], by = "IID", suffixes = c(".B", ".D"))
bd_r <- merge(B$ref[, c("sample", pc4), with = FALSE], D$ref[, c("sample", pc4), with = FALSE], by = "sample", suffixes = c(".B", ".D"))
cat("\nD vs B (check of the Zenodo SNP selection; same 1KG South Asian reference samples):\n")
cat(sprintf("  Procrustes correlation, PC1-4: reference samples %.3f | Genes & Health donors %.3f (n = %d)\n",
            procrustes_r(as.matrix(bd_r[, paste0(pc4, ".B"), with = FALSE]), as.matrix(bd_r[, paste0(pc4, ".D"), with = FALSE])),
            procrustes_r(as.matrix(bd_g[, paste0(pc4, ".B"), with = FALSE]), as.matrix(bd_g[, paste0(pc4, ".D"), with = FALSE])), nrow(bd_g)))
cat(sprintf("  Same nearest 1KG South Asian population in B and D: %.1f%% of Genes & Health donors\n", 100 * bd_g[, mean(nearest.B == nearest.D)]))
cat("  Absolute correlation of each PC (B vs D), Genes & Health donors:",
    paste(sapply(pc4, function(p) round(abs(cor(bd_g[[paste0(p, ".B")]], bd_g[[paste0(p, ".D")]])), 3)), collapse = ", "), "\n")

cat("\nC. South/Central Asian incl. HGDP (Zenodo): nearest reference population by assigned cluster:\n")
print(dcast(C$gnh[, .N, by = .(assigned, nearest)], nearest ~ assigned, value.var = "N", fill = 0))
cat("\nC. Pakistani cluster: autozygosity by nearest reference population:\n")
print(C$gnh[assigned == "Pakistani cluster" & !is.na(FROH),
            .(donors = .N, median_FROH = round(median(FROH), 4), pct_FROH_gt_0.0625 = round(100 * mean(FROH > 0.0625), 1)),
            by = nearest][order(-donors)])
cat("\nC. Discordant donors: nearest reference population:\n")
print(C$gnh[discordant == TRUE, .N, by = .(self_reported, assigned, nearest)][order(self_reported, -N)])

w <- merge(as.data.table(pcg)[, .(exome_id, wPC1 = PC1, wPC2 = PC2, wPC3 = PC3, wPC4 = PC4)],
           C$gnh[, c("exome_id", "assigned", pc4, "nearest"), with = FALSE], by = "exome_id")
wB <- merge(as.data.table(pcg)[, .(exome_id, wPC1 = PC1, wPC2 = PC2, wPC3 = PC3, wPC4 = PC4)],
            B$gnh[, c("exome_id", "assigned", pc4), with = FALSE], by = "exome_id")
for (cl in c("Pakistani cluster", "Bangladeshi cluster")) {
  cat("\n", cl, ": Spearman correlation of within-Genes & Health PCs (rows) with reference PCs (columns)\n", sep = "")
  cat("  vs B (1KG South Asian):\n")
  print(round(cor(wB[assigned == cl, .(wPC1, wPC2, wPC3, wPC4)], wB[assigned == cl, ..pc4], method = "spearman"), 2))
  cat("  vs C (HGDP + 1KG South/Central Asian):\n")
  print(round(cor(w[assigned == cl, .(wPC1, wPC2, wPC3, wPC4)], w[assigned == cl, ..pc4], method = "spearman"), 2))
}

## ---- 6. figures --------------------------------------------------------------------------------
col_grp <- c("Bangladeshi cluster" = "#1baf7a", "Pakistani cluster" = "#6250d6", "Non-South Asian (excluded)" = "#eda100")
col_reg <- c("Africa" = "#c98500", "Americas" = "#d55e00", "East Asia" = "#0072b2", "Europe" = "#56b4e9",
             "Middle East" = "#cc79a7", "South / Central Asia" = "#0b0b0b")
th <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e1e0d9", linewidth = .3),
        axis.line = element_line(colour = "#c3c2b7", linewidth = .4), axis.text = element_text(colour = "#52514e"),
        plot.title = element_text(face = "bold", size = 14), plot.title.position = "plot",
        plot.caption = element_text(colour = "#52514e", size = 9, hjust = 0), plot.caption.position = "plot",
        legend.position = "bottom", legend.title = element_blank())
gg_lab <- if (requireNamespace("ggrepel", quietly = TRUE)) function(...) ggrepel::geom_label_repel(..., min.segment.length = 0, max.overlaps = Inf, seed = 1) else function(...) geom_label(...)
pcl <- function(L, i) sprintf("PC%d (%.1f%%)", i, 100 * L$d[i]^2 / sum(L$d^2))
two <- function(f, L) (f("PC1", "PC2", "A", L) + f("PC3", "PC4", "B", L)) + plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.box = "vertical")

## A. global
fa <- function(x, y, ttl, L) ggplot() +
  geom_point(data = L$gnh[assigned %in% names(col_grp)], aes(.data[[x]], .data[[y]], colour = assigned), size = .3, alpha = .15) +
  geom_point(data = L$ref, aes(.data[[x]], .data[[y]], fill = region), shape = 21, colour = "white", stroke = .15, size = 1.5) +
  scale_colour_manual(values = col_grp) + scale_fill_manual(values = col_reg) +
  guides(colour = guide_legend(order = 1, override.aes = list(size = 3, alpha = 1)), fill = guide_legend(order = 2, override.aes = list(size = 3))) +
  labs(title = ttl, x = pcl(L, as.integer(sub("PC", "", x))), y = pcl(L, as.integer(sub("PC", "", y)))) + th
fig <- two(fa, A) + plot_annotation(caption = paste0(
  "Principal components computed in unrelated 1000 Genomes samples (n = ", nrow(A$ref), "; ", A$nsnp, " SNPs shared with the Genes & Health array, MAF >= 5%); ",
  "Genes & Health donors projected (OADP, bigsnpr). Percentages: share of variance among the first ", k_pcs, " PCs."), theme = th)
ggsave(file.path(FIG_DIR, "Fig_C1_A_global_1KG.png"), fig, width = 12, height = 6.8, dpi = 300, bg = "white")

## B and C. South (/Central) Asian
fs <- function(x, y, ttl, L) {
  cent <- L$ref[, .(PCx = median(get(x)), PCy = median(get(y))), by = .(population, project)]
  ggplot() +
    geom_point(data = L$gnh[assigned %in% names(col_grp)[1:2]], aes(.data[[x]], .data[[y]], colour = assigned), size = .3, alpha = .12) +
    geom_point(data = L$ref, aes(.data[[x]], .data[[y]], shape = project), colour = "#0b0b0b", size = 1, alpha = .8) +
    gg_lab(data = cent, aes(PCx, PCy, label = population), size = 3, label.padding = unit(.12, "lines"), fill = "white", colour = "#0b0b0b") +
    scale_colour_manual(values = col_grp) + scale_shape_manual(values = c("1KG" = 16, "HGDP" = 17, "1000 Genomes" = 16)) +
    guides(colour = guide_legend(order = 1, override.aes = list(size = 3, alpha = 1)), shape = guide_legend(order = 2)) +
    labs(title = ttl, x = pcl(L, as.integer(sub("PC", "", x))), y = pcl(L, as.integer(sub("PC", "", y)))) + th
}
fig <- two(fs, B) + plot_annotation(caption = paste0(
  "Principal components computed in unrelated 1000 Genomes South Asian samples (BEB, GIH, ITU, PJL, STU; n = ", nrow(B$ref), "; ", B$nsnp,
  " SNPs); Genes & Health donors projected (OADP). Labels: population medians."), theme = th)

ggsave(file.path(FIG_DIR, "Fig_C1_B_SAS_1KG.png"), fig, width = 12, height = 6.8, dpi = 300, bg = "white")

fig <- two(fs, C) + plot_annotation(caption = paste0(
  "Principal components computed in HGDP and 1000 Genomes South and Central Asian samples (gnomAD v3.1.2 callset, Zenodo PLINK release; n = ", nrow(C$ref), "; ",
  C$nsnp, " SNPs); Genes & Health donors projected (OADP). Labels: population medians."), theme = th)

ggsave(file.path(FIG_DIR, "Fig_C1_C_SAS_HGDP.png"), fig, width = 12, height = 6.8, dpi = 300, bg = "white")

## within-Genes & Health PCA coloured by nearest reference population in C
top <- w[, .N, by = nearest][N >= 0.01 * nrow(w), nearest]
w[, near_lab := ifelse(nearest %in% top, nearest, "Other")]
lv <- c(setdiff(names(sort(table(w$near_lab), decreasing = TRUE)), "Other"), "Other")
w[, near_lab := factor(near_lab, levels = lv)]
pal <- c("#1baf7a", "#6250d6", "#d55e00", "#0072b2", "#cc79a7", "#c98500", "#56b4e9", "#0b0b0b", "#8a8a8a", "#e1e0d9")
fw <- function(x, y, ttl) ggplot(w[order(near_lab != "Other", -as.integer(near_lab))], aes(.data[[x]], .data[[y]], colour = near_lab)) +
  geom_point(size = .3, alpha = .3) + scale_colour_manual(values = setNames(pal[seq_along(lv)], lv)) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1), nrow = 2)) +
  labs(title = ttl, x = sub("w", "", x), y = sub("w", "", y)) + th

fig <- (fw("wPC1", "wPC2", "A") + fw("wPC3", "wPC4", "B")) + plot_layout(guides = "collect") & theme(legend.position = "bottom")

fig <- fig + plot_annotation(caption = paste(
  "Within-Genes & Health principal components (as in Figure S.2). Colour: nearest HGDP / 1000 Genomes South or Central Asian reference population",
  "(centroid on the first four reference PCs of panel C); populations with < 1% of donors grouped as Other."), theme = th)

ggsave(file.path(FIG_DIR, "Fig_C1_withinGNH_by_nearest_reference.png"), fig, width = 12, height = 6.8, dpi = 300, bg = "white")

stamp(paste("Done. Figures in", normalizePath(FIG_DIR), "| delete", file.path(wd, "gnh_gsa.*"), "afterwards to free disk space."))

# ---- 3. Pakistani reference groups (Pathan, Sindhi, PJL) and FROH ---------
# Reference QC: relatives removed (KING), PCA outliers removed iteratively.
# Balanced PCA (PJL down-sampled for computing the axes). Donors assigned to a
# reference group by centroid +/- k SD boxes on PC1-PC2: "box" = inside exactly
# one box; "nearest" = inside at least one box, nearest centroid. Bangladeshi
# donors are compared with BEB on the 1000 Genomes South Asian PCA (section 2B).
## ---- 0. CONFIG ----------------------------------------------------------------------------
ref_dir   <- cfg$reference_panels_dir
gnh_bfile <- cfg$array_bfile_44k   # only needed if work/gnh_gsa.* is missing
plink2    <- cfg$plink2
ncores    <- 6
k_pcs     <- 4                       # PCs computed (PC1-PC2 used for the groups, all k_pcs for outlier detection)
ks        <- c(1.5, 2, 2.5, 3, 4)
k_main    <- NA                      # NA = suggested k; or set, e.g. 2.5
rule_main <- "nearest"               # rule for the main figure: "nearest" or "box"
king_cut  <- 0.0884                  # KING kinship cut-off (0.0884 = second-degree relatives)
z_out     <- 6                       # outlier threshold (robust SDs from the population median)
balance   <- TRUE                    # equalise population sizes when computing the PCs
pak_refs  <- c("Pathan", "Sindhi", "PJL")
set.seed(1)
## --------------------------------------------------------------------------------------------
ref_dir <- path.expand(ref_dir); gnh_bfile <- path.expand(gnh_bfile)
wd <- file.path(ref_dir, "work"); dir.create(wd, showWarnings = FALSE)
run <- function(args) { st <- system2(plink2, args, stdout = FALSE); if (st != 0) stop("plink2 failed: ", paste(args, collapse = " ")) }
t0 <- Sys.time(); stamp <- function(x) cat(sprintf("\n[%s, %.0f min] %s\n", format(Sys.time(), "%H:%M"), as.numeric(difftime(Sys.time(), t0, units = "mins")), x))
pct <- function(x) round(100 * x, 1)

## ---- 1. reference labels and shared SNPs ---------------------------------------------------
zn_raw <- file.path(ref_dir, "HGDP+1KG_SNPData")
lab <- fread(file.path(ref_dir, "ref_labels.tsv"))
fix_pop <- function(x) { u <- unique(lab$population); m <- u[tolower(u) == tolower(x)]
if (!length(m)) stop("Population '", x, "' not in ref_labels.tsv"); m[1] }
pak_refs <- unname(sapply(pak_refs, fix_pop))
gnh_gsa <- file.path(wd, "gnh_gsa")
rd_bim <- function(f) fread(f, header = FALSE, col.names = c("chr", "id", "cm", "pos", "a1", "a2"), colClasses = list(character = c(1, 2, 5, 6)))
acgt <- c("A", "C", "G", "T"); amb <- c("AT", "TA", "CG", "GC"); flp <- c(A = "T", T = "A", C = "G", G = "C")
clean <- function(b) {
  b[, chr := sub("^chr", "", chr)]
  b <- b[chr %in% as.character(1:22) & a1 %in% acgt & a2 %in% acgt & !paste0(a1, a2) %in% amb]
  key <- paste(b$chr, b$pos); b[!(duplicated(key) | duplicated(key, fromLast = TRUE))]
}
bim_gnh <- clean(rd_bim(if (file.exists(paste0(gnh_gsa, ".bim"))) paste0(gnh_gsa, ".bim") else paste0(gnh_bfile, ".bim")))
m_zn <- merge(bim_gnh, clean(rd_bim(paste0(zn_raw, ".bim"))), by = c("chr", "pos"), suffixes = c(".g", ".r"))
m_zn <- m_zn[(a1.g == a1.r & a2.g == a2.r) | (a1.g == a2.r & a2.g == a1.r) |
               (flp[a1.g] == a1.r & flp[a2.g] == a2.r) | (flp[a1.g] == a2.r & flp[a2.g] == a1.r)]

## ---- 2. subset + relatives ------------------------------------------------------------------
stamp("Subsetting and KING relatedness (plink2)")
zn_pak <- file.path(wd, "zn_pak")
fwrite(data.table(m_zn$id.r), paste0(zn_pak, "_ids.txt"), col.names = FALSE)
fam_r <- fread(paste0(zn_raw, ".fam"), header = FALSE, colClasses = "character")
fwrite(fam_r[V2 %in% lab[population %in% pak_refs, sample], .(V1, V2)], paste0(zn_pak, "_keep.txt"), sep = "\t", col.names = FALSE)
run(c("--bfile", shQuote(zn_raw), "--extract", paste0(zn_pak, "_ids.txt"), "--keep", paste0(zn_pak, "_keep.txt"),
      "--maf", "0.05", "--output-chr", "26", "--make-bed", "--out", zn_pak))
run(c("--bfile", zn_pak, "--king-cutoff", king_cut, "--out", paste0(zn_pak, "_king")))
unrel <- fread(paste0(zn_pak, "_king.king.cutoff.in.id"), header = TRUE, colClasses = "character")
unrel <- unrel[[ncol(unrel)]]
if (!exists("obj_gnh")) {
  if (!file.exists(paste0(gnh_gsa, ".bed"))) {
    fwrite(data.table(unique(m_zn$id.g)), file.path(wd, "gnh_ids.txt"), col.names = FALSE)
    run(c("--bfile", shQuote(gnh_bfile), "--extract", file.path(wd, "gnh_ids.txt"), "--output-chr", "26", "--make-bed", "--out", gnh_gsa))
  }
  obj_gnh <- bed(paste0(gnh_gsa, ".bed"))
}
fam_g <- data.table(row = seq_len(nrow(obj_gnh$fam)), exome_id = as.character(obj_gnh$fam$family.ID), IID = as.character(obj_gnh$fam$sample.ID))
fam_g <- merge(fam_g, pop[, .(exome_id, assigned)], by = "exome_id", all.x = TRUE)[order(row)]
rows_pak <- fam_g[assigned == "Pakistani cluster", row]

obj_ref <- bed(paste0(zn_pak, ".bed"))
rinfo <- merge(data.table(row = seq_len(nrow(obj_ref$fam)), sample = as.character(obj_ref$fam$sample.ID)),
               lab[, .(sample, population, project)], by = "sample")[order(row)]
rinfo[, related_removed := !sample %in% unrel]
cat("\nReference QC: samples removed as relatives (KING >", king_cut, "):\n")
print(rinfo[, .(before = .N, relatives_removed = sum(related_removed)), by = population])

## ---- 3. outlier removal on the reference PCA (iterative) --------------------------------------
stamp("Reference PCA: outlier removal")
if (balance && !exists("bed_projectSelfPCA")) { balance <- FALSE; cat("Note: bed_projectSelfPCA not in this bigsnpr version; balance set to FALSE\n") }
rinfo[, rnd := runif(.N)]                 # fixed random order for the balanced subset
pick_fit_rows <- function(keep) {          # balanced subset used to compute the PCs
  r <- rinfo[keep]
  if (!balance) return(sort(r$row))
  n_bal <- max(r[population != "PJL", .N, by = population]$N)
  sort(r[order(rnd), .(row = head(row, n_bal)), by = population]$row)
}
keep <- !rinfo$related_removed; rinfo[, outlier_removed := FALSE]
for (it in 1:5) {
  rows_fit <- pick_fit_rows(keep)
  svd0 <- bed_autoSVD(obj_ref, ind.row = rows_fit, k = k_pcs, ncores = ncores, verbose = FALSE)
  rest0 <- setdiff(rinfo[keep, row], rows_fit)
  sc <- data.table(row = rows_fit, predict(svd0))                                  # samples used for the PCs
  if (length(rest0)) sc <- rbind(sc, data.table(row = rest0, bed_projectSelfPCA(svd0, obj_ref, ind.row = rest0, ncores = ncores)$OADP_proj))
  setnames(sc, c("row", paste0("V", 1:k_pcs)))
  sc <- merge(sc, rinfo[, .(row, population)], by = "row")
  zc <- paste0("z", 1:k_pcs)
  sc[, (zc) := lapply(.SD, function(x) abs(x - median(x)) / mad(x)), by = population, .SDcols = paste0("V", 1:k_pcs)]
  out_rows <- sc$row[apply(as.matrix(sc[, ..zc]), 1, max) > z_out]
  cat(sprintf("Iteration %d: %d outlier sample(s) removed%s\n", it, length(out_rows),
              if (length(out_rows)) paste0(" (", paste(rinfo[row %in% out_rows, population], collapse = ", "), ")") else ""))
  if (!length(out_rows)) break
  keep[rinfo$row %in% out_rows] <- FALSE; rinfo[row %in% out_rows, outlier_removed := TRUE]
}
cat("\nReference samples retained:\n")
print(rinfo[, .(total = .N, relatives = sum(related_removed), outliers = sum(outlier_removed), retained = sum(keep)), by = population])

## ---- 4. final PCA (balanced) + projection of the remaining reference samples and of the donors ---
stamp("Final reference PCA + OADP projection")
rows_fit <- pick_fit_rows(keep); rows_rest <- setdiff(rinfo[keep, row], rows_fit)
pr <- bed_projectPCA(obj_ref, obj_gnh, k = k_pcs, ind.row.new = rows_pak, ind.row.ref = rows_fit, match.min.prop = 0.05, ncores = ncores)
pcn <- paste0("PC", 1:k_pcs)
R <- setnames(data.table(row = rows_fit, predict(pr$obj.svd.ref)), c("row", pcn))[, fitted := TRUE]
if (length(rows_rest)) {
  rest <- tryCatch(bed_projectSelfPCA(pr$obj.svd.ref, obj_ref, ind.row = rows_rest, ncores = ncores)$OADP_proj, error = function(e) NULL)
  if (!is.null(rest)) R <- rbind(R, setnames(data.table(row = rows_rest, rest), c("row", pcn))[, fitted := FALSE])
  else cat("Note: bed_projectSelfPCA not available; only the", length(rows_fit), "samples used for the PCs are shown\n")
}
R <- merge(R, rinfo[, .(row, sample, population, project)], by = "row")
G <- setnames(data.table(exome_id = fam_g$exome_id[rows_pak], IID = fam_g$IID[rows_pak], pr$OADP_proj), c("exome_id", "IID", pcn))
d_pak <- pr$obj.svd.ref$d
cat(sprintf("PCs computed in %d samples (%s); %d further PJL projected | SNPs used %d | variance share of PC1-PC%d: %s\n",
            length(rows_fit), paste(R[fitted == TRUE, .N, by = population][, paste(population, N)], collapse = ", "),
            R[fitted == FALSE, .N], length(attr(pr$obj.svd.ref, "subset")), k_pcs, paste(pct(d_pak^2 / sum(d_pak^2)), collapse = ", ")))

# ---- 5. Bangladeshi (unchanged) + FROH ----------------------------------------------------------
v2 <- readRDS(file.path(wd, "C1_reference_PCA_v2_scores.rds"))
BR <- v2$B$ref[, .(sample, population, PC1, PC2)]
BG <- v2$B$gnh[assigned == "Bangladeshi cluster", .(exome_id, IID = as.character(IID), PC1, PC2)]
d_ban <- v2$B$d
met <- unique(as.data.table(ind_data_complete)[, .(IID = as.character(IID), FROH = as.numeric(FROH))], by = "IID")
G <- merge(G, met, by = "IID", all.x = TRUE); BG <- merge(BG, met, by = "IID", all.x = TRUE)

## ---- 6. assignment rules and checks ---------------------------------------------------------------
cstats <- function(ref) ref[, .(n = .N, c1 = mean(PC1), c2 = mean(PC2), s1 = sd(PC1), s2 = sd(PC2)), by = population]
in_box <- function(x1, x2, s, k) abs(x1 - s$c1) <= k * s$s1 & abs(x2 - s$c2) <= k * s$s2
box_matrix <- function(x1, x2, st, k)
  matrix(vapply(seq_len(nrow(st)), function(j) in_box(x1, x2, st[j], k), logical(length(x1))), nrow = length(x1), dimnames = list(NULL, st$population))
assign_k <- function(x1, x2, st, k, rule) {
  M <- box_matrix(x1, x2, st, k); n <- rowSums(M); out <- rep("Unassigned", length(x1))
  if (rule == "box") {
    out[n > 1] <- "Ambiguous"; one <- which(n == 1)
    out[one] <- colnames(M)[max.col(M[one, , drop = FALSE] * 1)]
  } else {
    D <- vapply(seq_len(nrow(st)), function(j) sqrt(((x1 - st$c1[j]) / st$s1[j])^2 + ((x2 - st$c2[j]) / st$s2[j])^2), numeric(length(x1)))
    D <- matrix(D, nrow = length(x1)); D[!M] <- Inf; any1 <- which(n >= 1)
    out[any1] <- colnames(M)[max.col(-D[any1, , drop = FALSE], ties.method = "first")]
  }
}
## leave-one-out classification of the reference samples
loo <- function(ref, k, rule) rbindlist(lapply(seq_len(nrow(ref)), function(i) {
  a <- assign_k(ref$PC1[i], ref$PC2[i], cstats(ref[-i]), k, rule)
  data.table(population = ref$population[i], a = a)
}))[, .(correct = pct(mean(a == population)), wrong = pct(mean(!a %in% c(population, "Ambiguous", "Unassigned"))),
        ambiguous = pct(mean(a == "Ambiguous")), unassigned = pct(mean(a == "Unassigned"))), by = population]

RP <- R[population %in% pak_refs]
st_pak <- cstats(RP); st_ban <- cstats(BR)
cat("\nReference centroids and SDs on PC1-PC2 (after QC):\n"); print(st_pak[, .(population, n, c1 = signif(c1, 3), c2 = signif(c2, 3), s1 = signif(s1, 3), s2 = signif(s2, 3))])
sepd <- function(a, b, p) { x <- st_pak[population == a]; y <- st_pak[population == b]
abs(x[[paste0("c", p)]] - y[[paste0("c", p)]]) / sqrt((x[[paste0("s", p)]]^2 + y[[paste0("s", p)]]^2) / 2) }
prs <- combn(st_pak$population, 2)
cat("\nDistance between centroids in pooled SDs (boxes overlap on a PC when k > distance / 2):\n")
print(data.table(pair = paste(prs[1, ], "-", prs[2, ]), PC1 = round(mapply(sepd, prs[1, ], prs[2, ], 1), 2), PC2 = round(mapply(sepd, prs[1, ], prs[2, ], 2), 2)))

checks <- list(); grp_long <- list()
for (rule in c("box", "nearest")) for (k in ks) {
  L <- loo(RP, k, rule)
  beb_own <- pct(mean(sapply(which(BR$population == "BEB"), function(i) in_box(BR$PC1[i], BR$PC2[i], cstats(BR[-i])[population == "BEB"], k))))
  g <- assign_k(G$PC1, G$PC2, st_pak, k, rule); inB <- in_box(BG$PC1, BG$PC2, st_ban[population == "BEB"], k)
  n_in <- sum(g %in% pak_refs)
  checks[[paste(rule, k)]] <- data.table(rule = rule, k = k,
                                         Pathan = sum(g == pak_refs[1]), Sindhi = sum(g == pak_refs[2]), PJL = sum(g == pak_refs[3]),
                                         Ambiguous = sum(g == "Ambiguous"), Unassigned = sum(g == "Unassigned"),
                                         amb_pct = pct(sum(g == "Ambiguous") / max(1, n_in + sum(g == "Ambiguous"))),
                                         ref_correct_min = min(L$correct), ref_wrong_max = max(L$wrong),
                                         BEB_like = sum(inB), BEB_like_pct = pct(mean(inB)), BEB_ref_own = beb_own)
  if (k %in% c(2, 3)) { cat(sprintf("\nrule = %s, k = %.1f: leave-one-out classification of reference samples (%%):\n", rule, k)); print(L) }
  grp_long[[paste(rule, k)]] <- rbind(
    data.table(rule = rule, k = k, group = paste0("Pakistani: ", g), FROH = G$FROH)[g %in% pak_refs],
    data.table(rule = rule, k = k, group = "Bangladeshi: BEB", FROH = BG$FROH[inB]),
    data.table(rule = rule, k = k, group = "Bangladeshi: all", FROH = BG$FROH))
}
CK <- rbindlist(checks); GL <- rbindlist(grp_long)
stamp("Checks by rule and k"); print(CK)

## suggested k (for rule_main): largest k with >= 90% of every reference population correctly classified,
## <= 5% wrongly classified and (box rule) <= 5% of in-box donors ambiguous
ok <- CK[rule == rule_main & ref_correct_min >= 90 & ref_wrong_max <= 5 & (rule == "nearest" | amb_pct <= 5)]
k_sugg <- if (nrow(ok)) max(ok$k) else NA
cat("\nSuggested k for rule", rule_main, ":", ifelse(is.na(k_sugg), "none meets the criteria; choose from the table", k_sugg), "\n")
if (is.na(k_main)) k_main <- if (!is.na(k_sugg)) k_sugg else 2.5
cat("k used for the main figure:", k_main, "\n")

lv <- c(paste0("Pakistani: ", pak_refs), "Bangladeshi: BEB", "Bangladeshi: all")
GL[, group := factor(group, levels = lv)]
summ <- GL[!is.na(FROH), .(donors = .N, median_FROH = signif(median(FROH), 3),
                           IQR_FROH = paste(signif(quantile(FROH, c(.25, .75)), 3), collapse = "-"),
                           pct_FROH_gt_0.0625 = pct(mean(FROH > 0.0625))), by = .(rule, k, group)][order(rule, k, group)]
cat("\nFROH by group:\n"); print(summ, nrows = 200)
kw <- function(x, g) tryCatch(signif(kruskal.test(x, droplevels(g))$p.value, 3), error = function(e) NA_real_)
cat("\nKruskal-Wallis across the three Pakistani groups + BEB:\n")
print(GL[group != "Bangladeshi: all" & !is.na(FROH), .(KW_p_FROH = kw(FROH, group)), by = .(rule, k)])
gm <- GL[rule == rule_main & k == k_main & group != "Bangladeshi: all" & !is.na(FROH)]
cat("\nPairwise Wilcoxon tests, rule", rule_main, ", k =", k_main, "(BH-adjusted p):\n")
print(signif(pairwise.wilcox.test(gm$FROH, droplevels(gm$group), p.adjust.method = "BH", exact = FALSE)$p.value, 3))

## does FROH drive the projection? (homozygous genotypes lie further from the mean, so highly autozygous
## donors may scatter further from the centre; group membership should not simply follow FROH)
G[, dist_sd := sqrt(((PC1 - mean(RP$PC1)) / sd(RP$PC1))^2 + ((PC2 - mean(RP$PC2)) / sd(RP$PC2))^2)]
cat("\nPakistani donors: Spearman rho of FROH with distance from the reference centre (PC1-PC2, SD units):",
    round(G[!is.na(FROH), cor(FROH, dist_sd, method = "spearman")], 3),
    "| with PC1:", round(G[!is.na(FROH), cor(FROH, PC1, method = "spearman")], 3),
    "| with PC2:", round(G[!is.na(FROH), cor(FROH, PC2, method = "spearman")], 3), "\n")

## ---- 7. figures -------------------------------------------------------------------------------------
th <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e1e0d9", linewidth = .3),
        axis.line = element_line(colour = "#c3c2b7", linewidth = .4), axis.text = element_text(colour = "#52514e"),
        plot.title = element_text(face = "bold", size = 14), plot.title.position = "plot",
        plot.caption = element_text(colour = "#52514e", size = 9, hjust = 0), plot.caption.position = "plot",
        strip.text = element_text(face = "bold"), legend.position = "bottom", legend.title = element_blank())
cap <- function(x, w) labs(caption = paste(strwrap(x, w), collapse = "\n"))
col_pop <- setNames(c("#d55e00", "#0072b2", "#6250d6"), pak_refs)
col_grp <- c(col_pop, "Ambiguous" = "#0b0b0b", "Unassigned" = "#c3c2b7")
col_box <- c(setNames(col_pop, paste0("Pakistani: ", pak_refs)), "Bangladeshi: BEB" = "#1baf7a", "Bangladeshi: all" = "#9fd9c3")
pcl <- function(d, i) sprintf("PC%d (%.1f%%)", i, 100 * d[i]^2 / sum(d^2))
klab <- function(k) paste0("k = ", k, " SD")
boxes <- function(st, kk) rbindlist(lapply(kk, function(k) st[, .(k = klab(k), population, xmin = c1 - k * s1, xmax = c1 + k * s1, ymin = c2 - k * s2, ymax = c2 + k * s2)]))
facet_k <- function() facet_wrap(~ factor(k, levels = klab(ks)), ncol = 3)

## E. Pakistani PCA after QC, groups at each k (rule_main)
GE <- rbindlist(lapply(ks, function(k) G[, .(k = klab(k), PC1, PC2, grp = assign_k(PC1, PC2, st_pak, k, rule_main))]))
GE[, grp := factor(grp, levels = names(col_grp))]
figE <- ggplot() +
  geom_point(data = GE[order(-as.integer(grp))], aes(PC1, PC2, colour = grp), size = .25, alpha = .35) +
  geom_rect(data = boxes(st_pak, ks), aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, colour = population), fill = NA, linewidth = .5) +
  geom_point(data = RP[rep(seq_len(.N), length(ks)), .(PC1, PC2, population)][, k := rep(klab(ks), each = nrow(RP))],
             aes(PC1, PC2, fill = population), shape = 21, colour = "white", stroke = .3, size = 2) +
  facet_k() + scale_colour_manual(values = col_grp) + scale_fill_manual(values = col_pop, guide = "none") +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(x = pcl(d_pak, 1), y = pcl(d_pak, 2)) + th +
  cap(w = 190, x = paste0("PCA computed in HGDP Pathan, HGDP Sindhi and 1000 Genomes PJL after removal of relatives and outliers (",
                          paste(st_pak[, paste(population, n)], collapse = ", "), "; large dots; PJL balanced for computing the PCs, others projected); ",
                          "Genes & Health Pakistani-cluster donors projected (OADP; small dots). Boxes: centroid +/- k SD on PC1 and PC2. Assignment rule: ", rule_main, "."))

ggsave(file.path(FIG_DIR, "Fig_C1_E_Pakistani_groups_by_k_v2.png"), figE, width = 13, height = 9, dpi = 300, bg = "white")

## G. FROH by group at k_main (rule_main)
gk <- GL[rule == rule_main & k == k_main & !is.na(FROH)]
nl <- gk[, .N, by = group]; nl <- setNames(paste0(sub(": ", "\n", nl$group), "\nn = ", format(nl$N, big.mark = ",", trim = TRUE)), nl$group)
figG <- ggplot(gk, aes(group, 100 * FROH, fill = group)) +
  geom_violin(colour = NA, alpha = .35, scale = "width") +
  geom_boxplot(width = .22, outlier.shape = NA, colour = "#0b0b0b", linewidth = .35) +
  scale_fill_manual(values = col_box, guide = "none") + scale_y_continuous(trans = "sqrt") + scale_x_discrete(labels = nl) +
  labs(x = NULL, y = "FROH (% of the autosomal genome in ROHs; square-root scale)") + th +
  cap(w = 130, x = paste0("Genes & Health Pakistani-cluster donors within ", k_main, " SD of the Pathan, Sindhi or PJL centroid on PC1 and PC2 ",
                          "(rule: ", rule_main, "); Bangladeshi-cluster donors within ", k_main, " SD of the BEB centroid on the 1000 Genomes South Asian PCA, ",
                          "and all Bangladeshi-cluster donors. Boxes: median and interquartile range."))

ggsave(file.path(FIG_DIR, "Fig_C1_G_FROH_by_reference_group_v2.png"), figG, width = 9, height = 6.5, dpi = 300, bg = "white")

## H. sensitivity across k, both rules
sk <- GL[!is.na(FROH), .(med = median(100 * FROH), lo = quantile(100 * FROH, .25), hi = quantile(100 * FROH, .75), n = .N), by = .(rule, k, group)]
figH <- ggplot(sk, aes(k, med, colour = group)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = .25), size = .3) +
  geom_line(position = position_dodge(width = .25), linewidth = .4) +
  facet_wrap(~ paste("Rule:", rule)) + scale_colour_manual(values = col_box) + scale_x_continuous(breaks = ks) +
  labs(x = "Threshold k (SD from the centroid on PC1 and PC2)", y = "FROH, % (median and interquartile range)") + th +
  cap(w = 150, x = "Each point: median and interquartile range of the donors assigned to the group at that threshold. Box: inside exactly one box; nearest: inside at least one box, assigned to the nearest centroid.")

ggsave(file.path(FIG_DIR, "Fig_C1_H_sensitivity_k_v2.png"), figH, width = 12, height = 5.5, dpi = 300, bg = "white")

saveRDS(list(rinfo = rinfo, R = R, st_pak = st_pak, checks = CK, summary = summ, k_main = k_main, rule_main = rule_main),
        file.path(wd, "C1_centroid_groups_v2.rds"))   # stays in the VM
stamp(paste("Done. Figures in", normalizePath(FIG_DIR)))

# ---- 4. Supplementary Figure S.6 ---------------------------------------------
## ---- A: PCA with the boxes at k_main -------------------------------------------------
GA <- copy(G)[, grp := assign_k(PC1, PC2, st_pak, k_main, rule_main)]
GA[, grp := factor(grp, levels = names(col_grp))]
bx <- st_pak[, .(population, xmin = c1 - k_main * s1, xmax = c1 + k_main * s1,
                 ymin = c2 - k_main * s2, ymax = c2 + k_main * s2)]
pA <- ggplot() +
  geom_point(data = GA[order(-as.integer(grp))], aes(PC1, PC2, colour = grp), size = .3, alpha = .35) +
  geom_rect(data = bx, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, colour = population), fill = NA, linewidth = .5) +
  geom_point(data = RP, aes(PC1, PC2, fill = population), shape = 21, colour = "white", stroke = .3, size = 2.2) +
  scale_colour_manual(values = col_grp) + scale_fill_manual(values = col_pop, guide = "none") +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1), nrow = 1)) +
  labs(title = "A", x = pcl(d_pak, 1), y = pcl(d_pak, 2)) + th

## ---- B: FROH by group ----------------------------------------------------------------
gk <- GL[rule == rule_main & k == k_main & !is.na(FROH)]
nl <- gk[, .N, by = group]
nl <- setNames(paste0(sub(": ", "\n", nl$group), "\nn = ", format(nl$N, big.mark = ",", trim = TRUE)), nl$group)
pB <- ggplot(gk, aes(group, 100 * FROH, fill = group)) +
  geom_violin(colour = NA, alpha = .35, scale = "width") +
  geom_boxplot(width = .22, outlier.shape = NA, colour = "#0b0b0b", linewidth = .35) +
  scale_fill_manual(values = col_box, guide = "none") + scale_y_continuous(trans = "sqrt") +
  scale_x_discrete(labels = nl) +
  labs(title = "B", x = NULL, y = expression(F[ROH]~"(% of the autosomal genome in ROHs; square-root scale)")) + th

figS6 <- (pA / pB) + plot_layout(heights = c(1, 1))
ggsave(file.path(FIG_DIR, "Fig_S6_reference_groups_FROH.png"), figS6, width = 10, height = 11, dpi = 300, bg = "white")
cat("Written:", normalizePath(file.path(FIG_DIR, "Fig_S6_reference_groups_FROH.png")), "\n")

## ---- numbers for the caption and the main-text sentences -------------------------------
cat("\nFor the caption / text (rule =", rule_main, ", k =", k_main, "):\n")
print(gk[, .(donors = .N, median_FROH_pct = round(100 * median(FROH), 2),
             IQR = paste(round(100 * quantile(FROH, c(.25, .75)), 2), collapse = "-"),
             pct_gt_6.25 = round(100 * mean(FROH > 0.0625), 1)), by = group])
cat("\nReference samples used:", paste(st_pak[, paste(population, n)], collapse = ", "),
    "| unassigned donors:", CK[rule == rule_main & k == k_main, Unassigned], "\n")
