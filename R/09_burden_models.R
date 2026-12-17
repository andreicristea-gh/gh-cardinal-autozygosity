# =============================================================================
# Gene-level burden models
#
# Thesis: Chapter III, 3.2.4 and 3.3.3; Supplementary Table S.10
#
# For each cell type and gene, pseudobulk expression is regressed on a weighted
# per-donor burden score (sum of allele counts x weights) and the covariates
# (20 exome PCs, age, sex, age^2, age x sex); exact OLS via projection of the
# covariates. Genes need a cumulative allele count > 5. BH correction within
# cell type x annotation; significant at FDR < 0.05.
#
# Annotations
#   pLoF:      count; Beta(1,25) MAF weights by MAF bin, by consequence, by HC/LC,
#              in vs. outside ROH; BayesDel-weighted
#   missense:  Beta(1,25) MAF weight x CADD / AlphaMissense / PolyPhen / SIFT /
#              PrimateAI score; per score by MAF bin and in vs. outside ROH
#   Sensitivity: main annotations with the genetically assigned ethnicity added
#
# Requires 05_variant_tables.R.
# Inputs : OUT_DIR/r2_model_inputs_lof.rds (see 08_single_variant_models.R),
#          OUT_DIR/lof_roh_cardinal.rds, OUT_DIR/missense_roh_cardinal.rds,
#          cfg$missense_homs_55k, cfg$lof_genotypes_54k, cfg$exome_population_pca_54k
# Outputs: OUT_DIR/r2_burden_results_new.rds (main results),
#          OUT_DIR/r2_burden_results_eth_sensitivity.rds, r2_burden_main_vs_eth.rds,
#          per-cell-type checkpoints OUT_DIR/r2_burden*_<celltype>.rds
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
})

list2env(readRDS(file.path(OUT_DIR, "r2_model_inputs_lof.rds")), envir = .GlobalEnv)
lof_final <- readRDS(file.path(OUT_DIR, "lof_roh_cardinal.rds"))
mis       <- readRDS(file.path(OUT_DIR, "missense_roh_cardinal.rds"))
missense  <- fread(cfg$missense_homs_55k)   # full missense table, for the global CADD / AlphaMissense rescaling
cat("lof_final:", nrow(lof_final), "| mis:", nrow(mis), "| donors:", nrow(donors), "\n")
pc_names  <- paste0("GNH_MAFgt0.01_PC", 1:20)
cov_names <- c(pc_names, "age", "sex", "age2", "age_sex")

# ---- Donors: one row per person ----
D <- as.data.table(donors)[, c("unique_id", "exome_id", pc_names, "age", "sex"), with = FALSE]
D[, `:=`(age2 = age^2, age_sex = age * sex)]

# ---- Helpers ----
paren_num <- function(x) { x <- as.character(x); x[x %in% c("", ".")] <- NA
suppressWarnings(as.numeric(ifelse(grepl("\\(", x), sub(".*\\(([-+]?[0-9.]+)\\).*", "\\1", x), x))) }
rescale01 <- function(v) { r <- range(v, na.rm = TRUE)
if (!all(is.finite(r)) || r[1] == r[2]) return(ifelse(is.na(v), NA, 1)); (v - r[1]) / diff(r) }
get_maf_bin <- function(m) fifelse(m < 1e-4, "binA", fifelse(m < 1e-3, "binB", fifelse(m < 1e-2, "binC", NA_character_)))
sev <- c("transcript_ablation", "splice_acceptor_variant", "splice_donor_variant", "stop_gained",
         "frameshift_variant", "stop_lost", "start_lost")
most_severe <- function(x) { x <- as.character(x); r <- rep(NA_character_, length(x))
for (t in sev) r[is.na(r) & grepl(t, x, fixed = TRUE)] <- t
r[is.na(r)] <- sub("&.*", "", x[is.na(r)]); r }

# ---- pLoF observations (genotype-based allele counts) ----
L <- as.data.table(lof_final); if ("unique_id" %in% names(L)) L[, unique_id := NULL]
L <- merge(L[MAF < 0.01 & !is.na(Gene) & Gene != "" & toupper(LoF) %in% c("HC", "LC")],
           D[, .(sampleID = exome_id, unique_id)], by = "sampleID")
L[, `:=`(allele_count = fifelse(zygosity %in% c("hom", "hemi"), 2, 1), w_maf = dbeta(MAF, 1, 25),
         maf_bin = get_maf_bin(MAF), most_sev = most_severe(Consequence), LoF = toupper(LoF))]

# ---- Missense observations (all hom/hemi -> 2) ----
M <- as.data.table(mis); if ("unique_id" %in% names(M)) M[, unique_id := NULL]
M <- merge(M[MAF < 0.01 & !is.na(Gene) & Gene != ""], D[, .(sampleID = exome_id, unique_id)], by = "sampleID")
ref <- if (exists("missense")) as.data.table(missense)[MAF < 0.01] else M   # global rescale, as original
cr <- range(paren_num(ref$CADD_PHRED), na.rm = TRUE); ar <- range(as.numeric(ref$AlphaMissense_rankscore), na.rm = TRUE)
M[, `:=`(allele_count = 2, w_maf = dbeta(MAF, 1, 25),
         CADD_w = (paren_num(CADD_PHRED) - cr[1]) / diff(cr),
         AlphaMissense_w = (as.numeric(AlphaMissense_rankscore) - ar[1]) / diff(ar),
         PolyPhen_raw = paren_num(PolyPhen), SIFT_raw = paren_num(SIFT),
         PrimateAI_w = fcase(toupper(PrimateAI_pred) %in% "D", 1, toupper(PrimateAI_pred) %in% "T", 0.5, default = 0))]
rm(ref); gc()

# ---- Burden test for all genes of one annotation (exact lm via covariate projection) ----
A <- function(dx, w) { if (!nrow(dx)) return(NULL); dx <- dx[, .(varID, Gene, unique_id, allele_count)]; dx[, w := w]; dx }
burden_test <- function(dx, ann, ct, Y, RY, syy, Q, ids, check = FALSE) {
  if (is.null(dx)) return(NULL)
  cum <- dx[, .(cum_allele = sum(allele_count), n_variants = uniqueN(varID)), by = Gene][cum_allele > 5]
  g <- intersect(cum$Gene, colnames(Y)); if (!length(g)) return(NULL)
  agg <- dx[Gene %in% g, .(b = sum(allele_count * w, na.rm = TRUE)), by = .(unique_id, Gene)]
  B <- matrix(0, length(ids), length(g), dimnames = list(ids, g))
  B[cbind(match(agg$unique_id, ids), match(agg$Gene, g))] <- agg$b
  rb <- qr.resid(Q, B); sbb <- colSums(rb^2); ry <- RY[, g, drop = FALSE]
  beta <- colSums(ry * rb) / sbb; df <- length(ids) - Q$rank - 1
  se <- sqrt((syy[g] - beta^2 * sbb) / df / sbb); tt <- beta / se; p <- 2 * pt(-abs(tt), df)
  p[sbb < 1e-10] <- NA; sdb <- apply(B, 2, sd)
  r <- data.table(Gene = g, celltype = ct, annotation = ann, N = length(ids), n_carriers = colSums(B > 0),
                  cum_allele = cum[match(g, Gene), cum_allele], n_variants = cum[match(g, Gene), n_variants],
                  beta = beta * sdb, se = se * sdb, t = tt, p = p, p_check = NA_real_)
  if (check) { cf <- coef(summary(lm(Y[, g[1]] ~ qr.X(Q) - 1 + B[, 1]))); r$p_check[1] <- cf[nrow(cf), 4] }
}

# ---- Run per cell type (checkpointed, with progress) ----
cts <- names(expr); res <- list(); t0 <- Sys.time()
for (k in seq_along(cts)) {
  ct <- cts[k]; f <- file.path(OUT_DIR, paste0("r2_burden_", ct, ".rds"))
  if (file.exists(f)) { res[[ct]] <- readRDS(f) } else {
    ex   <- expr[[ct]]
    base <- D[unique_id %in% ex$unique_id]; base <- base[complete.cases(base[, ..cov_names])]
    ids  <- base$unique_id
    Y    <- as.matrix(ex[match(ids, ex$unique_id), setdiff(colnames(ex), "unique_id")])
    Y    <- Y[, colSums(is.na(Y)) == 0, drop = FALSE]
    C    <- as.matrix(base[, ..cov_names]); C <- C[, apply(C, 2, sd) > 0, drop = FALSE]
    Q    <- qr(cbind(1, scale(C))); RY <- qr.resid(Q, Y); syy <- colSums(RY^2)
    Lc <- L[unique_id %in% ids & Gene %in% colnames(Y)]; Mc <- M[unique_id %in% ids & Gene %in% colnames(Y)]
    
    anns <- list(pLoF_count = A(Lc, 1))
    for (b in c("binA", "binB", "binC")) { d <- Lc[maf_bin == b]; anns[[paste0("pLoF_MAF_", b)]] <- A(d, d$w_maf) }
    for (t in c(intersect(sev, Lc$most_sev), sort(setdiff(unique(Lc$most_sev), sev)))) {
      d <- Lc[most_sev == t]; anns[[paste0("pLoF_conseq_", t)]] <- A(d, d$w_maf) }
    for (l in c("HC", "LC")) { d <- Lc[LoF == l]; anns[[paste0("pLoF_", l)]] <- A(d, d$w_maf) }
    d <- Lc[roh_status == "in ROH"];      anns[["pLoF_ROH_TRUE"]]  <- A(d, d$w_maf)
    d <- Lc[roh_status == "outside ROH"]; anns[["pLoF_ROH_FALSE"]] <- A(d, d$w_maf)
    d <- Mc[!is.na(CADD_w)];          anns[["missense_CADD"]]          <- A(d, d$w_maf * d$CADD_w)
    d <- Mc[!is.na(AlphaMissense_w)]; anns[["missense_AlphaMissense"]] <- A(d, d$w_maf * d$AlphaMissense_w)
    d <- Mc[!is.na(PolyPhen_raw)];    anns[["missense_PolyPhen"]]      <- A(d, d$w_maf * rescale01(d$PolyPhen_raw))
    d <- Mc[!is.na(SIFT_raw)];        anns[["missense_SIFT"]]          <- A(d, d$w_maf * (1 - rescale01(d$SIFT_raw)))
    anns[["missense_PrimateAI"]] <- A(Mc, Mc$w_maf * Mc$PrimateAI_w)
    
    r <- rbindlist(lapply(names(anns), function(a)
      burden_test(anns[[a]], a, ct, Y, RY, syy, Q, ids, check = (k == 1 && a == "pLoF_count"))))
    saveRDS(r, f); res[[ct]] <- r
  }
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("\r%5.1f%% | %d / %d cell types | elapsed %.1f min | remaining ~%.1f min   ",
              100 * k / length(cts), k, length(cts), el, el / k * (length(cts) - k))); flush.console()
}

# ---- Combine, FDR within cell type x annotation, save ----
bur <- rbindlist(res)
bur[, FDR := p.adjust(p, "BH"), by = .(celltype, annotation)]
bur[, significant := !is.na(FDR) & FDR < 0.05]
saveRDS(bur, file.path(OUT_DIR, "r2_burden_results_new.rds"))

cat("\nCheck vs lm (should be equal):", bur[!is.na(p_check), c(p, p_check)], "\n")
cat("Tests:", nrow(bur), "| significant:", sum(bur$significant), "| genes:", uniqueN(bur[significant == TRUE, Gene]), "\n")
print(bur[, .(tests = .N, significant = sum(significant), genes_sig = uniqueN(Gene[significant])), by = annotation][order(annotation)])
cat("pLoF obs left out of the ROH split (not assessable):", L[!roh_status %in% c("in ROH", "outside ROH"), .N], "\n")

# ---- pLoF BayesDel weights ----
lof <- fread(cfg$lof_genotypes_54k)

bd <- unique(as.data.table(lof)[, .(varID, BayesDel)])[!is.na(BayesDel) & BayesDel != "."]
cat("Variants with >1 BayesDel value (should be 0):", sum(duplicated(bd$varID)), "\n")
L <- merge(L, bd, by = "varID", all.x = TRUE)
cat("pLoF obs with BayesDel:", L[!is.na(BayesDel), .N], "/", nrow(L),
    "| HC:", L[LoF == "HC" & !is.na(BayesDel), .N], "| LC:", L[LoF == "LC" & !is.na(BayesDel), .N], "\n")

saveRDS(L, file.path(OUT_DIR, "r2_burden_L_with_BayesDel.rds"))

# ---- Extended annotations: pLoF BayesDel; missense by MAF bin and ROH status ----
cts <- names(expr); ext <- list(); t0 <- Sys.time()
for (k in seq_along(cts)) {
  ct <- cts[k]; f <- file.path(OUT_DIR, paste0("r2_burden_ext_", ct, ".rds"))
  if (file.exists(f)) { ext[[ct]] <- readRDS(f) } else {
    ex   <- expr[[ct]]
    base <- D[unique_id %in% ex$unique_id]; base <- base[complete.cases(base[, ..cov_names])]
    ids  <- base$unique_id
    Y    <- as.matrix(ex[match(ids, ex$unique_id), setdiff(colnames(ex), "unique_id")])
    Y    <- Y[, colSums(is.na(Y)) == 0, drop = FALSE]
    C    <- as.matrix(base[, ..cov_names]); C <- C[, apply(C, 2, sd) > 0, drop = FALSE]
    Q    <- qr(cbind(1, scale(C))); RY <- qr.resid(Q, Y); syy <- colSums(RY^2)
    Lc <- L[unique_id %in% ids & Gene %in% colnames(Y)]; Mc <- M[unique_id %in% ids & Gene %in% colnames(Y)]
    Mc[, maf_bin := get_maf_bin(MAF)]
    
    anns <- list()
    # pLoF BayesDel (rescaled within this cell type, as original)
    d <- Lc[!is.na(suppressWarnings(as.numeric(BayesDel)))]
    if (nrow(d)) anns[["pLoF_BayesDel"]] <- A(d, d$w_maf * rescale01(as.numeric(d$BayesDel)))
    
    # Missense: MAF bins and ROH strata per score
    masks <- list(
      CADD         = function(m) m[!is.na(CADD_w),          .SD][, sc := CADD_w],
      AlphaMissense= function(m) m[!is.na(AlphaMissense_w), .SD][, sc := AlphaMissense_w],
      PolyPhen     = function(m) m[!is.na(PolyPhen_raw),    .SD][, sc := rescale01(PolyPhen_raw)],
      SIFT         = function(m) m[!is.na(SIFT_raw),        .SD][, sc := 1 - rescale01(SIFT_raw)],
      PrimateAI    = function(m) copy(m)[, sc := PrimateAI_w])
    for (mk in names(masks)) {
      d0 <- masks[[mk]](Mc); d0 <- d0[!is.na(sc)]; if (!nrow(d0)) next
      d0[, vw := w_maf * sc]
      for (b in c("binA", "binB", "binC")) { d <- d0[maf_bin == b]; anns[[paste0("missense_", mk, "_MAF_", b)]] <- A(d, d$vw) }
      d <- d0[roh_status == "in ROH"];      anns[[paste0("missense_", mk, "_ROH_TRUE")]]  <- A(d, d$vw)
      d <- d0[roh_status == "outside ROH"]; anns[[paste0("missense_", mk, "_ROH_FALSE")]] <- A(d, d$vw)
    }
    r <- rbindlist(lapply(names(anns), function(a) burden_test(anns[[a]], a, ct, Y, RY, syy, Q, ids)))
    saveRDS(r, f); ext[[ct]] <- r
  }
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("\r%5.1f%% | %d / %d cell types | elapsed %.1f min | remaining ~%.1f min   ",
              100 * k / length(cts), k, length(cts), el, el / k * (length(cts) - k))); flush.console()
}

# ---- Merge with main run, FDR within cell type x annotation, save ----
ext <- rbindlist(ext)
bur <- rbindlist(list(bur[, !c("FDR", "significant")], ext), fill = TRUE)
bur[, FDR := p.adjust(p, "BH"), by = .(celltype, annotation)]
bur[, significant := !is.na(FDR) & FDR < 0.05]
saveRDS(bur, file.path(OUT_DIR, "r2_burden_results_new.rds"))

# ---- Sensitivity: genetically assigned ethnicity added as covariate ----
pca <- fread(cfg$exome_population_pca_54k,
             select = c("BroadInstituteID", "PCAexome_assigned_population"))
D[, pop := pca$PCAexome_assigned_population[match(sub("^GNH-", "", exome_id), sub("^GNH-", "", pca$BroadInstituteID))]]
print(D[, .N, by = pop])
D[, `:=`(eth_bangladeshi = as.integer(pop == "bangladeshi"), eth_other_sas = as.integer(pop == "other-sas"))]
cov_eth <- c(cov_names, "eth_bangladeshi", "eth_other_sas")

cts <- names(expr); res_eth <- list(); t0 <- Sys.time()
for (k in seq_along(cts)) {
  ct <- cts[k]; f <- file.path(OUT_DIR, paste0("r2_burden_eth_", ct, ".rds"))
  if (file.exists(f)) { res_eth[[ct]] <- readRDS(f) } else {
    ex   <- expr[[ct]]
    base <- D[unique_id %in% ex$unique_id]; base <- base[complete.cases(base[, ..cov_eth])]
    ids  <- base$unique_id
    Y    <- as.matrix(ex[match(ids, ex$unique_id), setdiff(colnames(ex), "unique_id")])
    Y    <- Y[, colSums(is.na(Y)) == 0, drop = FALSE]
    C    <- as.matrix(base[, ..cov_eth]); C <- C[, apply(C, 2, sd) > 0, drop = FALSE]
    Q    <- qr(cbind(1, scale(C))); RY <- qr.resid(Q, Y); syy <- colSums(RY^2)
    Lc <- L[unique_id %in% ids & Gene %in% colnames(Y)]; Mc <- M[unique_id %in% ids & Gene %in% colnames(Y)]
    
    anns <- list(pLoF_count = A(Lc, 1))
    for (b in c("binA", "binB", "binC")) { d <- Lc[maf_bin == b]; anns[[paste0("pLoF_MAF_", b)]] <- A(d, d$w_maf) }
    for (t in c(intersect(sev, Lc$most_sev), sort(setdiff(unique(Lc$most_sev), sev)))) {
      d <- Lc[most_sev == t]; anns[[paste0("pLoF_conseq_", t)]] <- A(d, d$w_maf) }
    for (l in c("HC", "LC")) { d <- Lc[LoF == l]; anns[[paste0("pLoF_", l)]] <- A(d, d$w_maf) }
    d <- Lc[roh_status == "in ROH"];      anns[["pLoF_ROH_TRUE"]]  <- A(d, d$w_maf)
    d <- Lc[roh_status == "outside ROH"]; anns[["pLoF_ROH_FALSE"]] <- A(d, d$w_maf)
    d <- Mc[!is.na(CADD_w)];             anns[["missense_CADD"]]          <- A(d, d$w_maf * d$CADD_w)
    d <- Mc[!is.na(AlphaMissense_w)];    anns[["missense_AlphaMissense"]] <- A(d, d$w_maf * d$AlphaMissense_w)
    d <- Mc[!is.na(PolyPhen_raw)];       anns[["missense_PolyPhen"]]      <- A(d, d$w_maf * rescale01(d$PolyPhen_raw))
    d <- Mc[!is.na(SIFT_raw)];           anns[["missense_SIFT"]]          <- A(d, d$w_maf * (1 - rescale01(d$SIFT_raw)))
    anns[["missense_PrimateAI"]] <- A(Mc, Mc$w_maf * Mc$PrimateAI_w)
    
    r <- rbindlist(lapply(names(anns), function(a)
      burden_test(anns[[a]], a, ct, Y, RY, syy, Q, ids, check = (k == 1 && a == "pLoF_count"))))
    saveRDS(r, f); res_eth[[ct]] <- r
  }
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("\r%5.1f%% | %d / %d cell types | elapsed %.1f min | remaining ~%.1f min   ",
              100 * k / length(cts), k, length(cts), el, el / k * (length(cts) - k))); flush.console()
}
bur_eth <- rbindlist(res_eth)
bur_eth[, FDR := p.adjust(p, "BH"), by = .(celltype, annotation)]
bur_eth[, significant := !is.na(FDR) & FDR < 0.05]
saveRDS(bur_eth, file.path(OUT_DIR, "r2_burden_results_eth_sensitivity.rds"))

# ---- compare with the main burden results ----
bur <- readRDS(file.path(OUT_DIR, "r2_burden_results_new.rds"))
cmp <- merge(bur[, .(Gene, celltype, annotation, beta_main = beta, p_main = p, sig_main = significant, N_main = N)],
             bur_eth[, .(Gene, celltype, annotation, beta_eth = beta, p_eth = p, sig_eth = significant, N_eth = N)],
             by = c("Gene", "celltype", "annotation"))
cat("Tests:", nrow(cmp), "| r(beta):", round(cor(cmp$beta_main, cmp$beta_eth, use = "complete"), 3),
    "| r(-log10 p):", round(cor(-log10(cmp$p_main), -log10(cmp$p_eth), use = "complete"), 3), "\n")
print(cmp[, .N, by = .(sig_main, sig_eth)])
cat("Donors per cell type changed (main vs eth):", cmp[, any(N_main != N_eth)], "\n")
saveRDS(cmp, file.path(OUT_DIR, "r2_burden_main_vs_eth.rds"))
