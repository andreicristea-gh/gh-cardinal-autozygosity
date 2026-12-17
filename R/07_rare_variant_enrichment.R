# =============================================================================
# Enrichment of rare coding variants inside ROHs (Cardinal donors)
#
# Thesis: Chapter II, 2.2.6 and 2.3.6 (rare-variant enrichment in ROHs);
#         Figure 4.3.1-2 uses OUT_DIR/r2_enrichment_model.rds
#
# Rare (MAF < 1%) coding variants of the analysed genes, restricted to a
# callable target: Twist exome targets (+/-10 bp) intersected with the Broad
# calling regions, excluding intervals that contain a low-mapping-quality site
# (MQ < 50). For each carrier observation, the outcome is whether the variant
# lies inside one of the donor's own ROHs. Logistic models with donor-clustered
# SEs (class, zygosity, log10 MAF, FROH), and observed vs. expected counts.
#
# Requires 05_variant_tables.R.
# Inputs : OUT_DIR/r2_rare_coding.tsv, OUT_DIR/r2_lowMQ_sites.tsv
#            (rare coding variants and low-MQ sites extracted from the INFO
#             fields of the 54k exome .pvar; this extraction step is not
#             included in this repository, see README)
#          cfg$reference_files_dir (Twist targets, Broad exome calling regions),
#          cfg$exome_pgen_54k, cfg$id_linkage, cfg$consortium_roh_dir
# Outputs: OUT_DIR/r2_callable_target.bed, r2_rare_coding_callable.rds,
#          r2_enrichment_observations.rds, r2_enrichment_model.rds/.csv,
#          r2_enrichment_OE_callable.rds/.csv, r2_enrichment_hom_by_MAF.csv
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(sandwich)
  library(lmtest)
})

rf  <- cfg$reference_files_dir
d51 <- cfg$consortium_roh_dir
strip <- function(x) sub("^GNH-", "", as.character(x))

# ---- 1. Rare coding variants and low-MQ sites ---------------------------------
rc <- fread(file.path(OUT_DIR, "r2_rare_coding.tsv"), header = FALSE,
            col.names = c("varID", "chr", "pos", "MAF", "MQ", "Gene", "SYMBOL", "Consequence", "LoF", "class"))
lm <- fread(file.path(OUT_DIR, "r2_lowMQ_sites.tsv"), header = FALSE, col.names = c("chr", "pos", "MQ"))
cat("Rare coding variants in analysed genes:", nrow(rc), "| genes:", uniqueN(rc$Gene), "\n")
print(rc[, .N, by = class]); cat("Low-MQ sites (MQ < 50):", nrow(lm), "\n")

# ---- 2. Callable target --------------------------------------------------------
# 1. Twist target (padded +-10 bp), autosomes
tw <- fread(file.path(rf, "Twist Alliance Clinical Research Exome_Covered_Targets_hg38-34.9MB .bed"),
            header = FALSE, select = 1:3, col.names = c("chr", "start", "end"))
tw[, chr := sub("^chr", "", chr)]; tw <- tw[chr %in% as.character(1:22)]
tw[, `:=`(start = pmax(0L, start - 10L), end = end + 10L)]
# merge overlapping/adjacent intervals per chromosome
merge_iv <- function(d) {
  d <- d[order(chr, start)]
  d[, grp := cumsum(c(TRUE, start[-1] > cummax(end)[-.N])), by = chr]
  d[, .(start = min(start), end = max(end)), by = .(chr, grp)][, grp := NULL][]
}
tw <- merge_iv(tw)
cat("Twist (padded, autosomes):", round(sum(tw$end - tw$start) / 1e6, 1), "Mb,", nrow(tw), "intervals\n")

# 2. Intersect with Broad calling regions (interval_list: 1-based, inclusive)
cr <- fread(cmd = paste0("grep -v '^@' ", rf, "/exome_calling_regions.v1.interval_list"),
            header = FALSE, select = 1:3, col.names = c("chr", "start", "end"))
cr[, `:=`(chr = sub("^chr", "", chr), start = start - 1L)]; cr <- cr[chr %in% as.character(1:22)]
setkey(cr, chr, start, end)
ix <- foverlaps(tw, cr, nomatch = 0L)
tgt <- ix[, .(chr, start = pmax(start, i.start), end = pmin(end, i.end))][end > start]
tgt <- unique(tgt)[order(chr, start)]
tgt[, iv := .I]
cat("After calling regions:", round(sum(tgt$end - tgt$start) / 1e6, 1), "Mb\n")

# 3. Analysed genes: intervals containing >= 1 rare coding variant of an analysed gene
rc[, chr := as.character(chr)]
vpos <- rc[, .(chr, start = pos - 1L, end = pos)]; setkey(tgt, chr, start, end)
hit <- unique(foverlaps(vpos, tgt, nomatch = 0L)$iv)
tgt_g <- tgt[iv %in% hit]
cat("Analysed-gene intervals:", round(sum(tgt_g$end - tgt_g$start) / 1e6, 1), "Mb,", nrow(tgt_g), "intervals\n")

# 4. Mappability mask: drop intervals containing a low-MQ site
lm[, chr := as.character(chr)]
lpos <- lm[chr %in% as.character(1:22), .(chr, start = pos - 1L, end = pos)]; setkey(tgt_g, chr, start, end)
bad <- unique(foverlaps(lpos, tgt_g, nomatch = 0L)$iv)
callable <- tgt_g[!iv %in% bad]
cat("Low-MQ intervals removed:", length(bad), "(", round(100 * sum((tgt_g$end - tgt_g$start)[tgt_g$iv %in% bad]) / sum(tgt_g$end - tgt_g$start), 1), "% of sequence )\n")
cat("CALLABLE TARGET:", round(sum(callable$end - callable$start) / 1e6, 2), "Mb,", nrow(callable), "intervals\n")

# Variants inside the callable target
setkey(callable, chr, start, end)
rc[, `:=`(start = pos - 1L, end = pos)]
rc_c <- foverlaps(rc, callable, nomatch = 0L)[, .(varID, chr, pos, MAF, MQ, Gene, SYMBOL, Consequence, LoF, class)]
rc_c <- unique(rc_c, by = "varID")
cat("Variants in callable target:", nrow(rc_c), "\n"); print(rc_c[, .N, by = class])

fwrite(callable[, .(chr, start, end)], file.path(OUT_DIR, "r2_callable_target.bed"), sep = "\t", col.names = FALSE)
saveRDS(rc_c, file.path(OUT_DIR, "r2_rare_coding_callable.rds"))

# ---- 3. Genotypes of the Cardinal donors and own-ROH status ------------------
# Cardinal exome donors -> array IDs -> ROH data
ml <- fread(cfg$id_linkage)
setnames(ml, c("51170GSA-TOPMedr3_Jan2024release", "55273exomes_release_2024-OCT-08"), c("array_id", "exome_id"))
ml <- ml[!is.na(exome_id) & exome_id != "" & !is.na(array_id) & array_id != "", .(exome_id = strip(exome_id), array_id = as.character(array_id))]
indiv <- fread(file.path(d51, "GNH.51176.FROH.hom.indiv"))[, .(array_id = as.character(IID), FROH = KB / 3e6)]
card_ex <- unique(c(readRDS(file.path(OUT_DIR, "lof_roh_cardinal.rds"))$sampleID, readRDS(file.path(OUT_DIR, "missense_roh_cardinal.rds"))$sampleID))
donors <- unique(merge(ml[exome_id %in% card_ex], indiv, by = "array_id"), by = "exome_id")
cat("Cardinal exome donors:", length(card_ex), "| with ROH data:", nrow(donors), "\n")

# 1. Subset pgen (one pass over the callset)
writeLines(rc_c$varID, file.path(OUT_DIR, "enr_vars.txt"))
fwrite(data.table(FID = 1, IID = paste0("GNH-", donors$exome_id)), file.path(OUT_DIR, "enr_keep.txt"), sep = "\t", col.names = FALSE)
system(paste(cfg$plink2, "--memory 4000 --pfile", cfg$exome_pgen_54k, "--extract", file.path(OUT_DIR, "enr_vars.txt"),
             "--keep", file.path(OUT_DIR, "enr_keep.txt"), "--make-pgen --out", file.path(OUT_DIR, "enr_subset")))

# 2. Export in chunks, keep carriers only
alt_of <- setNames(sub("^.*_", "", rc_c$varID), rc_c$varID)
chunks <- split(rc_c$varID, ceiling(seq_along(rc_c$varID) / 20000))
obs <- vector("list", length(chunks)); t0 <- Sys.time()
for (k in seq_along(chunks)) {
  writeLines(chunks[[k]], file.path(OUT_DIR, "enr_chunk.txt"))
  system(paste(cfg$plink2, "--memory 4000 --pfile", file.path(OUT_DIR, "enr_subset"), "--extract", file.path(OUT_DIR, "enr_chunk.txt"),
               "--export A-transpose --out", file.path(OUT_DIR, "enr_chunk")), ignore.stdout = TRUE)
  tr <- fread(file.path(OUT_DIR, "enr_chunk.traw"))
  m  <- as.matrix(tr[, -(1:6)]); ids <- sub("^1_GNH-|^GNH-", "", colnames(tr)[-(1:6)])
  flip <- tr$COUNTED != alt_of[tr$SNP]; m[flip, ] <- 2 - m[flip, ]
  nz <- which(!is.na(m) & m > 0, arr.ind = TRUE)
  obs[[k]] <- data.table(varID = tr$SNP[nz[, 1]], exome_id = ids[nz[, 2]], alt_count = m[nz])
  rm(tr, m); gc(verbose = FALSE)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("\rchunk %d / %d | elapsed %.1f min | remaining ~%.1f min   ", k, length(chunks), el, el / k * (length(chunks) - k))); flush.console()
}
obs <- rbindlist(obs)

# 3. Annotate: class, MAF, zygosity, own-ROH status, FROH
obs <- merge(obs, rc_c[, .(varID, chr, pos, MAF, Gene, class)], by = "varID")
obs <- merge(obs, donors[, .(exome_id, array_id, FROH)], by = "exome_id")
obs[, zygosity := fifelse(alt_count == 2, "hom", "het")]
seg <- fread(file.path(d51, "GNH.51176.FROH.hom"), select = c("IID", "CHR", "POS1", "POS2"))
seg <- seg[as.character(IID) %in% donors$array_id, .(array_id = as.character(IID), chr = sub("^chr", "", as.character(CHR)), start = POS1, end = POS2)]
setkey(seg, array_id, chr, start, end)
q <- obs[, .(row = .I, array_id, chr = as.character(chr), start = pos, end = pos)]
in_roh <- unique(foverlaps(q, seg, by.x = c("array_id", "chr", "start", "end"), nomatch = 0L)$row)
obs[, in_roh := as.integer(.I %in% in_roh)]

n_d <- uniqueN(donors$exome_id)
af  <- obs[, .(alt_af = sum(alt_count) / (2 * n_d)), by = varID]
cat("Variants with carriers:", nrow(af), "| ALT frequency >= 0.01 (reference-minor):", af[alt_af >= 0.01, .N],
    "| >= 0.5:", af[alt_af >= 0.5, .N], "\n")

obs_r <- obs[varID %in% af[alt_af < 0.01, varID]]
cat("Observations kept:", nrow(obs_r), "of", nrow(obs), "\n")
print(dcast(obs_r[, .N, by = .(class, zygosity)], class ~ zygosity, value.var = "N"))
print(dcast(obs_r[, .(pct_in_roh = round(100 * mean(in_roh), 2)), by = .(class, zygosity)], class ~ zygosity, value.var = "pct_in_roh"))
saveRDS(obs_r, file.path(OUT_DIR, "r2_enrichment_observations.rds"))

# ---- 4. Logistic models (donor-clustered SEs) ---------------------------------
obs_r[, `:=`(class = relevel(factor(class), ref = "synonymous"), zygosity = relevel(factor(zygosity), ref = "het"),
             logMAF = log10(MAF), FROH10 = FROH * 10)]          # FROH per 0.1 for readable ORs
fit_tab <- function(f) {
  if (requireNamespace("sandwich", quietly = TRUE) && requireNamespace("lmtest", quietly = TRUE)) {
    m <- glm(f, data = obs_r, family = binomial)
    ct <- lmtest::coeftest(m, vcov = sandwich::vcovCL(m, cluster = ~ exome_id)); se_type <- "donor-clustered"
    est <- ct[, 1]; se <- ct[, 2]; p <- ct[, 4]
  } else {
    m <- lme4::glmer(update(f, . ~ . + (1 | exome_id)), data = obs_r, family = binomial, nAGQ = 0)
    cf <- summary(m)$coefficients; se_type <- "mixed model (random donor intercept)"
    est <- cf[, 1]; se <- cf[, 2]; p <- cf[, 4]
  }
  data.table(term = names(est), OR = exp(est), CI_low = exp(est - 1.96 * se), CI_high = exp(est + 1.96 * se), p = p, se_type = se_type)
}
fmt <- function(d) d[, .(term, OR = round(OR, 3), CI = sprintf("%.3f-%.3f", CI_low, CI_high),
                         p = fifelse(p < 0.001, "P < 0.001", sprintf("%.3f", p)))]

# Main model
res_main <- fit_tab(in_roh ~ class + zygosity + logMAF + FROH10)
cat("\nMain model (", res_main$se_type[1], ")\n"); print(fmt(res_main))

# Class differences within each zygosity
res_int <- fit_tab(in_roh ~ class * zygosity + logMAF + FROH10)
cat("\nInteraction model\n"); print(fmt(res_int))

saveRDS(list(main = res_main, interaction = res_int), file.path(OUT_DIR, "r2_enrichment_model.rds"))
fwrite(rbind(res_main[, model := "main"], res_int[, model := "interaction"]), file.path(OUT_DIR, "r2_enrichment_model.csv"))

# ---- 5. Observed vs. expected -------------------------------------------------
callable <- fread(file.path(OUT_DIR, "r2_callable_target.bed"), col.names = c("chr", "start", "end"))
callable[, chr := as.character(chr)]; T_len <- sum(callable$end - callable$start)

# Per-donor expectation: fraction of callable target inside own ROHs
seg <- fread(file.path(d51, "GNH.51176.FROH.hom"), select = c("IID", "CHR", "POS1", "POS2"))
seg <- seg[as.character(IID) %in% unique(obs_r$array_id),
           .(array_id = as.character(IID), chr = sub("^chr", "", as.character(CHR)), start = POS1, end = POS2)]
setkey(callable, chr, start, end)
ov <- foverlaps(seg, callable, by.x = c("chr", "start", "end"), nomatch = 0L)
ov[, bp := pmin(end, i.end) - pmax(start, i.start)]
expd <- ov[bp > 0, .(exp_target = sum(bp) / T_len), by = array_id]
don  <- unique(obs_r[, .(array_id, FROH)])
don  <- merge(don, expd, by = "array_id", all.x = TRUE)[is.na(exp_target), exp_target := 0]
cat("Donors:", nrow(don), "| mean expected (target):", signif(mean(don$exp_target), 3),
    "| mean FROH:", signif(mean(don$FROH), 3), "\n")

# Observed / expected per class x zygosity (pooled over observations)
o <- merge(obs_r, don[, .(array_id, exp_target)], by = "array_id")
oe <- o[, .(n = .N, observed_in_roh = sum(in_roh),
            exp_target = sum(exp_target), exp_FROH = sum(FROH)), by = .(class, zygosity)]
oe[, `:=`(OE_target = round(observed_in_roh / exp_target, 2), OE_FROH = round(observed_in_roh / exp_FROH, 2))]

# Per-donor test: observed vs expected proportion in ROH, paired Wilcoxon
pd <- o[, .(obs_prop = mean(in_roh), exp_target = exp_target[1]), by = .(array_id, class, zygosity)]
wt <- pd[, .(donors = .N, wilcox_p = if (.N > 5) wilcox.test(obs_prop, exp_target, paired = TRUE)$p.value else NA_real_), by = .(class, zygosity)]
oe <- merge(oe, wt, by = c("class", "zygosity"))
oe[, wilcox_p := fifelse(is.na(wilcox_p), NA_character_, fifelse(wilcox_p < 0.001, "P < 0.001", sprintf("%.3f", wilcox_p)))]
print(oe[order(zygosity, class), .(class, zygosity, n, observed_in_roh, OE_target, OE_FROH, donors, wilcox_p)])

fwrite(oe, file.path(OUT_DIR, "r2_enrichment_OE_callable.csv"))
saveRDS(list(donors = don, oe = oe, target_Mb = T_len / 1e6), file.path(OUT_DIR, "r2_enrichment_OE_callable.rds"))

# ---- 6. Homozygous genotypes: model and counts by MAF bin ----------------------
hom <- obs_r[zygosity == "hom"]
m_hom <- glm(in_roh ~ class + logMAF + FROH10, data = hom, family = binomial)
ct <- lmtest::coeftest(m_hom, vcov = sandwich::vcovCL(m_hom, cluster = ~ exome_id))
print(data.table(term = rownames(ct), OR = round(exp(ct[, 1]), 3),
                 CI = sprintf("%.3f-%.3f", exp(ct[, 1] - 1.96 * ct[, 2]), exp(ct[, 1] + 1.96 * ct[, 2])),
                 p = fifelse(ct[, 4] < 0.001, "P < 0.001", sprintf("%.3f", ct[, 4]))))

hom[, maf_bin := cut(MAF, c(0, 1e-4, 1e-3, 1e-2), labels = c("<0.0001", "0.0001-0.001", "0.001-0.01"))]
mb <- hom[, .(hom_genotypes = .N, in_roh = sum(in_roh), pct_in_roh = round(100 * mean(in_roh), 1)), by = .(maf_bin, class)][order(maf_bin, class)]
print(mb); fwrite(mb, file.path(OUT_DIR, "r2_enrichment_hom_by_MAF.csv"))
