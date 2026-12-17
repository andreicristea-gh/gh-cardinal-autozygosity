# =============================================================================
# Candidate variants: LD with nearby GWAS lead variants, allele frequencies
# vs. gnomAD, zygosity and ROH status of carriers
#
# Thesis: Chapter IV, 4.3.4; Supplementary Tables S.5 and S.6
#
# LD between rare exome variants and GWAS lead SNPs (imputed array data) is
# estimated per ancestry from 3x3 genotype tables (EM for double
# heterozygotes); D' CI from 1,000 multinomial bootstrap samples.
#
# Requires 12_candidates_and_discovery.R.
# Inputs : cfg$exome_pgen_54k (with VEP CSQ in the .pvar), cfg$imputed_pgen_51k,
#          cfg$id_linkage, cfg$exome_population_pca_54k,
#          OUT_DIR/r2_ch4_candidates_rowvariant.rds, r2_ch4_rowvariant_carriers_GH.rds,
#          r2_ehr_discovery_pairs.rds, lof_roh_cardinal.rds, missense_roh_cardinal.rds
# Outputs: OUT_DIR/r2_LD_rare_vs_GWAS_leads.csv/.rds,
#          r2_TableS5_freq_zygosity.csv, r2_freq_zygosity_all_tested_variants.csv,
#          r2_TableS6_GWAS_LD_zygosity.csv
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
})

strip <- function(x) sub("^GNH-", "", as.character(x))
exome <- cfg$exome_pgen_54k
imp   <- cfg$imputed_pgen_51k

rare <- data.table(gene = c("MGRN1", "SART3", "MACF1", "MACF1", "SYNE2"),
                   varID = c("chr16_4683252_C_T", "chr12_108526164_T_C", "chr1_39333865_C_T", "chr1_39385666_A_C", "chr14_64098147_GT_G"))
leads <- data.table(gene = c("MGRN1","MGRN1","SART3","SART3","MACF1","MACF1","SYNE2","SYNE2"),
                    rsid = c("rs28577186","rs12598836","rs3764002","rs4964656","rs72663520","rs3768321","rs1152578","rs915057"),
                    chr  = c(16,16,12,12,1,1,14,14),
                    pos  = c(4438190,4484481,108224853,108200292,39537738,39570256,64230319,64219489))

# Linkage exome <-> array, ancestry from exome PCA
ml <- fread(cfg$id_linkage)
setnames(ml, c("51170GSA-TOPMedr3_Jan2024release", "55273exomes_release_2024-OCT-08"), c("array_id", "exome_id"))
ml <- ml[!is.na(exome_id) & exome_id != "" & !is.na(array_id) & array_id != "", .(exome_id = strip(exome_id), array_id = as.character(array_id))]
anc <- fread(cfg$exome_population_pca_54k)[
  , .(exome_id = strip(BroadInstituteID), ancestry = PCAexome_assigned_population)]

# 1. Rare variants from the exome callset
writeLines(rare$varID, file.path(OUT_DIR, "ld_rare.txt"))
system(paste(cfg$plink2, "--memory 4000 --pfile", exome, "--extract", file.path(OUT_DIR, "ld_rare.txt"),
             "--export A-transpose --out", file.path(OUT_DIR, "ld_rare")), ignore.stdout = TRUE)

# 2. Lead variants from the imputed array data (by position)
fwrite(leads[, .(chr, pos, pos, rsid)], file.path(OUT_DIR, "ld_leads.bed"), sep = "\t", col.names = FALSE)
system(paste(cfg$plink2, "--memory 4000 --pfile", imp, "--extract bed1", file.path(OUT_DIR, "ld_leads.bed"),
             "--export A-transpose --out", file.path(OUT_DIR, "ld_leads")), ignore.stdout = TRUE)

tr_r <- fread(file.path(OUT_DIR, "ld_rare.traw")); tr_l <- fread(file.path(OUT_DIR, "ld_leads.traw"))
cat("Rare variants found:", nrow(tr_r), "of", nrow(rare), "| lead positions found:", nrow(tr_l), "of", nrow(leads), "\n")

# ---- Genotype matrices: rare = ALT count (exome), lead = ALT count (imputed, rounded) ----
gR <- as.matrix(tr_r[, -(1:6)]); colnames(gR) <- sub("^1_GNH-|^GNH-", "", colnames(tr_r)[-(1:6)])
flipR <- tr_r$COUNTED != sub("^.*_", "", tr_r$SNP); gR[flipR, ] <- 2 - gR[flipR, ]; rownames(gR) <- tr_r$SNP
gL <- as.matrix(tr_l[, -(1:6)]); colnames(gL) <- sub("^1_", "", colnames(tr_l)[-(1:6)])
gL <- round(gL); flipL <- tr_l$COUNTED != tr_l$ALT; gL[flipL, ] <- 2 - gL[flipL, ]
rownames(gL) <- leads$rsid[match(tr_l$POS, leads$pos)]

# People with both: exome ID -> array ID, ancestry
ppl <- merge(ml[exome_id %in% colnames(gR) & array_id %in% colnames(gL)], anc, by = "exome_id")
ppl <- unique(ppl[ancestry %in% c("bangladeshi", "pakistani")], by = "exome_id")
cat("People with exome + imputed data:", nrow(ppl), "| by ancestry:", paste(names(table(ppl$ancestry)), table(ppl$ancestry), collapse = ", "), "\n")

# ---- Two-locus LD from a 3x3 genotype count table (EM for double heterozygotes) ----

ld_em <- function(tab) {
  n <- sum(tab); if (n == 0) return(c(NA, NA, NA, NA, NA, NA))
  pA <- sum(tab * matrix(0:2, 3, 3)) / (2 * n); pB <- sum(tab * matrix(0:2, 3, 3, byrow = TRUE)) / (2 * n)
  if (pA %in% c(0, 1) || pB %in% c(0, 1)) return(c(pA, pB, NA, NA, NA, NA))
  h <- c(AB = 0, Ab = 0, aB = 0, ab = 0)
  for (i in 0:2) for (j in 0:2) { k <- tab[i + 1, j + 1]; if (k == 0 || (i == 1 && j == 1)) next
  a <- c(rep(1, i), rep(0, 2 - i)); b <- c(rep(1, j), rep(0, 2 - j))
  for (m in 1:2) { key <- paste0(ifelse(a[m] == 1, "A", "a"), ifelse(b[m] == 1, "B", "b")); h[key] <- h[key] + k } }
  dh <- tab[2, 2]; f <- h / sum(h)
  if (dh > 0) {
    f <- (h + 0.5) / sum(h + 0.5)
    for (it in 1:500) {
      num <- f["AB"] * f["ab"]; den <- num + f["Ab"] * f["aB"]
      w <- if (den > 0) num / den else 0.5
      hh <- h + dh * c(w, 1 - w, 1 - w, w); fn <- hh / sum(hh)
      if (max(abs(fn - f)) < 1e-10) { f <- fn; break }; f <- fn }
  }
  D <- unname(f["AB"] - pA * pB)
  Dmax <- if (D >= 0) min(pA * (1 - pB), (1 - pA) * pB) else min(pA * pB, (1 - pA) * (1 - pB))
  den <- pA * (1 - pA) * pB * (1 - pB)
  r2max <- max(min(pA * (1 - pB), (1 - pA) * pB), min(pA * pB, (1 - pA) * (1 - pB)))^2 / den
  c(pA, pB, D, D / Dmax, D^2 / den, r2max)
}
set.seed(20261204)
res_ld <- list()
for (k in seq_len(nrow(rare))) for (L in leads[gene == rare$gene[k] & rsid %in% rownames(gL), rsid]) {
  for (a in c("bangladeshi", "pakistani")) {
    p  <- ppl[ancestry == a]
    xa <- gR[rare$varID[k], p$exome_id]; xb <- gL[L, p$array_id]; ok <- !is.na(xa) & !is.na(xb)
    tab <- table(factor(xa[ok], 0:2), factor(xb[ok], 0:2)); tab <- matrix(tab, 3, 3)
    est <- ld_em(tab)
    bs  <- replicate(1000, ld_em(matrix(rmultinom(1, sum(tab), tab / sum(tab)), 3, 3))[4])
    inf_alt <- tab[2, 3] + 2 * tab[3, 3] + tab[3, 2]            # rare copies certainly on lead ALT (het-hom, hom-hom, hom-het)
    inf_ref <- tab[2, 1] + 2 * tab[3, 1] + tab[3, 2]            # rare copies certainly on lead REF
    res_ld[[length(res_ld) + 1]] <- data.table(gene = rare$gene[k], rare = rare$varID[k], lead = L, ancestry = a,
                                               n = sum(tab), carriers = sum(tab[2:3, ]), rare_AF = est[1], lead_ALT_AF = est[2],
                                               r2 = est[5], r2_max = est[6], Dprime = est[4],
                                               Dp_CI_low = quantile(bs, 0.025, na.rm = TRUE), Dp_CI_high = quantile(bs, 0.975, na.rm = TRUE),
                                               double_hets = tab[2, 2], informative_on_leadALT = tab[2, 3] + 2 * tab[3, 3], informative_on_leadREF = tab[2, 1] + 2 * tab[3, 1])
  }
}
res_ld <- rbindlist(res_ld)
fwrite(res_ld, file.path(OUT_DIR, "r2_LD_rare_vs_GWAS_leads.csv")); saveRDS(res_ld, file.path(OUT_DIR, "r2_LD_rare_vs_GWAS_leads.rds"))
print(res_ld[, .(gene, lead, ancestry, n, carriers, rare_AF = signif(rare_AF, 2), lead_ALT_AF = round(lead_ALT_AF, 3),
                 r2 = signif(r2, 2), r2_max = signif(r2_max, 2), Dprime = round(Dprime, 2),
                 CI = sprintf("%.2f to %.2f", Dp_CI_low, Dp_CI_high), double_hets,
                 on_ALT = informative_on_leadALT, on_REF = informative_on_leadREF)], nrows = 40)

# ---- Carriers of the analysed variants -------------------------------------
lof <- as.data.table(readRDS(file.path(OUT_DIR, "lof_roh_cardinal.rds")))
mis <- as.data.table(readRDS(file.path(OUT_DIR, "missense_roh_cardinal.rds")))
cat("pLoF carriers:", uniqueN(lof$sampleID), "| missense carriers:", uniqueN(mis$sampleID),
    "| either:", uniqueN(c(lof$sampleID, mis$sampleID)), "\n")
cat("pLoF carriers without ROH data:", uniqueN(lof[is.na(roh_status) | roh_status == "", sampleID]), "\n")
print(lof[, .N, by = roh_status])
cat("pLoF carriers with no array ROH data:", uniqueN(lof[roh_status == "not assessable: no array ROH data", sampleID]), "\n")

# ---- Table S.5: G&H vs gnomAD frequency and zygosity ------------------------
ex   <- cfg$exome_pgen_54k
cand <- as.data.table(readRDS(file.path(OUT_DIR, "r2_ch4_candidates_rowvariant.rds")))
cand[, c("chr", "pos", "ref", "alt") := tstrsplit(varID, "_")]

# G&H allele frequency (54k exomes)
fwrite(unique(cand[, .(chr, pos, pos)]), file.path(OUT_DIR, "s5_pos.bed"), sep = "\t", col.names = FALSE)
system(paste(cfg$plink2, "--memory 4000 --pfile", ex, "--extract bed1", file.path(OUT_DIR, "s5_pos.bed"),
             "--set-all-var-ids 'chr@_#_$r_$a' --new-id-max-allele-len 500 missing --freq",
             "--out", file.path(OUT_DIR, "s5_freq")), ignore.stdout = TRUE)
fr <- fread(file.path(OUT_DIR, "s5_freq.afreq"))[, .(varID = sub("^chrchr", "chr", ID), GH_AF = ALT_FREQS, GH_alleles = OBS_CT)]

# gnomAD frequencies from VEP (canonical transcript)
pv <- paste0(ex, ".pvar")
csq_hdr <- system(paste0("grep -m1 '##INFO=<ID=CSQ' ", pv), intern = TRUE)
fld <- strsplit(sub('.*Format: ([^"]+)".*', "\\1", csq_hdr), "\\|")[[1]]   # CSQ field names
writeLines(c(paste0(cand$chr, ":", cand$pos), paste0(sub("^chr", "", cand$chr), ":", cand$pos)), file.path(OUT_DIR, "s5_keys.txt"))
rows <- system(paste0("awk -F'\\t' 'NR==FNR{a[$1]=1;next} !/^#/ && (($1\":\"$2) in a)' ",
                      file.path(OUT_DIR, "s5_keys.txt"), " ", pv), intern = TRUE)
gcols <- c("gnomADe_AF", "gnomADe_SAS_AF", "gnomADe_NFE_AF")
gn <- rbindlist(lapply(rows, function(r) {
  x <- strsplit(r, "\t")[[1]]; csq <- sub(".*CSQ=([^;]+).*", "\\1", x[length(x)])
  a <- rbindlist(lapply(strsplit(csq, ",")[[1]], function(t) as.list(setNames(strsplit(t, "\\|")[[1]][seq_along(fld)], fld))), fill = TRUE)
  a <- a[CANONICAL == "YES"][1]
  data.table(varID = paste(paste0("chr", sub("^chr", "", x[1])), x[2], x[4], x[5], sep = "_"), a[, ..gcols])
}), fill = TRUE)
gn[, (gcols) := lapply(.SD, function(v) suppressWarnings(as.numeric(v))), .SDcols = gcols]

# zygosity by cohort
z <- readRDS(file.path(OUT_DIR, "r2_ch4_rowvariant_carriers_GH.rds"))
zy <- dcast(as.data.table(z)[, .N, by = .(varID, cohort, zygosity)], varID ~ cohort + zygosity, value.var = "N", fill = 0)

s5 <- Reduce(function(a, b) merge(a, b, by = "varID", all.x = TRUE),
             list(unique(cand[, .(varID, SYMBOL, type, pLI)]), fr, unique(gn, by = "varID"), zy))
s5[, `:=`(ratio_vs_SAS = fifelse(gnomADe_SAS_AF > 0, GH_AF / gnomADe_SAS_AF, NA_real_),
          ratio_vs_NFE = fifelse(gnomADe_NFE_AF > 0, GH_AF / gnomADe_NFE_AF, NA_real_),
          absent_gnomAD = is.na(gnomADe_AF) | gnomADe_AF == 0,
          absent_NFE = is.na(gnomADe_NFE_AF) | gnomADe_NFE_AF == 0)]
cat("S.5 variants:", nrow(s5), "| absent from gnomAD:", sum(s5$absent_gnomAD), "| absent in NFE:", sum(s5$absent_NFE),
    "| median G&H/SAS ratio:", round(median(s5$ratio_vs_SAS, na.rm = TRUE), 2), "\n")
print(s5[, .N, by = type])
fwrite(s5, file.path(OUT_DIR, "r2_freq_zygosity_all_tested_variants.csv"))   # full version, kept
s5c <- s5[varID %in% unique(z$varID)]
cat("S.5 candidates:", nrow(s5c), "| absent from gnomAD:", sum(s5c$absent_gnomAD), "| absent in NFE:", sum(s5c$absent_NFE),
    "| median G&H/SAS ratio:", round(median(s5c$ratio_vs_SAS, na.rm = TRUE), 2),
    "| G&H > 2x SAS:", sum(s5c$ratio_vs_SAS > 2, na.rm = TRUE), "\n")
print(s5c[, .N, by = type])
fwrite(s5c, file.path(OUT_DIR, "r2_TableS5_freq_zygosity.csv"))

# ---- Table S.6: GWAS context and LD, with zygosity ----------------------------
ld <- fread(file.path(OUT_DIR, "r2_LD_rare_vs_GWAS_leads.csv"))
s6 <- merge(ld, zy, by.x = "rare", by.y = "varID", all.x = TRUE)
cat("S.6 rows:", nrow(s6), "| with zygosity:", sum(!is.na(s6[[names(zy)[2]]])), "\n")
fwrite(s6, file.path(OUT_DIR, "r2_TableS6_GWAS_LD_zygosity.csv"))

# ---- Per-carrier ROH status in Tables S.5 and S.6 ---------------------------
stopifnot(all(c("varID", "sampleID", "roh_status") %in% names(lof)), all(c("varID", "sampleID", "roh_status") %in% names(mis)))
rs <- unique(rbind(lof[, .(varID, sampleID, roh_status)], mis[, .(varID, sampleID, roh_status)]))
rs[, roh3 := fcase(roh_status == "in ROH", "ROH_in", roh_status == "outside ROH", "ROH_outside", default = "ROH_not_assessable")]
rw <- dcast(rs[, .N, by = .(varID, roh3)], varID ~ roh3, value.var = "N", fill = 0)
why <- rs[roh3 == "ROH_not_assessable", .(ROH_not_assessable_reason = paste(sort(unique(sub("not assessable: ", "", roh_status))), collapse = "; ")), by = varID]
rw <- merge(rw, why, by = "varID", all.x = TRUE)
rcols <- intersect(c("ROH_in", "ROH_outside", "ROH_not_assessable"), names(rw))

s5c <- merge(s5c[, setdiff(names(s5c), c(rcols, "ROH_not_assessable_reason")), with = FALSE], rw, by = "varID", all.x = TRUE)
s5c[, (rcols) := lapply(.SD, function(v) fifelse(is.na(v), 0L, as.integer(v))), .SDcols = rcols]

# check: ROH counts should equal Cardinal carriers (het + hom)
ccols <- grep("^Cardinal_", names(s5c), value = TRUE); print(ccols)
s5c[, n_card := rowSums(.SD), .SDcols = ccols]; s5c[, n_roh := rowSums(.SD), .SDcols = rcols]
cat("Variants where ROH counts != Cardinal carriers:", s5c[n_card != n_roh, .N], "\n")
print(s5c[n_card != n_roh, .(varID, SYMBOL, n_card, n_roh)])
s5c[, c("n_card", "n_roh") := NULL]
cat("Totals across candidates:", paste(rcols, colSums(s5c[, ..rcols]), collapse = " | "), "\n")
fwrite(s5c, file.path(OUT_DIR, "r2_TableS5_freq_zygosity.csv"))

s6 <- merge(s6[, setdiff(names(s6), c(rcols, "ROH_not_assessable_reason")), with = FALSE], rw, by.x = "rare", by.y = "varID", all.x = TRUE)
fwrite(s6, file.path(OUT_DIR, "r2_TableS6_GWAS_LD_zygosity.csv"))

# NCOR1 and MIDEAS
dp <- readRDS(file.path(OUT_DIR, "r2_ehr_discovery_pairs.rds"))
show <- c("varID", "SYMBOL", "type", grep("ardinal_", names(s5c), value = TRUE), rcols, "ROH_not_assessable_reason")
print(s5c[SYMBOL %in% c("NCOR1", "MIDEAS"), ..show])
print(s6[gene %in% c("NCOR1", "MIDEAS"), c("gene", "rare", "lead", "carriers", rcols), with = FALSE])
print(dp[SYMBOL %in% c("NCOR1", "MIDEAS"), .(varID, SYMBOL, phenotype, n_carriers)][, .(n_carriers = unique(n_carriers)), by = .(varID, SYMBOL)])
