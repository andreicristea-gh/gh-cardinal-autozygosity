# =============================================================================
# Candidate variants (pLI = 1) and EHR discovery in Cardinal carriers
#
# Thesis: Chapter IV, 4.2.2-4.2.3; Chapter III summary table (Table S.10)
#
# 1. Significant single-variant results (main model) summarised per variant;
#    variants in genes with gnomAD pLI = 1 are the Chapter IV candidates.
# 2. Carriers of the candidates among all Genes & Health exomes.
# 3. Discovery: for each candidate with >= 2 Cardinal carriers with health
#    records (pLoF any genotype, missense hom/hemi), phenotypes present in >= 2
#    and in more than half of the carriers (at most the 4 most frequent) are
#    tested against the other Cardinal donors (one-sided Fisher test).
# 4. Selection-aware permutation null: B = 10,000 random donor groups of the
#    same size go through the same selection; empirical P = (1 + #null <= p) / (B + 1).
# 5. Summary of the revised Chapter III results (Supplementary Table S.10).
#
# Requires 08-10.
# Inputs : cfg$gnomad_constraint, cfg$exome_pgen_54k,
#          OUT_DIR/r2_ehr_phenotypes_clean.rds (Cardinal donors x phenotypes, 0/1/NA;
#          prepared in the TRE, see README)
# Outputs: OUT_DIR/r2_ch4_candidates_rowvariant.rds, r2_ch4_rowvariant_carriers_GH.rds,
#          r2_ehr_discovery_pairs.rds, r2_ehr_permutation_null_minp.rds,
#          r2_1.10_old_vs_new.rds, r2_1.10_missense_convergent_direction.rds
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

source("R/utils.R")
res_rowplof <- readRDS(file.path(OUT_DIR, "r2_lof_results_rowperplof_ROHcorrected.rds"))
res_rowmis  <- readRDS(file.path(OUT_DIR, "r2_mis_results_rowpervariant_ROHcorrected.rds"))
lofc <- readRDS(file.path(OUT_DIR, "lof_roh_cardinal.rds"))
misc <- readRDS(file.path(OUT_DIR, "missense_roh_cardinal.rds"))
cp_clean <- readRDS(file.path(OUT_DIR, "r2_ehr_phenotypes_clean.rds"))
gnomad_min_pli <- load_gnomad_pli(cfg$gnomad_constraint)

# ---- 1. Significant variants and pLI -----------------------------------------
pli  <- as.data.table(gnomad_min_pli)[, .(Gene = gene_id, pLI = lof.pLI)][, .(pLI = max(pLI, na.rm = TRUE)), by = Gene]

summ <- function(res, type) res %>% filter(significant) %>%
  group_by(varID, Gene, SYMBOL) %>%
  summarise(direction = paste(sort(unique(ifelse(carrier_beta < 0, "down", "up"))), collapse = "/"),
            top_cell_type = cell_type[which.max(abs(carrier_beta))],
            top_beta = carrier_beta[which.max(abs(carrier_beta))],
            min_adj_p = min(adj_p_value), n_sig_cell_types = n_distinct(cell_type), .groups = "drop") %>%
  mutate(type = type)
c_rv <- bind_rows(summ(res_rowplof, "pLoF"), summ(res_rowmis, "missense")) %>%
  left_join(pli, by = "Gene") %>% mutate(pLI1 = !is.na(pLI) & pLI >= 0.999)
cat("Significant variants:", nrow(c_rv), "| with pLI = 1:", sum(c_rv$pLI1), "\n")

# ---- 2. Carriers across all Genes & Health exomes ---------------------------
v <- c_rv$varID[c_rv$pLI1]
writeLines(v, file.path(OUT_DIR, "ch4rv_vars.txt"))
system(paste(cfg$plink2, "--memory 4000 --pfile", cfg$exome_pgen_54k, "--extract", file.path(OUT_DIR, "ch4rv_vars.txt"),
             "--export A-transpose --out", file.path(OUT_DIR, "ch4rv_gt_all")))
tr   <- fread(file.path(OUT_DIR, "ch4rv_gt_all.traw"))
m    <- as.matrix(tr[, -(1:6)]); ids <- sub("^1_GNH-|^GNH-", "", colnames(tr)[-(1:6)])
flip <- tr$COUNTED != sub("^.*_", "", tr$SNP)
m[flip, ] <- 2 - m[flip, ]                                   # ALT allele count
psam <- fread(paste0(cfg$exome_pgen_54k, ".psam"))[, .(sampleID = sub("^GNH-", "", IID), sex = SEX)]
sex  <- psam$sex[match(ids, psam$sampleID)]
card_ids <- unique(c(lofc$sampleID, misc$sampleID))

car_all <- rbindlist(lapply(seq_len(nrow(m)), function(i) {
  k <- which(m[i, ] > 0); if (!length(k)) return(NULL)
  isX <- grepl("^chrX|^X", tr$SNP[i])
  data.table(varID = tr$SNP[i], sampleID = ids[k], alt_count = m[i, k],
             zygosity = fifelse(m[i, k] == 2 & isX & sex[k] == 1, "hemi", fifelse(m[i, k] == 2, "hom", "het")),
             cohort = fifelse(ids[k] %in% card_ids, "Cardinal", "non-Cardinal"))
}))
saveRDS(car_all, file.path(OUT_DIR, "r2_ch4_rowvariant_carriers_GH.rds"))
rm(m, tr); gc()

# counts and ">= 2 carriers" flag
cc <- car_all[, .(n_carriers_GH = .N, n_hom_GH = sum(zygosity %in% c("hom", "hemi")),
                  n_carriers_Cardinal = sum(cohort == "Cardinal"), n_carriers_nonCardinal = sum(cohort == "non-Cardinal")), by = varID]
c_rv <- c_rv %>% left_join(cc, by = "varID") %>% mutate(ge2_carriers = !is.na(n_carriers_GH) & n_carriers_GH >= 2)
saveRDS(c_rv, file.path(OUT_DIR, "r2_ch4_candidates_rowvariant.rds"))

print(c_rv %>% count(type, pLI1, ge2_carriers))
print(c_rv %>% filter(pLI1) %>% arrange(type, min_adj_p) %>%
        select(type, SYMBOL, direction, n_carriers_GH, n_hom_GH, n_carriers_Cardinal, top_cell_type, top_beta, min_adj_p), n = 40)

# Thesis prioritised genes: still selected?
prio <- c("NUMA1", "DCTN1", "BRD8", "NCOR1", "MYCBP2", "PCNX1", "MIDEAS", "CUX1", "FNBP4", "RALGAPA1", "TSHZ2", "ACIN1")
print(c_rv %>% filter(SYMBOL %in% prio) %>% select(type, SYMBOL, varID, direction, pLI1, n_carriers_GH, top_cell_type, min_adj_p))

# ---- 3. Discovery in Cardinal carriers with health records -----------------
c_rv     <- as.data.table(readRDS(file.path(OUT_DIR, "r2_ch4_candidates_rowvariant.rds")))[pLI1 == TRUE]
car_all  <- readRDS(file.path(OUT_DIR, "r2_ch4_rowvariant_carriers_GH.rds"))
car_all  <- merge(car_all, c_rv[, .(varID, type, SYMBOL, Gene)], by = "varID")
ph       <- setdiff(names(cp_clean), c("sampleID", "sex"))

card_ex <- unique(c(lofc$sampleID, misc$sampleID))
card_ex <- intersect(card_ex[grepl("^[0-9]+$", card_ex)], cp_clean$sampleID)
P <- as.matrix(cp_clean[match(card_ex, sampleID), ..ph]); rownames(P) <- card_ex
cat("Cardinal donors with health records:", nrow(P), "| phenotypes:", ncol(P), "\n")

# Discovery carriers: pLoF any genotype; missense hom/hemi
disc <- car_all[cohort == "Cardinal" & sampleID %in% card_ex &
                  (type == "pLoF" | zygosity %in% c("hom", "hemi"))]

pairs <- rbindlist(lapply(split(disc, disc$varID), function(x) {
  k <- unique(x$sampleID); if (length(k) < 2) return(NULL)
  Pk  <- P[k, , drop = FALSE]
  aff <- colSums(Pk, na.rm = TRUE); nk <- colSums(!is.na(Pk))          # affected / evaluable carriers
  sel <- which(aff >= 2 & aff > nk / 2); if (!length(sel)) return(NULL)
  sel <- head(sel[order(-aff[sel])], 4)                                # at most 4 most frequent
  Pn  <- P[setdiff(rownames(P), k), names(sel), drop = FALSE]
  an  <- colSums(Pn, na.rm = TRUE); nn <- colSums(!is.na(Pn))
  rbindlist(lapply(names(sel), function(p) {
    ft <- fisher.test(matrix(c(aff[p], nk[p] - aff[p], an[p], nn[p] - an[p]), 2), alternative = "greater")
    data.table(varID = x$varID[1], type = x$type[1], SYMBOL = x$SYMBOL[1], Gene = x$Gene[1], phenotype = p,
               n_carriers = nk[p], n_car_affected = aff[p], n_noncarriers = nn[p], n_noncar_affected = an[p],
               prevalence_noncar = an[p] / nn[p], OR = unname(ft$estimate), p = ft$p.value)
  }))
}))
pairs[, p_BH := p.adjust(p, "BH"), by = type]
pairs[, p_show := fifelse(p < 0.001, "P < 0.001", sprintf("%.3f", p))]
saveRDS(pairs, file.path(OUT_DIR, "r2_ehr_discovery_pairs.rds"))

cat("Variants with >= 2 Cardinal carriers (with EHR):", uniqueN(disc[, .N, by = varID][N >= 2, varID]), "\n")
cat("Variants with >= 1 selected phenotype:", uniqueN(pairs$varID), "| pairs tested:", nrow(pairs), "\n")
print(pairs[, .(pairs = .N, nominal = sum(p < 0.05), BH = sum(p_BH < 0.05)), by = type])
print(pairs[order(p)][1:30, .(type, SYMBOL, phenotype, n_carriers, n_car_affected,
                              prev_noncar = round(prevalence_noncar, 3), OR = round(OR, 1), p_show, p_BH = signif(p_BH, 2))])

# ---- 4. Selection-aware permutation null -----------------------------------
set.seed(20261203)
B <- 10000

# Totals among Cardinal donors with EHR (per phenotype: affected, evaluable)
tot_aff <- colSums(P, na.rm = TRUE); tot_n <- colSums(!is.na(P))
pfun <- function(a, nk, A, N) phyper(a - 1, A, N - A, nk, lower.tail = FALSE)   # = one-sided Fisher

# Check against fisher.test on the observed pairs
pairs[, p_hyper := pfun(n_car_affected, n_carriers, n_car_affected + n_noncar_affected, n_carriers + n_noncarriers)]
cat("Max difference phyper vs fisher.test:", signif(max(abs(pairs$p_hyper - pairs$p)), 3), "\n")

# Null distribution of the minimum selected p-value, per carrier-group size
n_by_var <- disc[, .(n_group = uniqueN(sampleID)), by = varID]
sizes <- sort(unique(n_by_var[n_group >= 2, n_group]))
null_minp <- list(); t0 <- Sys.time()
for (s in sizes) {
  mp <- numeric(B)
  for (b in seq_len(B)) {
    Pk  <- P[sample.int(nrow(P), s), , drop = FALSE]
    aff <- colSums(Pk, na.rm = TRUE); nk <- colSums(!is.na(Pk))
    sel <- which(aff >= 2 & aff > nk / 2)
    if (!length(sel)) { mp[b] <- 1; next }
    sel <- head(sel[order(-aff[sel])], 4)
    mp[b] <- min(pfun(aff[sel], nk[sel], tot_aff[sel], tot_n[sel]))
  }
  null_minp[[as.character(s)]] <- mp
  cat(sprintf("\rgroup size %d done (%d/%d) | elapsed %.1f min   ", s, which(sizes == s), length(sizes),
              as.numeric(difftime(Sys.time(), t0, units = "mins")))); flush.console()
}
saveRDS(null_minp, file.path(OUT_DIR, "r2_ehr_permutation_null_minp.rds"))

# Empirical p-values (selection-aware), BH within variant type
pairs <- merge(pairs, n_by_var, by = "varID")
pairs[, p_emp := mapply(function(p, s) (1 + sum(null_minp[[as.character(s)]] <= p)) / (B + 1), p, n_group)]
pairs[, p_emp_BH := p.adjust(p_emp, "BH"), by = type]
pairs[, p_emp_show := fifelse(p_emp < 0.001, "P < 0.001", sprintf("%.3f", p_emp))]
saveRDS(pairs, file.path(OUT_DIR, "r2_ehr_discovery_pairs.rds"))

cat("\n"); print(pairs[, .(pairs = .N, nominal = sum(p < 0.05), empirical = sum(p_emp < 0.05), empirical_BH = sum(p_emp_BH < 0.05)), by = type])
print(pairs[order(p_emp)][1:20, .(type, SYMBOL, phenotype, n_group, n_car_affected,
                                  prev_noncar = round(prevalence_noncar, 3), p_show, p_emp_show, p_emp_BH = signif(p_emp_BH, 2))])

# ---- 5. Revised Chapter III results vs. the original thesis run (Table S.10) ----
L1 <- as.data.table(readRDS(file.path(OUT_DIR, "r2_lof_results_rowperplof_ROHcorrected.rds")))
M1 <- as.data.table(readRDS(file.path(OUT_DIR, "r2_mis_results_rowpervariant_ROHcorrected.rds")))
B1 <- as.data.table(readRDS(file.path(OUT_DIR, "r2_burden_results_new.rds")))
sym <- unique(rbind(L1[, .(Gene, SYMBOL)], M1[, .(Gene, SYMBOL)]), by = "Gene")
B1 <- merge(B1, sym, by = "Gene", all.x = TRUE)
B1[, class := fifelse(grepl("^pLoF", annotation), "pLoF", "missense")]

Ls <- L1[significant == TRUE & carrier_beta < 0]; Ms <- M1[significant == TRUE]
roh_v <- Ls[, .(in_roh = any(roh_status == "in ROH")), by = varID]
Bs <- B1[significant == TRUE]

# convergent: (a) any cell type, (b) same cell type; same direction required
sv <- rbind(Ls[, .(SYMBOL, ct = cell_type, class = "pLoF", dir = sign(carrier_beta))],
            Ms[, .(SYMBOL, ct = cell_type, class = "missense", dir = sign(carrier_beta))])
bv <- Bs[, .(SYMBOL, ct = celltype, class, dir = sign(beta))]
conv_any  <- unique(merge(unique(sv[, .(SYMBOL, class, dir)]), unique(bv[, .(SYMBOL, class, dir)]), by = c("SYMBOL", "class", "dir"))[, .(SYMBOL, class)])
conv_same <- unique(merge(unique(sv), unique(bv), by = c("SYMBOL", "ct", "class", "dir"))[, .(SYMBOL, class)])
cat("Convergent (any cell type):", uniqueN(conv_any$SYMBOL), "| pLoF", conv_any[class == "pLoF", uniqueN(SYMBOL)], "missense", conv_any[class == "missense", uniqueN(SYMBOL)], "\n")
cat("Convergent (same cell type):", uniqueN(conv_same$SYMBOL), "| pLoF", conv_same[class == "pLoF", uniqueN(SYMBOL)], "missense", conv_same[class == "missense", uniqueN(SYMBOL)], "\n")

old29 <- c("RECQL","CPNE3","BLVRB","PARP4","LONRF2","DDX58","ACSL6","SLCO3A1","ELMO2","CD36","MYOF","PTTG3P","C7orf31",
           "DDX60L","NLRX1","GBP4","BRPF3","TRAT1","MNDA","ERAP1","KLHDC7B","GIMAP8","PPBP","RAB27A","TXNDC5","LILRB4","TRIM58","HBM","GSTM5")
for (nm in c("conv_any", "conv_same")) {
  new <- unique(get(nm)$SYMBOL)
  cat("\n", nm, "| kept:", paste(sort(intersect(old29, new)), collapse = ", "),
      "\n  lost:", paste(sort(setdiff(old29, new)), collapse = ", "),
      "\n  new:", paste(sort(setdiff(new, old29)), collapse = ", "), "\n")
}

# why lost genes dropped out (still significant in either analysis?)
lost <- setdiff(old29, unique(conv_any$SYMBOL))
print(data.table(gene = lost, single_variant_sig = lost %in% Ls$SYMBOL, burden_pLoF_sig = lost %in% Bs[class == "pLoF", SYMBOL],
                 tested_single = lost %in% L1$SYMBOL, tested_burden = lost %in% B1$SYMBOL))

# summary rows for the comparison table
rev <- data.table(
  metric = c("Significant pLoF variants", "Genes (pLoF)", "Significant pLoF variants in ROH", "Significant missense variants",
             "Genes (missense)", "Missense up / down (%)", "Significant burden gene-cell type pairs (pLoF)",
             "Significant burden gene-cell type pairs (missense)", "Top pLoF burden cell types"),
  revised = c(uniqueN(Ls$varID), uniqueN(Ls$SYMBOL),
              sprintf("%d (%.1f%%)", roh_v[in_roh == TRUE, .N], 100 * roh_v[, mean(in_roh)]),
              uniqueN(Ms$varID), uniqueN(Ms$SYMBOL),
              { d <- Ms[, .(up = mean(carrier_beta) > 0), by = varID]; sprintf("%.1f / %.1f", 100 * mean(d$up), 100 * mean(!d$up)) },
              nrow(unique(Bs[class == "pLoF", .(Gene, celltype)])), nrow(unique(Bs[class == "missense", .(Gene, celltype)])),
              paste(head(Bs[class == "pLoF", .(n = uniqueN(Gene)), by = celltype][order(-n)][, paste0(celltype, " ", n)], 4), collapse = "; ")))
print(rev)
saveRDS(list(summary = rev, conv_any = conv_any, conv_same = conv_same, old29 = old29), file.path(OUT_DIR, "r2_1.10_old_vs_new.rds"))

# pLI = 1 (single-variant, significant)
cand <- as.data.table(readRDS(file.path(OUT_DIR, "r2_ch4_candidates_rowvariant.rds")))
p1 <- unique(cand[pLI == 1, .(varID, SYMBOL, type)])
cat("pLI = 1 | pLoF variants:", p1[type == "pLoF", uniqueN(varID)], "genes:", p1[type == "pLoF", uniqueN(SYMBOL)],
    "| missense variants:", p1[type == "missense", uniqueN(varID)], "genes:", p1[type == "missense", uniqueN(SYMBOL)], "\n")
roh_g <- Ls[SYMBOL %in% p1[type == "pLoF", SYMBOL], .(inside = any(roh_status == "in ROH"), outside = any(roh_status == "outside ROH")), by = SYMBOL]
cat("pLI = 1 pLoF genes: only outside ROH", roh_g[outside & !inside, .N], "| any inside ROH", roh_g[inside == TRUE, .N], "\n")
old54 <- c("ARID4A","BOD1L1","VPS13D","ZNF638","SMARCA2","PREP","ADD1","CNOT3","ATRN","KDM2B","FUS","HECTD1","HSP90AB1","ACIN1","USP10",
           "GSK3A","ELF2","MDN1","BRD8","PRPF3","ZC3H13","ARFGEF2","HNRNPR","DIAPH1","MPRIP","VEZF1","NUMA1","USP8","MAPK8IP3","SCAF11",
           "IQGAP1","ZFHX3","NCOR1","AFF3","RANBP2","ADAR","USP1","WDFY3","NSD1","DMXL1","PARP14","DDX23","RALGAPA1","SART1","LCORL",
           "SUZ12","TRAK1","EWSR1","EP400","SIPA1L1","CARD11","MTOR","DCTN1","PRKDC")
newp1 <- unique(p1[type == "pLoF", SYMBOL])
cat("Old 54 pLI=1 genes kept:", length(intersect(old54, newp1)), "| lost:", length(setdiff(old54, newp1)), "| new:", length(setdiff(newp1, old54)), "\n")
cat("Lost:", paste(sort(setdiff(old54, newp1)), collapse = ", "), "\n")

rev <- rbind(rev, data.table(
  metric = c("pLI = 1 genes (pLoF)", "pLI = 1 pLoF variants", "pLI = 1 genes (missense, downregulating)", "Convergent genes (pLoF)"),
  revised = c(p1[type == "pLoF", uniqueN(SYMBOL)], p1[type == "pLoF", uniqueN(varID)], p1[type == "missense", uniqueN(SYMBOL)],
              conv_any[class == "pLoF", uniqueN(SYMBOL)])))
saveRDS(list(summary = rev, conv_any = conv_any, conv_same = conv_same, old29 = old29, old54 = old54, pli1 = p1),
        file.path(OUT_DIR, "r2_1.10_old_vs_new.rds"))

mis_dir <- unique(merge(unique(sv[class == "missense", .(SYMBOL, dir)]), unique(bv[class == "missense", .(SYMBOL, dir)]),
                        by = c("SYMBOL", "dir")))
mis_dir[, direction := fifelse(dir > 0, "up", "down")]
print(mis_dir[, .(n = uniqueN(SYMBOL), genes = paste(sort(unique(SYMBOL)), collapse = ", ")), by = direction])
cat("Genes with both directions (in different cell types):", mis_dir[, uniqueN(direction), by = SYMBOL][V1 > 1, .N], "\n")
saveRDS(mis_dir, file.path(OUT_DIR, "r2_1.10_missense_convergent_direction.rds"))
