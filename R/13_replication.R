# =============================================================================
# Replication in non-Cardinal Genes & Health participants, three-tier
# classification, and follow-up of REST and NUMA1
#
# Thesis: Chapter IV, 4.2.4-4.3.3
#
# Replication set: non-Cardinal participants with health records and complete
# covariates, one sample per person. Same carrier rule as in discovery.
# Firth logistic regression (logistf): phenotype ~ carrier + age + sex +
# PC1-20 (array) + FROH; penalised likelihood-ratio P and profile CI; one-sided
# P in the discovery direction, BH within variant type.
# Tiers: 1 replicated (BH < 0.05); 2 not supported (upper CI below the
# discovery OR, Haldane-Anscombe corrected); 3 inconclusive.
#
# Requires 12_candidates_and_discovery.R.
# Inputs : OUT_DIR/r2_ehr_phenotypes_clean.rds, r2_ehr_discovery_pairs.rds,
#          r2_ch4_rowvariant_carriers_GH.rds, r2_ch4_candidates_rowvariant.rds,
#          lof_roh_cardinal.rds, missense_roh_cardinal.rds;
#          cfg$id_linkage, cfg$array_covariates_51k, cfg$consortium_roh_donors,
#          cfg$exome_population_pca_54k, cfg$imputed_pgen_51k, cfg$exome_pgen_54k
# Outputs: OUT_DIR/r2_ehr_replication.rds, r2_ehr_replication_table.csv,
#          r2_ehr_three_tier_table.csv, r2_X2_rest_relatedness.rds,
#          r2_X2_rest_pruned_replication.rds, r2_X3_NUMA1.rds,
#          r2_ehr_carrier_overlap*.csv/.rds (anonymised donor labels)
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(logistf)
})

# ---- 1. Inputs ------------------------------------------------------------------
pc_names <- paste0("PC", 1:20)
strip    <- function(x) sub("^GNH-", "", as.character(x))

cp_clean <- readRDS(file.path(OUT_DIR, "r2_ehr_phenotypes_clean.rds"))
pairs    <- readRDS(file.path(OUT_DIR, "r2_ehr_discovery_pairs.rds"))
car_all  <- readRDS(file.path(OUT_DIR, "r2_ch4_rowvariant_carriers_GH.rds"))
lofc     <- readRDS(file.path(OUT_DIR, "lof_roh_cardinal.rds"))
misc     <- readRDS(file.path(OUT_DIR, "missense_roh_cardinal.rds"))
ml  <- fread(cfg$id_linkage)
c51 <- fread(cfg$array_covariates_51k)
indiv <- fread(cfg$consortium_roh_donors)

# ---- 2. Replication set ------------------------------------------------------
# ---- ID linkage: exome ID <-> array ID <-> person ----
setnames(ml, c("pseudonhs_2024-07-10", "51170GSA-TOPMedr3_Jan2024release", "55273exomes_release_2024-OCT-08"),
         c("pseudonhs", "array_id", "exome_id"))
ml <- ml[!is.na(exome_id) & exome_id != ""][, `:=`(exome_id = strip(exome_id), array_id = as.character(array_id))]

card_ex  <- unique(c(lofc$sampleID, misc$sampleID))
card_nhs <- unique(ml[exome_id %in% card_ex & !is.na(pseudonhs) & pseudonhs != "", pseudonhs])

# ---- Covariates (all keyed by array ID) ----
cv <- c51[, c("IID", "AgeAtRecruitment", "S1QST_Gender", pc_names), with = FALSE]
setnames(cv, c("IID", "AgeAtRecruitment", "S1QST_Gender"), c("array_id", "age", "sex"))
cv <- merge(cv, indiv[, .(array_id = as.character(IID), FROH = KB / 3e6)], by = "array_id", all.x = TRUE)
cv <- merge(cv, ml[, .(array_id, exome_id, pseudonhs)], by = "array_id")

# ---- Replication set: non-Cardinal, with EHR, complete covariates, one sample per person ----
rep <- merge(cv, cp_clean[, !"sex"], by.x = "exome_id", by.y = "sampleID")
cat("With EHR and array covariates:", nrow(rep), "\n")
rep <- rep[!exome_id %in% card_ex & !(pseudonhs %in% card_nhs)]
cat("  non-Cardinal:", nrow(rep), "| missing FROH:", sum(is.na(rep$FROH)), "\n")
covf <- c("age", "sex", pc_names, "FROH")
rep <- rep[complete.cases(rep[, ..covf])][order(exome_id)]
rep <- rep[!duplicated(pseudonhs) | is.na(pseudonhs) | pseudonhs == ""]
cat("Replication set (complete covariates, one sample per person):", nrow(rep), "\n")

# ---- Carriers in the replication set (same genotype rule as discovery) ----
car_all  <- merge(car_all, unique(pairs[, .(varID, type)]), by = "varID")
rep_car  <- car_all[sampleID %in% rep$exome_id & (type == "pLoF" | zygosity %in% c("hom", "hemi"))]
car_list <- split(rep_car$sampleID, rep_car$varID)

# Standardise continuous covariates (does not change the carrier estimate)
for (v in c("age", pc_names, "FROH")) set(rep, j = v, value = as.numeric(scale(rep[[v]])))

# ---- 3. Firth models ------------------------------------------------------------
# ---- Firth models: penalised likelihood-ratio test and profile CI for the carrier term ----
ctrl   <- logistf.control(maxit = 500, maxstep = 1)
plctrl <- logistpl.control(maxit = 1000)
res <- vector("list", nrow(pairs)); t0 <- Sys.time()
for (i in seq_len(nrow(pairs))) {
  pr <- pairs[i]; ph <- pr$phenotype
  d  <- rep[!is.na(get(ph)), c("exome_id", ph, covf), with = FALSE]; setnames(d, ph, "y")
  d[, carrier := as.integer(exome_id %in% car_list[[pr$varID]])]
  n_car <- sum(d$carrier); a_car <- sum(d$y[d$carrier == 1])
  row <- data.table(varID = pr$varID, phenotype = ph, rep_n = nrow(d), rep_carriers = n_car, rep_car_affected = a_car,
                    rep_prev_noncar = mean(d$y[d$carrier == 0]), rep_OR = NA_real_, rep_CI_low = NA_real_,
                    rep_CI_high = NA_real_, rep_p = NA_real_, rep_note = NA_character_)
  if (n_car >= 1 && sum(d$y) > 0) {
    f <- tryCatch(logistf(reformulate(c("carrier", covf), "y"), data = d, pl = TRUE, plconf = 2,
                          control = ctrl, plcontrol = plctrl),
                  error = function(e) e)
    if (inherits(f, "error")) {
      row[, rep_note := paste("fit failed:", conditionMessage(f))]
    } else {
      k <- which(names(f$coefficients) == "carrier")
      row[, `:=`(rep_OR = exp(f$coefficients[k]), rep_CI_low = exp(f$ci.lower[k]),
                 rep_CI_high = exp(f$ci.upper[k]), rep_p = f$prob[k])]
    }
  } else row[, rep_note := if (n_car == 0) "no carriers in replication set" else "no cases"]
  res[[i]] <- row
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("\r%3d / %d pairs | elapsed %.1f min | remaining ~%.1f min   ", i, nrow(pairs), el, el / i * (nrow(pairs) - i))); flush.console()
}
repl <- merge(pairs, rbindlist(res), by = c("varID", "phenotype"))

print(repl[!is.na(rep_note), .N, by = rep_note])

cat("\nCI/p consistent:", repl[!is.na(rep_p), mean((rep_p < 0.05) == (rep_CI_low > 1 | rep_CI_high < 1))], "\n")
# One-sided in the discovery direction, BH within variant type
repl[, rep_p_one := fifelse(rep_OR > 1, rep_p / 2, 1 - rep_p / 2)]
repl[, rep_p_one_BH := p.adjust(rep_p_one, "BH"), by = type]
repl[, replicated := !is.na(rep_p_one_BH) & rep_p_one_BH < 0.05]
fmt <- function(p) fifelse(is.na(p), NA_character_, fifelse(p < 0.001, "P < 0.001", sprintf("%.3f", p)))
repl[, `:=`(rep_p_show = fmt(rep_p_one), rep_OR_CI = sprintf("%.2f (%.2f-%.2f)", rep_OR, rep_CI_low, rep_CI_high))]
saveRDS(repl, file.path(OUT_DIR, "r2_ehr_replication.rds"))
fwrite(repl[order(type, rep_p_one), .(type, SYMBOL, varID, phenotype,
                                      disc_carriers = n_group, disc_affected = n_car_affected, disc_p = p_show, disc_p_empirical = p_emp_show,
                                      rep_n, rep_carriers, rep_car_affected, rep_prev_noncar = round(rep_prev_noncar, 4),
                                      rep_OR_CI, rep_p = rep_p_show, rep_p_BH = signif(rep_p_one_BH, 3), replicated)],
       file.path(OUT_DIR, "r2_ehr_replication_table.csv"))

cat("\n"); print(repl[, .(pairs = .N, testable = sum(!is.na(rep_p)), nominal = sum(rep_p_one < 0.05, na.rm = TRUE),
                          replicated_BH = sum(replicated)), by = type])
print(repl[order(rep_p_one)][1:20, .(type, SYMBOL, phenotype, disc = p_show, disc_emp = p_emp_show,
                                     rep_carriers, rep_car_affected, rep_OR_CI, rep_p_show, rep_BH = signif(rep_p_one_BH, 2))])

# ---- 4. Three tiers -------------------------------------------------------------
# Finite discovery OR (Haldane-Anscombe correction)
repl[, disc_OR_h := ((n_car_affected + 0.5) * (n_noncarriers - n_noncar_affected + 0.5)) /
       ((n_carriers - n_car_affected + 0.5) * (n_noncar_affected + 0.5))]

repl[, tier := fcase(
  !is.na(rep_p_one_BH) & rep_p_one_BH < 0.05,                        "1 Replicated",
  !is.na(rep_CI_high) & rep_CI_high < disc_OR_h,                     "2 Not supported",
  default =                                                           "3 Inconclusive")]
repl[, tier_note := fcase(
  tier == "3 Inconclusive" & (is.na(rep_carriers) | rep_carriers == 0), "no carriers in replication set",
  tier == "3 Inconclusive" & is.na(rep_p),                               "not testable",
  tier == "3 Inconclusive" & rep_p_one < 0.05,                           "nominal replication signal (p < 0.05, not BH)",
  tier == "3 Inconclusive",                                              "CI compatible with discovery effect",
  default = NA_character_)]

print(repl[, .N, by = .(type, tier)][order(type, tier)])
print(repl[tier == "3 Inconclusive", .N, by = .(type, tier_note)][order(type, -N)])

fmtp <- function(p) fifelse(is.na(p), NA_character_, fifelse(p < 0.001, "P < 0.001", sprintf("%.3f", p)))
tab <- repl[order(tier, type, rep_p_one), .(tier, tier_note, type, SYMBOL, varID, phenotype,
                                            disc_carriers = n_carriers, disc_affected = n_car_affected, disc_OR = round(disc_OR_h, 1),
                                            disc_p = p_show, disc_p_empirical = p_emp_show,
                                            rep_carriers, rep_affected = rep_car_affected,
                                            rep_OR_CI = fifelse(is.na(rep_OR), NA_character_, sprintf("%.2f (%.2f-%.2f)", rep_OR, rep_CI_low, rep_CI_high)),
                                            rep_p = fmtp(rep_p_one), rep_p_BH = fmtp(rep_p_one_BH))]
print(tab[tier != "2 Not supported"], nrows = 60)

saveRDS(repl, file.path(OUT_DIR, "r2_ehr_replication.rds"))
fwrite(tab, file.path(OUT_DIR, "r2_ehr_three_tier_table.csv"))

# ---- 5. REST chr4:56910629 G>T: expression, carriers, health records ------------
rv_l <- as.data.table(readRDS(file.path(OUT_DIR, "r2_lof_results_rowperplof_ROHcorrected.rds")))
pd_l <- as.data.table(readRDS(file.path(OUT_DIR, "r2_lof_results_new.rds")))
car  <- as.data.table(readRDS(file.path(OUT_DIR, "r2_ch4_rowvariant_carriers_GH.rds")))
v    <- "chr4_56910629_G_T"

# 1. Expression effect in Cardinal carriers (main + sensitivity)
fmtp <- function(p) fifelse(p < 0.001, "P < 0.001", sprintf("%.3f", p))
cat("== Expression: main model ==\n")
print(rv_l[varID == v, .(cell_type, zygosity, roh_status, beta = round(carrier_beta, 3), p = fmtp(carrier_p_value),
                         adj_p = fmtp(adj_p_value), significant)][order(-significant, adj_p)])
cat("== Expression: per-donor sensitivity ==\n")
print(pd_l[varID == v & (significant | carrier_p_value < 0.05), .(cell_type, beta = round(carrier_beta, 3), p = fmtp(carrier_p_value), significant)])

# 2. Carriers across G&H: zygosity and cohort
cat("== Carriers in G&H ==\n"); print(car[varID == v, .N, by = .(cohort, zygosity)])

# 3. Clinical: discovery + replication
cat("== EHR ==\n")
print(repl[varID == v, .(phenotype, tier, disc_carriers = n_carriers, disc_affected = n_car_affected, disc_p = p_show,
                         disc_p_emp = p_emp_show, rep_carriers, rep_car_affected, rep_OR = round(rep_OR, 2),
                         rep_CI = sprintf("%.2f-%.2f", rep_CI_low, rep_CI_high), rep_p_BH = signif(rep_p_one_BH, 3))])

# 4. Robustness: replication carriers by ancestry
anc <- fread(cfg$exome_population_pca_54k)[
  , .(sampleID = sub("^GNH-", "", BroadInstituteID), ancestry = PCAexome_assigned_population)]
cp  <- cp_clean
rc  <- merge(car[varID == v & cohort == "non-Cardinal"], anc, by = "sampleID", all.x = TRUE)
rc  <- merge(rc, cp[, .(sampleID, sex, mh = Menorrhagia_and_polymenorrhoea)], by = "sampleID")
cat("== Replication carriers by ancestry (women evaluated) ==\n")
print(rc[!is.na(mh), .(women = .N, affected = sum(mh)), by = ancestry])
nc <- merge(cp[!is.na(Menorrhagia_and_polymenorrhoea), .(sampleID, mh = Menorrhagia_and_polymenorrhoea)], anc, by = "sampleID")
cat("== Prevalence in non-carrier women by ancestry ==\n")
print(nc[!sampleID %in% car[varID == v, sampleID], .(women = .N, prevalence_pct = round(100 * mean(mh), 1)), by = ancestry])

# ---- 6. REST: relatedness of the carriers (KING, imputed array data) -----------
imp <- cfg$imputed_pgen_51k
car <- as.data.table(readRDS(file.path(OUT_DIR, "r2_ch4_rowvariant_carriers_GH.rds")))[varID == "chr4_56910629_G_T"]
ml  <- fread(cfg$id_linkage)
setnames(ml, c("51170GSA-TOPMedr3_Jan2024release", "55273exomes_release_2024-OCT-08"), c("array_id", "exome_id"))
ml  <- ml[!is.na(array_id) & array_id != "", .(exome_id = sub("^GNH-", "", exome_id), array_id)]
k   <- unique(merge(car, ml, by.x = "sampleID", by.y = "exome_id")[, .(FID = 0, IID = array_id, sampleID, cohort)])
cat("REST carriers with array data:", nrow(k), "of", uniqueN(car$sampleID), "\n")
keep_ids <- k$IID
fwrite(data.table(`#FID` = 1, IID = keep_ids), file.path(OUT_DIR, "rest_keep.txt"), sep = "\t")

# random 1% of the autosomal SNPs, then MAF >= 5% and 100,000 SNPs for KING
pv <- paste0(imp, ".pvar")
system(paste0("awk 'BEGIN{srand(1)} !/^#/ && $1 ~ /^(chr)?[0-9]+$/ && rand() < 0.01 {print $3}' ",
              pv, " > ", file.path(OUT_DIR, "rest_snps.txt")))
cat("SNPs pre-selected:", length(readLines(file.path(OUT_DIR, "rest_snps.txt"))), "\n")

system(paste(cfg$plink2, "--memory 4000 --pfile", imp, "--keep", file.path(OUT_DIR, "rest_keep.txt"),
             "--extract", file.path(OUT_DIR, "rest_snps.txt"),
             "--maf 0.05 --thin-count 100000 --seed 1 --make-king-table --king-table-filter 0.0442",
             "--out", file.path(OUT_DIR, "rest_king")), ignore.stdout = TRUE)
cat(tail(readLines(file.path(OUT_DIR, "rest_king.log")), 4), sep = "\n")

f <- file.path(OUT_DIR, "rest_king.kin0")
kin <- if (file.exists(f)) fread(f) else data.table()
cat("Related pairs (KING >= 0.0442, i.e. 3rd degree or closer):", nrow(kin), "\n")
if (nrow(kin)) {
  kin[, degree := fcase(KINSHIP >= 0.354, "duplicate/MZ", KINSHIP >= 0.177, "1st degree", KINSHIP >= 0.0884, "2nd degree", default = "3rd degree")]
  print(kin[, .N, by = degree])
  cat("Carriers involved in any related pair:", uniqueN(c(kin$`#IID1`, kin$IID2)), "\n")
}

# one randomly chosen carrier per family
i1 <- grep("IID1", names(kin), value = TRUE); i2 <- grep("IID2", names(kin), value = TRUE)
ids <- unique(c(kin[[i1]], kin[[i2]]))
fam <- setNames(seq_along(ids), ids)
repeat {                                   # merge linked pairs into families
  old <- fam
  for (r in seq_len(nrow(kin))) {
    a <- kin[[i1]][r]; b <- kin[[i2]][r]; m <- min(fam[a], fam[b])
    fam[fam %in% c(fam[a], fam[b])] <- m
  }
  if (identical(old, fam)) break
}
car[, family := fam[paste0("GNH-", sampleID)]]
car[is.na(family), family := -seq_len(.N)]   # unrelated carriers = own family
cat("Carriers:", nrow(car), "| families/independent units:", uniqueN(car$family),
    "| families with >1 carrier:", car[family > 0, uniqueN(family)], "\n")

set.seed(1)
rest_drop <- car[, .(sampleID, keep = seq_len(.N) == sample(.N, 1)), by = family][keep == FALSE, sampleID]
cat("Carriers to drop:", length(rest_drop), "\n")
saveRDS(list(kin = kin, carriers = car, drop = rest_drop), file.path(OUT_DIR, "r2_X2_rest_relatedness.rds"))

# ---- 7. REST: replication keeping one carrier per family ------------------------
v   <- "chr4_56910629_G_T"
rel <- readRDS(file.path(OUT_DIR, "r2_X2_rest_relatedness.rds"))
ph  <- grep("menorr|heavy.*menstr", pairs[varID == v]$phenotype, ignore.case = TRUE, value = TRUE); print(ph)

d0 <- rep[!is.na(get(ph)), c("exome_id", ph, covf), with = FALSE]; setnames(d0, ph, "y")
d0[, carrier := as.integer(exome_id %in% car_list[[v]])]
d0[, sid := sub("^GNH-", "", exome_id)]
d0[carrier == 1, family := setNames(rel$carriers$family, rel$carriers$sampleID)[sid]]
cv <- covf[sapply(covf, function(x) uniqueN(d0[[x]]) > 1)]

fit1 <- function(d) {
  f <- logistf(reformulate(c("carrier", cv), "y"), data = d, pl = TRUE, plconf = 2,
               control = ctrl, plcontrol = plctrl)
  k <- which(names(f$coefficients) == "carrier")
  data.table(carriers = sum(d$carrier), car_affected = sum(d$y[d$carrier == 1]),
             OR = exp(f$coefficients[k]), CI_low = exp(f$ci.lower[k]), CI_high = exp(f$ci.upper[k]),
             p_one_sided = ifelse(f$coefficients[k] > 0, f$prob[k] / 2, 1 - f$prob[k] / 2))
}
prune <- function(seed) {
  set.seed(seed)
  kept <- d0[carrier == 1, .(sid = sid[sample(.N, 1)]), by = family]$sid
  d0[carrier == 0 | sid %in% kept]
}

# all carriers, and one random carrier per family (seed 1)
r_orig <- fit1(d0); r_s1 <- fit1(prune(1))
print(rbind(cbind(analysis = "all carriers", r_orig), cbind(analysis = "one per family (seed 1)", r_s1)))

# affected carriers who are relatives of each other
aff <- d0[carrier == 1 & y == 1, .N, by = family]
cat("Affected carriers:", sum(aff$N), "| in families with >1 affected carrier:", sum(aff[N > 1]$N),
    "across", nrow(aff[N > 1]), "families\n")

# 3) repeat the random pick 1,000 times
t0 <- Sys.time(); draws <- vector("list", 1000)
for (s in 1:1000) {
  draws[[s]] <- cbind(seed = s, fit1(prune(s)))
  if (s == 5) cat("Estimated total:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")) * 200, 1), "min\n")
}
draws <- rbindlist(draws)
cat("Median OR:", round(median(draws$OR), 2), "| IQR:", round(quantile(draws$OR, c(.25, .75)), 2),
    "| draws with one-sided p < 0.05:", round(100 * mean(draws$p_one_sided < 0.05), 1), "%\n")
saveRDS(list(orig = r_orig, seed1 = r_s1, affected_by_family = aff, draws = draws),
        file.path(OUT_DIR, "r2_X2_rest_pruned_replication.rds"))

# ---- 8. NUMA1: carriers, health records and annotation --------------------------
pca <- fread(cfg$exome_population_pca_54k, select = c("BroadInstituteID", "PCAexome_assigned_population"))
cand  <- readRDS(file.path(OUT_DIR, "r2_ch4_candidates_rowvariant.rds"))
v_nu  <- unique(cand$varID[apply(cand, 1, function(r) any(r == "NUMA1", na.rm = TRUE))]); print(v_nu)
nu    <- readRDS(file.path(OUT_DIR, "r2_ch4_rowvariant_carriers_GH.rds"))[varID %in% v_nu]
nu[, pop := pca$PCAexome_assigned_population[match(sub("^GNH-", "", sampleID), sub("^GNH-", "", pca$BroadInstituteID))]]
cat("Unique carriers:", uniqueN(nu$sampleID), "\n")
print(nu[, .N, by = .(varID, zygosity)]); print(nu[, .N, by = cohort]); print(nu[, .N, by = pop])

# health records (non-Cardinal replication set)
phs <- setdiff(names(rep)[sapply(rep, function(x) is.numeric(x) && all(na.omit(x) %in% 0:1))], covf)
cat("Phenotypes:", length(phs), "\n")
rep[, nu_car := as.integer(sub("^GNH-", "", exome_id) %in% sub("^GNH-", "", nu$sampleID))]
cat("NUMA1 carriers in EHR set:", sum(rep$nu_car), "\n")
ehr_nu <- rbindlist(lapply(phs, function(p) {
  d <- rep[!is.na(get(p)), .(y = get(p), c = nu_car)]
  a <- sum(d$y[d$c == 1]); n <- sum(d$c)
  if (n == 0) return(NULL)
  ft <- fisher.test(table(factor(d$c, 0:1), factor(d$y, 0:1)), alternative = "greater")
  data.table(phenotype = p, carriers = n, car_affected = a, prev_car = a / n,
             prev_noncar = mean(d$y[d$c == 0]), OR = unname(ft$estimate), p = ft$p.value)
}))
ehr_nu[, p_BH := p.adjust(p, "BH")]
print(ehr_nu[car_affected >= 2][order(p)][1:15])
cat("Phenotypes with BH < 0.05:", sum(ehr_nu$p_BH < 0.05), "\n")

# EHR scan per variant
ehr_v <- rbindlist(lapply(v_nu, function(v) {
  ids <- sub("^GNH-", "", nu[varID == v, sampleID]); cc <- as.integer(sub("^GNH-", "", rep$exome_id) %in% ids)
  if (!sum(cc)) return(NULL)
  r <- rbindlist(lapply(phs, function(p) {
    ok <- !is.na(rep[[p]]); y <- rep[[p]][ok]; c1 <- cc[ok]
    ft <- fisher.test(table(factor(c1, 0:1), factor(y, 0:1)), alternative = "greater")
    data.table(varID = v, phenotype = p, carriers = sum(c1), car_affected = sum(y[c1 == 1]),
               prev_car = mean(y[c1 == 1]), prev_noncar = mean(y[c1 == 0]), OR = unname(ft$estimate), p = ft$p.value)
  }))
  r[, p_BH := p.adjust(p, "BH")]
}))
print(ehr_v[, .(carriers = carriers[1], nominal_p05 = sum(p < 0.05), min_BH = round(min(p_BH), 3)), by = varID])
print(ehr_v[varID == "chr11_72003901_G_A" & car_affected >= 2][order(p)][1:10,
                                                                         .(phenotype, carriers, car_affected, prev_car = round(prev_car, 3), prev_noncar = round(prev_noncar, 3), OR = round(OR, 2), p = signif(p, 2), p_BH = round(p_BH, 3))])
saveRDS(list(carriers = nu, ehr_pooled = ehr_nu, ehr_by_variant = ehr_v), file.path(OUT_DIR, "r2_X3_NUMA1.rds"))

a <- nu[varID == "chr11_72014098_T_G", sampleID]; b <- nu[varID == "chr11_72015076_T_A", sampleID]
cat("72014098 carriers:", length(a), "| 72015076:", length(b), "| shared:", length(intersect(a, b)), "\n")

pv  <- paste0(cfg$exome_pgen_54k, ".pvar")
hdr <- system(paste0("grep -m1 '##INFO=<ID=CSQ' ", pv), intern = TRUE)
fld <- strsplit(sub('.*Format: ([^"]+)".*', "\\1", hdr), "\\|")[[1]]
pos <- sub("^chr11_(\\d+)_.*", "\\1", v_nu)
rows <- system(paste0("awk -F'\\t' '$1==\"chr11\" && (", paste0("$2==", pos, collapse = " || "), ")' ", pv), intern = TRUE)
ann <- rbindlist(lapply(rows, function(r) {
  x <- strsplit(r, "\t")[[1]]; csq <- sub(".*CSQ=([^;]+).*", "\\1", x[length(x)])
  rbindlist(lapply(strsplit(csq, ",")[[1]], function(t) as.list(setNames(strsplit(t, "\\|")[[1]][seq_along(fld)], fld))))[
    , c(list(pos = x[2], ref = x[4], alt = x[5]), .SD)]
}), fill = TRUE)
ann[, varID := paste("chr11", pos, ref, alt, sep = "_")]
keepc <- c("varID", "Feature", "CANONICAL", "Consequence", "EXON", "HGVSp", "LoF", "LoF_filter", "LoF_flags", "gnomADe_SAS_AF")
print(unique(ann[varID %in% v_nu & SYMBOL == "NUMA1" & CANONICAL == "YES", ..keepc]))

# ---- 9. Carrier overlap across the associated pairs (Cardinal discovery) ----
card_ex <- intersect(unique(c(lofc$sampleID, misc$sampleID)), cp_clean$sampleID)
disc <- car_all[cohort == "Cardinal" & sampleID %in% card_ex & (type == "pLoF" | zygosity %in% c("hom", "hemi"))]
# Associated pairs (nominal discovery p < 0.05) and their affected carriers
assoc <- repl[p < 0.05, .(varID, type, SYMBOL, phenotype, p, p_emp, rep_p_one_BH)]
aff <- rbindlist(lapply(seq_len(nrow(assoc)), function(i) {
  a <- assoc[i]; k <- unique(disc[varID == a$varID, sampleID])
  y <- cp_clean[match(k, sampleID), get(a$phenotype)]
  data.table(pair = paste(a$SYMBOL, a$phenotype, sep = " | "), varID = a$varID, type = a$type,
             SYMBOL = a$SYMBOL, phenotype = a$phenotype, sampleID = k[!is.na(y) & y == 1])
}))
cat("Associated pairs:", nrow(assoc), "| affected-carrier observations:", nrow(aff),
    "| distinct donors behind them:", uniqueN(aff$sampleID), "\n")

# 1. Donors contributing to several associations
per_donor <- aff[, .(n_pairs = .N, n_variants = uniqueN(varID), n_genes = uniqueN(SYMBOL),
                     genes = paste(sort(unique(SYMBOL)), collapse = ", ")), by = sampleID][order(-n_pairs)]
print(per_donor[, .N, by = .(pairs_per_donor = n_pairs)][order(pairs_per_donor)])

# 2. Variants with identical (affected) carrier sets
sets <- aff[, .(carriers = paste(sort(unique(sampleID)), collapse = ";")), by = .(varID, SYMBOL)]
shared <- sets[, .(n_variants = .N, variants = paste(unique(SYMBOL), collapse = " / ")), by = carriers][n_variants > 1]
cat("Groups of variants with identical affected carriers:", nrow(shared), "\n")
print(shared[, .(variants, n_variants, n_carriers = lengths(strsplit(carriers, ";")))])

# 3. Share of associations explained by the most recurrent donors
top <- per_donor[n_pairs >= 3, sampleID]
cat("Donors in >= 3 associations:", length(top), "| pairs involving at least one of them:",
    uniqueN(aff[sampleID %in% top, pair]), "/", nrow(assoc), "\n")

# 4. Autozygosity of the donors behind the associations vs all Cardinal donors
fr <- unique(cv[, .(sampleID = exome_id, FROH)])
fr_all  <- fr[sampleID %in% card_ex, FROH]
fr_aff  <- fr[sampleID %in% aff$sampleID, FROH]
fr_rec  <- fr[sampleID %in% top, FROH]
cat(sprintf("Median FROH: all Cardinal %.4f | donors behind associations %.4f | donors in >=3 associations %.4f\n",
            median(fr_all, na.rm = TRUE), median(fr_aff, na.rm = TRUE), median(fr_rec, na.rm = TRUE)))
cat("Wilcoxon, donors behind associations vs other Cardinal donors: p =",
    signif(wilcox.test(fr_aff, fr[sampleID %in% setdiff(card_ex, aff$sampleID), FROH])$p.value, 3), "\n")
cat("Spearman, FROH vs number of associations per donor (all Cardinal, 0 if none): rho =",
    { z <- merge(data.table(sampleID = card_ex), per_donor[, .(sampleID, n_pairs)], all.x = TRUE)[, n_pairs := fifelse(is.na(n_pairs), 0L, n_pairs)]
    z <- merge(z, fr, by = "sampleID"); ct <- cor.test(z$FROH, z$n_pairs, method = "spearman", exact = FALSE)
    sprintf("%.3f, p = %s", ct$estimate, signif(ct$p.value, 3)) }, "\n")

# Save
fwrite(per_donor[, .(donor = paste0("D", seq_len(.N)), n_pairs, n_variants, n_genes, genes)],
       file.path(OUT_DIR, "r2_ehr_carrier_overlap_by_donor.csv"))     # anonymised donor labels
fwrite(shared[, .(variants, n_variants, n_carriers = lengths(strsplit(carriers, ";")))],
       file.path(OUT_DIR, "r2_ehr_carrier_overlap_identical_sets.csv"))
saveRDS(list(aff = aff, per_donor = per_donor, shared = shared), file.path(OUT_DIR, "r2_ehr_carrier_overlap.rds"))
