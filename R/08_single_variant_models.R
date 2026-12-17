# =============================================================================
# Single-variant expression models (pLoF and homozygous missense)
#
# Thesis: Chapter III, 3.2.3 and 3.3.1-3.3.2
#
# For each carrier observation and each cell type, the gene's pseudobulk
# expression is regressed on a carrier indicator, the ROH indicator and the
# covariates (lm.fit with pivoted QR). BH correction within cell type;
# significance threshold adj. P < 0.05/18 (18 cell types).
#
#   Main model (thesis): one row per carrier observation
#     -> OUT_DIR/r2_lof_results_rowperplof_ROHcorrected.rds
#     -> OUT_DIR/r2_mis_results_rowpervariant_ROHcorrected.rds
#   Sensitivity: one row per donor, other carriers of the gene excluded, ROH
#   status at the tested locus as covariate
#     -> OUT_DIR/r2_lof_results_new.rds, OUT_DIR/r2_mis_results_new.rds
#
# Requires 05_variant_tables.R.
# Inputs : OUT_DIR/r2_model_inputs_lof.rds (pseudobulk expression per cell type
#          and model inputs; prepared in the TRE, see README),
#          OUT_DIR/lof_roh_cardinal.rds, OUT_DIR/missense_roh_cardinal.rds,
#          cfg$consortium_roh_segments
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

# expr (list of donor x gene matrices per cell type, first column unique_id),
# donors (one row per donor with covariates), obs (pLoF carrier observations),
# covars (covariate names), gene_carriers (carriers per gene), roh_at (array IDs
# with an ROH at each pLoF position), roh_ok (array IDs with ROH data)
list2env(readRDS(file.path(OUT_DIR, "r2_model_inputs_lof.rds")), envir = .GlobalEnv)
lofc <- readRDS(file.path(OUT_DIR, "lof_roh_cardinal.rds"))
misc <- readRDS(file.path(OUT_DIR, "missense_roh_cardinal.rds"))

# ---- 1. Per-donor model (sensitivity analysis) ------------------------------
cat("Duplicates incl. gene (should be 0):", sum(duplicated(obs[, c("varID", "sampleID", "Gene")])), "\n")

run_models <- function(obs, prefix, n_test = NULL) {
  cts  <- names(expr)
  plan <- setNames(lapply(cts, function(ct) which(obs$Gene %in% colnames(expr[[ct]]) & obs$unique_id %in% expr[[ct]]$unique_id)), cts)
  if (!is.null(n_test)) plan <- lapply(plan, head, n_test)
  total <- sum(lengths(plan)); done <- 0; t0 <- Sys.time(); res <- list()
  cat("Total tests:", total, "\n")
  for (ct in cts) {
    f <- file.path(OUT_DIR, paste0(prefix, "_", ct, ".rds")); idx <- plan[[ct]]
    if (is.null(n_test) && file.exists(f)) { res[[ct]] <- readRDS(f); done <- done + length(idx); next }
    ex   <- expr[[ct]]
    base <- donors[donors$unique_id %in% ex$unique_id, ]
    ex   <- ex[match(base$unique_id, ex$unique_id), ]
    Xb   <- model.matrix(reformulate(covars), base)
    r <- data.frame(row = idx, cell_type = ct, n_donors = NA_integer_, n_excluded = NA_integer_,
                    carrier_beta = NA_real_, carrier_se = NA_real_, carrier_p_value = NA_real_,
                    locus_roh_beta = NA_real_, check_p_lm = NA_real_)
    for (j in seq_along(idx)) {
      o    <- obs[idx[j], ]
      keep <- !(base$unique_id %in% setdiff(gene_carriers[[o$Gene]], o$unique_id))
      car  <- as.integer(base$unique_id[keep] == o$unique_id)
      X    <- cbind(Xb[keep, , drop = FALSE], carrier = car)
      y    <- ex[[o$Gene]][keep]
      if (o$chr != "X") {
        lr <- as.integer(base$array_id[keep] %in% roh_at[[o$varID]])
        lr[!base$array_id[keep] %in% roh_ok] <- NA
        if (is.na(lr[car == 1])) lr[car == 1] <- as.integer(o$zygosity %in% c("hom", "hemi"))
        ok <- !is.na(lr); X <- cbind(X, locus_roh = lr)[ok, , drop = FALSE]; y <- y[ok]
        if (length(unique(X[, "locus_roh"])) < 2) X <- X[, colnames(X) != "locus_roh", drop = FALSE]
      }
      fit <- lm.fit(X, y); p <- fit$rank; rdf <- length(y) - p
      piv <- fit$qr$pivot[seq_len(p)]; nm <- colnames(X)[piv]
      V   <- chol2inv(fit$qr$qr[seq_len(p), seq_len(p), drop = FALSE]) * sum(fit$residuals^2) / rdf
      est <- fit$coefficients[piv]; ic <- match("carrier", nm); il <- match("locus_roh", nm)
      r$n_donors[j] <- length(y); r$n_excluded[j] <- sum(!keep)
      if (!is.na(ic)) { se <- sqrt(V[ic, ic]); r$carrier_beta[j] <- est[ic]; r$carrier_se[j] <- se
      r$carrier_p_value[j] <- 2 * pt(-abs(est[ic] / se), rdf) }
      if (!is.na(il)) r$locus_roh_beta[j] <- est[il]
      if (!is.null(n_test) && j <= 3) r$check_p_lm[j] <- summary(lm(y ~ X - 1))$coefficients["Xcarrier", 4]
      done <- done + 1
      if (done %% 200 == 0 || done == total) {
        el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
        cat(sprintf("\r%5.1f%% | %d / %d tests | elapsed %.1f min | remaining ~%.1f min   ",
                    100 * done / total, done, total, el, el / done * (total - done))); flush.console()
      }
    }
    if (is.null(n_test)) saveRDS(r, f)
    res[[ct]] <- r
  }
  res <- bind_rows(res)
  cbind(obs[res$row, c("varID", "Gene", "SYMBOL", "sampleID", "unique_id", "LoF", "zygosity", "roh_status")], res[, -1])
}

res_lof <- run_models(obs, "r2_lof")

res_lof <- res_lof %>%
  group_by(cell_type) %>% mutate(adj_p_value = p.adjust(carrier_p_value, method = "BH")) %>% ungroup() %>%
  mutate(significant = adj_p_value < 0.05 / 18 & carrier_beta < 0)
saveRDS(res_lof, file.path(OUT_DIR, "r2_lof_results_new.rds"))

sig <- filter(res_lof, significant)
cat("\nTests:", nrow(res_lof), "| significant:", nrow(sig), "\n")
cat("Significant variants / genes / carriers:", n_distinct(sig$varID), "/", n_distinct(sig$Gene), "/", n_distinct(sig$sampleID), "\n")
print(table(sig$roh_status, sig$zygosity))

# missense: other homozygous missense and pLoF carriers of the gene are excluded
obs_mis <- misc %>%
  left_join(select(donors, exome_id, unique_id), by = c("sampleID" = "exome_id")) %>%
  filter(!is.na(unique_id)) %>%
  select(varID, Gene, SYMBOL, chr, POS, sampleID, unique_id, LoF, zygosity, roh_status)

# Exclusion lists: hom missense carriers + pLoF carriers in the same gene
mis_car <- split(obs_mis$unique_id, obs_mis$Gene)
gene_carriers_lof <- gene_carriers
allg <- union(names(mis_car), names(gene_carriers_lof))
gene_carriers <- setNames(lapply(allg, function(g) unique(c(mis_car[[g]], gene_carriers_lof[[g]]))), allg)

# ROH lookups for missense positions (array-based ROH segments)
seg_all <- read.table(cfg$consortium_roh_segments, header = TRUE) %>%
  transmute(array_id = IID, chr = sub("^chr", "", as.character(CHR)), start = POS1, end = POS2)
seg_by_chr <- split(seg_all, seg_all$chr)
vm <- obs_mis %>% distinct(varID, chr, POS) %>% filter(chr != "X", !varID %in% names(roh_at))
roh_at <- c(roh_at, setNames(lapply(seq_len(nrow(vm)), function(j) {
  s <- seg_by_chr[[vm$chr[j]]]; s$array_id[s$start <= vm$POS[j] & s$end >= vm$POS[j]] }), vm$varID))

cat("Missense carriers testable / observations:", n_distinct(obs_mis$sampleID), "/", nrow(obs_mis), "\n")

# Run
res_mis <- run_models(obs_mis, "r2_mis")
res_mis <- res_mis %>%
  group_by(cell_type) %>% mutate(adj_p_value = p.adjust(carrier_p_value, method = "BH")) %>% ungroup() %>%
  mutate(significant = adj_p_value < 0.05 / 18)
saveRDS(res_mis, file.path(OUT_DIR, "r2_mis_results_new.rds"))

sig_m <- filter(res_mis, significant)
cat("\nTests:", nrow(res_mis), "| significant:", nrow(sig_m), "\n")
cat("Significant variants / genes / carriers:", n_distinct(sig_m$varID), "/", n_distinct(sig_m$Gene), "/", n_distinct(sig_m$sampleID), "\n")
print(table(direction = ifelse(sig_m$carrier_beta < 0, "down", "up"), sig_m$roh_status))
print(sig_m %>% select(SYMBOL, cell_type, zygosity, roh_status, carrier_beta, adj_p_value) %>% arrange(adj_p_value), n = 30)

# outlier samples: share of genes with expression z > 3 per donor and cell type
out_score <- bind_rows(lapply(names(expr), function(ct) {
  z <- scale(as.matrix(expr[[ct]][, -1]))
  data.frame(cell_type = ct, unique_id = expr[[ct]]$unique_id, frac_z3 = rowMeans(z > 3, na.rm = TRUE))
}))
cat("All donors, frac of genes z>3:\n");         print(summary(out_score$frac_z3))
chk <- sig_m %>% distinct(unique_id, cell_type) %>% left_join(out_score, by = c("unique_id", "cell_type"))
cat("Significant missense carriers:\n");         print(summary(chk$frac_z3))

thr <- quantile(out_score$frac_z3, 0.75) + 3 * IQR(out_score$frac_z3)
res_mis <- res_mis %>% left_join(out_score %>% select(unique_id, cell_type, frac_z3), by = c("unique_id", "cell_type")) %>%
  mutate(sample_global_outlier = frac_z3 > thr)
res_lof <- res_lof %>% left_join(out_score %>% select(unique_id, cell_type, frac_z3), by = c("unique_id", "cell_type")) %>%
  mutate(sample_global_outlier = frac_z3 > thr)
saveRDS(res_mis, file.path(OUT_DIR, "r2_mis_results_new.rds")); saveRDS(res_lof, file.path(OUT_DIR, "r2_lof_results_new.rds"))

cat("Missense sig from outlier samples:", sum(res_mis$significant & res_mis$sample_global_outlier, na.rm = TRUE), "/", sum(res_mis$significant), "\n")
cat("pLoF sig from outlier samples:    ", sum(res_lof$significant & res_lof$sample_global_outlier, na.rm = TRUE), "/", sum(res_lof$significant), "\n")

# ---- 2. Row-per-observation model (main analysis): pLoF --------------------
# Model rows: one row per carrier x pLoF variant, with corrected in-ROH status of that row's variant
rows <- lofc %>%
  select(-any_of(c(covars, "unique_id"))) %>%
  inner_join(donors %>% select(exome_id, unique_id, all_of(covars)), by = c("sampleID" = "exome_id")) %>%
  mutate(in_roh = case_when(roh_status == "in ROH" ~ 1, roh_status == "outside ROH" ~ 0,
                            zygosity %in% c("hom", "hemi") ~ 1, TRUE ~ 0)) %>%
  select(unique_id, all_of(covars), in_roh)
cat("Model rows:", nrow(rows), "| donors:", n_distinct(rows$unique_id), "\n")

run_row_per_plof <- function() {
  res <- list(); t0 <- Sys.time(); cts <- names(expr)
  total <- sum(sapply(cts, function(ct) sum(obs$Gene %in% colnames(expr[[ct]]) & obs$unique_id %in% expr[[ct]]$unique_id)))
  done <- 0
  for (ct in cts) {
    ex  <- expr[[ct]]
    md  <- rows[rows$unique_id %in% ex$unique_id, ]
    Xb  <- model.matrix(reformulate(c(covars, "in_roh")), md)
    ri  <- match(md$unique_id, ex$unique_id)
    idx <- which(obs$Gene %in% colnames(ex) & obs$unique_id %in% ex$unique_id)
    r <- data.frame(row = idx, cell_type = ct, n_rows = NA_integer_, carrier_beta = NA_real_, carrier_p_value = NA_real_)
    for (j in seq_along(idx)) {
      o <- obs[idx[j], ]
      X <- cbind(Xb, carrier = as.integer(md$unique_id == o$unique_id)); y <- ex[[o$Gene]][ri]
      fit <- lm.fit(X, y); p <- fit$rank; rdf <- length(y) - p
      piv <- fit$qr$pivot[seq_len(p)]; ic <- match("carrier", colnames(X)[piv])
      if (!is.na(ic)) {
        V <- chol2inv(fit$qr$qr[seq_len(p), seq_len(p), drop = FALSE]) * sum(fit$residuals^2) / rdf
        r$carrier_beta[j]    <- fit$coefficients[piv][ic]
        r$carrier_p_value[j] <- 2 * pt(-abs(r$carrier_beta[j] / sqrt(V[ic, ic])), rdf)
      }
      r$n_rows[j] <- length(y); done <- done + 1
      if (done %% 500 == 0 || done == total) {
        el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
        cat(sprintf("\r%5.1f%% | %d / %d tests | elapsed %.1f min | remaining ~%.1f min   ",
                    100 * done / total, done, total, el, el / done * (total - done))); flush.console()
      }
    }
    res[[ct]] <- r
  }
  res <- bind_rows(res)
  cbind(obs[res$row, c("varID", "Gene", "SYMBOL", "sampleID", "unique_id", "zygosity", "roh_status")], res[, -1])
}

res_rowplof <- run_row_per_plof() %>%
  group_by(cell_type) %>% mutate(adj_p_value = p.adjust(carrier_p_value, "BH")) %>% ungroup() %>%
  mutate(significant = adj_p_value < 0.05 / 18 & carrier_beta < 0)
saveRDS(res_rowplof, file.path(OUT_DIR, "r2_lof_results_rowperplof_ROHcorrected.rds"))

# per-donor (sensitivity) vs. row-per-observation (main) model
donor_sig  <- filter(res_lof, significant)
rp_sig     <- filter(res_rowplof, significant)
cat("\nRows per model (median):", median(res_rowplof$n_rows), "\n")
cat("Significant variants / genes  row-per-pLoF, ROH fixed: ", n_distinct(rp_sig$varID), "/", n_distinct(rp_sig$Gene), "\n")
cat("Significant variants / genes  per-donor model:         ", n_distinct(donor_sig$varID), "/", n_distinct(donor_sig$Gene), "\n")
cat("Per-donor variants also significant in row-per-pLoF:    ", length(intersect(donor_sig$varID, rp_sig$varID)), "\n")

# ---- 3. Row-per-observation model (main analysis): homozygous missense ------
prep_rows <- function(carriers) carriers %>%
  select(-any_of(c(covars, "unique_id"))) %>%
  inner_join(donors %>% select(exome_id, unique_id, all_of(covars)), by = c("sampleID" = "exome_id")) %>%
  mutate(in_roh = case_when(roh_status == "in ROH" ~ 1, roh_status == "outside ROH" ~ 0,
                            zygosity %in% c("hom", "hemi") ~ 1, TRUE ~ 0))

mis_rows <- prep_rows(misc)
rows_m   <- mis_rows %>% select(unique_id, all_of(covars), in_roh)
obs_m    <- mis_rows %>% select(varID, Gene, SYMBOL, sampleID, unique_id, zygosity, roh_status)
cat("Missense model rows:", nrow(rows_m), "| donors:", n_distinct(rows_m$unique_id), "| tests (obs):", nrow(obs_m), "\n")

run_row_per_variant <- function(rows, obs) {
  res <- list(); t0 <- Sys.time(); cts <- names(expr)
  total <- sum(sapply(cts, function(ct) sum(obs$Gene %in% colnames(expr[[ct]]) & obs$unique_id %in% expr[[ct]]$unique_id)))
  done <- 0
  for (ct in cts) {
    ex  <- expr[[ct]]
    md  <- rows[rows$unique_id %in% ex$unique_id, ]
    Xb  <- model.matrix(reformulate(c(covars, "in_roh")), md)
    ri  <- match(md$unique_id, ex$unique_id)
    idx <- which(obs$Gene %in% colnames(ex) & obs$unique_id %in% ex$unique_id)
    r <- data.frame(row = idx, cell_type = ct, n_rows = NA_integer_, carrier_beta = NA_real_, carrier_p_value = NA_real_)
    for (j in seq_along(idx)) {
      o <- obs[idx[j], ]
      X <- cbind(Xb, carrier = as.integer(md$unique_id == o$unique_id)); y <- ex[[o$Gene]][ri]
      fit <- lm.fit(X, y); p <- fit$rank; rdf <- length(y) - p
      piv <- fit$qr$pivot[seq_len(p)]; ic <- match("carrier", colnames(X)[piv])
      if (!is.na(ic)) {
        V <- chol2inv(fit$qr$qr[seq_len(p), seq_len(p), drop = FALSE]) * sum(fit$residuals^2) / rdf
        r$carrier_beta[j]    <- fit$coefficients[piv][ic]
        r$carrier_p_value[j] <- 2 * pt(-abs(r$carrier_beta[j] / sqrt(V[ic, ic])), rdf)
      }
      r$n_rows[j] <- length(y); done <- done + 1
      if (done %% 500 == 0 || done == total) {
        el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
        cat(sprintf("\r%5.1f%% | %d / %d tests | elapsed %.1f min | remaining ~%.1f min   ",
                    100 * done / total, done, total, el, el / done * (total - done))); flush.console()
      }
    }
    res[[ct]] <- r
  }
  res <- bind_rows(res)
  cbind(obs[res$row, ], res[, -1])
}

res_rowmis <- run_row_per_variant(rows_m, obs_m) %>%
  group_by(cell_type) %>% mutate(adj_p_value = p.adjust(carrier_p_value, "BH")) %>% ungroup() %>%
  mutate(significant = adj_p_value < 0.05 / 18)
saveRDS(res_rowmis, file.path(OUT_DIR, "r2_mis_results_rowpervariant_ROHcorrected.rds"))

rm_sig       <- filter(res_rowmis, significant)
donor_sig_m  <- filter(res_mis, significant)
cat("\nRows per model (median):", median(res_rowmis$n_rows), "\n")
cat("Significant variants / genes  row-per-variant, ROH fixed: ", n_distinct(rm_sig$varID), "/", n_distinct(rm_sig$Gene), "\n")
cat("Significant variants / genes  per-donor model:            ", n_distinct(donor_sig_m$varID), "/", n_distinct(donor_sig_m$Gene), "\n")
cat("Direction (row-per-variant): down", sum(rm_sig$carrier_beta < 0), "| up", sum(rm_sig$carrier_beta > 0), "\n")
