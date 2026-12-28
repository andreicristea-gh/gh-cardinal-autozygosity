# =============================================================================
# Autozygosity and peripheral immune-cell counts
#
# Thesis: Chapter II, 2.2.5 (methods) and 2.3.6 (results, Figures 2.3.6-1 and 2.3.6-2)
#
# For each immune cell type, the absolute cell count is regressed on FROH:
#
#   count ~ FROH + age + sex + self-reported ethnicity + PC1-PC20
#
# in all donors, and then separately in British-Pakistani and British-Bangladeshi
# donors (without the ethnicity term). BH correction across cell types within
# each donor group.
#
# The absolute counts (Sysmex full blood counts x single-cell 10x cell-type
# proportions) were computed by Daniela Zanotti (Soranzo laboratory, Human
# Technopole); that step is not part of this repository.
#
# Inputs : cfg$cell_counts            long table: donor, cell type, absolute count
#          cfg$cardinal_master_table  links the donor IDs to the array IDs
#          cfg$donor_table            FROH, age, sex, ethnicity (01_donor_table.R)
#          cfg$array_pca_eigenvec     genome-wide PCs (PLINK --pca 20)
# Outputs: OUT_DIR/froh_cell_counts.csv
#          FIG_DIR/Fig_2.3.6-1.png, FIG_DIR/Fig_2.3.6-2.png
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ---- Column names in the input files -----------------------------------------
COUNT_ID    <- "donor_id"                   # donor ID in the count table
COUNT_CELL  <- "celltypes_reann_combined"   # cell type
COUNT_VALUE <- "absolute_count"             # absolute count
MASTER_ID   <- "vacutainer_id"              # the same donor ID in the master table (first column)
MASTER_ARRAY <- "X51kGSAchipTOPMED.r3"      # array ID in the master table

FROH_THRESHOLDS <- c(0.025, 0.065)          # low / moderate / high autozygosity (2.3.2)
PCS <- paste0("PC", 1:20)

# ---- 1. One row per donor and cell type ----------------------------------------
counts <- fread(cfg$cell_counts)[, c(COUNT_ID, COUNT_CELL, COUNT_VALUE), with = FALSE]
setnames(counts, c("donor", "cell_type", "count"))
counts[, donor := as.character(donor)]
stopifnot("More than one count per donor and cell type" = !anyDuplicated(counts, by = c("donor", "cell_type")))

master <- as.data.table(read.csv(cfg$cardinal_master_table, sep = "\t", header = TRUE))
setnames(master, 1, "vacutainer_id")
ids <- unique(master[, .(donor = as.character(get(MASTER_ID)), IID = as.character(get(MASTER_ARRAY)))])
ids <- ids[!is.na(donor) & donor != "" & !is.na(IID) & IID != ""]
stopifnot("A donor ID is linked to more than one array ID" = !anyDuplicated(ids$donor))

covariates <- as.data.table(read.csv(cfg$donor_table))[, .(IID = as.character(IID), FROH, age, sex, ethnicity)]
pcs <- fread(cfg$array_pca_eigenvec, header = FALSE)
setnames(pcs, c("FID", "IID", paste0("PC", seq_len(ncol(pcs) - 2))))
pcs <- pcs[, c("IID", PCS), with = FALSE][, IID := as.character(IID)]

d <- merge(counts, ids, by = "donor")
d <- merge(d, covariates, by = "IID")
d <- merge(d, pcs, by = "IID")
stopifnot("A person appears under more than one donor ID" = !anyDuplicated(d, by = c("IID", "cell_type")))
d <- d[complete.cases(d)]
cat("Donors with counts:", uniqueN(counts$donor), "| with array ID:", uniqueN(counts[donor %in% ids$donor, donor]),
    "| with FROH, covariates and PCs:", uniqueN(d$donor), "\n")
stopifnot("No donors left: check the ID columns above" = nrow(d) > 0)

# ---- 2. Linear models ------------------------------------------------------------
fit_group <- function(x, group, with_ethnicity) {
  terms <- c("FROH", "age", "sex", if (with_ethnicity) "ethnicity", PCS)
  res <- x[, {
    ok <- .N > length(terms) + 10 && uniqueN(count) > 1
    s <- if (ok) summary(lm(reformulate(terms, "count"), data = .SD))
    if (ok && "FROH" %in% rownames(s$coefficients)) {
      b <- s$coefficients["FROH", ]
      .(n_donors = .N, beta = b[[1]], se = b[[2]], statistic = b[[3]], p_value = b[[4]])
    } else .(n_donors = .N, beta = NA_real_, se = NA_real_, statistic = NA_real_, p_value = NA_real_)
  }, by = cell_type]
  res[, `:=`(group = group, p_bh = p.adjust(p_value, "BH"))]
  res[order(p_value)]
}

results <- rbind(
  fit_group(d, "All donors", TRUE),
  fit_group(d[ethnicity == "British - Pakistani"], "British-Pakistani", FALSE),
  fit_group(d[ethnicity == "British - Bangladeshi"], "British-Bangladeshi", FALSE))
setcolorder(results, "group")
fwrite(results, file.path(OUT_DIR, "froh_cell_counts.csv"))

cat("\nNominal associations (P < 0.05):\n")
print(results[p_value < 0.05])
cat("\nAssociations after BH correction:", results[p_bh < 0.05, .N], "\n")

# ---- 3. Figures 2.3.6-1 and 2.3.6-2 ------------------------------------------------
# Counts are shown on a log10 scale; zero counts cannot be shown.
plot_counts <- function(x, cells, colours, file, width) {
  x <- x[cell_type %in% names(cells) & count > 0]
  x[, panel := factor(cells[cell_type], levels = cells)]
  p <- ggplot(x, aes(FROH, log10(count))) +
    geom_point(aes(colour = panel), alpha = 0.5, size = 1.4, show.legend = FALSE) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.9) +
    geom_vline(xintercept = FROH_THRESHOLDS, linetype = "dashed", colour = "red") +
    facet_wrap(~ panel, nrow = 1) +
    scale_colour_manual(values = setNames(colours, cells)) +
    labs(x = expression(F[ROH]), y = expression("Absolute cell count (" * log[10] * ")")) +
    theme_minimal(base_size = 12)
  ggsave(file.path(FIG_DIR, file), p, width = width, height = 4.2, dpi = 300, bg = "white")
}

plot_counts(d, c(B_memory_IGHMlow = "IGHM-low memory B cells", B_naive = "Naive B cells", plasma_cells = "Plasma cells"),
            c("#1F77B4", "#FF7F0E", "#2CA02C"), "Fig_2.3.6-1.png", 10)
plot_counts(d[ethnicity == "British - Pakistani"], c(CD4_T_CM = "CD4 central memory T cells", CD8_T_CM = "CD8 central memory T cells"),
            c("#66C2A5", "#D6496F"), "Fig_2.3.6-2.png", 8)
