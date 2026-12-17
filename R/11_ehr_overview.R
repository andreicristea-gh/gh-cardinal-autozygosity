# =============================================================================
# EHR phenotypes: overview of the Cardinal phenotype data
#
# Thesis: Chapter IV, 4.2.1 and Supplementary Figure S.1
#
# Requires 05_variant_tables.R (cfg$lofs_complete).
# Inputs : cfg$ehr_long_format (donor x ICD-10 code, 0/1),
#          cfg$ehr_disease_info (per-phenotype counts, ages and categories),
#          cfg$lofs_complete, cfg$missense_homs_55k
# Outputs: OUT_DIR/phenotype_categories_summary.csv, phenotype_list_by_category.csv
#          FIG_DIR/phenotype_overview.png/.pdf (Figure S.1), diagnoses_per_donor,
#          age_at_diagnosis_by_category, donors_per_phenotype (.png/.pdf)
# Aggregate counts only; check the TRE export rules before exporting the CSVs.
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

dt <- read.csv(cfg$ehr_long_format, sep = "\t", header = TRUE)
all_lof_variants <- read.csv(cfg$lofs_complete)
missense <- fread(cfg$missense_homs_55k)

# ---- 1. Structure of the phenotype file -----------------------------------
cat("Rows:", nrow(dt), " | Columns:", ncol(dt), "\n")

meta <- c("nhs_number", "sex", "ethnicity", "date_of_birth")
cat("Missing meta columns:", setdiff(meta, names(dt)), "\n")
dis <- setdiff(names(dt), meta)
cat("Disease columns:", length(dis),
    " | with a dot (4-character):", sum(grepl("\\.", dis)),
    " | without a dot (3-character):", sum(!grepl("\\.", dis)), "\n")

setDT(dt)   # make sure dt is a data.table

## Check the values really are 0/1
vals <- unique(unlist(lapply(dt[, dis, with = FALSE], unique)))
cat("Distinct values in disease columns:",
    paste(sort(vals, na.last = TRUE), collapse = ", "), "\n")

## Donors and duplicates
dt[, nhs_number := as.character(nhs_number)]
cat("Rows:", nrow(dt), " | Unique donors:", uniqueN(dt$nhs_number),
    " | Duplicated IDs:", sum(duplicated(dt$nhs_number)), "\n")

## Diagnoses per donor
m <- as.matrix(dt[, dis, with = FALSE])
m[is.na(m)] <- 0
n_dx <- rowSums(m == 1)

cat("\nDonors with >= 1 diagnosis:", sum(n_dx > 0),
    "(", round(100 * mean(n_dx > 0), 1), "% )\n")
cat("Donors with no diagnosis:", sum(n_dx == 0), "\n")
cat("Diagnoses per donor:\n"); print(summary(n_dx))

# ---- 2. Diagnoses among the analysed carriers -------------------------------
lof_ids  <- unique(as.character(all_lof_variants$pseudonhs))
mis_ids  <- unique(as.character(missense$pseudonhs))
all_ids  <- union(lof_ids, mis_ids)

cat("Donors with >=1 pLoF:", length(lof_ids),
    " | >=1 missense:", length(mis_ids),
    " | union:", length(all_ids), "\n")

## How many of them are found in the phenotype file?
cat("Matched in EHR file - pLoF:", sum(lof_ids %in% dt$nhs_number),
    " | missense:", sum(mis_ids %in% dt$nhs_number),
    " | union:", sum(all_ids %in% dt$nhs_number), "\n")

## Donors with >= 1 diagnosis, per set
cov <- function(ids, label) {
  sel <- dt$nhs_number %in% ids
  cat(label, ": ", sum(n_dx[sel] > 0), " of ", sum(sel),
      " (", round(100 * mean(n_dx[sel] > 0), 1), "%) have >= 1 diagnosis\n", sep = "")
}
cov(lof_ids, "pLoF carriers   ")
cov(mis_ids, "Missense carriers")
cov(all_ids, "All analysed    ")

cat("Duplicated IDs in phenotype file:", sum(duplicated(dt$nhs_number)), "\n")

# ---- 3. Phenotypes by category (Supplementary Figure S.1) -------------------
di <- read.csv(cfg$ehr_disease_info, sep = "\t",
               stringsAsFactors = FALSE, check.names = FALSE)
d  <- as.data.table(di)

need <- c("disease_extended", "category_short", "n_id", "n_id_male", "n_id_female",
          "min_age", "max_age", "min_age_male", "max_age_male",
          "min_age_female", "max_age_female")
cat("Missing columns:", setdiff(need, names(d)), "\n")

## Blank categories assigned by organ system; label fix
fix <- c("Idiopathic gout"                                         = "Musculoskeletal system",
         "SLE (Finngen)"                                           = "Musculoskeletal system",
         "Left ventricular outflow tract obstruction (LVOTO)"      = "Circulatory system",
         "Cystic kidney disease"                                   = "Genitourinary system",
         "Congenital malformations of genital organs"              = "Genitourinary system",
         "Other congenital malformations of the digestive system"  = "Digestive system")
idx <- match(d$disease_extended, names(fix))
d$category_short[!is.na(idx)] <- fix[idx[!is.na(idx)]]
d$disease_extended[d$disease_extended == "SLE (Finngen)"] <- "Systemic lupus erythematosus"

cat("Still blank:", sum(is.na(d$category_short) | trimws(d$category_short) == ""),
    " (should be 0)\n")

## Overall counts
cat("Phenotypes:", uniqueN(d$disease_extended),
    " | Categories:", uniqueN(d$category_short), "\n")

## Category table
cat_tab <- d[, .(n_diseases = uniqueN(disease_extended),
                 n_records  = sum(n_id, na.rm = TRUE),
                 n_male     = sum(n_id_male, na.rm = TRUE),
                 n_female   = sum(n_id_female, na.rm = TRUE),
                 min_age_dx = suppressWarnings(min(min_age, na.rm = TRUE)),
                 max_age_dx = suppressWarnings(max(max_age, na.rm = TRUE))),
             by = category_short][order(-n_records)]
print(cat_tab)
fwrite(cat_tab, file.path(OUT_DIR, "phenotype_categories_summary.csv"))
fwrite(d[order(category_short, -n_id)], file.path(OUT_DIR, "phenotype_list_by_category.csv"))

## Most / least frequent
cat("\nMost frequent:\n");  print(d[n_id == max(n_id, na.rm = TRUE), .(disease_extended, category_short, n_id, n_id_male, n_id_female)])
cat("\nNumber of phenotypes recorded in a single donor:", sum(d$n_id == 1, na.rm = TRUE), "\n")

## Age at diagnosis range
print(d[, .(all    = paste(min(min_age, na.rm = TRUE),        "to", max(max_age, na.rm = TRUE)),
            male   = paste(min(min_age_male, na.rm = TRUE),   "to", max(max_age_male, na.rm = TRUE)),
            female = paste(min(min_age_female, na.rm = TRUE), "to", max(max_age_female, na.rm = TRUE)))])

## Small counts and sex checks
print(table(cut(d$n_id, c(0, 1, 4, 9, Inf), labels = c("1", "2-4", "5-9", "10+"))))
cat("Phenotypes where male + female != total:",
    sum(d$n_id != d$n_id_male + d$n_id_female, na.rm = TRUE), "\n")
print(table(dt$sex, useNA = "ifany"))

## Plots
ct <- as.data.frame(cat_tab)
long <- data.frame(
  category_short = rep(ct$category_short, 2),
  sex = factor(rep(c("Male", "Female"), each = nrow(ct)), levels = c("Female", "Male")),
  n   = c(ct$n_male, ct$n_female))
long <- long[!is.na(long$n) & !is.na(long$category_short) & long$category_short != "", ]
ord  <- ct$category_short[order(ct$n_records)]
long$category_short <- factor(long$category_short, levels = ord)
ct$category_short   <- factor(ct$category_short,   levels = ord)

theme_thesis <- theme_minimal(base_size = 14) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
        axis.text.y        = element_text(colour = "#0b0b0b", size = 13),   # category names
        axis.text.x        = element_text(colour = "#52514e", size = 12),
        axis.title.x       = element_text(size = 13, margin = margin(t = 8)),
        plot.title.position = "plot",
        plot.title  = element_text(face = "bold", size = 14),
        legend.text = element_text(size = 12),
        legend.position = "top", legend.justification = "left")

pA <- ggplot(long, aes(x = n, y = category_short, fill = sex)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.4) +
  scale_fill_manual(values = c(Male = "#2a78d6", Female = "#eb6834"), breaks = c("Male", "Female")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title = "A.  Donor-phenotype records per category, by sex",
       x = "Number of donor-phenotype records", y = NULL, fill = NULL) +

pB <- ggplot(ct, aes(x = n_diseases, y = category_short)) +
  geom_col(width = 0.7, fill = "#2a78d6") +
  geom_text(aes(label = n_diseases), hjust = -0.25, size = 4.3, colour = "#52514e") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = "B.  Phenotypes per category", x = "Number of phenotypes", y = NULL) +

fig <- pA + pB + plot_layout(widths = c(1.6, 1))
ggsave(file.path(FIG_DIR, "phenotype_overview.pdf"), fig, width = 260, height = 140, units = "mm")
ggsave(file.path(FIG_DIR, "phenotype_overview.png"), fig, width = 260, height = 140, units = "mm", dpi = 300, bg = "white")

# ---- 4. Diagnoses per donor, age at diagnosis, donors per phenotype ---------
meta   <- c("nhs_number", "sex", "ethnicity", "date_of_birth")
codes  <- setdiff(names(dt), meta)
codes4 <- codes[grepl("\\.", codes)]                      # 4-character ICD-10 codes only
cat("All code columns:", length(codes), " | 4-character:", length(codes4), "\n")
use    <- if (length(codes4) > 0) codes4 else codes

m <- as.matrix(as.data.frame(dt)[, use]); m[is.na(m)] <- 0
dx <- data.frame(nhs_number = dt$nhs_number, n_dx = rowSums(m == 1))
dx <- dx[dx$nhs_number %in% all_ids, ]
cat("Donors plotted:", nrow(dx), "\n"); print(summary(dx$n_dx))

pC <- ggplot(dx, aes(x = n_dx)) +
  geom_histogram(binwidth = 1, boundary = -0.5, fill = "#2a78d6", colour = "white", linewidth = 0.3) +
  geom_vline(xintercept = median(dx$n_dx), linetype = "dashed", colour = "#52514e") +
  annotate("text", x = median(dx$n_dx), y = Inf, vjust = 1.5, hjust = -0.1, size = 4.3,
           colour = "#52514e", label = paste0("median = ", median(dx$n_dx))) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "Recorded diagnoses per donor",
       x = "Number of distinct ICD-10 diagnoses (4-character codes)", y = "Number of donors") +
  theme_thesis + theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3))

## Median age at diagnosis per phenotype, by category and sex
min_n <- 5     # set to the G&H airlock threshold
age <- rbind(
  data.frame(category_short = d$category_short, sex = "Male",
             age = d$median_age_male,   n = d$n_id_male),
  data.frame(category_short = d$category_short, sex = "Female",
             age = d$median_age_female, n = d$n_id_female))
age <- age[!is.na(age$age) & !is.na(age$n) & age$n >= min_n, ]
age$sex <- factor(age$sex, levels = c("Male", "Female"))
age$category_short <- factor(age$category_short, levels = ord)
cat("Phenotype-sex points plotted (n >=", min_n, "):", nrow(age), "\n")

pD <- ggplot(age, aes(x = age, y = category_short, colour = sex)) +
  geom_point(position = position_dodge(width = 0.6), size = 2.6, alpha = 0.75) +
  scale_colour_manual(values = c(Male = "#2a78d6", Female = "#eb6834")) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.03))) +
  labs(title = "Median age at diagnosis per phenotype",
       x = "Median age at diagnosis (years)", y = NULL, colour = NULL) +

## Donors per phenotype
pE <- ggplot(d[!is.na(d$n_id) & d$n_id > 0, ], aes(x = n_id)) +
  geom_histogram(bins = 25, fill = "#2a78d6", colour = "white", linewidth = 0.3) +
  scale_x_log10(breaks = c(1, 2, 5, 10, 20, 50, 100, 200, 500)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "Number of donors per phenotype",
       x = "Donors with the phenotype (log scale)", y = "Number of phenotypes") +
  theme_thesis + theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3))

ggsave(file.path(FIG_DIR, "diagnoses_per_donor.png"),          pC, width = 170, height = 120, units = "mm", dpi = 300)
ggsave(file.path(FIG_DIR, "age_at_diagnosis_by_category.png"), pD, width = 190, height = 160, units = "mm", dpi = 300)
ggsave(file.path(FIG_DIR, "donors_per_phenotype.png"),         pE, width = 170, height = 120, units = "mm", dpi = 300)
ggsave(file.path(FIG_DIR, "diagnoses_per_donor.pdf"),          pC, width = 170, height = 120, units = "mm")
ggsave(file.path(FIG_DIR, "age_at_diagnosis_by_category.pdf"), pD, width = 190, height = 160, units = "mm")
ggsave(file.path(FIG_DIR, "donors_per_phenotype.pdf"),         pE, width = 170, height = 120, units = "mm")
