# =============================================================================
# Rare-variant tables for Cardinal donors: genotypes, zygosity and ROH status
#
# Thesis: Chapter III, 3.2.1-3.2.2 (variant sets), Chapter IV inputs
#
# Builds the pLoF table for Cardinal donors (all HC and LC pLoFs from the 55k
# release plus the LoFs called in-house), adds alternate-allele counts from the
# 54k exome pgen, classifies zygosity (het / hom / hemizygous on chrX in males)
# and labels each carrier observation as inside or outside an ROH of that
# donor (array-based ROHs, Genes & Health consortium release), or as not
# assessable (chrX, or no array ROH data). The same ROH labelling is applied to
# the homozygous missense variants.
#
# Inputs : cfg$cardinal_master_table, cfg$all_lofs_55k, cfg$lof_produced_genotypes,
#          cfg$exome_covariates_55k, cfg$lof_genotypes_54k, cfg$exome_pgen_54k,
#          cfg$missense_homs_55k, cfg$consortium_roh_segments, cfg$consortium_roh_donors
# Outputs: cfg$lofs_complete
#          OUT_DIR/lof_roh_cardinal.rds      (pLoF carrier observations)
#          OUT_DIR/missense_roh_cardinal.rds (homozygous missense carrier observations)
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})
options(scipen = 999)

mastertable <- read.csv(cfg$cardinal_master_table, sep = "\t", header = TRUE)

# ---- 1. pLoF table for Cardinal donors --------------------------------------
all_lofs <- fread(cfg$all_lofs_55k, header = TRUE)
colnames(all_lofs)[colnames(all_lofs) == "ID"] <- "varID"

# pLoF genotypes called in-house (variant, sample, genotype); first row holds the header
produced_vars <- fread(cfg$lof_produced_genotypes, header = FALSE)
produced_vars <- produced_vars[-1, ]
colnames(produced_vars) <- c("var", "sampleID", "genotype")
produced_vars$varID <- gsub(":", "_", produced_vars$var)
produced_vars$sampleID <- gsub("^GNH-", "", produced_vars$sampleID)
all_lofs <- merge(all_lofs, produced_vars[, c("varID", "sampleID")], by = "varID", all.x = TRUE)

all_lofs$in.cardinal <- ifelse(all_lofs$sampleID %in% mastertable$sampleID, 1, 0)
all_lofs <- subset(all_lofs, in.cardinal == 1)

covars <- fread(cfg$exome_covariates_55k, header = TRUE)
colnames(covars)[colnames(covars) == "OrageneID"] <- "sampleID"
colnames(covars)[colnames(covars) == "PseudoNHS_2024-07-10"] <- "pseudonhs"
covars$sampleID <- as.character(covars$sampleID)
all_lofs <- merge(all_lofs, covars[, c("sampleID", "PCA_assigned_ethnicity", "pseudonhs", "S1QST_Gender", "AgeAtRecruitment",
                                       paste0("GNH_MAFgt0.01_PC", 1:20))],
                  by = "sampleID", all.x = TRUE)
colnames(all_lofs)[colnames(all_lofs) == "S1QST_Gender"] <- "sex"
colnames(all_lofs)[colnames(all_lofs) == "AgeAtRecruitment"] <- "age"
colnames(all_lofs)[colnames(all_lofs) == "PCA_assigned_ethnicity"] <- "ethnicity"

# keep donors with a usable exome (linked pseudo-NHS number)
all_lofs <- all_lofs[!is.na(all_lofs$pseudonhs), ]
write.csv(all_lofs, file = cfg$lofs_complete, row.names = FALSE)

lof <- read.csv(cfg$lofs_complete)
missense <- fread(cfg$missense_homs_55k)
names(mastertable)[1] <- "vacutainer_id"
names(mastertable)[names(mastertable) == "pseudoNHS_2023.03.03_and_2023_06_20"] <- "pseudo_nhs_number"

# ---- 2. ROH data available for Cardinal donors ------------------------------
all_froh <- read.table(cfg$consortium_roh_segments, header = TRUE, stringsAsFactors = FALSE)
indiv    <- read.table(cfg$consortium_roh_donors, header = TRUE)
froh <- all_froh %>%
  group_by(IID) %>%
  summarise(n_roh = n(), sroh_kb = sum(KB), froh = sum(KB) / 3e6, .groups = "drop")

card <- mastertable %>%
  distinct(pseudo_nhs_number, .keep_all = TRUE) %>%
  mutate(array_id = X51kGSAchipTOPMED.r3)

cat("Unique Cardinal donors:     ", nrow(card), "\n")
cat("  with array ID:            ", sum(!is.na(card$array_id)), "\n")
cat("  with >=1 ROH in all_froh: ", sum(card$array_id %in% froh$IID), "\n")

no_roh <- card$array_id[!card$array_id %in% froh$IID]

cat("Cardinal donors in .hom.indiv:   ", sum(card$array_id %in% indiv$IID), "\n")
cat("The 113 in .hom.indiv:           ", sum(no_roh %in% indiv$IID), "\n")
cat("  of which NSEG == 0:            ", sum(indiv$NSEG[indiv$IID %in% no_roh] == 0), "\n")

# ---- 3. Alternate-allele counts from the exome pgen ---------------------------
hom_vars <- lof %>% filter(AC_Hom > 0) %>% distinct(varID)

cat("pLoF carrier rows:                  ", nrow(lof), "\n")
cat("Unique pLoF variants:               ", n_distinct(lof$varID), "\n")
cat("Variants with AC_Hom == 0 (all het):", n_distinct(lof$varID[lof$AC_Hom == 0]), "\n")
cat("Variants with AC_Hom > 0 (lookup):  ", nrow(hom_vars), "\n")
cat("Carrier rows needing lookup:        ", sum(lof$varID %in% hom_vars$varID), "\n")
cat("Rows on chrX (hemizygous check):    ", sum(lof$CHROM %in% c("X", "chrX")), "\n")

lof_gt <- fread(cfg$lof_genotypes_54k,
                select = c("sampleID", "varID", "GT")) %>%
  distinct()

lof <- lof %>% mutate(sampleID = format(sampleID, scientific = FALSE, trim = TRUE))

lof_gt <- lof_gt %>% mutate(sampleID = sub("^GNH-", "", sampleID))

lof2 <- lof %>% left_join(lof_gt, by = c("sampleID", "varID"))

cat("Rows before / after join:", nrow(lof), "/", nrow(lof2), "\n")
cat("Rows with GT found:      ", sum(!is.na(lof2$GT)), "\n")
print(table(lof2$GT, useNA = "ifany"))
cat("Hom GT where AC_Hom == 0 (should be 0):", sum(lof2$GT %in% c("1/1", "1|1") & lof2$AC_Hom == 0), "\n")
cat("Cardinal rows with GT:", sum(!is.na(lof2$GT) & lof2$in.cardinal %in% c(TRUE, 1, "TRUE", "yes")), "/",
    sum(lof2$in.cardinal %in% c(TRUE, 1, "TRUE", "yes")), "\n")

# extract the genotypes of all pLoF variants in Cardinal carriers
writeLines(unique(lof$varID), file.path(OUT_DIR, "lof_vars.txt"))
write.table(data.frame(FID = 1, IID = paste0("GNH-", unique(lof$sampleID))),
            file.path(OUT_DIR, "lof_samples.txt"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
system(paste(cfg$plink2, "--pfile", cfg$exome_pgen_54k,
             "--extract", file.path(OUT_DIR, "lof_vars.txt"),
             "--keep",    file.path(OUT_DIR, "lof_samples.txt"),
             "--export A-transpose --out", file.path(OUT_DIR, "lof_gt_cardinal")))

tr <- fread(file.path(OUT_DIR, "lof_gt_cardinal.traw"))
m  <- as.matrix(tr[, -(1:6)])
colnames(m) <- sub("^1_GNH-", "", colnames(tr)[-(1:6)])

i <- match(lof2$varID, tr$SNP); j <- match(lof2$sampleID, colnames(m))
d <- m[cbind(i, j)]
lof2$alt_count <- ifelse(tr$COUNTED[i] == lof2$ALT, d, 2 - d)   # count of ALT allele

cat("Variants found in pgen:", sum(unique(lof$varID) %in% tr$SNP), "/", n_distinct(lof$varID), "\n")
print(table(alt_count = lof2$alt_count, LoF = lof2$LoF, useNA = "ifany"))
cat("HC agreement with GT file:", sum(lof2$alt_count == ifelse(lof2$GT == "1/1", 2, 1), na.rm = TRUE),
    "/", sum(!is.na(lof2$GT)), "\n")

# ---- 4. Zygosity (males are hemizygous for chrX variants) --------------------
lof_final <- lof2 %>%
  filter(!is.na(alt_count), alt_count > 0) %>%
  mutate(zygosity = case_when(
    CHROM %in% c("X", "chrX") & sex == 1 & alt_count == 2 ~ "hemi",
    alt_count == 2 ~ "hom",
    TRUE ~ "het"))

print(table(lof_final$zygosity, lof_final$LoF))
cat("Carriers (donors):", n_distinct(lof_final$sampleID), "\n")

# ---- 5. ROH status of each carrier observation -------------------------------
id_map <- mastertable %>%
  transmute(sampleID = sub("^GNH-", "", as.character(X54k_54116exomes)),
            array_id = as.character(X51kGSAchipTOPMED.r3)) %>% distinct()
seg <- all_froh %>% transmute(array_id = IID, chr = sub("^chr", "", as.character(CHR)), start = POS1, end = POS2)

add_roh <- function(df) {
  if (is.numeric(df$sampleID)) df$sampleID <- format(df$sampleID, scientific = FALSE, trim = TRUE)
  df <- df %>% mutate(chr = sub("^chr", "", CHROM), row_id = row_number()) %>% left_join(id_map, by = "sampleID")
  hits <- df %>% select(row_id, array_id, chr, POS) %>%
    inner_join(seg, by = c("array_id", "chr"), relationship = "many-to-many") %>%
    filter(POS >= start, POS <= end) %>% distinct(row_id)
  df %>% mutate(carrier_in_roh = case_when(chr == "X" ~ NA,
                                       !array_id %in% indiv$IID ~ NA,
                                       row_id %in% hits$row_id ~ TRUE,
                                       TRUE ~ FALSE))
}

lof_final <- add_roh(lof_final)

cat("Exome IDs mapping to >1 array ID:", sum(duplicated(id_map$sampleID)), "\n")
cat("pLoF rows:", nrow(lof_final), "\n")
print(table(lof_final$zygosity, lof_final$carrier_in_roh, useNA = "ifany"))

# homozygous missense: Cardinal donors only
mis_final <- missense %>%
  mutate(sampleID = sub("^GNH-", "", as.character(sampleID))) %>%
  filter(sampleID %in% id_map$sampleID) %>%
  add_roh()

cat("Missense rows (Cardinal):", nrow(mis_final), " donors:", n_distinct(mis_final$sampleID), "\n")

psam <- fread(paste0(cfg$exome_pgen_54k, ".psam")) %>% transmute(sampleID = sub("^GNH-", "", IID), sex_wes = SEX)

label_roh <- function(df) df %>% mutate(roh_status = case_when(
  carrier_in_roh %in% TRUE  ~ "in ROH",
  carrier_in_roh %in% FALSE ~ "outside ROH",
  chr == "X"            ~ "not assessable: chrX",
  TRUE                  ~ "not assessable: no array ROH data"))

mis_final <- mis_final %>% left_join(psam, by = "sampleID") %>%
  mutate(zygosity = ifelse(chr == "X" & sex_wes == 1, "hemi", "hom")) %>% label_roh()
lof_final <- lof_final %>% label_roh()

print(table(mis_final$zygosity, mis_final$roh_status))
print(table(lof_final$zygosity, lof_final$roh_status))

saveRDS(lof_final, file.path(OUT_DIR, "lof_roh_cardinal.rds"))
saveRDS(mis_final, file.path(OUT_DIR, "missense_roh_cardinal.rds"))
