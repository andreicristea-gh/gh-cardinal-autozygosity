# =============================================================================
# Donor-level autozygosity table
#
# Thesis: Chapter II, 2.2 (methods) and 2.3.1-2.3.4
#
# Combines the per-donor ROH summary from PLINK (--homozyg) with self-reported
# ethnicity, sex and age at recruitment from the Stage 1 questionnaire and lab
# records, and derives FROH and mean SNP density within ROHs.
#
# Inputs : cfg$plink_roh_segments, cfg$plink_roh_donors, cfg$questionnaire,
#          cfg$lab_collector
# Output : cfg$donor_table  (one row per genotyped donor; used by all Chapter II
#          scripts)
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})
options(scipen = 999)

hom_data <- read.table(cfg$plink_roh_segments, header = TRUE, stringsAsFactors = FALSE)
ind_data <- fread(cfg$plink_roh_donors, header = TRUE)

# ---- Self-reported ethnicity ------------------------------------------------
ethnicity <- fread(cfg$questionnaire, header = TRUE)
colnames(ethnicity)[1] <- "FID"
ethnicity <- ethnicity %>%
  mutate(ethnicity = case_when(
    S1QST_EthnicGroup == 1 ~ "British - Bangladeshi",
    S1QST_EthnicGroup == 2 ~ "British - Pakistani",
    S1QST_EthnicGroup == 3 ~ "Other",
    is.na(S1QST_EthnicGroup) ~ "Other"
  ))

# ---- Age at recruitment (month and year of birth vs. date in lab) ------------
recruitment <- fread(cfg$lab_collector)
colnames(recruitment)[1] <- "FID"
date_df <- merge(ethnicity, recruitment[, c("FID", "LABCO_YYYY-MM_DateInLab")], by = "FID", all.x = TRUE)
colnames(date_df)[2]  <- "Birth"             # mm-yyyy
colnames(date_df)[15] <- "recruitment_date"  # yyyy-mm

date_df$birth_month   <- as.integer(substr(date_df$Birth, 1, 2))
date_df$birth_year    <- as.integer(substr(date_df$Birth, 4, 7))
date_df$recruit_year  <- as.integer(substr(date_df$recruitment_date, 1, 4))
date_df$recruit_month <- as.integer(substr(date_df$recruitment_date, 6, 7))
date_df$age <- date_df$recruit_year - date_df$birth_year
date_df$age <- date_df$age - (date_df$recruit_month < date_df$birth_month)

date_df$FID   <- as.numeric(date_df$FID)
ethnicity$FID <- as.numeric(ethnicity$FID)
ethnicity <- merge(ethnicity, date_df[, c("FID", "age")], by = "FID", all.x = TRUE)
ethnicity <- merge(ethnicity, date_df[, c("FID", "S1QST_Gender")], by = "FID", all.x = TRUE)
ethnicity <- ethnicity %>%
  mutate(sex = case_when(S1QST_Gender.x == 1 ~ "Male", S1QST_Gender.x == 2 ~ "Female"))

# ---- Autozygosity parameters ------------------------------------------------
ind_data$FROH <- ind_data$KB / 3000000           # autosomal genome length 3,000 Mb

average_density <- hom_data %>%
  group_by(IID) %>%
  summarise(avg_density = mean(DENSITY, na.rm = TRUE))
ind_data <- ind_data %>% left_join(average_density, by = "IID")

ind_data$FID <- as.numeric(ind_data$FID)
ind_data <- merge(ind_data, ethnicity[, c("FID", "age", "ethnicity", "sex")], by = "FID", all.x = TRUE)
colnames(ind_data)[12] <- "pseudo_nhs_number"

write.csv(ind_data, file = cfg$donor_table, row.names = FALSE)
