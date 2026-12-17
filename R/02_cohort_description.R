# =============================================================================
# Cohort description: age, sex, ethnicity and recruitment year
#
# Thesis: Chapter II, 2.3.1 (Figures 2.3.1-1 and 2.3.1-2)
#
# Inputs : cfg$questionnaire_2025, cfg$lab_collector
# Outputs: FIG_DIR/Fig_2.3.1_*.png
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(lubridate)
})

ethnicity   <- read.csv(cfg$questionnaire_2025)
recruitment <- fread(cfg$lab_collector)

ethnicity <- ethnicity %>%
  mutate(ethnicity = case_when(
    S1QST_EthnicGroup == 1 ~ "British - Bangladeshi",
    S1QST_EthnicGroup == 2 ~ "British - Pakistani",
    S1QST_EthnicGroup == 3 ~ "Other (White-British)",
    is.na(S1QST_EthnicGroup) ~ "Other (White - British)"
  )) %>%
  rename(Birth = "S1QST_MM.YYYY_ofBirth")
recruitment <- recruitment %>% rename(recruitment_date = "LABCO_YYYY-MM_DateInLab")

ethnicity$birth_month <- as.integer(substr(ethnicity$Birth, 1, 2))   # mm-yyyy
ethnicity$birth_year  <- as.integer(substr(ethnicity$Birth, 4, 7))
recruitment$recruit_year  <- as.integer(substr(recruitment$recruitment_date, 1, 4))   # yyyy-mm
recruitment$recruit_month <- as.integer(substr(recruitment$recruitment_date, 6, 7))

# IDs are read as numbers; format both without scientific notation before joining
ethnicity <- ethnicity %>%
  mutate(S1QST_Oragene_ID = trimws(format(format(S1QST_Oragene_ID, scientific = FALSE, trim = TRUE),
                                          scientific = FALSE)))
recruitment <- recruitment %>%
  mutate(LABCO_OrageneID = trimws(format(LABCO_OrageneID, scientific = FALSE)))

ethnicity <- ethnicity %>%
  left_join(recruitment %>% select(LABCO_OrageneID, recruit_month, recruit_year, recruitment_date),
            by = c("S1QST_Oragene_ID" = "LABCO_OrageneID")) %>%
  mutate(recruitment_parsed = ym(recruitment_date),
         birth_parsed = my(Birth),
         age = year(recruitment_parsed) - year(birth_parsed) +
           (month(recruitment_parsed) - month(birth_parsed)) / 12) %>%
  select(-recruitment_parsed, -birth_parsed) %>%
  mutate(sex = case_when(S1QST_Gender == 1 ~ "Male", S1QST_Gender == 2 ~ "Female"))

ethnicity_plot <- ethnicity %>%
  mutate(recruit_year = as.integer(recruit_year),
         sex = recode(as.character(sex), "M" = "Male", "F" = "Female", .default = as.character(sex)),
         ancestry_sex = paste(ethnicity, sex))

# ---- Plot style -------------------------------------------------------------
large_plot_theme <- theme_minimal(base_size = 17) +
  theme(plot.title = element_text(size = 23, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 16, hjust = 0.5),
        axis.title = element_text(size = 19, face = "bold"),
        axis.text = element_text(size = 15),
        legend.title = element_text(size = 17, face = "bold"),
        legend.text = element_text(size = 14),
        legend.position = "right",
        panel.grid.minor = element_blank())

# ---- Age at recruitment by ethnicity and sex --------------------------------
age_data <- ethnicity_plot %>% filter(!is.na(age), !is.na(ancestry_sex))
age_medians <- age_data %>%
  group_by(ancestry_sex) %>%
  summarise(median_age = median(age, na.rm = TRUE), .groups = "drop")

age_density_plot <- ggplot(age_data, aes(x = age, colour = ancestry_sex, group = ancestry_sex)) +
  geom_density(linewidth = 1.4, adjust = 1, na.rm = TRUE) +
  geom_vline(data = age_medians, aes(xintercept = median_age, colour = ancestry_sex),
             linewidth = 1.1, linetype = "dashed", show.legend = FALSE) +
  scale_colour_brewer(palette = "Dark2") +
  labs(title = "Age Distribution by Ethnicity and Sex",
       subtitle = "Dashed vertical lines indicate group medians",
       x = "Age at Recruitment (years)", y = "Density", colour = "Ethnicity and Sex") +
  large_plot_theme

# ---- Number of donors by ethnicity and sex ----------------------------------
donor_counts <- ethnicity_plot %>%
  filter(!is.na(ancestry_sex)) %>%
  count(ancestry_sex, name = "number_of_donors")

donor_count_plot <- ggplot(donor_counts,
                           aes(x = reorder(ancestry_sex, -number_of_donors), y = number_of_donors, fill = ancestry_sex)) +
  geom_col(width = 0.75, show.legend = FALSE) +
  geom_text(aes(label = number_of_donors), vjust = -0.4, size = 5.5, fontface = "bold") +
  scale_fill_brewer(palette = "Dark2") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Number of Donors by Ethnicity and Sex", x = "Ethnicity and Sex", y = "Number of Donors") +
  large_plot_theme +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 14))

# ---- Recruitment year by ethnicity and sex ----------------------------------
rec_data <- ethnicity_plot %>% filter(!is.na(recruit_year), !is.na(ancestry_sex))
recruitment_year_medians <- rec_data %>%
  group_by(ancestry_sex) %>%
  summarise(median_recruitment_year = median(recruit_year, na.rm = TRUE), .groups = "drop")

recruitment_year_plot <- ggplot(rec_data, aes(x = recruit_year, colour = ancestry_sex, group = ancestry_sex)) +
  geom_density(linewidth = 1.4, adjust = 0.8, na.rm = TRUE) +
  geom_vline(data = recruitment_year_medians, aes(xintercept = median_recruitment_year, colour = ancestry_sex),
             linewidth = 1.1, linetype = "dashed", show.legend = FALSE) +
  scale_colour_brewer(palette = "Dark2") +
  scale_x_continuous(breaks = seq(min(ethnicity_plot$recruit_year, na.rm = TRUE),
                                  max(ethnicity_plot$recruit_year, na.rm = TRUE), by = 1)) +
  labs(title = "Recruitment-Year Distribution by Ethnicity and Sex",
       subtitle = "Dashed vertical lines indicate group medians",
       x = "Year of Recruitment", y = "Density", colour = "Ethnicity and Sex") +
  large_plot_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 15))

ggsave(file.path(FIG_DIR, "Fig_2.3.1_donors_by_ethnicity_sex.png"), donor_count_plot, width = 12, height = 8, dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Fig_2.3.1_age_by_ethnicity_sex.png"), age_density_plot, width = 12, height = 8, dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Fig_2.3.1_recruitment_year.png"), recruitment_year_plot, width = 12, height = 8, dpi = 300, bg = "white")
