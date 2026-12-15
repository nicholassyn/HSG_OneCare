# Figure 1 and Table 1. Cohort selection, screening eligibility and baseline characteristics
# Reanalysis from the raw encounter file. Keep clinical data and outputs private.
# In RStudio, click Source and select the merged encounter CSV.
# To reuse a path, enter it between the quotes, e.g. "D:/Data/encounters.csv".
csv_file <- ""

# Install once if needed. Remove the # on the next line and run it.
# install.packages(c("readr", "dplyr", "tidyr", "stringr", "lubridate", "tibble", "janitor", "ggplot2"))
library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(lubridate)
library(tibble)
library(ggplot2)

# Study settings ----
STUDY_START_DATE <- as.Date("2023-01-01")
HSG_START_DATE <- as.Date("2023-07-01")
STUDY_END_DATE <- as.Date("2025-12-31")
FIG_DPI <- 250
# Use a validated composite column here if available. Otherwise use IHD or stroke.
CHRONIC_CVD_COLUMN <- NULL

# Read the raw data, keeping leading zeroes in patient identifiers ----
if (csv_file == "" && interactive()) csv_file <- file.choose()
if (csv_file == "") csv_file <- "all_encounters_long_merged.csv"
if (!file.exists(csv_file)) stop("Set csv_file at the top of the script to the encounter CSV.")

OUT_DIR <- file.path(dirname(csv_file), "HSG_results",
                     paste0("Figure_1_", format(Sys.time(), "%Y%m%d_%H%M%S")))
if (!dir.create(OUT_DIR, recursive = TRUE)) stop("Cannot create output folder ", OUT_DIR)

d <- read_csv(csv_file, col_types = cols(.default = col_character()),
              na = c("", "NA", "N/A", "NULL", "NaN", "nan"), show_col_types = FALSE)
if (nrow(problems(d)) > 0) stop("Check the column counts and quotation marks in the CSV.")
d <- janitor::clean_names(d)
if (!"enrolment_date" %in% names(d) && "enrollment_date" %in% names(d)) {
  d$enrolment_date <- d$enrollment_date
}
if (!"de_enrolment_date" %in% names(d) && "de_enrollment_date" %in% names(d)) {
  d$de_enrolment_date <- d$de_enrollment_date
}

# Ignore year-end snapshots when identifying the date of enrolment.
status_columns <- grep("enrol(l)?ment_status", names(d), value = TRUE)
status_columns <- status_columns[!grepl("as_of|asof|31_dec|31dec", status_columns)]
if (!any(c("enrolment_date", "encounter_kind", status_columns) %in% names(d))) {
  stop("The file has no date, encounter type or changing status to identify enrolment.")
}

required <- c("patient", "encounter_date", "c_year_of_birth", "citizenship_status",
              "gender", "clinic", "diabetes", "hypertension", "lipid_disorder")
if (is.null(CHRONIC_CVD_COLUMN)) {
  required <- c(required, "stroke")
} else {
  required <- c(required, CHRONIC_CVD_COLUMN)
}
absent <- setdiff(required, names(d))
if (length(absent) > 0) stop("Missing columns: ", paste(absent, collapse = ", "))

# Several names can refer to the same condition.
ihd_names <- c("ischaemic_heart_disease", "ischemic_heart_disease", "ihd")
kidney_names <- c("nephritis_nephrosis", "chronic_kidney_disease", "ckd")
if (!any(ihd_names %in% names(d))) stop("Missing ischaemic heart disease indicator.")
conditions <- c("pre_diabetes", "diabetes", "hypertension", "lipid_disorder", "asthma",
                "copd", "stroke", "dementia", "osteoarthritis", "parkinsons_disease",
                "benign_prostatic_hyperplasia", "epilepsy", "osteoporosis", "psoriasis",
                "rheumatoid_arthritis", "schizophrenia", "major_depression",
                "bipolar_disorder", "anxiety", "allergic_rhinitis", "gout", "chronic_hepatitis_b")
condition_columns <- unique(c(conditions, ihd_names, kidney_names, CHRONIC_CVD_COLUMN))
demographics <- c("clinic", "gender", "ethnicity", "citizenship_status",
                  "patient_chas_type", "smoker", "c_year_of_birth")

optional <- c("enrolment_date", "de_enrolment_date", "encounter_kind",
              demographics, condition_columns)
source_columns <- names(d)
missing_codes <- c("", "NA", "N/A", "NULL", "NONE", "NIL", "NAN", "UNKNOWN", "MISSING")
columns <- unique(c(required, optional, status_columns))
availability <- tibble(field = columns, in_source = columns %in% source_columns, nonblank_rows = 0L)
for (i in seq_along(columns)) {
  column <- columns[i]
  if (!column %in% source_columns) d[[column]] <- NA_character_
  x <- str_trim(d[[column]])
  if (column != "patient") x <- str_squish(x)
  x[toupper(x) %in% missing_codes] <- NA_character_
  availability$nonblank_rows[i] <- sum(!is.na(x))
  d[[column]] <- x
}
write_csv(availability, file.path(OUT_DIR, "source_fields.csv"))
if (any(!availability$in_source)) message("Some optional fields are missing. See source_fields.csv.")

# Dates may be Excel serial numbers, ISO dates or day/month/year ----
for (column in c("encounter_date", "enrolment_date", "de_enrolment_date")) {
  x <- d[[column]]
  number <- suppressWarnings(as.numeric(x))
  excel <- !is.na(number) & number > 20000 & number < 70000
  parsed <- rep(as.Date(NA), length(x))
  parsed[excel] <- as.Date(floor(number[excel]), origin = "1899-12-30")
  other <- !excel & !is.na(x)
  if (any(other)) {
    parsed[other] <- as.Date(parse_date_time(
      x[other], orders = c("Ymd HMS", "Ymd HM", "Ymd", "dmy HMS", "dmy HM", "dmy",
                           "d b Y", "d B Y", "mdy HMS", "mdy HM", "mdy"),
      tz = "UTC", quiet = TRUE, train = FALSE
    ))
  }
  if (any(!is.na(x) & is.na(parsed))) stop("Check the dates in ", column)
  if (column != "encounter_date") parsed[which(parsed > STUDY_END_DATE)] <- as.Date(NA)
  d[[column]] <- parsed
}
n_raw <- nrow(d)
n_with_id <- sum(!is.na(d$patient))
d <- d %>%
  filter(!is.na(patient), between(encounter_date, STUDY_START_DATE, STUDY_END_DATE)) %>%
  arrange(patient, encounter_date)
if (nrow(d) == 0) stop("No encounters in the study window.")
n_in_window <- nrow(d)

# Identify each patient's first visit, enrolment and de-enrolment ----
# A health plan by itself does not count as enrolment.
for (column in c("encounter_kind", status_columns)) {
  status <- tolower(d[[column]])
  negative <- grepl("\\b(not|never|no|non)\\b|\\b(un|non)[ _-]*enrol", status) |
    grepl("pending|cancel|declin|reject|invit|refus|ineligible|unsuccessful", status)
  left <- grepl("de[ _-]*enrol|withdraw|terminated|ceased", status) & !negative
  joined <- grepl("enrol", status) & !negative & !left
  d$enrolment_date[joined] <- pmin(d$enrolment_date[joined], d$encounter_date[joined], na.rm = TRUE)
  d$de_enrolment_date[left] <- pmin(d$de_enrolment_date[left], d$encounter_date[left], na.rm = TRUE)
}

dates <- d %>%
  group_by(patient) %>%
  summarise(
    first_encounter_date = first(encounter_date),
    raw_enrol = if (all(is.na(enrolment_date))) as.Date(NA) else min(enrolment_date, na.rm = TRUE),
    first_deenrolment_event_date = if (all(is.na(de_enrolment_date))) as.Date(NA) else
      min(de_enrolment_date, na.rm = TRUE),
    .groups = "drop"
  )

# Baseline means all rows on the first recorded visit date.
# Check that the diagnosis fields reflect history known at that visit.
first_day <- semi_join(d, dates, by = c("patient", "encounter_date" = "first_encounter_date"))
p <- dates
for (column in demographics) {
  # If there are conflicting entries, use the most common nonmissing value.
  counts <- first_day %>%
    transmute(patient, value = .data[[column]]) %>%
    filter(!is.na(value)) %>%
    count(patient, value) %>%
    arrange(patient, desc(n), value) %>%
    distinct(patient, .keep_all = TRUE)
  p[[column]] <- counts$value[match(p$patient, counts$patient)]
}

# Assess citizenship separately for each patient. Retain missing citizenship.
cit <- tolower(first_day$citizenship_status)
foreign <- grepl("foreign|work ?pass|work permit|employment pass|\\be ?pass\\b|\\bep\\b|s ?pass", cit) |
  grepl("depend[ae]nt pass|long.?term visit pass|ltvp|non[ -]?resident|non[ -]?singaporean", cit) |
  grepl("non[ -]?(singapore(an)?[ -]?)?citizen", cit)
permanent <- grepl("permanent resident|\\bpr\\b", cit) &
  !grepl("(non|not)[ -]?(a )?(pr\\b|permanent resident)", cit)
p$foreign <- p$patient %in% first_day$patient[foreign & !permanent]

# Count each condition once, even if recorded on several rows or under different names.
no_disease <- c("no", "n", "false", "negative", "absent", "not present",
                "not recorded", "not diagnosed", "not known", "not applicable")
flags <- first_day[, c("patient", condition_columns)]
for (column in condition_columns) {
  x <- tolower(flags[[column]])
  flags[[column]] <- !is.na(x) & !x %in% no_disease & !grepl("^0([.]0+)?$", x)
}
flags <- flags %>%
  group_by(patient) %>%
  summarise(across(everything(), any), .groups = "drop")
flags$ihd_any <- flags$ischaemic_heart_disease | flags$ischemic_heart_disease | flags$ihd
flags$kidney_disease <- flags$nephritis_nephrosis | flags$chronic_kidney_disease | flags$ckd
flags$chronic_cvd <- flags$ihd_any | flags$stroke
if (!is.null(CHRONIC_CVD_COLUMN)) flags$chronic_cvd <- flags[[CHRONIC_CVD_COLUMN]]
diagnoses <- c(conditions, "ihd_any", "kidney_disease")
flags$chronic_disease_count <- rowSums(flags[, diagnoses])
flags <- select(flags, patient, chronic_disease_count, all_of(diagnoses), chronic_cvd)
names(flags)[-(1:2)] <- paste0("patient_", names(flags)[-(1:2)], "_flag")
p <- left_join(p, flags, by = "patient")

# Define the observation windows and apply the study criteria ----
p <- p %>%
  mutate(
    pre = first_encounter_date < HSG_START_DATE,
    hsg_enrolled = !is.na(raw_enrol),
    hsg_deenrolled = !is.na(first_deenrolment_event_date),
    effective_enrolment = case_when(
      raw_enrol < HSG_START_DATE & pre ~ as.Date("2023-05-01"),
      raw_enrol < HSG_START_DATE & !pre ~ first_encounter_date,
      TRUE ~ raw_enrol
    ),
    birth_year = suppressWarnings(as.numeric(c_year_of_birth)),
    age_at_reference = year(pmax(first_encounter_date, HSG_START_DATE)) - birth_year,
    obs_start = pmax(first_encounter_date, effective_enrolment, na.rm = TRUE),
    obs_end = coalesce(first_deenrolment_event_date, STUDY_END_DATE)
  )

n_start <- nrow(p)
p <- filter(p, is.finite(age_at_reference), birth_year == floor(birth_year),
            birth_year >= 1000, age_at_reference >= 40)
n_age <- nrow(p)
p <- filter(p, !foreign)
n_citizenship <- nrow(p)
p <- filter(p, !hsg_deenrolled | (hsg_enrolled & raw_enrol <= obs_end & effective_enrolment <= obs_end))
n_sequence <- nrow(p)
p <- filter(p, obs_start <= obs_end)
if (!nrow(p)) stop("No eligible patients. Check the age, citizenship and enrolment fields.")

# Classify patients by first visit before or after July 2023 and by enrolment.
p <- p %>%
  mutate(
    population_detail = case_when(
      pre & hsg_enrolled & !hsg_deenrolled ~ "Ia",
      pre & hsg_enrolled & hsg_deenrolled ~ "Ib",
      pre ~ "II",
      hsg_enrolled ~ "III",
      TRUE ~ "IV"
    ),
    population_short = if_else(population_detail %in% c("Ia", "Ib"), "I", population_detail),
    comparison_group = if_else(hsg_enrolled, "HSG", "Non-HSG"),
    gender_group = case_when(
      tolower(gender) %in% c("f", "female", "woman") ~ "Female",
      tolower(gender) %in% c("m", "male", "man") ~ "Male",
      TRUE ~ "Unknown"
    ),
    female = gender_group == "Female",
    citizenship_group = case_when(
      grepl("permanent resident|\\bpr\\b", tolower(citizenship_status)) ~ "Permanent resident",
      grepl("citizen|singaporean", tolower(citizenship_status)) ~ "SG Citizen",
      TRUE ~ "Unknown"
    ),
    ethnicity_group = case_when(
      grepl("chinese", tolower(ethnicity)) ~ "Chinese",
      grepl("malay", tolower(ethnicity)) ~ "Malay",
      grepl("indian", tolower(ethnicity)) ~ "Indian",
      is.na(ethnicity) ~ "Unknown",
      TRUE ~ "Other"
    ),
    chas_group = case_when(
      grepl("blue", tolower(patient_chas_type)) ~ "CHAS Blue",
      grepl("orange", tolower(patient_chas_type)) ~ "CHAS Orange",
      grepl("green", tolower(patient_chas_type)) ~ "CHAS Green",
      is.na(patient_chas_type) ~ "Unknown",
      TRUE ~ "No/Other CHAS"
    ),
    smoking_group = case_when(
      grepl("ex|former", tolower(smoker)) ~ "Ex-smoker",
      grepl("current", tolower(smoker)) ~ "Current smoker",
      grepl("never", tolower(smoker)) ~ "Never smoker",
      TRUE ~ "Unknown"
    )
  )
stopifnot(!anyDuplicated(p$patient))

# Exclude pre-existing disease from cardiovascular screening only.
# Keep these patients in the cohort for all other applicable care processes.
p <- p %>%
  mutate(
    denom_cvrf = !(patient_diabetes_flag | patient_hypertension_flag |
                     patient_lipid_disorder_flag | patient_chronic_cvd_flag),
    denom_women_40_69 = female & between(age_at_reference, 40, 69),
    denom_women_50_69 = female & between(age_at_reference, 50, 69),
    denom_age_ge50 = age_at_reference >= 50,
    vaccination_eligible_flag = age_at_reference >= 65 | patient_diabetes_flag |
      patient_ihd_any_flag | patient_asthma_flag | patient_copd_flag,
    monitoring_eligible_flag = patient_diabetes_flag | patient_hypertension_flag |
      patient_lipid_disorder_flag | patient_ihd_any_flag | patient_kidney_disease_flag
  )

eligibility <- p %>%
  group_by(comparison_group) %>%
  summarise(
    all_patients = n(), diabetes = sum(patient_diabetes_flag),
    hypertension = sum(patient_hypertension_flag), lipid_disorder = sum(patient_lipid_disorder_flag),
    chronic_cvd = sum(patient_chronic_cvd_flag),
    free_of_first_three = sum(!patient_diabetes_flag & !patient_hypertension_flag & !patient_lipid_disorder_flag),
    excluded_by_cvd_alone = free_of_first_three - sum(denom_cvrf),
    excluded_any = sum(!denom_cvrf), cvrf_eligible = sum(denom_cvrf), .groups = "drop"
  )
write_csv(eligibility, file.path(OUT_DIR, "cardiovascular_screening_eligibility.csv"))

# Cohort flow. Patient counts and encounter counts have different denominators.
flow <- tibble(
  step = c("Patients in study period", "Eligible age", "Eligible citizenship",
           "Valid enrolment sequence", "Final analytic cohort"),
  n = c(n_start, n_age, n_citizenship, n_sequence, nrow(p))
)
d <- d %>%
  inner_join(select(p, patient, obs_end, population_short), by = "patient") %>%
  filter(encounter_date <= obs_end)
pd <- distinct(d, patient, encounter_date, population_short)
p <- left_join(p, count(d, patient, name = "n_encounter_rows"), by = "patient")
row_flow <- tibble(
  step = c("Source", "Valid patient identifier", "Encounter within study",
           "Eligible through censoring", "Distinct patient dates"),
  n = c(n_raw, n_with_id, n_in_window, nrow(d), nrow(pd))
)
write_csv(row_flow, file.path(OUT_DIR, "encounter_flow.csv"))

# Table 1. First check the patient and encounter-date identifiers. ----
stopifnot(
  nrow(p) > 0, !anyDuplicated(p$patient),
  all(p$population_short %in% c("I", "II", "III", "IV")),
  all(pd$patient %in% p$patient),
  !anyDuplicated(pd[c("patient", "encounter_date")])
)

# Each excluded patient may have several diagnoses.
check <- p %>% transmute(
  diabetes = patient_diabetes_flag, hypertension = patient_hypertension_flag,
  lipid_disorder = patient_lipid_disorder_flag,
  chronic_cvd = patient_chronic_cvd_flag, eligible = denom_cvrf
)
excluded <- with(check, diabetes | hypertension | lipid_disorder | chronic_cvd)
stopifnot(all(check$eligible == !excluded))

population <- c("I", "II", "III", "IV")
groups <- c(
  list(Overall = population, HSG = c("I", "III"), `Non-HSG` = c("II", "IV")),
  setNames(as.list(population), paste("Population", population))
)

# Keep a row for every observed category, even if it is absent in one group.
categories <- c(
  gender_group = "Sex", ethnicity_group = "Ethnicity",
  citizenship_group = "Citizenship", chas_group = "CHAS",
  smoking_group = "Smoking"
)
flags <- list()
for (var in names(categories)) {
  x <- as.character(p[[var]])
  x[is.na(x) | !nzchar(x)] <- "Unknown"
  for (level in sort(unique(x))) {
    flags[[paste(categories[[var]], level, sep = ", ")]] <- x == level
  }
}
diagnoses <- c(
  patient_diabetes_flag = "Diabetes",
  patient_pre_diabetes_flag = "Prediabetes",
  patient_hypertension_flag = "Hypertension",
  patient_lipid_disorder_flag = "Lipid disorder",
  patient_chronic_cvd_flag = "Chronic cardiovascular disease",
  patient_ihd_any_flag = "Ischaemic heart disease",
  patient_kidney_disease_flag = "Kidney disease",
  patient_asthma_flag = "Asthma",
  patient_copd_flag = "COPD"
)
for (var in names(diagnoses)) flags[[diagnoses[[var]]]] <- p[[var]]

# Prepare a column for each patient group. Keep unrounded values in a second file.
detail <- tibble()
for (label in names(groups)) {
  codes <- groups[[label]]
  take <- p$population_short %in% codes
  n_patients <- sum(take)
  totals <- c(
    "Patients, n" = n_patients,
    "Analytic encounter rows, n" = sum(p$n_encounter_rows[take]),
    "Unique patient-dates, n" = sum(pd$population_short %in% codes)
  )
  rows <- tibble(Characteristic = names(totals), n = unname(totals),
                 display = as.character(totals))

  # For age and disease count, report the mean and standard deviation.
  continuous <- list(
    "Age at reference, years" = p$age_at_reference[take],
    "Chronic disease count" = p$chronic_disease_count[take]
  )
  for (item in names(continuous)) {
    values <- continuous[[item]]
    values <- values[is.finite(values)]
    avg <- NA_real_
    std <- NA_real_
    printed <- NA_character_
    if (length(values) > 0) {
      avg <- mean(values)
      printed <- sprintf("%.1f (not estimable)", avg)
    }
    if (length(values) > 1) {
      std <- sd(values)
      printed <- sprintf("%.1f (%.1f)", avg, std)
    }
    rows <- bind_rows(rows, tibble(
      Characteristic = paste(item, "mean (SD)", sep = ", "),
      n = length(values), mean = avg, sd = std, display = printed
    ))
  }

  # Each percentage uses the number of patients in this column as its denominator.
  for (item in names(flags)) {
    number <- sum(flags[[item]][take], na.rm = TRUE)
    pct <- NA_real_
    printed <- NA_character_
    if (n_patients > 0) {
      pct <- 100 * number / n_patients
      printed <- sprintf("%d (%.1f)", number, pct)
    }
    rows <- bind_rows(rows, tibble(
      Characteristic = paste(item, "n (%)", sep = ", "),
      n = number, denominator = n_patients, percent = pct, display = printed
    ))
  }
  rows$group <- label
  detail <- bind_rows(detail, rows)
}

detail <- relocate(detail, group)
wide <- detail %>%
  select(Characteristic, group, display) %>%
  tidyr::pivot_wider(names_from = group, values_from = display)
write_csv(wide, file.path(OUT_DIR, "table1_raw.csv"))
write_csv(detail, file.path(OUT_DIR, "table1_numeric.csv"))

# Figure 1A. Count the patients and encounter rows in each population ----
counts <- tibble(population_group = c("I", "II", "III", "IV")) %>%
  left_join(
    p %>% group_by(population_short) %>%
      summarise(patients = n(), encounters = sum(n_encounter_rows), .groups = "drop"),
    by = c("population_group" = "population_short")
  ) %>%
  mutate(patients = coalesce(patients, 0L), encounters = coalesce(encounters, 0))
stopifnot(sum(counts$patients) == nrow(p))
write_csv(counts, file.path(OUT_DIR, "population_counts.csv"))

# Population I-IV partition the final cohort.
flow_counts <- bind_rows(
  flow %>% select(step, n) %>% mutate(stage = "Cohort selection"),
  counts %>% transmute(step = paste("Population", population_group),
                      n = patients, stage = "Population")
)
write_csv(flow_counts, file.path(OUT_DIR, "figure1_flow_counts.csv"))
flow_counts$category <- str_wrap(flow_counts$step, width = 47)
flow_counts$category <- factor(flow_counts$category, levels = rev(unique(flow_counts$category)))
flow_plot <- ggplot(flow_counts, aes(n, category)) +
  geom_col(fill = "#276780", width = 0.72) +
  geom_text(aes(label = format(n, big.mark = ",", trim = TRUE)), hjust = -0.12, size = 3.2) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.21))) +
  facet_grid(rows = vars(stage), scales = "free_y", space = "free_y") +
  labs(x = "Patients", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
ggsave(file.path(OUT_DIR, "figure1A_raw.png"), flow_plot, width = 9,
       height = max(5, 0.42 * nrow(flow_counts) + 1), dpi = FIG_DPI, bg = "white")

# Figure 1D. Report eligibility separately for each service. The overlap file
# shows how many people had each combination of baseline exclusion diagnoses.
overlap <- check %>% count(diabetes, hypertension, lipid_disorder, chronic_cvd, eligible)
write_csv(overlap, file.path(OUT_DIR, "figure1D_cvrf_exclusion_overlap.csv"))

den <- c(
  "Women 40-69" = sum(p$denom_women_40_69),
  "Women 50-69" = sum(p$denom_women_50_69),
  "No recorded diabetes, hypertension, lipid disorder or chronic CVD at baseline" = sum(p$denom_cvrf),
  "Age >=50" = sum(p$denom_age_ge50),
  "Vaccine-eligible" = sum(p$vaccination_eligible_flag),
  "Asthma" = sum(p$patient_asthma_flag),
  "Lipid disorder" = sum(p$patient_lipid_disorder_flag),
  "Hypertension" = sum(p$patient_hypertension_flag),
  "Diabetes" = sum(p$patient_diabetes_flag)
)
denominators <- tibble(category = names(den), n = unname(den))
write_csv(denominators, file.path(OUT_DIR, "figure1D_denominators.csv"))
denominators$category <- str_wrap(denominators$category, width = 47)
denominators$category <- factor(denominators$category, levels = rev(unique(denominators$category)))
den_plot <- ggplot(denominators, aes(n, category)) +
  geom_col(fill = "#276780", width = 0.72) +
  geom_text(aes(label = format(n, big.mark = ",", trim = TRUE)), hjust = -0.12, size = 3.2) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.21))) +
  labs(x = "Eligible patients", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
ggsave(file.path(OUT_DIR, "figure1D_raw.png"), den_plot,
       width = 10, height = 5, dpi = FIG_DPI, bg = "white")

message("Figure 1 results saved in ", normalizePath(OUT_DIR, winslash = "/"))
