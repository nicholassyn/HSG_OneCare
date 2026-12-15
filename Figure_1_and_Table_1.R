# Figure 1 and Table 1. Cohort selection, screening eligibility and baseline characteristics
# Healthier SG, OneCare cohort reanalysis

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
# Chronic CVD is defined by recorded IHD or stroke unless a composite indicator is specified.
CHRONIC_CVD_COLUMN <- NULL

# Encounter data, with identifiers retained as text ----
csv_file <- if (interactive()) file.choose() else "all_encounters_long_merged.csv"
if (!file.exists(csv_file)) stop("Encounter file not found: ", csv_file)

OUT_DIR <- file.path(dirname(csv_file), "HSG_results",
                     paste0("Figure_1_", format(Sys.time(), "%Y%m%d_%H%M%S")))
if (!dir.create(OUT_DIR, recursive = TRUE)) stop("Cannot create output folder ", OUT_DIR)

d <- read_csv(csv_file, col_types = cols(.default = col_character()),
              na = c("", "NA", "N/A", "NULL", "NaN", "nan"), show_col_types = FALSE)
if (nrow(problems(d)) > 0) stop("The encounter CSV contains parsing errors.")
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
              demographics, condition_columns, "visits_bmi_bmi")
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
  if (any(!is.na(x) & is.na(parsed))) stop("Unrecognised date in ", column)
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
# Disease flags use diagnoses recorded on that date. Blank fields count as no recorded diagnosis.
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
# For the combined Table 1 row, count people with at least one listed diagnosis.
# Nephritis/nephrosis is specified here separately from the broader kidney flag.
other_conditions <- c(
  "copd", "nephritis_nephrosis", "stroke", "dementia", "osteoarthritis",
  "parkinsons_disease", "benign_prostatic_hyperplasia", "epilepsy", "osteoporosis",
  "psoriasis", "rheumatoid_arthritis", "schizophrenia", "major_depression",
  "bipolar_disorder", "anxiety", "ihd_any", "allergic_rhinitis", "gout", "chronic_hepatitis_b"
)
flags$other_comorbidity <- rowSums(flags[, other_conditions]) > 0
flags <- select(flags, patient, chronic_disease_count, all_of(diagnoses), chronic_cvd, other_comorbidity)
names(flags)[-(1:2)] <- paste0("patient_", names(flags)[-(1:2)], "_flag")
p <- left_join(p, flags, by = "patient")

# Use only recorded BMI on the first encounter date. Take the median if several
# values are available. Leave BMI missing if first measured on a later date.
bmi_day1 <- first_day %>%
  transmute(patient, bmi = suppressWarnings(as.numeric(visits_bmi_bmi))) %>%
  filter(is.finite(bmi), bmi > 0) %>%
  group_by(patient) %>%
  summarise(first_day_bmi = median(bmi), .groups = "drop")
p <- left_join(p, bmi_day1, by = "patient")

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

# Keep separate counts for people and encounter rows after each selection step.
n_start <- nrow(p)
p <- filter(p, is.finite(age_at_reference), birth_year == floor(birth_year),
            birth_year >= 1000, age_at_reference >= 40)
n_age <- nrow(p)
rows_age <- sum(d$patient %in% p$patient)
p <- filter(p, !foreign)
n_citizenship <- nrow(p)
rows_citizenship <- sum(d$patient %in% p$patient)
p <- filter(p, !hsg_deenrolled | (hsg_enrolled & raw_enrol <= obs_end & effective_enrolment <= obs_end))
n_sequence <- nrow(p)
rows_sequence <- sum(d$patient %in% p$patient)
p <- filter(p, obs_start <= obs_end)
if (!nrow(p)) stop("No patients met the age, citizenship and enrolment criteria.")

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
# Count all available rows before restricting the data to eligible patients.
source_months <- d %>%
  count(month = floor_date(encounter_date, "month"), name = "in_window_rows")
d <- d %>%
  inner_join(select(p, patient, obs_end, population_short), by = "patient")
rows_before_censoring <- nrow(d)
eligible_months <- d %>%
  count(month = floor_date(encounter_date, "month"), name = "eligible_before_censoring")

# Reproducible sample of up to 20 timelines per population, including visits after de-enrolment.
set.seed(260626)
sample_p <- p %>%
  group_by(population_short) %>%
  slice_sample(n = 20) %>%
  mutate(track = row_number()) %>%
  ungroup()
sample_rows <- semi_join(d, sample_p, by = "patient")

# Censor all analytical counts and tables at de-enrolment.
d <- filter(d, encounter_date <= obs_end)
pd <- distinct(d, patient, encounter_date, population_short)
p <- left_join(p, count(d, patient, name = "n_encounter_rows"), by = "patient")
row_flow <- tibble(
  step = c("Source", "Valid patient identifier", "Encounter within study",
           "Eligible age", "Eligible citizenship", "Valid enrolment sequence",
           "Eligible before censoring", "Eligible through censoring", "Distinct patient dates"),
  n = c(n_raw, n_with_id, n_in_window, rows_age, rows_citizenship, rows_sequence,
        rows_before_censoring, nrow(d), nrow(pd))
)
write_csv(row_flow, file.path(OUT_DIR, "encounter_flow.csv"))

# Table 1. Baseline characteristics by population ----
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
flags[["Chronic diseases, 0"]] <- p$chronic_disease_count == 0
flags[["Chronic diseases, 1"]] <- p$chronic_disease_count == 1
flags[["Chronic diseases, 2 or more"]] <- p$chronic_disease_count >= 2
diagnoses <- c(
  patient_diabetes_flag = "Diabetes",
  patient_pre_diabetes_flag = "Prediabetes",
  patient_hypertension_flag = "Hypertension",
  patient_lipid_disorder_flag = "Lipid disorder",
  patient_chronic_cvd_flag = "Chronic cardiovascular disease",
  patient_ihd_any_flag = "Ischaemic heart disease",
  patient_kidney_disease_flag = "Kidney disease",
  patient_asthma_flag = "Asthma",
  patient_copd_flag = "COPD",
  patient_other_comorbidity_flag = "Other recorded comorbidities"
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

  # Report the number with measurements alongside the median and quartiles.
  measures <- list(
    "Age at reference, years" = p$age_at_reference[take],
    "Recorded BMI on first visit date, kg/m2" = p$first_day_bmi[take]
  )
  for (item in names(measures)) {
    values <- measures[[item]]
    values <- values[is.finite(values)]
    quartiles <- rep(NA_real_, 3)
    printed <- NA_character_
    if (length(values) > 0) {
      quartiles <- quantile(values, c(0.25, 0.5, 0.75), names = FALSE)
      printed <- sprintf("%.1f (%.1f-%.1f)", quartiles[2], quartiles[1], quartiles[3])
    }
    rows <- bind_rows(rows, tibble(
      Characteristic = paste(item, "median (IQR)", sep = ", "),
      n = length(values), denominator = n_patients,
      median = quartiles[2], q1 = quartiles[1], q3 = quartiles[3], display = printed
    ))
  }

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
# Check that patient-dates used in pre/post analyses cannot exceed source rows.
date_counts <- pd %>%
  group_by(population_short) %>%
  summarise(pre_launch_dates = sum(encounter_date < HSG_START_DATE),
            post_launch_dates = sum(encounter_date >= HSG_START_DATE),
            patient_dates = n(), .groups = "drop")
counts <- counts %>%
  left_join(date_counts, by = c("population_group" = "population_short")) %>%
  mutate(pre_launch_dates = coalesce(pre_launch_dates, 0L),
         post_launch_dates = coalesce(post_launch_dates, 0L),
         patient_dates = coalesce(patient_dates, 0L),
         duplicate_date_rows = encounters - patient_dates)
stopifnot(sum(counts$patients) == nrow(p), all(counts$patient_dates <= counts$encounters),
          all(counts$pre_launch_dates + counts$post_launch_dates == counts$patient_dates),
          sum(counts$patient_dates) == nrow(pd))
write_csv(counts, file.path(OUT_DIR, "population_counts.csv"))

# Distinguish rows lost to each patient exclusion from visits after de-enrolment.
selection <- tibble(
  step = c("In study", "Eligible age", "Eligible citizenship", "Valid enrolment sequence",
           "Valid observation window", "Through de-enrolment"),
  patients = c(n_start, n_age, n_citizenship, n_sequence, nrow(p), nrow(p)),
  encounters = c(n_in_window, rows_age, rows_citizenship, rows_sequence,
                 rows_before_censoring, nrow(d))
) %>%
  mutate(patients_removed = lag(patients) - patients, rows_removed = lag(encounters) - encounters)
stopifnot(sum(counts$encounters) == nrow(d),
          all(diff(selection$patients) <= 0), all(diff(selection$encounters) <= 0))
write_csv(selection, file.path(OUT_DIR, "figure1A_selection.csv"))

# Population I-IV partition the final cohort.
flow_counts <- bind_rows(
  flow %>% select(step, n) %>% mutate(stage = "Cohort selection"),
  counts %>% transmute(step = paste("Population", population_group),
                      n = patients, stage = "Population")
)
flow_counts$encounters <- c(n_in_window, rows_age, rows_citizenship, rows_sequence,
                           nrow(d), counts$encounters)
write_csv(flow_counts, file.path(OUT_DIR, "figure1_flow_counts.csv"))
flow_counts$label <- paste0(format(flow_counts$n, big.mark = ",", trim = TRUE), " / ",
                           format(flow_counts$encounters, big.mark = ",", trim = TRUE))
flow_counts$category <- str_wrap(flow_counts$step, width = 47)
flow_counts$category <- factor(flow_counts$category, levels = rev(unique(flow_counts$category)))
flow_plot <- ggplot(flow_counts, aes(n, category)) +
  geom_col(fill = "#276780", width = 0.72) +
  geom_text(aes(label = label), hjust = -0.05, size = 3.2) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.38))) +
  facet_grid(rows = vars(stage), scales = "free_y", space = "free_y") +
  labs(x = "Patients", y = NULL, subtitle = "Labels show patients / encounter rows") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
ggsave(file.path(OUT_DIR, "figure1A_raw.png"), flow_plot, width = 9,
       height = max(5, 0.42 * nrow(flow_counts) + 1), dpi = FIG_DPI, bg = "white")

# Figure 1B. Sampled encounter timelines ----
# The plot uses month-level dates and omits patient identifiers.
months <- seq(floor_date(STUDY_START_DATE, "month"), floor_date(STUDY_END_DATE, "month"), by = "month")
launch <- match(floor_date(HSG_START_DATE, "month"), months)
ticks <- seq(1, length(months), by = 6)

# The bars run from the first to the last observed encounter. Grey indicates
# follow-up after de-enrolment and is excluded from the analytic counts.
last_seen <- sample_rows %>%
  group_by(patient) %>%
  summarise(last_visit = max(encounter_date), .groups = "drop")
tracks <- left_join(sample_p, last_seen, by = "patient") %>%
  mutate(
    start = match(floor_date(first_encounter_date, "month"), months),
    end = match(floor_date(last_visit, "month"), months),
    stop_month = match(floor_date(obs_end, "month"), months),
    active_end = pmin(end, stop_month),
    after_launch = pmax(start, launch)
  )

# Show each service at most once per month. The fields here describe recorded
# activity and do not apply endpoint-specific screening eligibility.
service_fields <- list(
  "BMI or BP" = paste0("visits_bmi_", c("systolic_bp", "diastolic_bp", "bmi", "height", "weight")),
  "Screening" = c("screening_screening_type", "screening_test_order", "screening_follow_up_outcome"),
  "Laboratory" = paste0("clinical_indicators_", c("hb_a1c", "ldl_c", "hdl_c", "fpg", "ogtt",
                    "serum_creatinine", "e_gfr", "u_acr", "u_pcr", "triglycerides",
                    "total_cholesterol", "serum_uric_acid")),
  "Vaccination" = paste0("vaccination_", c("vaccine_type", "product_name", "sdd",
                           "covid_vaccination_dose_type", "covid_vaccination_conditions")),
  "Annual plan" = "annual_health_plan"
)
sample_rows$month <- match(floor_date(sample_rows$encounter_date, "month"), months)
marks <- sample_rows %>% distinct(patient, month) %>% mutate(event = "Visit", offset = 0)
offsets <- c(-0.32, -0.19, 0.15, 0.28, 0.4)
for (i in seq_along(service_fields)) {
  service <- names(service_fields)[i]
  observed <- rep(FALSE, nrow(sample_rows))
  for (column in intersect(service_fields[[i]], names(sample_rows))) {
    x <- toupper(str_squish(sample_rows[[column]]))
    present <- !is.na(x) & !x %in% missing_codes
    if (service == "Annual plan") {
      present <- x %in% c("1", "YES", "TRUE", "Y", "DONE", "COMPLETED", "COMPLETE",
                          "POSITIVE", "PRESENT", "RECORDED")
    }
    if (service == "Vaccination") {
      present <- grepl("(^|[^A-Z0-9])(A-INF|A-PCV|A-PCV20|A-PPSV|A-PNC)([^A-Z0-9]|$)", x)
    }
    observed <- observed | present
  }
  service_months <- sample_rows[observed, ] %>% distinct(patient, month)
  service_months$event <- rep(service, nrow(service_months))
  service_months$offset <- rep(offsets[i], nrow(service_months))
  marks <- bind_rows(marks, service_months)
}
marks <- marks %>%
  left_join(select(tracks, patient, population_short, track), by = "patient") %>%
  select(-patient)

# The first date supported by fields, status or encounter type can differ
# from the assigned May reference. Show them as separate markers.
events <- bind_rows(
  tracks %>% transmute(population_short, track, date = raw_enrol,
                       event = if_else(raw_enrol < HSG_START_DATE, "Pre-launch evidence", "Enrolment evidence")),
  tracks %>% filter(pre, raw_enrol < HSG_START_DATE) %>%
    transmute(population_short, track = track - 0.23, date = effective_enrolment,
              event = "Assigned pre-enrolment reference"),
  tracks %>% transmute(population_short, track, date = first_deenrolment_event_date,
                       event = "De-enrolment evidence")
) %>%
  mutate(month = match(floor_date(date, "month"), months)) %>%
  filter(!is.na(month)) %>% select(-date)

tracks <- tracks %>% select(population_short, track, start, end, active_end, after_launch, comparison_group)
timeline <- ggplot(tracks, aes(y = track, yend = track)) +
  geom_segment(aes(x = start, xend = end), colour = "grey80", linewidth = 1.4) +
  geom_segment(data = filter(tracks, start < launch),
               aes(x = start, xend = pmin(active_end, launch)), colour = "#A8D6BF", linewidth = 1.4) +
  geom_segment(data = filter(tracks, active_end >= after_launch, comparison_group == "HSG"),
               aes(x = after_launch, xend = active_end), colour = "#86BFE5", linewidth = 1.4) +
  geom_segment(data = filter(tracks, active_end >= after_launch, comparison_group == "Non-HSG"),
               aes(x = after_launch, xend = active_end), colour = "#B8A5DA", linewidth = 1.4) +
  geom_vline(xintercept = launch, linetype = 2, linewidth = 0.4) +
  geom_point(data = marks, aes(month, track + offset, colour = event),
             inherit.aes = FALSE, size = 0.85) +
  geom_point(data = events, aes(month, track, shape = event),
             inherit.aes = FALSE, size = 1.8) +
  scale_colour_manual(values = c("Visit" = "grey45", "Annual plan" = "#202020",
      "Screening" = "#B53C42", "BMI or BP" = "#004D65", "Laboratory" = "#694591",
      "Vaccination" = "#9E5600")) +
  scale_shape_manual(limits = unique(events$event),
                     values = c("Enrolment evidence" = 17, "Pre-launch evidence" = 5,
      "Assigned pre-enrolment reference" = 1, "De-enrolment evidence" = 4)) +
  scale_x_continuous(limits = c(1, length(months)), breaks = ticks, labels = format(months[ticks], "%b %Y")) +
  scale_y_continuous(breaks = NULL) +
  facet_grid(rows = vars(population_short), scales = "free_y", space = "free_y") +
  labs(x = NULL, y = "Population", colour = NULL, shape = NULL,
       subtitle = "Green before launch, blue for HSG, purple for non-HSG and grey after de-enrolment",
       caption = "One line per sampled patient. Markers indicate months with records.") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", legend.box = "vertical")
ggsave(file.path(OUT_DIR, "figure1B_private_timelines.png"), timeline,
       width = 12, height = 15, dpi = FIG_DPI, bg = "white")

# Figure 1C. Monthly encounter volume ----
# Tag at most one encounter per patient on the first date with enrolment
# evidence. A copied field may refer to a date with no encounter in the file.
# Unmatched dates are counted separately and do not contribute to monthly volumes.
first_evidence <- p %>%
  filter(hsg_enrolled) %>%
  select(patient, raw_enrol) %>%
  left_join(pd %>% transmute(patient, raw_enrol = encounter_date, matched = TRUE),
            by = c("patient", "raw_enrol")) %>%
  mutate(matched = coalesce(matched, FALSE), month = floor_date(raw_enrol, "month"),
         before_launch = raw_enrol < HSG_START_DATE)
stopifnot(nrow(first_evidence) == sum(p$hsg_enrolled), !anyDuplicated(first_evidence$patient))
evidence_summary <- first_evidence %>% count(month, before_launch, matched, name = "patients")
write_csv(evidence_summary, file.path(OUT_DIR, "figure1C_enrolment_evidence.csv"))

analytic_months <- d %>%
  group_by(month = floor_date(encounter_date, "month")) %>%
  summarise(analytic_rows = n(), patient_dates = n_distinct(patient, encounter_date), .groups = "drop")
first_counts <- first_evidence %>%
  filter(matched) %>% group_by(month) %>%
  summarise(pre_launch = sum(before_launch), post_launch = sum(!before_launch), .groups = "drop")
volumes <- tibble(month = months) %>%
  left_join(source_months, by = "month") %>%
  left_join(eligible_months, by = "month") %>%
  left_join(analytic_months, by = "month") %>%
  left_join(first_counts, by = "month")
for (column in setdiff(names(volumes), "month")) {
  volumes[[column]][is.na(volumes[[column]])] <- 0L
}
volumes$other_rows <- volumes$analytic_rows - volumes$pre_launch - volumes$post_launch
stopifnot(all(volumes$other_rows >= 0), sum(volumes$analytic_rows) == nrow(d),
          sum(volumes$patient_dates) == nrow(pd), sum(volumes$in_window_rows) == n_in_window,
          sum(volumes$eligible_before_censoring) == rows_before_censoring)
write_csv(volumes, file.path(OUT_DIR, "figure1C_monthly_encounters.csv"))
stack <- volumes %>%
  select(month, other_rows, pre_launch, post_launch) %>%
  pivot_longer(-month, names_to = "kind", values_to = "encounters")
volume_plot <- ggplot(stack, aes(month, encounters, fill = kind)) +
  geom_col(width = 25, colour = "grey30", linewidth = 0.2) +
  geom_vline(xintercept = HSG_START_DATE, linetype = 2) +
  scale_fill_manual(values = c(other_rows = "#F6B798", pre_launch = "#CABEDD", post_launch = "#9DD7E8"),
                    labels = c(other_rows = "Other encounters", pre_launch = "First pre-launch evidence",
                               post_launch = "First post-launch evidence")) +
  scale_x_date(breaks = months[seq(1, length(months), by = 3)], date_labels = "%b\n%Y") +
  labs(x = NULL, y = "Analytic encounter rows", fill = NULL,
       caption = "Only first enrolment evidence on an observed encounter date is marked.") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(OUT_DIR, "figure1C_raw.png"), volume_plot, width = 9, height = 4, dpi = FIG_DPI)

# Figure 1D. Report eligibility separately for each service. The overlap file
# shows how many people had each combination of baseline exclusion diagnoses.
overlap <- check %>% count(diabetes, hypertension, lipid_disorder, chronic_cvd, eligible)
write_csv(overlap, file.path(OUT_DIR, "figure1D_cvrf_exclusion_overlap.csv"))

den <- c(
  "Women 40-69" = sum(p$denom_women_40_69),
  "Women 50-69" = sum(p$denom_women_50_69),
  "No baseline diabetes, hypertension or lipid disorder (three exclusions)" = sum(eligibility$free_of_first_three),
  "Also free of recorded chronic CVD (four exclusions, analysis)" = sum(p$denom_cvrf),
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
       width = 10, height = 6, dpi = FIG_DPI, bg = "white")
