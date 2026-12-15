# Figure 3 and Table 2. Controlled interrupted time series
# Healthier SG, OneCare cohort reanalysis

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(lubridate)
library(tibble)
library(ggplot2)
library(sandwich)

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
                     paste0("Figure_3_", format(Sys.time(), "%Y%m%d_%H%M%S")))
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
              "gender", "clinic", "diabetes", "hypertension", "lipid_disorder", "screening_screening_type")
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

# Fields that identify the different services.
screening_fields <- c("screening_screening_type", "screening_test_order", "screening_follow_up_outcome")
bp_fields <- c("visits_bmi_systolic_bp", "visits_bmi_diastolic_bp")
bmi_fields <- paste0("visits_bmi_", c("height", "weight", "weight_not_feasible",
                                      "waist_circumference", "bmi", "smoking_assessment"))
drp_fields <- paste0("clinical_indicators_", c("drp", "drp_service_provider", "drp_result",
                                              "drp_followup", "drp_other_findings"))
dfs_fields <- paste0("clinical_indicators_", c("dfs", "dfs_service_provider", "dfs_outcome"))
renal_fields <- paste0("clinical_indicators_", c("serum_creatinine", "e_gfr", "u_acr", "u_pcr"))
lipid_fields <- paste0("clinical_indicators_", c("ldl_c", "hdl_c", "triglycerides", "total_cholesterol"))
other_labs <- paste0("clinical_indicators_", c("fpg", "ogtt", "serum_uric_acid"))
asthma_fields <- paste0("clinical_indicators_", c("spirometry_date_done", "asthma_control_test_act",
                                                  "gina_assessment_of_symptom_control"))
vaccine_fields <- paste0("vaccination_", c("vaccine_type", "product_name", "sdd",
                                           "covid_vaccination_dose_type", "covid_vaccination_conditions"))
service_fields <- c("annual_health_plan", "clinical_indicators_hb_a1c", screening_fields,
                    bp_fields, bmi_fields, drp_fields, dfs_fields, renal_fields, lipid_fields,
                    other_labs, asthma_fields, vaccine_fields)

optional <- c("enrolment_date", "de_enrolment_date", "encounter_kind",
              demographics, condition_columns, service_fields)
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
d <- d %>%
  filter(!is.na(patient), between(encounter_date, STUDY_START_DATE, STUDY_END_DATE)) %>%
  arrange(patient, encounter_date)
if (nrow(d) == 0) stop("No encounters in the study window.")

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

p <- filter(p, is.finite(age_at_reference), birth_year == floor(birth_year),
            birth_year >= 1000, age_at_reference >= 40)
p <- filter(p, !foreign)
p <- filter(p, !hsg_deenrolled | (hsg_enrolled & raw_enrol <= obs_end & effective_enrolment <= obs_end))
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

# Identify care processes on each row of the encounter file ----
# An absent family of columns cannot establish that nobody received that service.
service_sources <- list(BP = bp_fields, DRP = drp_fields, DFS = dfs_fields, renal = renal_fields,
                        lipids = lipid_fields, respiratory = asthma_fields, vaccination = vaccine_fields,
                        HbA1c = "clinical_indicators_hb_a1c", health_plan = "annual_health_plan")
for (service in names(service_sources)) {
  if (!any(service_sources[[service]] %in% source_columns)) {
    warning("No source column for ", service, ". Counts for this service are unavailable.")
  }
}

d$row_plan <- tolower(d$annual_health_plan) %in%
  c("1", "yes", "true", "y", "done", "completed", "complete", "positive", "present", "recorded")
d$row_bp <- rowSums(!is.na(d[, bp_fields])) > 0
d$row_bmi_bp_smoking <- d$row_bp | rowSums(!is.na(d[, bmi_fields])) > 0
d$row_drp <- rowSums(!is.na(d[, drp_fields])) > 0
d$row_dfs <- rowSums(!is.na(d[, dfs_fields])) > 0
d$row_respi <- rowSums(!is.na(d[, asthma_fields])) > 0
d$row_hba1c <- !is.na(d$clinical_indicators_hb_a1c)
d$row_renal <- rowSums(!is.na(d[, renal_fields])) > 0
d$row_lipid <- rowSums(!is.na(d[, lipid_fields])) > 0
d$row_lab_proxy <- d$row_hba1c | d$row_renal | d$row_lipid
d$row_lab <- d$row_lab_proxy | rowSums(!is.na(d[, other_labs])) > 0

# Influenza and pneumococcal vaccination records
d$row_flu <- FALSE
d$row_pneumococcal <- FALSE
for (column in vaccine_fields) {
  code <- toupper(d[[column]])
  d$row_flu <- d$row_flu | grepl("(^|[^A-Z0-9])A-INF([^A-Z0-9]|$)", code)
  d$row_pneumococcal <- d$row_pneumococcal |
    grepl("(^|[^A-Z0-9])(A-PCV|A-PCV20|A-PPSV|A-PNC)([^A-Z0-9]|$)", code)
}
d$row_vax <- d$row_flu | d$row_pneumococcal

# Screening tests are identified from the screening field, separately from monitoring.
test <- tolower(d$screening_screening_type)
test <- gsub("[_-]", " ", test)
d$row_any_general_screening <- rowSums(!is.na(d[, screening_fields])) > 0
d$row_screening_lipid <- grepl("lipid|cholesterol|ldl|hdl|triglyceride", test)
d$row_screening_hba1c <- grepl("a1c", test)
d$row_screening_fpg <- grepl("\\bfpg\\b|fasting *(plasma *)?glucose", test)
d$row_cvrf_screening <- d$row_screening_lipid | d$row_screening_hba1c
d$row_cv_record <- d$row_cvrf_screening | d$row_screening_fpg |
  grepl("cardiovascular|\\bcvd\\b|cvrf", test)
d$row_screening_hpv <- grepl("\\bhpv\\b|papilloma|\\bpap\\b|papanicolaou|pap *smear", test)
d$row_screening_mmg <- grepl("\\bmmg\\b|mammogra", test)
d$row_screening_fit <- grepl("\\bfit\\b|\\bi?fobt\\b|occult *blood|f(a)?ecal *immunochem", test)

# A mixed record can contribute an eligible cancer test independently of CVRF eligibility.
# The specific CVRF endpoint uses HbA1c or lipids. FPG is a separate descriptive test.
d <- d %>%
  inner_join(select(p, patient, obs_start, obs_end, denom_cvrf), by = "patient") %>%
  filter(encounter_date <= obs_end) %>%
  mutate(
    encounter_month = floor_date(encounter_date, "month"),
    cvrf = row_cvrf_screening & denom_cvrf,
    screening_eligible = row_any_general_screening &
      (!row_cv_record | denom_cvrf | row_screening_fit | row_screening_hpv | row_screening_mmg)
  )

# Combine duplicate records on the same day before counting events.
pd <- d %>%
  group_by(patient, encounter_date, encounter_month) %>%
  summarise(
    annual_health_plan = any(row_plan), bmi_bp_smoking = any(row_bmi_bp_smoking),
    bp = any(row_bp), screening = any(screening_eligible), cvrf_screening = any(cvrf),
    hpv = any(row_screening_hpv), mmg = any(row_screening_mmg), fit = any(row_screening_fit),
    hba1c = any(row_hba1c), renal = any(row_renal), lipid = any(row_lipid),
    lab_monitoring = any(row_lab), drp = any(row_drp), dfs = any(row_dfs),
    respi = any(row_respi), vaccination = any(row_vax),
    flu = any(row_flu), pneumococcal = any(row_pneumococcal), .groups = "drop"
  ) %>%
  mutate(drp_dfs = drp | dfs, bp_assessment = bp) %>%
  left_join(p %>% transmute(
    patient, population_short, population_detail, comparison_group,
    denom_all = TRUE, denom_cvrf, denom_dm = patient_diabetes_flag,
    denom_htn = patient_hypertension_flag, denom_hld = patient_lipid_disorder_flag,
    denom_asthma = patient_asthma_flag, denom_vax = vaccination_eligible_flag,
    denom_monitor = monitoring_eligible_flag
  ), by = "patient")
stopifnot(!anyDuplicated(pd[c("patient", "encounter_date")]), !any(pd$cvrf_screening & !pd$denom_cvrf))

# Figure 3 and Table 2. Controlled interrupted time series ----
# Each row in pd represents a patient seen on one calendar day.
tables <- file.path(OUT_DIR, "tables")
plots <- file.path(OUT_DIR, "plots")
dir.create(tables, recursive = TRUE, showWarnings = FALSE)
dir.create(plots, recursive = TRUE, showWarnings = FALSE)

# Panel B counts screening for the specified tests. A date with more than
# one qualifying test still contributes only once to the overall numerator.
# The patient-date denominator remains the same as for panel A.
pd <- pd %>%
  left_join(select(p, patient, denom_age_ge50, denom_women_40_69), by = "patient") %>%
  mutate(
    screening_its = cvrf_screening | (denom_age_ge50 & fit) | (denom_women_40_69 & hpv),
    # Panel C uses the broad monitoring flag. Separately count the specific
    # disease-test combinations to show how many additional dates it includes.
    matched_lab = (denom_dm & hba1c) | ((denom_dm | denom_htn) & renal) |
      ((denom_dm | denom_hld) & lipid)
  )

# 1. Restrict to patients first seen before the launch of HSG. ----
# Retain visits before enrolment to estimate the pre-launch trend.
# The order of adj_ columns gives the priority for adjustment.
cohort <- p %>%
  filter(population_short %in% c("I", "Ia", "Ib", "II"),
         first_encounter_date < HSG_START_DATE) %>%
  transmute(
    patient,
    comparison_group = if_else(population_short == "II", "Non-HSG", "HSG"),
    first_date = pmax(STUDY_START_DATE, first_encounter_date),
    last_date = pmin(STUDY_END_DATE, first_deenrolment_event_date, na.rm = TRUE),
    adj_age = age_at_reference,
    adj_female = ifelse(gender_group == "Unknown", NA_real_, as.numeric(gender_group == "Female")),
    adj_chas_blue_green = ifelse(is.na(chas_group) | chas_group == "Unknown", NA_real_,
                                 as.numeric(chas_group %in% c("Blue", "Green", "CHAS Blue", "CHAS Green"))),
    adj_chronic_disease_count = chronic_disease_count,
    adj_current_smoker = ifelse(smoking_group == "Unknown", NA_real_,
                                as.numeric(smoking_group == "Current smoker")),
    adj_ethnicity_non_chinese = ifelse(ethnicity_group == "Unknown", NA_real_,
                                       as.numeric(ethnicity_group != "Chinese")),
    adj_diabetes = as.numeric(patient_diabetes_flag),
    adj_hypertension = as.numeric(patient_hypertension_flag),
    adj_lipid_disorder = as.numeric(patient_lipid_disorder_flag),
    adj_asthma = as.numeric(patient_asthma_flag),
    adj_copd = as.numeric(patient_copd_flag),
    adj_ihd = as.numeric(patient_ihd_any_flag),
    adj_kidney_disease = as.numeric(patient_kidney_disease_flag)
  ) %>%
  filter(first_date <= last_date)

# 2. Identify the care recorded and the patient-dates eligible for each process. ----
definitions <- tibble(
  panel = LETTERS[1:6],
  process_id = c("bmi_bp_smoking", "screening", "lab_monitoring", "drp_dfs",
                 "respi_assessment", "vaccination"),
  process_label = c("BMI / BP / smoking assessment", "Screening",
                    "Laboratory monitoring", "Diabetic retinal / foot screening",
                    "Respiratory assessment", "Influenza / pneumococcal vaccination"),
  numerator_col = c("bmi_bp_smoking", "screening_its", "lab_monitoring", "drp_dfs",
                    "respi", "vaccination"),
  denominator_col = c("denom_all", "denom_all", "denom_monitor", "denom_dm",
                      "denom_asthma", "denom_vax")
)
visit_fields <- unique(c("patient", "encounter_date", "screening", "matched_lab",
                         definitions$numerator_col,
                         definitions$denominator_col))
visits <- pd %>%
  select(all_of(visit_fields)) %>%
  inner_join(cohort, by = "patient") %>%
  filter(encounter_date >= first_date, encounter_date <= last_date) %>%
  mutate(encounter_month = floor_date(encounter_date, "month"))
if (anyDuplicated(visits[c("patient", "encounter_date")])) stop("ITS requires one row per patient-date.")
if (anyNA(visits[visit_fields])) stop("Missing ITS identifiers, service flags or eligibility flags.")

# A unique patient-date must have at least one corresponding encounter row.
# Compare each group's counts before and after the July 2023 launch.
source_rows <- d %>%
  inner_join(select(cohort, patient, comparison_group, first_date, last_date), by = "patient") %>%
  filter(encounter_date >= first_date, encounter_date <= last_date) %>%
  mutate(period = if_else(encounter_date < HSG_START_DATE, "pre", "post")) %>%
  count(comparison_group, period, name = "encounter_rows")
date_counts <- visits %>%
  mutate(period = if_else(encounter_date < HSG_START_DATE, "pre", "post")) %>%
  count(comparison_group, period, name = "patient_dates")
row_check <- full_join(source_rows, date_counts, by = c("comparison_group", "period")) %>%
  mutate(population = if_else(comparison_group == "HSG", "I", "II"),
         duplicate_rows = encounter_rows - patient_dates)
write_csv(row_check, file.path(tables, "ITS_encounter_reconciliation.csv"))
stopifnot(all(row_check$patient_dates <= row_check$encounter_rows))

# Compare the screening and monitoring definitions in each study period.
process_check <- visits %>%
  group_by(comparison_group, period = if_else(encounter_date < HSG_START_DATE, "Pre", "Post")) %>%
  summarise(
    all_dates = n(), general_screening = sum(screening),
    panel_B_dates = sum(screening_its), eligible_lab_dates = sum(denom_monitor),
    panel_C_dates = sum(denom_monitor & lab_monitoring),
    matched_lab_dates = sum(denom_monitor & matched_lab),
    other_lab_dates = sum(denom_monitor & lab_monitoring & !matched_lab), .groups = "drop"
  )
stopifnot(all(process_check$panel_C_dates == process_check$matched_lab_dates + process_check$other_lab_dates))
write_csv(process_check, file.path(tables, "ITS_screening_and_monitoring_counts.csv"))
write_csv(definitions, file.path(tables, "ITS_process_definitions_and_denominators.csv"))
write_csv(count(cohort, comparison_group, name = "patients"), file.path(tables, "ITS_cohort_counts.csv"))

adjustment <- grep("^adj_", names(cohort), value = TRUE)
baseline_summary <- tibble(covariate = adjustment, priority = seq_along(adjustment),
                           missing_fraction = NA_real_, variance = NA_real_)
for (j in seq_along(adjustment)) {
  values <- cohort[[adjustment[j]]]
  baseline_summary$missing_fraction[j] <- mean(is.na(values))
  baseline_summary$variance[j] <- var(values, na.rm = TRUE)
}
write_csv(baseline_summary, file.path(tables, "ITS_baseline_covariate_missingness_patient_level.csv"))

# 3. Create a calendar that also includes months with no eligible visits. ----
# post changes from 0 to 1 at launch. time_after is zero in the launch month.
months <- seq.Date(floor_date(STUDY_START_DATE, "month"), floor_date(STUDY_END_DATE, "month"),
                   by = "month")
launch <- match(floor_date(HSG_START_DATE, "month"), months)
if (is.na(launch)) stop("HSG launch lies outside the study period.")
calendar <- tibble(
  encounter_month = months, time = seq_along(months) - 1L,
  post = as.integer(seq_along(months) >= launch),
  time_after = pmax(0L, seq_along(months) - launch)
)

# 4. Work through the six processes in order. Keep the results in memory. ----
all_effects <- list()
all_selection <- list()
all_monthly <- list()
all_group_predictions <- list()
all_differences <- list()
all_difference_predictions <- list()

for (i in seq_len(nrow(definitions))) {
  spec <- definitions[i, ]
  eligible <- visits[visits[[spec$denominator_col]], ]

  # Choose up to six varying baseline characteristics with at most 20% missing
  # among eligible patient-dates for this process.
  selection <- baseline_summary
  for (j in seq_along(adjustment)) {
    values <- eligible[[adjustment[j]]]
    selection$missing_fraction[j] <- mean(is.na(values))
    selection$variance[j] <- var(values, na.rm = TRUE)
  }
  usable <- is.finite(selection$missing_fraction) & selection$missing_fraction <= 0.20 &
    is.finite(selection$variance) & selection$variance > 1e-10
  selection$selected <- usable & cumsum(usable) <= 6L
  chosen <- selection$covariate[selection$selected]

  # Compute rates and average case mix separately for each group and month.
  grouped <- group_by(eligible, comparison_group, encounter_month)
  counts <- summarise(grouped, denominator = n(), numerator = sum(.data[[spec$numerator_col]]),
                      .groups = "drop")
  for (v in chosen) {
    means <- summarise(grouped, value = mean(.data[[v]], na.rm = TRUE), .groups = "drop")
    means$value[is.nan(means$value)] <- NA_real_
    counts[[v]] <- means$value
  }
  monthly <- crossing(comparison_group = c("HSG", "Non-HSG"), calendar) %>%
    left_join(counts, by = c("comparison_group", "encounter_month")) %>%
    mutate(
      denominator = coalesce(denominator, 0L), numerator = coalesce(numerator, 0L),
      rate_percent = ifelse(denominator > 0L, 100 * numerator / denominator, NA_real_)
    ) %>%
    # Both groups must have at least 20 eligible dates for the same month.
    # Keep all observed rates in the CSV and show excluded points faintly.
    group_by(encounter_month) %>%
    mutate(model_eligible_month = all(denominator >= 20L)) %>%
    ungroup()

  # The controlled series subtracts the non-HSG rate from the HSG rate.
  # Add 0.5 to the event count only when estimating the precision weights.
  a <- filter(monthly, comparison_group == "HSG")
  b <- filter(monthly, comparison_group == "Non-HSG")
  stopifnot(identical(a$encounter_month, b$encounter_month),
            identical(a$model_eligible_month, b$model_eligible_month),
            all(a$model_eligible_month == (a$denominator >= 20L & b$denominator >= 20L)))
  prob_a <- (a$numerator + 0.5) / (a$denominator + 1)
  prob_b <- (b$numerator + 0.5) / (b$denominator + 1)
  var_a <- 10000 * prob_a * (1 - prob_a) / (a$denominator + 1)
  var_b <- 10000 * prob_b * (1 - prob_b) / (b$denominator + 1)
  delta <- calendar %>%
    mutate(
      denominator_hsg = a$denominator, denominator_nonhsg = b$denominator,
      numerator_hsg = a$numerator, numerator_nonhsg = b$numerator,
      rate_difference_pp = a$rate_percent - b$rate_percent,
      model_eligible_month = a$model_eligible_month & b$model_eligible_month,
      diff_weight = ifelse(model_eligible_month, 1 / pmax(var_a + var_b, 1e-6), NA_real_)
    )
  for (v in chosen) delta[[paste0("diff_", v)]] <- a[[v]] - b[[v]]

  # 5. Fit the two group trends and then the between-group difference.
  # Table 2 uses the third model. The first two supply the upper plot.
  estimates <- list()
  predictions <- list()
  for (comparison in c("HSG", "Non-HSG", "HSG minus Non-HSG")) {
    if (comparison == "HSG minus Non-HSG") {
      series <- delta
      outcome <- "rate_difference_pp"
      weight <- "diff_weight"
      covariates <- grep("^diff_adj_", names(delta), value = TRUE)
    } else {
      series <- filter(monthly, comparison_group == comparison)
      outcome <- "rate_percent"
      weight <- "denominator"
      covariates <- chosen
    }

    x <- filter(series, model_eligible_month) %>% arrange(encounter_month)
    candidate <- character()
    for (v in covariates) {
      values <- x[[v]]
      if (sum(is.finite(values)) >= 8L && isTRUE(var(values, na.rm = TRUE) > 1e-10)) {
        candidate <- c(candidate, v)
      }
    }
    x <- x[complete.cases(x[c(outcome, weight, candidate)]) & x[[weight]] > 0, ]
    pre <- sum(x$post == 0L)
    post <- sum(x$post == 1L)
    tested <- c("post", "time_after")
    effects <- tibble(
      model_type = if (comparison == "HSG minus Non-HSG") "Controlled ITS difference" else "Group-specific ITS",
      comparison = comparison, contrast = c("Level change", "Slope change"),
      units = c("percentage points at launch", "percentage points per month"),
      n_model_months = nrow(x), n_pre_months = pre, n_post_months = post,
      nw_lag_months = 3L, covariance = NA_character_,
      adjustment_covariates = NA_character_, omitted_covariates = NA_character_,
      estimate = NA_real_, std_error = NA_real_, conf_low = NA_real_, conf_high = NA_real_,
      p_value = NA_real_, model_status = NA_character_
    )
    pred <- series %>%
      mutate(comparison = comparison, complete_month = time %in% x$time,
             model_weight = NA_real_, fitted = NA_real_, fitted_se = NA_real_,
             fitted_low = NA_real_, fitted_high = NA_real_, counterfactual = NA_real_,
             counterfactual_se = NA_real_, counterfactual_low = NA_real_, counterfactual_high = NA_real_)

    # Keep incomplete analyses in the output, with a reason for missing estimates.
    problem <- NULL
    if (comparison != "HSG minus Non-HSG" && sum(series$denominator) > 0 &&
        sum(series$numerator) == 0) {
      problem <- "No recorded events. Observed zeros shown without a fitted interval."
    } else if (nrow(x) < 12L || pre < 4L || post < 4L) {
      problem <- "Requires at least 12 usable months, including 4 before and 4 after launch"
    }

    if (is.null(problem)) {
      # QR decomposition identifies redundant covariates. Keep intervention terms first.
      base_terms <- c("time", "post", "time_after")
      design <- model.matrix(reformulate(c(base_terms, candidate)), x)
      keep <- qr(design)
      independent <- colnames(design)[keep$pivot[seq_len(keep$rank)]]
      if (!all(base_terms %in% independent)) problem <- "Intervention terms are not identifiable"
    }
    if (is.null(problem)) {
      selected <- intersect(candidate, independent)
      effects$adjustment_covariates <- paste(selected, collapse = ", ")
      effects$omitted_covariates <- paste(setdiff(covariates, selected), collapse = ", ")
      # Cap the largest weights at the 99th percentile before weighted regression.
      x$model_weight <- pmin(x[[weight]], as.numeric(quantile(x[[weight]], 0.99)))
      idx <- match(x$time, series$time)
      pred$model_weight[idx] <- x$model_weight
      formula <- reformulate(c(base_terms, selected), response = outcome)
      fit <- tryCatch(lm(formula, data = x, weights = model_weight), error = identity)
      if (inherits(fit, "error")) {
        problem <- conditionMessage(fit)
      } else if (anyNA(coef(fit)) || df.residual(fit) < 1) {
        problem <- "Rank-deficient weighted model or no residual degrees of freedom"
      } else if (sum(residuals(fit)^2) <= .Machine$double.eps * max(1, sum(x[[outcome]]^2))) {
        problem <- "No residual variation for inference"
      }
    }

    # 6. Use Newey-West standard errors over three calendar months.
    # After a gap the adjacent rows may be several months apart.
    if (is.null(problem)) {
      V <- tryCatch({
        if (all(diff(x$time) == 1L)) {
          sandwich::NeweyWest(fit, lag = 3L, prewhite = FALSE, adjust = TRUE)
        } else {
          score <- sandwich::estfun(fit)
          distance <- abs(outer(x$time, x$time, "-"))
          kernel <- pmax(1 - distance / 4, 0)
          n_months <- nrow(score)
          bread <- sandwich::bread(fit) / n_months
          meat <- crossprod(score, kernel %*% score)
          (n_months / df.residual(fit)) * bread %*% meat %*% bread
        }
      }, error = identity)
      if (inherits(V, "error")) {
        problem <- paste("Newey-West failed:", conditionMessage(V))
      } else if (!is.matrix(V) || !all(is.finite(V)) || !all(tested %in% rownames(V)) ||
                 any(diag(V)[tested] <= 0)) {
        problem <- "Invalid Newey-West covariance"
      }
    }

    if (is.null(problem)) {
      df <- df.residual(fit)
      critical <- qt(0.975, df)
      effects$covariance <- "Newey-West"
      effects$estimate <- unname(coef(fit)[tested])
      effects$std_error <- unname(sqrt(diag(V)[tested]))
      effects$conf_low <- effects$estimate - critical * effects$std_error
      effects$conf_high <- effects$estimate + critical * effects$std_error
      effects$p_value <- 2 * pt(-abs(effects$estimate / effects$std_error), df)
      effects$model_status <- "OK"

      # For the projection without HSG, remove the launch terms while keeping
      # the same time axis and observed patient characteristics in each month.
      for (scenario in c("fitted", "counterfactual")) {
        new_data <- x
        if (scenario == "counterfactual") {
          new_data$post <- 0L
          new_data$time_after <- 0L
        }
        design <- model.matrix(delete.response(terms(fit)), new_data)
        value <- drop(design %*% coef(fit))
        variance <- rowSums((design %*% V) * design)
        se <- sqrt(pmax(variance, 0))
        pred[[scenario]][idx] <- value
        pred[[paste0(scenario, "_se")]][idx] <- se
        pred[[paste0(scenario, "_low")]][idx] <- value - critical * se
        pred[[paste0(scenario, "_high")]][idx] <- value + critical * se
      }
      # The two projections must differ by exactly the fitted launch terms.
      expected <- effects$estimate[1] * x$post + effects$estimate[2] * x$time_after
      actual <- pred$fitted[idx] - pred$counterfactual[idx]
      stopifnot(all(abs(actual - expected) < 1e-7 * (1 + abs(expected))))
    } else {
      effects$model_status <- problem
    }
    estimates[[comparison]] <- effects
    predictions[[comparison]] <- pred
  }

  # Add the process name to each set of results before combining processes.
  all_effects[[i]] <- mutate(bind_rows(estimates), process_id = spec$process_id,
                             process_label = spec$process_label, .before = 1)
  all_selection[[i]] <- mutate(selection, process_id = spec$process_id,
                               process_label = spec$process_label, .before = 1)
  all_monthly[[i]] <- mutate(monthly, process_id = spec$process_id,
                             process_label = spec$process_label, .before = 1)
  all_group_predictions[[i]] <- mutate(bind_rows(predictions[[1]], predictions[[2]]),
                                       process_id = spec$process_id, process_label = spec$process_label,
                                       .before = 1)
  all_differences[[i]] <- mutate(delta, process_id = spec$process_id,
                                 process_label = spec$process_label, .before = 1)
  all_difference_predictions[[i]] <- mutate(predictions[[3]], process_id = spec$process_id,
                                            process_label = spec$process_label, .before = 1)
}

# 7. Save the results at full precision, including the terms used in each model. ----
effects <- bind_rows(all_effects)
monthly <- bind_rows(all_monthly)
group <- bind_rows(all_group_predictions)
delta <- bind_rows(all_difference_predictions)
# Check the group-rate bounds without clipping either prediction.
# Differences on the percentage-point scale can be negative.
bounds <- group %>%
  group_by(process_id, comparison_group) %>%
  summarise(
    modelled_months = sum(is.finite(fitted)),
    fitted_outside_0_100 = sum(fitted < 0 | fitted > 100, na.rm = TRUE),
    projected_outside_0_100 = sum(post == 1 & (counterfactual < 0 | counterfactual > 100),
                                  na.rm = TRUE),
    .groups = "drop"
  )
write_csv(bounds, file.path(tables, "ITS_prediction_bounds.csv"))
if (any(bounds$fitted_outside_0_100 > 0 | bounds$projected_outside_0_100 > 0)) {
  warning("Linear predictions outside 0 to 100% are flagged in ITS_prediction_bounds.csv.")
}
write_csv(effects, file.path(tables, "ITS_all_processes_level_slope_results.csv"))
write_csv(bind_rows(all_selection), file.path(tables, "ITS_all_processes_covariate_selection.csv"))
write_csv(monthly, file.path(tables, "ITS_all_processes_monthly_summaries.csv"))
write_csv(group, file.path(tables, "ITS_all_processes_group_predictions.csv"))
write_csv(bind_rows(all_differences), file.path(tables, "ITS_all_processes_controlled_difference_monthly.csv"))
write_csv(delta, file.path(tables, "ITS_all_processes_controlled_difference_predictions.csv"))

# 8. Arrange the controlled level and slope estimates side by side for Table 2. ----
# Pool observed counts over all dates, including months omitted from regression.
# This gives each patient-date equal weight within its group and period.
observed <- monthly %>%
  mutate(period = if_else(post == 0L, "pre", "post"),
         arm = if_else(comparison_group == "HSG", "hsg", "non_hsg")) %>%
  group_by(process_id, period, arm) %>%
  summarise(events = sum(numerator), eligible_dates = sum(denominator), .groups = "drop") %>%
  mutate(percent = ifelse(eligible_dates > 0, 100 * events / eligible_dates, NA_real_),
         observed_rate = ifelse(eligible_dates > 0,
                                sprintf("%.1f%% (%d/%d)", percent, events, eligible_dates),
                                NA_character_))
stopifnot(nrow(observed) == 4L * nrow(definitions), all(observed$events <= observed$eligible_dates))
write_csv(observed, file.path(tables, "ITS_observed_period_rates.csv"))
observed_wide <- observed %>%
  select(process_id, period, arm, observed_rate) %>%
  pivot_wider(names_from = c(period, arm), values_from = observed_rate)

ctrl <- filter(effects, model_type == "Controlled ITS difference")
level <- ctrl %>%
  filter(contrast == "Level change") %>%
  select(process_id, process_label, level = estimate, level_low = conf_low,
         level_high = conf_high, level_p = p_value, n_model_months, n_pre_months,
         n_post_months, covariance, nw_lag_months, adjustment_covariates, model_status)
slope <- ctrl %>%
  filter(contrast == "Slope change") %>%
  select(process_id, slope = estimate, slope_low = conf_low, slope_high = conf_high,
         slope_p = p_value)
table2 <- left_join(level, slope, by = "process_id") %>%
  relocate(slope, slope_low, slope_high, slope_p, .after = level_p) %>%
  left_join(observed_wide, by = "process_id") %>%
  relocate(pre_hsg, pre_non_hsg, post_hsg, post_non_hsg, .after = process_label)
write_csv(table2, file.path(tables, "table2_raw.csv"))
write_csv(table2, file.path(tables, "figure3_ITS_estimates.csv"))
write_csv(monthly, file.path(tables, "figure3_monthly_model_data.csv"))

# 9. Draw the two groups above their difference. Each process has its own plot. ----
panels <- list()
for (id in definitions$process_id) {
  position <- match(id, definitions$process_id)
  title <- paste(definitions$panel[position], definitions$process_label[position], "rate")
  rates <- filter(group, process_id == id)
  difference <- filter(delta, process_id == id)
  series <- bind_rows(
    mutate(rates, panel = "Rate (%)", observed = rate_percent),
    mutate(difference, panel = "Difference (pp)", observed = rate_difference_pp)
  ) %>%
    mutate(panel = factor(panel, levels = c("Rate (%)", "Difference (pp)"))) %>%
    arrange(comparison, encounter_month) %>%
    group_by(comparison) %>%
    mutate(segment = cumsum(!is.finite(fitted))) %>%
    ungroup()
  curves <- filter(series, is.finite(fitted))
  points <- filter(series, is.finite(observed))
  # Draw a line only across consecutive months with observed zero rates.
  # A zero-event group contributes to the controlled difference as usual.
  zero_rates <- series %>%
    filter(panel == "Rate (%)") %>%
    group_by(comparison) %>%
    filter(sum(numerator) == 0L) %>%
    mutate(run = cumsum(!is.finite(observed))) %>%
    ungroup() %>%
    filter(is.finite(observed))
  if (!nrow(points)) {
    plot <- ggplot() + annotate("text", x = 0, y = 0, label = "No eligible patient-dates", size = 5) +
      labs(title = title) + theme_void(base_size = 12)
  } else {
    palette <- c("HSG" = "#00549D", "Non-HSG" = "#9465BA", "HSG minus Non-HSG" = "#00549D")
    zero_panel <- distinct(filter(series, panel == "Difference (pp)"), panel)
    plot <- ggplot(series, aes(encounter_month, observed, colour = comparison)) +
      geom_hline(data = zero_panel, aes(yintercept = 0), colour = "grey65", linewidth = 0.4) +
      geom_vline(xintercept = HSG_START_DATE, colour = "grey35", linetype = "dotted") +
      geom_ribbon(
        data = curves,
        aes(ymin = fitted_low, ymax = fitted_high, fill = comparison,
            group = interaction(comparison, segment)), colour = NA, alpha = 0.14, show.legend = FALSE
      ) +
      geom_line(data = zero_rates, aes(group = interaction(comparison, run)), linewidth = 0.55) +
      geom_point(data = points, aes(alpha = complete_month), size = 1.8) +
      geom_line(data = curves, aes(y = fitted, group = interaction(comparison, segment)), linewidth = 0.8) +
      geom_line(data = filter(curves, post == 1L, panel == "Rate (%)"),
                aes(y = counterfactual, group = interaction(comparison, segment)),
                linetype = "longdash", linewidth = 0.7, alpha = 0.6) +
      geom_line(data = filter(curves, post == 1L, panel == "Difference (pp)"),
                aes(y = counterfactual, group = segment),
                colour = "grey35", linetype = "longdash", linewidth = 0.7) +
      facet_grid(rows = vars(panel), scales = "free_y", switch = "y") +
      scale_colour_manual(values = palette, limits = names(palette)) +
      scale_fill_manual(values = palette, limits = names(palette)) +
      scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.3), guide = "none") +
      scale_x_date(breaks = seq(min(series$encounter_month), max(series$encounter_month), by = "6 months"),
                   date_labels = "%b %Y",
                   limits = range(series$encounter_month)) +
      labs(
        title = title, x = NULL, y = NULL, colour = NULL,
        subtitle = "Points show monthly observations. Solid lines and shading show estimates and 95% CIs.",
        caption = paste("Dashed lines project the pre-launch trend at observed monthly case mix.",
                        "Faint points indicate excluded months. Differences are in percentage points.",
                        sep = "\n")
      ) +
      theme_bw(base_size = 11) +
      theme(legend.position = "top", strip.placement = "outside",
            strip.background = element_blank(), panel.grid.minor = element_blank())
    if (nrow(zero_rates)) {
      plot <- plot + labs(subtitle = paste("The flat zero series shows recorded rates only.",
                                         "Shading shows 95% CIs for estimable models."))
    }
    if (!nrow(curves)) {
      plot <- plot + labs(subtitle = "Observed rates only. Model estimates unavailable.",
                          caption = "Differences are in percentage points.")
    }
  }
  panels[[position]] <- plot +
    labs(subtitle = NULL, caption = NULL) +
    theme(legend.position = "none", plot.title = element_text(size = 10, face = "bold"),
          axis.text.x = element_text(angle = 35, hjust = 1, size = 8))
  ggsave(file.path(plots, paste0("ITS_", id, ".pdf")), plot, width = 8.5, height = 7)
  ggsave(file.path(plots, paste0("ITS_", id, ".png")), plot, width = 8.5, height = 7, dpi = FIG_DPI)
}

# Place panels A to F in the same order as the six rows of Table 2.
for (format in c("pdf", "png")) {
  if (format == "pdf") {
    pdf(file.path(plots, "Figure_3.pdf"), width = 15, height = 12)
  } else {
    png(file.path(plots, "Figure_3.png"), width = 15, height = 12, units = "in", res = FIG_DPI)
  }
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 3), y = 0.53, height = 0.93))
  for (j in seq_along(panels)) {
    row <- if (j <= 3) 1 else 2
    column <- if (j <= 3) j else j - 3
    print(panels[[j]], vp = grid::viewport(layout.pos.row = row, layout.pos.col = column))
  }
  grid::popViewport()
  grid::grid.text("Upper panels show HSG (blue) and non-HSG (purple). Lower panels show HSG minus non-HSG in percentage points.",
                  y = 0.043, gp = grid::gpar(fontsize = 10))
  grid::grid.text("Points show observed rates. Shading shows 95% CIs. Dashed lines project the pre-launch trend. Flat zero series show observations only.",
                  y = 0.022, gp = grid::gpar(fontsize = 10))
  dev.off()
}

# 10. Show the raw monthly rates and differences for all six processes together. ----
raw <- ggplot(monthly, aes(encounter_month, rate_percent, colour = comparison_group)) +
  geom_line(na.rm = TRUE) + geom_point(size = 1, na.rm = TRUE) +
  geom_vline(xintercept = HSG_START_DATE, linetype = 2) +
  facet_wrap(vars(process_label), scales = "free_y", ncol = 2) +
  scale_colour_manual(values = c("HSG" = "#00549D", "Non-HSG" = "#9465BA"),
                      limits = c("HSG", "Non-HSG")) +
  labs(x = NULL, y = "Monthly rate (%)", colour = NULL) + theme_bw()
difference_plot <- ggplot(delta, aes(encounter_month, rate_difference_pp)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_line(na.rm = TRUE) + geom_point(size = 1, na.rm = TRUE) +
  geom_vline(xintercept = HSG_START_DATE, linetype = 2) +
  facet_wrap(vars(process_label), scales = "free_y", ncol = 2) +
  labs(x = NULL, y = "HSG minus non-HSG (percentage points)") + theme_bw()
ggsave(file.path(plots, "figure3_rates_raw.png"), raw, width = 10, height = 7, dpi = FIG_DPI)
ggsave(file.path(plots, "figure3_difference_raw.png"), difference_plot, width = 10, height = 7, dpi = FIG_DPI)
print(table2)
