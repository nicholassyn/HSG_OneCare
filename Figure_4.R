# Figure 4. Weighted rate differences and subgroup forest plots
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
PS_METHOD <- "glm"  # Logistic regression or bias reduction with "brglm2".

# Encounter data, with identifiers retained as text ----
csv_file <- if (interactive()) file.choose() else "all_encounters_long_merged.csv"
if (!file.exists(csv_file)) stop("Encounter file not found: ", csv_file)

OUT_DIR <- file.path(dirname(csv_file), "HSG_results",
                     paste0("Figure_4_", format(Sys.time(), "%Y%m%d_%H%M%S")))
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
    first_encounter_period = if_else(pre, "First encounter pre-HSG", "First encounter post-HSG"),
    first_encounter_quarter = paste0(year(first_encounter_date), " Q", quarter(first_encounter_date)),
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

# Estimate the probability of HSG enrolment from baseline characteristics ----
# Control follow-up starts on the first visit. Prior utilisation is therefore
# unavailable for controls and cannot be included as a baseline predictor.
z <- as.integer(p$comparison_group == "HSG")
if (length(unique(z)) != 2) stop("Both groups are needed for propensity weighting.")

x <- p %>%
  transmute(
    age_at_reference, gender_group, citizenship_group, ethnicity_group, chas_group,
    smoking_group, first_encounter_period, first_encounter_quarter, clinic_group = clinic,
    chronic_disease_count_capped = pmin(chronic_disease_count, 5),
    patient_diabetes_flag, patient_pre_diabetes_flag, patient_hypertension_flag,
    patient_lipid_disorder_flag, patient_asthma_flag, patient_copd_flag,
    patient_ihd_any_flag, patient_kidney_disease_flag
  )

# Pool small clinics and entry quarters with fewer than 25 patients.
for (name in names(x)) {
  values <- x[[name]]
  if (is.logical(values)) x[[name]] <- as.integer(values)
  if (is.character(values)) {
    values[is.na(values) | values == ""] <- "Unknown"
    if (name %in% c("clinic_group", "first_encounter_quarter")) {
      counts <- table(values)
      values[values %in% names(counts)[counts < 25]] <- "Other/rare"
    }
    x[[name]] <- factor(values)
  }
}
if (anyNA(x)) stop("Missing values in the baseline predictors.")

# Omit predictors that have only one value. Allow a curved association with age.
predictors <- names(x)
for (name in names(x)) {
  if (n_distinct(x[[name]]) < 2) predictors <- setdiff(predictors, name)
}
if (!length(predictors)) stop("No varying baseline predictors.")
if (n_distinct(x$age_at_reference) >= 5) {
  predictors[predictors == "age_at_reference"] <- "splines::ns(age_at_reference, df = 4)"
}

# Drop redundant columns, for example when the entry quarter already determines the period.
design <- model.matrix(reformulate(predictors), data = x)
decomp <- qr(design)
keep <- sort(decomp$pivot[seq_len(decomp$rank)])
design_info <- tibble(term = colnames(design), retained = seq_len(ncol(design)) %in% keep)
design <- design[, keep, drop = FALSE]
if (ncol(design) >= nrow(design)) stop("Too few patients for the propensity model.")

if (PS_METHOD == "glm") {
  fit <- glm.fit(design, z, family = binomial(), control = glm.control(maxit = 200))
  method <- "Ordinary logistic regression"
} else if (PS_METHOD == "brglm2") {
  fit <- brglm2::brglmFit(x = design, y = z, family = binomial(),
                         control = brglm2::brglmControl(type = "AS_mean", maxit = 200))
  method <- "Mean bias-reduced logistic regression"
} else {
  stop("PS_METHOD must be glm or brglm2.")
}
ps <- as.numeric(fit$fitted.values)
if (!isTRUE(fit$converged) || any(!is.finite(coef(fit))) || any(!is.finite(ps))) {
  stop("The propensity model did not yield a valid fit.")
}
common_low <- max(min(ps[z == 1]), min(ps[z == 0]))
common_high <- min(max(ps[z == 1]), max(ps[z == 0]))
if (common_low > common_high) stop("The two groups have no overlapping propensity scores.")

# Stabilise the weights. Limit extreme weights at the 1st and 99th percentiles.
pr <- mean(z)
bounded <- pmin(pmax(ps, 0.01), 0.99)
stabilized <- ifelse(z == 1, pr / bounded, (1 - pr) / (1 - bounded))
limits <- quantile(stabilized, c(0.01, 0.99), names = FALSE)
trimmed <- pmin(pmax(stabilized, limits[1]), limits[2])
w <- trimmed / mean(trimmed)
stopifnot(all(is.finite(w)), all(w > 0), abs(mean(w) - 1) < 1e-8)

weights <- p %>%
  mutate(hsg_exposed = z, observation_start_date = obs_start, observation_end_date = obs_end,
         person_years = (as.numeric(obs_end - obs_start) + 1) / 365.25,
         iptw_final = w)

# Check overlap, weights and balance before interpreting the rate differences ----
diagnostics <- file.path(OUT_DIR, "diagnostics")
dir.create(diagnostics, showWarnings = FALSE)
write_csv(design_info, file.path(diagnostics, "Figure_4_PS_design.csv"))
coefficients <- tibble(term = colnames(design), coefficient = as.numeric(coef(fit)))
write_csv(coefficients, file.path(diagnostics, "Figure_4_PS_coefficients.csv"))

summaries <- tibble()
for (label in c("Overall", "HSG", "Non-HSG")) {
  i <- rep(TRUE, nrow(p))
  if (label == "HSG") i <- z == 1
  if (label == "Non-HSG") i <- z == 0
  group_summary <- tibble(
    group = label, n_patients = sum(i), n_hsg = sum(z[i]), n_nonhsg = sum(1 - z[i]),
    ps_model = method, converged = fit$converged, treated_probability = pr,
    ps_min_raw = min(ps[i]), ps_p01_raw = quantile(ps[i], 0.01, names = FALSE),
    ps_median_raw = median(ps[i]), ps_p99_raw = quantile(ps[i], 0.99, names = FALSE),
    ps_max_raw = max(ps[i]), common_support_low = common_low, common_support_high = common_high,
    n_outside_common_support = sum(ps[i] < common_low | ps[i] > common_high),
    ps_lower_bound = 0.01, ps_upper_bound = 0.99,
    n_bounded = sum(ps[i] != bounded[i]), n_truncated = sum(stabilized[i] != trimmed[i]),
    iptw_lower_cut = limits[1], iptw_upper_cut = limits[2],
    iptw_min = min(w[i]), iptw_median = median(w[i]), iptw_mean = mean(w[i]),
    iptw_max = max(w[i]), effective_n = sum(w[i])^2 / sum(w[i]^2)
  )
  summaries <- bind_rows(summaries, group_summary)
}
write_csv(summaries, file.path(diagnostics, "Figure_4_propensity_score_weight_diagnostics.csv"))

# Report care history for comparison only. It was omitted from the propensity model.
history <- d %>%
  mutate(prior = encounter_date < HSG_START_DATE & encounter_date < obs_start) %>%
  group_by(patient) %>%
  summarise(
    pre_hsg_unique_encounter_dates = n_distinct(encounter_date[prior]),
    pre_hsg_encounter_rows = sum(prior),
    pre_hsg_any_bmi_bp_smoking = as.integer(any(prior & row_bmi_bp_smoking)),
    pre_hsg_any_screening = as.integer(any(prior & screening_eligible)),
    pre_hsg_any_lab_proxy = as.integer(any(prior & row_lab_proxy)), .groups = "drop"
  )
history <- history[match(p$patient, history$patient), ]
visit_counts <- history$pre_hsg_unique_encounter_dates
row_counts <- history$pre_hsg_encounter_rows
x$pre_hsg_unique_encounter_dates_capped <- pmin(visit_counts, quantile(visit_counts, 0.99))
x$pre_hsg_encounter_rows_capped <- pmin(row_counts, quantile(row_counts, 0.99))
x$pre_hsg_any_bmi_bp_smoking <- history$pre_hsg_any_bmi_bp_smoking
x$pre_hsg_any_screening <- history$pre_hsg_any_screening
x$pre_hsg_any_lab_proxy <- history$pre_hsg_any_lab_proxy
x <- relocate(x, starts_with("pre_hsg"), .before = patient_diabetes_flag)

audit <- tibble(variable = names(x), status = "included")
for (j in seq_along(x)) {
  if (n_distinct(x[[j]]) < 2) audit$status[j] <- "constant"
}
audit$status[startsWith(audit$variable, "pre_hsg")] <- "no observable pre-index care history in at least one arm"
write_csv(audit, file.path(diagnostics, "Figure_4_PS_covariates.csv"))

# The standardised difference is the difference in means divided by the pooled SD.
# For a category, the mean is the proportion of patients in that category.
x$chronic_disease_count <- p$chronic_disease_count
x$pre_hsg_unique_encounter_dates <- visit_counts
x$pre_hsg_encounter_rows <- row_counts
balance <- tibble()
h <- z == 1
for (name in names(x)) {
  values <- x[[name]]
  categories <- if (is.factor(values)) levels(values) else NA_character_
  for (category in categories) {
    y <- if (is.na(category)) as.numeric(values) else as.numeric(values == category)
    row <- tibble(variable = name, level = category)
    for (step in c("unweighted", "weighted")) {
      weight <- if (step == "unweighted") rep(1, length(y)) else w
      a <- weighted.mean(y[h], weight[h])
      b <- weighted.mean(y[!h], weight[!h])
      var_a <- weighted.mean((y[h] - a)^2, weight[h])
      var_b <- weighted.mean((y[!h] - b)^2, weight[!h])
      pooled <- sqrt((var_a + var_b) / 2)
      smd <- if (pooled > 0) (a - b) / pooled else NA_real_
      if (step == "unweighted") {
        row$mean_hsg <- a
        row$mean_nonhsg <- b
        row$smd_unweighted <- smd
      } else {
        row$weighted_mean_hsg <- a
        row$weighted_mean_nonhsg <- b
        row$smd_weighted <- smd
      }
    }
    balance <- bind_rows(balance, row)
  }
}
balance$abs_smd_unweighted <- abs(balance$smd_unweighted)
balance$abs_smd_weighted <- abs(balance$smd_weighted)
write_csv(balance, file.path(diagnostics, "Figure_4_IPTW_covariate_balance_SMD.csv"))

# Figure 4. Each process has its own eligible population. ----
# Cardiovascular risk screening excludes the four baseline conditions.
# Monitoring remains available to patients with the relevant diagnosis.
weights$all_eligible <- TRUE
endpoints <- tribble(
  ~panel, ~endpoint_id, ~endpoint_label, ~endpoint_domain, ~denominator_col, ~event_col,
  "A", "fit", "FIT/FOBT", "Age >=50", "denom_age_ge50", "fit",
  "B", "cvrf_screening", "Cardiovascular screening (HbA1c/lipids)", "No pre-existing diabetes, hypertension, lipid disorder or chronic CVD", "denom_cvrf", "cvrf_screening",
  "C", "hypertension_bp_assessment", "BP assessment", "Hypertension", "patient_hypertension_flag", "bp_assessment",
  "D", "hypertension_renal_monitoring", "Renal monitoring (hypertension)", "Hypertension", "patient_hypertension_flag", "renal",
  "E", "lipid_disorder_lipid_monitoring", "Lipid monitoring", "Lipid disorder", "patient_lipid_disorder_flag", "lipid",
  "F", "diabetes_hba1c", "HbA1c monitoring", "Diabetes mellitus", "patient_diabetes_flag", "hba1c",
  "G", "diabetes_drp", "Diabetic retinal photography", "Diabetes mellitus", "patient_diabetes_flag", "drp",
  "H", "diabetes_dfs", "Diabetic foot screening", "Diabetes mellitus", "patient_diabetes_flag", "dfs",
  "I", "diabetes_renal_monitoring", "Renal monitoring (diabetes)", "Diabetes mellitus", "patient_diabetes_flag", "renal",
  "J", "hpv_pap", "HPV/Pap", "Women 40-69", "denom_women_40_69", "hpv",
  "K", "asthma_respiratory_assessment", "Respiratory assessment", "Asthma", "patient_asthma_flag", "respi",
  "L", "vaccine_influenza_pneumococcal", "Influenza/pneumococcal vaccination", "Vaccine-eligible", "vaccination_eligible_flag", "vaccination",
  "Supplemental 1", "annual_health_plan", "Annual health plan", "All eligible patients", "all_eligible", "annual_health_plan",
  "Supplemental 2", "bmi_bp_smoking", "BMI/BP/smoking assessment", "All eligible patients", "all_eligible", "bmi_bp_smoking",
  "Supplemental 3", "mammography", "Mammography", "Women 50-69", "denom_women_50_69", "mmg"
) %>%
  mutate(endpoint_order = row_number(),
         display_set = if_else(panel %in% LETTERS[1:12], "Figure 4", "Supplemental"),
         unit = "events per person-year")

# Each participant contributes one observation day at both window boundaries,
# or one day in total when follow-up begins and ends on the same date.
stopifnot(
  !anyDuplicated(weights$patient), !anyDuplicated(endpoints$endpoint_id),
  all(is.finite(weights$person_years)), all(weights$person_years > 0),
  all(abs(weights$person_years * 365.25 - as.numeric(weights$obs_end - weights$obs_start) - 1) < 1e-8),
  !any(weights$denom_cvrf & (weights$patient_diabetes_flag | weights$patient_hypertension_flag |
                             weights$patient_lipid_disorder_flag | weights$patient_chronic_cvd_flag))
)

events <- unique(endpoints$event_col)
if (anyNA(weights[unique(endpoints$denominator_col)])) stop("Unknown endpoint eligibility.")
if (anyDuplicated(pd[c("patient", "encounter_date")])) stop("Duplicate patient-dates.")
if (anyNA(pd[events])) stop("Missing patient-date event indicators.")

# Count each service once per patient-day within the observation window ----
counts <- pd %>%
  select(patient, encounter_date, all_of(events)) %>%
  inner_join(select(weights, patient, obs_start, obs_end), by = "patient") %>%
  filter(encounter_date >= obs_start, encounter_date <= obs_end) %>%
  group_by(patient) %>%
  summarise(across(all_of(events), sum, .names = "cnt_{.col}"), .groups = "drop")

# Keep the full person-time of eligible patients with no qualifying encounters.
patients <- left_join(weights, counts, by = "patient")
for (name in paste0("cnt_", events)) {
  patients[[name]] <- coalesce(patients[[name]], 0)
}

subgroups <- with(patients, list(
  "Overall" = rep(TRUE, nrow(patients)),
  "Age 40-64" = age_at_reference >= 40 & age_at_reference <= 64,
  "Age >=65" = age_at_reference >= 65,
  "SG Citizen" = citizenship_group == "SG Citizen",
  "Permanent resident" = citizenship_group == "Permanent resident",
  "Female" = gender_group == "Female",
  "Male" = gender_group == "Male",
  "CHAS Green" = chas_group == "CHAS Green",
  "CHAS Orange" = chas_group == "CHAS Orange",
  "CHAS Blue" = chas_group == "CHAS Blue",
  "Chinese" = ethnicity_group == "Chinese",
  "Malay" = ethnicity_group == "Malay",
  "Indian" = ethnicity_group == "Indian",
  "0 chronic diseases" = chronic_disease_count == 0,
  "1 chronic disease" = chronic_disease_count == 1,
  ">=2 chronic diseases" = chronic_disease_count >= 2,
  "Diabetes mellitus" = patient_diabetes_flag,
  "Hypertension" = patient_hypertension_flag,
  "Lipid disorder" = patient_lipid_disorder_flag,
  "Asthma" = patient_asthma_flag
))

table_dir <- file.path(OUT_DIR, "tables")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
write_csv(endpoints, file.path(table_dir, "Figure_4_endpoint_definitions.csv"))
write_csv(count(patients, population_short, comparison_group, name = "patients"),
          file.path(table_dir, "Figure_4_population_counts.csv"))

# Primary and clinic-adjusted rate comparisons ----
# Both analyses use the same patient weights. Only the sensitivity model
# estimates clinic fixed effects and clusters its sandwich covariance by clinic.
dat <- select(patients, hsg_exposed, clinic, person_years, iptw_final)
for (analysis in c("primary", "clinic_FE_sensitivity")) {
  clinic_fe <- analysis == "clinic_FE_sensitivity"
  path <- file.path(OUT_DIR, analysis, "tables")
  folder <- file.path(OUT_DIR, analysis, "plots")
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  rows <- vector("list", nrow(endpoints) * length(subgroups))
  k <- 0L
  for (i in seq_len(nrow(endpoints))) {
    endpoint <- endpoints[i, ]
    eligible <- patients[[endpoint$denominator_col]]
    dat$events <- patients[[paste0("cnt_", endpoint$event_col)]]
    for (j in seq_along(subgroups)) {
      k <- k + 1L
      d <- dat[which(eligible & subgroups[[j]]), , drop = FALSE]
      n_eligible <- nrow(d)
      known <- !is.na(d$clinic) & nzchar(trimws(d$clinic)) & d$clinic != "Unknown"
      if (clinic_fe) d <- d[known, , drop = FALSE]
      h <- d$hsg_exposed == 1
      y <- d$events
      t <- d$person_years
      w <- d$iptw_final
      a <- if (any(h)) sum(w[h] * y[h]) / sum(w[h] * t[h]) else NA_real_
      b <- if (any(!h)) sum(w[!h] * y[!h]) / sum(w[!h] * t[!h]) else NA_real_
      by_site <- table(d$clinic, factor(h, levels = c(FALSE, TRUE)))
      shared <- rownames(by_site)[rowSums(by_site > 0) == 2L]
      informative <- length(intersect(shared, d$clinic[y > 0]))

      # Keep the observed events and person-years even when no model can be fit.
      result <- tibble(
        analysis = if (clinic_fe) "clinic_FE_sensitivity" else "primary",
        n_eligible = n_eligible, n_missing_clinic_excluded = n_eligible - nrow(d),
        n_total = nrow(d), n_hsg = sum(h), n_nonhsg = sum(!h),
        n_clinics = nrow(by_site), n_informative_clinics = informative, n_clusters_used = NA_integer_,
        n_event_clinics = n_distinct(d$clinic[y > 0], na.rm = TRUE),
        person_years_total = sum(t), person_years_hsg = sum(t[h]), person_years_nonhsg = sum(t[!h]),
        events_total = sum(y), events_hsg = sum(y[h]), events_nonhsg = sum(y[!h]),
        weighted_empirical_rate_hsg_per_py = a, weighted_empirical_rate_nonhsg_per_py = b,
        weighted_empirical_ird_per_py = a - b, model_rate_hsg_per_py = NA_real_,
        model_rate_nonhsg_per_py = NA_real_, model_ird_per_py = NA_real_,
        model_ird_se_per_py = NA_real_, model_ird_ci_low_per_py = NA_real_,
        model_ird_ci_high_per_py = NA_real_, model_ird_p_value = NA_real_,
        model_status = "OK", model_warning = NA_character_, estimable = FALSE,
        outcome_model_clinic_fixed_effect = clinic_fe, outcome_model_vcov_type = NA_character_,
        zero_event_continuity_applied = FALSE, zero_event_continuity_note = NA_character_
      )

      # Some subgroups cannot occur within the endpoint's eligible population.
      # For example, patients with diabetes can undergo HbA1c monitoring in F,
      # but cannot enter the cardiovascular screening analysis in B.
      subgroup <- names(subgroups)[j]
      ineligible <- (endpoint$denominator_col == "denom_cvrf" &&
                       subgroup %in% c("Diabetes mellitus", "Hypertension", "Lipid disorder")) ||
                    (endpoint$denominator_col %in% c("denom_women_40_69", "denom_women_50_69") &&
                       subgroup == "Male") ||
                    (endpoint$denominator_col %in% c("patient_diabetes_flag", "patient_hypertension_flag",
                                                      "patient_lipid_disorder_flag", "patient_asthma_flag") &&
                       subgroup == "0 chronic diseases")
      result$structurally_ineligible <- ineligible
      reason <- NA_character_
      if (ineligible) {
        stopifnot(n_eligible == 0L)
        reason <- "subgroup excluded by the endpoint definition"
      } else if (n_eligible == 0L) {
        reason <- "no eligible patients observed"
      } else if (min(sum(h), sum(!h)) < 10L) {
        reason <- "fewer than 10 patients in one or both arms"
      } else if (min(sum(t[h]), sum(t[!h])) < 0.25) {
        reason <- "less than 0.25 person-years in an arm"
      } else if (!any(y > 0)) {
        reason <- "no observed events"
      } else if (clinic_fe && informative < 2L) {
        reason <- "fewer than two informative clinics"
      }

      if (is.na(reason)) {
        # A single empty arm receives a total of 0.5 events for model fitting
        # only. The raw counts and empirical rates above are unchanged.
        d$events_model <- y
        if (!any(y[h] > 0) || !any(y[!h] > 0)) {
          empty <- if (!any(y[h] > 0)) h else !h
          d$events_model[empty] <- 0.5 / sum(empty)
          result$zero_event_continuity_applied <- TRUE
          result$zero_event_continuity_note <- paste(
            "0.5 events distributed across the", if (!any(y[h] > 0)) "HSG" else "non-HSG",
            "arm for model fitting only"
          )
        }

        # A failed robust covariance estimate leaves the comparison non-estimable.
        model <- tryCatch({
          total_py <- sum(d$person_years * d$iptw_final)
          if (!clinic_fe) {
            fit <- glm(events_model ~ hsg_exposed, family = quasipoisson(link = "log"),
                       data = d, weights = iptw_final, offset = log(person_years),
                       control = glm.control(maxit = 200, epsilon = 1e-12))
            v <- sandwich::vcovHC(fit, type = "HC0")
          } else {
            # The quasi-score and its clinic totals depend only on the weighted
            # events and person-time within each clinic x arm cell. Collapsing these
            # cells avoids fitting a large indicator matrix for every subgroup.
            cells <- d %>%
              group_by(clinic, hsg_exposed) %>%
              summarise(y = sum(iptw_final * events_model), py = sum(iptw_final * person_years),
                        .groups = "drop_last") %>%
              # A clinic with no events contributes its limiting rate of zero to
              # standardisation. Its person-time remains in total_py.
              filter(sum(y) > 0) %>%
              ungroup() %>%
              mutate(clinic = factor(clinic))
            shared <- cells %>% add_count(clinic) %>% filter(n == 2L)
            if (nrow(shared) < 4L || any(tapply(shared$y, shared$hsg_exposed, sum) <= 0)) {
              stop("Insufficient within-clinic information in the two arms")
            }
            fit <- glm(y ~ hsg_exposed + clinic, family = quasipoisson(link = "log"),
                       data = cells, offset = log(py), control = glm.control(maxit = 200, epsilon = 1e-12))
            v <- sandwich::vcovCL(fit, cluster = cells$clinic, type = "HC0", cadjust = TRUE)
          }

          if (!isTRUE(fit$converged) || fit$rank != length(coef(fit)) ||
              any(!is.finite(coef(fit))) || any(!is.finite(v))) {
            stop("Unstable, singular or non-convergent fit")
          }

          # Standardise both arm predictions to the same weighted person-time.
          # The offset is omitted from the unit-time prediction and appears
          # only in the person-time share.
          design <- model.matrix(fit)
          v <- v[colnames(design), colnames(design), drop = FALSE]
          share <- fit$prior.weights * exp(fit$offset) / total_py
          design[, "hsg_exposed"] <- 1
          hsg <- share * exp(drop(design %*% coef(fit)))
          gradient_hsg <- colSums(design * hsg)
          design[, "hsg_exposed"] <- 0
          nonhsg <- share * exp(drop(design %*% coef(fit)))
          gradient_nonhsg <- colSums(design * nonhsg)

          # Apply the delta method to the paired contrast, including
          # covariance between both rates from the same regression.
          contrast <- sum(hsg) - sum(nonhsg)
          gradient <- gradient_hsg - gradient_nonhsg
          variance <- drop(crossprod(gradient, v %*% gradient))
          if (!is.finite(variance) || variance <= 0 || !is.finite(contrast)) {
            stop("Non-positive or undefined robust variance")
          }
          se <- sqrt(variance)
          if (se <= sqrt(.Machine$double.eps) * max(sum(hsg), sum(nonhsg))) {
            stop("Numerically degenerate robust interval")
          }
          list(model_rate_hsg_per_py = sum(hsg), model_rate_nonhsg_per_py = sum(nonhsg),
               model_ird_per_py = contrast, model_ird_se_per_py = se,
               model_ird_ci_low_per_py = contrast - qnorm(0.975) * se,
               model_ird_ci_high_per_py = contrast + qnorm(0.975) * se,
               model_ird_p_value = 2 * pnorm(-abs(contrast / se)),
               n_clusters_used = if (clinic_fe) nlevels(cells$clinic) else NA_integer_)
        }, error = identity, warning = identity)

        if (inherits(model, "warning")) {
          result$model_warning <- conditionMessage(model)
          reason <- "model warning, see model_warning"
        } else if (inherits(model, "error")) {
          reason <- conditionMessage(model)
        } else {
          result[names(model)] <- model
          result$outcome_model_vcov_type <- if (clinic_fe) "Clinic-clustered HC0 (G/(G-1))" else "Patient HC0"
          result$estimable <- TRUE
        }
      }
      if (ineligible) {
        result$model_status <- "Ineligible by definition"
      } else if (!is.na(reason)) {
        result$model_status <- paste("Not estimable -", reason)
      }
      result$subgroup_label <- names(subgroups)[j]
      result$subgroup_order <- j
      rows[[k]] <- bind_cols(endpoint, result)
    }
  }

  results <- bind_rows(rows)
  write_csv(count(results, model_status, name = "comparisons"), file.path(path, "Figure_4_model_status.csv"))
  overall <- filter(results, subgroup_label == "Overall")
  if (!clinic_fe) {
    primary <- overall
    # Independently check cardiovascular screening events and person-time.
    cv <- filter(primary, endpoint_id == "cvrf_screening")
    ix <- match(pd$patient, weights$patient)
    in_window <- pd$encounter_date >= weights$obs_start[ix] & pd$encounter_date <= weights$obs_end[ix]
    stopifnot(
      nrow(cv) == 1L, cv$n_total == sum(weights$denom_cvrf),
      cv$events_total == sum(pd$cvrf_screening & weights$denom_cvrf[ix] & in_window),
      abs(cv$person_years_total - sum(weights$person_years[weights$denom_cvrf])) < 1e-7
    )
  } else {
    sensitivity <- overall
  }

  # Retain unrounded estimates in all tables. Display additional digits if
  # the usual three significant figures obscure the interval endpoints.
  results$result_print <- ifelse(results$structurally_ineligible, "Ineligible", "Not estimable")
  for (r in which(results$estimable)) {
    interval <- c(results$model_ird_per_py[r], results$model_ird_ci_low_per_py[r],
                  results$model_ird_ci_high_per_py[r])
    for (digits in 3:15) {
      values <- sprintf("%.*g", digits, interval)
      if (length(unique(values)) == 3L) break
    }
    results$result_print[r] <- paste0(values[1], " (", values[2], " to ", values[3], ")")
  }
  stopifnot(
    identical(unique(results$panel[results$display_set == "Figure 4"]), LETTERS[1:12]),
    !any(results$structurally_ineligible & (results$estimable | results$n_eligible > 0)),
    all(results$model_ird_ci_low_per_py[results$estimable] < results$model_ird_per_py[results$estimable]),
    all(results$model_ird_ci_high_per_py[results$estimable] > results$model_ird_per_py[results$estimable])
  )
  write_csv(results, file.path(path, "Figure_4_IPTW_IRD_all_endpoint_results.csv"))
  compact <- results %>%
    transmute(
      analysis, display_set, panel, endpoint_id, endpoint_domain, endpoint_label, subgroup_label,
      structurally_ineligible, unit,
      n_eligible, n_total, n_hsg, n_nonhsg, person_years_total, events_total, events_hsg,
      events_nonhsg, hsg_rate_events_per_person_year = model_rate_hsg_per_py,
      nonhsg_rate_events_per_person_year = model_rate_nonhsg_per_py,
      ird_events_per_person_year = model_ird_per_py, ci_low_events_per_person_year = model_ird_ci_low_per_py,
      ci_high_events_per_person_year = model_ird_ci_high_per_py, p_value = model_ird_p_value,
      result_print,
      model_status, n_clinics, n_informative_clinics, outcome_model_clinic_fixed_effect,
      outcome_model_vcov_type, zero_event_continuity_applied, zero_event_continuity_note
    )
  write_csv(compact, file.path(path, "Figure_4_IPTW_IRD_manuscript_results_compact.csv"))
  write_csv(filter(compact, display_set == "Figure 4"), file.path(path, "Figure_4_A_to_L.csv"))
  write_csv(filter(compact, display_set == "Supplemental"), file.path(path, "Figure_4_supplemental.csv"))
  raw <- overall %>%
    transmute(analysis, display_set, panel, unit, endpoint_id, endpoint = endpoint_label, denominator_col, n = n_total,
              estimate = model_ird_per_py, conf_low = model_ird_ci_low_per_py,
              conf_high = model_ird_ci_high_per_py, p_value = model_ird_p_value,
              model_status, zero_event_continuity_applied)
  write_csv(raw, file.path(path, "figure4_IPTW_results_raw.csv"))

  # Draw the overall contrasts and then one forest plot for each endpoint.
  # Separate columns show the confidence intervals and their numerical bounds.
  note <- if (clinic_fe) {
    "Sensitivity analysis with clinic fixed effects and clinic-clustered standard errors"
  } else {
    "Primary analysis with patient-level robust standard errors"
  }
  caption <- paste(
    "IRD is the HSG minus non-HSG incidence rate difference in events per person-year.",
    "Ineligible indicates exclusion by definition. NE indicates a non-estimable comparison.",
    "* The arm with no recorded events received a total of 0.5 events for model fitting only.",
    sep = "\n"
  )
  charts <- list()
  for (id in c("overall", endpoints$endpoint_id)) {
    if (id == "overall") {
      x <- filter(results, subgroup_label == "Overall", display_set == "Figure 4")
      labels <- paste(x$panel, x$endpoint_label)
      heading <- "Figure 4. IPTW-adjusted incidence rate differences"
      subtitle <- note
    } else {
      x <- filter(results, endpoint_id == id)
      labels <- x$subgroup_label
      heading <- paste(x$panel[1], x$endpoint_label[1])
      subtitle <- paste0(x$endpoint_domain[1], " (n = ", format(x$n_total[1], big.mark = ","), ")")
    }
    x$position <- rev(seq_len(nrow(x)))
    x$text <- x$result_print
    x$text[!x$estimable & !x$structurally_ineligible] <- "NE"
    corrected <- x$estimable & x$zero_event_continuity_applied
    x$text[corrected] <- paste0(x$text[corrected], " *")
    keep <- filter(x, estimable)

    # Reserve room for the numerical column without changing the axis units.
    limits <- range(c(0, keep$model_ird_ci_low_per_py, keep$model_ird_ci_high_per_py))
    if (diff(limits) == 0) limits <- c(-0.5, 0.5)
    breaks <- pretty(limits, n = 4)
    breaks <- breaks[breaks >= limits[1] & breaks <= limits[2]]
    width <- diff(limits)
    text_x <- limits[2] + 0.08 * width
    x$label_start <- text_x
    charts[[id]] <- ggplot(x, aes(y = position)) +
      geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey50") +
      geom_segment(data = keep, aes(x = model_ird_ci_low_per_py,
                                    xend = model_ird_ci_high_per_py, yend = position),
                   linewidth = 0.55, colour = "#315878") +
      geom_point(data = keep, aes(x = model_ird_per_py), colour = "#183A57", shape = 15, size = 2) +
      geom_text(aes(x = label_start, label = text), hjust = 0, size = 3) +
      annotate("text", x = text_x, y = nrow(x) + 1.15, label = "IRD (95% CI)",
               size = 3, hjust = 0, fontface = "bold") +
      scale_x_continuous(limits = c(limits[1] - 0.05 * width, limits[2] + 1.04 * width),
                         breaks = breaks, expand = c(0, 0)) +
      scale_y_continuous(breaks = x$position, labels = labels, limits = c(0.4, nrow(x) + 1.8),
                         expand = c(0, 0)) +
      labs(title = heading, subtitle = subtitle, y = NULL, x = "IRD (events per person-year)") +
      theme_minimal(base_size = 10) +
      theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
            panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.25),
            axis.text.y = element_text(colour = "grey15"), axis.title.x = element_text(hjust = 0.15),
            plot.title.position = "plot", plot.caption.position = "plot",
            plot.title = element_text(face = "bold", size = 11, colour = "#183A57"),
            plot.subtitle = element_text(size = 9),
            plot.caption = element_text(hjust = 0), plot.margin = margin(8, 10, 8, 10))
  }
  ggsave(file.path(folder, "figure4_raw_forest.png"), charts$overall + labs(caption = caption),
         width = 10, height = 6, dpi = FIG_DPI)

  # Each page of the detailed PDF corresponds to one panel, followed by
  # the three supplemental endpoints. The combined PDF contains A to L only.
  grDevices::pdf(file.path(folder, "figure4_subgroups.pdf"), width = 9, height = 8, useDingbats = FALSE)
  tryCatch({
    for (id in endpoints$endpoint_id) {
      print(charts[[id]] + labs(caption = paste(note, caption, sep = "\n")))
    }
  }, finally = grDevices::dev.off())

  main_ids <- endpoints$endpoint_id[endpoints$display_set == "Figure 4"]
  grDevices::pdf(file.path(folder, "Figure_4_A_to_L.pdf"), width = 28, height = 19, useDingbats = FALSE)
  tryCatch({
    grid::grid.newpage()
    heights <- grid::unit(c(0.6, 5.8, 5.8, 5.8, 1), "in")
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(5, 4, heights = heights)))
    grid::grid.text(paste("Figure 4. IPTW-adjusted incidence rate differences", note, sep = "     "),
                    gp = grid::gpar(fontsize = 14, fontface = "bold"),
                    vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1:4))
    for (i in seq_along(main_ids)) {
      cell <- grid::viewport(layout.pos.row = 2 + (i - 1) %/% 4, layout.pos.col = 1 + (i - 1) %% 4)
      print(charts[[main_ids[i]]], vp = cell)
    }
    grid::grid.text(caption, gp = grid::gpar(fontsize = 10),
                    vp = grid::viewport(layout.pos.row = 5, layout.pos.col = 1:4))
    grid::popViewport()
  }, finally = grDevices::dev.off())
}
