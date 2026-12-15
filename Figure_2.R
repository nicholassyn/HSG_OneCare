# Figure 2. Monthly care, combinations of services, screening tests and patient coverage
# Healthier SG, OneCare cohort reanalysis

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(lubridate)
library(tibble)
library(ggplot2)
library(patchwork)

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
                     paste0("Figure_2_", format(Sys.time(), "%Y%m%d_%H%M%S")))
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

# Figure 2A. Each patient contributes at most one visit per date ----
colours <- c("HSG" = "#58A5D1", "Non-HSG" = "#9372C9")
# The screening composite includes cancer screening. Only its CVRF component
# is restricted by baseline disease. CVRF coverage is tabulated separately.
services <- tribble(
  ~module, ~event, ~denominator, ~label,
  "AHP", "annual_health_plan", "denom_all", "Annual health plan",
  "BMI/BP/smoking", "bmi_bp_smoking", "denom_all", "BMI/BP/smoking assessment",
  "Screening", "screening", "denom_all", "Screening",
  "Laboratory monitoring", "lab_monitoring", "denom_monitor", "Laboratory monitoring",
  "DRP/DFS", "drp_dfs", "denom_dm", "Diabetes complication screening",
  "Respiratory assessment", "respi", "denom_asthma", "Respiratory assessment",
  "Vaccination", "vaccination", "denom_vax", "Vaccination"
)
monthly <- tibble()
for (i in seq_len(nrow(services))) {
  eligible <- pd[[services$denominator[i]]]
  provided <- pd[[services$event[i]]]
  by_month <- tibble(
    block = pd$comparison_group, encounter_month = pd$encounter_month,
    eligible = eligible, provided = provided
  ) %>%
    group_by(block, encounter_month) %>%
    summarise(den = sum(eligible, na.rm = TRUE),
              num = sum(eligible & provided, na.rm = TRUE), .groups = "drop")
  by_month$module <- services$module[i]
  by_month$pct <- if_else(by_month$den > 0, 100 * by_month$num / by_month$den, NA_real_)
  monthly <- bind_rows(monthly, by_month)
}
stopifnot(all(monthly$num <= monthly$den))
write_csv(monthly, file.path(OUT_DIR, "figure2A_monthly_service_composition.csv"))

# Annual health plans are shown for enrolled patients only.
monthly$module <- factor(monthly$module, levels = services$module,
                         labels = str_wrap(services$label, 23))
a1 <- ggplot(filter(monthly, block == "HSG"), aes(encounter_month, pct)) +
  geom_col(na.rm = TRUE, fill = colours["HSG"]) +
  facet_grid(rows = vars(module), scales = "free_y", switch = "y") +
  scale_x_date(breaks = seq(STUDY_START_DATE, STUDY_END_DATE, by = "3 months"),
               date_labels = "%b\n%Y", limits = c(STUDY_START_DATE - 15, STUDY_END_DATE)) +
  labs(title = "HSG enrolled (I and III)", x = NULL, y = "Eligible patient-dates (%)") +
  theme_bw(base_size = 10) +
  theme(strip.text.y.left = element_text(angle = 0))

other_monthly <- filter(monthly, block == "Non-HSG", module != "Annual health plan")
a2 <- ggplot(other_monthly, aes(encounter_month, pct)) +
  geom_col(na.rm = TRUE, fill = colours["Non-HSG"]) +
  facet_grid(rows = vars(module), scales = "free_y", switch = "y") +
  scale_x_date(breaks = seq(STUDY_START_DATE, STUDY_END_DATE, by = "3 months"),
               date_labels = "%b\n%Y", limits = c(STUDY_START_DATE - 15, STUDY_END_DATE)) +
  labs(title = "Non-HSG (II and IV)", x = NULL, y = "Eligible patient-dates (%)") +
  theme_bw(base_size = 10) +
  theme(strip.text.y.left = element_text(angle = 0))
if (nrow(a1$data) && nrow(a2$data)) {
  a <- (a1 / a2) + plot_layout(heights = c(7, 6))
} else if (nrow(a1$data)) {
  a <- a1
} else {
  a <- a2
}
ggsave(file.path(OUT_DIR, "figure2A_raw.png"), a, width = 10, height = 12, dpi = FIG_DPI, bg = "white")

# Figure 2B. Count combinations of services on HSG patient-dates ----
hsg <- pd %>%
  filter(comparison_group == "HSG") %>%
  select(all_of(services$event))
for (event in services$event) {
  hsg[[event]][is.na(hsg[[event]])] <- FALSE
}
hsg <- hsg[rowSums(hsg) > 0, ]
patterns <- hsg %>%
  group_by(across(everything())) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(desc(n)) %>%
  slice_head(n = 20) %>%
  mutate(rank = row_number())

patterns$combo <- character(nrow(patterns))
for (i in seq_len(nrow(patterns))) {
  present <- unlist(patterns[i, services$event], use.names = FALSE)
  patterns$combo[i] <- paste(services$label[present], collapse = " + ")
}

top <- select(patterns, combo, n, rank)
dots_data <- patterns %>%
  select(-n) %>%
  pivot_longer(all_of(services$event), names_to = "event", values_to = "present") %>%
  mutate(care_process = services$label[match(event, services$event)]) %>%
  select(combo, rank, care_process, present)
write_csv(top, file.path(OUT_DIR, "figure2B_top_combinations.csv"))
write_csv(dots_data, file.path(OUT_DIR, "figure2B_matrix.csv"))
dots_data$care_process <- factor(dots_data$care_process, levels = rev(services$label))
bars <- ggplot(top, aes(rank, n)) +
  geom_col(fill = colours["HSG"], colour = "grey30") +
  scale_x_continuous(breaks = top$rank, limits = c(0.5, max(c(1, top$rank)) + 0.5)) +
  labs(x = "Combination rank", y = "Patient-dates") +
  theme_bw(base_size = 10)
links <- dots_data %>% filter(present) %>% group_by(rank) %>% filter(n() > 1) %>% ungroup()
dots <- ggplot(dots_data, aes(rank, care_process)) +
  geom_line(data = links, aes(group = rank), linewidth = 0.4) +
  geom_point(aes(colour = present), size = 3) +
  scale_colour_manual(values = c("FALSE" = "grey83", "TRUE" = "#153F55"), guide = "none") +
  scale_x_continuous(breaks = top$rank, limits = c(0.5, max(c(1, top$rank)) + 0.5)) +
  labs(x = "Combination rank", y = NULL) +
  theme_bw(base_size = 10)
ggsave(file.path(OUT_DIR, "figure2B_raw_bars.png"), bars, width = 8, height = 3.5, dpi = FIG_DPI)
ggsave(file.path(OUT_DIR, "figure2B_raw_matrix.png"), dots, width = 8, height = 4, dpi = FIG_DPI)

ggsave(file.path(OUT_DIR, "figure2B_combined.png"), bars / dots, width = 10,
       height = 7, dpi = FIG_DPI, bg = "white")

# Figure 2C. Count each type of screening test once per source row ----
# Return to the encounter rows because several tests can occur on one date.
screening_patients <- p %>%
  filter(comparison_group == "HSG") %>%
  select(patient, denom_cvrf, denom_women_40_69, denom_women_50_69, denom_age_ge50)
scr <- d %>%
  filter(row_any_general_screening) %>%
  select(patient, screening_follow_up_outcome, screening_test_order, starts_with("row_screening_")) %>%
  inner_join(screening_patients, by = "patient")

# A FIT can count independently of a lipid test recorded on the same row.
tests <- tibble(
  Lipid = scr$denom_cvrf & scr$row_screening_lipid,
  HbA1c = scr$denom_cvrf & scr$row_screening_hba1c,
  FPG = scr$denom_cvrf & scr$row_screening_fpg,
  FIT = scr$denom_age_ge50 & scr$row_screening_fit,
  HPV_Pap = scr$denom_women_40_69 & scr$row_screening_hpv,
  MMG = scr$denom_women_50_69 & scr$row_screening_mmg
)

x <- tolower(scr$screening_follow_up_outcome)
# A test order alone does not establish the outcome of follow-up.
tests$follow_up <- case_when(
  is.na(x) ~ "No outcome recorded",
  grepl("[;|]", x) ~ "Multiple outcomes on one record",
  grepl("refus|declin", x) ~ "Declined referral",
  grepl("\\bsoc\\b|specialist|referr", x) ~ "Specialist assessment or referral",
  grepl("no (recorded )?follow[ -]?up outcome|follow[ -]?up outcome not recorded", x) ~ "No outcome recorded",
  grepl("no follow[ -]?up (needed|required)", x) ~ "No further follow-up required",
  grepl("follow|\\bgp\\b", x) ~ "Follow-up or GP review",
  grepl("\\bnormal\\b|no abnormal findings", x) ~ "Normal result",
  TRUE ~ "Other recorded outcome"
)

# Counts outside the six named tests and orders without outcomes are audited separately.
any_test <- scr$row_screening_lipid | scr$row_screening_hba1c | scr$row_screening_fpg |
  scr$row_screening_fit | scr$row_screening_hpv | scr$row_screening_mmg
n_tests <- rowSums(select(tests, -follow_up))
screen_totals <- tibble(
  screening_rows = nrow(scr),
  without_named_test = sum(!any_test),
  named_tests_but_none_eligible = sum(any_test & n_tests == 0),
  rows_with_eligible_tests = sum(n_tests > 0),
  multiple_eligible_tests = sum(n_tests > 1),
  eligible_tests = sum(n_tests),
  rows_with_order_but_no_outcome = sum(!is.na(scr$screening_test_order) & is.na(x))
)
write_csv(screen_totals, file.path(OUT_DIR, "figure2C_screening_totals.csv"))
screen_counts <- tests %>%
  pivot_longer(-follow_up, names_to = "screen_type", values_to = "recorded") %>%
  filter(recorded) %>%
  count(screen_type, follow_up, name = "n") %>%
  mutate(screen_type = recode(screen_type, HPV_Pap = "HPV/Pap"))
test_totals <- screen_counts %>% count(screen_type, wt = n, name = "tests")
outcome_totals <- screen_counts %>% count(follow_up, wt = n, name = "tests")
stopifnot(sum(test_totals$tests) == sum(n_tests), sum(outcome_totals$tests) == sum(n_tests))
write_csv(screen_counts, file.path(OUT_DIR, "figure2C_screening_flow_counts.csv"))
write_csv(test_totals, file.path(OUT_DIR, "figure2C_by_test.csv"))
write_csv(outcome_totals, file.path(OUT_DIR, "figure2C_by_outcome.csv"))
screen_counts$screen_type <- factor(screen_counts$screen_type,
                                   levels = c("Lipid", "HbA1c", "FPG", "FIT", "HPV/Pap", "MMG"))
c_plot <- ggplot(screen_counts, aes(screen_type, n, fill = follow_up)) +
  geom_col() +
  geom_text(data = test_totals, aes(screen_type, tests, label = format(tests, big.mark = ",")),
            inherit.aes = FALSE, vjust = -0.5) +
  scale_fill_viridis_d(option = "D", end = 0.9) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = "Recorded screening tests", fill = "Recorded follow-up") +
  theme_bw(base_size = 10)
ggsave(file.path(OUT_DIR, "figure2C_raw_counts.png"), c_plot, width = 11, height = 5, dpi = FIG_DPI)

# Each band joins one screening test to its recorded outcome.
# The thickness at either end is the number of tests in that cell.
if (nrow(screen_counts) > 0) {
  outcomes <- c("Normal result", "Follow-up or GP review", "Specialist assessment or referral",
                "Declined referral", "No outcome recorded", "No further follow-up required",
                "Multiple outcomes on one record", "Other recorded outcome")
  gap <- sum(screen_counts$n) * 0.055
  flow <- screen_counts %>%
    mutate(follow_up = factor(follow_up, levels = outcomes)) %>%
    arrange(screen_type, follow_up) %>%
    mutate(left = cumsum(n) - n + gap * (dense_rank(screen_type) - 1)) %>%
    arrange(follow_up, screen_type) %>%
    mutate(right = cumsum(n) - n + gap * (dense_rank(follow_up) - 1),
           band = row_number())
  stopifnot(!anyNA(flow))
  left_labels <- flow %>% group_by(screen_type) %>%
    summarise(centre = min(left) + sum(n) / 2, total = sum(n), .groups = "drop") %>%
    mutate(label = paste0(screen_type, " (", format(total, big.mark = ",", trim = TRUE), ")"))
  right_labels <- flow %>% group_by(follow_up) %>%
    summarise(centre = min(right) + sum(n) / 2, total = sum(n), .groups = "drop") %>%
    mutate(label = paste0(follow_up, " (", format(total, big.mark = ",", trim = TRUE), ")"))

  bands <- crossing(flow, x = seq(0, 1, length.out = 50)) %>%
    mutate(fraction = x^2 * (3 - 2 * x), y = left + (right - left) * fraction)
  flow_plot <- ggplot(bands) +
    geom_ribbon(aes(x, ymin = -y - n, ymax = -y, group = band, fill = screen_type),
                stat = "identity", alpha = 0.65) +
    geom_segment(data = left_labels, aes(x = 0, xend = 0, y = -centre - total / 2,
                 yend = -centre + total / 2), linewidth = 1) +
    geom_segment(data = right_labels, aes(x = 1, xend = 1, y = -centre - total / 2,
                 yend = -centre + total / 2), linewidth = 1) +
    geom_text(data = left_labels, aes(x = -0.03, y = -centre, label = label), hjust = 1, size = 3.5) +
    geom_text(data = right_labels, aes(x = 1.03, y = -centre, label = label), hjust = 0, size = 3.5) +
    scale_fill_manual(values = c("#F4AB72", "#86BD84", "#AE9ED4", "#7098C8", "#AE7770", "#6CC4BE"),
                      guide = "none") +
    coord_cartesian(xlim = c(-0.36, 1.83)) +
    theme_void()
  ggsave(file.path(OUT_DIR, "figure2C_screening_flow.png"), flow_plot,
         width = 12, height = 6.5, dpi = FIG_DPI, bg = "white")
}

# Figure 2D. A patient counts once if the service was recorded on any date ----
definitions <- tribble(
  ~patient_group, ~item, ~denominator, ~event,
  "CVRF screening eligible", "CVRF screening", "denom_cvrf", "cvrf_screening",
  "Women 40-69", "HPV/Pap screening", "denom_women_40_69", "hpv",
  "Women 50-69", "Mammography", "denom_women_50_69", "mmg",
  "Age >=50", "FIT/FOBT screening", "denom_age_ge50", "fit",
  "Diabetes", "HbA1c monitoring", "patient_diabetes_flag", "hba1c",
  "Diabetes", "DRP", "patient_diabetes_flag", "drp",
  "Diabetes", "DFS", "patient_diabetes_flag", "dfs",
  "Diabetes", "Renal monitoring", "patient_diabetes_flag", "renal",
  "Diabetes", "Influenza vaccine", "patient_diabetes_flag", "flu",
  "Diabetes", "Pneumococcal vaccine", "patient_diabetes_flag", "pneumococcal",
  "Hypertension", "BP assessment", "patient_hypertension_flag", "bp",
  "Hypertension", "Renal monitoring", "patient_hypertension_flag", "renal",
  "Lipid disorder", "Lipid monitoring", "patient_lipid_disorder_flag", "lipid",
  "Asthma", "Respiratory assessment", "patient_asthma_flag", "respi",
  "Asthma", "Influenza vaccine", "patient_asthma_flag", "flu",
  "Asthma", "Pneumococcal vaccine", "patient_asthma_flag", "pneumococcal",
  "Vaccine eligible", "Influenza vaccine", "vaccination_eligible_flag", "flu",
  "Vaccine eligible", "Pneumococcal vaccine", "vaccination_eligible_flag", "pneumococcal",
  "Vaccine eligible", "Vaccination", "vaccination_eligible_flag", "vaccination"
)

# Denominators are specific to the age, sex and disease criteria for each service.
coverage <- tibble()
for (i in seq_len(nrow(definitions))) {
  received <- pd[[definitions$event[i]]]
  recipients <- unique(pd$patient[which(received)])
  eligible <- p[[definitions$denominator[i]]]
  for (arm in c("HSG", "Non-HSG")) {
    selected <- eligible & p$comparison_group == arm
    den <- sum(selected, na.rm = TRUE)
    num <- sum(selected & p$patient %in% recipients, na.rm = TRUE)
    pct <- NA_real_
    if (den > 0) pct <- 100 * num / den
    coverage <- bind_rows(coverage, tibble(
      patient_group = definitions$patient_group[i], item = definitions$item[i],
      comparison_group = arm, denominator = den, numerator = num, percent = pct
    ))
  }
}

stopifnot(all(coverage$numerator <= coverage$denominator))
cv <- filter(coverage, item == "CVRF screening")
stopifnot(sum(cv$denominator) == sum(p$denom_cvrf))
extra <- filter(coverage, item %in% c("CVRF screening", "Vaccination"))
write_csv(extra, file.path(OUT_DIR, "screening_and_combined_vaccine_coverage.csv"))
coverage <- filter(coverage, !item %in% c("CVRF screening", "Vaccination"))
write_csv(coverage, file.path(OUT_DIR, "figure2D_patient_level_coverage.csv"))

coverage$label <- paste(coverage$patient_group, coverage$item, sep = " / ")
coverage$label <- factor(coverage$label, levels = rev(unique(coverage$label)))
pairs <- coverage %>% group_by(label) %>% filter(all(is.finite(percent))) %>% ungroup()
d_plot <- ggplot(coverage, aes(label, percent)) +
  geom_line(data = pairs, aes(group = label), colour = "grey60", na.rm = TRUE) +
  geom_point(aes(colour = comparison_group), na.rm = TRUE, size = 2.7) +
  scale_colour_manual(values = colours) +
  scale_y_continuous(limits = c(0, 100)) +
  coord_flip() +
  labs(y = "Eligible patients with service (%)", x = NULL, colour = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "top")
ggsave(file.path(OUT_DIR, "figure2D_raw_coverage.png"), d_plot, width = 9, height = 6, dpi = FIG_DPI)
