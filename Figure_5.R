# Figure 5. Weighted longitudinal changes in clinical markers
# Healthier SG, OneCare cohort reanalysis

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(lubridate)
library(tibble)
library(ggplot2)
library(geepack)

# Study settings ----
STUDY_START_DATE <- as.Date("2023-01-01")
HSG_START_DATE <- as.Date("2023-07-01")
STUDY_END_DATE <- as.Date("2025-12-31")
FIG_DPI <- 250
# Chronic CVD is defined by recorded IHD or stroke unless a composite indicator is specified.
CHRONIC_CVD_COLUMN <- NULL
PS_METHOD <- "glm"  # Logistic regression or bias reduction with "brglm2".

# HbA1c measurements without a unit are assumed to be percentages.
HBA1C_UNLABELLED_UNIT <- "percent"  # "percent", "mmol/mol" or "exclude"
HBA1C_UNIT_COLUMN <- NULL  # Optional unit field after name standardisation.

# Encounter data, with identifiers retained as text ----
csv_file <- if (interactive()) file.choose() else "all_encounters_long_merged.csv"
if (!file.exists(csv_file)) stop("Encounter file not found: ", csv_file)

OUT_DIR <- file.path(dirname(csv_file), "HSG_results",
                     paste0("Figure_5_", format(Sys.time(), "%Y%m%d_%H%M%S")))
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
              "gender", "clinic", "diabetes", "hypertension", "lipid_disorder", HBA1C_UNIT_COLUMN)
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

# Longitudinal changes from the first qualifying measurement ----
tables <- file.path(OUT_DIR, "tables")
plots <- file.path(OUT_DIR, "plots")
dir.create(tables, recursive = TRUE, showWarnings = FALSE)
dir.create(plots, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(plots, "main"))
dir.create(file.path(plots, "additional"))

# Figure 5 shows six markers in this order. Fit the same models for the
# remaining markers and save their plots separately.
main_markers <- c("hba1c", "ldl_c", "total_cholesterol", "systolic_bp", "e_gfr", "u_acr")
panels <- vector("list", length(main_markers))
colours <- c("HSG" = "#00549D", "Non-HSG" = "#AB95D6")
shapes <- c("HSG" = 16, "Non-HSG" = 15)

# Each marker has its own baseline eligibility criteria and plausible range.
specs <- tribble(
  ~marker_id, ~marker_label, ~unit, ~eligible, ~minimum, ~maximum,
  "hba1c", "HbA1c", "%", "diabetes", 3, 20,
  "fpg", "Fasting plasma glucose", "mmol/L", "glycaemic", 2, 40,
  "ogtt", "OGTT glucose", "mmol/L", "glycaemic", 2, 40,
  "ldl_c", "LDL-C", "mmol/L", "lipid", 0.1, 20,
  "hdl_c", "HDL-C", "mmol/L", "lipid", 0.1, 10,
  "triglycerides", "Triglycerides", "mmol/L", "lipid", 0.1, 100,
  "total_cholesterol", "Total cholesterol", "mmol/L", "lipid", 0.1, 30,
  "serum_creatinine", "Serum creatinine", "µmol/L", "kidney", 20, 2000,
  "e_gfr", "eGFR", "mL/min/1.73 m²", "kidney", 1, 200,
  "u_acr", "Urine ACR", "mg/mmol", "kidney", 0, 5000,
  "u_pcr", "Urine PCR", "mg/mmol", "kidney", 0, 5000,
  "serum_uric_acid", "Serum uric acid", "µmol/L", "urate", 50, 1500,
  "systolic_bp", "Systolic blood pressure", "mmHg", "hypertension", 70, 260
) %>%
  mutate(source_column = case_when(
    marker_id == "hba1c" ~ "clinical_indicators_hb_a1c",
    marker_id == "systolic_bp" ~ "visits_bmi_systolic_bp",
    TRUE ~ paste0("clinical_indicators_", marker_id)
  ), change_unit = if_else(marker_id == "hba1c", "percentage points", unit),
  panel = LETTERS[match(marker_id, main_markers)])
write_csv(specs, file.path(tables, "marker_definitions.csv"))

flags <- paste0("patient_", c("diabetes", "pre_diabetes", "hypertension", "lipid_disorder",
                            "ihd_any", "kidney_disease", "gout"), "_flag")
required <- c("patient", "observation_start_date", "observation_end_date",
              "hsg_exposed", "iptw_final", flags)
missing <- setdiff(required, names(weights))
if (length(missing)) stop("Missing fields for weighting: ", paste(missing, collapse = ", "))
if (!nrow(weights) || anyNA(weights[required]) || anyDuplicated(weights$patient) ||
    any(!is.finite(weights$iptw_final) | weights$iptw_final <= 0) ||
    any(!weights$hsg_exposed %in% 0:1) ||
    any(weights$observation_end_date < weights$observation_start_date)) {
  stop("Figure 5 requires one valid primary weight and observation window per patient.")
}

population <- weights %>%
  transmute(patient, observation_start_date, observation_end_date,
            hsg_exposed = as.integer(hsg_exposed), iptw_final,
            comparison_group = if_else(hsg_exposed == 1L, "HSG", "Non-HSG"),
            diabetes = patient_diabetes_flag,
            hypertension = patient_hypertension_flag,
            glycaemic = diabetes | patient_pre_diabetes_flag,
            lipid = patient_lipid_disorder_flag | diabetes | patient_ihd_any_flag,
            kidney = diabetes | hypertension | patient_ihd_any_flag | patient_kidney_disease_flag,
            urate = patient_gout_flag | patient_kidney_disease_flag | hypertension)

# Retain a status row even for markers that cannot be modelled.
status <- specs %>%
  transmute(marker_id, marker_label, unit = change_unit, status = "OK",
            n_eligible = NA_integer_, n_repeated = NA_integer_,
            n_hsg_model = NA_integer_, n_nonhsg_model = NA_integer_,
            n_measurements_model = NA_integer_, n_outlier_rows_excluded = NA_integer_,
            estimate = NA_real_, conf_low = NA_real_, conf_high = NA_real_, p_value = NA_real_,
            estimate_12 = NA_real_, low_12 = NA_real_, high_12 = NA_real_, p_12 = NA_real_,
            constant_model = NA_character_, time_model = NA_character_, internal_knots = NA_character_,
            upper_boundary_month = NA_real_, common_followup_months_plotted = NA_real_,
            exchangeable_correlation = NA_real_, baseline_calendar_adjusted = NA)
results <- vector("list", nrow(specs))

for (i in seq_len(nrow(specs))) {
  spec <- specs[i, ]
  if (!spec$source_column %in% names(d)) {
    status$status[i] <- "Source column absent"
    next
  }

  # Apply marker eligibility and each patient's observation dates.
  eligible <- population[population[[spec$eligible]], ]
  units <- rep(NA_character_, nrow(d))
  if (spec$marker_id == "hba1c" && !is.null(HBA1C_UNIT_COLUMN)) {
    if (!HBA1C_UNIT_COLUMN %in% names(d)) stop("HbA1c unit column is missing.")
    units <- as.character(d[[HBA1C_UNIT_COLUMN]])
  }
  visits <- d %>%
    transmute(patient, encounter_date, reading = .data[[spec$source_column]], units = .env$units) %>%
    inner_join(eligible, by = "patient") %>%
    filter(encounter_date >= observation_start_date, encounter_date <= observation_end_date)

  # Read a single numeric measurement and its optional suffix. An inequality
  # or a second measurement cannot be treated as an exact value.
  text <- trimws(as.character(visits$reading))
  number <- "^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?"
  raw <- as.numeric(stringr::str_extract(text, number))
  suffix <- gsub("[[:space:]()]", "", tolower(sub(number, "", text)))
  suffix[is.na(suffix)] <- ""
  value <- raw
  reason <- rep("native unit", length(raw))
  assumption <- rep(FALSE, length(raw))

  # Compare any inline HbA1c units with the laboratory unit field.
  if (spec$marker_id == "hba1c") {
    unlabelled <- HBA1C_UNLABELLED_UNIT
    if (length(unlabelled) != 1L || !unlabelled %in% c("percent", "mmol/mol", "exclude")) {
      stop("Invalid HBA1C_UNLABELLED_UNIT setting.")
    }
    field <- gsub("[[:space:]()]", "", tolower(visits$units))
    field[is.na(field)] <- ""
    parsed_units <- list(inline = suffix, field = field)
    for (key in names(parsed_units)) {
      label <- parsed_units[[key]]
      parsed_units[[key]] <- case_when(
        label == "" ~ "",
        label %in% c("%", "percent", "ngsp", "ngsp%", "%ngsp") ~ "percent",
        label %in% c("mmol/mol", "ifcc", "ifccmmol/mol", "mmol/molifcc") ~ "mmol/mol",
        TRUE ~ "unknown"
      )
    }
    field <- parsed_units$field
    inline <- parsed_units$inline
    conflict <- field != "" & inline != "" & field != inline
    unit <- ifelse(inline != "", inline, field)
    assumption <- unit == "" & is.finite(raw)
    unit[assumption] <- unlabelled
    is_ifcc <- unit == "mmol/mol"
    # Convert mmol/mol to percent. The intercept is in percentage points.
    value[is_ifcc] <- raw[is_ifcc] / 10.929 + 2.15
    reason <- case_when(
      conflict ~ "conflicting HbA1c units",
      unit == "unknown" ~ "unrecognised HbA1c unit",
      unit == "exclude" ~ "no HbA1c unit",
      is_ifcc & (raw < 20 | raw > 200) ~ "outside IFCC range",
      is_ifcc ~ "IFCC converted to NGSP",
      TRUE ~ "NGSP percent"
    )
    value[!reason %in% c("IFCC converted to NGSP", "NGSP percent")] <- NA_real_
  } else {
    expected <- gsub("[[:space:]()]", "", tolower(spec$unit))
    allowed <- c("", expected)
    if (expected == "µmol/l") allowed <- c(allowed, "umol/l", "μmol/l")
    if (spec$marker_id == "e_gfr") allowed <- c(allowed, "ml/min/1.73m2", "ml/min/1.73m^2")
    invalid <- !suffix %in% allowed
    value[invalid] <- NA_real_
    reason[invalid] <- "unrecognised unit or ambiguous result"
  }

  outside <- is.finite(value) & (value < spec$minimum | value > spec$maximum)
  reason[outside] <- "outside marker range"
  reason[!is.finite(raw)] <- "not an exact numeric result"
  reason[is.na(text) | text == ""] <- "missing"
  value[outside | !is.finite(value)] <- NA_real_
  clean <- tibble(value, reason, unit_requires_confirmation = assumption)
  results[[i]]$unit_qc <- clean %>%
    mutate(retained = is.finite(value)) %>%
    count(reason, unit_requires_confirmation, retained, name = "n_rows") %>%
    mutate(unlabelled_unit_setting = if (spec$marker_id == "hba1c") HBA1C_UNLABELLED_UNIT else NA_character_)

  # Average same-day replicates before identifying the baseline measurement.
  by_date <- visits %>%
    mutate(value = clean$value) %>%
    filter(is.finite(value)) %>%
    group_by(patient, encounter_date) %>%
    summarise(value = mean(value), .groups = "drop") %>%
    arrange(patient, encounter_date) %>%
    group_by(patient) %>%
    filter(n() >= 2L) %>%
    mutate(baseline = first(value), change = value - baseline,
           month = as.numeric(encounter_date - first(encounter_date)) / 30.4375,
           calendar = as.numeric(first(encounter_date) - HSG_START_DATE) / 30.4375) %>%
    ungroup()

  # Apply outlier limits to follow-up changes only. Retain the baseline
  # measurement and require at least one valid follow-up after exclusions.
  change <- by_date$change[by_date$month > 0]
  bounds <- tibble(n_changes = length(change), lower = -Inf, upper = Inf,
                           rule = "fewer than 50 changes")
  if (length(change) >= 50L) {
    q <- unname(quantile(change, c(0.01, 0.25, 0.75, 0.99), type = 8))
    iqr <- q[3] - q[2]
    lo <- max(q[1], q[2] - 3 * iqr)
    hi <- min(q[4], q[3] + 3 * iqr)
    if (lo < hi) {
      bounds <- mutate(bounds, lower = lo, upper = hi, rule = "quantiles and IQR")
    } else if (q[1] < q[4]) {
      bounds <- mutate(bounds, lower = q[1], upper = q[4], rule = "quantiles")
    } else {
      bounds$rule <- "no distinct quantile bounds"
    }
  }
  results[[i]]$outlier_bounds <- bounds
  drop <- by_date$month > 0 & (by_date$change < bounds$lower | by_date$change > bounds$upper)
  series <- by_date[!drop, ] %>%
    group_by(patient) %>%
    filter(n() >= 2L) %>%
    mutate(wave = row_number(), n_measurements = n()) %>%
    ungroup() %>%
    inner_join(select(eligible, patient, comparison_group, hsg_exposed, iptw_final), by = "patient") %>%
    arrange(patient, month)
  series$cluster <- match(series$patient, unique(series$patient))
  status$n_eligible[i] <- nrow(eligible)
  status$n_repeated[i] <- n_distinct(by_date$patient)
  status$n_hsg_model[i] <- sum(series$wave == 1 & series$hsg_exposed == 1)
  status$n_nonhsg_model[i] <- sum(series$wave == 1 & series$hsg_exposed == 0)
  status$n_measurements_model[i] <- nrow(series)
  status$n_outlier_rows_excluded[i] <- sum(drop)
  if (!nrow(eligible)) {
    status$status[i] <- "No eligible patients"
    next
  }
  if (!nrow(series)) {
    status$status[i] <- "No eligible repeated measurements"
    next
  }
  if (min(status$n_hsg_model[i], status$n_nonhsg_model[i]) < 10L || nrow(series) < 40L) {
    status$status[i] <- "Fewer than 10 patients per arm or 40 measurements overall"
    next
  }

  # Normalise once per patient in this marker cohort. Centre calendar time
  # at the weighted mean date of the first qualifying measurement.
  first_row <- series$wave == 1L
  series$weight <- series$iptw_final / mean(series$iptw_final[first_row])
  series$calendar <- series$calendar - weighted.mean(series$calendar[first_row], series$weight[first_row])
  results[[i]]$group_summaries <- series %>%
    filter(wave == 1L) %>% group_by(comparison_group) %>%
    summarise(patients = n(), weighted_patients = sum(weight), ess = sum(weight)^2 / sum(weight^2),
              median_measurements_per_patient = median(n_measurements),
              q1_measurements_per_patient = quantile(n_measurements, 0.25),
              q3_measurements_per_patient = quantile(n_measurements, 0.75),
              mean_baseline_unweighted = mean(baseline), mean_baseline_weighted = weighted.mean(baseline, weight),
              median_baseline = median(baseline), .groups = "drop")

  # Use the same basis for fitting and prediction. Use linear time for sparse
  # series without enough distinct follow-up times to place internal knots.
  positive <- series$month[series$month > 0]
  edge <- max(positive)
  knots <- numeric()
  if (n_distinct(positive) >= 3L) {
    knots <- unique(as.numeric(quantile(positive, c(1/3, 2/3), type = 8)))
    knots <- knots[knots > 0 & knots < edge]
  }
  if (length(knots)) {
    time_basis <- splines::ns(series$month, knots = knots, Boundary.knots = c(0, edge))
    times <- as.data.frame(time_basis)
    names(times) <- paste0("time", seq_len(ncol(times)))
  } else {
    times <- data.frame(time = series$month)
  }
  model_data <- cbind(as.data.frame(series), times)
  calendar_adjusted <- n_distinct(series$calendar) > 1L

  # Primary weighted GEE with exposure-by-time terms, then a sensitivity
  # model imposing a constant difference. Cluster measurements by patient.
  models <- list()
  for (model_type in c("primary", "constant")) {
    rhs <- c("hsg_exposed", names(times))
    if (model_type == "primary") rhs <- c(rhs, paste0("hsg_exposed:", names(times)))
    if (calendar_adjusted) rhs <- c(rhs, "calendar")
    formula <- reformulate(rhs, response = "change")
    fit_attempt <- tryCatch({
      x <- model.matrix(formula, model_data)
      if (qr(x)$rank < ncol(x)) stop("Rank-deficient GEE design")
      fit <- geepack::geeglm(formula, data = model_data, id = cluster, waves = wave,
                             weights = weight, family = gaussian(link = "identity"),
                             corstr = "exchangeable", std.err = "san.se")
      if (!isTRUE(fit$geese$error == 0)) stop("GEE did not converge")
      beta <- coef(fit)
      v <- fit$geese$vbeta
      if (!is.matrix(v) || nrow(v) != length(beta) ||
          any(!is.finite(beta)) || any(!is.finite(v))) stop("Invalid GEE coefficient or sandwich covariance")
      dimnames(v) <- list(names(beta), names(beta))
      v <- (v + t(v)) / 2
      if (min(eigen(v, symmetric = TRUE, only.values = TRUE)$values) < -1e-8 * max(abs(v))) {
        stop("GEE covariance is not positive semidefinite")
      }
      list(formula = formula, beta = beta, covariance = v, alpha = unname(fit$geese$alpha[1]))
    }, error = identity)
    if (inherits(fit_attempt, "error")) {
      if (model_type == "primary") {
        status$status[i] <- paste("GEE failed", conditionMessage(fit_attempt))
        break
      }
      status$constant_model[i] <- conditionMessage(fit_attempt)
    } else {
      models[[model_type]] <- fit_attempt
      if (model_type == "constant") status$constant_model[i] <- "OK"
    }
  }
  if (is.null(models$primary)) next
  model <- models$primary
  status$time_model[i] <- if (length(knots)) "natural spline" else "linear"
  status$internal_knots[i] <- paste(knots, collapse = ", ")
  status$upper_boundary_month[i] <- edge
  status$exchangeable_correlation[i] <- model$alpha
  status$baseline_calendar_adjusted[i] <- calendar_adjusted

  # Joint Wald tests of the full exposure effect and time interaction.
  tests <- list()
  for (interaction_only in c(FALSE, TRUE)) {
    term_names <- names(model$beta)
    keep <- grepl("^hsg_exposed($|:)", term_names)
    if (interaction_only) keep <- grepl("^hsg_exposed:", term_names)
    b <- model$beta[keep]
    covariance <- model$covariance[keep, keep, drop = FALSE]
    chisq <- tryCatch(as.numeric(crossprod(b, solve(covariance, b))), error = identity)
    if (inherits(chisq, "error") || !is.finite(chisq) || chisq < 0) chisq <- NA_real_
    tests[[length(tests) + 1L]] <- tibble(
      test_label = if (interaction_only) "HSG by time" else "HSG and HSG by time",
      chisq, df = length(b), p_value = pchisq(chisq, df, lower.tail = FALSE),
      status = if (is.na(chisq)) "Non-estimable" else "OK"
    )
  }
  results[[i]]$trajectory_wald_tests <- bind_rows(tests)

  # Show observed follow-up in either group through month 30. Stop both
  # fitted curves where the shorter group's observations end.
  display_end <- min(30, max(series$month))
  end <- min(display_end, max(series$month[series$hsg_exposed == 1]),
             max(series$month[series$hsg_exposed == 0]))
  status$common_followup_months_plotted[i] <- end

  # Count each patient once if they have a retained measurement on or after
  # month t. Separately count patients with a measurement within two months
  # of t. A landmark estimate requires at least eight nearby patients per arm.
  support_rows <- list()
  for (t in seq(0, 30, 3)) {
    support_rows[[length(support_rows) + 1L]] <- series %>%
      group_by(comparison_group) %>%
      summarise(risk_month = t,
                n_at_risk_patients = n_distinct(patient[month >= t]),
                n_measurement_window_patients = n_distinct(patient[abs(month - t) <= 2]),
                n_measurement_window_rows = sum(abs(month - t) <= 2), .groups = "drop")
  }
  support <- bind_rows(support_rows)
  landmarks <- support %>%
    filter(risk_month > 0, risk_month <= end) %>%
    group_by(risk_month) %>%
    summarise(supported = n() == 2L && all(n_measurement_window_patients >= 8L), .groups = "drop") %>%
    filter(supported) %>% pull(risk_month)
  results[[i]]$landmark_support <- support
  results[[i]]$risk_sets <- filter(support, risk_month %% 6 == 0, risk_month <= display_end)

  # Predict change at a common baseline calendar date for both groups.
  # Include the measured times as well as the quarter-month prediction grid.
  grid <- sort(unique(c(seq(0, end, 0.25), end)))
  observed <- series %>%
    filter(month > 0, month <= end) %>%
    group_by(patient) %>% mutate(patient_weight = weight / n()) %>% ungroup()
  prediction_months <- c(grid, observed$month)
  if (length(knots)) {
    predicted_times <- as.data.frame(predict(time_basis, newx = prediction_months))
    names(predicted_times) <- names(times)
  } else {
    predicted_times <- data.frame(time = prediction_months)
  }
  prediction_data <- data.frame(hsg_exposed = 1L, calendar = 0, predicted_times)
  terms_main <- delete.response(terms(model$formula))
  hsg <- model.matrix(terms_main, prediction_data)[, names(model$beta), drop = FALSE]
  prediction_data$hsg_exposed <- 0L
  other <- model.matrix(terms_main, prediction_data)[, names(model$beta), drop = FALSE]
  difference <- hsg - other
  rows <- seq_along(grid)
  designs <- list(
    coefficients = diag(length(model$beta)),
    hsg = hsg[rows, , drop = FALSE], nonhsg = other[rows, , drop = FALSE],
    difference = difference[rows, , drop = FALSE]
  )

  # Average the design contrasts before calculating standard errors. This
  # retains the covariance between estimates at different follow-up times.
  summaries <- list()
  for (h in seq(6, 30, 6)) {
    if (h > end) next
    for (start in c(0, 3)) {
      months <- seq(start, h, 0.25)
      selected <- difference[match(months, grid), , drop = FALSE]
      average <- colSums(selected * (1 / length(months)))
      label <- "Uniform time-averaged difference"
      if (start == 3) label <- "Post-baseline uniform time-averaged difference"
      key <- paste("average", start, h, sep = "_")
      designs[[key]] <- t(average)
      summaries[[key]] <- tibble(estimand_type = label, horizon_start_month = start,
                                 horizon_end_month = h, unit = spec$change_unit,
                                 n_averaging_rows = length(months))
      if (start == 0) {
        # Approximate the area under the difference curve using the same grid.
        area_key <- paste0("area_", h)
        designs[[area_key]] <- t(average * h)
        summaries[[area_key]] <- summaries[[key]] %>%
          mutate(estimand_type = "Area under HSG-minus-non-HSG difference curve",
                 unit = paste(unit, "× months"))
      }
    }
  }

  # Two additional summaries weight the actual follow-up times by visit
  # or divide each patient's weight equally across their visits.
  groups <- distinct(observed, patient, hsg_exposed)
  if (nrow(observed) >= 20L && sum(groups$hsg_exposed == 1) >= 10L &&
      sum(groups$hsg_exposed == 0) >= 10L) {
    observed_design <- difference[-rows, , drop = FALSE]
    for (key in c("weight", "patient_weight")) {
      w <- observed[[key]]
      designs[[key]] <- t(colSums(observed_design * (w / sum(w))))
      label <- "Observed-time weighted average difference"
      if (key == "patient_weight") label <- "Patient-balanced observed-time average difference"
      summaries[[key]] <- tibble(estimand_type = label, horizon_start_month = min(observed$month),
                                 horizon_end_month = max(observed$month), unit = spec$change_unit,
                                 n_averaging_rows = nrow(observed))
    }
  }
  if (!is.null(models$constant)) {
    designs$constant <- t(as.numeric(names(models$constant$beta) == "hsg_exposed"))
    summaries$constant <- tibble(estimand_type = "Constant-effect GEE sensitivity coefficient",
                                 horizon_start_month = 0, horizon_end_month = edge,
                                 unit = spec$change_unit, n_averaging_rows = nrow(series))
  }

  # Apply each contrast to the fitted coefficients. Use the robust patient
  # sandwich covariance for two-sided tests and 95% confidence intervals.
  estimates <- list()
  for (key in names(designs)) {
    L <- designs[[key]]
    model <- models$primary
    if (key == "constant") model <- models$constant
    estimate <- as.numeric(L %*% model$beta)
    variance <- rowSums((L %*% model$covariance) * L)
    se <- sqrt(pmax(variance, 0))
    # A zero or numerically degenerate SE does not justify a point-width CI.
    se[!is.finite(se) | se <= .Machine$double.eps * pmax(1, abs(estimate))] <- NA_real_
    estimates[[key]] <- tibble(estimate, std_error = se, conf_low = estimate - qnorm(.975) * se,
                               conf_high = estimate + qnorm(.975) * se,
                               p_value = 2 * pnorm(-abs(estimate / se)))
    if (key %in% names(summaries)) summaries[[key]] <- bind_cols(estimates[[key]], summaries[[key]])
  }
  results[[i]]$gee_coefficients <- mutate(estimates$coefficients, term = names(models$primary$beta))
  results[[i]]$summary_effects <- bind_rows(summaries)
  group <- bind_rows(mutate(estimates$hsg, comparison_group = "HSG", month = grid),
                     mutate(estimates$nonhsg, comparison_group = "Non-HSG", month = grid))
  diff <- mutate(estimates$difference, month = grid)
  results[[i]]$prediction_curves <- group
  results[[i]]$difference_curves <- diff
  results[[i]]$landmark_predictions <- group %>%
    filter(month %in% landmarks) %>% rename(landmark_month = month)
  results[[i]]$landmark_effect_sizes <- diff %>%
    filter(month %in% landmarks) %>% rename(landmark_month = month)

  # The average over months 3–12 and the point estimate at month 12
  # have different support requirements.
  if ("average_3_12" %in% names(summaries)) {
    cols <- c("estimate", "conf_low", "conf_high", "p_value")
    status[i, cols] <- summaries$average_3_12[cols]
  }
  point <- filter(results[[i]]$landmark_effect_sizes, landmark_month == 12)
  if (nrow(point) == 1L) {
    status$estimate_12[i] <- point$estimate
    status$low_12[i] <- point$conf_low
    status$high_12[i] <- point$conf_high
    status$p_12[i] <- point$p_value
  }

  # Plot the observed changes, the fitted group curves and their difference.
  # The risk table and both plots have the same time axis.
  points <- filter(series, month <= display_end)
  risk <- results[[i]]$risk_sets
  landmarks <- results[[i]]$landmark_predictions
  effects <- results[[i]]$landmark_effect_sizes
  ticks <- seq(0, display_end, by = 6)
  if (display_end < 6) ticks <- c(0, signif(display_end, 2))
  axis_time <- list(
    scale_x_continuous(breaks = ticks, expand = expansion(mult = 0.055)),
    coord_cartesian(xlim = c(0, display_end))
  )
  style <- list(
    axis_time,
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.35),
    theme_classic(base_size = 11),
    theme(legend.position = "none", plot.title = element_text(size = 12, face = "bold"),
          plot.title.position = "plot", plot.margin = margin(5, 10, 5, 8)),
    labs(x = "Months since index test")
  )

  # Mark only supported landmarks with a nominal two-sided p value below
  # 0.05 for the between-group difference. No multiplicity adjustment.
  significant <- filter(effects, p_value < 0.05)
  stars <- landmarks %>%
    filter(landmark_month %in% significant$landmark_month, is.finite(conf_high)) %>%
    arrange(desc(conf_high)) %>%
    distinct(landmark_month, .keep_all = TRUE) %>%
    transmute(landmark_month, y = conf_high + 0.08 * diff(range(points$change)))

  title <- paste(spec$marker_label, "change from baseline")
  if (spec$marker_id == "systolic_bp") title <- "Systolic BP change from baseline"
  if (!is.na(spec$panel)) title <- paste(spec$panel, "  ", title)
  curves <- ggplot() + style +
    geom_line(data = points, aes(month, change, group = cluster, colour = comparison_group),
              linewidth = 0.15, alpha = 0.12) +
    geom_point(data = points, aes(month, change, colour = comparison_group, shape = comparison_group),
               size = 0.5, alpha = 0.35) +
    geom_ribbon(data = group, aes(month, ymin = conf_low, ymax = conf_high, fill = comparison_group),
                alpha = 0.20, na.rm = TRUE) +
    geom_line(data = group, aes(month, estimate, colour = comparison_group), linewidth = 0.8) +
    geom_pointrange(data = landmarks,
                    aes(landmark_month, estimate, ymin = conf_low, ymax = conf_high,
                        colour = comparison_group, shape = comparison_group),
                    position = position_dodge(width = 0.5), linewidth = 0.45, na.rm = TRUE) +
    geom_text(data = stars, aes(landmark_month, y), label = "*", size = 5) +
    scale_colour_manual(values = colours) + scale_fill_manual(values = colours) +
    scale_shape_manual(values = shapes) +
    labs(title = title, y = paste0("Within-group change\n(", spec$change_unit, ")"))

  counts <- ggplot(risk, aes(risk_month, comparison_group)) + axis_time +
    geom_text(aes(label = n_at_risk_patients, colour = comparison_group), size = 3.2) +
    scale_colour_manual(values = colours) +
    scale_y_discrete(limits = c("Non-HSG", "HSG")) +
    labs(title = "Number at risk", x = NULL, y = NULL) +
    theme_void(base_size = 10) +
    theme(legend.position = "none", axis.text.y = element_text(hjust = 1),
          plot.title.position = "plot", plot.title = element_text(size = 10),
          plot.margin = margin(3, 10, 5, 8))

  contrasts <- ggplot(diff, aes(month, estimate)) + style +
    geom_ribbon(aes(ymin = conf_low, ymax = conf_high), fill = "grey70", alpha = 0.3, na.rm = TRUE) +
    geom_line(linewidth = 0.65) +
    labs(y = paste0("Difference in change\n(", spec$change_unit, ")"))

  # Align the vertical axes before stacking the two plots and the counts.
  file <- file.path(plots, "additional", paste0(spec$marker_id, ".png"))
  if (!is.na(spec$panel)) {
    file <- file.path(plots, "main", paste0(spec$panel, "_", spec$marker_id, ".png"))
  }
  png(file, width = 5.5, height = 7.9, units = "in", res = FIG_DPI)
  top <- ggplotGrob(curves)
  middle <- ggplotGrob(counts)
  bottom <- ggplotGrob(contrasts)
  widths <- grid::unit.pmax(top$widths, middle$widths, bottom$widths)
  top$widths <- middle$widths <- bottom$widths <- widths
  layout <- grid::grid.layout(3, 1, heights = grid::unit(c(44, 14, 42), "null"))
  panel <- grid::frameGrob(layout = layout)
  panel <- grid::placeGrob(panel, top, row = 1, col = 1)
  panel <- grid::placeGrob(panel, middle, row = 2, col = 1)
  panel <- grid::placeGrob(panel, bottom, row = 3, col = 1)
  if (!is.na(spec$panel)) panels[[match(spec$marker_id, main_markers)]] <- panel
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(y = 0.53, height = 0.94))
  grid::grid.draw(panel)
  grid::popViewport()
  note <- paste("Difference in change = HSG minus non-HSG. Bands show 95% CIs.",
                "Counts include patients with a measurement at or after the indicated month.",
                "* Nominal p < 0.05 at a supported landmark.", sep = "\n")
  grid::grid.text(note, y = 0.03, gp = grid::gpar(fontsize = 8))
  invisible(dev.off())
}

# Assemble the six main panels in two rows. Keep the designated position
# and show the reason if a marker could not be estimated.
page <- grid::frameGrob(layout = grid::grid.layout(2, 3))
for (j in seq_along(main_markers)) {
  panel <- panels[[j]]
  if (is.null(panel)) {
    k <- match(main_markers[j], status$marker_id)
    label <- paste(LETTERS[j], status$marker_label[k], "\n", status$status[k])
    panel <- grid::textGrob(paste(strwrap(label, width = 44), collapse = "\n"))
  }
  page <- grid::placeGrob(page, panel, row = 1 + (j - 1) %/% 3, col = 1 + (j - 1) %% 3)
}
png(file.path(plots, "Figure_5.png"), width = 16.5, height = 15.5, units = "in", res = FIG_DPI)
grid::grid.newpage()
grid::pushViewport(grid::viewport(y = 0.52, height = 0.96))
grid::grid.draw(page)
grid::popViewport()
note <- paste("Difference in change = HSG minus non-HSG. Bands show 95% CIs. Curves stop at the end of shared follow-up or at 30 months.",
              "Counts include patients with a retained measurement at or after the indicated month. * Nominal p < 0.05 at a supported landmark.", sep = "\n")
grid::grid.text(note, y = 0.02, gp = grid::gpar(fontsize = 10))
invisible(dev.off())

# Export the combined marker results ----
combined <- list()
for (i in seq_len(nrow(specs))) {
  for (key in names(results[[i]])) {
    part <- results[[i]][[key]]
    if (!ncol(part)) next
    part <- mutate(part, marker_id = specs$marker_id[i], marker_label = specs$marker_label[i], .before = 1)
    combined[[key]] <- bind_rows(combined[[key]], part)
  }
}
for (key in names(combined)) {
  write_csv(combined[[key]], file.path(tables, paste0("all_marker_", key, "_combined.csv")))
}

status <- status %>%
  mutate(
    average_3_12_status = case_when(
      status != "OK" ~ "No primary model",
      common_followup_months_plotted < 12 ~ "Insufficient common follow-up",
      !is.finite(conf_low) ~ "No valid confidence interval",
      TRUE ~ "OK"
    ),
    landmark_12_status = case_when(
      status != "OK" ~ "No primary model",
      common_followup_months_plotted < 12 ~ "Insufficient common follow-up",
      !is.finite(estimate_12) ~ "Fewer than eight patients in one arm within two months",
      !is.finite(low_12) ~ "No valid confidence interval",
      TRUE ~ "OK"
    )
  )
write_csv(status, file.path(tables, "batch_marker_analysis_status.csv"))
if (any(startsWith(status$status, "GEE failed"))) {
  warning("Failed marker models are listed in batch_marker_analysis_status.csv.")
}
if (all(status$status != "OK")) warning("No marker model could be estimated.")

# Compact results and a separate scale for each marker
report <- status %>%
  select(marker_id, marker_label, unit, status, n_hsg_model, n_nonhsg_model,
         average_3_12_status, estimate, conf_low, conf_high, p_value,
         landmark_12_status, estimate_12, low_12, high_12, p_12)
write_csv(report, file.path(tables, "figure5_marker_summary_raw.csv"))
fit <- report %>%
  filter(is.finite(estimate), is.finite(conf_low), is.finite(conf_high)) %>%
  mutate(panel = paste0(marker_label, " (", unit, ")"))
if (nrow(fit)) {
  # Each marker has its own units and horizontal scale.
  plot <- ggplot(fit, aes(estimate, 1)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey55") +
    geom_segment(aes(x = conf_low, xend = conf_high, yend = 1)) +
    geom_point(size = 2) +
    facet_wrap(~panel, scales = "free_x", ncol = min(2, nrow(fit))) +
    scale_y_continuous(breaks = NULL) +
    theme_bw(base_size = 12) +
    labs(x = "HSG minus non-HSG difference in change (95% CI)", y = NULL,
         title = "Mean difference over months 3–12")
  ggsave(file.path(plots, "average_months_3_to_12.png"), plot, width = 10,
         height = 1.5 + 1.5 * ceiling(nrow(fit) / 2), dpi = FIG_DPI)
}
