# Author: Sophia Yazzourh
# Data preparation informed by previous work by Dany El-Riachi and Janie Coulombe.

################################################################################
# 03_concatenation_and_missingness.R
#
# Purpose:
#   Combine extracted baseline and longitudinal SPRINT variables with cleaned
#   treatment classes, then perform multiple imputation using MICE.
#
# Output:
#   Files saved in outputs/01_data_preparation/03_concatenation_and_missingness:
#   - longitudinal_long_pre_mice.csv
#   - longitudinal_wide_pre_mice.csv
#   - longitudinal_missing_summary_pre_mice.csv
#   - longitudinal_stage_treatment_summary.csv
#   - longitudinal_long_mice_imp_1.csv
#   - longitudinal_long_mice_all_imputations.csv
#
# Notes:
#   Baseline and longitudinal covariates are extracted in 01_variables_extraction.R.
#   Treatment classes are constructed in 02_treatment_construction.R.
#   Treatment assignments are not imputed; only baseline and longitudinal
#   covariates are imputed.
################################################################################


# ==============================================================================
# 0. Packages and paths
# ==============================================================================

# Install missing packages if needed:
# install.packages(c("dplyr", "purrr", "readr", "stringr", "tidyr", "tibble", "mice"))

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(stringr)
  library(tidyr)
  library(tibble)
  library(mice)
})

# ---- User-defined paths -------------------------------------------------------
# Edit these paths before running the script.

extraction_dir <- "outputs/01_data_preparation/01_data_extraction"
treatment_dir  <- "outputs/01_data_preparation/02_treatment_construction"
save_dir       <- "outputs/01_data_preparation/03_concatenation_and_missingness"

if (!dir.exists(save_dir)) {
  dir.create(save_dir, recursive = TRUE)
}


# ==============================================================================
# 1. Helper functions
# ==============================================================================

clean_maskid <- function(x) {
  x |>
    as.character() |>
    str_remove("^b'") |>
    str_remove("'$")
}

read_required_csv <- function(path) {
  if (!file.exists(path)) {
    stop("File not found: ", path, call. = FALSE)
  }
  read_csv(path, na = c("", "NA", "NaN", "nan", "NAN", "<NA>"),
           show_col_types = FALSE)
}


# ==============================================================================
# 2. Read extracted covariates
# ==============================================================================

time_points <- c("0M", "1M", "2M", "3M", "6M", "9M", "12M")

baseline <- read_required_csv(
  file.path(extraction_dir, "baseline_fixed_extraction.csv")
) |>
  mutate(MASKID = clean_maskid(MASKID))

H <- map(
  time_points,
  function(t) {
    read_required_csv(file.path(extraction_dir, paste0("H_", t, "_extraction.csv"))) |>
      mutate(MASKID = clean_maskid(MASKID))
  }
)

names(H) <- time_points



# ==============================================================================
# 3. Read treatment file
# ==============================================================================

# This file is produced by 02_treatment_construction.R.
treatment <- read_required_csv(
  file.path(treatment_dir, "treatment_cleaned.csv")
) |>
  mutate(MASKID = clean_maskid(MASKID))

ACTION_COL <- "TREATMENT_CLASS_FINAL"
required_cols <- c("MASKID", "VISITORDER", "VISITCODE", "FORMDAYS", ACTION_COL)
missing_cols <- setdiff(required_cols, names(treatment))

if (length(missing_cols) > 0) {
  stop(
    "Missing columns in treatment_cleaned.csv: ",
    paste(missing_cols, collapse = ", "),
    call. = FALSE
  )
}

treatment <- treatment |>
  select(all_of(required_cols)) |>
  rename(TREATMENT = all_of(ACTION_COL)) |>
  mutate(
    VISITORDER = as.numeric(VISITORDER),
    FORMDAYS = as.numeric(FORMDAYS),
    VISITCODE = as.character(VISITCODE),
    TREATMENT = na_if(as.character(TREATMENT), "NaN"),
    TREATMENT = na_if(TREATMENT, "nan")
  ) |>
  filter(VISITORDER %in% c(2, 3, 4, 5, 6, 7, 8))

#message("Treatment rows kept: ", nrow(treatment))
#message("Unique treatment actions: ", n_distinct(treatment$TREATMENT, na.rm = TRUE))


# ==============================================================================
# 4. Merge treatment into visit-specific H_t tables
# ==============================================================================

# Baseline case: use the first treatment visit, VISITORDER = 2.
treat_h0 <- treatment |>
  filter(VISITORDER == 2) |>
  select(MASKID, VISITCODE, FORMDAYS, TREATMENT) |>
  distinct(MASKID, .keep_all = TRUE) |>
  rename(
    VISITCODE_TREAT = VISITCODE,
    FORMDAYS_TREAT = FORMDAYS
  )

H[["0M"]] <- H[["0M"]] |>
  select(-any_of(c("TREATMENT", "VISITCODE_TREAT", "FORMDAYS_TREAT"))) |>
  left_join(treat_h0, by = "MASKID") |>
  mutate(
    VISITCODE = if_else(
      !is.na(VISITCODE_TREAT),
      paste(as.character(VISITCODE), as.character(VISITCODE_TREAT), sep = ", "),
      as.character(VISITCODE)
    ),
    LONGITUDINAL_TIME = 0,
    FORMDAYS = as.numeric(FORMDAYS) + coalesce(as.numeric(FORMDAYS_TREAT), 0)
  ) |>
  select(-any_of(c("VISITCODE_TREAT", "FORMDAYS_TREAT")))

visit_map <- c(
  "1M" = 3,
  "2M" = 4,
  "3M" = 5,
  "6M" = 6,
  "9M" = 7,
  "12M" = 8
)

visit_order_map <- c(
  "1M" = 1,
  "2M" = 2,
  "3M" = 3,
  "6M" = 4,
  "9M" = 5,
  "12M" = 6
)

for (time_name in names(visit_map)) {
  visit_order <- unname(visit_map[[time_name]])
  
  treat_tmp <- treatment |>
    filter(VISITORDER == visit_order) |>
    select(MASKID, TREATMENT) |>
    distinct(MASKID, .keep_all = TRUE)
  
  H[[time_name]] <- H[[time_name]] |>
    select(-any_of("TREATMENT")) |>
    left_join(treat_tmp, by = "MASKID") |>
    mutate(LONGITUDINAL_TIME = unname(visit_order_map[[time_name]]))
}

first_cols <- c("MASKID", "FORMDAYS", "VISITCODE", "LONGITUDINAL_TIME")

H <- map(
  H,
  function(df) {
    other_cols <- setdiff(names(df), first_cols)
    df[, c(first_cols, other_cols)]
  }
)

# ==============================================================================
# 5. Build long table
# ==============================================================================

fixed_cols <- c(
  "RZ_AGE", "CVDHISTORY", "GENDER", "HDL", "RACE",
  "SMOKED100", "DIABETES", "ASPIRIN", "WEIGHT",
  "HEIGHT", "STATINE"
)

long_cols <- c(
  "MASKID", "FORMDAYS", "VISITCODE", "LONGITUDINAL_TIME",
  "SEATSYS", "SEATDIAST", "SEATHEART", "TREATMENT"
)

missing_fixed_cols <- setdiff(fixed_cols, names(baseline))
if (length(missing_fixed_cols) > 0) {
  stop("Missing baseline columns: ", paste(missing_fixed_cols, collapse = ", "), call. = FALSE)
}

fixed <- baseline |>
  select(MASKID, all_of(fixed_cols)) |>
  distinct(MASKID, .keep_all = TRUE) |>
  mutate(across(where(is.character), ~ {
    x <- trimws(.x)
    x[tolower(x) %in% c("", "na", "nan", "<na>")] <- NA_character_
    x
  }))

long_table <- map_dfr(
  time_points,
  function(t) {
    missing_long_cols <- setdiff(long_cols, names(H[[t]]))
    if (length(missing_long_cols) > 0) {
      stop("Missing columns in H_", t, ": ", paste(missing_long_cols, collapse = ", "), call. = FALSE)
    }
    
    H[[t]] |>
      select(all_of(long_cols)) |>
      left_join(fixed, by = "MASKID") |>
      select(
        MASKID, FORMDAYS, VISITCODE, LONGITUDINAL_TIME,
        all_of(fixed_cols),
        SEATSYS, SEATDIAST, SEATHEART, TREATMENT
      )
  }
) |>
  arrange(MASKID, LONGITUDINAL_TIME, FORMDAYS)

# Normalize missing values before assessing missingness or selecting patients.
normalize_missing <- function(df) {
  df |>
    mutate(across(where(is.character), ~ {
      x <- trimws(.x)
      x[tolower(x) %in% c("", "na", "nan", "<na>")] <- NA_character_
      x
    }))
}
fixed <- normalize_missing(fixed)
long_table <- normalize_missing(long_table) |>
  mutate(across(all_of(c("SEATSYS", "SEATDIAST", "SEATHEART")), as.numeric))

# ==============================================================================
# 6. Assess missingness in the full randomized cohort before selection
# ==============================================================================

# The baseline extraction must contain all randomized participants.
randomized_ids <- unique(fixed$MASKID)
stopifnot(length(randomized_ids) == 9361L, !anyNA(randomized_ids))
stopifnot(!anyNA(long_table$MASKID),
          all(long_table$MASKID %in% randomized_ids),
          !anyDuplicated(long_table[c("MASKID", "LONGITUDINAL_TIME")]))

full_grid <- expand_grid(MASKID = randomized_ids, LONGITUDINAL_TIME = 0:6) |>
  left_join(
    long_table |>
      select(-all_of(fixed_cols)) |>
      mutate(visit_observed = TRUE),
    by = c("MASKID", "LONGITUDINAL_TIME")
  ) |>
  left_join(fixed, by = "MASKID") |>
  mutate(visit_observed = coalesce(visit_observed, FALSE))

baseline_missing_summary <- fixed |>
  summarise(across(all_of(fixed_cols), ~ sum(is.na(.x)))) |>
  pivot_longer(everything(), names_to = "variable", values_to = "n_missing") |>
  mutate(n_expected = length(randomized_ids),
         pct_missing = 100 * n_missing / n_expected)

visit_missing_summary <- full_grid |>
  group_by(LONGITUDINAL_TIME) |>
  summarise(across(all_of(c("SEATSYS", "SEATDIAST", "SEATHEART", "TREATMENT")),
                   ~ sum(is.na(.x))),
            absent_visit = sum(!visit_observed), .groups = "drop") |>
  pivot_longer(-LONGITUDINAL_TIME, names_to = "variable", values_to = "n_missing") |>
  mutate(n_expected = length(randomized_ids),
         pct_missing = 100 * n_missing / n_expected)

stage_treatment_summary <- full_grid |>
  group_by(LONGITUDINAL_TIME) |>
  summarise(time = time_points[first(LONGITUDINAL_TIME) + 1L],
            n_rows = sum(visit_observed),
            n_patients = sum(visit_observed),
            n_treatment_actions = n_distinct(TREATMENT, na.rm = TRUE),
            n_missing_treatment = sum(is.na(TREATMENT)),
            pct_missing_treatment = 100 * mean(is.na(TREATMENT)),
            .groups = "drop") |>
  select(time, everything())

# ==============================================================================
# 7. Select the analytic cohort before imputation
# ==============================================================================

cohort_selection <- full_grid |>
  group_by(MASKID) |>
  summarise(
    has_all_visits = all(visit_observed),
    has_observed_treatments = all(!is.na(TREATMENT[LONGITUDINAL_TIME %in% 0:5])),
    no_joint_missingness = !any(is.na(TREATMENT) & is.na(SEATSYS)),
    .groups = "drop"
  ) |>
  mutate(included = has_all_visits & has_observed_treatments & no_joint_missingness)

complete_ids <- cohort_selection |> filter(included) |> pull(MASKID)
long_table <- long_table |> filter(MASKID %in% complete_ids)

n_cohort <- length(complete_ids)
stopifnot(n_cohort > 0L, nrow(long_table) == 7L * n_cohort,
          !anyNA(long_table$TREATMENT[long_table$LONGITUDINAL_TIME %in% 0:5]),
          !any(is.na(long_table$TREATMENT) & is.na(long_table$SEATSYS)))

message("Final analytic cohort: ", n_cohort, " participants (",
        nrow(long_table), " observations)")
if (n_cohort != 7704L) warning("Cohort size differs from manuscript (7704): ", n_cohort)

# ==============================================================================
# 8. Build wide table before imputation
# ==============================================================================

time_cols <- c("FORMDAYS", "VISITCODE", "LONGITUDINAL_TIME")
non_fixed_cols <- c("SEATSYS", "SEATDIAST", "SEATHEART", "TREATMENT")

wide_table <- fixed

for (t in time_points) {
  tmp <- long_table |>
    filter(LONGITUDINAL_TIME == match(t, time_points) - 1L) |>
    select(MASKID, all_of(time_cols), all_of(non_fixed_cols)) |>
    rename_with(
      ~ paste0(.x, "_", t),
      .cols = all_of(c(time_cols, non_fixed_cols))
    )
  
  wide_table <- wide_table |>
    left_join(tmp, by = "MASKID")
}

wide_table <- wide_table |>
  filter(MASKID %in% complete_ids)

#message("Wide table rows before imputation: ", nrow(wide_table))


# ==============================================================================
# 9. Missingness summaries before imputation
# ==============================================================================

missing_summary <- long_table |>
  summarise(across(everything(), ~ sum(is.na(.x)))) |>
  pivot_longer(
    cols = everything(),
    names_to = "variable",
    values_to = "n_missing"
  ) |>
  mutate(
    pct_missing = round(100 * n_missing / nrow(long_table), 2)
  ) |>
  arrange(desc(n_missing))


binary_summary <- long_table |>
  select(SMOKED100, DIABETES, ASPIRIN, STATINE) |>
  pivot_longer(everything(), names_to = "variable", values_to = "value") |>
  mutate(value = as.character(value)) |>
  count(variable, value, name = "n") |>
  group_by(variable) |>
  mutate(pct = 100 * n / sum(n)) |>
  ungroup() |>
  arrange(variable, value)

#print(binary_summary)


# ==============================================================================
# 10. Prepare data for MICE
# ==============================================================================

# Hard eligibility gate: no excluded participant can enter MICE.
stopifnot(setequal(unique(long_table$MASKID), complete_ids),
          !anyNA(long_table$TREATMENT[long_table$LONGITUDINAL_TIME %in% 0:5]),
          !any(is.na(long_table$TREATMENT) & is.na(long_table$SEATSYS)))
H_long <- long_table

H_long <- H_long |>
  mutate(
    MASKID = as.factor(MASKID),
    VISITCODE = as.factor(VISITCODE),
    LONGITUDINAL_TIME = as.numeric(LONGITUDINAL_TIME),
    GENDER = as.factor(GENDER),
    RACE = as.factor(RACE),
    CVDHISTORY = as.factor(CVDHISTORY),
    SMOKED100 = as.factor(SMOKED100),
    DIABETES = as.factor(DIABETES),
    ASPIRIN = as.factor(ASPIRIN),
    STATINE = as.factor(STATINE),
    TREATMENT = as.factor(TREATMENT),
    HEIGHT = as.numeric(HEIGHT),
    WEIGHT = as.numeric(WEIGHT),
    HDL = as.numeric(HDL),
    SEATSYS = as.numeric(SEATSYS),
    SEATDIAST = as.numeric(SEATDIAST),
    SEATHEART = as.numeric(SEATHEART),
    FORMDAYS = as.numeric(FORMDAYS)
  ) |>
  droplevels()


# ==============================================================================
# 11. Run MICE
# ==============================================================================

# Use an explicit missingness category solely in the MICE predictor data.
# The original treatment values are restored in every exported dataset.
original_treatment <- H_long$TREATMENT
missing_treatment <- is.na(original_treatment)
stopifnot(all(H_long$LONGITUDINAL_TIME[missing_treatment] == 6),
          !anyNA(H_long$SEATSYS[missing_treatment]))
if (any(missing_treatment)) {
  stopifnot(!"__MISSING_12M__" %in% levels(original_treatment))
  H_long$TREATMENT <- factor(if_else(missing_treatment, "__MISSING_12M__",
                                     as.character(original_treatment)))
}

start_time <- Sys.time()

ini <- mice(H_long, maxit = 0, printFlag = FALSE)

meth <- ini$method
pred <- ini$predictorMatrix

no_impute <- c("MASKID", "FORMDAYS", "VISITCODE", "LONGITUDINAL_TIME", "TREATMENT")
meth[no_impute] <- ""

meth[c("HEIGHT", "WEIGHT", "HDL", "SEATSYS", "SEATDIAST", "SEATHEART")] <- "pmm"
meth["RACE"] <- "polyreg"
meth[c("STATINE", "ASPIRIN", "DIABETES")] <- "logreg"
meth["SMOKED100"] <- "polyreg"

pred[, "MASKID"] <- 0
pred["MASKID", ] <- 0

pred[, "VISITCODE"] <- 0
pred["VISITCODE", ] <- 0

pred["FORMDAYS", ] <- 0
pred["LONGITUDINAL_TIME", ] <- 0
pred["TREATMENT", ] <- 0

imp_long <- mice(
  H_long,
  m = 5,
  maxit = 20,
  method = meth,
  predictorMatrix = pred,
  seed = 123,
  printFlag = FALSE
)

end_time <- Sys.time()
elapsed_time <- end_time - start_time

# Validate each completed dataset before exporting any imputed data.
required_complete <- setdiff(names(H_long), "TREATMENT")
restore_and_check <- function(d) {
  d$TREATMENT <- original_treatment
  stopifnot(!anyNA(d[required_complete]),
            identical(is.na(d$TREATMENT), missing_treatment),
            !anyNA(d$TREATMENT[d$LONGITUDINAL_TIME %in% 0:5]))
  d
}
completed <- lapply(seq_len(imp_long$m), function(i) {
  restore_and_check(complete(imp_long, i))
})
long_imp1 <- completed[[1]]
long_imp_all <- bind_rows(lapply(0:imp_long$m, function(i) {
  d <- if (i == 0L) H_long else completed[[i]]
  d$TREATMENT <- original_treatment
  d |> mutate(.imp = i, .id = as.character(seq_len(nrow(d))), .before = 1)
}))
# .id is the original row identifier in the long MICE output.
stopifnot(identical(as.character(long_imp_all$TREATMENT),
                    rep(as.character(original_treatment), imp_long$m + 1L)))

#print(summary(imp_long))


# ==============================================================================
# 12. Save output files
# ==============================================================================

write_csv(baseline_missing_summary, file.path(save_dir, "baseline_missing_summary_all_randomized.csv"))
write_csv(visit_missing_summary, file.path(save_dir, "visit_missing_summary_all_randomized.csv"))
write_csv(cohort_selection, file.path(save_dir, "longitudinal_cohort_selection.csv"))
write_csv(long_table, file.path(save_dir, "longitudinal_long_pre_mice.csv"))
write_csv(wide_table, file.path(save_dir, "longitudinal_wide_pre_mice.csv"))
write_csv(missing_summary, file.path(save_dir, "longitudinal_missing_summary_pre_mice.csv"))
write_csv(binary_summary, file.path(save_dir, "longitudinal_binary_summary_pre_mice.csv"))
write_csv(stage_treatment_summary, file.path(save_dir, "longitudinal_stage_treatment_summary.csv"))
write_csv(long_imp1, file.path(save_dir, "longitudinal_long_mice_imp_1.csv"))
write_csv(long_imp_all, file.path(save_dir, "longitudinal_long_mice_all_imputations.csv"))

cat("Done. Concatenation and missingness files saved in: ", save_dir, "\n", sep = "")