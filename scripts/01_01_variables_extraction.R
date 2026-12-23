# Author: Sophia Yazzourh
# Data preparation informed by previous work by Dany El-Riachi and Janie Coulombe.

################################################################################
# 01_variables_extraction.R
#
# Purpose:
#   Extract from the original SPRINT files the baseline and longitudinal variables
#   needed for downstream longitudinal analyses.
#
# Output:
#   Files saved in 01_data_extraction:
#   - baseline_fixed_extraction.csv
#   - H_0M_extraction.csv
#   - H_1M_extraction.csv
#   - H_2M_extraction.csv
#   - H_3M_extraction.csv
#   - H_6M_extraction.csv
#   - H_9M_extraction.csv
#   - H_12M_extraction.csv
#
# Notes:
#   This script only extracts and formats the variables of interest.
#   Treatment construction is handled in a separate script.
#   Missing data imputation is handled in a separate script.
################################################################################


# ==============================================================================
# 0. Packages and paths
# ==============================================================================

# Install missing packages if needed:
# install.packages(c("haven", "dplyr", "purrr", "readr", "stringr"))

suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(purrr)
  library(readr)
  library(stringr)
  library(tidyr)
  library(tibble)
})


# ---- User-defined paths -------------------------------------------------------
# Define data_dir before sourcing this script from RMarkdown.
# Set verbose <- TRUE before sourcing to print diagnostic summaries.
if (!exists("verbose")) {
  verbose <- FALSE
}

if (!exists("data_dir")) {
  stop("Please define 'data_dir' before sourcing this script.")
}


save_dir <- "outputs/01_data_preparation/01_data_extraction"

if (!dir.exists(save_dir)) {
  dir.create(save_dir, recursive = TRUE)
}

# ==============================================================================
# 1. Load selected SPRINT SAS tables
# ==============================================================================

sas_files <- list.files(
  path = data_dir,
  pattern = "\\.sas7bdat$",
  full.names = TRUE
)

if (verbose) {
  message("Initial number of SAS files: ", length(sas_files))
}

# Tables required for this first data extraction step.
keep_tables <- c(
  # Baseline / patient characteristics
  "keyvar",
  "bl_history",
  "incl_excl",
  "bl_meds_physexam",
  "bp_manage_base",

  # Longitudinal BP / management tables
  "bp_manage_co",
  "intbp_manage_1m",
  "intbp_manage_2m",
  "intbp_manage_6m",
  "stbp_manage_anfu",
  "stbp_manage_nanfu",

  # Medication records; used later in treatment scripts
  "bp_med_log_v2"
)

# Read only the selected tables.
tables <- sas_files |>
  set_names(tools::file_path_sans_ext(basename(sas_files)) |> tolower())

tables <- tables[names(tables) %in% keep_tables]

tables <- map(tables, read_sas)

if (verbose) {
  message("Number of selected tables: ", length(tables))
}

clean_maskid <- function(x) {
  x |>
    as.character() |>
    str_remove("^b'") |>
    str_remove("'$")
}


# ==============================================================================
# 2. Baseline covariates H_0: fixed patient characteristics
# ==============================================================================

# ------------------------------------------------------------------------------
# 2.1 Age and cardiovascular history
# ------------------------------------------------------------------------------

keyvar <- tables$keyvar |>
  mutate(MASKID = clean_maskid(MASKID)) |>
  select(MASKID, RZ_AGE, CVDHISTORY)


# ------------------------------------------------------------------------------
# 2.2 Sex, race, and HDL
# ------------------------------------------------------------------------------

incl_excl <- tables$incl_excl |>
  mutate(MASKID = clean_maskid(MASKID)) |>
  select(
    MASKID,
    GENDER,
    RACE_WHITE,
    RACE_BLACK,
    RACE_INDIAN,
    RACE_HAWAIIAN,
    RACE_ASIAN,
    RACE_OTHER,
    HDL
  ) |>
  mutate(
    GENDER = recode(
      as.numeric(GENDER),
      `1` = "M",
      `2` = "F",
      .default = NA_character_
    ),
    RACE = case_when(
      RACE_WHITE    == 1 ~ "WHITE",
      RACE_BLACK    == 1 ~ "BLACK",
      RACE_INDIAN   == 1 ~ "INDIAN",
      RACE_HAWAIIAN == 1 ~ "HAWAIIAN",
      RACE_ASIAN    == 1 ~ "ASIAN",
      RACE_OTHER    == 1 ~ "OTHER",
      TRUE ~ NA_character_
    ),
    HDL = as.numeric(as.character(HDL))
  ) |>
  select(-starts_with("RACE_"))


# ------------------------------------------------------------------------------
# 2.3 Smoking, diabetes, and aspirin use
# ------------------------------------------------------------------------------

bl_history <- tables$bl_history |>
  mutate(MASKID = clean_maskid(MASKID)) |>
  select(MASKID, SMOKED100, DIABETES, ASPIRIN)


# ------------------------------------------------------------------------------
# 2.4 Weight and height
# ------------------------------------------------------------------------------

bl_meds_physexam <- tables$bl_meds_physexam |>
  mutate(MASKID = clean_maskid(MASKID)) |>
  select(MASKID, WEIGHT, HEIGHT)



# ------------------------------------------------------------------------------
# 2.5 Baseline statin use
# ------------------------------------------------------------------------------

rx_cols <- paste0("RX", 1:20)

bl_meds_physexam_statin <- tables$bl_meds_physexam |>
  mutate(MASKID = clean_maskid(MASKID)) |>
  select(MASKID, all_of(rx_cols)) |>
  rowwise() |>
  mutate(
    STATINE = as.numeric(
      any(str_detect(
        str_to_lower(c_across(all_of(rx_cols)) |> as.character()),
        "statin"
      ), na.rm = TRUE)
    )
  ) |>
  ungroup() |>
  select(MASKID, STATINE)

# ------------------------------------------------------------------------------
# 2.6 Merge all baseline variables
# ------------------------------------------------------------------------------

baseline <- keyvar |>
  left_join(incl_excl, by = "MASKID") |>
  left_join(bl_history, by = "MASKID") |>
  left_join(bl_meds_physexam, by = "MASKID") |>
  left_join(bl_meds_physexam_statin, by = "MASKID")

if (verbose) {
  if (n_distinct(baseline$MASKID) == 9361) {
    message("OK: all 9361 patients are present in baseline.")
  } else {
    n_found <- n_distinct(baseline$MASKID)
    message("WARNING: ", 9361 - n_found, " patients missing from baseline.")
  }
}

baseline_missing_summary <- baseline |>
  summarise(across(everything(), ~ sum(is.na(.x)))) |>
  tidyr::pivot_longer(
    cols = everything(),
    names_to = "variable",
    values_to = "n_missing"
  ) |>
  mutate(pct_missing = 100 * n_missing / nrow(baseline)) |>
  arrange(desc(n_missing))

if (verbose) {
  print(baseline_missing_summary)
}


# ==============================================================================
# 3. Longitudinal covariates H_t
# ==============================================================================

# Variables extracted at each visit.
ht_cols <- c(
  "MASKID",
  "FORMDAYS",
  "VISITCODE",
  "VISITORDER",
  "SEATSYS",
  "SEATDIAST",
  "SEATHEART"
)

select_ht_variables <- function(df) {
  df |>
    select(all_of(ht_cols)) |>
    mutate(
      MASKID = clean_maskid(MASKID),
      VISITCODE = as.character(VISITCODE),
      VISITORDER = as.numeric(VISITORDER),
      FORMDAYS = as.numeric(FORMDAYS),
      SEATSYS = as.numeric(SEATSYS),
      SEATDIAST = as.numeric(SEATDIAST),
      SEATHEART = as.numeric(SEATHEART)
    )
}

bp_manage_base <- select_ht_variables(tables$bp_manage_base)
intbp_1m       <- select_ht_variables(tables$intbp_manage_1m)
intbp_2m       <- select_ht_variables(tables$intbp_manage_2m)
intbp_6m       <- select_ht_variables(tables$intbp_manage_6m)
stbp_anfu      <- select_ht_variables(tables$stbp_manage_anfu)
stbp_nanfu     <- select_ht_variables(tables$stbp_manage_nanfu)

ht_tables <- list(
  bp_manage_base = bp_manage_base,
  intbp_1m       = intbp_1m,
  intbp_2m       = intbp_2m,
  intbp_6m       = intbp_6m,
  stbp_anfu      = stbp_anfu,
  stbp_nanfu     = stbp_nanfu
)

# SPRINT visit orders used to reconstruct the first year of follow-up.
visitorders <- c(1, 3, 4, 5, 6, 7, 8)

visitorder_to_name <- c(
  `1` = "0M",
  `3` = "1M",
  `4` = "2M",
  `5` = "3M",
  `6` = "6M",
  `7` = "9M",
  `8` = "12M"
)

# For each target visit order:
#   1. collect rows from all relevant BP tables,
#   2. keep rows matching the visit order,
#   3. sort by patient and follow-up day,
#   4. keep one row per patient.
Ht <- map(
  visitorders,
  function(vo) {
    map(ht_tables, \(df) filter(df, VISITORDER == vo)) |>
      bind_rows() |>
      arrange(MASKID, FORMDAYS) |>
      distinct(MASKID, .keep_all = TRUE)
  }
)

names(Ht) <- as.character(visitorders)


# ==============================================================================
# 4. Basic checks
# ==============================================================================

missing_patients_summary <- imap_dfr(
  Ht,
  function(H, vo) {
    n_patients <- n_distinct(H$MASKID)

    tibble(
      visitorder = as.numeric(vo),
      time = visitorder_to_name[[vo]],
      n_patients = n_patients,
      n_missing_patients = 9361 - n_patients,
      pct_missing_patients = 100 * (9361 - n_patients) / 9361
    )
  }
)

if (verbose) {
  print(missing_patients_summary)
}

missing_data_summary <- imap_dfr(
  Ht,
  function(H, vo) {
    tibble(
      visitorder = as.numeric(vo),
      time = visitorder_to_name[[vo]],
      variable = names(H),
      n_missing = map_int(H, ~ sum(is.na(.x))),
      pct_missing = map_dbl(H, ~ mean(is.na(.x)) * 100)
    )
  }
)

if (verbose) {
  print(missing_data_summary)
}


# ==============================================================================
# 5. Save output files
# ==============================================================================

write_csv(
  baseline,
  file.path(save_dir, "baseline_fixed_extraction.csv")
)

iwalk(
  Ht,
  function(H, vo) {
    time_name <- visitorder_to_name[[vo]]
    write_csv(
      H,
      file.path(save_dir, paste0("H_", time_name, "_extraction.csv"))
    )
  }
)

cat("Done. Extraction files saved in: ", save_dir, "\n", sep = "")
