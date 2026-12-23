# Author: Sophia Yazzourh
# Data preparation informed by previous work by Dany El-Riachi and Janie Coulombe.

################################################################################
# 02_treatment_construction.R
#
# Purpose:
#   Clean SPRINT antihypertensive medication records and construct treatment
#   variables for downstream longitudinal analyses.
#
# Output:
#   Files saved in outputs/01_data_preparation/02_treatment_construction:
#   - treatment_cleaned.csv
#   - treatment_long.csv
#   - treatment_counts.csv
#   - treatment_class_counts.csv
#   - treatment_stage_distribution.csv
#   - treatment_class_stage_summary.csv
#
# Notes:
#   This script is self-contained. It reads the original SPRINT medication table,
#   cleans raw medication names, maps molecules to antihypertensive classes, and
#   constructs reduced treatment-class combinations.
################################################################################


# ==============================================================================
# 0. Packages and paths
# ==============================================================================

# Install missing packages if needed:
# install.packages(c("haven", "dplyr", "purrr", "readr", "stringr", "tidyr", "tibble"))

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
# Define `data_dir` before sourcing this script from the R Markdown file.
# Example:
#   data_dir <- "SPRINT_2025-12"
#   source("R/02_treatment_construction.R")

if (!exists("data_dir")) {
  stop("Please define 'data_dir' before sourcing this script.")
}

save_dir <- "outputs/01_data_preparation/02_treatment_construction"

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

decode_sas_string <- function(x) {
  x |>
    as.character() |>
    str_remove("^b'") |>
    str_remove("'$")
}

unique_nonmissing <- function(x) {
  x <- x[!is.na(x)]
  x <- x[x != ""]
  unique(x)
}


# ==============================================================================
# 2. Medication-name dictionaries
# ==============================================================================

# Forced mappings are applied before general cleaning.
FORCE_MAP <- c(
  "am pm alergy" = "NaN",
  "2t-1546100158" = "NaN",
  "1j-1554600647" = "NaN",
  "hydra-zide" = "hydrochlorothiazide",
  "am;odipine" = "amlodipine",
  "provan" = "propranolol",
  "provanol" = "propranolol"
)


# Canonical mapping from raw/cleaned medication names to standardized molecules.
CANONICAL_MAP <- c(
  "hctz" = "hydrochlorothiazide",
  "hct" = "hydrochlorothiazide",
  "htcz" = "hydrochlorothiazide",
  "hychorthaizide" = "hydrochlorothiazide",
  "hydrochlorothiazide" = "hydrochlorothiazide",
  "hydrochlorot" = "hydrochlorothiazide",
  "hydrodiuril" = "hydrochlorothiazide",
  "esidrix" = "hydrochlorothiazide",
  "thiazide" = "hydrochlorothiazide",
  "chlorthalidone" = "chlorthalidone",
  "chlorthali" = "chlorthalidone",
  "chlrothaldine" = "chlorthalidone",
  "chlorathilodone" = "chlorthalidone",
  "hygroton" = "chlorthalidone",
  "chlorothiazide" = "chlorothiazide",
  "diuril" = "chlorothiazide",
  "indapamide" = "indapamide",
  "lozol" = "indapamide",
  "metolazone" = "metolazone",
  "metalozone" = "metolazone",
  "furosemide" = "furosemide",
  "lasix" = "furosemide",
  "lsaix" = "furosemide",
  "furocot" = "furosemide",
  "torsemide" = "torsemide",
  "demadex" = "torsemide",
  "bumetanide" = "bumetanide",
  "bumetadine" = "bumetanide",
  "bumex" = "bumetanide",
  "ethacrynic acid" = "ethacrynic acid",
  "edecrin" = "ethacrynic acid",
  "amiloride" = "amiloride",
  "triamterene" = "triamterene",
  "triam" = "triamterene",
  "dyazide" = "triamterene + hydrochlorothiazide",
  "maxzide" = "triamterene + hydrochlorothiazide",
  "maxide" = "triamterene + hydrochlorothiazide",
  "dyrenium" = "triamterene",
  "spironolactone" = "spironolactone",
  "spirono" = "spironolactone",
  "aldactone" = "spironolactone",
  "aldactazide" = "spironolactone + hydrochlorothiazide",
  "eplerenone" = "eplerenone",
  "inspra" = "eplerenone",
  "lisinopril" = "lisinopril",
  "lisino" = "lisinopril",
  "lisniporil" = "lisinopril",
  "lisinop[ril" = "lisinopril",
  "lisinoprilhctz" = "lisinopril + hydrochlorothiazide",
  "zestril" = "lisinopril",
  "prinivil" = "lisinopril",
  "zestoretic" = "lisinopril + hydrochlorothiazide",
  "enalapril" = "enalapril",
  "vasotec" = "enalapril",
  "vaseretic" = "enalapril + hydrochlorothiazide",
  "benazepril" = "benazepril",
  "lotensin" = "benazepril",
  "quinapril" = "quinapril",
  "accupril" = "quinapril",
  "ramipril" = "ramipril",
  "altace" = "ramipril",
  "altase" = "ramipril",
  "captopril" = "captopril",
  "capoten" = "captopril",
  "fosinopril" = "fosinopril",
  "monopril" = "fosinopril",
  "moexipril" = "moexipril",
  "univasc" = "moexipril",
  "trandolapril" = "trandolapril",
  "mavik" = "trandolapril",
  "perindopril" = "perindopril",
  "aceon" = "perindopril",
  "losartan" = "losartan",
  "lorsartin" = "losartan",
  "cozaar" = "losartan",
  "coozar" = "losartan",
  "hyzaar" = "losartan + hydrochlorothiazide",
  "hizar" = "losartan + hydrochlorothiazide",
  "valsartan" = "valsartan",
  "valsar" = "valsartan",
  "diovan" = "valsartan",
  "doivan" = "valsartan",
  "diovan hct" = "valsartan + hydrochlorothiazide",
  "irbesartan" = "irbesartan",
  "avapro" = "irbesartan",
  "avalide" = "irbesartan + hydrochlorothiazide",
  "olmesartan" = "olmesartan",
  "medoxomil" = "olmesartan",
  "benicar" = "olmesartan",
  "benicar hct" = "olmesartan + hydrochlorothiazide",
  "candesartan" = "candesartan",
  "atacand" = "candesartan",
  "atacand hct" = "candesartan + hydrochlorothiazide",
  "telmisartan" = "telmisartan",
  "micardis" = "telmisartan",
  "azilsartan" = "azilsartan",
  "edarbi" = "azilsartan",
  "edarby" = "azilsartan",
  "edarbyclor" = "azilsartan + chlorthalidone",
  "edarbychlor" = "azilsartan + chlorthalidone",
  "amlodipine" = "amlodipine",
  "amlopidine" = "amlodipine",
  "amlopidine besylate" = "amlodipine",
  "amolidpine" = "amlodipine",
  "amlodi[pine" = "amlodipine",
  "amlong a" = "amlodipine",
  "amlodi" = "amlodipine",
  "amyloid pine" = "amlodipine",
  "norsac" = "amlodipine",
  "besylate" = "amlodipine",
  "norvasc" = "amlodipine",
  "felodipine" = "felodipine",
  "plendil" = "felodipine",
  "nifedipine" = "nifedipine",
  "nephedipine" = "nifedipine",
  "nefedical" = "nifedipine",
  "nefedepine" = "nifedipine",
  "nifridiprine" = "nifedipine",
  "nifedical xl" = "nifedipine",
  "nifediac cc" = "nifedipine",
  "nifediac cc er" = "nifedipine",
  "procardia" = "nifedipine",
  "adalat" = "nifedipine",
  "nisoldipine" = "nisoldipine",
  "sular" = "nisoldipine",
  "nicardipine" = "nicardipine",
  "isradipine" = "isradipine",
  "dynacirc" = "isradipine",
  "diltiazem" = "diltiazem",
  "diltia er" = "diltiazem",
  "taztia xt" = "diltiazem",
  "dilacor xr extended release" = "diltiazem",
  "cardizem" = "diltiazem",
  "cartia" = "diltiazem",
  "diazile" = "diltiazem",
  "verapamil" = "verapamil",
  "calan" = "verapamil",
  "covera" = "verapamil",
  "iseptin" = "verapamil",
  "atenolol" = "atenolol",
  "atensol" = "atenolol",
  "tenormin" = "atenolol",
  "metoprolol" = "metoprolol",
  "met0prolol" = "metoprolol",
  "troprel xl tb24" = "metoprolol",
  "toptol xl er" = "metoprolol",
  "toprik xr" = "metoprolol",
  "lutoprolol" = "metoprolol",
  "metapropolol" = "metoprolol",
  "lopressor" = "metoprolol",
  "toprol" = "metoprolol",
  "carvedilol" = "carvedilol",
  "corvelidol" = "carvedilol",
  "coerg" = "carvedilol",
  "coreg" = "carvedilol",
  "labetalol" = "labetalol",
  "bisoprolol" = "bisoprolol",
  "zebeta" = "bisoprolol",
  "ziac" = "bisoprolol + hydrochlorothiazide",
  "zyac" = "bisoprolol + hydrochlorothiazide",
  "nebivolol" = "nebivolol",
  "bystolic" = "nebivolol",
  "propranolol" = "propranolol",
  "propronalol" = "propranolol",
  "provan" = "propranolol",
  "provanol" = "propranolol",
  "inderal" = "propranolol",
  "nadolol" = "nadolol",
  "corgard" = "nadolol",
  "acebutolol" = "acebutolol",
  "pindolol" = "pindolol",
  "sotalol" = "sotalol",
  "betapace" = "sotalol",
  "betaxolol" = "betaxolol",
  "timolol" = "timolol",
  "timolol ophthalmic" = "timolol",
  "doxazosin" = "doxazosin",
  "doxasozin" = "doxazosin",
  "dozasozin" = "doxazosin",
  "doxadura" = "doxazosin",
  "doxasaysin" = "doxazosin",
  "cardura" = "doxazosin",
  "terazosin" = "terazosin",
  "hytrin" = "terazosin",
  "prazosin" = "prazosin",
  "clonidine" = "clonidine",
  "catapres" = "clonidine",
  "guanfacine" = "guanfacine",
  "tenex" = "guanfacine",
  "hydralazine" = "hydralazine",
  "hydrazaline" = "hydralazine",
  "hydrolizine" = "hydralazine",
  "hydralazl" = "hydralazine",
  "apresoline" = "hydralazine",
  "minoxidil" = "minoxidil",
  "methyldopa" = "methyldopa",
  "aldomet" = "methyldopa",
  "midodrine" = "midodrine",
  "reserpine" = "reserpine",
  "isosorbide" = "isosorbide",
  "imdur" = "isosorbide mononitrate",
  "ismo" = "isosorbide mononitrate",
  "ic-isosorb mono" = "isosorbide mononitrate",
  "isordil" = "isosorbide dinitrate",
  "bidil" = "isosorbide dinitrate + hydralazine",
  "nitroglycerin" = "nitroglycerin",
  "lotrel" = "amlodipine + benazepril",
  "amlobenz" = "amlodipine + benazepril",
  "exforge" = "amlodipine + valsartan",
  "azor" = "amlodipine + olmesartan",
  "tekamlo" = "aliskiren + amlodipine",
  "tribenzor" = "amlodipine + olmesartan + hydrochlorothiazide",
  "caduet" = "amlodipine + atorvastatin",
  "tenoretic" = "atenolol + chlorthalidone",
  "tarka" = "trandolapril + verapamil",
  "tektuna" = "aliskiren",
  "tekturna" = "aliskiren",
  "aliskiren" = "aliskiren",
  "valturna" = "aliskiren + valsartan",
  "potassium" = "potassium chloride",
  "kcl" = "potassium chloride",
  "k" = "potassium chloride",
  "k+" = "potassium chloride",
  "kc1" = "potassium chloride",
  "ktab" = "potassium chloride",
  "k chloride" = "potassium chloride",
  "klor" = "potassium chloride",
  "klor con" = "potassium chloride",
  "klor-con" = "potassium chloride",
  "kclor con" = "potassium chloride",
  "k dur" = "potassium chloride",
  "k-dur" = "potassium chloride",
  "k -lor" = "potassium chloride",
  "k -clor" = "potassium chloride",
  "k-chlor" = "potassium chloride",
  "k-phos" = "potassium phosphate",
  "amiodarone" = "amiodarone",
  "digoxin" = "digoxin",
  "flecainide" = "flecainide",
  "tambocor" = "flecainide",
  "propafenone" = "propafenone",
  "rythmol" = "propafenone",
  "tiksoyn" = "dofetilide",
  "xarelto" = "rivaroxaban",
  "warfarin" = "warfarin",
  "multaq" = "dronedarone",
  "dobutamine" = "dobutamine",
  "fludrocortisone" = "fludrocortisone",
  "sildenafil" = "sildenafil",
  "aspirin" = "aspirin",
  "asa" = "aspirin",
  "pravastatin" = "pravastatin",
  "lipitor" = "atorvastatin",
  "simvastatin" = "simvastatin",
  "zetia" = "ezetimibe",
  "vytorin" = "ezetimibe + simvastatin",
  "tamsulosin" = "tamsulosin",
  "flomax" = "tamsulosin",
  "alfuzosin" = "alfuzosin",
  "rapaflo" = "silodosin",
  "finasteride" = "finasteride",
  "metoclopramide" = "metoclopramide",
  "chlor phen" = "chlorpheniramine",
  "sodium bicarbonate" = "sodium bicarbonate",
  "magnesium" = "magnesium",
  "gabapentin" = "gabapentin",
  "lialda delayed release" = "mesalamine",
  "chlortetracycline" = "chlortetracycline",
  "doxepin" = "doxepin",
  "d- amphetamine salt combo" = "amphetamine/dextroamphetamine",
  "colchicine" = "colchicine",
  "diodoquin" = "diiodohydroxyquinoline",
  "nexium" = "esomeprazole",
  "omeprazole" = "omeprazole",
  "amlactin" = "ammonium lactate",
  "furacin topical" = "nitrofurazone",
  "hydroxyzine hydrochloride" = "hydroxyzine",
  "allopurinol" = "allopurinol",
  "l thyroxine" = "levothyroxine",
  "fluticasone propionate" = "fluticasone",
  "butamamide" = "bumetanide",
  "butamide" = "bumetanide",
  "lisdexamfetamine5" = "lisdexamfetamine",
  "lisdexamfetamine" = "lisdexamfetamine",
  "lisdexamphetamide" = "lisdexamfetamine",
  "melatonin" = "melatonin",
  "chantix" = "varenicline",
  "citalopram hydrobromide" = "citalopram",
  "cladribine" = "cladribine",
  "valacyclovir" = "valacyclovir",
  "1j-1554600647" = "NaN",
  "2t-1546100158" = "NaN",
  "am pm alergy" = "NaN",
  "chlor" = "NaN"
)


VOCAB <- sort(names(CANONICAL_MAP))


# Mapping from standardized molecules to medication classes.
CLASS_MAP <- c(
  "lisinopril" = "ACEi",
  "enalapril" = "ACEi",
  "benazepril" = "ACEi",
  "quinapril" = "ACEi",
  "ramipril" = "ACEi",
  "captopril" = "ACEi",
  "fosinopril" = "ACEi",
  "moexipril" = "ACEi",
  "trandolapril" = "ACEi",
  "perindopril" = "ACEi",
  "losartan" = "ARB",
  "valsartan" = "ARB",
  "irbesartan" = "ARB",
  "olmesartan" = "ARB",
  "candesartan" = "ARB",
  "telmisartan" = "ARB",
  "azilsartan" = "ARB",
  "amlodipine" = "CCB",
  "felodipine" = "CCB",
  "nifedipine" = "CCB",
  "nisoldipine" = "CCB",
  "nicardipine" = "CCB",
  "isradipine" = "CCB",
  "diltiazem" = "CCB",
  "verapamil" = "CCB",
  "atenolol" = "BetaBlocker",
  "metoprolol" = "BetaBlocker",
  "carvedilol" = "BetaBlocker",
  "labetalol" = "BetaBlocker",
  "bisoprolol" = "BetaBlocker",
  "nebivolol" = "BetaBlocker",
  "propranolol" = "BetaBlocker",
  "nadolol" = "BetaBlocker",
  "acebutolol" = "BetaBlocker",
  "pindolol" = "BetaBlocker",
  "sotalol" = "BetaBlocker",
  "betaxolol" = "BetaBlocker",
  "timolol" = "BetaBlocker",
  "hydrochlorothiazide" = "Thiazide",
  "chlorthalidone" = "Thiazide",
  "chlorothiazide" = "Thiazide",
  "indapamide" = "Thiazide",
  "metolazone" = "Thiazide",
  "furosemide" = "LoopDiuretic",
  "torsemide" = "LoopDiuretic",
  "bumetanide" = "LoopDiuretic",
  "ethacrynic acid" = "LoopDiuretic",
  "amiloride" = "PotassiumSparing",
  "triamterene" = "PotassiumSparing",
  "spironolactone" = "PotassiumSparing",
  "eplerenone" = "PotassiumSparing",
  "doxazosin" = "AlphaBlocker",
  "terazosin" = "AlphaBlocker",
  "prazosin" = "AlphaBlocker",
  "clonidine" = "CentralAgent",
  "guanfacine" = "CentralAgent",
  "methyldopa" = "CentralAgent",
  "hydralazine" = "Vasodilator",
  "minoxidil" = "Vasodilator",
  "aliskiren" = "DirectReninInhibitor"
)


# ==============================================================================
# 3. Medication-name cleaning functions
# ==============================================================================

basic_clean <- function(x) {
  if (is.na(x)) return(NA_character_)

  x <- decode_sas_string(x)
  x <- str_to_lower(str_trim(x))

  if (x %in% names(FORCE_MAP)) {
    return(FORCE_MAP[[x]])
  }

  x <- str_replace_all(x, "`", "")
  x <- str_replace_all(x, "\\\\", "")
  x <- str_replace_all(x, "_", " ")

  # Irregular separators.
  x <- str_replace_all(x, ";", " ")
  x <- str_replace_all(x, ":", " ")

  # Harmonize connectors.
  x <- str_replace_all(x, "\\band\\b", "/")
  x <- str_replace_all(x, "\\bw/\\b", "/")
  x <- str_replace_all(x, "\\bwith\\b", "/")
  x <- str_replace_all(x, "\\bplus\\b", "/")
  x <- str_replace_all(x, "[+/&-]", "/")

  # Parentheses.
  x <- str_replace_all(x, "[()]", " ")

  # Doses, frequencies, and common comments.
  x <- str_replace_all(
    x,
    "\\b\\d+(\\.\\d+)?\\s*(mg|mcg|meq|tab|tabs|tablet|tablets|cap|caps|ml)\\b",
    " "
  )

  x <- str_replace_all(
    x,
    "\\b(qd|bid|tid|qid|qod|qam|qpm|qhs|am|pm|hs|daily|weekly|morning|evening|bedtime|prn)\\b",
    " "
  )

  x <- str_replace_all(
    x,
    "\\b(mon|monday|tue|tues|tuesday|wed|wednesday|thu|thur|thurs|thursday|fri|friday|sat|saturday|sun|sunday|mwf)\\b",
    " "
  )

  x <- str_replace_all(
    x,
    "\\b(per|pcp|prescribed|study|meds|own|home|cardiologist|sprint|off|hold|started|stopped|dose|take|taking)\\b",
    " "
  )

  # Remove remaining isolated numbers.
  x <- str_replace_all(x, "\\b\\d+(\\.\\d+)?\\b", " ")

  # Spaces around separators.
  x <- str_replace_all(x, "\\s*/\\s*", "/")
  x <- str_squish(x)

  if (identical(x, "")) NA_character_ else x
}


fuzzy_match_token <- function(token, cutoff = 0.84) {
  if (is.na(token)) return(NA_character_)

  token <- str_to_lower(str_trim(as.character(token)))

  if (token %in% names(CANONICAL_MAP)) {
    return(CANONICAL_MAP[[token]])
  }

  distances <- utils::adist(token, VOCAB, ignore.case = TRUE)
  similarities <- 1 - as.numeric(distances) / pmax(nchar(token), nchar(VOCAB))
  best_index <- which.max(similarities)

  if (length(best_index) == 1 && similarities[best_index] >= cutoff) {
    return(CANONICAL_MAP[[VOCAB[best_index]]])
  }

  NA_character_
}


standardize_medname <- function(x) {
  if (is.na(x)) return(NA_character_)

  raw <- decode_sas_string(x)
  raw <- str_to_lower(str_trim(raw))

  # Important: forced mappings before basic cleaning.
  if (raw %in% names(FORCE_MAP)) {
    return(FORCE_MAP[[raw]])
  }

  x0 <- basic_clean(raw)

  if (is.na(x0)) return(NA_character_)

  if (x0 %in% names(CANONICAL_MAP)) {
    return(CANONICAL_MAP[[x0]])
  }

  parts <- unlist(str_split(x0, "/|,"))
  molecules <- character(0)

  for (p in parts) {
    p <- str_trim(p)
    if (p == "") next

    mapped <- fuzzy_match_token(p)
    if (!is.na(mapped)) {
      molecules <- c(molecules, str_trim(unlist(str_split(mapped, "\\+"))))
      next
    }

    found <- character(0)

    for (key in names(CANONICAL_MAP)) {
      pattern <- paste0("\\b", str_replace_all(key, "([\\\\.\\^\\$\\|\\(\\)\\[\\]\\{\\}\\*\\+\\?])", "\\\\\\1"), "\\b")
      if (str_detect(p, pattern)) {
        found <- c(found, str_trim(unlist(str_split(CANONICAL_MAP[[key]], "\\+"))))
      }
    }

    if (length(found) > 0) {
      molecules <- c(molecules, found)
      next
    }

    words <- unlist(str_extract_all(p, "[a-z]+"))

    for (w in words) {
      mapped_w <- fuzzy_match_token(w)
      if (!is.na(mapped_w)) {
        molecules <- c(molecules, str_trim(unlist(str_split(mapped_w, "\\+"))))
      }
    }
  }

  clean_molecules <- unique_nonmissing(str_trim(molecules))

  if (length(clean_molecules) == 0) {
    return("UNKNOWN")
  }

  paste(clean_molecules, collapse = " + ")
}


# ==============================================================================
# 4. Treatment construction functions
# ==============================================================================

build_treatment_column <- function(df) {
  med_cols_clean <- names(df)[str_ends(names(df), "_clean")]

  df |>
    rowwise() |>
    mutate(
      TREATMENT = {
        vals <- c_across(all_of(med_cols_clean))
        vals <- vals[!is.na(vals)]
        vals <- vals[!vals %in% c("UNKNOWN", "NaN")]

        molecules <- unlist(str_split(vals, "\\s*\\+\\s*"))
        molecules <- sort(unique_nonmissing(str_trim(molecules)))

        if (length(molecules) == 0) NA_character_ else paste(molecules, collapse = " + ")
      }
    ) |>
    ungroup()
}


treatment_to_classes <- function(treatment) {
  if (is.na(treatment) || treatment == "") {
    return(NA_character_)
  }

  molecules <- str_split(treatment, "\\s*\\+\\s*")[[1]]
  molecules <- str_trim(molecules)

  classes <- map_chr(
    molecules,
    function(m) {
      if (m %in% names(CLASS_MAP)) {
        CLASS_MAP[[m]]
      } else {
        NA_character_
      }
    }
  )

  classes <- classes[!is.na(classes)]
  classes <- sort(unique(classes))

  if (length(classes) == 0) {
    return(NA_character_)
  }

  paste(classes, collapse = " + ")
}


clean_medications <- function(bp_med, visit_orders_keep = c(2, 3, 4, 5, 6, 7, 8)) {
  bp_med_clean <- bp_med |>
    mutate(
      MASKID = clean_maskid(MASKID),
      VISITCODE = decode_sas_string(VISITCODE),
      VISITDESCRIPTION = if ("VISITDESCRIPTION" %in% names(bp_med)) decode_sas_string(VISITDESCRIPTION) else NA_character_,
      VISITORDER = as.numeric(VISITORDER)
    ) |>
    filter(VISITORDER %in% visit_orders_keep)

  med_cols <- names(bp_med_clean)[str_starts(names(bp_med_clean), "MEDNAME")]

  for (col in med_cols) {
    bp_med_clean[[paste0(col, "_clean")]] <- map_chr(bp_med_clean[[col]], standardize_medname)
  }

  bp_med_clean <- build_treatment_column(bp_med_clean)

  bp_med_clean <- bp_med_clean |>
    mutate(
      TREATMENT_CLASS = map_chr(TREATMENT, treatment_to_classes)
    )

  bp_med_clean
}


to_long_format <- function(bp_med_clean) {
  med_cols_clean <- names(bp_med_clean)[str_ends(names(bp_med_clean), "_clean")]
  id_cols <- intersect(c("MASKID", "VISITCODE"), names(bp_med_clean))

  bp_med_clean |>
    select(all_of(id_cols), all_of(med_cols_clean)) |>
    pivot_longer(
      cols = all_of(med_cols_clean),
      names_to = "MED_FIELD",
      values_to = "MED"
    ) |>
    filter(!is.na(MED), MED != "UNKNOWN", MED != "NaN") |>
    mutate(MOLECULE = str_split(MED, "\\s*\\+\\s*")) |>
    unnest(MOLECULE) |>
    mutate(MOLECULE = str_trim(MOLECULE)) |>
    distinct()
}


# ==============================================================================
# 5. Load SPRINT medication table
# ==============================================================================

bp_med_path <- file.path(data_dir, "bp_med_log_v2.sas7bdat")

if (!file.exists(bp_med_path)) {
  stop("Cannot find bp_med_log_v2.sas7bdat in data_dir: ", data_dir)
}

bp_med <- read_sas(bp_med_path)

bp_med_cols <- c(
  "MASKID",
  "VISITCODE",
  "VISITDESCRIPTION",
  "VISITORDER",
  "FORMDAYS",
  "DAYSLASTVISIT",
  "LASTMEDNBR",
  "THISMEDNBR",
  "PCTMEDS"
)

for (k in 1:10) {
  bp_med_cols <- c(
    bp_med_cols,
    paste0("MEDNAME", k),
    paste0("DOSE", k),
    paste0("UNITS", k),
    paste0("FREQ", k),
    paste0("DAYSSTART", k),
    paste0("CONT", k),
    paste0("DAYSSTOP", k),
    paste0("STOP", k)
  )
}

missing_cols <- setdiff(bp_med_cols, names(bp_med))

if (length(missing_cols) > 0) {
  stop("The following expected columns are missing from bp_med_log_v2: ",
       paste(missing_cols, collapse = ", "))
}

bp_med <- bp_med |>
  select(all_of(bp_med_cols))



# ==============================================================================
# 6. Clean medications and construct treatment variables
# ==============================================================================

bp_med_clean <- clean_medications(bp_med)
bp_med_long <- to_long_format(bp_med_clean)

freq <- bp_med_clean |>
  count(TREATMENT_CLASS, name = "n") |>
  filter(!is.na(TREATMENT_CLASS)) |>
  mutate(freq = n / sum(n))

keep_classes <- freq |>
  filter(freq >= 0.005) |>
  pull(TREATMENT_CLASS)

bp_med_clean <- bp_med_clean |>
  mutate(
    TREATMENT_CLASS_FINAL = if_else(
      !is.na(TREATMENT_CLASS) & TREATMENT_CLASS %in% keep_classes,
      TREATMENT_CLASS,
      "OTHER"
    )
  )



# ==============================================================================
# 7. Checks and summaries
# ==============================================================================

treatment_counts <- bp_med_clean |>
  filter(!is.na(TREATMENT)) |>
  count(TREATMENT, name = "count", sort = TRUE)

treatment_class_counts <- bp_med_clean |>
  filter(!is.na(TREATMENT_CLASS)) |>
  count(TREATMENT_CLASS, name = "count", sort = TRUE) |>
  mutate(percentage = 100 * count / sum(count))

treatment_class_stage_summary <- bp_med_clean |>
  group_by(VISITORDER) |>
  summarise(
    n_patients = n_distinct(MASKID),
    n_treatments = n_distinct(TREATMENT, na.rm = TRUE),
    n_treatment_classes = n_distinct(TREATMENT_CLASS, na.rm = TRUE),
    n_treatment_classes_final = n_distinct(TREATMENT_CLASS_FINAL, na.rm = TRUE),
    .groups = "drop"
  ) |>
  arrange(VISITORDER)

treatment_stage_distribution <- bp_med_clean |>
  filter(!is.na(TREATMENT_CLASS_FINAL)) |>
  count(VISITORDER, TREATMENT_CLASS_FINAL, name = "n") |>
  group_by(VISITORDER) |>
  mutate(pct = 100 * n / sum(n)) |>
  ungroup() |>
  arrange(VISITORDER, desc(pct))

other_treatment_class_counts <- bp_med_clean |>
  filter(TREATMENT_CLASS_FINAL == "OTHER", !is.na(TREATMENT_CLASS)) |>
  count(TREATMENT_CLASS, name = "count", sort = TRUE)



# ==============================================================================
# 8. Save output files
# ==============================================================================

# Force character columns before export.
med_cols <- names(bp_med_clean)[str_starts(names(bp_med_clean), "MEDNAME")]
dose_cols <- names(bp_med_clean)[str_starts(names(bp_med_clean), "DOSE")]
clean_cols <- names(bp_med_clean)[str_ends(names(bp_med_clean), "_clean")]

cols_to_chr <- intersect(
  c(
    med_cols,
    dose_cols,
    clean_cols,
    "TREATMENT",
    "TREATMENT_CLASS",
    "TREATMENT_CLASS_FINAL"
  ),
  names(bp_med_clean)
)

bp_med_clean <- bp_med_clean |>
  mutate(across(all_of(cols_to_chr), ~ str_trim(as.character(.x))))

write_csv(bp_med_clean, file.path(save_dir, "treatment_cleaned.csv"))
write_csv(bp_med_long, file.path(save_dir, "treatment_long.csv"))
write_csv(treatment_counts, file.path(save_dir, "treatment_counts.csv"))
write_csv(treatment_class_counts, file.path(save_dir, "treatment_class_counts.csv"))
write_csv(treatment_stage_distribution, file.path(save_dir, "treatment_stage_distribution.csv"))
write_csv(treatment_class_stage_summary, file.path(save_dir, "treatment_class_stage_summary.csv"))
write_csv(other_treatment_class_counts, file.path(save_dir, "other_treatment_class_counts.csv"))

cat("Done. Treatment files saved in: ", save_dir, "\n", sep = "")
