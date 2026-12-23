# Author: Sophia Yazzourh

# ================================================================
# CLEANING SCRIPT FOR CLINICAL TRIAL MEDICATION COLUMN
# ================================================================
#
# PURPOSE
# -------
# Clean and harmonize a highly heterogeneous medication column
# (MEDNAME_RAW) for statistical analysis.
#
# DESIGN PRINCIPLES
# -----------------
# 1. Never modify the original raw value.
# 2. Normalize obvious spelling/case/spacing variation.
# 3. Remove dosing/timing/instruction text for drug identification.
# 4. Map brand names and common misspellings to canonical generics.
# 5. Preserve clinically meaningful formulations where possible.
# 6. Preserve combination products as combinations.
# 7. Never silently discard an unmapped medication.
# 8. Produce an audit table: raw -> normalized -> canonical.
#
# EXPECTED INPUT
# --------------
# A data frame containing:
#
#     MEDNAME_RAW
#
# Example:
#
# df <- read.csv("clinical_trial.csv", stringsAsFactors = FALSE)
#
# OUTPUTS
# -------
# medication_clean:
#   Original data plus cleaned medication variables.
#
# medication_audit:
#   One row per unique raw medication value, showing how it was
#   classified.
#
# medication_qc:
#   Frequency summaries useful for manual quality control.
#
# ================================================================


# ----------------------------------------------------------------
# 0. PACKAGES
# ----------------------------------------------------------------

required_packages <- c(
  "dplyr",
  "stringr",
  "tidyr",
  "purrr",
  "tibble",
  "readr"
)

install_if_missing <- function(pkgs) {
  missing <- pkgs[!pkgs %in% rownames(installed.packages())]
  
  if (length(missing) > 0) {
    install.packages(missing, repos = "https://cloud.r-project.org")
  }
}

install_if_missing(required_packages)

library(dplyr)
library(stringr)
library(tidyr)
library(purrr)
library(tibble)
library(readr)


# ----------------------------------------------------------------
# 1. INPUT
# ----------------------------------------------------------------
#
# Replace this section with your actual data import.
#
# IMPORTANT:
# Keep MEDNAME_RAW exactly as supplied by the source dataset.
#
# Example:
#
# df <- read_csv("clinical_trial.csv", show_col_types = FALSE)
#
# If your data frame is already called `df`, this section can
# simply be skipped.


### ELEMENTS ADDED WITHOUT CHAT
df <- read_csv(
  "./outputs/02_llm_harmonization/medications_raw.csv",
  show_col_types = FALSE
)

### END OF ELEMENTS ADDED 



# ----------------------------------------------------------------
# 2. BASIC TEXT NORMALIZATION
# ----------------------------------------------------------------

normalize_text <- function(x) {
  
  x <- as.character(x)
  
  # Missing values
  x[is.na(x)] <- NA_character_
  
  # Unicode normalization
  x <- iconv(x, from = "", to = "ASCII//TRANSLIT")
  
  # Lowercase
  x <- str_to_lower(x)
  
  # Replace common separators with spaces
  x <- str_replace_all(x, "[`'\"“”‘’]", "")
  x <- str_replace_all(x, "[/\\\\|]", " ")
  x <- str_replace_all(x, "[-_]", " ")
  
  # Normalize ampersands
  x <- str_replace_all(x, "&", " and ")
  
  # Remove excessive punctuation
  x <- str_replace_all(x, "[^a-z0-9.%+ ]", " ")
  
  # Normalize common units / dose notation
  x <- str_replace_all(x, "\\bmg\\.?\\b", " mg ")
  x <- str_replace_all(x, "\\bmcg\\.?\\b", " mcg ")
  x <- str_replace_all(x, "\\bmeq\\.?\\b", " meq ")
  
  # Collapse whitespace
  x <- str_squish(x)
  
  x
}


# ----------------------------------------------------------------
# 3. EXTRACT / REMOVE INSTRUCTIONAL INFORMATION
# ----------------------------------------------------------------
#
# This is NOT intended to recover an exact dose.
#
# The purpose is to make drug-name classification easier.
#
# The original value remains untouched.
# ----------------------------------------------------------------

remove_directions <- function(x) {
  
  x <- normalize_text(x)
  
  # Parenthetical content often contains dose, timing, or
  # prescribing information. Remove it for drug classification.
  x <- str_remove_all(x, "\\([^)]*\\)")
  
  # Common dosing expressions
  x <- str_remove_all(
    x,
    "\\b[0-9]+(?:\\.[0-9]+)?\\s*(mg|mcg|meq|g)\\b"
  )
  
  # Fractions such as 1/2, 1/4, etc.
  x <- str_remove_all(x, "\\b[0-9]+\\s*/\\s*[0-9]+\\b")
  
  # Tablet/capsule instructions
  x <- str_remove_all(
    x,
    "\\b(1|2|3|4|5|one|two|three|four|half|quarter)\\s*"
    |> paste0("(tab|tabs|tablet|tablets|cap|caps|capsule|capsules)\\b")
  )
  
  # Frequency
  x <- str_remove_all(
    x,
    "\\b(qd|qam|qpm|qhs|hs|bid|tid|qid|qod|prn|er|xr|sr|cd|sa|xl)\\b"
  )
  
  # Common timing terms
  x <- str_remove_all(
    x,
    "\\b(am|pm|morning|evening|night|bedtime|breakfast|dinner|supper|"
    |> paste0("lunch|daily|every other day|once a day|twice a day|"
              |> paste0("three times a week|weekly|daily|per day)\\b")
    )
    
    # Days of week
    x <- str_remove_all(
      x,
      "\\b(mon(day)?|tue(sday)?|wed(nesday)?|thu(rsday)?|fri(day)?|"
      |> paste0("sat(urday)?|sun(day)?)\\b")
    )
    
    # Common administrative phrases
    x <- str_remove_all(
      x,
      "\\b(per pcp|pcp prescribed|pcp prescribed|prescribed by pcp|"
      |> paste0("per cardiologist|cardiologist|study meds|off study|"
                |> paste0("own home md|takes own|va provided|non sprint|"
                          |> paste0("as per pcp request|intensification|restarted|"
                                    |> paste0("patient started on|pt taking|pt took|pending ent)\\b")
                          )
                          
                          # Common instruction fragments
                          x <- str_remove_all(
                            x,
                            "\\b(hold for sbp.*|hold with complaints.*|"
                            |> paste0("start once elevated bp.*|then stop.*|"
                                      |> paste0("increase to.*|decrease.*|dc for.*|"
                                                |> paste0("may take additional dose.*|if needed.*)\\b")
                                      )
                                      
                                      # Remove residual numbers
                                      x <- str_remove_all(x, "\\b[0-9]+(?:\\.[0-9]+)?\\b")
                                      
                                      # Clean up
                                      x <- str_squish(x)
                                      
                                      x
}


# ----------------------------------------------------------------
# 4. MANUAL CORRECTION DICTIONARY
# ----------------------------------------------------------------
#
# These are deliberately conservative corrections for obvious
# spelling errors occurring in the supplied data.
#
# The dictionary is applied BEFORE medication classification.
# ----------------------------------------------------------------

correction_dictionary <- c(
  
  # Amlodipine
  "amlodipne" = "amlodipine",
  "amlodopine" = "amlodipine",
  "amlodpine" = "amlodipine",
  "amloipine" = "amlodipine",
  "amlopdine" = "amlodipine",
  "amlopdipine" = "amlodipine",
  "amlopidine" = "amlodipine",
  "amldoipine" = "amlodipine",
  "amldipine" = "amlodipine",
  "amlodi" = "amlodipine",
  "amlodiine" = "amlodipine",
  "amlodiipine" = "amlodipine",
  "amlodioine" = "amlodipine",
  "amlodiopine" = "amlodipine",
  "amlodipi" = "amlodipine",
  "amlodipin" = "amlodipine",
  "amolodipine" = "amlodipine",
  "amolidpine" = "amlodipine",
  "amodipine" = "amlodipine",
  "amplodipine" = "amlodipine",
  "amloidipine" = "amlodipine",
  "amoldipine" = "amlodipine",
  "amlo d ipine" = "amlodipine",
  "am;odipine" = "amlodipine",
  
  # Atenolol
  "atenelol" = "atenolol",
  "atenlol" = "atenolol",
  "atenolo" = "atenolol",
  "atenol" = "atenolol",
  "atenelol" = "atenolol",
  "atenelol" = "atenolol",
  "atenelol" = "atenolol",
  "altenolol" = "atenolol",
  "al enolol" = "atenolol",
  "atensol" = "atenolol",
  "atenool" = "atenolol",
  "aterolol" = "atenolol",
  "stenolol" = "atenolol",
  "a t e n o l o l" = "atenolol",
  
  # Benazepril
  "benazapril" = "benazepril",
  "benazipril" = "benazepril",
  "benzapril" = "benazepril",
  "benzazpril" = "benazepril",
  "benepril" = "benazepril",
  "benazaprill" = "benazepril",
  "benazeopril" = "benazepril",
  "benazepri" = "benazepril",
  "benciar" = "benicar",
  "benecar" = "benicar",
  "benecor" = "benicar",
  "benecar hct" = "benicar hct",
  
  # Bisoprolol
  "biosoprolol" = "bisoprolol",
  "bisoprol fumarate" = "bisoprolol",
  "bisoprol" = "bisoprolol",
  
  # Bumetanide
  "bumetadine" = "bumetanide",
  "bumex" = "bumetanide",
  "butamamide" = "bumetanide",
  "butamide" = "bumetanide",
  
  # Carvedilol
  "carvediol" = "carvedilol",
  "carvidiol" = "carvedilol",
  "carvedil" = "carvedilol",
  "cavedilol" = "carvedilol",
  "caevedilol" = "carvedilol",
  "carredilol" = "carvedilol",
  "carvedio lol" = "carvedilol",
  "carvediol" = "carvedilol",
  "carvedilol" = "carvedilol",
  
  # Chlorthalidone
  "chlorathalidone" = "chlorthalidone",
  "chlorathilodone" = "chlorthalidone",
  "chloratlidone" = "chlorthalidone",
  "chlorhalidone" = "chlorthalidone",
  "chlorithalidone" = "chlorthalidone",
  "chlorothaladone" = "chlorthalidone",
  "chlorothalindone" = "chlorthalidone",
  "chlorothalodone" = "chlorthalidone",
  "chlorothalidone" = "chlorthalidone",
  "chlortahlidone" = "chlorthalidone",
  "chlorthaidone" = "chlorthalidone",
  "chlortalidone" = "chlorthalidone",
  "chlorthadlidone" = "chlorthalidone",
  "chlorthadone" = "chlorthalidone",
  "chlorthaladone" = "chlorthalidone",
  "chlorthaldione" = "chlorthalidone",
  "chlorthalidine" = "chlorthalidone",
  "chlorthalidione" = "chlorthalidone",
  "chlorthalidon" = "chlorthalidone",
  "chlorthalidoone" = "chlorthalidone",
  "chlorthalindone" = "chlorthalidone",
  "chlorthaline" = "chlorthalidone",
  "chlorthaliodone" = "chlorthalidone",
  "chlorthaliolone" = "chlorthalidone",
  "chlorthalodone" = "chlorthalidone",
  "chlorthanlidone" = "chlorthalidone",
  "chlorthiadone" = "chlorthalidone",
  "chlorthidone" = "chlorthalidone",
  "chlorthlaidone" = "chlorthalidone",
  "chlortialidone" = "chlorthalidone",
  "chlortrhalidone" = "chlorthalidone",
  "chlothalidone" = "chlorthalidone",
  "chlotrhalidone" = "chlorthalidone",
  "chrolthalidone" = "chlorthalidone",
  "cjlorothalidone" = "chlorthalidone",
  "cjlorthalidone" = "chlorthalidone",
  "cnlorthalidone" = "chlorthalidone",
  "cjlorothalidone" = "chlorthalidone",
  "chorthalidone" = "chlorthalidone",
  "chothalidone" = "chlorthalidone",
  "chorothalidone" = "chlorthalidone",
  "cholothalidone" = "chlorthalidone",
  "cholrthalidone" = "chlorthalidone",
  "chlrothalidone" = "chlorthalidone",
  "chlrothaldine" = "chlorthalidone",
  "clorthalidone" = "chlorthalidone",
  "chkirthalidone" = "chlorthalidone",
  "cHLORTHALICONE" = "chlorthalidone",
  "cHLORTHALIDONE" = "chlorthalidone",
  "c hlorthalidone" = "chlorthalidone",
  
  # Clonidine
  "clonadine" = "clonidine",
  "clonininde" = "clonidine",
  "clonodine" = "clonidine",
  "cloniidine" = "clonidine",
  "chlonidine" = "clonidine",
  "cloindine" = "clonidine",
  
  # Diltiazem
  "cardiazem" = "diltiazem",
  "cardizem" = "diltiazem",
  "diliazem" = "diltiazem",
  "dilitiazem" = "diltiazem",
  "dilltiazem" = "diltiazem",
  "diltaizem" = "diltiazem",
  "diltiazam" = "diltiazem",
  "diltiaze" = "diltiazem",
  "diltizem" = "diltiazem",
  "ditiazem" = "diltiazem",
  "dlitiazem" = "diltiazem",
  "dilitazem" = "diltiazem",
  "dilatiazem" = "diltiazem",
  "diltazem" = "diltiazem",
  "dilteazem" = "diltiazem",
  "dietiazem" = "diltiazem",
  "diltia er" = "diltiazem",
  "diltiazem hci" = "diltiazem",
  
  # Doxazosin
  "doxazocin" = "doxazosin",
  "doxazocin" = "doxazosin",
  "doxazoin" = "doxazosin",
  "doxasozin" = "doxazosin",
  "doxasaysin" = "doxazosin",
  "doxasazin" = "doxazosin",
  "doxasin" = "doxazosin",
  "doxazasin" = "doxazosin",
  "doxazin" = "doxazosin",
  "doxazisin" = "doxazosin",
  "doxazosi mesylate" = "doxazosin",
  "dozazosin" = "doxazosin",
  "dozasozin" = "doxazosin",
  "doxyzosin" = "doxazosin",
  "doxadura" = "doxazosin",
  "daxazosin" = "doxazosin",
  
  # Furosemide
  "ferosemide" = "furosemide",
  "flurosemide" = "furosemide",
  "fureosemide" = "furosemide",
  "furosimide" = "furosemide",
  "fursemide" = "furosemide",
  "fursosemide" = "furosemide",
  "fusosemide" = "furosemide",
  "fureosemide" = "furosemide",
  "furocot" = "furosemide",
  "demedex" = "torsemide",
  "demadex" = "torsemide",
  
  # Hydralazine
  "gydralazine" = "hydralazine",
  "hidralazine" = "hydralazine",
  "hydralazone" = "hydralazine",
  "hydralzaine" = "hydralazine",
  "hydrazaline" = "hydralazine",
  "hydralazl" = "hydralazine",
  "hydralazlne" = "hydralazine",
  "hydralizine" = "hydralazine",
  "hydralzine" = "hydralazine",
  "hydrarlazine" = "hydralazine",
  "hyralazine" = "hydralazine",
  "hyrdralazine" = "hydralazine",
  "hydrolazine" = "hydralazine",
  "hydrolizine" = "hydralazine",
  "jydralazine" = "hydralazine",
  "hydalazine" = "hydralazine",
  "hyralazine" = "hydralazine",
  
  # Hydrochlorothiazide
  "hydrachlorothiazide" = "hydrochlorothiazide",
  "hydrochlorithiazide" = "hydrochlorothiazide",
  "hydrochloritiaziade" = "hydrochlorothiazide",
  "hydrochlorothaiazide" = "hydrochlorothiazide",
  "hydrochlorothiade" = "hydrochlorothiazide",
  "hydrochlorotiazide" = "hydrochlorothiazide",
  "hydrochlorthiazide" = "hydrochlorothiazide",
  "hydrochlrothiazide" = "hydrochlorothiazide",
  "hydroclorathiazide" = "hydrochlorothiazide",
  "hydroclorothiazide" = "hydrochlorothiazide",
  "hyidrochlorothiazide" = "hydrochlorothiazide",
  "hyrdrochlorothiazide" = "hydrochlorothiazide",
  "hyrdrochlorathiazide" = "hydrochlorothiazide",
  "hydrochlorathiazide" = "hydrochlorothiazide",
  "hydrochlorathiazzide" = "hydrochlorothiazide",
  "hydrocholorothiazide" = "hydrochlorothiazide",
  "hydrochorothiazide" = "hydrochlorothiazide",
  "hydroclorithiazide" = "hydrochlorothiazide",
  "hudrochlorot" = "hydrochlorothiazide",
  "hychorthaizide" = "hydrochlorothiazide",
  "hydroclorothiazide" = "hydrochlorothiazide",
  "hydrochlorothiaz" = "hydrochlorothiazide",
  "hydrochlorot" = "hydrochlorothiazide",
  "hydrolazine hydrochlorothiazide" =
    "hydralazine hydrochlorothiazide",
  
  # Labetalol
  "labetolol" = "labetalol",
  "labetolol" = "labetalol",
  "labetalol hcl" = "labetalol",
  
  # Lisinopril
  "isinopril" = "lisinopril",
  "is inopril" = "lisinopril",
  "kisinopril" = "lisinopril",
  "liainopril" = "lisinopril",
  "lininopril" = "lisinopril",
  "liniopril" = "lisinopril",
  "linsinopril" = "lisinopril",
  "lisinapril" = "lisinopril",
  "lisinipril" = "lisinopril",
  "lisinopil" = "lisinopril",
  "lisinoplil" = "lisinopril",
  "lisinopri" = "lisinopril",
  "lisinopriil" = "lisinopril",
  "lisinoprol" = "lisinopril",
  "lisinorpil" = "lisinopril",
  "lisinpril" = "lisinopril",
  "lisonopril" = "lisinopril",
  "lisonpril" = "lisinopril",
  "lisnopril" = "lisinopril",
  "lisniopril" = "lisinopril",
  "lisniporil" = "lisinopril",
  "lisionipril" = "lisinopril",
  "lisionopril" = "lisinopril",
  "lisionpril" = "lisinopril",
  "lisisnopril" = "lisinopril",
  "lisinioril" = "lisinopril",
  "lisinoril" = "lisinopril",
  "lisinorpril" = "lisinopril",
  "lisinporil" = "lisinopril",
  "lisinproil" = "lisinopril",
  "lisinopril h" = "lisinopril",
  "lLisinopril" = "lisinopril",
  "lLsinopril" = "lisinopril",
  "lisinoprel" = "lisinopril",
  
  # Losartan
  "lorsartan" = "losartan",
  "lorsartin" = "losartan",
  "lorsatan" = "losartan",
  "losaartan" = "losartan",
  "losartam" = "losartan",
  "losartin" = "losartan",
  "losarten" = "losartan",
  "losatan" = "losartan",
  "losarton" = "losartan",
  "losartsan" = "losartan",
  "losarttan" = "losartan",
  "loasartan" = "losartan",
  "lasartan" = "losartan",
  "lozartan" = "losartan",
  "l;osartan" = "losartan",
  "lostartan" = "losartan",
  "losaitan" = "losartan",
  
  # Metoprolol
  "metaprolol" = "metoprolol",
  "metoprlol" = "metoprolol",
  "metoporol" = "metoprolol",
  "metoprolo" = "metoprolol",
  "metoproplol" = "metoprolol",
  "metoptolol" = "metoprolol",
  "metorplol" = "metoprolol",
  "metorpolol" = "metoprolol",
  "metorprolol" = "metoprolol",
  "metorprolol" = "metoprolol",
  "metotprolol" = "metoprolol",
  "metprolol" = "metoprolol",
  "metropolol" = "metoprolol",
  "metroprolol" = "metoprolol",
  "metroproll" = "metoprolol",
  "mwtoprolol" = "metoprolol",
  "meoprolol" = "metoprolol",
  "maetoprolol" = "metoprolol",
  "met0prolol" = "metoprolol",
  "meotprolol" = "metoprolol",
  "metprolol" = "metoprolol",
  "metroporlol" = "metoprolol",
  "metrprolol" = "metoprolol",
  "metropolol" = "metoprolol",
  "metroprolol" = "metoprolol",
  "metroprolol" = "metoprolol",
  "metoprolo tartrate" = "metoprolol tartrate",
  "metoprolol tartarte" = "metoprolol tartrate",
  "metoprolol tartate" = "metoprolol tartrate",
  "metoprolol tatrate" = "metoprolol tartrate",
  "metoprolol tratrate" = "metoprolol tartrate",
  "metoprolol succ xl" = "metoprolol succinate",
  "metoprolol succianate" = "metoprolol succinate",
  "metoprolol xl succimate" = "metoprolol succinate",
  "metoprolol xl succinate" = "metoprolol succinate",
  
  # Nifedipine
  "nefedepine" = "nifedipine",
  "nefedical" = "nifedipine",
  "nefedipine" = "nifedipine",
  "nefifedipine" = "nifedipine",
  "nifediac" = "nifedipine",
  "nifedical" = "nifedipine",
  "nifedine" = "nifedipine",
  "nifridiprine" = "nifedipine",
  "nitedipine" = "nifedipine",
  
  # Propranolol
  "propanol" = "propranolol",
  "propanolol" = "propranolol",
  "propranalol" = "propranolol",
  "proprnolol" = "propranolol",
  "propronalol" = "propranolol",
  "prpranolol" = "propranolol",
  
  # Ramipril
  "ramapril" = "ramipril",
  "ramapril" = "ramipril",
  "ramipril" = "ramipril",
  
  # Spironolactone
  "sironolactone" = "spironolactone",
  "spirinolactone" = "spironolactone",
  "spirolactone" = "spironolactone",
  "spirnolactone" = "spironolactone",
  "spironactone" = "spironolactone",
  "spironalactone" = "spironolactone",
  "spironnolactone" = "spironolactone",
  "spironlactone" = "spironolactone",
  "spironolactione" = "spironolactone",
  "sprinolactone" = "spironolactone",
  "spriolactone" = "spironolactone",
  "sprionolactone" = "spironolactone",
  "spiranolactone" = "spironolactone",
  "spironolactione" = "spironolactone",
  
  # Triamterene
  "traimterene" = "triamterene",
  "triameterene" = "triamterene",
  "triameterene" = "triamterene",
  "triamterine" = "triamterene",
  "triamtesene" = "triamterene",
  "triaterene" = "triamterene",
  "triaterne" = "triamterene",
  "trimaterene" = "triamterene",
  "triaterne" = "triamterene",
  "tiramterene" = "triamterene",
  
  # Valsartan
  "vlsaartan" = "valsartan",
  "valsaetan" = "valsartan",
  "valsartam" = "valsartan",
  "valsartin" = "valsartan",
  "valsatan" = "valsartan",
  "valsratan" = "valsartan",
  "valstartan" = "valsartan",
  "vasartan" = "valsartan",
  "vassartan" = "valsartan",
  "valarsartan" = "valsartan",
  "divan" = "valsartan",
  "divovan" = "valsartan",
  "doivan" = "valsartan",
  
  # Verapamil
  "verapomil" = "verapamil",
  "verapramil" = "verapamil",
  "verapimil" = "verapamil",
  
  # Eplerenone
  "eplerernone" = "eplerenone",
  
  # Guanfacine
  "gaunfacine" = "guanfacine",
  "guanfacinie" = "guanfacine",
  "guanficine" = "guanfacine",
  
  # Indapamide
  "endapamide" = "indapamide",
  
  # Metolazone
  "metalozone" = "metolazone",
  "metazone" = "metolazone",
  
  # Potassium
  "postassium" = "potassium",
  "pottasium" = "potassium",
  "potasium" = "potassium",
  
  # Sotalol
  "sotolol" = "sotalol",
  "soto lol" = "sotalol",
  
  # Terazosin
  "terazocin" = "terazosin",
  "terazoin" = "terazosin",
  "terasin" = "terazosin",
  "terozosin" = "terazosin",
  "terrazosin" = "terazosin",
  "tetrazosin" = "terazosin",
  
  # Fosinopril
  "fosinopril hydrochlorothiazi" = "fosinopril hydrochlorothiazide",
  
  # Enalapril
  "enlapril" = "enalapril",
  "enalapril maleate" = "enalapril",
  
  # Captopril
  "catopril" = "captopril",
  "capoten" = "captopril",
  
  # Quinapril
  "quinipril" = "quinapril",
  "quinopril" = "quinapril",
  
  # Miscellaneous
  "acebutolol" = "acebutolol",
  "aceon" = "perindopril",
  "univasc" = "moexipril",
  "mavik" = "trandolapril"
)


apply_dictionary <- function(x, dictionary) {
  
  out <- x
  
  # Exact replacement first
  idx <- !is.na(out) & out %in% names(dictionary)
  out[idx] <- unname(dictionary[out[idx]])
  
  out
}


# ----------------------------------------------------------------
# 5. BRAND-NAME DICTIONARY
# ----------------------------------------------------------------
#
# Brand names are converted to their generic drug.
# ----------------------------------------------------------------

brand_dictionary <- c(
  
  # ACE inhibitors
  "accupril" = "quinapril",
  "altace" = "ramipril",
  "lotensin" = "benazepril",
  "prinivil" = "lisinopril",
  "vasotec" = "enalapril",
  "zestril" = "lisinopril",
  "mavik" = "trandolapril",
  "monopril" = "fosinopril",
  "aceon" = "perindopril",
  
  # ARBs
  "atacand" = "candesartan",
  "avapro" = "irbesartan",
  "benicar" = "olmesartan",
  "cozaar" = "losartan",
  "diovan" = "valsartan",
  "edarbi" = "azilsartan",
  "micardis" = "telmisartan",
  
  # Calcium-channel blockers
  "norvasc" = "amlodipine",
  "adalat" = "nifedipine",
  "adalat cc" = "nifedipine",
  "procardia" = "nifedipine",
  "plendil" = "felodipine",
  "sular" = "nisoldipine",
  "cardizem" = "diltiazem",
  "calan" = "verapamil",
  "covera hs" = "verapamil",
  "cartia" = "diltiazem",
  "cartia xt" = "diltiazem",
  
  # Beta blockers
  "tenormin" = "atenolol",
  "coreg" = "carvedilol",
  "bystolic" = "nebivolol",
  "lopressor" = "metoprolol tartrate",
  "toprol" = "metoprolol succinate",
  "toprol xl" = "metoprolol succinate",
  "corgard" = "nadolol",
  "inderal" = "propranolol",
  "inderal la" = "propranolol",
  "zebeta" = "bisoprolol",
  
  # Diuretics
  "lasix" = "furosemide",
  "bumex" = "bumetanide",
  "demadex" = "torsemide",
  "hygroton" = "chlorthalidone",
  "hydrodiuril" = "hydrochlorothiazide",
  "microzide" = "hydrochlorothiazide",
  "dyazide" = "triamterene/hydrochlorothiazide",
  "maxide" = "triamterene/hydrochlorothiazide",
  "maxzide" = "triamterene/hydrochlorothiazide",
  "aldactone" = "spironolactone",
  "inspra" = "eplerenone",
  
  # Alpha blockers
  "cardura" = "doxazosin",
  "hytrin" = "terazosin",
  "catapres" = "clonidine",
  "tenex" = "guanfacine",
  
  # Direct vasodilator
  "apresoline" = "hydralazine",
  
  # Other
  "tekturna" = "aliskiren",
  "aldomet" = "methyldopa",
  "flomax" = "tamsulosin"
)


# ----------------------------------------------------------------
# 6. COMBINATION-PRODUCT DICTIONARY
# ----------------------------------------------------------------
#
# Combination products are deliberately represented as combinations
# rather than being reduced to only one ingredient.
# ----------------------------------------------------------------

combination_dictionary <- c(
  
  # ACE inhibitor + thiazide
  "lisinopril hctz" = "lisinopril/hydrochlorothiazide",
  "lisinopril hydrochlorothiazide" =
    "lisinopril/hydrochlorothiazide",
  "hydrochlorothiazide lisinopril" =
    "lisinopril/hydrochlorothiazide",
  "enalapril hydrochlorothiazide" =
    "enalapril/hydrochlorothiazide",
  "enalapril hctz" =
    "enalapril/hydrochlorothiazide",
  "benazepril hctz" =
    "benazepril/hydrochlorothiazide",
  "benazepril hydrochlorothiazide" =
    "benazepril/hydrochlorothiazide",
  "quinapril hctz" =
    "quinapril/hydrochlorothiazide",
  "fosinopril hctz" =
    "fosinopril/hydrochlorothiazide",
  "moexipril hctz" =
    "moexipril/hydrochlorothiazide",
  
  # ARB + thiazide
  "losartan hctz" = "losartan/hydrochlorothiazide",
  "losartan hydrochlorothiazide" =
    "losartan/hydrochlorothiazide",
  "valsartan hctz" = "valsartan/hydrochlorothiazide",
  "valsartan hydrochlorothiazide" =
    "valsartan/hydrochlorothiazide",
  "irbesartan hctz" = "irbesartan/hydrochlorothiazide",
  "olmesartan hctz" = "olmesartan/hydrochlorothiazide",
  "telmisartan hctz" = "telmisartan/hydrochlorothiazide",
  "candesartan hctz" = "candesartan/hydrochlorothiazide",
  "azilsartan hctz" = "azilsartan/chlorthalidone",
  
  # Beta blocker + thiazide
  "atenolol chlorthalidone" =
    "atenolol/chlorthalidone",
  "atenolol hctz" =
    "atenolol/hydrochlorothiazide",
  "bisoprolol hctz" =
    "bisoprolol/hydrochlorothiazide",
  
  # Potassium-sparing diuretics + HCTZ
  "amiloride hctz" =
    "amiloride/hydrochlorothiazide",
  "amiloride hydrochlorothiazide" =
    "amiloride/hydrochlorothiazide",
  "triamterene hctz" =
    "triamterene/hydrochlorothiazide",
  "triamterene hydrochlorothiazide" =
    "triamterene/hydrochlorothiazide",
  "spironolactone hctz" =
    "spironolactone/hydrochlorothiazide",
  
  # Calcium-channel blocker combinations
  "amlodipine benazepril" =
    "amlodipine/benazepril",
  "amlodipine valsartan" =
    "amlodipine/valsartan",
  "amlodipine olmesartan" =
    "amlodipine/olmesartan",
  
  # Other named combinations
  "azilsartan chlorthalidone" =
    "azilsartan/chlorthalidone",
  "azilsartan medoxomil chlorthalidone" =
    "azilsartan/chlorthalidone",
  "hydrochlorothiazide triamterene" =
    "triamterene/hydrochlorothiazide",
  "aldactazide" =
    "spironolactone/hydrochlorothiazide",
  
  # Fixed combinations with brand names
  "exforge" = "amlodipine/valsartan",
  "exforge hct" =
    "amlodipine/valsartan/hydrochlorothiazide",
  "az or" = "amlodipine/olmesartan",
  "azor" = "amlodipine/olmesartan",
  "lotrel" = "amlodipine/benazepril",
  "caduet" = "amlodipine/atorvastatin",
  "tribenzor" =
    "olmesartan/amlodipine/hydrochlorothiazide",
  "valturna" = "aliskiren/valsartan",
  "tekamlo" = "aliskiren/amlodipine",
  "hyzaar" = "losartan/hydrochlorothiazide",
  "avalide" = "irbesartan/hydrochlorothiazide",
  "benicar hct" =
    "olmesartan/hydrochlorothiazide",
  "diovan hct" =
    "valsartan/hydrochlorothiazide",
  "atacand hct" =
    "candesartan/hydrochlorothiazide",
  "micardis hct" =
    "telmisartan/hydrochlorothiazide",
  "edarbyclor" =
    "azilsartan/chlorthalidone",
  "edarbyclor chlorthalidone" =
    "azilsartan/chlorthalidone",
  "tenoretic" =
    "atenolol/chlorthalidone",
  "zestoretic" =
    "lisinopril/hydrochlorothiazide",
  "ziac" =
    "bisoprolol/hydrochlorothiazide",
  "aldactazide hctz aldactone" =
    "spironolactone/hydrochlorothiazide"
)


# ----------------------------------------------------------------
# 7. APPLY NORMALIZATION
# ----------------------------------------------------------------

df_work <- df %>%
  mutate(
    MEDNAME_RAW = as.character(MEDNAME_RAW),
    
    # Basic normalized representation
    med_normalized = normalize_text(MEDNAME_RAW),
    
    # Version with directions removed
    med_for_mapping = remove_directions(MEDNAME_RAW),
    
    # Apply obvious spelling corrections
    med_for_mapping = apply_dictionary(
      med_for_mapping,
      correction_dictionary
    ),
    
    # Apply brand names
    med_for_mapping = apply_dictionary(
      med_for_mapping,
      brand_dictionary
    ),
    
    # Apply combination dictionary
    med_for_mapping = apply_dictionary(
      med_for_mapping,
      combination_dictionary
    )
  )


# ----------------------------------------------------------------
# 8. RULE-BASED CLASSIFICATION
# ----------------------------------------------------------------
#
# The order matters:
#
#   combinations
#       >
#   specific formulations
#       >
#   individual generic drugs
#       >
#   potassium / other drugs
#       >
#   unknown
# ----------------------------------------------------------------

classify_medication <- function(x) {
  
  if (is.na(x) || x == "") {
    return(
      tibble(
        medication_clean = NA_character_,
        medication_class = NA_character_,
        mapping_status = "MISSING",
        mapping_rule = "missing"
      )
    )
  }
  
  original <- x
  
  # --------------------------------------------------------------
  # Combination products
  # --------------------------------------------------------------
  
  if (str_detect(x, "amlodipine.*valsartan")) {
    return(tibble(
      medication_clean = "amlodipine/valsartan",
      medication_class = "calcium_channel_blocker_ARB",
      mapping_status = "MAPPED",
      mapping_rule = "amlodipine + valsartan combination"
    ))
  }
  
  if (str_detect(x, "amlodipine.*benazepril")) {
    return(tibble(
      medication_clean = "amlodipine/benazepril",
      medication_class = "calcium_channel_blocker_ACE_inhibitor",
      mapping_status = "MAPPED",
      mapping_rule = "amlodipine + benazepril combination"
    ))
  }
  
  if (str_detect(x, "amlodipine.*olmesartan")) {
    return(tibble(
      medication_clean = "amlodipine/olmesartan",
      medication_class = "calcium_channel_blocker_ARB",
      mapping_status = "MAPPED",
      mapping_rule = "amlodipine + olmesartan combination"
    ))
  }
  
  if (str_detect(x, "lisinopril.*hydrochlorothiazide") ||
      str_detect(x, "hydrochlorothiazide.*lisinopril")) {
    
    return(tibble(
      medication_clean = "lisinopril/hydrochlorothiazide",
      medication_class = "ACE_inhibitor_thiazide",
      mapping_status = "MAPPED",
      mapping_rule = "lisinopril + hydrochlorothiazide"
    ))
  }
  
  if (str_detect(x, "losartan.*hydrochlorothiazide") ||
      str_detect(x, "hydrochlorothiazide.*losartan")) {
    
    return(tibble(
      medication_clean = "losartan/hydrochlorothiazide",
      medication_class = "ARB_thiazide",
      mapping_status = "MAPPED",
      mapping_rule = "losartan + hydrochlorothiazide"
    ))
  }
  
  if (str_detect(x, "valsartan.*hydrochlorothiazide") ||
      str_detect(x, "hydrochlorothiazide.*valsartan")) {
    
    return(tibble(
      medication_clean = "valsartan/hydrochlorothiazide",
      medication_class = "ARB_thiazide",
      mapping_status = "MAPPED",
      mapping_rule = "valsartan + hydrochlorothiazide"
    ))
  }
  
  if (str_detect(x, "irbesartan.*hydrochlorothiazide") ||
      str_detect(x, "hydrochlorothiazide.*irbesartan")) {
    
    return(tibble(
      medication_clean = "irbesartan/hydrochlorothiazide",
      medication_class = "ARB_thiazide",
      mapping_status = "MAPPED",
      mapping_rule = "irbesartan + hydrochlorothiazide"
    ))
  }
  
  if (str_detect(x, "olmesartan.*hydrochlorothiazide") ||
      str_detect(x, "hydrochlorothiazide.*olmesartan")) {
    
    return(tibble(
      medication_clean = "olmesartan/hydrochlorothiazide",
      medication_class = "ARB_thiazide",
      mapping_status = "MAPPED",
      mapping_rule = "olmesartan + hydrochlorothiazide"
    ))
  }
  
  if (str_detect(x, "telmisartan.*hydrochlorothiazide") ||
      str_detect(x, "hydrochlorothiazide.*telmisartan")) {
    
    return(tibble(
      medication_clean = "telmisartan/hydrochlorothiazide",
      medication_class = "ARB_thiazide",
      mapping_status = "MAPPED",
      mapping_rule = "telmisartan + hydrochlorothiazide"
    ))
  }
  
  if (str_detect(x, "candesartan.*hydrochlorothiazide") ||
      str_detect(x, "hydrochlorothiazide.*candesartan")) {
    
    return(tibble(
      medication_clean = "candesartan/hydrochlorothiazide",
      medication_class = "ARB_thiazide",
      mapping_status = "MAPPED",
      mapping_rule = "candesartan + hydrochlorothiazide"
    ))
  }
  
  if (str_detect(x, "atenolol.*chlorthalidone") ||
      str_detect(x, "chlorthalidone.*atenolol")) {
    
    return(tibble(
      medication_clean = "atenolol/chlorthalidone",
      medication_class = "beta_blocker_thiazide",
      mapping_status = "MAPPED",
      mapping_rule = "atenolol + chlorthalidone"
    ))
  }
  
  if (str_detect(x, "bisoprolol.*hydrochlorothiazide") ||
      str_detect(x, "bisoprolol.*hctz")) {
    
    return(tibble(
      medication_clean = "bisoprolol/hydrochlorothiazide",
      medication_class = "beta_blocker_thiazide",
      mapping_status = "MAPPED",
      mapping_rule = "bisoprolol + hydrochlorothiazide"
    ))
  }
  
  if (str_detect(x, "amiloride.*hydrochlorothiazide") ||
      str_detect(x, "amiloride.*hctz")) {
    
    return(tibble(
      medication_clean = "amiloride/hydrochlorothiazide",
      medication_class = "potassium_sparing_diuretic_thiazide",
      mapping_status = "MAPPED",
      mapping_rule = "amiloride + hydrochlorothiazide"
    ))
  }
  
  if (str_detect(x, "triamterene.*hydrochlorothiazide") ||
      str_detect(x, "triamterene.*hctz")) {
    
    return(tibble(
      medication_clean = "triamterene/hydrochlorothiazide",
      medication_class = "potassium_sparing_diuretic_thiazide",
      mapping_status = "MAPPED",
      mapping_rule = "triamterene + hydrochlorothiazide"
    ))
  }
  
  if (str_detect(x, "spironolactone.*hydrochlorothiazide") ||
      str_detect(x, "spironolactone.*hctz")) {
    
    return(tibble(
      medication_clean = "spironolactone/hydrochlorothiazide",
      medication_class = "aldosterone_antagonist_thiazide",
      mapping_status = "MAPPED",
      mapping_rule = "spironolactone + hydrochlorothiazide"
    ))
  }
  
  if (str_detect(x, "azilsartan.*chlorthalidone")) {
    
    return(tibble(
      medication_clean = "azilsartan/chlorthalidone",
      medication_class = "ARB_thiazide_like",
      mapping_status = "MAPPED",
      mapping_rule = "azilsartan + chlorthalidone"
    ))
  }
  
  if (str_detect(x, "aliskiren.*valsartan")) {
    
    return(tibble(
      medication_clean = "aliskiren/valsartan",
      medication_class = "renin_inhibitor_ARB",
      mapping_status = "MAPPED",
      mapping_rule = "aliskiren + valsartan"
    ))
  }
  
  # --------------------------------------------------------------
  # Metoprolol formulation
  # --------------------------------------------------------------
  
  if (str_detect(x, "metoprolol.*succinate") ||
      str_detect(x, "toprol")) {
    
    return(tibble(
      medication_clean = "metoprolol succinate",
      medication_class = "beta_blocker",
      mapping_status = "MAPPED",
      mapping_rule = "metoprolol succinate / Toprol"
    ))
  }
  
  if (str_detect(x, "metoprolol.*tartrate") ||
      str_detect(x, "lopressor")) {
    
    return(tibble(
      medication_clean = "metoprolol tartrate",
      medication_class = "beta_blocker",
      mapping_status = "MAPPED",
      mapping_rule = "metoprolol tartrate / Lopressor"
    ))
  }
  
  # Generic metoprolol where formulation is not specified
  if (str_detect(x, "\\bmetoprolol\\b")) {
    
    return(tibble(
      medication_clean = "metoprolol",
      medication_class = "beta_blocker",
      mapping_status = "MAPPED",
      mapping_rule = "generic metoprolol; formulation unspecified"
    ))
  }
  
  # --------------------------------------------------------------
  # Individual medications
  # --------------------------------------------------------------
  
  medication_rules <- tribble(
    
    ~pattern, ~clean, ~class,
    
    # ACE inhibitors
    "\\bbenazepril\\b", "benazepril", "ACE_inhibitor",
    "\\benalapril\\b", "enalapril", "ACE_inhibitor",
    "\\bcaptopril\\b", "captopril", "ACE_inhibitor",
    "\\bquinapril\\b", "quinapril", "ACE_inhibitor",
    "\\bramipril\\b", "ramipril", "ACE_inhibitor",
    "\\blisinopril\\b", "lisinopril", "ACE_inhibitor",
    "\\bfosinopril\\b", "fosinopril", "ACE_inhibitor",
    "\\bmoexipril\\b", "moexipril", "ACE_inhibitor",
    "\\btrandolapril\\b", "trandolapril", "ACE_inhibitor",
    "\\bperindopril\\b", "perindopril", "ACE_inhibitor",
    
    # ARBs
    "\\bvalsartan\\b", "valsartan", "ARB",
    "\\blosartan\\b", "losartan", "ARB",
    "\\birbesartan\\b", "irbesartan", "ARB",
    "\\bolmesartan\\b", "olmesartan", "ARB",
    "\\bcandesartan\\b", "candesartan", "ARB",
    "\\btelmisartan\\b", "telmisartan", "ARB",
    "\\bazilsartan\\b", "azilsartan", "ARB",
    
    # Calcium-channel blockers
    "\\bamlodipine\\b", "amlodipine", "calcium_channel_blocker",
    "\\bnifedipine\\b", "nifedipine", "calcium_channel_blocker",
    "\\bfelodipine\\b", "felodipine", "calcium_channel_blocker",
    "\\bnisoldipine\\b", "nisoldipine", "calcium_channel_blocker",
    "\\bdiltiazem\\b", "diltiazem", "calcium_channel_blocker",
    "\\bverapamil\\b", "verapamil", "calcium_channel_blocker",
    "\\bnicardipine\\b", "nicardipine", "calcium_channel_blocker",
    "\\bisradipine\\b", "isradipine", "calcium_channel_blocker",
    
    # Beta blockers
    "\\batenolol\\b", "atenolol", "beta_blocker",
    "\\bacebutolol\\b", "acebutolol", "beta_blocker",
    "\\bcarvedilol\\b", "carvedilol", "beta_blocker",
    "\\bbisoprolol\\b", "bisoprolol", "beta_blocker",
    "\\bnebivolol\\b", "nebivolol", "beta_blocker",
    "\\bnadolol\\b", "nadolol", "beta_blocker",
    "\\bpropranolol\\b", "propranolol", "beta_blocker",
    "\\bpindolol\\b", "pindolol", "beta_blocker",
    "\\blabetalol\\b", "labetalol", "beta_blocker",
    "\\bsotalol\\b", "sotalol", "beta_blocker",
    "\\bbetaxolol\\b", "betaxolol", "beta_blocker",
    "\\btimolol\\b", "timolol", "beta_blocker",
    
    # Thiazide / thiazide-like
    "\\bchlorthalidone\\b", "chlorthalidone", "thiazide_like_diuretic",
    "\\bhydrochlorothiazide\\b", "hydrochlorothiazide", "thiazide_diuretic",
    "\\bchlorothiazide\\b", "chlorothiazide", "thiazide_diuretic",
    "\\bindapamide\\b", "indapamide", "thiazide_like_diuretic",
    "\\bmetolazone\\b", "metolazone", "thiazide_like_diuretic",
    
    # Loop diuretics
    "\\bfurosemide\\b", "furosemide", "loop_diuretic",
    "\\bbumetanide\\b", "bumetanide", "loop_diuretic",
    "\\btorsemide\\b", "torsemide", "loop_diuretic",
    "\\bethacrynic acid\\b", "ethacrynic acid", "loop_diuretic",
    
    # Potassium-sparing / aldosterone antagonists
    "\\bspironolactone\\b", "spironolactone", "aldosterone_antagonist",
    "\\beplerenone\\b", "eplerenone", "aldosterone_antagonist",
    "\\bamiloride\\b", "amiloride", "potassium_sparing_diuretic",
    "\\btriamterene\\b", "triamterene", "potassium_sparing_diuretic",
    
    # Central sympatholytics
    "\\bclonidine\\b", "clonidine", "central_alpha2_agonist",
    "\\bguanfacine\\b", "guanfacine", "central_alpha2_agonist",
    "\\bmethyldopa\\b", "methyldopa", "central_sympatholytic",
    
    # Direct vasodilators
    "\\bhydralazine\\b", "hydralazine", "direct_vasodilator",
    "\\bminoxidil\\b", "minoxidil", "direct_vasodilator",
    
    # Alpha blockers
    "\\bdoxazosin\\b", "doxazosin", "alpha1_blocker",
    "\\bterazosin\\b", "terazosin", "alpha1_blocker",
    "\\bprazosin\\b", "prazosin", "alpha1_blocker",
    
    # Renin inhibitor
    "\\baliskiren\\b", "aliskiren", "direct_renin_inhibitor",
    
    # Other cardiovascular drugs in supplied column
    "\\bisosorbide mononitrate\\b",
    "isosorbide mononitrate",
    "nitrate",
    
    "\\bisosorbide dinitrate\\b",
    "isosorbide dinitrate",
    "nitrate",
    
    "\\bnitroglycerin\\b",
    "nitroglycerin",
    "nitrate",
    
    "\\bdigoxin\\b",
    "digoxin",
    "cardiac_glycoside",
    
    "\\bpropafenone\\b",
    "propafenone",
    "antiarrhythmic",
    
    "\\bflecainide\\b",
    "flecainide",
    "antiarrhythmic",
    
    # Potassium supplementation
    "\\bpotassium chloride\\b",
    "potassium chloride",
    "electrolyte_supplement",
    
    "\\bpotassium\\b",
    "potassium",
    "electrolyte_supplement",
    
    # Other drugs present in the raw column
    "\\btamsulosin\\b",
    "tamsulosin",
    "alpha1_blocker_urinary",
    
    "\\balfuzosin\\b",
    "alfuzosin",
    "alpha1_blocker_urinary",
    
    "\\bfinasteride\\b",
    "finasteride",
    "5alpha_reductase_inhibitor",
    
    "\\bwarfarin\\b",
    "warfarin",
    "anticoagulant",
    
    "\\bxarelto\\b",
    "rivaroxaban",
    "anticoagulant",
    
    "\\bsildenafil\\b",
    "sildenafil",
    "PDE5_inhibitor",
    
    "\\baspirin\\b",
    "aspirin",
    "antiplatelet",
    
    "\\bcolchicine\\b",
    "colchicine",
    "other",
    
    "\\ballopurinol\\b",
    "allopurinol",
    "other",
    
    "\\bgabapentin\\b",
    "gabapentin",
    "other",
    
    "\\bomeprazole\\b",
    "omeprazole",
    "other",
    
    "\\bnexium\\b",
    "esomeprazole",
    "other",
    
    "\\bcitalopram\\b",
    "citalopram",
    "other",
    
    "\\bmelatonin\\b",
    "melatonin",
    "other",
    
    "\\bchantix\\b",
    "varenicline",
    "other",
    
    "\\bfluticasone\\b",
    "fluticasone",
    "other",
    
    "\\bhydroxyzine\\b",
    "hydroxyzine",
    "other",
    
    "\\bdextroamphetamine\\b",
    "amphetamine",
    "other",
    
    "\\blisdexamfetamine\\b",
    "lisdexamfetamine",
    "other",
    
    "\\bmagnesium\\b",
    "magnesium",
    "electrolyte_supplement"
  )
  
  for (i in seq_len(nrow(medication_rules))) {
    
    if (str_detect(x, medication_rules$pattern[i])) {
      
      return(tibble(
        medication_clean = medication_rules$clean[i],
        medication_class = medication_rules$class[i],
        mapping_status = "MAPPED",
        mapping_rule = medication_rules$pattern[i]
      ))
    }
  }
  
  # --------------------------------------------------------------
  # Explicitly known but clinically ambiguous / administrative
  # --------------------------------------------------------------
  
  if (str_detect(x, "\\bcardura\\b")) {
    return(tibble(
      medication_clean = "doxazosin",
      medication_class = "alpha1_blocker",
      mapping_status = "MAPPED",
      mapping_rule = "Cardura brand"
    ))
  }
  
  if (str_detect(x, "\\bcatapres\\b")) {
    return(tibble(
      medication_clean = "clonidine",
      medication_class = "central_alpha2_agonist",
      mapping_status = "MAPPED",
      mapping_rule = "Catapres brand"
    ))
  }
  
  # --------------------------------------------------------------
  # Unknown
  # --------------------------------------------------------------
  
  tibble(
    medication_clean = NA_character_,
    medication_class = NA_character_,
    mapping_status = "UNMAPPED",
    mapping_rule = "no confident rule"
  )
}


# ----------------------------------------------------------------
# 9. RUN CLASSIFICATION
# ----------------------------------------------------------------

classified <- map_dfr(
  df_work$med_for_mapping,
  classify_medication
)

df_clean <- bind_cols(
  df_work,
  classified
)


# ----------------------------------------------------------------
# 10. ADD ANALYSIS-FRIENDLY FLAGS
# ----------------------------------------------------------------

df_clean <- df_clean %>%
  mutate(
    
    # Was the record successfully classified?
    medication_mapped = mapping_status == "MAPPED",
    
    # Is it an antihypertensive / BP-active medication?
    antihypertensive = medication_class %in% c(
      "ACE_inhibitor",
      "ARB",
      "calcium_channel_blocker",
      "beta_blocker",
      "thiazide_diuretic",
      "thiazide_like_diuretic",
      "loop_diuretic",
      "potassium_sparing_diuretic",
      "aldosterone_antagonist",
      "central_alpha2_agonist",
      "central_sympatholytic",
      "direct_vasodilator",
      "alpha1_blocker",
      "direct_renin_inhibitor",
      "ACE_inhibitor_thiazide",
      "ARB_thiazide",
      "beta_blocker_thiazide",
      "potassium_sparing_diuretic_thiazide",
      "aldosterone_antagonist_thiazide",
      "calcium_channel_blocker_ARB",
      "calcium_channel_blocker_ACE_inhibitor",
      "renin_inhibitor_ARB",
      "ARB_thiazide_like"
    ),
    
    # Broad therapeutic family
    antihypertensive_class = case_when(
      
      medication_class %in% c(
        "ACE_inhibitor",
        "ACE_inhibitor_thiazide",
        "calcium_channel_blocker_ACE_inhibitor"
      ) ~ "ACE_inhibitor",
      
      medication_class %in% c(
        "ARB",
        "ARB_thiazide",
        "calcium_channel_blocker_ARB",
        "ARB_thiazide_like",
        "renin_inhibitor_ARB"
      ) ~ "ARB",
      
      medication_class %in% c(
        "calcium_channel_blocker"
      ) ~ "calcium_channel_blocker",
      
      medication_class %in% c(
        "beta_blocker",
        "beta_blocker_thiazide"
      ) ~ "beta_blocker",
      
      medication_class %in% c(
        "thiazide_diuretic",
        "thiazide_like_diuretic"
      ) ~ "thiazide_diuretic",
      
      medication_class %in% c(
        "loop_diuretic"
      ) ~ "loop_diuretic",
      
      medication_class %in% c(
        "potassium_sparing_diuretic",
        "potassium_sparing_diuretic_thiazide",
        "aldosterone_antagonist",
        "aldosterone_antagonist_thiazide"
      ) ~ "potassium_sparing_diuretic",
      
      medication_class %in% c(
        "central_alpha2_agonist",
        "central_sympatholytic"
      ) ~ "central_sympatholytic",
      
      medication_class == "direct_vasodilator" ~
        "direct_vasodilator",
      
      medication_class == "alpha1_blocker" ~
        "alpha1_blocker",
      
      medication_class == "direct_renin_inhibitor" ~
        "direct_renin_inhibitor",
      
      TRUE ~ NA_character_
    )
  )


# ----------------------------------------------------------------
# 11. CREATE AUDIT TABLE
# ----------------------------------------------------------------
#
# This is extremely important for reproducibility.
#
# Every unique raw medication value can be reviewed.
# ----------------------------------------------------------------

medication_audit <- df_clean %>%
  count(
    MEDNAME_RAW,
    med_normalized,
    med_for_mapping,
    medication_clean,
    medication_class,
    mapping_status,
    mapping_rule,
    name = "n"
  ) %>%
  arrange(
    desc(mapping_status == "UNMAPPED"),
    desc(n),
    MEDNAME_RAW
  )


# ----------------------------------------------------------------
# 12. UNMAPPED VALUES FOR MANUAL REVIEW
# ----------------------------------------------------------------

unmapped_medications <- medication_audit %>%
  filter(mapping_status == "UNMAPPED") %>%
  arrange(desc(n), MEDNAME_RAW)


# ----------------------------------------------------------------
# 13. FREQUENCY TABLE OF CLEANED MEDICATIONS
# ----------------------------------------------------------------

medication_frequency <- df_clean %>%
  count(
    medication_clean,
    medication_class,
    antihypertensive,
    sort = TRUE
  )


# ----------------------------------------------------------------
# 14. FREQUENCY TABLE OF RAW VALUES
# ----------------------------------------------------------------

raw_frequency <- df_clean %>%
  count(MEDNAME_RAW, sort = TRUE)


# ----------------------------------------------------------------
# 15. QUALITY-CONTROL SUMMARY
# ----------------------------------------------------------------

medication_qc <- tibble(
  metric = c(
    "Total observations",
    "Missing raw medication",
    "Mapped",
    "Unmapped",
    "Mapping rate (%)",
    "Antihypertensive",
    "Non-antihypertensive/other"
  ),
  
  value = c(
    nrow(df_clean),
    
    sum(
      is.na(df_clean$MEDNAME_RAW) |
        str_squish(df_clean$MEDNAME_RAW) == "",
      na.rm = TRUE
    ),
    
    sum(df_clean$mapping_status == "MAPPED", na.rm = TRUE),
    
    sum(df_clean$mapping_status == "UNMAPPED", na.rm = TRUE),
    
    round(
      100 *
        mean(
          df_clean$mapping_status == "MAPPED",
          na.rm = TRUE
        ),
      2
    ),
    
    sum(
      df_clean$antihypertensive %in% TRUE,
      na.rm = TRUE
    ),
    
    sum(
      df_clean$mapping_status == "MAPPED" &
        !df_clean$antihypertensive %in% TRUE,
      na.rm = TRUE
    )
  )
)


# ----------------------------------------------------------------
# 16. OPTIONAL: CREATE BINARY MEDICATION-CLASS VARIABLES
# ----------------------------------------------------------------
#
# These are useful if the eventual analysis asks questions such as:
#
#   "Was the participant taking an ACE inhibitor?"
#
# or:
#
#   "Was the participant taking any beta blocker?"
#
# ----------------------------------------------------------------

df_clean <- df_clean %>%
  mutate(
    
    med_ace_inhibitor =
      antihypertensive_class == "ACE_inhibitor",
    
    med_arb =
      antihypertensive_class == "ARB",
    
    med_ccb =
      antihypertensive_class == "calcium_channel_blocker",
    
    med_beta_blocker =
      antihypertensive_class == "beta_blocker",
    
    med_thiazide =
      antihypertensive_class == "thiazide_diuretic",
    
    med_loop_diuretic =
      antihypertensive_class == "loop_diuretic",
    
    med_potassium_sparing =
      antihypertensive_class == "potassium_sparing_diuretic",
    
    med_central_sympatholytic =
      antihypertensive_class == "central_sympatholytic",
    
    med_direct_vasodilator =
      antihypertensive_class == "direct_vasodilator",
    
    med_alpha1_blocker =
      antihypertensive_class == "alpha1_blocker"
  )


# ----------------------------------------------------------------
# 17. OPTIONAL: COMBINATION-PRODUCT INDICATOR
# ----------------------------------------------------------------

df_clean <- df_clean %>%
  mutate(
    combination_product =
      !is.na(medication_clean) &
      str_detect(medication_clean, "/")
  )


# ----------------------------------------------------------------
# 18. SAVE RESULTS
# ----------------------------------------------------------------
#
# Change the output directory as appropriate.
# ----------------------------------------------------------------

dir.create(
  "outputs/02_llm_harmonization/medication_cleaning_output",
  showWarnings = FALSE,
  recursive = TRUE
)


write_csv(
  df_clean,
  "outputs/02_llm_harmonization/medication_cleaning_output/medication_clean.csv",
  na = ""
)

write_csv(
  medication_audit,
  "outputs/02_llm_harmonization/medication_cleaning_output/medication_audit.csv",
  na = ""
)

write_csv(
  unmapped_medications,
  "outputs/02_llm_harmonization/medication_cleaning_output/unmapped_medications.csv",
  na = ""
)

write_csv(
  medication_frequency,
  "outputs/02_llm_harmonization/medication_cleaning_output/medication_frequency.csv",
  na = ""
)

write_csv(
  raw_frequency,
  "outputs/02_llm_harmonization/medication_cleaning_output/raw_medication_frequency.csv",
  na = ""
)

write_csv(
  medication_qc,
  "outputs/02_llm_harmonization/medication_cleaning_output/medication_qc.csv",
  na = ""
)


# ----------------------------------------------------------------
# 19. PRINT QC INFORMATION
# ----------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("MEDICATION CLEANING QC\n")
cat("============================================================\n\n")

print(medication_qc)

cat("\n------------------------------------------------------------\n")
cat("Top cleaned medications\n")
cat("------------------------------------------------------------\n\n")

print(
  medication_frequency %>%
    head(30)
)

cat("\n------------------------------------------------------------\n")
cat("Unmapped medications requiring review\n")
cat("------------------------------------------------------------\n\n")

print(
  unmapped_medications %>%
    head(100)
)

cat("\n============================================================\n")
cat("Cleaning complete.\n")
cat("============================================================\n")


# ----------------------------------------------------------------
# 20. RECOMMENDED MANUAL REVIEW
# ----------------------------------------------------------------
#
# The most important output is:
#
#     outputs/02_llm_harmonization/medication_cleaning_output/unmapped_medications.csv
#
# Review this file before conducting the statistical analysis.
#
# If additional mappings are identified, add them to either:
#
#     correction_dictionary
#
# or:
#
#     brand_dictionary
#
# or:
#
#     combination_dictionary
#
# and rerun the entire script.
#
# DO NOT manually edit medication_clean.csv.
#
# This ensures the cleaning remains reproducible.
# ----------------------------------------------------------------
