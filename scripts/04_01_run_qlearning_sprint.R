# Author: Sophia Yazzourh

#### 04_run_qlearning_sprint.R ####
#
# Classical Q-learning illustration on the SPRINT longitudinal dataset.
#
# This script compares several regression models and several reward definitions.
# It is intended to be run once, as the full analysis may be computationally
# expensive. All model objects and summary tables are saved to disk.
#
# Expected input:
#   outputs/01_data_preparation/longitudinal_complete.csv
#
# Main outputs:
#   outputs/04_qlearning/models/qlearn_results_<model>_<reward>.rds
#   outputs/04_qlearning/policy_summary/*.csv
#   outputs/04_qlearning/value_summary/*.csv
#   outputs/04_qlearning/treatment_sensitivity/*.csv
#   outputs/04_qlearning/runtime/*.csv
#   outputs/04_qlearning/logs/analysis_metadata.csv

#### LIBRARIES ####

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(ranger)
  library(e1071)
})

set.seed(42)

#### PARAMETERS ####

DATA_PATH <- file.path("outputs", "01_data_preparation", "longitudinal_complete.csv")

OUTPUT_DIR <- file.path("outputs", "04_qlearning")
MODEL_DIR <- file.path(OUTPUT_DIR, "models")
POLICY_DIR <- file.path(OUTPUT_DIR, "policy_summary")
VALUE_DIR <- file.path(OUTPUT_DIR, "value_summary")
SENSITIVITY_DIR <- file.path(OUTPUT_DIR, "treatment_sensitivity")
RUNTIME_DIR <- file.path(OUTPUT_DIR, "runtime")
LOG_DIR <- file.path(OUTPUT_DIR, "logs")

for (dir in c(OUTPUT_DIR, MODEL_DIR, POLICY_DIR, VALUE_DIR,
              SENSITIVITY_DIR, RUNTIME_DIR, LOG_DIR)) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
}

ID_COL <- "MASKID"
TIME_COL <- "LONGITUDINAL_TIME"
ACTION_COL <- "TREATMENT"
REWARD_COL <- "R"

# With visits 0, 1, ..., 6, this estimates stages 6, ..., 0 backwards.
NUMBER_OF_DECISION_RULES <- 6

# During debugging, set TEST_MODE <- TRUE.
# This runs only OLS + delta_sbp on a small patient subset.
TEST_MODE <- FALSE
N_PATIENTS_TEST <- 200

MODEL_SPECS_FULL <- list(
  svr_linear = list(
    type = "svr_linear",
    cost = 1.0,
    epsilon = 0.1
  ),
  random_forest = list(
    type = "random_forest",
    num.trees = 300,
    min.node.size = 30,
    mtry = NULL,
    seed = 42,
    num.threads = max(1, parallel::detectCores() - 1)
  ),
  ols = list(
    type = "ols"
  )
)

MODEL_SPECS_TEST <- list(
  ols = list(type = "ols")
)

MODEL_SPECS <- if (TEST_MODE) MODEL_SPECS_TEST else MODEL_SPECS_FULL
REWARDS_TO_RUN <- if (TEST_MODE) c("delta_sbp") else c("delta_sbp", "minus_sbp", "target_120", "target_130")

BASELINE_COLS <- c(
  "RZ_AGE", "GENDER", "RACE", "CVDHISTORY", "SMOKED100",
  "DIABETES", "ASPIRIN", "STATINE", "BMI", "HDL", "WEIGHT", "HEIGHT"
)

#### UTILS ####

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

round4 <- function(x) {
  if (is.numeric(x)) round(x, 4) else x
}

format_elapsed <- function(seconds) {
  sprintf(
    "%02d:%02d:%05.2f",
    floor(seconds / 3600),
    floor((seconds %% 3600) / 60),
    seconds %% 60
  )
}

mode_value <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA)
  names(sort(table(x), decreasing = TRUE))[1]
}

# Robust equivalent of pandas.get_dummies(..., drop_first = FALSE).
# The output is numeric only. This avoids model.matrix/formula contrast errors
# when a categorical variable has only one observed level at a given stage.
clean_x <- function(df) {
  df <- as.data.frame(df)
  out <- list()
  
  for (nm in names(df)) {
    x <- df[[nm]]
    
    if (is.character(x) || is.factor(x) || is.logical(x)) {
      x_chr <- as.character(x)
      x_chr[is.na(x_chr)] <- "missing"
      levels_x <- sort(unique(x_chr))
      
      for (lv in levels_x) {
        new_nm <- paste0(nm, "__", make.names(lv))
        out[[new_nm]] <- as.numeric(x_chr == lv)
      }
    } else {
      x_num <- suppressWarnings(as.numeric(x))
      if (anyNA(x_num)) {
        med <- median(x_num, na.rm = TRUE)
        if (is.na(med)) med <- 0
        x_num[is.na(x_num)] <- med
      }
      out[[nm]] <- x_num
    }
  }
  
  as.data.frame(out, check.names = FALSE)
}

align_columns <- function(X, training_columns) {
  missing_cols <- setdiff(training_columns, names(X))
  if (length(missing_cols) > 0) {
    for (nm in missing_cols) X[[nm]] <- 0
  }
  
  extra_cols <- setdiff(names(X), training_columns)
  if (length(extra_cols) > 0) {
    X <- X[, setdiff(names(X), extra_cols), drop = FALSE]
  }
  
  X[, training_columns, drop = FALSE]
}

make_model <- function(X, y, model_spec) {
  model_type <- model_spec$type
  X_mat <- as.matrix(X)
  y <- as.numeric(y)
  
  if (model_type == "svr_linear") {
    return(e1071::svm(
      x = X_mat,
      y = y,
      type = "eps-regression",
      kernel = "linear",
      cost = model_spec$cost %||% 1.0,
      epsilon = model_spec$epsilon %||% 0.1,
      scale = TRUE
    ))
  }
  
  if (model_type == "random_forest") {
    p <- ncol(X)
    mtry_value <- model_spec$mtry
    if (is.null(mtry_value)) mtry_value <- max(1, floor(sqrt(p)))
    
    train_df <- as.data.frame(X, check.names = FALSE)
    train_df$.outcome <- y
    
    return(ranger::ranger(
      dependent.variable.name = ".outcome",
      data = train_df,
      num.trees = model_spec$num.trees %||% 300,
      min.node.size = model_spec$min.node.size %||% 30,
      mtry = mtry_value,
      seed = model_spec$seed %||% 42,
      num.threads = model_spec$num.threads %||% 1
    ))
  }
  
  if (model_type == "ols") {
    X_design <- cbind(`(Intercept)` = 1, X_mat)
    fit <- stats::lm.fit(x = X_design, y = y)
    return(list(
      type = "ols",
      coefficients = fit$coefficients,
      x_names = colnames(X_mat)
    ))
  }
  
  stop("Unknown model type: ", model_type)
}

predict_model <- function(model, X, model_spec) {
  model_type <- model_spec$type
  X_mat <- as.matrix(X)
  
  if (model_type == "random_forest") {
    return(as.numeric(predict(model, data = as.data.frame(X, check.names = FALSE))$predictions))
  }
  
  if (model_type == "svr_linear") {
    return(as.numeric(predict(model, newdata = X_mat)))
  }
  
  if (model_type == "ols") {
    X_design <- cbind(`(Intercept)` = 1, X_mat)
    beta <- model$coefficients
    beta[is.na(beta)] <- 0
    return(as.numeric(X_design %*% beta))
  }
  
  stop("Unknown model type: ", model_type)
}

#### DATA ####

if (!file.exists(DATA_PATH)) {
  stop("Input file not found: ", DATA_PATH)
}

SPRINT <- readr::read_csv(DATA_PATH, show_col_types = FALSE)

#### KEEP COMPLETE TRAJECTORIES ####

complete_ids <- SPRINT %>%
  group_by(.data[[ID_COL]]) %>%
  summarise(n_stages = n_distinct(.data[[TIME_COL]]), .groups = "drop") %>%
  filter(n_stages == 7) %>%
  pull(.data[[ID_COL]])

SPRINT_complete <- SPRINT %>%
  filter(.data[[ID_COL]] %in% complete_ids) %>%
  arrange(.data[[ID_COL]], .data[[TIME_COL]])

if (TEST_MODE) {
  set.seed(42)
  test_ids <- sample(unique(SPRINT_complete[[ID_COL]]),
                     size = min(N_PATIENTS_TEST, n_distinct(SPRINT_complete[[ID_COL]])))
  SPRINT_complete <- SPRINT_complete %>%
    filter(.data[[ID_COL]] %in% test_ids) %>%
    arrange(.data[[ID_COL]], .data[[TIME_COL]])
  message("TEST_MODE is TRUE: using ", n_distinct(SPRINT_complete[[ID_COL]]), " patients.")
}


#### STAGE CONSTRUCTION ####

stage_values <- sort(unique(SPRINT_complete[[TIME_COL]]))
stages <- list()

for (t in stage_values) {
  tmp <- SPRINT_complete %>%
    filter(.data[[TIME_COL]] == t)
  
  if (t > 0) {
    tmp <- tmp %>% select(-any_of(BASELINE_COLS))
  }
  
  tmp <- tmp %>% select(-any_of(c("VISITCODE", TIME_COL)))
  stages[[as.character(t)]] <- tmp
}


#### SIMPLE IMPUTATION FOR REMAINING MISSING VALUES ####

for (nm in names(stages)) {
  stages[[nm]] <- stages[[nm]] %>%
    mutate(across(where(is.character), ~ ifelse(is.na(.x), mode_value(.x), .x))) %>%
    mutate(across(where(is.numeric), ~ {
      med <- median(.x, na.rm = TRUE)
      if (is.na(med)) med <- 0
      ifelse(is.na(.x), med, .x)
    }))
}


#### INTERMEDIATE REWARD CONSTRUCTION ####

# Each reward design is a list indexed by stage. Every stage-specific data
# frame contains MASKID and R. Rewards are accumulated through the backward
# recursion: Y_tilde_t = R_{t+1} + max_a Q_hat_{t+1}(H_{t+1}, a).
#
# For delta_sbp, R_0 = 0 and R_t = SBP_{t-1} - SBP_t for t >= 1.
# Therefore, sum_t R_t = SBP_0 - SBP_6. The intermediate formulation keeps
# the same overall objective as the original final delta-SBP reward.
#
# For the target-based designs, R_0 = 0 and follow-up rewards penalize the
# absolute distance from the target at each visit. These objectives favour
# sustained blood-pressure control over the full follow-up rather than only
# the final visit.

build_intermediate_rewards <- function(stages, id_col = "MASKID") {
  stage_ids <- sort(as.integer(names(stages)))
  
  sbp_long <- purrr::map_dfr(stage_ids, function(stage) {
    stages[[as.character(stage)]] %>%
      select(all_of(id_col), SEATSYS) %>%
      mutate(stage = stage, .before = 1)
  }) %>%
    arrange(.data[[id_col]], stage) %>%
    group_by(.data[[id_col]]) %>%
    mutate(previous_sbp = lag(SEATSYS)) %>%
    ungroup()
  
  make_stage_list <- function(reward_values) {
    reward_data <- sbp_long %>%
      mutate(R = reward_values)
    
    stats::setNames(
      lapply(stage_ids, function(stage) {
        reward_data %>%
          filter(.data$stage == .env$stage) %>%
          select(all_of(id_col), R) %>%
          arrange(.data[[id_col]])
      }),
      as.character(stage_ids)
    )
  }
  
  list(
    delta_sbp = make_stage_list(
      ifelse(sbp_long$stage == 0, 0, sbp_long$previous_sbp - sbp_long$SEATSYS)
    ),
    
    minus_sbp = make_stage_list(
      ifelse(sbp_long$stage == 0, 0, -sbp_long$SEATSYS)
    ),
    
    target_120 = make_stage_list(
      ifelse(sbp_long$stage == 0, 0, -abs(sbp_long$SEATSYS - 120))
    ),
    
    target_130 = make_stage_list(
      ifelse(sbp_long$stage == 0, 0, -abs(sbp_long$SEATSYS - 130))
    )
  )
}

rewards_dict <- build_intermediate_rewards(stages, id_col = ID_COL)
if (!is.null(REWARDS_TO_RUN)) {
  rewards_dict <- rewards_dict[REWARDS_TO_RUN]
}



terminal_reward <-
  stages[["0"]] |>
  dplyr::select(MASKID, SBP0 = SEATSYS) |>
  dplyr::left_join(
    stages[["6"]] |>
      dplyr::select(MASKID, SBP6 = SEATSYS),
    by = "MASKID"
  ) |>
  dplyr::mutate(delta = SBP0 - SBP6)



#### Q-LEARNING FUNCTION ####

classical_qlearning_sprint <- function(number_of_decision_rules,
                                       stages,
                                       rewards_intermediate,
                                       possible_treatments,
                                       model_spec,
                                       action_col = "TREATMENT",
                                       id_col = "MASKID",
                                       reward_col = "R") {
  q_models <- vector("list", number_of_decision_rules)
  optimal_values_by_stage <- list()
  optimal_actions_by_stage <- list()
  training_columns_by_stage <- list()
  stage_runtime <- list()
  
  max_values <- NULL
  max_value_ids <- NULL
  
  for (stage in seq(number_of_decision_rules - 1, 0, by = -1)) {
    stage_start <- Sys.time()
    
    df_stage <- stages[[as.character(stage)]] %>%
      inner_join(
        rewards_intermediate[[as.character(stage + 1)]] %>%
          select(all_of(c(id_col, reward_col))),
        by = id_col
      ) %>%
      arrange(.data[[id_col]])
    
    immediate_reward <- df_stage[[reward_col]]
    
    if (stage == number_of_decision_rules - 1) {
      y_tilde <- immediate_reward
    } else {
      idx <- match(df_stage[[id_col]], max_value_ids)
      if (anyNA(idx)) stop("Patient IDs are not aligned between consecutive stages.")
      y_tilde <- immediate_reward + max_values[idx]
    }
    
    ids <- df_stage[[id_col]]
    
    X_raw <- df_stage |>
      select(
        -any_of(
          c(
            id_col,
            reward_col
          )
        )
      )
    
    X <- clean_x(X_raw)
    
    # Remove predictors that are constant at the current stage
    X <- X |>
      dplyr::select(
        where(~ dplyr::n_distinct(.) > 1)
      )
    
    training_columns_by_stage[[as.character(stage)]] <- colnames(X)
    
    model <- make_model(
      X,
      y_tilde,
      model_spec
    )
    
    predicted_matrix <- matrix(
      NA_real_,
      nrow = length(possible_treatments),
      ncol = nrow(X)
    )
    
    for (j in seq_along(possible_treatments)) {
      treatment <- possible_treatments[j]
      X_update_raw <- X_raw
      X_update_raw[[action_col]] <- treatment
      
      X_update <- clean_x(X_update_raw)
      X_update <- align_columns(X_update, colnames(X))
      
      predicted_matrix[j, ] <- round4(predict_model(model, X_update, model_spec))
    }
    
    max_values <- round4(apply(predicted_matrix, 2, max, na.rm = TRUE))
    max_value_ids <- ids
    best_action_idx <- max.col(t(predicted_matrix), ties.method = "first")
    best_actions <- possible_treatments[best_action_idx]
    
    optimal_values_by_stage[[as.character(stage)]] <- tibble(
      !!id_col := ids,
      !!paste0("V_hat_stage_", stage) := max_values
    )
    
    optimal_actions_by_stage[[as.character(stage)]] <- tibble(
      !!id_col := ids,
      !!paste0("optimal_", action_col, "_stage_", stage) := best_actions
    )
    
    q_models[[stage + 1]] <- model
    
    stage_elapsed <- as.numeric(difftime(Sys.time(), stage_start, units = "secs"))
    stage_runtime[[as.character(stage)]] <- tibble(
      stage = stage,
      runtime_seconds = stage_elapsed,
      runtime_minutes = stage_elapsed / 60,
      runtime_hms = format_elapsed(stage_elapsed)
    )
  }
  
  list(
    models = q_models,
    model_spec = model_spec,
    optimal_values_by_stage = optimal_values_by_stage,
    optimal_actions_by_stage = optimal_actions_by_stage,
    training_columns_by_stage = training_columns_by_stage,
    stage_runtime = bind_rows(stage_runtime)
  )
}

#### ANALYSIS FUNCTIONS ####

summarize_policy <- function(qlearn_results, reward_name, model_name) {
  map_dfr(names(qlearn_results$optimal_actions_by_stage), function(stage_nm) {
    df_action <- qlearn_results$optimal_actions_by_stage[[stage_nm]]
    action_col <- setdiff(names(df_action), ID_COL)[1]
    
    df_action %>%
      count(recommended_treatment = .data[[action_col]], name = "n_patients") %>%
      mutate(
        stage = as.integer(stage_nm),
        reward = reward_name,
        model = model_name,
        .before = 1
      ) %>%
      arrange(desc(n_patients))
  })
}

summarize_values <- function(qlearn_results, reward_name, model_name) {
  map_dfr(names(qlearn_results$optimal_values_by_stage), function(stage_nm) {
    df_value <- qlearn_results$optimal_values_by_stage[[stage_nm]]
    value_col <- setdiff(names(df_value), ID_COL)[1]
    V <- df_value[[value_col]]
    
    tibble(
      model = model_name,
      reward = reward_name,
      stage = as.integer(stage_nm),
      mean = mean(V),
      std = sd(V),
      min = min(V),
      q25 = quantile(V, 0.25),
      median = median(V),
      q75 = quantile(V, 0.75),
      max = max(V)
    )
  })
}

treatment_sensitivity_diagnostic <- function(qlearn_results,
                                             stages,
                                             possible_treatments,
                                             stage = 5,
                                             n_patients = 100,
                                             reward_name = "reward",
                                             model_name = "model",
                                             id_col = "MASKID",
                                             action_col = "TREATMENT") {
  model <- qlearn_results$models[[stage + 1]]
  training_columns <- qlearn_results$training_columns_by_stage[[as.character(stage)]]
  
  df_stage <- stages[[as.character(stage)]]
  sampled <- df_stage %>% slice_sample(n = min(n_patients, nrow(df_stage)))
  
  pred_df <- map_dfr(seq_len(nrow(sampled)), function(i) {
    patient <- sampled[i, , drop = FALSE]
    
    map_dfr(possible_treatments, function(treatment) {
      X_raw <- patient %>% select(-any_of(id_col))
      X_raw[[action_col]] <- treatment
      
      X <- clean_x(X_raw)
      X <- align_columns(X, training_columns)
      q <- predict_model(model, X, qlearn_results$model_spec)
      
      tibble(
        model = model_name,
        reward = reward_name,
        stage = stage,
        !!id_col := patient[[id_col]][1],
        TREATMENT = treatment,
        Q = q
      )
    })
  })
  
  summary <- pred_df %>%
    group_by(model, reward, stage, TREATMENT) %>%
    summarise(
      mean = mean(Q),
      std = sd(Q),
      min = min(Q),
      max = max(Q),
      .groups = "drop"
    ) %>%
    arrange(model, reward, stage, desc(mean))
  
  list(pred_df = pred_df, summary = summary)
}

#### MAIN LOOP ####

possible_treatments <- sort(unique(na.omit(SPRINT_complete[[ACTION_COL]])))


analysis_metadata <- tibble(
  script = "04_run_qlearning_sprint.R",
  data_path = DATA_PATH,
  test_mode = TEST_MODE,
  started_at = as.character(Sys.time()),
  n_rows_complete = nrow(SPRINT_complete),
  n_patients_complete = n_distinct(SPRINT_complete[[ID_COL]]),
  n_possible_treatments = length(possible_treatments),
  number_of_decision_rules = NUMBER_OF_DECISION_RULES,
  models = paste(names(MODEL_SPECS), collapse = ", "),
  rewards = paste(names(rewards_dict), collapse = ", ")
)

readr::write_csv(analysis_metadata, file.path(LOG_DIR, "analysis_metadata.csv"))

all_policy_summaries <- list()
all_value_summaries <- list()
all_sensitivity_summaries <- list()
all_runtime <- list()
all_stage_runtime <- list()

analysis_start <- Sys.time()

for (model_name in names(MODEL_SPECS)) {
  model_spec <- MODEL_SPECS[[model_name]]
  
  for (reward_name in names(rewards_dict)) {
    rewards_intermediate <- rewards_dict[[reward_name]]
    
    start_time <- Sys.time()
    
    qlearn_results <- classical_qlearning_sprint(
      number_of_decision_rules = NUMBER_OF_DECISION_RULES,
      stages = stages,
      rewards_intermediate = rewards_intermediate,
      possible_treatments = possible_treatments,
      model_spec = model_spec,
      action_col = ACTION_COL,
      id_col = ID_COL,
      reward_col = REWARD_COL
    )
    
    elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
    
    model_path <- file.path(MODEL_DIR, paste0("qlearn_results_", model_name, "_", reward_name, ".rds"))
    saveRDS(qlearn_results, model_path)
    
    stopifnot(
      identical(
        sort(as.integer(names(qlearn_results$optimal_actions_by_stage))),
        seq.int(0, NUMBER_OF_DECISION_RULES - 1)
      )
    )
    
    policy_summary <- summarize_policy(qlearn_results, reward_name, model_name)
    value_summary <- summarize_values(qlearn_results, reward_name, model_name)
    
    sensitivity <- treatment_sensitivity_diagnostic(
      qlearn_results = qlearn_results,
      stages = stages,
      possible_treatments = possible_treatments,
      stage = NUMBER_OF_DECISION_RULES - 1,
      n_patients = min(100, n_distinct(SPRINT_complete[[ID_COL]])),
      reward_name = reward_name,
      model_name = model_name,
      id_col = ID_COL,
      action_col = ACTION_COL
    )
    
    readr::write_csv(
      policy_summary,
      file.path(POLICY_DIR, paste0("policy_summary_", model_name, "_", reward_name, ".csv"))
    )
    
    readr::write_csv(
      value_summary,
      file.path(VALUE_DIR, paste0("value_summary_", model_name, "_", reward_name, ".csv"))
    )
    
    readr::write_csv(
      sensitivity$summary,
      file.path(SENSITIVITY_DIR, paste0("treatment_sensitivity_stage5_", model_name, "_", reward_name, ".csv"))
    )
    
    readr::write_csv(
      sensitivity$pred_df,
      file.path(SENSITIVITY_DIR, paste0("patient_level_treatment_sensitivity_stage5_", model_name, "_", reward_name, ".csv"))
    )
    
    runtime_row <- tibble(
      model = model_name,
      reward = reward_name,
      runtime_seconds = elapsed,
      runtime_minutes = elapsed / 60,
      runtime_hms = format_elapsed(elapsed),
      started_at = as.character(start_time),
      finished_at = as.character(Sys.time())
    )
    
    stage_runtime <- qlearn_results$stage_runtime %>%
      mutate(
        model = model_name,
        reward = reward_name,
        .before = 1
      )
    
    readr::write_csv(
      stage_runtime,
      file.path(RUNTIME_DIR, paste0("runtime_by_stage_", model_name, "_", reward_name, ".csv"))
    )
    
    all_policy_summaries[[paste(model_name, reward_name, sep = "__")]] <- policy_summary
    all_value_summaries[[paste(model_name, reward_name, sep = "__")]] <- value_summary
    all_sensitivity_summaries[[paste(model_name, reward_name, sep = "__")]] <- sensitivity$summary
    all_runtime[[paste(model_name, reward_name, sep = "__")]] <- runtime_row
    all_stage_runtime[[paste(model_name, reward_name, sep = "__")]] <- stage_runtime
    
    readr::write_csv(bind_rows(all_runtime), file.path(RUNTIME_DIR, "runtime_summary_models.csv"))
    readr::write_csv(bind_rows(all_stage_runtime), file.path(RUNTIME_DIR, "runtime_by_stage_models.csv"))
  }
}

#### SAVE GLOBAL RESULTS ####

readr::write_csv(
  bind_rows(all_policy_summaries),
  file.path(POLICY_DIR, "all_policy_summaries_models.csv")
)

readr::write_csv(
  bind_rows(all_value_summaries),
  file.path(VALUE_DIR, "all_value_summaries_models.csv")
)

readr::write_csv(
  bind_rows(all_sensitivity_summaries),
  file.path(SENSITIVITY_DIR, "all_treatment_sensitivity_stage5_models.csv")
)

readr::write_csv(
  bind_rows(all_runtime),
  file.path(RUNTIME_DIR, "runtime_summary_models.csv")
)

readr::write_csv(
  bind_rows(all_stage_runtime),
  file.path(RUNTIME_DIR, "runtime_by_stage_models.csv")
)

total_elapsed <- as.numeric(difftime(Sys.time(), analysis_start, units = "secs"))

total_runtime <- tibble(
  script = "04_run_qlearning_sprint.R",
  test_mode = TEST_MODE,
  total_runtime_seconds = total_elapsed,
  total_runtime_minutes = total_elapsed / 60,
  total_runtime_hms = format_elapsed(total_elapsed),
  finished_at = as.character(Sys.time())
)

readr::write_csv(total_runtime, file.path(RUNTIME_DIR, "runtime_total.csv"))

message("\nAll results saved in:")
message("  Models: ", MODEL_DIR)
message("  Policy summaries: ", POLICY_DIR)
message("  Value summaries: ", VALUE_DIR)
message("  Treatment sensitivity: ", SENSITIVITY_DIR)
message("  Runtime: ", RUNTIME_DIR)
message("Total runtime: ", round(total_elapsed, 2), " seconds [", format_elapsed(total_elapsed), "]")




#### EXPLORATORY OUT-OF-SAMPLE PREDICTION: FINAL INTERVAL ####

# Separate five-fold CV for the directly observed delta_sbp reward.
# This evaluates prediction under observed treatments, not policy value.
# NOTE: Verify timing of remaining covariates before interpreting results.

OUT_DIR <- file.path(OUTPUT_DIR, "predictive_cv")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
# Predict the subsequent SBP change using information at visit 5.
# No information from visit 6 is included among predictors.
previous <- SPRINT_complete |>
  filter(.data[[TIME_COL]] == 5) |>
  arrange(.data[[ID_COL]])
final_sbp <- SPRINT_complete |>
  filter(.data[[TIME_COL]] == 6) |>
  select(MASKID, SBP_next = SEATSYS)
final <- previous |>
  inner_join(final_sbp, by = "MASKID") |>
  mutate(observed_reward = SEATSYS - SBP_next)

if (anyDuplicated(final$MASKID)) stop("Duplicate patients in the validation data.")
if (anyNA(final$observed_reward)) stop("Missing observed reward.")

# Retain the predictors available at visit 5, including observed treatment.
# Exclude the next-visit measurement and the constructed response.
X_raw <- final |>
  select(-any_of(c("MASKID", "VISITCODE", "LONGITUDINAL_TIME",
                   "SBP_next", "observed_reward", "R")))
if (!"TREATMENT" %in% names(X_raw)) stop("TREATMENT is missing.")

ids <- final$MASKID
unique_ids <- unique(ids)
set.seed(42)
shuffled <- sample(unique_ids)
fold_map <- tibble(MASKID = shuffled, fold = rep(seq_len(5), length.out = length(shuffled)))
fold <- fold_map$fold[match(ids, fold_map$MASKID)]

predictions <- list()
for (k in seq_len(5)) {
  train <- fold != k
  test <- fold == k
  # Encode training and test independently, then align to training features.
  X_train <- clean_x(X_raw[train, , drop = FALSE])
  X_train <- X_train[, vapply(X_train, function(x) length(unique(x)) > 1, logical(1)), drop = FALSE]
  X_test <- align_columns(clean_x(X_raw[test, , drop = FALSE]), colnames(X_train))
  y_train <- final$observed_reward[train]
  y_test <- final$observed_reward[test]
  for (model_name in names(MODEL_SPECS_FULL)) {
    spec <- MODEL_SPECS_FULL[[model_name]]
    fit <- make_model(X_train, y_train, spec)
    y_pred <- predict_model(fit, X_test, spec)
    predictions[[paste(k, model_name, sep = "_")]] <- tibble(
      MASKID = ids[test], fold = k, model = model_name,
      observed = y_test, predicted = y_pred,
      residual = y_test - y_pred
    )
    message("Completed fold ", k, "/5, model: ", model_name)
  }
}

predictions <- bind_rows(predictions)
summary <- predictions |>
  group_by(model) |>
  summarise(n = n(), RMSE = sqrt(mean(residual^2)),
            MAE = mean(abs(residual)),
            mean_error = mean(residual), .groups = "drop") |>
  arrange(RMSE)
fold_summary <- predictions |>
  group_by(model, fold) |>
  summarise(n = n(), RMSE = sqrt(mean(residual^2)),
            MAE = mean(abs(residual)), .groups = "drop")

readr::write_csv(predictions, file.path(OUT_DIR, "stage6_cv_predictions.csv"))
readr::write_csv(summary, file.path(OUT_DIR, "stage6_cv_summary.csv"))
readr::write_csv(fold_summary, file.path(OUT_DIR, "stage6_cv_by_fold.csv"))
print(summary)
