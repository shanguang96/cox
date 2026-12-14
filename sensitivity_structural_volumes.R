# ==============================================================================
# Structural Brain Volume Sensitivity Analysis
# Manuscript: Associations of brain age gap with incident neurological and
#             psychiatric disorders: a large prospective cohort study
# Corresponding output: Supplementary Table 6
#
# Description:
#   Further adjusts the fully adjusted Cox model (Model 3) for six standardized
#   structural brain volume metrics: total grey matter (`grey`), total white
#   matter (`white`), bilateral hippocampal volumes (`hip1`, `hip2`), and
#   bilateral thalamic volumes (`qiu_1`, `qiu_2`).
#
# Usage:
#   Rscript sensitivity_structural_volumes.R [input_csv] [output_dir]
# ==============================================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(survival)
})

args <- commandArgs(trailingOnly = TRUE)
DATA_PATH <- if (length(args) >= 1) args[1] else "data/ukb_analysis_dataset.csv"
OUTPUT_DIR <- if (length(args) >= 2) args[2] else "outputs/structural_sensitivity"

EXPOSURE_VARIABLE <- "BAG"
BMI_MODE <- "binary"
HEAD_SIZE_VARIABLE <- NA_character_
RUN_COLLAPSED_STRUCTURE_MODEL <- TRUE
TIES_METHOD <- "efron"

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------

stop_with_missing_columns <- function(data, variables, label) {
  missing_variables <- setdiff(variables, names(data))
  if (length(missing_variables) > 0) {
    stop(label, " missing required columns: ", paste(missing_variables, collapse = ", "), call. = FALSE)
  }
}

standardize_numeric <- function(x, variable_name) {
  x <- suppressWarnings(as.numeric(x))
  x_sd <- sd(x, na.rm = TRUE)
  if (!is.finite(x_sd) || x_sd == 0) {
    stop(variable_name, " cannot be standardized (SD is zero or non-finite).", call. = FALSE)
  }
  as.numeric((x - mean(x, na.rm = TRUE)) / x_sd)
}

make_survival_formula <- function(time_variable, event_variable, covariates) {
  as.formula(paste0("Surv(", time_variable, ", ", event_variable, ") ~ ", paste(covariates, collapse = " + ")))
}

fit_cox_with_warnings <- function(formula, data) {
  warning_messages <- character(0)
  fit <- withCallingHandlers(
    coxph(formula, data = data, ties = TIES_METHOD, x = TRUE, y = TRUE, model = TRUE),
    warning = function(w) {
      warning_messages <<- c(warning_messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, warnings = paste(unique(warning_messages), collapse = " | "))
}

safe_ph_test <- function(fit, row_name = "zBAG") {
  ph <- tryCatch(cox.zph(fit, transform = "km"), error = function(e) NULL)
  if (is.null(ph)) return(c(PH_p_exposure = NA_real_, PH_p_global = NA_real_))
  exposure_p <- if (row_name %in% rownames(ph$table)) ph$table[row_name, "p"] else NA_real_
  global_p <- if ("GLOBAL" %in% rownames(ph$table)) ph$table["GLOBAL", "p"] else NA_real_
  c(PH_p_exposure = exposure_p, PH_p_global = global_p)
}

extract_exposure_result <- function(fit_object, outcome_name, model_name) {
  fit <- fit_object$fit
  model_summary <- summary(fit)
  exposure_row <- match("zBAG", rownames(model_summary$coefficients))
  if (is.na(exposure_row)) stop("zBAG coefficient not found for ", outcome_name, " / ", model_name, call. = FALSE)

  ph_values <- safe_ph_test(fit, "zBAG")
  data.frame(
    Outcome = outcome_name,
    Model = model_name,
    N = fit$n,
    Events = fit$nevent,
    Parameters = length(coef(fit)),
    Events_per_parameter = fit$nevent / length(coef(fit)),
    Beta = model_summary$coefficients[exposure_row, "coef"],
    HR = model_summary$conf.int[exposure_row, "exp(coef)"],
    CI_lower = model_summary$conf.int[exposure_row, "lower .95"],
    CI_upper = model_summary$conf.int[exposure_row, "upper .95"],
    P_value = model_summary$coefficients[exposure_row, "Pr(>|z|)"],
    PH_p_exposure = unname(ph_values["PH_p_exposure"]),
    PH_p_global = unname(ph_values["PH_p_global"]),
    AIC = AIC(fit),
    Converged = all(is.finite(coef(fit))),
    Warning = fit_object$warnings,
    stringsAsFactors = FALSE
  )
}

format_p_value <- function(p) {
  ifelse(is.na(p), NA_character_, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

create_composite_outcome <- function(data, event_variables, time_variables) {
  event_matrix <- as.matrix(data[, event_variables, drop = FALSE])
  time_matrix <- as.matrix(data[, time_variables, drop = FALSE])

  if (any(!event_matrix %in% c(0, 1), na.rm = TRUE)) {
    stop("Outcome event indicators must be coded as 0/1.", call. = FALSE)
  }

  all_missing <- rowSums(!is.na(event_matrix)) == 0
  composite_event <- as.integer(rowSums(event_matrix == 1, na.rm = TRUE) > 0)
  composite_event[all_missing] <- NA_integer_

  event_time_matrix <- time_matrix
  event_time_matrix[event_matrix != 1 | is.na(event_matrix)] <- Inf
  earliest_event_time <- apply(event_time_matrix, 1, min, na.rm = TRUE)

  censor_time_matrix <- time_matrix
  censor_time_matrix[is.na(censor_time_matrix)] <- Inf
  earliest_censor_time <- apply(censor_time_matrix, 1, min, na.rm = TRUE)

  composite_time <- ifelse(composite_event == 1, earliest_event_time, earliest_censor_time)
  composite_time[!is.finite(composite_time)] <- NA_real_

  data$all_disorder <- composite_event
  data$all_disorder_time <- composite_time
  data
}

# ------------------------------------------------------------------------------
# Load and validate data
# ------------------------------------------------------------------------------

if (!file.exists(DATA_PATH)) stop("Input data file not found: ", DATA_PATH, call. = FALSE)
df <- read.csv(DATA_PATH, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)

event_variables <- c("stroke", "dementia", "pd", "depression", "anxiety_episode", "sleep_disorders")
time_variables <- c("stroke_time", "dementia_time", "pd_time", "depression_time", "anxiety_episode_time", "sleep_disorders_time")
# Structural brain volume columns:
#   grey, white  = total grey and white matter volumes
#   hip1, hip2   = bilateral hippocampal volumes
#   qiu_1, qiu_2 = bilateral thalamic volumes
brain_volume_variables <- c("grey", "white", "hip1", "hip2", "qiu_1", "qiu_2")

required_variables <- c(
  "Pred_Age", "age", "BAG", "brain_age",
  "Sex", "Educational", "Assessment_centre", "Ethnic",
  "Drinking", "Past_smoking", "Income", "CAD", "Diabetes",
  "Hypertension", event_variables, time_variables, brain_volume_variables,
  EXPOSURE_VARIABLE,
  if (BMI_MODE == "binary") "BMI" else "BMI_all"
)
if (!is.na(HEAD_SIZE_VARIABLE)) required_variables <- c(required_variables, HEAD_SIZE_VARIABLE)

stop_with_missing_columns(df, unique(required_variables), "Input dataset")

df[event_variables] <- lapply(df[event_variables], function(x) suppressWarnings(as.integer(x)))
df[time_variables] <- lapply(df[time_variables], function(x) suppressWarnings(as.numeric(x)))
df <- create_composite_outcome(df, event_variables, time_variables)

factor_variables <- c(
  "Sex", "Educational", "Assessment_centre", "Ethnic",
  "Drinking", "Past_smoking", "Income", "CAD", "Diabetes", "Hypertension"
)
if (BMI_MODE == "binary") factor_variables <- c(factor_variables, "BMI")
df[factor_variables] <- lapply(df[factor_variables], factor)

df$age <- suppressWarnings(as.numeric(df$age))
df$zBAG <- standardize_numeric(df[[EXPOSURE_VARIABLE]], EXPOSURE_VARIABLE)

# Z-scores computed across the analytic sample
df$z_grey <- standardize_numeric(df$grey, "grey")
df$z_white <- standardize_numeric(df$white, "white")
df$z_hip1 <- standardize_numeric(df$hip1, "hip1")
df$z_hip2 <- standardize_numeric(df$hip2, "hip2")
df$z_qiu_1 <- standardize_numeric(df$qiu_1, "qiu_1")
df$z_qiu_2 <- standardize_numeric(df$qiu_2, "qiu_2")

df$hippocampus_total <- df$hip1 + df$hip2
df$thalamus_total <- df$qiu_1 + df$qiu_2
df$z_hippocampus_total <- standardize_numeric(df$hippocampus_total, "hippocampus_total")
df$z_thalamus_total <- standardize_numeric(df$thalamus_total, "thalamus_total")

head_size_covariate <- character(0)
if (!is.na(HEAD_SIZE_VARIABLE)) {
  df$z_head_size <- standardize_numeric(df[[HEAD_SIZE_VARIABLE]], HEAD_SIZE_VARIABLE)
  head_size_covariate <- "z_head_size"
}

bmi_covariate <- if (BMI_MODE == "binary") "BMI" else "BMI_all"
if (BMI_MODE == "continuous") df$BMI_all <- suppressWarnings(as.numeric(df$BMI_all))

# ------------------------------------------------------------------------------
# Model definitions
# ------------------------------------------------------------------------------

model3_covariates <- c(
  "zBAG", "age", "Sex", "Educational", "Assessment_centre", "Ethnic",
  "Drinking", "Past_smoking", "Income", bmi_covariate,
  "CAD", "Diabetes", "Hypertension"
)

structural_covariates_s1 <- c("z_grey", "z_white", "z_hip1", "z_hip2", "z_qiu_1", "z_qiu_2", head_size_covariate)
structural_covariates_s2 <- c("z_grey", "z_white", "z_hippocampus_total", "z_thalamus_total", head_size_covariate)

outcome_definitions <- data.frame(
  Outcome = c("Stroke", "Dementia", "Parkinson's disease", "Depression",
              "Anxiety", "Sleep disorders", "Neuropsychiatric disorder"),
  Event = c(event_variables, "all_disorder"),
  Time = c(time_variables, "all_disorder_time"),
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------------------------
# Run models
# ------------------------------------------------------------------------------

run_one_outcome <- function(outcome_name, event_variable, time_variable) {
  base_required <- unique(c(event_variable, time_variable, model3_covariates))
  s1_required <- unique(c(base_required, structural_covariates_s1))

  data_base <- df[complete.cases(df[, base_required, drop = FALSE]), , drop = FALSE]
  data_structural <- df[complete.cases(df[, s1_required, drop = FALSE]), , drop = FALSE]

  fit_model3_full <- fit_cox_with_warnings(make_survival_formula(time_variable, event_variable, model3_covariates), data_base)
  fit_model3_same <- fit_cox_with_warnings(make_survival_formula(time_variable, event_variable, model3_covariates), data_structural)
  fit_s1 <- fit_cox_with_warnings(make_survival_formula(time_variable, event_variable, c(model3_covariates, structural_covariates_s1)), data_structural)

  res <- rbind(
    extract_exposure_result(fit_model3_full, outcome_name, "Model 3: primary complete-case sample"),
    extract_exposure_result(fit_model3_same, outcome_name, "Model 3-CC: structural-complete sample"),
    extract_exposure_result(fit_s1, outcome_name, "Model S1: Model 3 + six structural volumes")
  )

  if (RUN_COLLAPSED_STRUCTURE_MODEL) {
    s2_required <- unique(c(base_required, structural_covariates_s2))
    data_s2 <- df[complete.cases(df[, s2_required, drop = FALSE]), , drop = FALSE]
    fit_s2 <- fit_cox_with_warnings(make_survival_formula(time_variable, event_variable, c(model3_covariates, structural_covariates_s2)), data_s2)
    res <- rbind(res, extract_exposure_result(fit_s2, outcome_name, "Model S2: Model 3 + collapsed bilateral volumes"))
  }

  res
}

all_results <- do.call(rbind, lapply(seq_len(nrow(outcome_definitions)), function(i) {
  run_one_outcome(outcome_definitions$Outcome[i], outcome_definitions$Event[i], outcome_definitions$Time[i])
}))
rownames(all_results) <- NULL

all_results$HR_95_CI <- sprintf("%.2f (%.2f-%.2f)", all_results$HR, all_results$CI_lower, all_results$CI_upper)
all_results$P_formatted <- format_p_value(all_results$P_value)
all_results$PH_exposure_formatted <- format_p_value(all_results$PH_p_exposure)
all_results$PH_global_formatted <- format_p_value(all_results$PH_p_global)

supp_table_s6 <- all_results[, c("Outcome", "Model", "N", "Events", "HR_95_CI", "P_formatted", "PH_exposure_formatted", "PH_global_formatted")]
names(supp_table_s6) <- c("Outcome", "Model", "N", "Events", "HR per 1-SD BAG (95% CI)", "P value", "PH P for BAG", "PH global P")

write.csv(all_results, file.path(OUTPUT_DIR, "01_structural_sensitivity_full_results.csv"), row.names = FALSE)
write.csv(supp_table_s6, file.path(OUTPUT_DIR, "02_supplementary_table_S6_formatted.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(OUTPUT_DIR, "R_sessionInfo.txt"))

print(supp_table_s6, row.names = FALSE)
