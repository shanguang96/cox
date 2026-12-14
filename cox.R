# ==============================================================================
# Primary Multivariable Cox Proportional Hazards Analyses (Models 1-3)
# Manuscript: Associations of brain age gap with incident neurological and
#             psychiatric disorders: a large prospective cohort study
# Corresponding outputs: Figure 4; Supplementary Table 2
#
# Usage:
#   Rscript cox.R [input_csv] [output_dir]
# ==============================================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(survival)
})

args <- commandArgs(trailingOnly = TRUE)
DATA_PATH <- if (length(args) >= 1) args[1] else "data/ukb_analysis_dataset.csv"
OUTPUT_DIR <- if (length(args) >= 2) args[2] else "outputs/main_cox"
EXPOSURE_VARIABLE <- "BAG"
TIES_METHOD <- "efron"

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------

stop_with_missing_columns <- function(data, variables) {
  missing_vars <- setdiff(variables, names(data))
  if (length(missing_vars) > 0) {
    stop("Missing required columns: ", paste(missing_vars, collapse = ", "), call. = FALSE)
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

create_composite_outcome <- function(data, event_vars, time_vars) {
  event_matrix <- as.matrix(data[, event_vars, drop = FALSE])
  time_matrix <- as.matrix(data[, time_vars, drop = FALSE])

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

fit_cox_safe <- function(formula, data) {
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
  exp_p <- if (row_name %in% rownames(ph$table)) ph$table[row_name, "p"] else NA_real_
  glob_p <- if ("GLOBAL" %in% rownames(ph$table)) ph$table["GLOBAL", "p"] else NA_real_
  c(PH_p_exposure = exp_p, PH_p_global = glob_p)
}

format_p <- function(p) {
  ifelse(is.na(p), NA_character_, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

# ------------------------------------------------------------------------------
# Load and prepare data
# ------------------------------------------------------------------------------

if (!file.exists(DATA_PATH)) stop("Input data file not found: ", DATA_PATH, call. = FALSE)
df <- read.csv(DATA_PATH, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)

event_vars <- c("stroke", "dementia", "pd", "depression", "anxiety_episode", "sleep_disorders")
time_vars <- c("stroke_time", "dementia_time", "pd_time", "depression_time", "anxiety_episode_time", "sleep_disorders_time")
factor_vars <- c(
  "Sex", "Educational", "Assessment_centre", "Ethnic",
  "Drinking", "Past_smoking", "Income", "BMI",
  "CAD", "Diabetes", "Hypertension"
)

stop_with_missing_columns(df, unique(c(EXPOSURE_VARIABLE, "age", factor_vars, event_vars, time_vars)))

df[event_vars] <- lapply(df[event_vars], function(x) suppressWarnings(as.integer(x)))
df[time_vars] <- lapply(df[time_vars], function(x) suppressWarnings(as.numeric(x)))
df <- create_composite_outcome(df, event_vars, time_vars)

df[factor_vars] <- lapply(df[factor_vars], factor)
df$age <- suppressWarnings(as.numeric(df$age))
df$zBAG <- standardize_numeric(df[[EXPOSURE_VARIABLE]], EXPOSURE_VARIABLE)

# ------------------------------------------------------------------------------
# Model specifications (Supplementary Table 2)
# ------------------------------------------------------------------------------

models <- list(
  "Model 1" = c("zBAG", "age", "Sex", "Ethnic", "Educational", "Assessment_centre"),
  "Model 2" = c("zBAG", "age", "Sex", "Ethnic", "Educational", "Assessment_centre",
                "Past_smoking", "Drinking", "Income", "BMI"),
  "Model 3" = c("zBAG", "age", "Sex", "Ethnic", "Educational", "Assessment_centre",
                "Past_smoking", "Drinking", "Income", "BMI",
                "CAD", "Diabetes", "Hypertension")
)

outcomes <- data.frame(
  Outcome = c("Stroke", "Dementia", "Parkinson's disease", "Depression",
              "Anxiety", "Sleep disorders", "Neuropsychiatric disorders"),
  Event = c(event_vars, "all_disorder"),
  Time = c(time_vars, "all_disorder_time"),
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------------------------
# Fit Cox models
# ------------------------------------------------------------------------------

results_list <- list()
for (i in seq_len(nrow(outcomes))) {
  out_name <- outcomes$Outcome[i]
  ev_var <- outcomes$Event[i]
  tm_var <- outcomes$Time[i]

  for (m_name in names(models)) {
    covs <- models[[m_name]]
    keep <- complete.cases(df[, c(ev_var, tm_var, covs), drop = FALSE])
    d_sub <- df[keep, , drop = FALSE]
    d_sub <- d_sub[d_sub[[tm_var]] >= 0, , drop = FALSE]

    fml <- as.formula(paste0("Surv(", tm_var, ", ", ev_var, ") ~ ", paste(covs, collapse = " + ")))
    fit_obj <- fit_cox_safe(fml, d_sub)
    sm <- summary(fit_obj$fit)
    row_i <- match("zBAG", rownames(sm$coefficients))
    ph <- safe_ph_test(fit_obj$fit, "zBAG")

    hr <- sm$conf.int[row_i, "exp(coef)"]
    lo <- sm$conf.int[row_i, "lower .95"]
    hi <- sm$conf.int[row_i, "upper .95"]
    pv <- sm$coefficients[row_i, "Pr(>|z|)"]

    results_list[[length(results_list) + 1]] <- data.frame(
      Outcome = out_name,
      Model = m_name,
      N = fit_obj$fit$n,
      Events = fit_obj$fit$nevent,
      HR = hr,
      CI_lower = lo,
      CI_upper = hi,
      HR_95_CI = sprintf("%.2f (%.2f-%.2f)", hr, lo, hi),
      P_value = pv,
      P_formatted = format_p(pv),
      PH_p_exposure = unname(ph["PH_p_exposure"]),
      PH_p_global = unname(ph["PH_p_global"]),
      Warning = fit_obj$warnings,
      stringsAsFactors = FALSE
    )
  }
}

results <- do.call(rbind, results_list)
write.csv(results, file.path(OUTPUT_DIR, "primary_cox_results_models1_to_3.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(OUTPUT_DIR, "R_sessionInfo.txt"))

print(results[, c("Outcome", "Model", "N", "Events", "HR_95_CI", "P_formatted")], row.names = FALSE)
