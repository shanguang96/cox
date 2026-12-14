# ==============================================================================
# Competing-Risk Sensitivity Analysis (Fine-Gray Subdistribution Hazard Model)
# Manuscript: Associations of brain age gap with incident neurological and
#             psychiatric disorders: a large prospective cohort study
# Corresponding output: Supplementary Table 5
#
# Usage:
#   Rscript sensitivity_competing_risk.R [input_csv] [output_dir]
# ==============================================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(cmprsk)
})

args <- commandArgs(trailingOnly = TRUE)
DATA_PATH <- if (length(args) >= 1) args[1] else "data/ukb_analysis_dataset.csv"
OUTPUT_DIR <- if (length(args) >= 2) args[2] else "outputs/competing_risk"
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(DATA_PATH)) stop("Input data file not found: ", DATA_PATH, call. = FALSE)
df <- read.csv(DATA_PATH, check.names = FALSE, stringsAsFactors = FALSE)

event_vars <- c(
  stroke = "stroke", dementia = "dementia", pd = "pd",
  depression = "depression", anxiety = "anxiety_episode",
  sleep = "sleep_disorders"
)
time_vars <- c(
  stroke = "stroke_time", dementia = "dementia_time", pd = "pd_time",
  depression = "depression_time", anxiety = "anxiety_episode_time",
  sleep = "sleep_disorders_time"
)
factor_vars <- c(
  "Sex", "Educational", "Assessment_centre", "Ethnic", "Drinking",
  "Past_smoking", "Income", "BMI", "CAD", "Diabetes", "Hypertension"
)
model_vars <- c("zBAG", "age", factor_vars)

required_vars <- unique(c("BAG", "age", "death", "death_time", unname(event_vars), unname(time_vars), factor_vars))
missing_vars <- setdiff(required_vars, names(df))
if (length(missing_vars) > 0) stop("Missing required columns: ", paste(missing_vars, collapse = ", "), call. = FALSE)

df$BAG <- suppressWarnings(as.numeric(df$BAG))
df$age <- suppressWarnings(as.numeric(df$age))
df$zBAG <- as.numeric(scale(df$BAG))

for (v in factor_vars) {
  lev <- sort(unique(df[[v]][!is.na(df[[v]])]))
  df[[v]] <- factor(df[[v]], levels = lev)
}

# Composite neuropsychiatric outcome
event_matrix <- as.matrix(df[unname(event_vars)])
time_matrix <- as.matrix(df[unname(time_vars)])
all_missing <- rowSums(!is.na(event_matrix)) == 0
df$all_disorder <- as.integer(rowSums(event_matrix == 1, na.rm = TRUE) > 0)
df$all_disorder[all_missing] <- NA_integer_

event_time_matrix <- time_matrix
event_time_matrix[event_matrix != 1 | is.na(event_matrix)] <- Inf
earliest_event_time <- apply(event_time_matrix, 1, min, na.rm = TRUE)

censor_time_matrix <- time_matrix
censor_time_matrix[is.na(censor_time_matrix)] <- Inf
earliest_censor_time <- apply(censor_time_matrix, 1, min, na.rm = TRUE)

df$all_disorder_time <- ifelse(df$all_disorder == 1, earliest_event_time, earliest_censor_time)
df$all_disorder_time[!is.finite(df$all_disorder_time)] <- NA_real_

outcomes <- data.frame(
  Outcome = c("Stroke", "Dementia", "Parkinson's disease", "Depression",
              "Anxiety", "Sleep disorders", "Neuropsychiatric disorder"),
  Event = c(unname(event_vars), "all_disorder"),
  Time = c(unname(time_vars), "all_disorder_time"),
  stringsAsFactors = FALSE
)

model_formula <- as.formula(paste("~", paste(model_vars, collapse = " + ")))
format_p <- function(p) ifelse(is.na(p), NA_character_, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

run_fine_gray <- function(outcome_name, event_var, time_var) {
  keep <- complete.cases(df[, c(event_var, time_var, "death", "death_time", model_vars), drop = FALSE])
  d <- df[keep, , drop = FALSE]

  disease_event <- as.integer(d[[event_var]] == 1)
  disease_time <- as.numeric(d[[time_var]])
  death_event <- as.integer(d$death == 1)
  death_time <- as.numeric(d$death_time)

  ftime <- pmin(disease_time, death_time)
  status <- ifelse(
    disease_event == 1 & disease_time <= death_time, 1L,
    ifelse(death_event == 1 & death_time <= disease_time, 2L, 0L)
  )

  valid <- is.finite(ftime) & ftime >= 0 & !is.na(status)
  d <- d[valid, , drop = FALSE]
  ftime <- ftime[valid]
  status <- status[valid]

  x <- model.matrix(model_formula, data = d)
  x <- x[, colnames(x) != "(Intercept)", drop = FALSE]

  fit <- cmprsk::crr(ftime = ftime, fstatus = status, cov1 = x, failcode = 1, cencode = 0, maxiter = 100, gtol = 1e-6)
  j <- match("zBAG", names(fit$coef))
  beta <- fit$coef[j]
  se <- sqrt(fit$var[j, j])
  shr <- exp(beta)
  lo <- exp(beta - 1.96 * se)
  hi <- exp(beta + 1.96 * se)
  pv <- 2 * pnorm(-abs(beta / se))

  data.frame(
    Outcome = outcome_name,
    N = nrow(d),
    Events = sum(status == 1),
    Death_competing = sum(status == 2),
    sHR = shr,
    CI_lower = lo,
    CI_upper = hi,
    sHR_95_CI = sprintf("%.2f (%.2f-%.2f)", shr, lo, hi),
    P_value = pv,
    P_formatted = format_p(pv),
    stringsAsFactors = FALSE
  )
}

results <- do.call(rbind, lapply(seq_len(nrow(outcomes)), function(i) {
  run_fine_gray(outcomes$Outcome[i], outcomes$Event[i], outcomes$Time[i])
}))

write.csv(results, file.path(OUTPUT_DIR, "supplementary_table_S5_competing_risk.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(OUTPUT_DIR, "R_sessionInfo.txt"))
print(results[, c("Outcome", "N", "Events", "Death_competing", "sHR_95_CI", "P_formatted")], row.names = FALSE)
