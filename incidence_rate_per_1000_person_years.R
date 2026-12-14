# ==============================================================================
# Crude Incidence Rates per 1,000 Person-Years (Exact Poisson 95% CIs)
# Manuscript: Associations of brain age gap with incident neurological and
#             psychiatric disorders: a large prospective cohort study
# Corresponding output: Table 2
#
# Usage:
#   Rscript incidence_rate_per_1000_person_years.R [input_csv] [output_dir]
# ==============================================================================

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
DATA_PATH <- if (length(args) >= 1) args[1] else "data/ukb_analysis_dataset.csv"
OUTPUT_DIR <- if (length(args) >= 2) args[2] else "outputs/incidence"
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(DATA_PATH)) stop("Input data file not found: ", DATA_PATH, call. = FALSE)
df <- read.csv(DATA_PATH, check.names = FALSE, stringsAsFactors = FALSE)

event_vars <- c(
  Stroke = "stroke",
  Dementia = "dementia",
  "Parkinson's disease" = "pd",
  Depression = "depression",
  Anxiety = "anxiety_episode",
  "Sleep disorders" = "sleep_disorders"
)
time_vars <- c(
  Stroke = "stroke_time",
  Dementia = "dementia_time",
  "Parkinson's disease" = "pd_time",
  Depression = "depression_time",
  Anxiety = "anxiety_episode_time",
  "Sleep disorders" = "sleep_disorders_time"
)

required <- c(unname(event_vars), unname(time_vars), "Sex")
missing_cols <- setdiff(required, names(df))
if (length(missing_cols) > 0) stop("Missing required columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)

# Build composite neuropsychiatric outcome (earliest event time for cases; earliest censor time for non-cases)
event_matrix <- as.matrix(df[unname(event_vars)])
time_matrix <- as.matrix(df[unname(time_vars)])
all_missing <- rowSums(!is.na(event_matrix)) == 0
df$composite <- as.integer(rowSums(event_matrix == 1, na.rm = TRUE) > 0)
df$composite[all_missing] <- NA_integer_

event_time_matrix <- time_matrix
event_time_matrix[event_matrix != 1 | is.na(event_matrix)] <- Inf
earliest_event_time <- apply(event_time_matrix, 1, min, na.rm = TRUE)

censor_time_matrix <- time_matrix
censor_time_matrix[is.na(censor_time_matrix)] <- Inf
earliest_censor_time <- apply(censor_time_matrix, 1, min, na.rm = TRUE)

df$composite_time <- ifelse(df$composite == 1, earliest_event_time, earliest_censor_time)
df$composite_time[!is.finite(df$composite_time)] <- NA_real_

definitions <- data.frame(
  Outcome = c(names(event_vars), "Neuropsychiatric disorders"),
  Event = c(unname(event_vars), "composite"),
  Time = c(unname(time_vars), "composite_time"),
  stringsAsFactors = FALSE
)

summarize_rate <- function(d, outcome, event_var, time_var, group_label) {
  event <- suppressWarnings(as.integer(d[[event_var]]))
  time_days <- suppressWarnings(as.numeric(d[[time_var]]))
  keep <- !is.na(event) & !is.na(time_days) & time_days >= 0
  event <- event[keep]
  time_days <- time_days[keep]

  events <- sum(event == 1)
  person_years <- sum(time_days) / 365.25
  pt <- poisson.test(events, T = person_years)

  rate_1000 <- events / person_years * 1000
  ci_lo <- unname(pt$conf.int[1] * 1000)
  ci_hi <- unname(pt$conf.int[2] * 1000)

  data.frame(
    Outcome = outcome,
    Group = group_label,
    N = length(event),
    Events = events,
    Person_years = person_years,
    Rate_per_1000_person_years = rate_1000,
    CI_lower = ci_lo,
    CI_upper = ci_hi,
    Rate_95_CI = sprintf("%.2f (%.2f-%.2f)", rate_1000, ci_lo, ci_hi),
    stringsAsFactors = FALSE
  )
}

rows <- list()
for (i in seq_len(nrow(definitions))) {
  d_row <- definitions[i, ]
  rows[[length(rows) + 1]] <- summarize_rate(df, d_row$Outcome, d_row$Event, d_row$Time, "Total")
  rows[[length(rows) + 1]] <- summarize_rate(df[df$Sex == 0, ], d_row$Outcome, d_row$Event, d_row$Time, "Male")
  rows[[length(rows) + 1]] <- summarize_rate(df[df$Sex == 1, ], d_row$Outcome, d_row$Event, d_row$Time, "Female")
}

results <- do.call(rbind, rows)
write.csv(results, file.path(OUTPUT_DIR, "table2_incidence_per_1000_person_years.csv"), row.names = FALSE)
print(results[, c("Outcome", "Group", "N", "Events", "Person_years", "Rate_95_CI")], row.names = FALSE)
