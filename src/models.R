#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript src/models.R INPUT_DIR TABLES_DIR R_THREADS", call. = FALSE)
}
input_dir <- args[[1L]]
tables_dir <- args[[2L]]
threads <- suppressWarnings(as.integer(args[[3L]]))
if (is.na(threads) || threads < 1L) stop("R_THREADS must be positive.", call. = FALSE)
for (package in c("fixest", "data.table")) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop(sprintf("Install the '%s' R package before estimation.", package), call. = FALSE)
  }
}
suppressPackageStartupMessages(library(data.table))
setDTthreads(threads)
fixest::setFixest_nthreads(threads)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

outcome_share <- "new_cpc_pair_share"
main_fe <- "field_year + cpc_count"
strength_terms <- c("log1p(pair_min)", "log1p(pair_mid)", "log1p(pair_max)")
adjusted_terms <- c(strength_terms, "recency_min", "recency_mid", "recency_max",
                    "log1p(experience_mean)", "log1p(experience_min)")
adjustment_vars <- c("pair_min", "pair_mid", "pair_max", "recency_min", "recency_mid",
                     "recency_max", "experience_mean", "experience_min")
flag_vars <- c("history_complete", "all_pairs", "open_triangle")
window_vars <- c(flag_vars, "triple_count", adjustment_vars)
source_vars <- c("patent_id", "grant_year", "primary_cpc", "cpc_count", outcome_share,
                 "any_new_cpc_pair", "num_claims", "team_key", "first_inventor")

flag <- function(x) {
  if (is.logical(x)) return(as.integer(x))
  if (is.integer(x) && all(is.na(x) | x == 0L | x == 1L)) return(x)
  value <- tolower(trimws(as.character(x)))
  tag <- match(value, c("0", "false", "f", "1", "true", "t"))
  if (any(is.na(tag) & !is.na(value) & nzchar(value))) {
    stop("Invalid boolean value in analysis data.", call. = FALSE)
  }
  as.integer(tag >= 4L)
}

read_input <- function(file, windows) {
  path <- file.path(input_dir, file)
  if (!file.exists(path)) stop(sprintf("Input absent: %s", file), call. = FALSE)
  required <- c(source_vars, unlist(lapply(windows, function(w) paste0(window_vars, "_w", w))))
  header <- names(fread(path, nrows = 0L, check.names = FALSE))
  missing <- setdiff(required, header)
  if (length(missing)) {
    stop(sprintf("%s lacks columns: %s", file, paste(missing, collapse = ", ")), call. = FALSE)
  }
  data <- fread(path, select = required, na.strings = c("", "NA"), showProgress = FALSE,
                colClasses = list(character = c("patent_id", "team_key", "first_inventor")))
  if (anyDuplicated(data$patent_id) || anyNA(data$patent_id)) {
    stop(sprintf("%s must have one nonmissing patent_id per row.", file), call. = FALSE)
  }
  year <- data$grant_year
  if (length(year) && (!is.numeric(year) || anyNA(year) ||
      any(year < 1976L | year > 2025L | year != floor(year)))) {
    stop(sprintf("%s must contain integer grant years from 1976 through 2025.", file),
         call. = FALSE)
  }
  if (any(data[[outcome_share]] < 0 | data[[outcome_share]] > 1, na.rm = TRUE)) {
    stop(sprintf("%s has technical novelty shares outside [0, 1].", file), call. = FALSE)
  }
  data[, any_new_cpc_pair := flag(any_new_cpc_pair)]
  data
}

prepare_window <- function(data, window) {
  decoded <- lapply(paste0(flag_vars, "_w", window), function(name) flag(data[[name]]))
  use <- which(decoded[[1L]] == 1L & decoded[[2L]] == 1L)
  controls <- c("triple_count", adjustment_vars)
  versioned <- paste0(controls, "_w", window)
  columns <- c(setdiff(source_vars, "patent_id"), versioned)
  panel <- data[use, ..columns]
  setnames(panel, versioned, controls)
  panel[, open_triangle := decoded[[3L]][use]]
  if (panel[, any(open_triangle != (triple_count == 0), na.rm = TRUE)]) {
    stop("The open triangle flag and the triple count disagree.", call. = FALSE)
  }
  needed <- c("primary_cpc", "cpc_count", "open_triangle", controls)
  complete <- complete.cases(panel[, ..needed]) & panel$cpc_count >= 2L & nzchar(panel$primary_cpc)
  panel <- panel[which(complete)]
  panel[, invalid_controls := pair_min < 1 | pair_min > pair_mid | pair_mid > pair_max |
          recency_min < 1 | recency_min > recency_mid | recency_mid > recency_max |
          recency_max > window | experience_min < 0 | experience_min > experience_mean |
          triple_count < 0]
  panel[, field_year := paste(primary_cpc, grant_year, sep = "/")]
  panel
}

keep_overlap <- function(sample, by) {
  if (!nrow(sample)) return(sample)
  support <- sample[, .(n = .N, n_open = sum(open_triangle)), by = by]
  both <- support$n_open > 0L & support$n_open < support$n
  if (all(both)) return(sample)
  rows <- sample[support[both, ..by], on = by, which = TRUE, nomatch = 0L]
  # Restore the original row order after the group join.
  sample[sort.int(rows, method = "radix")]
}

make_sample <- function(panel, outcome, cluster = "team_key", overlap = "field_year") {
  key <- panel[[cluster]]
  has_cluster <- !is.na(key) & nzchar(key)
  if (outcome == "log1p_claims") {
    claims <- panel$num_claims
    sample <- panel[which(has_cluster & !is.na(claims) & claims >= 0)]
    sample[, log1p_claims := log1p(as.numeric(num_claims))]
  } else {
    sample <- panel[which(has_cluster & !is.na(panel[[outcome]]))]
  }
  if (any(sample$invalid_controls)) {
    stop("Out-of-order or out-of-range inventor simplex inputs.", call. = FALSE)
  }
  keep_overlap(sample, overlap)
}

exact_strength_sample <- function(main) {
  keys <- c("field_year", "pair_min", "pair_mid", "pair_max")
  sample <- keep_overlap(main, keys)
  sample[, strength_stratum := paste(field_year, pair_min, pair_mid, pair_max, sep = "/")]
  sample
}

sample_counts <- function(sample, cluster) {
  n_open <- sum(sample$open_triangle)
  list(nobs = nrow(sample), n_clusters = uniqueN(sample[[cluster]]), n_open = n_open,
       n_filled = nrow(sample) - n_open, n_2025 = sum(sample$grant_year == 2025L))
}

fit_model <- function(model, label, sample, outcome = outcome_share, terms = adjusted_terms,
                      fixed_effects = main_fe, cluster = "team_key", primary = FALSE, unit = "share",
                      sizes = sample_counts(sample, cluster)) {
  counts <- as.data.table(c(list(model = model, label = label, outcome = outcome, status = "ok", message = ""), sizes))
  result <- list(stats = counts, coefficients = NULL)
  reason <- NULL
  if (sizes$n_clusters < 2L || sizes$n_open == 0L || sizes$n_filled == 0L) {
    reason <- "Fewer than two clusters or no open-vs-filled overlap."
  }
  if (is.null(reason)) {
    formula <- as.formula(paste(outcome, "~", paste(c("open_triangle", terms), collapse = " + "),
                                "|", fixed_effects))
    caught <- tryCatch({
      fit <- fixest::feols(formula, data = sample, vcov = reformulate(cluster), fixef.rm = "none",
                           notes = FALSE)
      if (!("open_triangle" %in% names(coef(fit)))) stop("Open triangle coefficient is unidentified.")
      if (nobs(fit) != nrow(sample)) stop("Unexpected observations dropped during estimation.")
      ct <- fixest::coeftable(fit)
      ci <- as.matrix(confint(fit, level = 0.95))[rownames(ct), , drop = FALSE]
      if (any(!is.finite(c(ct["open_triangle", ], ci["open_triangle", ])))) {
        stop("The open triangle coefficient or its inference is nonfinite.")
      }
      list(ct = ct, ci = ci)
    }, error = function(e) e)
    if (inherits(caught, "error")) {
      reason <- conditionMessage(caught)
    } else {
      ct <- caught$ct
      ci <- caught$ci
      result$coefficients <- data.table(
        model = model, label = label, outcome = outcome, term = rownames(ct),
        estimate = ct[, 1L], std_error = ct[, 2L], statistic = ct[, 3L], p_value = ct[, 4L],
        conf_low = ci[, 1L], conf_high = ci[, 2L], nobs = nrow(sample),
        primary = primary & rownames(ct) == "open_triangle", unit = unit
      )
    }
  }
  if (!is.null(reason)) counts[, `:=`(status = "skipped", message = reason, nobs = NA_integer_)]
  result
}

fit_optional <- function(model, label, build, outcome = outcome_share, ...) {
  tryCatch(fit_model(model, label, build(), outcome = outcome, ...), error = function(e) {
    list(coefficients = NULL,
         stats = data.table(model = model, label = label, outcome = outcome, status = "skipped",
                            message = conditionMessage(e)))
  })
}

data <- read_input("main.csv", c(3L, 5L, 10L))
five_year <- prepare_window(data, 5L)
main <- make_sample(five_year, outcome_share)
main_sizes <- sample_counts(main, "team_key")
models <- list(
  fit_model("B0", "Field-year and breadth fixed effects", main, terms = character(), sizes = main_sizes),
  fit_model("B1", "Add pair strength", main, terms = strength_terms, sizes = main_sizes),
  fit_model("B2", "Adjusted 5-year inventor history", main, primary = TRUE, sizes = main_sizes)
)

# Dropping a whole year and imposing exact pair strength each preserve within-field-year eligibility.
models <- c(models, list(
  fit_optional("N3", "3-year inventor history", function() make_sample(prepare_window(data, 3L), outcome_share)),
  fit_optional("N10", "10-year inventor history", function() make_sample(prepare_window(data, 10L), outcome_share)),
  fit_optional("Y24", "Exclude 2025 grants", function() main[grant_year <= 2024L]),
  fit_optional("EXACT", "Exact pair strength within field-year", function() exact_strength_sample(main),
               terms = setdiff(adjusted_terms, strength_terms), fixed_effects = "strength_stratum + cpc_count"),
  fit_optional("TEAMFE", "Add exact team fixed effects", function() {
    make_sample(five_year, outcome_share, overlap = "team_key")
  }, fixed_effects = paste(main_fe, "+ team_key")),
  fit_optional("C1", "Cluster by first inventor", function() {
    make_sample(five_year, outcome_share, cluster = "first_inventor")
  }, cluster = "first_inventor"),
  fit_optional("A1", "Any novel CPC pair", function() make_sample(five_year, "any_new_cpc_pair"),
               outcome = "any_new_cpc_pair", unit = "probability"),
  fit_optional("A2", "Log of granted claim count plus one", function() make_sample(five_year, "log1p_claims"),
               outcome = "log1p_claims", unit = "log1p_claims")
))
rm(data, five_year, main)

additional_inputs <- list(
  c("F5", "Inventor history before filing year", "prefiling.csv"),
  c("T5", "Alternative CPC pair history", "technology_5y.csv"),
  c("ISSUE", "CPC assignments at issue", "cpc_at_issue.csv"),
  c("CUR_MATCH", "Current CPC on matched at-issue sample", "current_on_issue_sample.csv"),
  c("CAP", "Larger historical team-size cap", "larger_team_cap.csv")
)
for (spec in additional_inputs) {
  models[[length(models) + 1L]] <- fit_optional(spec[[1L]], spec[[2L]], function() {
    make_sample(prepare_window(read_input(spec[[3L]], 5L), 5L), outcome_share)
  })
}

stats <- rbindlist(lapply(models, `[[`, "stats"), use.names = TRUE, fill = TRUE)
coefficients <- rbindlist(lapply(models, `[[`, "coefficients"), use.names = TRUE, fill = TRUE)
if (!ncol(coefficients)) {
  coefficients <- data.table(model = character(), label = character(), outcome = character(),
                             term = character(), estimate = numeric(), std_error = numeric(),
                             statistic = numeric(), p_value = numeric(), conf_low = numeric(),
                             conf_high = numeric(), nobs = integer(), primary = logical(), unit = character())
}
fwrite(stats, file.path(tables_dir, "model_stats.csv"), na = "")
fwrite(coefficients, file.path(tables_dir, "coefficients.csv"), na = "")
if (stats[model == "B2", status] != "ok") {
  stop(sprintf("Primary model could not be estimated: %s", stats[model == "B2", message]), call. = FALSE)
}
