atlas_eras <- function(first_year, last_year) {
  start <- seq.int(first_year, last_year, by = 5L)
  end <- pmin(start + 4L, last_year)
  data.table::data.table(era_start = start, era_end = end,
                         era = ifelse(start == end, as.character(start), paste0(start, "\u2013", end)))
}

atlas_era_start <- function(year, first_year) {
  first_year + 5L * ((year - first_year) %/% 5L)
}

atlas_annual_collaboration <- function(frame, yearly, first_year, last_year) {
  years <- seq.int(first_year, last_year)
  complete5 <- frame$history_complete_w5 %in% 1L
  if (anyNA(frame$all_pairs_w5[complete5]) || anyNA(frame$open_triangle_w5[complete5]) ||
      any(frame$open_triangle_w5[complete5] > frame$all_pairs_w5[complete5])) {
    stop("Incomplete five-year inventor flags for the collaboration plate.", call. = FALSE)
  }
  state_counts <- frame[complete5, .(patents = .N), by = .(
    grant_year, state = figure_states[1L + all_pairs_w5 + (all_pairs_w5 - open_triangle_w5)]
  )]
  state_annual <- state_counts[data.table::CJ(grant_year = years, state = figure_states, sorted = FALSE),
                              on = c("grant_year", "state")]
  state_annual[is.na(patents), patents := 0L]
  state_annual[, denominator := sum(patents), by = grant_year]
  state_annual[, share := ifelse(denominator > 0L, patents / denominator, NA_real_)]

  rates <- data.table::melt(yearly, id.vars = c("grant_year", "denominator"),
                           variable.name = "flag", value.name = "open_patents", variable.factor = FALSE)
  rates[, window_years := as.integer(substring(flag, 2L))]
  window_annual <- rates[data.table::CJ(grant_year = years, window_years = figure_windows),
                         on = c("grant_year", "window_years")]
  window_annual[is.na(denominator), `:=`(denominator = 0L, open_patents = 0L)]
  window_annual <- window_annual[, .(
    grant_year, window_years, open_patents, denominator,
    rate_per_1000 = ifelse(denominator > 0L, 1000 * open_patents / denominator, NA_real_)
  )]
  list(state_annual = state_annual, window_annual = window_annual)
}

atlas_collaboration_tables <- function(frame, cells, eras, min_arm, first_year, last_year) {
  history <- figure_history_tables(frame)
  annual <- atlas_annual_collaboration(frame, history$annual, first_year, last_year)
  intersections <- history$intersections
  n_any <- intersections[membership > 0L, sum(patents)]
  intersections[, `:=`(denominator_any_open = n_any, plot_order_all = plot_order,
                        share_any_open = NA_real_, plot_order = NA_integer_)]
  intersections[membership > 0L, plot_order := seq_len(.N)]
  if (n_any) intersections[membership > 0L, share_any_open := patents / n_any]

  paths <- history$paths
  paths[, changed := state_w3 != state_w5 | state_w5 != state_w10]
  n_changed <- paths[changed == TRUE, sum(patents)]
  paths[, `:=`(denominator_changed = n_changed, share_changed = NA_real_)]
  if (n_changed) paths[changed == TRUE, share_changed := patents / n_changed]
  changed_paths <- paths[changed == TRUE & patents > 0L,
                         .(state_w3, state_w5, state_w10, patents,
                           denominator = denominator_changed, share = share_changed)]
  changed_margins <- data.table::rbindlist(lapply(figure_windows, function(window) {
    column <- paste0("state_w", window)
    counts <- changed_paths[, .(patents = sum(patents)), by = .(state = get(column))]
    counts <- counts[data.table::data.table(state = figure_states), on = "state"]
    counts[is.na(patents), patents := 0L]
    counts[, .(window_years = window, state, patents,
               denominator = n_changed, share = if (n_changed) patents / n_changed else NA_real_)]
  }))

  sections <- strsplit("ABCDEFGHY", "", fixed = TRUE)[[1L]]
  by_era <- cells[, .(n_patents = sum(n_patents), n_open = sum(n_open)), by = .(
    cpc_section = substr(primary_cpc, 1L, 1L), era_start = atlas_era_start(grant_year, first_year)
  )]
  if (any(!by_era$cpc_section %in% sections)) stop("Invalid CPC section in the figure sample.", call. = FALSE)
  grid <- data.table::CJ(cpc_section = sections, era_start = eras$era_start)
  grid <- eras[grid, on = "era_start"]
  era_heatmap <- by_era[grid, on = c("cpc_section", "era_start")]
  era_heatmap[is.na(n_patents), `:=`(n_patents = 0L, n_open = 0L)]
  era_heatmap[, `:=`(n_filled = n_patents - n_open, plotted = n_patents >= min_arm,
                      open_rate = ifelse(n_patents > 0L, n_open / n_patents, NA_real_))]
  data.table::setcolorder(era_heatmap, c("cpc_section", "era", "era_start", "era_end",
                                         "n_patents", "n_open", "n_filled", "open_rate", "plotted"))
  simplex <- data.table::data.table(state = c("missing_edge", "open", "filled"),
                                    edge_ab = c(0L, 1L, 1L), edge_ac = 1L, edge_bc = 1L,
                                    face_abc = c(0L, 0L, 1L))
  list(simplex = simplex, state_annual = annual$state_annual, window_annual = annual$window_annual,
       intersections = intersections, paths = paths, margins = history$margins,
       changed_paths = changed_paths, changed_margins = changed_margins, era_heatmap = era_heatmap,
       n_complete_all = history$n_complete, n_any_open = n_any,
       n_state_changes = n_changed, min_arm = min_arm)
}

atlas_hurdle <- function(era, eras, min_arm) {
  states <- c("open", "filled")
  summarize <- function(counts) {
    counts[is.na(n_patents), `:=`(n_patents = 0L, n_zero = 0L)]
    counts[, n_positive := n_patents - n_zero]
    counts[, `:=`(share_zero = ifelse(n_patents > 0L, n_zero / n_patents, NA_real_),
                  share_positive = ifelse(n_patents > 0L, n_positive / n_patents, NA_real_))]
    counts
  }
  overall <- era[, .(n_patents = sum(n_patents), n_zero = sum(n_zero)), by = state]
  overall <- summarize(overall[data.table::data.table(state = states), on = "state"])
  grid <- data.table::CJ(era_start = eras$era_start, state = states, sorted = FALSE)
  era <- summarize(era[eras[grid, on = "era_start"], on = c("era_start", "state")])
  era[, plotted := all(n_patents >= min_arm), by = era_start]
  data.table::setcolorder(era, c("era", "era_start", "era_end", "state", "n_patents", "n_zero",
                                  "n_positive", "share_zero", "share_positive", "plotted"))
  list(hurdle = overall, hurdle_era = era)
}

atlas_positive_tables <- function(positive) {
  states <- c("open", "filled")
  probabilities <- c(0.10, 0.25, 0.50, 0.75, 0.90)
  ccdf <- vector("list", length(states))
  quantiles <- vector("list", length(states))
  for (i in seq_along(states)) {
    group <- states[[i]]
    values <- positive[open_triangle_w5 == as.integer(group == "open"), new_cpc_pair_share]
    count <- length(values)
    # Preserve every observed threshold, including its ties, and both plotting boundaries.
    if (count) {
      distinct <- rle(sort(values))
      thresholds <- distinct$values
      above <- rev(cumsum(rev(distinct$lengths)))
      if (tail(thresholds, 1L) < 1) {
        thresholds <- c(thresholds, 1)
        above <- c(above, 0L)
      }
      threshold <- c(0, thresholds)
      n_at_or_above <- c(count, above)
      q <- as.numeric(quantile(values, probabilities, type = 7L, names = FALSE))
    } else {
      threshold <- c(0, 1)
      n_at_or_above <- c(0L, 0L)
      q <- rep(NA_real_, length(probabilities))
    }
    ccdf[[i]] <- data.table::data.table(state = group, threshold = threshold,
                                       n_at_or_above = n_at_or_above, n_positive = count,
                                       ccdf = if (count) n_at_or_above / count else NA_real_)
    quantiles[[i]] <- data.table::data.table(state = group, n_positive = count,
                                            probability = probabilities, quantile = q)
  }
  list(positive_ccdf = data.table::rbindlist(ccdf), positive_quantiles = data.table::rbindlist(quantiles))
}

atlas_positive_breadth <- function(positive) {
  bands <- c("2-3", "4-5", "6-9", "10+")
  groups <- data.table::CJ(breadth_order = seq_along(bands), state = c("open", "filled"), sorted = FALSE)
  groups[, cpc_breadth := bands[breadth_order]]
  ranges <- positive[, {
    spans <- quantile(new_cpc_pair_share, c(0.25, 0.50, 0.75), type = 7L, names = FALSE)
    .(n_positive = .N, q25 = spans[1L], median = spans[2L], q75 = spans[3L])
  }, by = .(breadth_order = findInterval(cpc_count, c(2, 4, 6, 10)),
            state = c("filled", "open")[open_triangle_w5 + 1L])]
  ranges <- ranges[groups, on = c("breadth_order", "state")]
  ranges[is.na(n_positive), n_positive := 0L]
  data.table::setcolorder(ranges, c("cpc_breadth", "breadth_order", "state", "n_positive",
                                    "q25", "median", "q75"))
  ranges
}

atlas_balance <- function(supported) {
  codes <- c("pair_min_w5", "pair_mid_w5", "pair_max_w5", "recency_min_w5", "recency_mid_w5",
             "recency_max_w5", "experience_mean_w5", "experience_min_w5", "cpc_count")
  labels <- c("Weakest pair count", "Middle pair count", "Strongest pair count", "Most recent pair",
              "Middle pair recency", "Least recent pair", "Mean inventor experience",
              "Minimum inventor experience", "CPC subclass count")
  use_log <- c(1L, 2L, 3L, 7L, 8L)
  open <- supported$open_triangle_w5 == 1L
  data.table::rbindlist(lapply(seq_along(codes), function(i) {
    values <- supported[[codes[[i]]]]
    scale <- if (i %in% use_log) "log1p" else "original"
    if (scale == "log1p") values <- log1p(values)
    open_values <- values[open]
    filled_values <- values[!open]
    mean_open <- mean(open_values)
    mean_filled <- mean(filled_values)
    sd_open <- sd(open_values)
    sd_filled <- sd(filled_values)
    diff <- mean_open - mean_filled
    pooled <- sqrt((sd_open^2 + sd_filled^2) / 2)
    smd <- if (is.finite(pooled) && pooled > 0) diff / pooled else if (isTRUE(pooled == 0 && diff == 0)) 0 else NA_real_
    data.table::data.table(variable = codes[[i]], label = labels[[i]], scale = scale,
                           n_open = length(open_values), n_filled = length(filled_values),
                           mean_open = mean_open, mean_filled = mean_filled,
                           sd_open = sd_open, sd_filled = sd_filled, smd = smd)
  }))
}

atlas_novelty_tables <- function(supported, eras, first_year, min_arm) {
  share <- supported$new_cpc_pair_share
  if (any(!is.finite(share) | share < 0 | share > 1)) {
    stop("Invalid patent novelty share for the figure.", call. = FALSE)
  }
  era <- supported[, .(n_patents = .N, n_zero = sum(new_cpc_pair_share == 0)), by = .(
    era_start = atlas_era_start(grant_year, first_year), open_triangle_w5
  )]
  era[, state := c("filled", "open")[open_triangle_w5 + 1L]]
  era[, open_triangle_w5 := NULL]
  positive <- supported[share > 0, .(open_triangle_w5, new_cpc_pair_share, cpc_count)]
  hex <- figure_hexagons(supported)
  hex$table[, state_support := data.table::fifelse(n_open == 0L, "filled_only",
                                                   data.table::fifelse(n_filled == 0L, "open_only", "both"))]
  c(atlas_hurdle(era, eras, min_arm), atlas_positive_tables(positive),
    list(positive_breadth = atlas_positive_breadth(positive),
         hex_overlap = hex$table, hex_extent = hex$extent, hex_step = hex$step,
         balance = atlas_balance(supported), n = nrow(supported), min_arm = min_arm))
}

atlas_regression_tables <- function(cells, stats, tables_dir, min_arm) {
  coefficients <- data.table::fread(file.path(tables_dir, "coefficients.csv"))
  estimates <- coefficients[term == "open_triangle"]
  estimates[, primary := figure_flag(primary) == 1L]
  primary <- estimates[model == "B2" & primary == TRUE & unit == "share"]
  n <- sum(cells$n_patents)
  if (nrow(primary) != 1L || !isTRUE(primary$nobs == n)) {
    stop("The B2 coefficient table differs from the figure sample. Refit before plotting.", call. = FALSE)
  }
  by_cell <- data.table::copy(cells)
  by_cell[, n_filled := n_patents - n_open]
  by_cell[, smaller_arm := pmin(n_open, n_filled)]
  thresholds <- sort(unique(c(1L, 3L, 5L, 10L, 20L, 50L, min_arm)))
  support <- data.table::rbindlist(lapply(thresholds, function(m) {
    keep <- by_cell[smaller_arm >= m]
    data.table::data.table(min_patents_each_state = m, n_cells = nrow(keep), n_patents = sum(keep$n_patents),
                           n_open = sum(keep$n_open), n_filled = sum(keep$n_filled))
  }))
  totals <- by_cell[, .(n_cells = .N, n_patents = sum(n_patents), n_open = sum(n_open),
                        n_filled = sum(n_filled))]
  losses <- by_cell[, .(n_cells = .N, n_patents = sum(n_patents), n_open = sum(n_open),
                        n_filled = sum(n_filled)), by = .(min_patents_each_state = smaller_arm + 1L)]
  data.table::setorder(losses, min_patents_each_state)
  losses <- data.table::rbindlist(list(
    data.table::data.table(min_patents_each_state = 1L, n_cells = 0L, n_patents = 0L,
                           n_open = 0L, n_filled = 0L), losses))
  columns <- names(totals)
  curve <- data.table::copy(losses)
  curve[, (columns) := Map(function(total, lost) total - cumsum(lost), totals, .SD),
        .SDcols = columns]
  for (table in list(support, curve)) {
    table[, `:=`(cell_denominator = totals$n_cells, patent_denominator = totals$n_patents,
                   open_denominator = totals$n_open, filled_denominator = totals$n_filled)]
    table[, `:=`(share_cells = n_cells / cell_denominator, share_patents = n_patents / patent_denominator,
                   share_open = n_open / open_denominator, share_filled = n_filled / filled_denominator)]
  }
  field <- by_cell[, .(nobs = sum(n_patents), n_open = sum(n_open), n_filled = sum(n_filled), n_cells = .N),
                   by = .(cpc_section = substr(primary_cpc, 1L, 1L))]
  data.table::setorder(field, cpc_section)
  density <- by_cell[, .(n_cells = .N), by = .(
    log2_open_bin = floor(log2(n_open)), log2_filled_bin = floor(log2(n_filled)))]
  density[, `:=`(open_min = 2^log2_open_bin, open_max = 2^(log2_open_bin + 1L) - 1L,
                 filled_min = 2^log2_filled_bin, filled_max = 2^(log2_filled_bin + 1L) - 1L,
                 cell_denominator = nrow(by_cell))]
  data.table::setorder(density, log2_open_bin, log2_filled_bin)
  list(estimates = estimates, model_stats = stats, threshold_support = support, threshold_curve = curve,
       field_support = field, cell_density = density, n = n, min_arm = min_arm)
}

prepare_atlas_data <- function(input_dir, tables_dir, min_arm = 10L,
                               figure_data_dir = file.path(tables_dir, "figure_data"),
                               first_year = 1976L, last_year = 2025L) {
  sample <- read_figure_sample(input_dir, tables_dir, min_arm, first_year, last_year)
  eras <- atlas_eras(first_year, last_year)
  collaboration <- atlas_collaboration_tables(sample$frame, sample$cells, eras, min_arm, first_year, last_year)
  sample$frame <- NULL
  novelty <- atlas_novelty_tables(sample$supported, eras, first_year, min_arm)
  regression <- atlas_regression_tables(sample$cells, sample$stats, tables_dir, min_arm)
  highorder <- atlas_highorder_tables(sample$supported, eras, first_year, min_arm)
  named_tables <- list(
    figure_1_simplex_states = collaboration$simplex,
    figure_1_annual_network_states = collaboration$state_annual,
    figure_1_annual_open_rates = collaboration$window_annual,
    figure_1_open_intersections = collaboration$intersections,
    figure_1_state_paths = collaboration$paths,
    figure_1_state_margins = collaboration$margins,
    figure_1_changed_paths = collaboration$changed_paths,
    figure_1_changed_margins = collaboration$changed_margins,
    figure_1_era_heatmap = collaboration$era_heatmap,
    figure_2_novelty_hurdle = novelty$hurdle,
    figure_2_novelty_hurdle_era = novelty$hurdle_era,
    figure_2_positive_ccdf = novelty$positive_ccdf,
    figure_2_positive_quantiles = novelty$positive_quantiles,
    figure_2_positive_breadth = novelty$positive_breadth,
    figure_2_hex_overlap = novelty$hex_overlap,
    figure_2_covariate_balance = novelty$balance,
    figure_3_regression_estimates = regression$estimates,
    figure_3_model_sample_sizes = regression$model_stats,
    figure_3_threshold_support = regression$threshold_support,
    figure_3_threshold_curve = regression$threshold_curve,
    figure_3_field_support = regression$field_support,
    figure_3_cell_density = regression$cell_density,
    figure_4_face_ecdf = highorder$ecdf,
    figure_4_residual_ternary = highorder$ternary,
    figure_4_face_recency = highorder$recency,
    figure_4_face_dependence = highorder$heatmap,
    figure_4_novelty_incidence = highorder$incidence,
    figure_4_novelty_by_weak = highorder$novelty_by_weak,
    figure_4_q_by_era = highorder$q_era,
    figure_4_residual_denominators = highorder$residual_denominators
  )
  dir.create(figure_data_dir, recursive = TRUE, showWarnings = FALSE)
  for (name in names(named_tables)) {
    data.table::fwrite(named_tables[[name]], file.path(figure_data_dir, paste0(name, ".csv")),
                      na = "", encoding = "UTF-8")
  }
  list(collaboration = collaboration, novelty = novelty, regression = regression, highorder = highorder)
}
