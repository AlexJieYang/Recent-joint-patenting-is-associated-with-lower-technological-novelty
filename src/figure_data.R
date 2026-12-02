figure_windows <- c(3L, 5L, 10L)
figure_states <- c("missing_edge", "open", "filled")
figure_pair_bins <- c("1", "2", "3\u20134", "5\u20139", "\u226510")

figure_flag <- function(x) {
  if (is.logical(x)) return(as.integer(x))
  if (is.numeric(x) && all(is.na(x) | x == 0L | x == 1L)) return(as.integer(x))
  text <- tolower(trimws(as.character(x)))
  tags <- match(text, c("0", "false", "f", "1", "true", "t"))
  if (any(!is.na(text) & nzchar(text) & is.na(tags))) {
    stop("Invalid binary value in the figure input.", call. = FALSE)
  }
  as.integer(tags > 3L)
}

figure_main_sample <- function(frame, required, stats) {
  valid <- complete.cases(lapply(required, function(name) frame[[name]])) &
    frame$history_complete_w5 %in% 1L & frame$all_pairs_w5 %in% 1L &
    frame$cpc_count >= 2L & nzchar(frame$primary_cpc) & nzchar(frame$team_key)
  eligible_rows <- which(valid)
  eligible <- frame[eligible_rows, .(primary_cpc, grant_year, open_triangle_w5)]
  eligible[, row_id := eligible_rows]
  cells <- eligible[, .(n_patents = .N, n_open = sum(open_triangle_w5)),
                    by = .(primary_cpc, grant_year)]
  cells <- cells[n_open > 0L & n_open < n_patents]
  keep <- eligible[cells, row_id, on = c("primary_cpc", "grant_year"), nomatch = 0L]
  supported <- frame[keep]

  primary <- stats[model == "B2" & status == "ok"]
  n <- sum(cells$n_patents)
  n_open <- sum(cells$n_open)
  n_final <- cells[grant_year == 2025L, sum(n_patents)]
  observed <- c(n, n_open, n - n_open, n_final)
  if (nrow(primary) != 1L || !isTRUE(all(observed == unlist(primary[, .(nobs, n_open, n_filled, n_2025)])))) {
    stop("The figure sample differs from R model B2. Refit the models before plotting.", call. = FALSE)
  }
  if (!nrow(supported)) stop("The main figure has no B2 observations.", call. = FALSE)
  list(supported = supported, cells = cells)
}

figure_hexagons <- function(sample) {
  x <- log1p(sample$pair_min_w5)
  y <- log1p(sample$experience_mean_w5)
  limits <- c(range(x), range(y))
  if (any(!is.finite(limits))) stop("The hexagonal bin input must be finite.", call. = FALSE)
  x_pad <- max(0.06, (limits[[2L]] - limits[[1L]]) * 0.04)
  y_pad <- max(0.06, (limits[[4L]] - limits[[3L]]) * 0.04)
  extent <- limits + c(-x_pad, x_pad, -y_pad, y_pad)

  # Assign each point to the nearer of the integer and half-shifted lattices.
  nx <- 15L
  ny <- 9L
  padding <- 1e-9 * (extent[2L] - extent[1L])
  xmin <- extent[1L] - padding
  xmax <- extent[2L] + padding
  ymin <- extent[3L]
  sx <- (xmax - xmin) / nx
  sy <- (extent[4L] - ymin) / ny
  ix <- (x - xmin) / sx
  iy <- (y - ymin) / sy
  ix1 <- round(ix)
  iy1 <- round(iy)
  ix2 <- floor(ix)
  iy2 <- floor(iy)
  d1 <- (ix - ix1)^2 + 3 * (iy - iy1)^2
  d2 <- (ix - ix2 - 0.5)^2 + 3 * (iy - iy2 - 0.5)^2
  first <- d1 < d2
  if (any(first & (ix1 < 0L | ix1 > nx | iy1 < 0L | iy1 > ny)) ||
      any(!first & (ix2 < 0L | ix2 >= nx | iy2 < 0L | iy2 >= ny))) {
    stop("A figure observation is outside the hexagonal bins.", call. = FALSE)
  }
  n_first <- (nx + 1L) * (ny + 1L)
  bins <- ifelse(first, ix1 * (ny + 1L) + iy1 + 1L, n_first + ix2 * ny + iy2 + 1L)
  count <- tabulate(bins, nbins = n_first + nx * ny)
  open <- tabulate(bins[sample$open_triangle_w5 == 1L], nbins = length(count))
  keep <- which(count > 0L)
  cx <- c(rep(0:nx, each = ny + 1L), rep(seq_len(nx) - 0.5, each = ny)) * sx + xmin
  cy <- c(rep(0:ny, times = nx + 1L), rep(seq_len(ny) - 0.5, times = nx)) * sy + ymin
  hex <- data.table::data.table(
    center_log1p_pair_min = cx[keep], center_log1p_experience_mean = cy[keep],
    center_pair_min = expm1(cx[keep]), center_experience_mean = expm1(cy[keep]),
    n_open = open[keep], n_filled = count[keep] - open[keep], n_patents = count[keep],
    smaller_arm_n = pmin(open[keep], count[keep] - open[keep])
  )
  list(table = hex, extent = extent, step = c(sx, sy))
}

figure_history_tables <- function(frame) {
  complete_columns <- paste0("history_complete_w", figure_windows)
  complete <- Reduce(`&`, lapply(complete_columns, function(name) frame[[name]] %in% 1L))
  state <- lapply(figure_windows, function(window) {
    open <- frame[[paste0("open_triangle_w", window)]][complete]
    pairs <- frame[[paste0("all_pairs_w", window)]][complete]
    if (anyNA(open) || anyNA(pairs) || any(open > pairs)) {
      stop("Inconsistent flags in complete inventor history windows.", call. = FALSE)
    }
    pairs + (pairs - open)
  })
  if (any(state[[2L]] < state[[1L]] | state[[3L]] < state[[2L]])) {
    stop("Inconsistent network states across nested inventor history windows.", call. = FALSE)
  }
  years <- frame$grant_year[complete]
  n <- length(years)

  annual <- data.table::data.table(grant_year = years, w3 = state[[1L]],
                                   w5 = state[[2L]], w10 = state[[3L]])[
    , .(denominator = .N, w3 = sum(w3 == 1L), w5 = sum(w5 == 1L), w10 = sum(w10 == 1L)),
    by = grant_year
  ]

  counts <- data.table::CJ(w3 = 0:2, w5 = 0:2, w10 = 0:2)
  counts[, patents := tabulate(1L + 9L * state[[1L]] + 3L * state[[2L]] + state[[3L]], nbins = 27L)]
  intersections <- counts[, .(patents = sum(patents)), by = .(
    open_w3 = as.integer(w3 == 1L), open_w5 = as.integer(w5 == 1L), open_w10 = as.integer(w10 == 1L)
  )]
  intersections[, membership := open_w3 + open_w5 + open_w10]
  data.table::setorder(intersections, -patents, -membership, -open_w3, -open_w5, -open_w10)
  intersections[, plot_order := seq_len(.N)]

  paths <- counts[, .(state_w3 = figure_states[w3 + 1L], state_w5 = figure_states[w5 + 1L],
                       state_w10 = figure_states[w10 + 1L], patents)]
  margins <- data.table::rbindlist(lapply(figure_windows, function(window) {
    by_window <- counts[, .(patents = sum(patents)), by = .(code = get(paste0("w", window)))]
    by_window[, .(window_years = window, state = figure_states[code + 1L], patents)]
  }))
  for (table in list(intersections, paths, margins)) {
    table[, `:=`(denominator = n, share = if (n) patents / n else NA_real_)]
  }
  list(intersections = intersections, paths = paths, margins = margins, annual = annual,
       n_complete = n)
}

read_figure_sample <- function(input_dir, tables_dir, min_arm, first_year, last_year) {
  if (length(min_arm) != 1L || !is.numeric(min_arm) || !is.finite(min_arm) ||
      min_arm < 1L || min_arm != floor(min_arm)) {
    stop("The figure minimum group size must be a positive integer.", call. = FALSE)
  }
  years <- c(first_year, last_year)
  if (length(years) != 2L || !is.numeric(years) || anyNA(years) ||
      any(years < 1976L | years > 2025L | years != floor(years)) || first_year > last_year) {
    stop("Choose an ordered figure year range within 1976 through 2025.", call. = FALSE)
  }
  required <- c("grant_year", "primary_cpc", "cpc_count", "new_cpc_pair_share", "team_key",
                "pair_min_w5", "pair_mid_w5", "pair_max_w5", "triple_count_w5",
                "recency_min_w5", "recency_mid_w5", "recency_max_w5",
                "experience_mean_w5", "experience_min_w5", "open_triangle_w5")
  flags <- as.vector(outer(c("history_complete_w", "all_pairs_w", "open_triangle_w"),
                          figure_windows, paste0))
  selected <- union(required, flags)
  path <- file.path(input_dir, "main.csv")
  if (!file.exists(path) || !all(file.exists(file.path(tables_dir, c("model_stats.csv", "coefficients.csv"))))) {
    stop("Run data preparation and the R models before plotting.", call. = FALSE)
  }
  header <- names(data.table::fread(path, nrows = 0L))
  missing <- setdiff(selected, header)
  if (length(missing)) {
    stop(sprintf("main.csv lacks figure columns: %s", paste(missing, collapse = ", ")), call. = FALSE)
  }
  frame <- data.table::fread(path, select = selected, na.strings = c("", "NA"), showProgress = FALSE,
                             colClasses = list(character = c("team_key", "primary_cpc")))
  year <- frame$grant_year
  if (!is.numeric(year) || anyNA(year) || any(year < first_year | year > last_year | year != floor(year))) {
    stop("The figure input contains grant years outside the study period.", call. = FALSE)
  }
  for (name in flags) data.table::set(frame, j = name, value = figure_flag(frame[[name]]))
  stats <- data.table::fread(file.path(tables_dir, "model_stats.csv"))
  sample <- figure_main_sample(frame, required, stats)
  history_columns <- c("grant_year", flags)
  c(list(frame = frame[, ..history_columns], stats = stats), sample)
}
