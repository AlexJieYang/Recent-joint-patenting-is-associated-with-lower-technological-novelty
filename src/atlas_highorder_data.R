highorder_q_bands <- c("(0, .25]", "(.25, .50]", "(.50, .75]", "(.75, 1)", "1")

highorder_q_index <- function(triples, weak) {
  data.table::fcase(
    triples == weak, 5L,
    4 * triples <= weak, 1L,
    2 * triples <= weak, 2L,
    4 * triples <= 3 * weak, 3L,
    default = 4L
  )
}

highorder_ecdf <- function(filled) {
  data.table::rbindlist(lapply(c("q", "r"), function(name) {
    counts <- filled[, .(n_patents = .N), by = .(value = get(name))]
    data.table::setorder(counts, value)
    if (nrow(counts)) {
      counts <- data.table::rbindlist(list(data.table::data.table(value = 0, n_patents = 0L), counts))
      if (tail(counts$value, 1L) < 1) {
        counts <- data.table::rbindlist(list(counts, data.table::data.table(value = 1, n_patents = 0L)))
      }
    }
    n <- nrow(filled)
    counts[, .(metric = name, value, n_patents, cumulative_n = cumsum(n_patents),
               denominator = n, cdf = if (n) cumsum(n_patents) / n else NA_real_)]
  }))
}

highorder_residual_density <- function(filled, resolution = 30L) {
  pairs <- as.matrix(filled[, .(pair_min_w5, pair_mid_w5, pair_max_w5)])
  residual <- pairs - filled$triple_count_w5
  totals <- rowSums(residual)
  residual <- residual[totals > 0, , drop = FALSE]
  totals <- totals[totals > 0]
  n <- length(totals)

  # Quantize onto integer barycentric coordinates while preserving the unit sum.
  scaled <- residual * resolution
  grid <- scaled %/% totals
  remainder <- scaled %% totals
  unused <- resolution - rowSums(grid)
  for (extra in 1:2) {
    use <- which(unused >= extra)
    if (length(use)) {
      column <- max.col(remainder[use, , drop = FALSE], ties.method = "last")
      cells <- cbind(use, column)
      grid[cells] <- grid[cells] + 1L
      remainder[cells] <- -1
    }
  }
  if (any(rowSums(grid) != resolution) || any(grid[, 1L] > grid[, 2L] | grid[, 2L] > grid[, 3L])) {
    stop("The residual triangle density grid did not preserve the ordered shares.", call. = FALSE)
  }
  width <- resolution + 1L
  bin <- grid[, 1L] * width^2 + grid[, 2L] * width + grid[, 3L]
  frequencies <- tabulate(bin + 1L, nbins = width^3)
  present <- which(frequencies > 0L) - 1L
  counts <- data.table::data.table(
    weak = present %/% width^2, middle = (present %/% width) %% width, strong = present %% width,
    n_patents = frequencies[present + 1L]
  )
  density <- counts[, .(weak_share = weak / resolution, middle_share = middle / resolution,
                        strong_share = strong / resolution, n_patents, denominator = n,
                        share = if (n) n_patents / n else NA_real_)]
  list(table = density, n = n, n_excluded = nrow(filled) - n, resolution = resolution)
}

highorder_recency <- function(supported) {
  state <- lapply(figure_windows, function(window) {
    pairs <- supported[[paste0("all_pairs_w", window)]]
    open <- supported[[paste0("open_triangle_w", window)]]
    history <- supported[[paste0("history_complete_w", window)]]
    value <- pairs - open
    value[which(is.na(history) | history != 1L)] <- NA_integer_
    value
  })
  first <- state[[1L]]
  middle <- state[[2L]]
  last <- state[[3L]]
  valid <- complete.cases(first, middle, last)
  if (any(valid & (first < 0L | middle < 0L | last < 0L | first > middle | middle > last))) {
    stop("Nonnested simplex histories in the B2 sample.", call. = FALSE)
  }
  levels <- c("3", "5", "10", "none", "unknown")
  n <- length(valid)
  known <- tabulate(4L - first[valid] - middle[valid] - last[valid], nbins = 4L)
  counts <- c(known, n - sum(known))
  data.table::data.table(category = levels, n_patents = counts, denominator = n,
                          share = if (n) counts / n else NA_real_)
}

highorder_bands <- function(filled, min_arm) {
  filled[, q_index := highorder_q_index(triple_count_w5, pair_min_w5)]
  filled[, weak_index := findInterval(pair_min_w5, c(0, 1, 2, 4, 9), left.open = TRUE)]
  band_grid <- seq_along(highorder_q_bands)
  # A count of ten already permits every band in the unbounded 10+ category.
  weakest_counts <- list(1L, 2L, 3:4, 5:9, 10L)
  feasible <- vapply(weakest_counts, function(counts) {
    bands <- unlist(lapply(counts, function(weak) highorder_q_index(seq_len(weak), rep(weak, weak))))
    band_grid %in% bands
  }, logical(length(band_grid)))
  joint_grid <- data.table::CJ(q_index = band_grid, weak_index = seq_along(weakest_counts))
  joint_grid[, feasible := feasible[cbind(q_index, weak_index)]]
  joint <- filled[, .(n_patents = .N, n_novel = sum(new_cpc_pair_share > 0)), by = .(q_index, weak_index)]
  joint <- joint[joint_grid, on = c("q_index", "weak_index")]
  joint[is.na(n_patents), `:=`(n_patents = 0L, n_novel = 0L)]
  joint[, n_weak_bin := sum(n_patents), by = weak_index]
  n <- nrow(filled)
  heatmap <- joint[, .(q_band = highorder_q_bands[q_index], weak_bin = figure_pair_bins[weak_index],
                       n_patents, denominator = n, share = if (n) n_patents / n else NA_real_,
                       q_index, weak_index, feasible, n_weak_bin,
                       share_within_weak_bin = ifelse(n_weak_bin > 0L & feasible,
                                                      n_patents / n_weak_bin, NA_real_))]

  counts <- joint[, .(n_patents = sum(n_patents), n_novel = sum(n_novel)), by = q_index]
  incidence <- counts[, .(q_band = highorder_q_bands[q_index], n_patents, n_novel,
                           incidence = ifelse(n_patents > 0L, n_novel / n_patents, NA_real_),
                           plotted = n_patents >= min_arm)]
  matched <- joint[, .(n_patents = sum(n_patents), n_novel = sum(n_novel), feasible = any(feasible)),
                   by = .(weak_index, reuse = ifelse(q_index == 5L, "complete", "partial"))]
  novelty_by_weak <- matched[, .(weak_bin = figure_pair_bins[weak_index], weak_index, reuse,
                                  n_patents, n_novel, feasible, plotted = n_patents >= min_arm,
                                  incidence = ifelse(n_patents > 0L, n_novel / n_patents, NA_real_))]
  list(heatmap = heatmap, incidence = incidence, novelty_by_weak = novelty_by_weak)
}

highorder_era <- function(filled, eras, first_year, min_arm) {
  by_era <- filled[pair_min_w5 >= 2L, {
    qtile <- quantile(q, probs = c(0.25, 0.50, 0.75), type = 7L, names = FALSE)
    partial <- q[q < 1]
    tails <- quantile(partial, probs = c(0.10, 0.25, 0.50, 0.75, 0.90), type = 7L, names = FALSE)
    list(n_patents = .N, q25 = qtile[[1L]], q50 = qtile[[2L]], q75 = qtile[[3L]],
         n_partial = length(partial), partial_q10 = tails[[1L]], partial_q25 = tails[[2L]],
         partial_q50 = tails[[3L]], partial_q75 = tails[[4L]], partial_q90 = tails[[5L]])
  }, by = .(era_start = atlas_era_start(grant_year, first_year))]
  by_era <- by_era[eras, on = "era_start"]
  by_era[is.na(n_patents), `:=`(n_patents = 0L, n_partial = 0L)]
  by_era[, .(era, era_start, era_end, n_patents, q25, q50, q75, plotted = n_patents >= min_arm,
              n_partial, partial_share = ifelse(n_patents > 0L, n_partial / n_patents, NA_real_),
              partial_q10, partial_q25, partial_q50, partial_q75, partial_q90,
              plot_partial = n_partial >= min_arm)]
}

atlas_highorder_tables <- function(supported, eras, first_year, min_arm) {
  weak <- supported$pair_min_w5
  middle <- supported$pair_mid_w5
  strong <- supported$pair_max_w5
  triples <- supported$triple_count_w5
  if (any(vapply(list(weak, middle, strong, triples), function(x) {
    any(!is.finite(x)) || any(x != floor(x))
  }, logical(1L))) ||
      any(weak < 1 | weak > middle | middle > strong) ||
      any(triples < 0 | triples > weak) ||
      any((triples == 0) != (supported$open_triangle_w5 == 1L))) {
    stop("A B2 simplex count violates its pairwise face counts.", call. = FALSE)
  }
  filled <- supported[open_triangle_w5 == 0L, .(
    grant_year, pair_min_w5, pair_mid_w5, pair_max_w5, triple_count_w5, new_cpc_pair_share,
    q = triple_count_w5 / pair_min_w5,
    r = 3 * triple_count_w5 / (as.numeric(pair_min_w5) + pair_mid_w5 + pair_max_w5)
  )]
  if (any(filled$q <= 0 | filled$q > 1 | filled$r <= 0 | filled$r > filled$q + 1e-15)) {
    stop("Invalid normalized simplex reuse rates.", call. = FALSE)
  }
  density <- highorder_residual_density(filled)
  denoms <- data.table::data.table(n_b2 = nrow(supported), n_filled = nrow(filled),
                                  n_residual = density$n, n_no_residual = density$n_excluded,
                                  grid_resolution = density$resolution)
  c(list(ecdf = highorder_ecdf(filled), ternary = density$table, recency = highorder_recency(supported),
         q_era = highorder_era(filled, eras, first_year, min_arm), residual_denominators = denoms,
         n = nrow(supported), n_filled = nrow(filled), n_residual = density$n,
         n_no_residual = density$n_excluded, min_arm = min_arm), highorder_bands(filled, min_arm))
}
