# Draw the model estimates and the field-year support underlying the comparison.
atlas_model_labels <- c(
  B0 = "B0  Fixed effects", B1 = "B1  Pair counts", B2 = "B2  Adjusted",
  N3 = "3-y inventor", N10 = "10-y inventor", F5 = "Pre-filing",
  T5 = "5-y CPC", Y24 = "Through 2024", CAP = "Larger teams",
  EXACT = "Exact pair counts", TEAMFE = "Team FE", C1 = "First inv. cluster",
  ISSUE = "At-issue CPC", CUR_MATCH = "Matched current"
)

atlas_model_interval <- function(lower, upper, units = 100) {
  values <- c(0, units * lower, units * upper)
  limits <- range(values[is.finite(values)])
  if (diff(limits) == 0) limits <- limits + c(-0.004, 0.004)
  limits + diff(limits) * c(-0.08, 0.10)
}

atlas_model_ticks <- function(limits, n = 4L) {
  ticks <- pretty(limits, n = n)
  ticks <- ticks[ticks >= limits[1L] & ticks <= limits[2L]]
  if (length(ticks) < 2L) ticks <- limits
  ticks
}

atlas_model_count <- function(n) format(n, big.mark = ",", trim = TRUE, scientific = FALSE)

atlas_model_values <- function(x) format(signif(x, 3L), trim = TRUE, scientific = FALSE)

atlas_forest <- function(index, title, estimates, stats, ids, limits) {
  rows <- estimates[match(ids, estimates$model), , drop = FALSE]
  available <- is.finite(rows$estimate) & is.finite(rows$conf_low) & is.finite(rows$conf_high)
  y <- rev(seq_along(ids))
  wide <- diff(limits)
  top <- max(y)
  baseline <- index == 1L
  # Keep the same physical coefficient scale across panels, with a separate numeric column.
  atlas_axes(index, limits + c(0, 0.37 * wide),
             c(0.55, top + if (baseline) 1.20 else 0.73), title,
             mai = c(0.35, 0.68, 0.24, 0.045))
  mtext("Open minus filled (pp)", side = 1, line = 1.45, at = mean(limits),
        cex = 0.79, col = ATLAS_INK)
  if (baseline) {
    rect(limits[1L], 0.67, limits[2L] + 0.37 * wide, 1.33, col = "#EDF6F5", border = NA)
  }
  segments(0, 0.56, 0, top + 0.34, lty = 3, col = "#A9B5C0", lwd = 0.8)
  label_x <- grconvertX(atlas_bounds(index)[1L] + 0.009, from = "ndc", to = "user")
  text(label_x, y, atlas_model_labels[ids], adj = 0, xpd = NA, cex = 0.74,
       font = ifelse(ids == "B2", 2L, 1L), col = ATLAS_INK)
  ticks <- atlas_model_ticks(limits, n = 3L)
  atlas_axis(1, ticks, labels = atlas_model_values(ticks), cex.axis = 0.73)

  lower <- 100 * rows$conf_low
  upper <- 100 * rows$conf_high
  effect <- 100 * rows$estimate
  color <- ifelse(ids == "B2", ATLAS_OPEN, ATLAS_MUTED)
  intersects <- available & upper >= limits[1L] & lower <= limits[2L]
  segments(pmax(lower[intersects], limits[1L]), y[intersects],
           pmin(upper[intersects], limits[2L]), y[intersects], col = color[intersects], lwd = 1.35)
  inside <- available & effect >= limits[1L] & effect <= limits[2L]
  points(effect[inside], y[inside], pch = ifelse(ids[inside] == "B2", 18, 16),
         cex = ifelse(ids[inside] == "B2", 1.05, 0.76), col = color[inside])
  left_clip <- available & lower < limits[1L]
  right_clip <- available & upper > limits[2L]
  if (any(left_clip)) {
    arrows(limits[1L] + 0.067 * wide, y[left_clip], limits[1L] + 0.006 * wide, y[left_clip],
           length = 0.045, angle = 25, col = color[left_clip], lwd = 0.85)
  }
  if (any(right_clip)) {
    arrows(limits[2L] - 0.067 * wide, y[right_clip], limits[2L] - 0.006 * wide, y[right_clip],
           length = 0.045, angle = 25, col = color[right_clip], lwd = 0.85)
  }

  if (any(!available)) {
    text(limits[2L] - 0.03 * wide, y[!available], "Unavailable", adj = 1,
         cex = 0.64, col = ATLAS_MUTED)
  }
  right <- limits[2L] + 0.35 * wide
  if (baseline) {
    b2 <- stats[stats$model == "B2", , drop = FALSE]
    label <- paste(atlas_model_count(b2$nobs), "grants /", atlas_model_count(b2$n_clusters), "clusters")
    text(label_x, top + 0.75, label, adj = 0, xpd = NA, cex = 0.72, col = ATLAS_MUTED)
    text(right, top + 0.43, "Estimate", adj = 1, cex = 0.67, col = ATLAS_MUTED, font = 2)
    text(right, y[available], sprintf("%+.3f", effect[available]), adj = 1,
         cex = 0.70, col = color[available], font = ifelse(ids[available] == "B2", 2L, 1L))
  } else {
    text(right, top + 0.48, "Grants", adj = 1, cex = 0.67, col = ATLAS_MUTED, font = 2)
    nobs <- stats$nobs[match(ids, stats$model)]
    counts <- available & is.finite(nobs)
    text(right, y[counts], atlas_model_count(nobs[counts]), adj = 1, cex = 0.70, col = ATLAS_MUTED)
  }
  invisible(NULL)
}

atlas_secondary <- function(estimates, stats) {
  atlas_axes(4, c(0, 1), c(0, 1), "Secondary outcomes", mai = c(0.15, 0.30, 0.24, 0.10))
  bounds <- atlas_bounds(4)
  width <- diff(bounds[1:2])
  height <- diff(bounds[3:4])
  ids <- c("A1", "A2")
  labels <- c("Any novel pair (pp)", "log(1 + granted claims)")
  for (i in seq_along(ids)) {
    row <- estimates[estimates$model == ids[i], , drop = FALSE]
    lower <- c(0.51, 0.01)[i]
    box <- c(bounds[1L] + 0.06 * width, bounds[2L] - 0.04 * width,
             bounds[3L] + lower * height, bounds[3L] + (lower + 0.41) * height)
    margins <- c(0.14, 0.02, 0.01, 0.02)
    if (!nrow(row) || !all(is.finite(c(row$estimate, row$conf_low, row$conf_high)))) {
      atlas_frame(box, c(0, 1), c(0, 1), mai = margins)
      text(0, 0.91, labels[i], adj = 0, cex = 0.77, font = 2)
      text(0.02, 0.39, "Estimate unavailable", adj = 0, cex = 0.72, col = ATLAS_MUTED)
      next
    }
    units <- c(100, 1)[i]
    lim <- atlas_model_interval(row$conf_low, row$conf_high, units)
    atlas_frame(box, lim, c(0, 1), mai = margins)
    segments(0, 0.03, 0, 0.67, lty = 3, col = "#A9B5C0", lwd = 0.8)
    segments(units * row$conf_low, 0.39, units * row$conf_high, 0.39, lwd = 1.35, col = ATLAS_OPEN)
    points(units * row$estimate, 0.39, pch = 16, cex = 0.82, col = ATLAS_OPEN)
    ticks <- atlas_model_ticks(lim)
    atlas_axis(1, ticks, labels = atlas_model_values(ticks), cex.axis = 0.72)
    text(lim[1L], 0.91, labels[i], adj = 0, cex = 0.77, font = 2)
    n <- stats$nobs[match(ids[i], stats$model)]
    if (is.finite(n)) {
      text(lim[2L], 0.91, paste0("n = ", atlas_model_count(n)), adj = 1, cex = 0.67, col = ATLAS_MUTED)
    }
  }
  invisible(NULL)
}

atlas_log_count_axis <- function(limit) {
  by <- max(1L, ceiling(floor(limit) / 5))
  seq.int(0, floor(limit), by = by)
}

atlas_cell_density <- function(data) {
  title <- "Field-year overlap"
  if (!nrow(data)) {
    atlas_empty(5, title, "No field-year cells with both states.")
    return(invisible(NULL))
  }
  limit <- max(2, max(data$log2_open_bin, data$log2_filled_bin) + 1)
  atlas_axes(5, c(0, limit), c(0, 1.23 * limit), title,
             xlab = "Open grants per cell", mai = c(0.35, 0.45, 0.24, 0.085))
  mtext("Filled grants per cell", side = 2, line = 1.90, cex = 0.79, col = ATLAS_INK)
  ticks <- atlas_log_count_axis(limit)
  labels <- atlas_model_count(2^ticks)
  atlas_axis(1, ticks, labels, cex.axis = 0.72)
  atlas_axis(2, ticks, labels, cex.axis = 0.72, las = 1)
  segments(ticks, 0, ticks, limit, col = ATLAS_GRID, lwd = 0.52)
  segments(0, ticks, limit, ticks, col = ATLAS_GRID, lwd = 0.52)

  palette <- grDevices::colorRampPalette(c("#DCE8EE", "#8AABBF", "#47718C", "#203E58"))(64L)
  max_cells <- max(data$n_cells)
  log_max <- max(log10(max_cells), 1e-9)
  color_index <- floor(63 * log10(data$n_cells) / log_max) + 1L
  rect(data$log2_open_bin, data$log2_filled_bin,
       data$log2_open_bin + 1, data$log2_filled_bin + 1,
       col = palette[color_index], border = "white", lwd = 0.46)
  # A two-tone diagonal remains visible through both light and dark bins.
  segments(0, 0, limit, limit, lty = 2, lwd = 1.60, col = "white")
  segments(0, 0, limit, limit, lty = 2, lwd = 0.62, col = ATLAS_MUTED)

  left <- 0.36 * limit
  right <- 0.94 * limit
  ramp_x <- seq(left, right, length.out = 65L)
  ramp_y <- 1.137 * limit
  ramp <- if (max_cells == 1L) rep(palette[1L], 64L) else palette
  rect(head(ramp_x, -1), ramp_y, tail(ramp_x, -1), 1.182 * limit, col = ramp, border = NA)
  key_ticks <- if (max_cells > 1L) unique(c(1, 10^seq_len(floor(log_max)), max_cells)) else 1
  if (length(key_ticks) > 2L && log10(max_cells / key_ticks[length(key_ticks) - 1L]) < log_max * 0.14) {
    key_ticks <- key_ticks[-(length(key_ticks) - 1L)]
  }
  key_x <- left + (right - left) * log10(key_ticks) / log_max
  segments(key_x, ramp_y, key_x, 1.112 * limit, col = ATLAS_MUTED, lwd = 0.55)
  text(key_x, 1.075 * limit, atlas_model_count(key_ticks), cex = 0.62, col = ATLAS_MUTED)
  text(0.02 * limit, (ramp_y + 1.182 * limit) / 2, "Cells / bin", adj = 0, cex = 0.68, col = ATLAS_MUTED)
  invisible(NULL)
}

atlas_thresholds <- function(curve, benchmarks) {
  title <- "Common support by cutoff"
  if (!nrow(curve)) {
    atlas_empty(6, title, "B2 support counts unavailable.")
    return(invisible(NULL))
  }
  x <- log2(curve$min_patents_each_state)
  bx <- log2(benchmarks$min_patents_each_state)
  limits <- range(c(x, bx))
  atlas_axes(6, limits + diff(limits) * c(-0.02, 0.03), c(0, 111), title,
             xlab = "Minimum grants per state", ylab = "Retained in B2 (%)")
  ticks <- seq(0, 100, by = 25)
  abline(h = ticks, col = ATLAS_GRID, lwd = 0.55)
  count_ticks <- atlas_log_count_axis(limits[2L])
  atlas_axis(1, count_ticks, atlas_model_count(2^count_ticks), cex.axis = 0.72)
  atlas_axis(2, ticks, las = 1)
  colors <- c(ATLAS_OPEN, ATLAS_FILLED, ATLAS_MUTED)
  lty <- c(1L, 2L, 3L)
  pch <- c(16L, 17L, 1L)
  columns <- c("share_open", "share_filled", "share_cells")
  for (i in seq_along(columns)) {
    share <- curve[[columns[i]]]
    lines(c(x, limits[2L]), 100 * c(share, tail(share, 1)), type = "s",
          col = colors[i], lty = lty[i], lwd = 1.15)
    points(bx, 100 * benchmarks[[columns[i]]], col = colors[i], pch = pch[i], cex = 0.60)
  }
  legend("top", inset = 0, legend = c("Open", "Filled", "Cells"), col = colors,
         lty = lty, pch = pch, bty = "n", horiz = TRUE, cex = 0.69, x.intersp = 0.69)
  invisible(NULL)
}

draw_model_atlas <- function(data) {
  # Base data frames keep renderer subsets independent of data.table indexing.
  estimates <- as.data.frame(data$estimates)
  stats <- as.data.frame(data$model_stats)
  baseline <- c("B0", "B1", "B2")
  history <- c("N3", "N10", "F5", "T5", "Y24", "CAP")
  design <- c("EXACT", "TEAMFE", "C1", "ISSUE", "CUR_MATCH")
  selected <- estimates[estimates$model %in% c(baseline, history, design), ]
  baseline_rows <- selected$model %in% baseline
  reference <- max(0.0001, abs(selected$conf_low[baseline_rows]), abs(selected$conf_high[baseline_rows]),
                   na.rm = TRUE)
  scaled <- baseline_rows | pmax(abs(selected$conf_low), abs(selected$conf_high)) <= 3 * reference
  limits <- atlas_model_interval(selected$conf_low[which(scaled)], selected$conf_high[which(scaled)])
  atlas_page()
  atlas_forest(1, "Baseline estimates", estimates, stats, baseline, limits)
  atlas_forest(2, "History and timing", estimates, stats, history, limits)
  atlas_forest(3, "Design sensitivity", estimates, stats, design, limits)
  atlas_secondary(estimates, stats)
  atlas_cell_density(as.data.frame(data$cell_density))
  atlas_thresholds(as.data.frame(data$threshold_curve), as.data.frame(data$threshold_support))
  invisible(NULL)
}
