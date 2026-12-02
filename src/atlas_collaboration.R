# Figure 1. Inventor collaboration at three historical lookback lengths.

collaboration_count <- function(n) format(n, big.mark = ",", trim = TRUE, scientific = FALSE)

collaboration_year_ticks <- function(years) {
  if (length(years) <= 4L) return(years)
  ticks <- pretty(range(years), n = 4L)
  ticks <- ticks[ticks >= min(years) & ticks <= max(years)]
  candidate <- c(min(years), ticks, max(years))
  candidate <- sort(unique(candidate))
  candidate[candidate %in% range(years) |
              (candidate >= min(years) + 0.15 * diff(range(years)) &
                 candidate <= max(years) - 0.15 * diff(range(years)))]
}

collaboration_year_grid <- function(ticks) {
  segments(par("usr")[1L], ticks, par("usr")[2L], ticks, col = ATLAS_GRID, lwd = 0.5)
}

draw_collaboration_states <- function(table, palette) {
  atlas_axes(1L, c(0, 1), c(0, 1), "Historical network states",
             mai = c(0.04, 0.06, 0.23, 0.06))
  centers <- c(0.161, 0.50, 0.839)
  states <- names(palette)
  labels <- c("Missing pair", "Open triangle", "Filled simplex")
  counts <- vapply(states, function(state) sum(table$patents[table$state == state]), numeric(1L))
  n <- sum(counts)
  for (i in seq_along(states)) {
    x <- centers[i] + c(-0.111, 0.111, 0)
    y <- c(0.49, 0.49, 0.79)
    color <- palette[[states[i]]]
    line_color <- if (i == 1L) ATLAS_MUTED else color
    if (i == 1L) {
      segments(x[1L], y[1L], x[2L], y[2L], col = color, lty = 3L, lwd = 1.25)
      segments(x[3L], y[3L], x[1:2], y[1:2], col = line_color, lwd = 1.1)
    } else {
      polygon(x, y, col = if (i == 3L) grDevices::adjustcolor(color, alpha.f = 0.19) else "white",
              border = color, lwd = 1.2)
    }
    points(x, y, pch = 21, col = line_color, bg = "white", cex = 0.64, lwd = 0.85)
    text(centers[i], 0.38, labels[i], col = line_color, font = 2, cex = 0.71)
    if (n > 0L) {
      percent <- 100 * counts[i] / n
      label <- if (percent > 0 && percent < 0.01) "<0.01%" else sprintf("%.2f%%", percent)
      text(centers[i], 0.25, label, col = ATLAS_INK, font = 2, cex = 0.89)
    }
  }
  if (n > 0L) {
    text(0.50, 0.105, paste0("n = ", collaboration_count(n), " with five-year history"),
         cex = 0.69, col = ATLAS_MUTED)
  }
}

draw_collaboration_annual_states <- function(table, palette) {
  title <- "Five-year history by cohort"
  observed <- table$denominator > 0 & is.finite(table$share)
  if (!any(observed)) {
    atlas_empty(2L, title, "No grants with complete five-year history")
    return(invisible())
  }
  years <- seq.int(min(table$grant_year[observed]), max(table$grant_year[observed]))
  xlim <- range(years) + c(-0.62, 0.62)
  atlas_axes(2L, c(0, 1), c(0, 1), title)
  bounds <- atlas_bounds(2L)
  height <- diff(bounds[3:4])
  bands <- list(c(0.52, 0.865), c(0.035, 0.52))
  states <- c("filled", "open")
  units <- c(100, 1000)
  labels <- c("Filled (%)", "Open per 1,000")
  for (i in seq_along(states)) {
    state <- states[[i]]
    color <- palette[[state]]
    rows <- which(observed & table$state == state)
    series <- units[i] * table$share[rows][match(years, table$grant_year[rows])]
    ticks <- pretty(c(0, max(0.01, series, na.rm = TRUE)), n = 2L)
    if (length(ticks) > 4L) ticks <- ticks[seq.int(1L, length(ticks), by = 2L)]
    ymax <- max(ticks, series, na.rm = TRUE)
    panel <- c(bounds[1:2], bounds[3L] + height * bands[[i]])
    margin <- if (i == 1L) 0.045 else 0.31
    atlas_frame(panel, xlim, c(0, 1.10 * ymax), mai = c(margin, 0.51, 0.025, 0.09))
    collaboration_year_grid(ticks)
    lines(years, series, col = color, lwd = 1.2)
    marks <- unique(c(seq.int(1L, length(years), by = 5L), length(years)))
    points(years[marks], series[marks], pch = 16, col = color, cex = 0.39)
    atlas_axis(2, ticks, las = 1, cex.axis = 0.71)
    mtext(labels[i], side = 2, line = 1.60, cex = 0.70, col = color)
    if (i == 2L) {
      atlas_axis(1, collaboration_year_ticks(years))
      mtext("Grant year", side = 1, line = 1.35, cex = 0.76)
    }
  }
}

draw_collaboration_open_rates <- function(table) {
  title <- "Open triangles by lookback"
  valid <- table$denominator > 0 & is.finite(table$rate_per_1000)
  if (!any(valid)) {
    atlas_empty(3L, title, "No grants with all three histories")
    return(invisible())
  }
  years <- seq.int(min(table$grant_year[valid]), max(table$grant_year[valid]))
  windows <- c(3L, 5L, 10L)
  colors <- c("#79658D", ATLAS_OPEN, "#375C81")
  line_types <- c(2L, 1L, 4L)
  marks <- c(1L, 16L, 2L)
  rates <- table$rate_per_1000[valid]
  ticks <- pretty(c(0, max(0.01, rates)), n = 4L)
  ymax <- max(ticks)
  atlas_axes(3L, range(years) + c(-0.52, 0.52), c(0, ymax * 1.16), title,
             xlab = "Grant year", ylab = "Open grants per 1,000",
             mai = c(0.35, 0.50, 0.23, 0.10))
  collaboration_year_grid(ticks)
  for (i in seq_along(windows)) {
    rows <- which(valid & table$window_years == windows[i])
    series <- table$rate_per_1000[rows][match(years, table$grant_year[rows])]
    lines(years, series, col = colors[i], lwd = 1.10, lty = line_types[i])
    at <- unique(c(seq.int(1L, length(years), by = 5L), length(years)))
    points(years[at], series[at], pch = marks[i], col = colors[i], cex = 0.43, lwd = 0.55)
  }
  legend("top", legend = paste0(windows, " y"), col = colors,
         lty = line_types, pch = marks, pt.cex = 0.68, lwd = 1.0, horiz = TRUE, bty = "n",
         inset = c(0, -0.005), x.intersp = 0.45, seg.len = 1.30, cex = 0.72, text.col = ATLAS_INK)
  atlas_axis(1, collaboration_year_ticks(years))
  atlas_axis(2, ticks, las = 1)
}

draw_collaboration_intersections <- function(intersections, n) {
  title <- "Open-window intersections"
  if (n == 0L) {
    atlas_empty(4L, title, "No grants open in any lookback window")
    return(invisible())
  }
  intersections <- intersections[order(intersections$plot_order), , drop = FALSE]
  names <- paste0("open_w", c(3L, 5L, 10L))
  membership <- as.matrix(intersections[, names, drop = FALSE]) > 0
  possible <- !(membership[, 1] & !membership[, 2] & membership[, 3])
  keep <- rowSums(membership) > 0 & possible
  active <- membership[keep, , drop = FALSE]
  shares <- 100 * intersections$share_any_open[keep]
  x <- seq_along(shares)
  ymax <- max(pretty(c(0, max(shares)), n = 4L))
  atlas_axes(4L, c(0.5, length(x) + 0.5), c(0, 1), title,
             mai = c(0.19, 0.43, 0.25, 0.10))
  baseline <- 0.31
  y <- function(v) baseline + 0.55 * v / ymax
  ticks <- pretty(c(0, ymax), n = 4L)
  collaboration_year_grid(y(ticks))
  rect(x - 0.32, baseline, x + 0.32, y(shares), col = ATLAS_OPEN, border = NA)
  segments(0.5, baseline, length(x) + 0.5, baseline, col = ATLAS_MUTED, lwd = 0.6)
  segments(0.5, baseline, 0.5, y(ymax), col = ATLAS_MUTED, lwd = 0.6)
  segments(0.40, y(ticks), 0.5, y(ticks), col = ATLAS_MUTED, lwd = 0.5, xpd = NA)
  text(0.35, y(ticks), paste0(ticks, "%"), adj = c(1, 0.5), cex = 0.70, xpd = NA)
  count_labels <- ifelse(shares == 0, "0%", ifelse(shares < 0.1, "<0.1%", paste0(round(shares, 1), "%")))
  text(x, y(shares) + 0.014, count_labels, adj = c(0.5, 0), cex = 0.65)
  text(length(x) + 0.45, 0.962, paste0("n = ", collaboration_count(n)),
       adj = c(1, 0.5), cex = 0.69, col = ATLAS_MUTED)
  matrix_y <- c(0.215, 0.131, 0.047)
  rect(0.5, matrix_y[c(1L, 3L)] - 0.036, length(x) + 0.5, matrix_y[c(1L, 3L)] + 0.036,
       col = "#F1F4F6", border = NA)
  text(0.41, matrix_y, paste(c(3L, 5L, 10L), "years"), adj = c(1, 0.5), cex = 0.69, xpd = NA)
  for (i in seq_along(x)) {
    selected <- matrix_y[active[i, ]]
    if (length(selected) > 1L) {
      segments(x[i], min(selected), x[i], max(selected), col = ATLAS_OPEN, lwd = 0.88)
    }
    points(rep(x[i], length(matrix_y)), matrix_y, pch = 16, col = "#C6CFD6", cex = 0.38)
    points(rep(x[i], length(selected)), selected, pch = 16, col = ATLAS_OPEN, cex = 0.60)
  }
}

draw_collaboration_flow_ribbon <- function(x0, x1, y0, y1, width, color) {
  progress <- seq(0, 1, length.out = 32L)
  curve <- progress ^ 2 * (3 - 2 * progress)
  x <- x0 + (x1 - x0) * progress
  y <- y0 + (y1 - y0) * curve
  polygon(c(x, rev(x)), c(y, rev(y + width)), col = color, border = NA)
}

draw_collaboration_flows <- function(paths, margins, n, palette) {
  title <- "Changes across lookbacks"
  if (n == 0L) {
    atlas_empty(5L, title, "No grants change network state across windows")
    return(invisible())
  }
  atlas_axes(5L, c(0, 1), c(0, 1), title, mai = c(0.10, 0.10, 0.23, 0.08))
  states <- c("filled", "open", "missing_edge")
  windows <- c(3L, 5L, 10L)
  columns <- paste0("state_w", windows)
  ranks <- matrix(vapply(paths[, columns, drop = FALSE], match, integer(nrow(paths)), table = states),
                  nrow = nrow(paths))
  starts <- heights <- matrix(0, length(states), length(windows))
  lower <- matrix(NA_real_, nrow(paths), length(windows))
  x <- c(0.10, 0.50, 0.90)
  half_card <- 0.014
  gap <- 0.049
  height <- 0.67
  for (stage in seq_along(windows)) {
    bottom <- 0.10
    stage_margins <- margins[margins$window_years == windows[stage], , drop = FALSE]
    for (state in seq_along(states)) {
      rows <- which(ranks[, stage] == state)
      other <- setdiff(seq_along(windows), stage)
      rows <- rows[order(ranks[rows, other[1L]], ranks[rows, other[2L]])]
      share <- paths$share[rows]
      lower[rows, stage] <- bottom + height * (cumsum(share) - share)
      starts[state, stage] <- bottom
      height_state <- stage_margins$share[match(states[state], stage_margins$state)]
      heights[state, stage] <- height * ifelse(is.na(height_state), 0, height_state)
      if (heights[state, stage] > 0) bottom <- bottom + heights[state, stage] + gap
    }
  }
  for (row in order(paths$patents, decreasing = TRUE)) {
    color <- grDevices::adjustcolor(palette[[as.character(paths[[columns[3L]]][row])]], alpha.f = 0.45)
    for (stage in 1:2) {
      draw_collaboration_flow_ribbon(x[stage] + half_card, x[stage + 1L] - half_card,
                                     lower[row, stage], lower[row, stage + 1L],
                                     width = height * paths$share[row], color = color)
    }
  }
  for (stage in seq_along(windows)) {
    for (state in seq_along(states)) {
      if (heights[state, stage] <= 0) next
      rect(x[stage] - half_card, starts[state, stage], x[stage] + half_card,
           starts[state, stage] + heights[state, stage], col = palette[[states[state]]], border = NA)
    }
  }
  text(x, 0.943, paste(windows, "years"), cex = 0.74)
  text(0.50, 0.030, paste0("n = ", collaboration_count(n), " changing state"),
       cex = 0.69, col = ATLAS_MUTED)
}

draw_collaboration_heatmap <- function(table, min_arm) {
  title <- "Open triangles by CPC and era"
  keep <- table$plotted %in% TRUE & is.finite(table$open_rate)
  if (!any(keep)) {
    atlas_empty(6L, title, sprintf("No CPC-era cells with at least %d B2 grants", min_arm))
    return(invisible())
  }
  observed <- table[table$n_patents > 0, , drop = FALSE]
  sections <- intersect(c(LETTERS[1:8], "Y"), observed$cpc_section)
  n_sections <- length(sections)
  eras <- seq.int(min(observed$era_start), max(observed$era_start), by = 5L)
  table <- table[keep, , drop = FALSE]
  count <- length(eras)
  rate <- 100 * table$open_rate
  upper <- max(pretty(c(0, max(0.1, rate)), n = 3L))
  colors <- grDevices::colorRampPalette(c("#F0F9F8", "#85C3BF", "#005A60"))(60L)
  atlas_axes(6L, c(0.50, count + 1.7), c(0.50, n_sections + 0.50), title,
             xlab = "Grant era (start year)", ylab = "Primary CPC section",
             mai = c(0.35, 0.42, 0.23, 0.16))
  x <- match(table$era_start, eras)
  y <- match(table$cpc_section, rev(sections))
  valid <- !is.na(x) & !is.na(y)
  rect(0.5, 0.5, count + 0.5, length(sections) + 0.5, col = "#E5E9ED", border = NA)
  rect(x[valid] - 0.5, y[valid] - 0.5, x[valid] + 0.5, y[valid] + 0.5,
       col = colors[1L + round((length(colors) - 1L) * rate[valid] / upper)],
       border = "white", lwd = 0.44)
  ticks <- unique(round(seq(1, count, length.out = min(count, 5L))))
  atlas_axis(1, ticks, labels = eras[ticks], cex.axis = 0.69)
  atlas_axis(2, seq_along(sections), labels = rev(sections), las = 1, cex.axis = 0.69)
  y_bar <- seq(0.50 + 0.16 * n_sections, 0.50 + 0.82 * n_sections, length.out = length(colors) + 1L)
  rect(count + 0.69, head(y_bar, -1L), count + 0.97, tail(y_bar, -1L), col = colors, border = NA)
  key_y <- c(min(y_bar), mean(y_bar), max(y_bar))
  key <- format(c(0, upper / 2, upper), trim = TRUE, scientific = FALSE)
  text(count + 1.04, key_y, key, adj = c(0, 0.5), cex = 0.64)
  text(count + 0.82, 0.50 + 0.91 * n_sections, "%", cex = 0.70, font = 2)
}

draw_collaboration_atlas <- function(data) {
  annual <- as.data.frame(data$state_annual)
  rates <- as.data.frame(data$window_annual)
  palette <- c(missing_edge = ATLAS_ABSENT, open = ATLAS_OPEN, filled = ATLAS_FILLED)
  atlas_page()
  draw_collaboration_states(annual, palette)
  draw_collaboration_annual_states(annual, palette)
  draw_collaboration_open_rates(rates)
  draw_collaboration_intersections(as.data.frame(data$intersections), data$n_any_open)
  paths <- as.data.frame(data$changed_paths)
  paths <- paths[paths$patents > 0, , drop = FALSE]
  draw_collaboration_flows(paths, as.data.frame(data$changed_margins), data$n_state_changes, palette)
  draw_collaboration_heatmap(as.data.frame(data$era_heatmap), data$min_arm)
  invisible(TRUE)
}
