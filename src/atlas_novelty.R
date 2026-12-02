# Figure 2 uses the same B2 grants in all panels. Positive-share summaries condition on novelty.
draw_novelty_atlas <- function(data) {
  states <- c("open", "filled")
  state_labels <- c("Open", "Filled")
  colors <- c(ATLAS_OPEN, ATLAS_FILLED)
  shapes <- c(21, 23)
  formatted_count <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
  ticks_within <- function(bounds, n = 5L) {
    ticks <- pretty(bounds, n = n)
    ticks[ticks >= bounds[1L] & ticks <= bounds[2L]]
  }
  choose_ticks <- function(values, limits, transform, maximum = 6L) {
    ticks <- values[transform(values) >= limits[1L] & transform(values) <= limits[2L]]
    if (length(ticks) > maximum) {
      ticks <- ticks[unique(round(seq(1L, length(ticks), length.out = maximum)))]
    }
    ticks
  }
  atlas_page()

  # (a) Keep event counts visible beside the rare-event rates.
  hurdle <- data$hurdle[match(states, data$hurdle$state), ]
  rate <- 1000 * hurdle$share_positive
  if (!any(is.finite(rate))) {
    atlas_empty(1, "Novel pair incidence", "No eligible grants")
  } else {
    maximum <- max(1, rate, na.rm = TRUE)
    bounds <- c(-0.025, 1.22) * maximum
    rows <- c(1.55, 0.62)
    atlas_axes(1, bounds, c(0.22, 2), "Novel pair incidence",
               "Novel grants per 1,000", mai = c(.34, .45, .22, .10))
    ticks <- ticks_within(c(0, bounds[2L]))
    abline(v = ticks, col = ATLAS_GRID, lwd = 0.45)
    atlas_axis(1, ticks)
    axis(2, at = rows, labels = state_labels, las = 1, tick = FALSE, line = -0.23,
         cex.axis = .77, font.axis = 2, col.axis = ATLAS_INK)
    for (i in seq_along(states)) {
      if (!is.finite(rate[i])) next
      segments(0, rows[i], rate[i], rows[i], lwd = 1.35, col = colors[i])
      points(rate[i], rows[i], pch = shapes[i], bg = colors[i], col = "white", cex = .95,
             lwd = .6)
      label <- if (rate[i] == 0 || rate[i] >= 0.1) sprintf("%.1f", rate[i]) else {
        formatC(rate[i], format = "fg", digits = 2)
      }
      text(rate[i] + .035 * maximum, rows[i], trimws(label), adj = c(0, .5),
           col = colors[i], cex = .72, font = 2)
      text(.018 * maximum, rows[i] - .26,
           paste(formatted_count(hurdle$n_positive[i]), "/", formatted_count(hurdle$n_patents[i])),
           adj = c(0, .5), col = ATLAS_MUTED, cex = .65)
    }
  }

  # (b) Evaluate the inclusive empirical CCDF without smoothing discrete outcomes.
  survival <- data$positive_ccdf
  survival <- survival[is.finite(survival$ccdf) & survival$threshold > 0, ]
  if (NROW(survival)) {
    log_min <- log10(100 * min(survival$threshold))
    share_limits <- c(min(log_min - .06, log10(80)), 2)
    decimals <- 10^seq(-8, 1)
    candidates <- sort(c(decimals, 2 * decimals, 5 * decimals, 100))
    percent_ticks <- choose_ticks(candidates, share_limits, log10, maximum = 7L)
    if (length(percent_ticks) == 1L) percent_ticks <- c(80, percent_ticks)
    tick_labels <- format(percent_ticks, scientific = FALSE, trim = TRUE)
    y_ticks <- c(0, 25, 50, 75, 100)
    atlas_axes(2, share_limits, c(0, 103), "Positive share distribution",
               "Novel CPC pairs (%)", "At or above (%)", mai = c(.34, .48, .22, .13))
    abline(h = y_ticks, col = ATLAS_GRID, lwd = .45)
    atlas_axis(1, log10(percent_ticks), tick_labels, cex.axis = .69)
    atlas_axis(2, y_ticks, las = 1)
    for (i in seq_along(states)) {
      rows <- survival[survival$state == states[i], ]
      if (!NROW(rows)) next
      rows <- rows[order(rows$threshold), ]
      lines(c(share_limits[1L], log10(100 * rows$threshold)), c(100, 100 * rows$ccdf),
            lwd = 1.40, col = colors[i], lty = i, type = "S")
    }
    legend(share_limits[1L] + .025 * diff(share_limits), 19, state_labels,
           col = colors, pch = shapes, pt.bg = colors, lty = 1:2, horiz = TRUE,
           lwd = 1.12, pt.cex = .67, cex = .65, bty = "n", seg.len = 1.35, x.intersp = .62)
  } else {
    atlas_empty(2, "Positive share distribution", "No grants with a novel pair")
  }

  # (c) Align the event counts with the rates to expose the sparse periods.
  trend <- data$hurdle_era
  observed <- trend$plotted %in% TRUE & is.finite(trend$share_positive)
  if (!any(observed)) {
    atlas_empty(3, "Novelty across grant eras", "No era with enough grants in both states")
  } else {
    era_range <- range(trend$era_end[observed])
    eras <- sort(unique(trend$era_end[trend$era_end >= era_range[1L] & trend$era_end <= era_range[2L]]))
    bounds <- era_range + c(-1.8, 2)
    scale <- max(1, 1000 * trend$share_positive[observed])
    y_ticks <- ticks_within(c(0, 1.13 * scale), n = 4)
    atlas_axes(3, bounds, scale * c(-.28, 1.13), "Novelty across grant eras",
               "Five-year era ending", "Novel grants per 1,000",
               mai = c(.34, .54, .22, .10))
    abline(h = y_ticks, col = ATLAS_GRID, lwd = .45)
    atlas_axis(2, y_ticks, las = 1, cex.axis = .71)
    axis_eras <- eras[unique(round(seq(1, length(eras), length.out = min(5, length(eras)))))]
    atlas_axis(1, axis_eras, pos = -.26 * scale, cex.axis = .68)
    abline(h = 0, col = "#A6B2BD", lwd = .55)
    for (i in seq_along(states)) {
      group <- trend[trend$state == states[i] & trend$era_end %in% eras, ]
      group <- group[order(group$era_end), ]
      values <- ifelse(group$plotted %in% TRUE, 1000 * group$share_positive, NA_real_)
      lines(group$era_end, values, col = grDevices::adjustcolor(colors[i], .65),
            lwd = 1.05, lty = i)
      points(group$era_end, values, pch = shapes[i], col = colors[i], bg = "white",
             cex = .68, lwd = .90)
      count_y <- -.083 * i * scale
      eligible <- is.finite(values)
      counts <- group$n_positive[eligible]
      text(group$era_end[eligible], count_y,
           ifelse(counts > 999L, sprintf("%.1fk", counts / 1000), as.character(counts)),
           col = colors[i], cex = .61)
      text(bounds[1L] - .008 * diff(bounds), count_y, paste(state_labels[i], "n"),
           adj = c(1, .5), col = colors[i], cex = .60, xpd = NA)
    }
  }

  # (d) Stratify positive-severity summaries by the number of distinct CPC subclasses.
  breadth <- data$positive_breadth
  if (!any(breadth$n_positive > 0L)) {
    atlas_empty(4, "Positive share by CPC breadth", "No grants with a novel pair")
  } else {
    y <- rev(seq_len(max(breadth$breadth_order)))
    limits <- c(share_limits[1L], 2.07)
    atlas_axes(4, limits, c(.49, 4.8), "Positive share by CPC breadth",
               "Novel CPC pairs (%)", mai = c(.34, .32, .22, .46))
    abline(v = log10(percent_ticks), col = ATLAS_GRID, lwd = .45)
    abline(h = head(y, -1L) - .5, col = ATLAS_GRID, lwd = .46)
    atlas_axis(1, log10(percent_ticks), tick_labels, cex.axis = .67)
    axis(2, at = y, labels = unique(breadth$cpc_breadth), las = 1, tick = FALSE, line = -.2,
         cex.axis = .75, col.axis = ATLAS_INK)
    n_x <- limits[2L] + .16 * diff(limits)
    text(n_x, 4.55, "Novel n", adj = c(.5, .5), cex = .59, col = ATLAS_MUTED, xpd = NA)
    for (i in seq_along(states)) {
      group <- breadth[breadth$state == states[i], ]
      row_y <- y[group$breadth_order] + c(.16, -.16)[i]
      observed <- group$n_positive > 0L
      lower <- log10(100 * group$q25[observed])
      center <- log10(100 * group$median[observed])
      upper <- log10(100 * group$q75[observed])
      segments(lower, row_y[observed], upper, row_y[observed], col = colors[i], lwd = 1.6)
      points(center, row_y[observed], pch = shapes[i], bg = colors[i], col = "white", cex = .75,
             lwd = .52)
      text(n_x, row_y, formatted_count(group$n_positive), col = colors[i], cex = .63, xpd = NA)
    }
  }

  # (e) Keep the union of observed bins visible and encode shared support on a log scale.
  h <- data$hex_overlap
  if (!NROW(h)) {
    atlas_empty(5, "Joint covariate support", "No eligible grants")
  } else {
    centers_x <- h$center_log1p_pair_min
    centers_y <- h$center_log1p_experience_mean
    step <- data$hex_step
    x_limits <- range(centers_x) + c(-.55, .55) * step[1L]
    y_limits <- range(centers_y) + c(-.40, .40) * step[2L]
    atlas_axes(5, x_limits, y_limits, "Joint covariate support",
               "Weakest pair (grants)", "Mean inventor experience",
               mai = c(.34, .48, .22, .38))
    both <- h$state_support == "both"
    ramp <- grDevices::colorRampPalette(c("#DCE6ED", "#7291AB", "#233A52"))(64L)
    maximum <- max(2, h$smaller_arm_n[both])
    palettes <- grDevices::adjustcolor(colors, alpha.f = .68)
    border <- ifelse(h$state_support == "open_only", palettes[1L], palettes[2L])
    border[both] <- NA_character_
    fill <- rep("white", NROW(h))
    fill[both] <- ramp[1 + round(63 * log10(h$smaller_arm_n[both]) / log10(maximum))]
    dx <- .94 * step[1L] * c(.5, .5, 0, -.5, -.5, 0)
    dy <- .94 * step[2L] * c(-.5, .5, 1, .5, -.5, -1) / 3
    for (i in seq_len(NROW(h))) {
      polygon(centers_x[i] + dx, centers_y[i] + dy, col = fill[i], border = border[i], lwd = .55)
    }
    raw <- c(0, 1, 2, 3, 5, 10, 20, 30, 50, 100, 200, 300, 500, 1000, 3000, 10000, 30000)
    xt <- choose_ticks(raw[-1L], x_limits, log1p, 5L)
    yt <- choose_ticks(raw, y_limits, log1p, 5L)
    if (!length(xt)) xt <- round(expm1(median(centers_x)), 1L)
    if (!length(yt)) yt <- round(expm1(median(centers_y)), 1L)
    compact_ticks <- function(x) ifelse(x >= 1000, paste0(x / 1000, "k"), x)
    atlas_axis(1, log1p(xt), compact_ticks(xt), cex.axis = .68)
    atlas_axis(2, log1p(yt), compact_ticks(yt), las = 1, cex.axis = .68)
    if (any(both)) {
      w <- diff(x_limits)
      height <- diff(y_limits)
      bottom <- y_limits[1L] + .13 * height
      top <- y_limits[1L] + .82 * height
      edges <- seq(bottom, top, length.out = length(ramp) + 1L)
      rect(x_limits[2L] + w * .035, head(edges, -1L), x_limits[2L] + w * .078, tail(edges, -1L),
           col = ramp, border = NA, xpd = NA)
      tick_n <- if (maximum < 10) c(1, maximum) else unique(c(1, 10^floor(log10(maximum) / 2), maximum))
      key_y <- bottom + (top - bottom) * log10(tick_n) / log10(maximum)
      text(x_limits[2L] + w * .103, key_y, compact_ticks(tick_n), adj = c(0, .5), cex = .58, xpd = NA)
      text(x_limits[2L] + w * .103, top + .11 * height, "Min. n", adj = c(.5, .5),
           cex = .58, col = ATLAS_MUTED, xpd = NA)
    }
  }

  # (f) Distinguish the direction of the descriptive differences using state colors.
  balance <- data$balance
  if (!NROW(balance) || !any(is.finite(balance$smd))) {
    atlas_empty(6, "Covariate balance", "No defined standardized differences")
  } else {
    short <- c(
      pair_min = "Weakest pair", pair_mid = "Middle pair", pair_max = "Strongest pair",
      recency_min = "Shortest recency", recency_mid = "Middle recency", recency_max = "Longest recency",
      experience_mean = "Mean experience", experience_min = "Min. experience",
      cpc_count = "CPC breadth"
    )
    variable <- sub("_w5$", "", balance$variable)
    label <- unname(short[variable])
    label[is.na(label)] <- balance$label[is.na(label)]
    y <- rev(seq_len(NROW(balance)))
    valid <- is.finite(balance$smd)
    bounds <- range(-.10, .10, balance$smd[valid])
    bounds <- bounds + diff(bounds) * c(-.080, .080)
    atlas_axes(6, bounds, c(.54, length(y) + .46), "Covariate balance",
               "Std. difference (open - filled)", mai = c(.36, .77, .22, .10))
    for (row in c(3, 6, 8)) abline(h = y[row] - .5, col = ATLAS_GRID, lwd = .5)
    abline(v = 0, col = ATLAS_MUTED, lwd = .72, lty = 2)
    direction <- ifelse(balance$smd[valid] >= 0, 1L, 2L)
    segments(0, y[valid], balance$smd[valid], y[valid],
             col = grDevices::adjustcolor(colors[direction], .51), lwd = .94)
    points(balance$smd[valid], y[valid], pch = shapes[direction],
           col = colors[direction], bg = colors[direction], cex = .72, lwd = .70)
    text(bounds[1L] - .05 * diff(bounds), y, label, adj = c(1, .5),
         cex = .64, col = ATLAS_INK, xpd = NA)
    ticks <- ticks_within(bounds, 4L)
    atlas_axis(1, ticks, trimws(formatC(ticks, format = "fg", digits = 2)), cex.axis = .70)
  }
  invisible(NULL)
}
