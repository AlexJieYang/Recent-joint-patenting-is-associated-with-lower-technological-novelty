# The largest-remainder barycentric bins are the nearest lattice sites. Clip
# their hexagonal cells to the region allowed by the ordering E1 <= E2 <= E3.
highorder_clip_cell <- function(cell, boundary) {
  for (i in seq_len(nrow(boundary))) {
    start <- boundary[i, ]
    direction <- boundary[1L + i %% nrow(boundary), ] - start
    distance <- direction[1L] * (cell[, 2L] - start[2L]) -
      direction[2L] * (cell[, 1L] - start[1L])
    inside <- distance >= -1e-12
    if (all(inside)) next
    previous <- c(nrow(cell), seq_len(nrow(cell) - 1L))
    cell <- do.call(rbind, lapply(seq_len(nrow(cell)), function(j) {
      k <- previous[j]
      vertex <- cell[j, , drop = FALSE]
      if (inside[k] != inside[j]) {
        fraction <- distance[k] / (distance[k] - distance[j])
        crossing <- cell[k, ] + fraction * (vertex - cell[k, ])
        if (inside[j]) rbind(crossing, vertex) else crossing
      } else if (inside[j]) vertex
    }))
    if (is.null(cell)) break
  }
  cell
}

draw_highorder_atlas <- function(data) {
  accent <- "#654D94"
  accent_dark <- "#412E66"
  accent_mid <- "#AA94C5"
  accent_pale <- "#E8DFF0"
  alternative <- "#365E85"
  ramp <- grDevices::colorRampPalette(c("#F5EFF8", "#9A81B9", accent_dark))(101L)
  weak_labels <- c("1", "2", "3-4", "5-9", "10+")
  q_labels <- c("(0,25]", "(25,50]", "(50,75]", "(75,100)", "100")
  percent_axes <- seq(0, 100, 25)
  count_label <- function(n) format(n, big.mark = ",", trim = TRUE, scientific = FALSE)
  percent_label <- function(p) ifelse(p > 0 & p < 0.001, "<0.1%", sprintf("%.1f%%", 100 * p))
  clipped_ticks <- function(x, n = 5L) {
    values <- pretty(x, n = n)
    values[values >= x[1L] & values <= x[2L]]
  }

  atlas_page()

  # a. Distinguish the extent of the interior distribution and the atom at one.
  ecdf <- data$ecdf
  if (!data$n_filled) {
    atlas_empty(1, "Historical triple reuse", "No filled grants")
  } else {
    atlas_axes(1, c(0, 101), c(0, 117), "Historical triple reuse",
               "Normalized triple reuse (%)", "Cumulative grants (%)",
               mai = c(.35, .43, .22, .10))
    segments(0, percent_axes, 100, percent_axes, col = ATLAS_GRID, lwd = .45)
    text(1, 110, "At 100%", adj = c(0, .5), cex = .59, col = ATLAS_MUTED)
    for (i in seq_len(2L)) {
      curve <- ecdf[ecdf$metric == c("q", "r")[i], ]
      curve <- curve[order(curve$value), ]
      color <- c(accent, alternative)[i]
      lines(100 * curve$value, 100 * curve$cdf, type = "s", col = color, lty = i, lwd = 1.35)
      x <- c(26, 65)[i]
      segments(x, 110, x + 6, 110, col = color, lty = i, lwd = 1.35)
      atom <- sum(curve$n_patents[curve$value == 1]) / data$n_filled
      text(x + 8, 110, paste0(c("q", "r")[i], ": ", percent_label(atom)),
           adj = c(0, .5), cex = .66)
    }
    atlas_axis(1, percent_axes)
    atlas_axis(2, percent_axes, las = 1)
  }

  # b. Rotating and enlarging the ordered part makes its bins legible in print.
  composition <- data$ternary
  if (!data$n_residual) {
    atlas_empty(2, "Pair-only composition", "No filled grant has pair-only activity")
  } else {
    height <- sqrt(3) / 2
    boundary <- rbind(c(height / 3, 0), c(height, 0), c(height / 2, .25))
    atlas_axes(2, c(.21, .95), c(-.13, .29), "Pair-only composition",
               mai = c(.08, .10, .22, .07), asp = 1)
    polygon(boundary, col = "#F6F3F9", border = NA)
    for (share in c(.4, .5, .6, .7, .8, .9)) {
      segments(height * share, 0, height * share, min((3 * share - 1) / 2, (1 - share) / 2),
               col = "#DED4E8", lwd = .47)
    }
    x <- height * composition$strong_share
    y <- composition$middle_share + .5 * composition$strong_share - .5
    extent <- max(2, composition$n_patents)
    normalized <- log10(composition$n_patents) / log10(extent)
    angle <- seq(0, 5) * pi / 3
    unit_hex <- cbind(cos(angle), sin(angle)) / (sqrt(3) * data$residual_denominators$grid_resolution)
    for (i in seq_along(x)) {
      cell <- highorder_clip_cell(sweep(unit_hex, 2L, c(x[i], y[i]), "+"), boundary)
      if (!is.null(cell)) polygon(cell, col = ramp[1L + round(100 * normalized[i])],
                                  border = "#F7F4FA", lwd = .33)
    }
    polygon(boundary, border = accent, lwd = .65)
    text(.58, .316, "Weakest / middle / strongest (%)", cex = .63, col = ATLAS_MUTED)
    text(boundary[1:2, 1L], -.014, c("Equal shares", "0 / 0 / 100"),
         adj = c(.5, 1), cex = .61, col = ATLAS_MUTED)
    text(boundary[3L, 1L], .260, "0 / 50 / 50", adj = c(.5, 0), cex = .61, col = ATLAS_MUTED)
    # This key uses counts, with logarithmically spaced positions.
    key_span <- c(.44, .85)
    key_x <- seq(key_span[1L], key_span[2L], length.out = length(ramp) + 1L)
    rect(head(key_x, -1L), -.078, tail(key_x, -1L), -.062, border = NA, col = ramp)
    keys <- 10^seq(0, floor(log10(extent)))
    keys <- unique(c(keys[log10(keys) < .84 * log10(extent)], extent))
    if (length(keys) > 4L) keys <- keys[round(seq(1, length(keys), length.out = 4L))]
    text(key_span[1L] + diff(key_span) * log10(keys) / log10(extent), -.095,
         count_label(keys), cex = .54, col = ATLAS_MUTED)
    text(.25, -.07, "Grants / bin", adj = 0, cex = .59, col = ATLAS_MUTED)
  }

  # c. A composition strip gives the whole distribution. The separate axis
  # magnifies categories outside the shortest lookback.
  recency <- data$recency
  if (!any(is.finite(recency$share))) {
    atlas_empty(3, "Shortest joint-history window", "No eligible grants")
  } else {
    categories <- c("3", "5", "10", "none", "unknown")
    recency <- recency[match(categories, recency$category), ]
    colors <- c(accent_dark, accent_mid, "#B89A64", "#718391", "#C3CBD4")
    values <- 100 * recency$share[-1L]
    y <- 4:1
    maximum <- max(.1, values)
    bounds <- c(0, maximum * 1.29)
    atlas_axes(3, bounds, c(.5, 6.2), "Shortest joint-history window",
               "Share of B2 grants (%)", mai = c(.35, .47, .22, .09))
    ticks <- clipped_ticks(c(0, maximum * 1.08), 4L)
    segments(ticks, .5, ticks, 4.45, col = ATLAS_GRID, lwd = .45)
    atlas_axis(1, ticks)
    atlas_axis(2, y, c("5 years", "10 years", "None", "Unknown"), las = 1)
    edges <- bounds[2L] * c(0, cumsum(recency$share))
    rect(head(edges, -1L), 5.26, tail(edges, -1L), 5.56, col = colors, border = NA)
    text(0, 5.91, paste("3 years", percent_label(recency$share[1L])),
         adj = 0, cex = .65, col = accent_dark, font = 2)
    text(bounds[2L], 5.91, "All grants", adj = 1, cex = .59, col = ATLAS_MUTED)
    segments(0, y, values, y, col = colors[-1L], lwd = 1.36)
    points(values, y, pch = 21, bg = colors[-1L], col = "white", lwd = .55, cex = .80, xpd = TRUE)
    text(values + .047 * maximum, y, percent_label(recency$share[-1L]),
         adj = c(0, .5), cex = .65, col = ATLAS_INK)
  }

  # d. Separate observed zeroes, empty columns, and structurally impossible bins.
  heat <- data$heatmap
  if (!data$n_filled) {
    atlas_empty(4, "Reuse by weakest pair size", "No filled grants")
  } else {
    atlas_axes(4, c(.5, 5.5), c(.5, 5.5), "Triple reuse by weakest pair",
               "Weakest pair (grants)", mai = c(.35, .54, .22, .32))
    x <- heat$weak_index
    y <- heat$q_index
    share <- heat$share_within_weak_bin
    valid <- is.finite(share)
    cell_colors <- rep("white", length(x))
    cell_colors[heat$feasible] <- "#E9EDF0"
    cell_colors[valid] <- ramp[1L + round(100 * sqrt(share[valid]))]
    rect(x - .5, y - .5, x + .5, y + .5, col = cell_colors,
         border = "#E5E1EA", lwd = .44)
    labels <- sprintf("%.1f", 100 * share)
    labels[!is.na(share) & share == 0] <- "0"
    labels[!is.na(share) & share == 1] <- "100"
    labels[!is.na(share) & share > 0 & share < .0005] <- "<0.1"
    labels[!is.na(share) & share < 1 & share > .9995] <- ">99.9"
    text(x[valid], y[valid], labels[valid], cex = .60,
         col = ifelse(sqrt(share[valid]) > .69, "white", ATLAS_INK))
    points(x[!heat$feasible], y[!heat$feasible], pch = 4, cex = .44, col = "#BCC5CD")
    ticks <- c(0, .25, .50, 1)
    key <- seq(.84, 4.98, length.out = length(ramp) + 1L)
    rect(5.61, head(key, -1L), 5.78, tail(key, -1L), col = ramp, border = NA, xpd = NA)
    text(5.87, min(key) + diff(range(key)) * sqrt(ticks), 100 * ticks,
         adj = c(0, .5), cex = .51, col = ATLAS_MUTED, xpd = NA)
    text(5.7, 5.26, "%", cex = .57, col = ATLAS_MUTED, xpd = NA)
    atlas_axis(1, 1:5, weak_labels)
    atlas_axis(2, 1:5, paste0(q_labels, "%"), las = 1, cex.axis = .67)
  }

  # e. Compare q < 1 and q = 1 inside the same prespecified weakest-pair bands.
  rates <- data$novelty_by_weak
  valid <- rates$plotted & is.finite(rates$incidence)
  if (!any(valid)) {
    atlas_empty(5, "Novelty by triple reuse", "No weakest-pair group reaches the minimum count")
  } else {
    rate <- 1000 * rates$incidence
    complete <- rates$reuse == "complete"
    maximum <- max(1, rate[valid])
    bounds <- c(-.02, 1.12) * maximum
    y <- 6 - rates$weak_index + ifelse(complete, .12, -.12)
    atlas_axes(5, bounds, c(.49, 6.18), "Novelty by triple reuse",
               "Novel grants per 1,000", "Weakest pair (grants)", mai = c(.35, .45, .22, .10))
    ticks <- clipped_ticks(c(0, bounds[2L]), 4L)
    segments(ticks, .5, ticks, 5.46, col = ATLAS_GRID, lwd = .45)
    atlas_axis(1, ticks)
    atlas_axis(2, 5:1, weak_labels, las = 1)
    for (bin in seq_along(weak_labels)) {
      comparable <- which(valid & rates$weak_index == bin)
      if (length(comparable) == 2L) {
        segments(rate[comparable[1L]], y[comparable[1L]], rate[comparable[2L]], y[comparable[2L]],
                 col = "#BCC9D0", lwd = .74)
      }
    }
    points(rate[valid], y[valid], pch = 21, col = ifelse(complete[valid], accent_dark, alternative),
           bg = ifelse(complete[valid], accent, "white"), lwd = .98, cex = .88)
    points(maximum * c(.04, .55), rep(5.84, 2), pch = 21, col = c(alternative, accent_dark),
           bg = c("white", accent), lwd = .98, cex = .78)
    text(maximum * c(.10, .61), 5.84, c("q < 1", "q = 1"), adj = c(0, .5), cex = .66)
  }

  # f. Reveal how the non-saturated part of the empirical distribution evolves.
  eras <- data$q_era[order(data$q_era$era_end), ]
  valid <- eras$plot_partial & is.finite(eras$partial_q50)
  if (!any(valid)) {
    atlas_empty(6, "Partial reuse across cohorts", "No cohort reaches the minimum count of q < 1")
  } else {
    years <- eras$era_end
    xlim <- range(years[valid]) + c(-2, 2)
    atlas_axes(6, xlim, c(0, 117), "Partial reuse across cohorts",
               "Five-year period ending", "T/E1 (%)", mai = c(.35, .41, .22, .10))
    segments(xlim[1L], percent_axes, xlim[2L], percent_axes, col = ATLAS_GRID, lwd = .45)
    draw_fan <- function(lower, upper, color) {
      for (run in split(which(valid), cumsum(!valid)[valid])) {
        x <- years[run]
        if (length(run) == 1L) {
          rect(x - 1, 100 * lower[run], x + 1, 100 * upper[run], col = color, border = NA)
        } else {
          polygon(c(x, rev(x)), 100 * c(lower[run], rev(upper[run])), col = color, border = NA)
        }
      }
    }
    draw_fan(eras$partial_q10, eras$partial_q90, accent_pale)
    draw_fan(eras$partial_q25, eras$partial_q75, accent_mid)
    median <- 100 * ifelse(valid, eras$partial_q50, NA_real_)
    lines(years, median, col = accent_dark, lwd = 1.26)
    points(years, median, pch = 21, col = accent_dark, bg = "white", cex = .66, lwd = .95)
    endpoints <- years[years >= min(years[valid]) & years <= max(years[valid])]
    select <- unique(round(seq(1, length(endpoints), length.out = min(length(endpoints), 5L))))
    atlas_axis(1, endpoints[select])
    atlas_axis(2, percent_axes, las = 1)
    key <- xlim[1L] + diff(xlim) * c(.01, .35, .69)
    width <- .057 * diff(xlim)
    rect(key[1:2], 107, key[1:2] + width, 113, col = c(accent_pale, accent_mid), border = NA)
    segments(key[3L], 110, key[3L] + width, 110, col = accent_dark, lwd = 1.26)
    text(key + width + .02 * diff(xlim), 110, c("P10-P90", "P25-P75", "Median"),
         adj = c(0, .5), cex = .59)
  }
  invisible(NULL)
}
