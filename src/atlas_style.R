# Figure typography, palette, and layout at 183 mm print width.
ATLAS_OPEN <- "#007D83"
ATLAS_FILLED <- "#A54C1D"
ATLAS_ABSENT <- "#9CA9B5"
ATLAS_INK <- "#172532"
ATLAS_MUTED <- "#4F6271"
ATLAS_GRID <- "#E2E9EE"

atlas_bounds <- function(index) {
  stopifnot(length(index) == 1L, index %in% seq_len(6))
  column <- (index - 1L) %% 3L
  x <- 0.012 + column * 0.328
  row <- if (index <= 3L) c(0.515, 0.989) else c(0.014, 0.500)
  c(x, x + 0.320, row)
}

atlas_frame <- function(bounds, xlim, ylim, mai = c(0, 0, 0, 0), log = "", asp = NA) {
  par(fig = bounds, mai = mai, new = TRUE, xaxs = "i", yaxs = "i",
      col = ATLAS_INK, fg = ATLAS_INK, col.axis = ATLAS_INK, col.lab = ATLAS_INK,
      cex = 1, font = 1, font.axis = 1, font.lab = 1, tcl = -0.18,
      mgp = c(1.48, 0.39, 0), bty = "n", xpd = FALSE, lend = "round")
  plot.new()
  plot.window(xlim = xlim, ylim = ylim, log = log, asp = asp)
  invisible(NULL)
}

atlas_page <- function() {
  par(fig = c(0, 1, 0, 1), mai = rep(0, 4), new = FALSE)
  plot.new()
  invisible(NULL)
}

atlas_axes <- function(index, xlim, ylim, title, xlab = "", ylab = "",
                       mai = c(0.35, 0.40, 0.23, 0.12), log = "", asp = NA) {
  bounds <- atlas_bounds(index)
  atlas_frame(bounds, xlim, ylim, mai, log, asp)
  letter_x <- grconvertX(bounds[1L] + 0.006, from = "ndc", to = "user")
  title_x <- grconvertX(bounds[1L] + 0.025, from = "ndc", to = "user")
  mtext(letters[index], side = 3, line = 0.50, at = letter_x,
        adj = 0, cex = 1.02, font = 2, col = ATLAS_INK)
  mtext(title, side = 3, line = 0.50, at = title_x,
        adj = 0, cex = 0.92, font = 2, col = ATLAS_INK)
  if (nzchar(xlab)) mtext(xlab, side = 1, line = 1.45, cex = 0.79, col = ATLAS_INK)
  if (nzchar(ylab)) mtext(ylab, side = 2, line = 1.55, cex = 0.79, col = ATLAS_INK)
  invisible(NULL)
}

atlas_axis <- function(side, at, labels = TRUE, cex.axis = 0.78, ...) {
  axis(side, at = at, labels = labels, col = "#909EAA", col.ticks = "#909EAA",
       col.axis = ATLAS_INK, lwd = 0.6, lwd.ticks = 0.6, cex.axis = cex.axis, ...)
}

atlas_empty <- function(index, title, detail) {
  atlas_axes(index, c(0, 1), c(0, 1), title, mai = c(0.3, 0.35, 0.23, 0.1))
  labels <- strwrap(detail, width = 34)
  text(0.5, 0.54, paste(labels, collapse = "\n"), col = ATLAS_MUTED, cex = 0.83)
  invisible(NULL)
}
