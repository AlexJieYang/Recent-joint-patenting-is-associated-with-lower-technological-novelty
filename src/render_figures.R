# Render the figure plates from existing model files.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7L) {
  stop("Usage: Rscript render_figures.R INPUT_DIR TABLES_DIR STAGE MIN_ARM THREADS FIRST_YEAR LAST_YEAR",
       call. = FALSE)
}
full_args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", full_args[startsWith(full_args, "--file=")][[1L]])
source_dir <- dirname(normalizePath(script_path, mustWork = TRUE))
for (name in c("figure_data.R", "atlas_highorder_data.R", "atlas_data.R", "atlas_style.R",
               "atlas_collaboration.R", "atlas_novelty.R", "atlas_models.R", "atlas_highorder.R")) {
  source(file.path(source_dir, name), encoding = "UTF-8")
}
if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("Install data.table in the same R environment used for fixest.", call. = FALSE)
}

input_dir <- args[[1L]]
tables_dir <- args[[2L]]
stage <- args[[3L]]
min_arm <- as.integer(args[[4L]])
data.table::setDTthreads(as.integer(args[[5L]]))
first_year <- as.integer(args[[6L]])
last_year <- as.integer(args[[7L]])
figure_dir <- file.path(stage, "figures")
data_dir <- file.path(stage, "figure_data")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

data <- prepare_atlas_data(input_dir, tables_dir, min_arm,
                           figure_data_dir = data_dir, first_year = first_year,
                           last_year = last_year)

raster_type <- if (capabilities("cairo")) {
  "cairo"
} else if (.Platform$OS.type == "windows") {
  "windows"
} else {
  getOption("bitmapType")
}
formats <- c("png", "pdf", "tiff")
if (capabilities("cairo")) {
  formats <- c(formats, "svg")
} else {
  message("SVG export requires an R build with Cairo. PDF remains available as vector output.")
}

render_plate <- function(stem, draw) {
  width <- 183 / 25.4
  height <- 118 / 25.4
  for (fmt in formats) {
    destination <- file.path(figure_dir, paste0(stem, ".", fmt))
    switch(fmt,
      png = grDevices::png(destination, width, height, units = "in", res = 450,
                           type = raster_type, bg = "white", pointsize = 8),
      tiff = grDevices::tiff(destination, width, height, units = "in", res = 450,
                             compression = "lzw", type = raster_type, bg = "white",
                             pointsize = 8),
      pdf = if (capabilities("cairo")) {
        grDevices::cairo_pdf(destination, width, height, family = "sans", bg = "white",
                             pointsize = 8, fallback_resolution = 450)
      } else {
        grDevices::pdf(destination, width, height, family = "Helvetica", paper = "special",
                       pointsize = 8, useDingbats = FALSE, bg = "white")
      },
      svg = grDevices::svg(destination, width, height, family = "sans", bg = "white",
                           pointsize = 8)
    )
    tryCatch(draw(), finally = grDevices::dev.off())
    if (!file.exists(destination) || file.info(destination)$size <= 0) {
      stop(sprintf("The R graphics device did not produce a usable %s.", destination), call. = FALSE)
    }
  }
  paste0(stem, ".png")
}

count <- function(n) format(n, big.mark = ",", trim = TRUE, scientific = FALSE)

plots <- c(
  render_plate("figure_1_collaboration", function() draw_collaboration_atlas(data$collaboration)),
  render_plate("figure_2_novelty", function() draw_novelty_atlas(data$novelty)),
  render_plate("figure_3_regression", function() draw_model_atlas(data$regression)),
  render_plate("figure_4_higher_order", function() draw_highorder_atlas(data$highorder))
)

collaboration <- data$collaboration
writeLines(c(
  "## Figure 1. Inventor collaboration across historical windows",
  "",
  sprintf("Three-inventor U.S. utility grants, %d to %d.", first_year, last_year),
  paste0("**a**, Network states and pooled shares among exact-three-inventor grants with ",
         "complete five-year history. A dotted edge is an absent pair and a filled face ",
         "indicates a prior grant with all three inventors. ",
         "**b**, Annual filled share and open-triangle rate in the same population, on separate ",
         "scales. Remaining grants lack at least one historical pair. ",
         "**c**, Open triangles per 1,000 grants with complete history in all three windows."),
  paste0("**d**, Open-triangle intersections among the ", count(collaboration$n_any_open),
         " grants open in at least one of the three tested windows. The full common-history ",
         "sample contains ", count(collaboration$n_complete_all), " grants. ",
         "Dot rows indicate open status within each lookback, and bar percentages ",
         "use the conditionally open denominator. Impossible open-at-3-and-10-only intersections ",
         "are omitted from the display."),
  paste0("**e**, Window-length reclassification among the ", count(collaboration$n_state_changes),
         " grants whose state changes across the nested windows. Widths are proportional ",
         "to grant counts in this subset and ribbon colors identify the 10-year state. ",
         "Each grant's focal date is held fixed."),
  paste0("**f**, Observed open share for the B2 comparison sample by primary CPC section ",
         "and fixed five-year era. A gray cell contains fewer than ", min_arm,
         " patents in total. The legend is scaled to the range of displayed rates.")
), file.path(figure_dir, "figure_1_collaboration_caption.md"))

writeLines(c(
  "## Figure 2. Technological novelty and covariate overlap",
  "",
  paste0("The B2 comparison sample contains ", count(data$novelty$n), " grants. ",
         "**a**, Grants with at least one novel CPC pair, per 1,000 patents in each network state. ",
         "Exact numerators and denominators are shown for each group."),
  paste0("**b**, Empirical Pr(share >= threshold | share > 0) on a logarithmic share axis. ",
         "**c**, Novelty incidence by fixed five-year grant era, with the number of grants with ",
         "positive novelty in each state below the plot. Display requires at least ", min_arm,
         " grants per state. **d**, Medians and interquartile ranges of positive novelty shares ",
         "by CPC breadth (2–3, 4–5, 6–9 and 10 or more distinct subclasses), with positive-grant counts."),
  paste0("**e**, Hexagonal bins of weakest historical pair count and mean inventor experience ",
         "on log(1+x) scales. Shading shows the smaller state count in shared bins on a log ",
         "scale. Teal and orange outlines indicate open-only and filled-only bins, respectively. ",
         "**f**, Signed standardized mean ",
         "differences (open minus filled) of B2 covariates, using the square root of the ",
         "average of the two variances. Pair counts and inventor experience use log(1+x). ",
         "These comparisons are descriptive.")
), enc2utf8(file.path(figure_dir, "figure_2_novelty_caption.md")), useBytes = TRUE)

writeLines(c(
  "## Figure 3. Regression estimates and comparison support",
  "",
  paste0("**a–c**, Open-minus-filled fixed-effect estimates for CPC novelty share in percentage ",
         "points, with two-sided 95% confidence intervals and a common coefficient scale. Baseline ",
         "models share the B2 sample. Panel a prints point estimates. Counts in b and c are ",
         "grants per fitted specification. ",
         "The first-inventor specification changes the clustering unit. Arrows mark intervals ",
         "beyond the plot limits. Unavailable rows mark specifications without a finite estimate."),
  paste0("**d**, Secondary outcomes use independent scales: percentage points of any novelty ",
         "and the coefficient on log(1 + granted claims). **e**, Bivariate density of open ",
         "and filled grant counts by primary CPC subclass and grant year in B2. Each cell contributes ",
         "once, axis bins double in width on the count scale, and the diagonal marks equal state counts. ",
         "Color shows the number of cells per bin on a log scale. **f**, Exact step curves show the ",
         "fraction of open grants, filled grants and cells retained as the required grant count per ",
         "state rises. Points mark benchmark thresholds. Thresholds summarize sample availability ",
         "without re-estimating the model.")
), enc2utf8(file.path(figure_dir, "figure_3_regression_caption.md")), useBytes = TRUE)
writeLines(c(
  "## Figure 4. Higher-order tendencies within the inventor history",
  "",
  paste0("B2 contains ", count(data$highorder$n), " grants, of which ", count(data$highorder$n_filled),
         " have a filled simplex. Let T be the number of historical grants containing all three inventors and let ",
         "E1 <= E2 <= E3 be the ranked historical pair counts, all measured over the same ",
         "five-year history. Panels a, b, d, e and f focus on filled B2 triples. ",
         "**a**, Empirical distributions of q = T/E1 and 3T/(E1 + E2 + E3). The first measures ",
         "joint grants relative to the weakest edge, while the second measures the share of ",
         "pair-grant incidences that occur on joint grants. The key reports the share at 100% ",
         "for each measure."),
  paste0("**b**, Ternary counts of normalized pair-only activity (Ei - T), shown over the region ",
         "allowed by the ranked edges, using a 1/30 lattice and a log count scale. ",
         "Of the filled grants, ", count(data$highorder$n_residual),
         " have defined compositions and ", count(data$highorder$n_no_residual), " have no pair-only grants. ",
         "**c**, Smallest tested 3-, 5- or 10-year lookback with a joint grant in the B2 sample. ",
         "Classification uses complete histories in all three windows. The strip shows the full ",
         "distribution, and the separate scale enlarges the categories outside the shortest window."),
  paste0("**d**, Shares of filled grants in q bins within each weakest-pair count band. Crosses mark ",
         "structurally impossible combinations. **e**, Descriptive rate of at least one novel CPC ",
         "pair for partial (q < 1) and complete (q = 1) reuse within weakest-pair bands. ",
         "**f**, Median, interquartile and 10th–90th percentile ranges of q by era among filled ",
         "grants with q < 1 and E1 at least two. Panels e and f require at least ", min_arm,
         " grants in each displayed group or era, respectively. Source tables retain counts and rates.")
), enc2utf8(file.path(figure_dir, "figure_4_higher_order_caption.md")), useBytes = TRUE)
writeLines(plots, file.path(stage, "plots.txt"), useBytes = TRUE)
