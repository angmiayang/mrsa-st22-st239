# MRSA-FIG-PREVIEW-01-04-20261204; Figure 1 display of the frozen pairwise values.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
root <- normalizePath(args[1], mustWork = TRUE)
out <- normalizePath(args[2], mustWork = TRUE)
stopifnot(out != root, !length(list.files(out, all.files = TRUE, no.. = TRUE)))
for (p in c("ragg", "png", "systemfonts")) stopifnot(requireNamespace(p, quietly = TRUE))
stopifnot(basename(systemfonts::match_fonts("Arial")$path) == "Arial.ttf")
library(grid)

read_tsv <- function(x) read.delim(file.path(root, x), check.names = FALSE)
sha256 <- function(paths) {
  x <- system2("/usr/bin/shasum", c("-a", "256", shQuote(paths)), stdout = TRUE)
  stopifnot(length(x) == length(paths), all(grepl("^[a-f0-9]{64} ", x)))
  substr(x, 1L, 64L)
}
verify <- function(folder, manifest) {
  m <- read_tsv(file.path(folder, manifest))
  paths <- file.path(root, folder, m$path)
  stopifnot(identical(sha256(paths), m$sha256))
  c(file.path(root, folder, manifest), paths)
}
active <- "04_Manuscript/Author_Review_Audit_Corrected_20261204"
previews <- "05_Revision/20261204_Pre_Submission_Review/Figure_Redesign_Preview"
unchanged <- c(verify(active, "Artifact_Manifest.tsv"), verify(previews, "QC/PNG_manifest.tsv"))
before <- sha256(unchanged)

source_path <- file.path(active, "Evidence/Fig2_display_distances.tsv")
distances <- read_tsv(source_path)
cohort <- c("Full cohort", "Overlap-excluded cohort")
n <- c(71L, 28L, 67L, 17L)
lineage <- rep(c("ST22", "ST239"), 2L)
groups <- paste(rep(c("Full cohort", "Overlap-excluded"), each = 2L), lineage, sprintf("(n=%d)", n), sep = "\n")
stopifnot(setequal(distances$group, groups), !anyNA(distances$distance), all(distances$distance %% 1 == 0))
values <- lapply(groups, function(g) distances$distance[distances$group == g])
pairs <- lengths(values)
medians <- vapply(values, median, numeric(1))
stopifnot(identical(pairs, c(2485L, 378L, 2211L, 136L)), all(pairs == choose(n, 2)),
          sum(pairs) == nrow(distances), all(distances$distance >= 0 & distances$distance <= 250),
          identical(medians, c(33, 122.5, 33, 120)))

# ponytail: use the empirical steps only (no smoothing or pair-level inference).
steps <- lapply(values, function(v) {
  u <- sort(unique(v))
  f <- ecdf(v)(u)
  step <- data.frame(x = c(0, rep(u, each = 2L), 250),
                     y = c(0, as.vector(rbind(c(0, head(f, -1L)), f)), 1))
  stopifnot(all(diff(step$x) >= 0), all(diff(step$y) >= 0), step$y[nrow(step)] == 1,
            all(abs(diff(c(0, f)) * length(v) - tabulate(match(v, u), nbins = length(u))) < 1e-9))
  step
})

width <- 170
height <- 85
ink <- "#172635"
muted <- "#4B5D69"
series <- c("#174D78", "#AD6344")
mm <- function(x) unit(x, "mm")
label <- function(x, y, text, size = 9, face = "plain", just = "left", col = ink, rot = 0)
  grid.text(text, mm(x), mm(y), just = just, rot = rot,
            gp = gpar(fontfamily = "Arial", fontsize = size, fontface = face, col = col))
segment <- function(x0, y0, x1, y1, col = ink, lwd = .62, lty = "solid")
  grid.segments(mm(x0), mm(y0), mm(x1), mm(y1), gp = gpar(col = col, lwd = lwd, lty = lty, lineend = "butt"))
draw <- function() {
  for (panel in 1:2) {
    x0 <- c(17.2, 96.1)[panel]
    plot_width <- 68.3
    bottom <- 16.5
    plot_height <- 55.8
    x <- function(v) x0 + plot_width * v / 250
    y <- function(p) bottom + plot_height * p
    label(c(4.7, 87.9)[panel], 79.15, letters[panel], 11.2, "bold")
    label(c(11.1, 94.3)[panel], 79.15, cohort[panel], 11.1, "bold")

    pp <- c(.25, .75, 1)
    segment(x(0), y(pp), x(250), y(pp), "#E4EAEE", .54)
    segment(x(0), y(.5), x(250), y(.5), "#A4B3BC", .76, "dotted")
    segment(x(0), y(0), x(250), y(0), muted, .73)
    segment(x(0), y(0), x(0), y(1), muted, .73)
    xt <- seq(0, 250, 50)
    segment(x(xt), y(0), x(xt), y(0) - 1.1, muted)
    label(x(xt), y(0) - 4.0, as.character(xt), 8.3, just = "centre", col = muted)
    if (panel == 1L) {
      yt <- seq(0, 1, .25)
      segment(x(0) - 1.0, y(yt), x(0), y(yt), muted)
      label(x(0) - 2.2, y(yt), as.character(100 * yt), 8.3, just = "right", col = muted)
    }

    for (j in 1:2) {
      i <- 2L * (panel - 1L) + j
      s <- steps[[i]]
      grid.lines(mm(x(s$x)), mm(y(s$y)), gp = gpar(col = series[j], lwd = 1.55, lty = c("solid", "dashed")[j],
                                                linejoin = "mitre", lineend = "round"))
      mx <- x(medians[i])
      my <- y(.5)
      grid.points(mm(mx), mm(my), pch = c(21, 23)[j], size = mm(2.55),
                  gp = gpar(col = series[j], fill = if (j == 1L) series[j] else "white", lwd = 1.16))
      label(mx + 2.3, my - 3.0, paste(format(medians[i], trim = TRUE), "SNPs"), 8.7, "bold", col = series[j])
      lx <- c(90, 141)[j]
      ly <- if (j == 1L) .926 else ecdf(values[[i]])(lx) - .07
      label(x(lx), y(ly), sprintf("%s · %d genomes", lineage[i], n[i]), 8.55, "bold", col = series[j])
    }
  }
  label(4.25, 44.4, "Pairs at or below SNP count (%)", 9.4, just = "centre", rot = 90)
  label(90.8, 5.2, "Recombination-filtered pairwise core SNPs", 9.5, just = "centre")
}

qc <- file.path(out, "QC")
stopifnot(dir.create(qc))
stem <- "Figure_1_Core_SNP_Diversity"
files <- c(paste0(stem, "_PREVIEW.png"), file.path("QC", paste0(stem, c("_170mm_colour.png", "_170mm_greyscale.png"))))
paths <- file.path(out, files)
render <- function(path, dpi) {
  ragg::agg_png(path, width = width, height = height, units = "mm", res = dpi, background = "white")
  on.exit(dev.off())
  draw()
}
render(paths[1], 600)
render(paths[2], 160)
rgb <- png::readPNG(paths[2])
png::writePNG(.2126 * rgb[, , 1] + .7152 * rgb[, , 2] + .0722 * rgb[, , 3], paths[3], dpi = 160)
pixel <- png::readPNG(paths[1], native = TRUE, info = TRUE)
stopifnot(all(abs(dim(pixel) - c(height, width) / 25.4 * 600) < 1.01),
          length(attr(pixel, "info")$dpi) == 2L, all(abs(attr(pixel, "info")$dpi - 600) < 1),
          identical(before, sha256(unchanged)))
write_tsv <- function(x, file) write.table(x, file.path(qc, file), sep = "\t", quote = FALSE, row.names = FALSE)
write_tsv(data.frame(cohort = rep(cohort, each = 2), lineage = lineage, assemblies = n, pairs = pairs, median_SNPs = medians),
          "Figure_1_panel_checks.tsv")
write_tsv(data.frame(path = source_path, sha256 = sha256(file.path(root, source_path))), "Figure_1_inputs.tsv")
write_tsv(data.frame(path = files, sha256 = sha256(paths), bytes = file.size(paths)), "Figure_1_PNG_manifest.tsv")
writeLines(c(capture.output(sessionInfo()), "", "One R process and one numerical-library thread; no upstream analyses run."),
           file.path(qc, "Figure_1_R_session.txt"))
cat(sprintf("%s: %d × %d px at 600 dpi; %d retained panel entries; active package and earlier previews matched pre-render SHA-256.\n",
            basename(paths[1]), ncol(pixel), nrow(pixel), sum(pairs)))
