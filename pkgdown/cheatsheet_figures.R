# Run the R code of the cheat sheet and draw its figures
# -----------------------------------------------------------------------------
#
# The cheat sheet, pkgdown/assets/cheatsheet/twoCoprimary_cheatsheet.html, is
# a single HTML page that pkgdown copies to the site. This script evaluates
# every block of R code of the sheet, in order and in one environment, so
# that the code shown on the sheet is known to run. The lines of a block that
# start with "#>" are the output that the sheet shows: they must all appear,
# in this order, in what the code of the block prints, and the script stops
# with an error otherwise. It then draws the figures of the sheet from the
# objects that the code creates:
#
#   figures/sample_size_rho.png   plot(ss)
#   figures/power_contour.png     plot(ss, type = "power_curve") and
#                                 plot(ss, type = "effect_contour")
#
# Usage, from the package root, with the package installed:
#
#   source("pkgdown/cheatsheet_figures.R")
#   res <- run_cheatsheet()
#
# The result holds the number of blocks, the number of output lines compared,
# the files written and the warnings. Run it before every update of the sheet.
# -----------------------------------------------------------------------------

# The blocks of R code of the sheet, as text.
cheatsheet_code <- function(sheet) {
  page <- paste(readLines(sheet, warn = FALSE, encoding = "UTF-8"),
                collapse = "\n")
  m <- gregexpr('<pre><code class="language-r">[\\s\\S]*?</code></pre>',
                page, perl = TRUE)
  blocks <- regmatches(page, m)[[1]]
  blocks <- sub('^<pre><code class="language-r">', "", blocks)
  blocks <- sub("</code></pre>$", "", blocks)
  unescape <- function(x) {
    x <- gsub("&lt;", "<", x, fixed = TRUE)
    x <- gsub("&gt;", ">", x, fixed = TRUE)
    x <- gsub("&quot;", "\"", x, fixed = TRUE)
    gsub("&amp;", "&", x, fixed = TRUE)
  }
  vapply(blocks, unescape, character(1), USE.NAMES = FALSE)
}

# Lines of code that install packages or open a vignette are not run.
cheatsheet_skip <- function(code) {
  lines <- strsplit(code, "\n", fixed = TRUE)[[1]]
  skip <- grepl("install.packages(", lines, fixed = TRUE) |
    grepl("pak::pak(", lines, fixed = TRUE) |
    grepl("vignette(", lines, fixed = TRUE)
  paste(lines[!skip], collapse = "\n")
}

# The output lines of the sheet must appear in the printed output, in order.
cheatsheet_compare <- function(code, printed, block) {
  lines <- strsplit(code, "\n", fixed = TRUE)[[1]]
  shown <- trimws(sub("^#> ?", "", lines[grepl("^#>", lines)]), "right")
  printed <- trimws(printed, "right")
  position <- 0
  for (line in shown) {
    found <- which(printed == line)
    found <- found[found > position]
    if (length(found) == 0) {
      stop(sprintf("block %d does not print the line: %s", block, line),
           call. = FALSE)
    }
    position <- found[1]
  }
  length(shown)
}

run_cheatsheet <- function(
    sheet = file.path("pkgdown", "assets", "cheatsheet",
                      "twoCoprimary_cheatsheet.html"),
    fig_dir = file.path("pkgdown", "assets", "cheatsheet", "figures")) {
  blocks <- cheatsheet_code(sheet)
  env <- new.env(parent = globalenv())
  warnings <- character(0)
  compared <- 0
  grDevices::pdf(NULL)
  device <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(device), add = TRUE)
  for (i in seq_along(blocks)) {
    message(sprintf("block %d of %d", i, length(blocks)))
    printed <- character(0)
    for (e in parse(text = cheatsheet_skip(blocks[i]))) {
      withCallingHandlers(
        printed <- c(printed, utils::capture.output({
          r <- withVisible(eval(e, envir = env))
          if (r$visible) print(r$value)
        })),
        warning = function(w) {
          warnings <<- c(warnings, sprintf("block %d: %s", i,
                                           conditionMessage(w)))
          invokeRestart("muffleWarning")
        }
      )
    }
    compared <- compared + cheatsheet_compare(blocks[i], printed, i)
  }

  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  draw <- function(file, width, height, code) {
    path <- file.path(fig_dir, file)
    grDevices::png(path, width = width, height = height, units = "in",
                   res = 150, type = "cairo")
    on.exit(grDevices::dev.off())
    code()
    path
  }
  files <- c(
    draw("sample_size_rho.png", 7, 3.6, function() {
      graphics::par(mar = c(4.2, 4.2, 2.2, 0.8))
      # The cairo device of Windows cuts off the end of a rotated label, so the
      # default label is written with a space at its end
      plot(env$ss, ylab = "Sample Size per Group (n) ")
    }),
    draw("power_contour.png", 9, 4.4, function() {
      graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.2, 0.8))
      plot(env$ss, type = "power_curve", cex.main = 1)
      plot(env$ss, type = "effect_contour", cex.main = 1)
    })
  )
  list(blocks = length(blocks), compared = compared, files = files,
       warnings = warnings)
}
