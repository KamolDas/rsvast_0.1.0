# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

# Progress messages. Silence with options(rsvast.verbose = FALSE).
say <- function(...) {
  if (isTRUE(getOption("rsvast.verbose", TRUE)))
    message(format(Sys.time(), "[%H:%M:%S] "), ...)
  invisible(NULL)
}

# Stops with a friendly message if columns are missing.
require_cols <- function(df, needed, label) {
  gone <- setdiff(needed, names(df))
  if (length(gone) > 0)
    stop(label, " is missing column(s): ", paste(gone, collapse = ", "),
         "\nColumns found: ", paste(names(df), collapse = ", "), call. = FALSE)
}

# Colours used for each S/I/R state (same in every figure).
SIR_COLOURS <- c(
  "S" = "#2E8B57", "I" = "#F28E2B", "R" = "#D62728",
  "DISCORDANT" = "#7B3FA0", "NON-S" = "#E3B505", "NON-R" = "#8C564B",
  "NO_BP" = "grey60", "NO_CALL" = "grey80"
)

theme_rsv <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey92", colour = "grey60"),
      strip.text       = element_text(face = "bold"),
      plot.title       = element_text(face = "bold"),
      legend.position  = "bottom"
    )
}

# Packages recorded in run_metadata.rds.
.rsvast_pkgs <- c(
  "readxl", "dplyr", "tidyr", "stringr", "tibble", "ggplot2",
  "agricolae", "multcomp", "multcompView", "emmeans", "lme4", "lmerTest",
  "patchwork", "writexl", "svglite", "stringdist"
)

#' Path to a file shipped with rsvast
#'
#' @param file File name inside `inst/extdata`. If `NULL`, the file names are listed.
#' @return A file path (character), or the available file names when `file` is `NULL`.
#' @examples
#' rsvast_example()
#' rsvast_example("Synthetic_AST_Benchmark.xlsx")
#' @export
rsvast_example <- function(file = NULL) {
  dir <- system.file("extdata", package = "rsvast")
  if (is.null(file)) return(list.files(dir))
  path <- file.path(dir, file)
  if (!file.exists(path)) stop("No such example file: ", file, call. = FALSE)
  path
}
