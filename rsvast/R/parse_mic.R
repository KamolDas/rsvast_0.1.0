# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

#' Parse MIC text into a number and a qualifier
#'
#' Censored values keep their stated number and record the direction in the qualifier, so they can be counted instead of discarded.
#'
#' @param x Character (or numeric) vector of minimum inhibitory concentration (MIC) values such as `">64"`, `"<=0.25"` or `"0.5"`.
#' @return A tibble with columns `MIC` (numeric, the stated value) and `MIC_qualifier` (one of `"="`, `">"`, `">="`, `"<"`, `"<="`, or `NA`).
#' @examples
#' parse_mic(c(">64", "<=0.25", "0.5", NA))
#' @export
# Turns MIC text such as ">64", "<=0.25", "0.5" into a number + a qualifier.
# The number keeps the stated value (e.g. 64 for ">64"); the qualifier
# records that the true MIC is higher/lower, so you can count such results.
parse_mic <- function(x) {
  x <- stringr::str_trim(as.character(x))
  qual <- dplyr::case_when(
    stringr::str_detect(x, "^(>=|\u2265)") ~ ">=",
    stringr::str_detect(x, "^>")           ~ ">",
    stringr::str_detect(x, "^(<=|\u2264)") ~ "<=",
    stringr::str_detect(x, "^<")           ~ "<",
    TRUE                                   ~ "="
  )
  value <- suppressWarnings(
    as.numeric(stringr::str_remove(x, "^[<>=\u2264\u2265]+\\s*")))
  tibble::tibble(MIC = value, MIC_qualifier = ifelse(is.na(value), NA_character_, qual))
}
