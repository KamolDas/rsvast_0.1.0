# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

#' Standardise an antibiotic label
#'
#' @param x Character vector of antibiotic names.
#' @return Character vector: lower case, no spaces, with `_` and `-` replaced by `/`.
#' @examples
#' canon_label(c("Pip-Tazo", "TMP / SMX", "Ciprofloxacin"))
#' @export
# Step 1: one standard spelling (lower case, no spaces, "_" and "-" -> "/").
canon_label <- function(x) {
  x |>
    stringr::str_to_lower() |>
    stringr::str_replace_all("[_\\-]", "/") |>
    stringr::str_remove_all("\\s+") |>
    stringr::str_replace_all("/+", "/") |>
    stringr::str_remove_all("^/|/$")
}

# Step 2: common abbreviations -> full names. Extend this by adding rows to
# templates/antibiotic_synonyms_TEMPLATE.csv (columns: alias, canonical).
default_synonyms <- function() {
  tibble::tribble(
    ~alias,         ~canonical,
    "TMP/SMX",      "Trimethoprim/Sulfamethoxazole",
    "SXT",          "Trimethoprim/Sulfamethoxazole",
    "Cotrimoxazole","Trimethoprim/Sulfamethoxazole",
    "Co-trimoxazole","Trimethoprim/Sulfamethoxazole",
    "Cipro",        "Ciprofloxacin",
    "CIP",          "Ciprofloxacin",
    "Amox",         "Amoxicillin",
    "Amp",          "Ampicillin",
    "Gentamycin",   "Gentamicin",
    "Mero",         "Meropenem",
    "Imi",          "Imipenem",
    "Vanco",        "Vancomycin",
    "Pip/Tazo",     "Piperacillin/Tazobactam",
    "TZP",          "Piperacillin/Tazobactam",
    "ATM/AVI",      "Aztreonam/Avibactam"
  )
}

load_synonyms <- function(cfg) {
  syn <- default_synonyms()
  if (!is.null(cfg$synonym_file) && file.exists(cfg$synonym_file)) {
    user <- utils::read.csv(cfg$synonym_file, stringsAsFactors = FALSE,
                            encoding = "UTF-8")
    if (all(c("alias", "canonical") %in% names(user))) {
      user <- tibble::as_tibble(user[, c("alias", "canonical")])
      user <- user[!is.na(user$alias) & nzchar(user$alias) &
                     !grepl("^#", user$alias), ]
      syn <- dplyr::bind_rows(user, syn)   # user rows win (they come first)
    } else warning("Synonym file needs columns: alias, canonical (ignored).")
  }
  syn |> dplyr::mutate(alias_key = canon_label(alias),
                       canonical_key = canon_label(canonical)) |>
    dplyr::distinct(alias_key, .keep_all = TRUE)
}
