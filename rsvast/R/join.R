# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

join_breakpoints <- function(ast, bp) {
  dup <- bp |> dplyr::count(Pathogen_key, Antibiotics_norm) |> dplyr::filter(n > 1)
  if (nrow(dup) > 0) {
    warning("Breakpoint table has duplicate pathogen x antibiotic rows; ",
            "keeping the first of each.")
    bp <- bp |> dplyr::distinct(Pathogen_key, Antibiotics_norm, .keep_all = TRUE)
  }
  unknown_path <- setdiff(unique(ast$Pathogen_key), unique(bp$Pathogen_key))
  if (length(unknown_path) > 0)
    warning("Pathogen name(s) in AST table not found in breakpoint table: ",
            paste(unknown_path, collapse = ", "),
            "  (their results will be NO_BP - check spelling)")

  # One display name per antibiotic, used in every table and figure.
  bp_names <- bp |> dplyr::distinct(Antibiotics_norm, .keep_all = TRUE) |>
    dplyr::select(Antibiotics_norm, Drug_bp = Antibiotics)
  fallback <- ast |> dplyr::group_by(Antibiotics_norm) |>
    dplyr::summarise(Drug_fallback = dplyr::first(Antibiotics_raw), .groups = "drop")

  ast |>
    dplyr::left_join(bp |> dplyr::select(-Pathogens_spp, -Antibiotics),
                     by = c("Pathogen_key", "Antibiotics_norm")) |>
    dplyr::left_join(bp_names, by = "Antibiotics_norm") |>
    dplyr::left_join(fallback, by = "Antibiotics_norm") |>
    dplyr::mutate(Drug = dplyr::coalesce(Drug_bp, Drug_fallback)) |>
    dplyr::select(-Drug_bp, -Drug_fallback)
}
