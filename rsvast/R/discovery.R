# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

build_discovery <- function(summ, anova_tbl, mixed_tbl, cfg) {
  a <- anova_tbl |> dplyr::select(Pathogens_spp, Drug, ANOVA_p, DMRT_letter)
  m <- if (nrow(mixed_tbl) > 0)
    mixed_tbl |> dplyr::select(Pathogens_spp, Drug, mixed_emmean_log2 = emmean_log2,
                                mixed_letter, model_type)
  else tibble::tibble(Pathogens_spp = character(), Drug = character(),
                      mixed_emmean_log2 = numeric(), mixed_letter = character(), model_type = character())
  x <- summ |> dplyr::left_join(a, by = c("Pathogens_spp", "Drug")) |>
    dplyr::left_join(m, by = c("Pathogens_spp", "Drug"))
  top  <- !is.na(x$ANOVA_p) & x$ANOVA_p < cfg$alpha & grepl("a", dplyr::coalesce(x$DMRT_letter, ""))
  hs   <- !is.na(x$pct_S) & x$pct_S >= cfg$high_s_cutoff & x$n_SIR >= 3
  hr   <- !is.na(x$pct_R) & x$pct_R >= cfg$high_r_cutoff
  lown <- x$n_tests < cfg$min_n_mixed
  nsa  <- is.na(x$ANOVA_p) | x$ANOVA_p >= cfg$alpha
  flags <- cbind(ifelse(top, "TOP_CLASS", NA), ifelse(hs, "HIGH_%S", NA),
                 ifelse(hr, "HIGH_R", NA), ifelse(lown, "LOW_N", NA),
                 ifelse(nsa, "NS_ANOVA", NA))
  x$Flag <- apply(flags, 1, function(v) paste(stats::na.omit(v), collapse = "; "))
  x |> dplyr::select(Pathogens_spp, Drug, AntibioticClass, n_tests, n_SIR, pct_S, pct_I, pct_R,
                     n_discordant, mean_log2_MIC_ratio, ANOVA_p, DMRT_letter,
                     mixed_emmean_log2, mixed_letter, model_type, Flag)
}
