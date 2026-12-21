# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

drugs_with_enough_data <- function(g, min_n) {
  g |> dplyr::count(Drug) |> dplyr::filter(n >= min_n) |> dplyr::pull(Drug)
}

run_anova_dmrt <- function(d, cfg) {
  one_pathogen <- function(g, path) {
    g <- g |> dplyr::filter(Drug %in% drugs_with_enough_data(g, cfg$min_n_anova)) |>
      dplyr::mutate(Drug = factor(Drug))
    if (nrow(g) == 0) return(NULL)
    st <- g |> dplyr::group_by(Drug) |>
      dplyr::summarise(n = dplyr::n(), mean_log2 = mean(log2_MIC_ratio),
                       se = stats::sd(log2_MIC_ratio) / sqrt(dplyr::n()), .groups = "drop") |>
      dplyr::mutate(Drug = as.character(Drug), Pathogens_spp = path,
                    ANOVA_p = NA_real_, DMRT_letter = NA_character_)
    if (nlevels(g$Drug) < 2 || nrow(g) - nlevels(g$Drug) < 1) return(st)

    # Duncan puts "a" on the HIGHEST mean, so we test potency = -log2 ratio.
    g$potency <- -g$log2_MIC_ratio
    fit <- stats::aov(potency ~ Drug, data = g)
    p <- summary(fit)[[1]][["Pr(>F)"]][1]
    st$ANOVA_p <- p
    lt <- tryCatch({
      dm <- agricolae::duncan.test(fit, "Drug", alpha = cfg$alpha, group = TRUE,
                                   console = FALSE)
      tibble::tibble(Drug = rownames(dm$groups),
                     letter = as.character(dm$groups$groups))
    }, error = function(e) tibble::tibble(Drug = character(), letter = character()))
    st$DMRT_letter <- lt$letter[match(st$Drug, lt$Drug)]
    if (is.na(p) || p >= cfg$alpha) st$DMRT_letter <- "NS"
    st
  }
  res <- lapply(names(split(d, d$Pathogens_spp)), function(nm)
    one_pathogen(d[d$Pathogens_spp == nm, ], nm))
  dplyr::bind_rows(res) |>
    dplyr::select(Pathogens_spp, Drug, n, mean_log2, se, ANOVA_p, DMRT_letter) |>
    dplyr::arrange(Pathogens_spp, mean_log2)
}
