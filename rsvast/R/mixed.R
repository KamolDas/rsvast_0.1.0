# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

run_mixed <- function(d, cfg) {
  one_pathogen <- function(g, path) {
    g <- g |> dplyr::filter(Drug %in% drugs_with_enough_data(g, cfg$min_n_anova)) |>
      dplyr::mutate(Drug = factor(Drug))
    if (nlevels(g$Drug) < 2 || nrow(g) - nlevels(g$Drug) < 1) return(NULL)

    # Fit on POTENCY (higher = more potent). Letters are reversed below so
    # that "a" = most potent, matching the DMRT letters in Section 8.
    g$potency <- -g$log2_MIC_ratio

    model_type <- "lmer"
    fit <- tryCatch(
      suppressMessages(suppressWarnings(
        lmerTest::lmer(potency ~ Drug + (1 | IsolateKey),
                       data = g, REML = TRUE))),
      error = function(e) NULL)
    if (is.null(fit) || lme4::isSingular(fit)) {
      fit <- stats::lm(potency ~ Drug, data = g)
      model_type <- "lm_fallback"
    }

    emm <- tryCatch(
      if (model_type == "lmer")
        emmeans::emmeans(fit, "Drug", lmer.df = "satterthwaite")
      else emmeans::emmeans(fit, "Drug"),
      error = function(e) NULL)
    if (is.null(emm)) return(NULL)

    tab <- tibble::as_tibble(as.data.frame(summary(emm)))

    # reversed = TRUE  ->  letter "a" goes to the HIGHEST potency estimate.
    cl <- tryCatch(suppressMessages(
                     as.data.frame(multcomp::cld(emm, Letters = letters,
                                                 adjust = "tukey",
                                                 reversed = TRUE))),
                   error = function(e) {
                     warning("Mixed-model letters not available for ", path, ": ",
                             conditionMessage(e), call. = FALSE); NULL })
    tab$mixed_letter <- if (is.null(cl)) NA_character_ else
      stringr::str_trim(cl$.group[match(as.character(tab$Drug),
                                        as.character(cl$Drug))])

    # Direction self-check: the most potent drug must carry an "a".
    if (!is.null(cl) && nrow(tab) > 1) {
      best <- which.max(tab$emmean)
      if (is.na(tab$mixed_letter[best]) || !grepl("a", tab$mixed_letter[best], fixed = TRUE))
        warning("Letter-direction check FAILED for ", path,
                ": the most potent drug does not carry letter 'a'.", call. = FALSE)
    }

    # emmean_log2 uses the same scale as the summary table (higher = more
    # resistant). Confidence limits swap when the sign flips.
    tab |>
      dplyr::transmute(
        Pathogens_spp  = path,
        Drug           = as.character(Drug),
        emmean_log2    = -emmean,
        emmean_potency =  emmean,
        SE             =  SE,
        lower_CL_log2  = -upper.CL,
        upper_CL_log2  = -lower.CL,
        mixed_letter,
        model_type
      )
  }
  res <- lapply(names(split(d, d$Pathogens_spp)), function(nm)
    one_pathogen(d[d$Pathogens_spp == nm, ], nm))
  dplyr::bind_rows(res)
}
