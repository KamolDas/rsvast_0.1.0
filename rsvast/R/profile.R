# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

# (b) Interaction test on isolate-level rows (NOT on cell means).
# NOTE: pathogens are not tested against identical drug lists (e.g. vancomycin
# is only tested on Gram-positives), so the design has empty cells. The test
# therefore reflects drugs shared by two or more pathogens; n_drugs in the
# output tells you how many drugs entered the model.
run_interaction <- function(d, cfg) {
  cells <- d |> dplyr::count(Pathogens_spp, Drug) |> dplyr::filter(n >= cfg$min_n_anova)
  ok_drugs <- cells |> dplyr::count(Drug) |> dplyr::filter(n >= 2) |> dplyr::pull(Drug)
  g <- d |> dplyr::semi_join(cells, by = c("Pathogens_spp", "Drug")) |>
    dplyr::filter(Drug %in% ok_drugs) |>
    dplyr::mutate(Drug = factor(Drug), Pathogens_spp = factor(Pathogens_spp))
  empty <- tibble::tibble(term = character(), df_num = numeric(), F_value = numeric(),
                          p_value = numeric(), model = character(),
                          n_obs = integer(), n_drugs = integer(), n_pathogens = integer())
  if (nlevels(g$Drug) < 2 || nlevels(g$Pathogens_spp) < 2) return(empty)

  fit <- tryCatch(
    suppressMessages(suppressWarnings(
      lmerTest::lmer(log2_MIC_ratio ~ Drug * Pathogens_spp + (1 | IsolateKey), data = g))),
    error = function(e) NULL)
  if (!is.null(fit) && !lme4::isSingular(fit)) {
    a <- tryCatch(suppressMessages(as.data.frame(stats::anova(fit))), error = function(e) NULL)
    if (!is.null(a))
      return(tibble::tibble(term = rownames(a), df_num = a$NumDF, F_value = a$`F value`,
                            p_value = a$`Pr(>F)`, model = "lmer (Satterthwaite)",
                            n_obs = nrow(g), n_drugs = nlevels(g$Drug),
                            n_pathogens = nlevels(g$Pathogens_spp)))
  }
  a <- tryCatch(as.data.frame(stats::anova(stats::lm(log2_MIC_ratio ~ Drug * Pathogens_spp, data = g))),
                error = function(e) NULL)
  if (is.null(a)) return(empty)
  a <- a[rownames(a) != "Residuals", ]
  tibble::tibble(term = rownames(a), df_num = a$Df, F_value = a$`F value`,
                 p_value = a$`Pr(>F)`, model = "lm_fallback (sequential SS)",
                 n_obs = nrow(g), n_drugs = nlevels(g$Drug),
                 n_pathogens = nlevels(g$Pathogens_spp))
}

# (a) Drug x pathogen matrix of mean potency.
build_profile <- function(d, cfg) {
  cell <- d |> dplyr::group_by(Drug, Pathogens_spp) |>
    dplyr::summarise(n = dplyr::n(), mean_log2 = mean(log2_MIC_ratio), .groups = "drop") |>
    dplyr::filter(n >= cfg$min_n_anova)
  keep <- cell |> dplyr::count(Drug, name = "n_pathogens") |>
    dplyr::filter(n_pathogens >= cfg$min_pathogens_profile)
  cell <- cell |> dplyr::semi_join(keep, by = "Drug")
  drug_order <- cell |> dplyr::group_by(Drug) |>
    dplyr::summarise(overall = mean(mean_log2), .groups = "drop") |>
    dplyr::arrange(overall)
  cell$Drug <- factor(cell$Drug, levels = rev(drug_order$Drug))
  wide <- cell |> dplyr::select(Drug, Pathogens_spp, mean_log2) |>
    tidyr::pivot_wider(names_from = Pathogens_spp, values_from = mean_log2)
  mat <- as.matrix(wide[, -1, drop = FALSE]); rownames(mat) <- as.character(wide$Drug)
  list(long = cell, matrix = mat)
}

# (c) Correlation between drug profiles (needs enough shared pathogens).
profile_correlation <- function(mat, min_shared) {
  n <- nrow(mat)
  r <- matrix(NA_real_, n, n, dimnames = list(rownames(mat), rownames(mat)))
  for (i in seq_len(n)) for (j in seq_len(n)) {
    if (i == j) { r[i, j] <- 1; next }
    ok <- !is.na(mat[i, ]) & !is.na(mat[j, ])
    if (sum(ok) >= min_shared && stats::sd(mat[i, ok]) > 0 && stats::sd(mat[j, ok]) > 0)
      r[i, j] <- stats::cor(mat[i, ok], mat[j, ok])
  }
  r
}

# (d) PCA of the drug x pathogen matrix (gaps filled with the column mean).
profile_pca <- function(mat) {
  if (nrow(mat) < 3 || ncol(mat) < 2) return(NULL)
  m <- mat
  for (j in seq_len(ncol(m))) m[is.na(m[, j]), j] <- mean(m[, j], na.rm = TRUE)
  m[is.na(m)] <- 0
  stats::prcomp(m, center = TRUE, scale. = FALSE)
}

wilson_ci <- function(x, n, z = 1.96) {
  p <- x / n; den <- 1 + z^2 / n
  centre <- (p + z^2 / (2 * n)) / den
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  tibble::tibble(lo = pmax(0, centre - half), hi = pmin(1, centre + half))
}
