# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

mic_quantile <- function(x, p) {
  x <- x[!is.na(x)]
  if (length(x) == 0) NA_real_ else as.numeric(stats::quantile(x, p, type = 1))
}

make_summary <- function(d) {
  d |>
    dplyr::group_by(Pathogens_spp, Antibiotics_norm) |>
    dplyr::summarise(
      Drug          = dplyr::first(Drug),
      n_tests       = dplyr::n(),
      n_isolates    = dplyr::n_distinct(IsolateKey),
      n_mic         = sum(!is.na(MIC)),
      n_zone        = sum(!is.na(Zone)),
      n_censored    = sum(MIC_qualifier %in% c(">", "<"), na.rm = TRUE),
      n_discordant  = sum(SIR_final == "DISCORDANT"),
      n_nobp        = sum(SIR_final == "NO_BP"),
      n_S           = sum(SIR_final == "S"),
      n_I           = sum(SIR_final == "I"),
      n_R           = sum(SIR_final == "R"),
      n_SIR         = n_S + n_I + n_R,          # "interpretable" results
      pct_S         = ifelse(n_SIR > 0, 100 * n_S / n_SIR, NA_real_),
      pct_I         = ifelse(n_SIR > 0, 100 * n_I / n_SIR, NA_real_),
      pct_R         = ifelse(n_SIR > 0, 100 * n_R / n_SIR, NA_real_),
      MIC50         = mic_quantile(MIC, 0.5),
      MIC90         = mic_quantile(MIC, 0.9),
      Zone_median   = ifelse(any(!is.na(Zone)), stats::median(Zone, na.rm = TRUE), NA_real_),
      mean_log2_MIC_ratio = ifelse(any(is.finite(log2_MIC_ratio)),
                                   mean(log2_MIC_ratio[is.finite(log2_MIC_ratio)]), NA_real_),
      MIC_S_max     = dplyr::first(MIC_S_max),
      MIC_R_min     = dplyr::first(MIC_R_min),
      Zone_S_min    = dplyr::first(Zone_S_min),
      Zone_R_max    = dplyr::first(Zone_R_max),
      Disk_value_ug = dplyr::first(Disk_value_ug),
      AntibioticClass = dplyr::first(AntibioticClass),
      Mechanism     = dplyr::first(Mechanism),
      CLSI_note     = dplyr::first(CLSI_note),
      .groups = "drop"
    ) |>
    dplyr::arrange(Pathogens_spp, Drug)
}
