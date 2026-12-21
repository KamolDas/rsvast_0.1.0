# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

make_fig_saver <- function(cfg, legends = default_legends()) {
  saved <- character(0); failed <- character(0)
  list(
    # plot, name (no extension), width and height in inches
    save = function(plot, name, width, height) {
      for (fmt in cfg$fig_formats) {
        ggplot2::ggsave(file.path(cfg$fig_dir, paste0(name, ".", fmt)), plot,
                        width = width, height = height, units = "in", dpi = cfg$fig_dpi)
      }
      saved <<- c(saved, name)
    },
    note_failure = function(name, msg) failed <<- c(failed, paste0(name, ": ", msg)),
    legends = function() legends[intersect(names(legends), saved)],
    failed  = function() failed
  )
}

# Figure height grows with the number of rows (keeps labels readable).
fig_height <- function(n_rows, n_facets = 1) min(30, max(4, 2 + 0.24 * n_rows + 0.35 * n_facets))

# Runs one figure; if it fails (e.g. too little data) the run continues.
try_fig <- function(saver, name, expr) {
  tryCatch({ force(expr); say("  saved ", name) },
           error = function(e) { say("  SKIPPED ", name, " - ", conditionMessage(e))
                                 saver$note_failure(name, conditionMessage(e)) })
}

# Runs one figure; if it fails (e.g. too little data) the run continues.
try_fig <- function(saver, name, expr) {
  tryCatch({ force(expr); say("  saved ", name) },
           error = function(e) { say("  SKIPPED ", name, " - ", conditionMessage(e))
                                 saver$note_failure(name, conditionMessage(e)) })
}

make_figures <- function(res, cfg, saver) {
  d <- res$d; summ <- res$summary; anova_tbl <- res$anova
  prof <- res$profile; corr <- res$corr; pca <- res$pca
  sir_levels <- names(SIR_COLOURS)
  d$SIR_final <- factor(d$SIR_final, levels = sir_levels)
  key_label <- function(x) sub("^.*\\|\\|\\|", "", x)
  n_path <- dplyr::n_distinct(d$Pathogens_spp)

  # ---- Figure 1: DMRT ranking bars ----------------------------------------
  try_fig(saver, "fig01_dmrt_ranking", {
    f <- anova_tbl |> dplyr::filter(!is.na(mean_log2)) |>
      dplyr::group_by(Pathogens_spp) |> dplyr::arrange(mean_log2, .by_group = TRUE) |>
      dplyr::ungroup() |>
      dplyr::mutate(key = paste(Pathogens_spp, Drug, sep = "|||"),
                    key = factor(key, levels = rev(unique(key))),
                    lab_x = ifelse(mean_log2 >= 0, mean_log2 + se, mean_log2 - se),
                    hj = ifelse(mean_log2 >= 0, -0.3, 1.3))
    stopifnot(nrow(f) > 0)
    p <- ggplot(f, aes(mean_log2, key, fill = mean_log2 < 0)) +
      geom_col(width = 0.7) +
      geom_errorbar(aes(xmin = mean_log2 - se, xmax = mean_log2 + se),
                    width = 0.25, orientation = "y", na.rm = TRUE) +
      geom_text(aes(x = lab_x, label = DMRT_letter, hjust = hj), size = 3, na.rm = TRUE) +
      geom_vline(xintercept = 0, linewidth = 0.3) +
      scale_fill_manual(values = c(`TRUE` = "#2E8B57", `FALSE` = "#D62728"), guide = "none") +
      scale_y_discrete(labels = key_label) +
      scale_x_continuous(expand = expansion(mult = 0.15)) +
      facet_grid(Pathogens_spp ~ ., scales = "free_y", space = "free_y") +
      labs(x = "Mean log2(MIC / MIC_S_max)  (left = more potent)", y = NULL) +
      theme_rsv() + theme(strip.text.y = element_text(angle = 0, face = "italic"))
    saver$save(p, "fig01_dmrt_ranking", 8, fig_height(nrow(f), n_path))
  })

  # ---- Figure 2: drug x pathogen heatmap ----------------------------------
  try_fig(saver, "fig02_potency_heatmap", {
    stopifnot(nrow(prof$long) > 0)
    lim <- max(abs(prof$long$mean_log2), na.rm = TRUE)
    p <- ggplot(prof$long, aes(Pathogens_spp, Drug, fill = mean_log2)) +
      geom_tile(colour = "white") +
      geom_text(aes(label = sprintf("%.1f", mean_log2)), size = 3) +
      scale_fill_gradient2(low = "#2E8B57", mid = "white", high = "#D62728",
                           midpoint = 0, limits = c(-lim, lim),
                           name = "mean log2(MIC / MIC_S_max)") +
      labs(x = NULL, y = NULL) + theme_rsv() +
      theme(axis.text.x = element_text(angle = 40, hjust = 1, face = "italic"))
    saver$save(p, "fig02_potency_heatmap", 7.5, fig_height(nlevels(prof$long$Drug)))
  })

  # ---- Figure 3: parallel profiles ----------------------------------------
  try_fig(saver, "fig03_parallel_profiles", {
    stopifnot(nrow(prof$long) > 0)
    p <- ggplot(prof$long, aes(Pathogens_spp, mean_log2, group = Drug, colour = Drug)) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
      labs(x = NULL, y = "Mean log2(MIC / MIC_S_max)", colour = NULL) +
      theme_rsv() + theme(axis.text.x = element_text(angle = 40, hjust = 1, face = "italic"),
                          legend.position = "right")
    saver$save(p, "fig03_parallel_profiles", 9, 5.5)
  })

  # ---- Figure 4: drug-profile correlation ---------------------------------
  try_fig(saver, "fig04_profile_similarity", {
    stopifnot(!is.null(corr), any(!is.na(corr[upper.tri(corr)])))
    cl <- as.data.frame(as.table(corr)); names(cl) <- c("Drug1", "Drug2", "r")
    p <- ggplot(cl, aes(Drug1, Drug2, fill = r)) + geom_tile(colour = "white") +
      geom_text(aes(label = ifelse(is.na(r), "", sprintf("%.2f", r))), size = 2.8) +
      scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                           midpoint = 0, limits = c(-1, 1), na.value = "grey92",
                           name = "Pearson r") +
      labs(x = NULL, y = NULL) + theme_rsv() +
      theme(axis.text.x = element_text(angle = 50, hjust = 1))
    saver$save(p, "fig04_profile_similarity", 8, 7.5)
  })

  # ---- Figure 5: S/I/R stacked bars ---------------------------------------
  try_fig(saver, "fig05_sir_stacked", {
    f <- summ |> dplyr::filter(n_SIR >= 2) |>
      tidyr::pivot_longer(c(pct_S, pct_I, pct_R), names_to = "cat", values_to = "pct") |>
      dplyr::mutate(cat = factor(sub("pct_", "", cat), levels = c("R", "I", "S")))
    stopifnot(nrow(f) > 0)
    p <- ggplot(f, aes(pct, Drug, fill = cat)) + geom_col(width = 0.75) +
      scale_fill_manual(values = SIR_COLOURS[c("S", "I", "R")], name = NULL,
                        breaks = c("S", "I", "R")) +
      facet_grid(Pathogens_spp ~ ., scales = "free_y", space = "free_y") +
      labs(x = "% of interpretable tests", y = NULL) + theme_rsv() +
      theme(strip.text.y = element_text(angle = 0, face = "italic"))
    saver$save(p, "fig05_sir_stacked", 8, fig_height(dplyr::n_distinct(f$Pathogens_spp, f$Drug), n_path))
  })

  # ---- Figure 6: MIC boxplots with breakpoint line ------------------------
  try_fig(saver, "fig06_mic_boxplot", {
    f <- d |> dplyr::filter(!is.na(MIC), MIC > 0)
    stopifnot(nrow(f) > 0)
    bpl <- f |> dplyr::distinct(Pathogens_spp, Drug, MIC_S_max) |> dplyr::filter(!is.na(MIC_S_max))
    p <- ggplot(f, aes(Drug, MIC)) +
      geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", linewidth = 0.3) +
      geom_jitter(aes(colour = SIR_final), width = 0.15, height = 0, size = 1.2, alpha = 0.8) +
      geom_errorbar(data = bpl, aes(x = Drug, ymin = MIC_S_max, ymax = MIC_S_max),
                    width = 0.8, linetype = "dashed", inherit.aes = FALSE) +
      scale_y_log10() +
      scale_colour_manual(values = SIR_COLOURS, drop = TRUE, name = NULL) +
      facet_wrap(~Pathogens_spp, scales = "free_x", ncol = 2) +
      labs(x = NULL, y = "MIC (\u00b5g/mL, log10 scale)") + theme_rsv() +
      theme(axis.text.x = element_text(angle = 55, hjust = 1), strip.text = element_text(face = "bold.italic"))
    saver$save(p, "fig06_mic_boxplot", 11, 3.6 * ceiling(n_path / 2) + 1)
  })

  # ---- Figure 7: zone vs MIC scatter --------------------------------------
  try_fig(saver, "fig07_zone_mic_scatter", {
    f <- d |> dplyr::filter(!is.na(MIC), MIC > 0, !is.na(Zone))
    stopifnot(nrow(f) > 0)
    p <- ggplot(f, aes(MIC, Zone, colour = SIR_final)) +
      geom_point(size = 1.8, alpha = 0.8) + scale_x_log10() +
      scale_colour_manual(values = SIR_COLOURS, drop = TRUE, name = NULL) +
      facet_wrap(~Pathogens_spp, ncol = 2) +
      labs(x = "MIC (\u00b5g/mL, log10 scale)", y = "Zone diameter (mm)") + theme_rsv() +
      theme(strip.text = element_text(face = "bold.italic"))
    saver$save(p, "fig07_zone_mic_scatter", 9, 3.4 * ceiling(n_path / 2) + 1)
  })

  # ---- Figure 8: PCA biplot (+ small variance panel) ----------------------
  try_fig(saver, "fig08_pca_biplot", {
    stopifnot(!is.null(pca))
    var_exp <- 100 * pca$sdev^2 / sum(pca$sdev^2)
    sc <- tibble::as_tibble(pca$x[, 1:2, drop = FALSE]) |>
      dplyr::mutate(Drug = rownames(pca$x))
    ld <- tibble::as_tibble(pca$rotation[, 1:2, drop = FALSE]) |>
      dplyr::mutate(Pathogen = rownames(pca$rotation))
    k <- 0.8 * max(abs(sc$PC1), abs(sc$PC2)) / max(abs(ld$PC1), abs(ld$PC2))
    p1 <- ggplot(sc, aes(PC1, PC2)) +
      geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") +
      geom_segment(data = ld, aes(x = 0, y = 0, xend = PC1 * k, yend = PC2 * k),
                   arrow = arrow(length = unit(0.15, "cm")), colour = "grey50") +
      geom_text(data = ld, aes(PC1 * k * 1.08, PC2 * k * 1.08, label = Pathogen),
                colour = "grey35", size = 3, fontface = "italic", check_overlap = TRUE) +
      geom_point(size = 2.2, colour = "#1F4E79") +
      geom_text(aes(label = Drug), vjust = -0.8, size = 3, check_overlap = TRUE) +
      labs(x = sprintf("PC1 (%.1f%%)", var_exp[1]), y = sprintf("PC2 (%.1f%%)", var_exp[2])) +
      theme_rsv()
    p2 <- ggplot(tibble::tibble(PC = factor(paste0("PC", seq_along(var_exp)), levels = paste0("PC", seq_along(var_exp))),
                                v = var_exp), aes(PC, v)) +
      geom_col(fill = "grey60") + labs(x = NULL, y = "% variance") + theme_rsv()
    saver$save(p1 + p2 + plot_layout(widths = c(3, 1)), "fig08_pca_biplot", 10, 5.5)
  })

  # ---- Figure 9: violin plots ---------------------------------------------
  try_fig(saver, "fig09_violin_potency", {
    keep <- d |> dplyr::count(Pathogens_spp, Drug) |> dplyr::filter(n >= 2)
    f <- d |> dplyr::filter(is.finite(log2_MIC_ratio)) |>
      dplyr::semi_join(keep, by = c("Pathogens_spp", "Drug"))
    stopifnot(nrow(f) > 0)
    p <- ggplot(f, aes(Drug, log2_MIC_ratio)) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_violin(scale = "width", fill = "grey90", colour = "grey50", linewidth = 0.3) +
      geom_jitter(aes(colour = SIR_final), width = 0.12, height = 0, size = 1.1, alpha = 0.8) +
      scale_colour_manual(values = SIR_COLOURS, drop = TRUE, name = NULL) +
      facet_wrap(~Pathogens_spp, scales = "free_x", ncol = 2) +
      labs(x = NULL, y = "log2(MIC / MIC_S_max)") + theme_rsv() +
      theme(axis.text.x = element_text(angle = 55, hjust = 1), strip.text = element_text(face = "bold.italic"))
    saver$save(p, "fig09_violin_potency", 11, 3.6 * ceiling(n_path / 2) + 1)
  })

  # ---- Figure 10: resistance forest plot ----------------------------------
  try_fig(saver, "fig10_resistance_forest", {
    f <- summ |> dplyr::filter(n_SIR >= 2)
    stopifnot(nrow(f) > 0)
    ci <- wilson_ci(f$n_R, f$n_SIR)
    f <- dplyr::bind_cols(f, ci) |> dplyr::mutate(lo = 100 * lo, hi = 100 * hi)
    p <- ggplot(f, aes(pct_R, Drug)) +
      geom_vline(xintercept = 50, linetype = "dotted") +
      geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, orientation = "y", colour = "grey40") +
      geom_point(aes(size = n_SIR), colour = "#B2182B") +
      scale_size_continuous(name = "Interpretable tests", range = c(1.5, 5)) +
      scale_x_continuous(limits = c(0, 100)) +
      facet_grid(Pathogens_spp ~ ., scales = "free_y", space = "free_y") +
      labs(x = "% resistant (Wilson 95% CI)", y = NULL) + theme_rsv() +
      theme(strip.text.y = element_text(angle = 0, face = "italic"))
    saver$save(p, "fig10_resistance_forest", 8, fig_height(nrow(f), n_path))
  })
}
