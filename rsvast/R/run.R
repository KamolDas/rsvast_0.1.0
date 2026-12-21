# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

#' Run the breakpoint-normalised AST analysis
#'
#' Reads a breakpoint table and an isolate-level antimicrobial susceptibility
#' testing (AST) table, matches antibiotic names, calls S/I/R, converts each
#' minimum inhibitory concentration (MIC) to log2(MIC / MIC_S_max), ranks drugs
#' per pathogen (ANOVA with Duncan's test) and with a mixed model, and writes
#' tables, ten figures, figure legends and reproducibility files to `out_dir`.
#'
#' @param bp_file Path to the breakpoint table (`.xlsx`).
#' @param ast_file Path to the isolate-level AST table (`.xlsx`).
#' @param out_dir Folder for all outputs. It is created if needed. There is no
#'   default, so nothing is written unless you choose a folder.
#' @param synonym_file Optional CSV with columns `alias` and `canonical`.
#' @param config Optional named list of settings from [rsv_config()], or a
#'   path to a config script (see [rsv_config()]).
#' @param verbose Print progress messages? Default `TRUE`.
#'
#' @return Invisibly, a list with `cfg` (settings used), `summary` (per
#'   pathogen and drug), `discovery` (triage table) and `out_dir`.
#' @examples
#' bp  <- rsvast_example("Breakpoint_Table_EXAMPLE.xlsx")
#' ast <- rsvast_example("Synthetic_AST_Benchmark.xlsx")
#' \donttest{
#' out <- file.path(tempdir(), "rsvast_demo")
#' res <- run_ast_analysis(bp, ast, out, config = list(fig_formats = "png", fig_dpi = 72),
#'                         verbose = FALSE)
#' head(res$discovery)
#' }
#' @export
run_ast_analysis <- function(bp_file, ast_file, out_dir, synonym_file = NULL,
                             config = list(), verbose = TRUE) {
  old_opt <- options(rsvast.verbose = verbose)
  on.exit(options(old_opt), add = TRUE)

  # Keep the user's random-number stream untouched (figures use jitter).
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  }, add = TRUE)

  cfg <- if (is.character(config) && length(config) == 1) {
    rsv_config(bp_file = bp_file, ast_file = ast_file, out_dir = out_dir,
               synonym_file = synonym_file, config_file = config)
  } else {
    do.call(rsv_config, c(list(bp_file = bp_file, ast_file = ast_file,
                               out_dir = out_dir, synonym_file = synonym_file),
                          config))
  }
  say(cfg$project, " v", cfg$version, "  |  ", cfg$author, ", ", cfg$affiliation)
  set.seed(cfg$seed)
  for (dd in c(cfg$out_dir, cfg$fig_dir, cfg$tbl_dir, cfg$supp_dir))
    dir.create(dd, showWarnings = FALSE, recursive = TRUE)

  say("Step 1/6  Loading and cleaning data")
  inp <- read_inputs(cfg)
  check_duplicates(inp$ast)
  syn <- load_synonyms(cfg)
  ast <- normalise_antibiotics(inp$ast, inp$bp, syn, cfg$fuzzy_max_dist)
  rep_lab <- label_report(ast)
  say("  antibiotic labels needing review: ", sum(rep_lab$please_review),
      "  (see tables/supporting/label_matching_report.csv)")

  say("Step 2/6  Joining breakpoints, calling S/I/R, normalising")
  d <- join_breakpoints(ast, inp$bp) |> add_sir_calls() |> add_normalised_response()
  summ <- make_summary(d)
  sd_ <- stats_data(d)
  say("  ", nrow(d), " tests, ", dplyr::n_distinct(d$IsolateKey), " isolates, ",
      dplyr::n_distinct(d$Pathogens_spp), " pathogens; ",
      nrow(sd_), " tests usable for statistics")
  if (nrow(sd_) == 0) stop("No usable MIC results after joining breakpoints. ",
                           "Check pathogen and antibiotic spelling.", call. = FALSE)

  say("Step 3/6  Statistics: ANOVA + DMRT, mixed models, profile analysis")
  anova_tbl <- run_anova_dmrt(sd_, cfg)
  mixed_tbl <- run_mixed(sd_, cfg)
  inter_tbl <- run_interaction(sd_, cfg)
  prof <- build_profile(sd_, cfg)
  corr <- if (nrow(prof$matrix) >= 2) profile_correlation(prof$matrix, cfg$min_pathogens_profile) else NULL
  pca  <- profile_pca(prof$matrix)

  say("Step 4/6  Writing tables")
  disc <- build_discovery(summ, anova_tbl, mixed_tbl, cfg)
  utils::write.csv(summ, file.path(cfg$tbl_dir, "pathogen_drug_summary.csv"), row.names = FALSE, na = "")
  write_table(anova_tbl, "ANOVA_DMRT_per_pathogen", cfg)
  write_table(mixed_tbl, "MixedModel_emmeans", cfg)
  write_table(inter_tbl, "Interaction_ANOVA", cfg)
  write_table(disc, "Discovery_summary_ANOVA_DMRT", cfg)
  write_table(rep_lab, "label_matching_report", cfg, xlsx = FALSE)
  write_table(d, "all_records_with_calls", cfg, xlsx = FALSE)
  write_table(tibble::as_tibble(prof$matrix, rownames = "Drug"), "profile_matrix", cfg, xlsx = FALSE)
  if (!is.null(corr)) write_table(tibble::as_tibble(corr, rownames = "Drug"), "profile_correlation", cfg, xlsx = FALSE)

  say("Step 5/6  Drawing figures")
  saver <- make_fig_saver(cfg)
  make_figures(list(d = d, summary = summ, anova = anova_tbl, profile = prof,
                    corr = corr, pca = pca), cfg, saver)
  write_legends(saver$legends(), cfg)

  say("Step 6/6  Saving reproducibility files")
  tryCatch(write_repro(cfg, saver),
           error = function(e) warning("Reproducibility files could not be ",
                                       "written (a file may be locked in ",
                                       "Excel): ", conditionMessage(e), call. = FALSE))

  say("Done. Results are in: ", normalizePath(cfg$out_dir))
  if (length(saver$failed()) > 0)
    say("Note: ", length(saver$failed()), " figure(s) skipped (too little data): ",
        paste(saver$failed(), collapse = " | "))
  invisible(list(cfg = cfg, summary = summ, discovery = disc, out_dir = cfg$out_dir))
}
