# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

# Default settings. File paths have no default: the user supplies them.
.cfg_default <- function() {
  list(
    # ---- who made this (printed into legends and run_metadata.rds) --------
    project      = "rsvast",
    version      = as.character(utils::packageVersion("rsvast")),
    author       = "Kamol Das",
    role         = "Microbiology Graduate, University of Chittagong; Bioinformatician, RSV LAB",
    affiliation  = "RSV LAB / University of Chittagong",
    email        = "kamol.mbio@gmail.com",
    orcid        = "0009-0004-2253-7527",
    github       = "https://github.com/KamolDas/rsvast",

    # ---- input files and sheets -------------------------------------------
    bp_file      = NULL,
    ast_file     = NULL,
    synonym_file = NULL,
    bp_sheet     = 1,
    ast_sheet    = 1,

    # ---- column map: left = names used internally, right = names in YOUR file
    bp_cols = c(
      Pathogens_spp   = "Pathogens_spp",
      Antibiotics     = "Antibiotics",
      MIC_S_max       = "MIC_S_max",
      MIC_R_min       = "MIC_R_min",
      Zone_S_min      = "Zone_S_min",
      Zone_R_max      = "Zone_R_max",
      Disk_name       = "Disk_name",
      Disk_value_ug   = "Disk_value_\u00b5g",
      Note            = "Note",
      AntibioticClass = "AntibioticClass",
      Mechanism       = "Mechanism"
    ),
    ast_cols = c(
      IsolateID       = "IsolateID",
      Pathogens_spp   = "Pathogens_spp",
      Antibiotics_raw = "Antibiotics_raw",
      MIC_ug          = "MIC_\u00b5g",
      Zone_mm         = "Zone_mm",
      Note            = "Note"
    ),
    required_bp_cols  = c("Pathogens_spp", "Antibiotics"),
    required_ast_cols = c("IsolateID", "Pathogens_spp", "Antibiotics_raw"),

    # ---- output ------------------------------------------------------------
    out_dir      = NULL,

    # ---- statistics --------------------------------------------------------
    alpha                 = 0.05,
    min_n_anova           = 2,
    min_n_mixed           = 3,
    min_pathogens_profile = 3,
    high_s_cutoff         = 90,
    high_r_cutoff         = 50,
    fuzzy_max_dist        = 0.10,

    # ---- figures -----------------------------------------------------------
    fig_dpi      = 300,
    fig_formats  = c("pdf", "png", "svg"),

    # ---- repeatability -----------------------------------------------------
    seed         = 2024
  )
}

#' Build a settings list for an rsvast run
#'
#' Returns the default settings merged with any values you supply. Column-map
#' entries (`bp_cols`, `ast_cols`) are merged name by name, so renaming one
#' column does not lose the others.
#'
#' @param ... Settings to override, for example `alpha = 0.01` or
#'   `ast_cols = c(MIC_ug = "MIC")`.
#' @param config_file Optional path to an R script that defines a list called
#'   `CFG_OVERRIDE`. Values given in `...` win over the file.
#'
#' @return A named list of settings, including the derived folders `fig_dir`,
#'   `tbl_dir` and `supp_dir` when `out_dir` is set.
#' @examples
#' cfg <- rsv_config(alpha = 0.01, fig_formats = "png")
#' cfg$alpha
#' @export
rsv_config <- function(..., config_file = NULL) {
  defaults <- .cfg_default()
  user <- list()
  if (!is.null(config_file)) {
    if (!file.exists(config_file)) stop("Config file not found: ", config_file, call. = FALSE)
    env <- new.env(parent = baseenv())
    sys.source(config_file, envir = env)
    if (!exists("CFG_OVERRIDE", envir = env, inherits = FALSE))
      stop("Your config file must define a list called CFG_OVERRIDE.", call. = FALSE)
    user <- env$CFG_OVERRIDE
  }
  user <- utils::modifyList(user, list(...))
  unknown <- setdiff(names(user), names(defaults))
  if (length(unknown) > 0)
    warning("Unknown setting(s) ignored: ", paste(unknown, collapse = ", "), call. = FALSE)
  user <- user[names(user) %in% names(defaults)]
  cfg <- defaults
  for (nm in names(user)) {
    if (nm %in% c("bp_cols", "ast_cols")) {
      merged <- utils::modifyList(as.list(defaults[[nm]]), as.list(user[[nm]]))
      cfg[[nm]] <- unlist(merged)
    } else if (is.null(user[[nm]])) {
      cfg[nm] <- list(NULL)
    } else cfg[[nm]] <- user[[nm]]
  }
  if (!is.null(cfg$out_dir)) {
    cfg$fig_dir  <- file.path(cfg$out_dir, "figures")
    cfg$tbl_dir  <- file.path(cfg$out_dir, "tables")
    cfg$supp_dir <- file.path(cfg$out_dir, "tables", "supporting")
  }
  cfg
}
