# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

# Cleans the breakpoint table. One row = one pathogen x antibiotic rule.
tidy_bp <- function(bp) {
  require_cols(bp, c("Pathogens_spp", "Antibiotics", "MIC_S_max", "MIC_R_min",
                     "Zone_S_min", "Zone_R_max"), "Breakpoint table")
  num <- function(x) suppressWarnings(as.numeric(x))
  disk_col <- grep("^Disk_value", names(bp), value = TRUE)[1]   # matches Disk_value_ug too
  for (opt in c("Disk_name", "Note", "AntibioticClass", "Mechanism"))
    if (!opt %in% names(bp)) bp[[opt]] <- NA_character_
  bp |>
    dplyr::transmute(
      Pathogens_spp   = stringr::str_squish(as.character(Pathogens_spp)),
      Antibiotics     = stringr::str_squish(as.character(Antibiotics)),
      Disk_name       = as.character(Disk_name),
      Disk_value_ug   = if (is.na(disk_col)) NA_real_ else num(bp[[disk_col]]),
      MIC_S_max       = num(MIC_S_max),
      MIC_R_min       = num(MIC_R_min),
      Zone_S_min      = num(Zone_S_min),
      Zone_R_max      = num(Zone_R_max),
      CLSI_note       = as.character(Note),
      AntibioticClass = as.character(AntibioticClass),
      Mechanism       = as.character(Mechanism)
    ) |>
    dplyr::filter(!is.na(Pathogens_spp), !is.na(Antibiotics)) |>
    dplyr::mutate(Pathogen_key     = stringr::str_to_lower(Pathogens_spp),
                  Antibiotics_norm = canon_label(Antibiotics))
}

# Cleans the isolate-level AST table. One row = one isolate x antibiotic test.
tidy_ast <- function(ast) {
  require_cols(ast, c("IsolateID", "Pathogens_spp", "Antibiotics_raw"), "AST table")

  # Column detection (v1.0.1): prefer MIC_ug-style names over *_qualifier.
  # WHY: a user who pasted an old "MIC_qualifier" column would otherwise
  #      have the wrong column treated as the numeric MIC.
  mic_candidates <- c("MIC_\u00b5g", "MIC_ug", "MIC_ug_per_mL", "MIC")
  mic_col <- mic_candidates[mic_candidates %in% names(ast)][1]
  if (is.na(mic_col)) {
    cand <- grep("^MIC", names(ast), value = TRUE)
    cand <- cand[!grepl("qualifier", cand, ignore.case = TRUE)]
    mic_col <- if (length(cand)) cand[1] else NA_character_
  }
  zone_candidates <- c("Zone_mm", "Zone")
  zone_col <- zone_candidates[zone_candidates %in% names(ast)][1]
  if (is.na(zone_col)) {
    cand <- grep("^Zone", names(ast), value = TRUE)
    zone_col <- if (length(cand)) cand[1] else NA_character_
  }
  if (is.na(mic_col) && is.na(zone_col))
    stop("AST table needs a MIC column (e.g. MIC_\u00b5g) and/or a Zone_mm column.")
  n <- nrow(ast)
  mic  <- if (!is.na(mic_col)) parse_mic(ast[[mic_col]]) else
    tibble::tibble(MIC = rep(NA_real_, n), MIC_qualifier = rep(NA_character_, n))
  zone <- if (!is.na(zone_col)) suppressWarnings(as.numeric(ast[[zone_col]])) else rep(NA_real_, n)
  note <- if ("Note" %in% names(ast)) as.character(ast$Note) else rep(NA_character_, n)
  out <- dplyr::bind_cols(
    tibble::tibble(
      IsolateID       = as.character(ast$IsolateID),
      Pathogens_spp   = stringr::str_squish(as.character(ast$Pathogens_spp)),
      Antibiotics_raw = stringr::str_squish(as.character(ast$Antibiotics_raw))),
    mic,
    tibble::tibble(Zone = zone, Note = note)
  )
  out |>
    dplyr::filter(!is.na(IsolateID), !is.na(Antibiotics_raw)) |>
    # IsolateKey stays unique even if two pathogens reuse the same IsolateID
    dplyr::mutate(IsolateKey = paste(Pathogens_spp, IsolateID, sep = "|"),
                  Pathogen_key = stringr::str_to_lower(Pathogens_spp))
}

# Renames user columns to the standard names used below.
# map: c(standard_name = "your column name").  required: standard names that
# must be present after renaming.
apply_col_map <- function(df, map, required, label) {
  for (std in names(map)) {
    mine <- map[[std]]
    if (is.na(mine) || !nzchar(mine) || identical(mine, std)) next
    if (!mine %in% names(df)) {
      if (std %in% required)
        stop(label, ": column '", mine, "' (mapped to ", std, ") not found.",
             "\nColumns found: ", paste(names(df), collapse = ", "), call. = FALSE)
      next                                  # optional column, skip quietly
    }
    if (std %in% names(df))
      stop(label, ": cannot rename '", mine, "' to '", std,
           "' because a column called '", std, "' already exists.", call. = FALSE)
    names(df)[names(df) == mine] <- std
  }
  df
}

read_inputs <- function(cfg) {
  for (f in c(cfg$bp_file, cfg$ast_file))
    if (!file.exists(f)) stop("Input file not found: ", f,
                              "\nCheck the paths in your config file.", call. = FALSE)
  say("Reading ", cfg$bp_file)
  bp  <- readxl::read_excel(cfg$bp_file,  sheet = cfg$bp_sheet,  guess_max = 10000)
  say("Reading ", cfg$ast_file)
  ast <- readxl::read_excel(cfg$ast_file, sheet = cfg$ast_sheet, guess_max = 10000)

  bp  <- apply_col_map(bp,  cfg$bp_cols,  cfg$required_bp_cols,  "Breakpoint table")
  ast <- apply_col_map(ast, cfg$ast_cols, cfg$required_ast_cols, "AST table")
  # tidy_bp() looks for a column starting with "Disk_value"; tidy_ast() looks
  # for MIC_ug, MIC_<micro sign>g, MIC_ug_per_mL or MIC.
  list(bp = tidy_bp(bp), ast = tidy_ast(ast))
}

# Warns about duplicate rows in the raw AST table (v1.0.1).
# WHY  : repeated isolate x drug rows in an export silently double-count.
#        A human should decide if they are repeat tests (keep) or a bug (fix).
check_duplicates <- function(ast) {
  dups <- ast |> dplyr::count(IsolateID, Pathogens_spp, Antibiotics_raw) |>
    dplyr::filter(n > 1)
  if (nrow(dups) > 0) {
    show <- seq_len(min(5, nrow(dups)))
    warning("Found ", nrow(dups),
            " isolate x pathogen x antibiotic combination(s) appearing more",
            " than once in the AST table. Common causes: repeat tests or an",
            " export bug. First ", length(show), " shown:",
            paste0("\n  ", dups$IsolateID[show], " / ",
                   dups$Pathogens_spp[show], " / ", dups$Antibiotics_raw[show],
                   collapse = ""),
            call. = FALSE)
  }
  invisible(nrow(dups))
}
