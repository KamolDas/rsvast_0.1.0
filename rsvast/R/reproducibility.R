# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

write_repro <- function(cfg, saver) {
  writeLines(utils::capture.output(utils::sessionInfo()),
             file.path(cfg$out_dir, "sessionInfo.txt"))
  pk <- vapply(.rsvast_pkgs, function(p) as.character(utils::packageVersion(p)), character(1))
  meta <- list(
    project = cfg$project, version = cfg$version, author = cfg$author,
    affiliation = cfg$affiliation, run_time = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    r_version = R.version.string, package_versions = pk, config = cfg,
    input_md5 = tools::md5sum(c(cfg$bp_file, cfg$ast_file)),
    figures_failed = saver$failed())
  saveRDS(meta, file.path(cfg$out_dir, "run_metadata.rds"))
  csvs <- list.files(c(cfg$tbl_dir, cfg$supp_dir), pattern = "\\.csv$", full.names = TRUE)
  chk <- tibble::tibble(file = sub(paste0("^", cfg$out_dir, "/?"), "", csvs),
                        md5 = unname(tools::md5sum(csvs)))
  utils::write.csv(chk, file.path(cfg$out_dir, "output_checksums.csv"), row.names = FALSE)
}

# Writes a table as .xlsx (tables/) and a .csv copy (tables/supporting/).
write_table <- function(df, name, cfg, xlsx = TRUE) {
  if (xlsx) writexl::write_xlsx(df, file.path(cfg$tbl_dir, paste0(name, ".xlsx")))
  utils::write.csv(df, file.path(cfg$supp_dir, paste0(name, ".csv")),
                   row.names = FALSE, na = "")
}
