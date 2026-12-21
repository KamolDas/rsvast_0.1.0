test_that("full pipeline runs on the example data", {
  skip_on_cran()
  out <- file.path(tempdir(), "rsvast_test_out")
  res <- run_ast_analysis(
    rsvast_example("Breakpoint_Table_EXAMPLE.xlsx"),
    rsvast_example("Synthetic_AST_Benchmark.xlsx"),
    out, config = list(fig_formats = "png", fig_dpi = 60), verbose = FALSE)
  expect_true(file.exists(file.path(out, "figure_legends.md")))
  expect_gt(nrow(res$discovery), 0)
  expect_true(file.exists(file.path(out, "tables", "Discovery_summary_ANOVA_DMRT.xlsx")))
  unlink(out, recursive = TRUE)
})
