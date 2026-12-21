test_that("rsv_config merges overrides and column maps", {
  cfg <- rsv_config(alpha = 0.01, ast_cols = c(MIC_ug = "MIC"), out_dir = "x")
  expect_equal(cfg$alpha, 0.01)
  expect_equal(unname(cfg$ast_cols["MIC_ug"]), "MIC")
  expect_equal(unname(cfg$ast_cols["IsolateID"]), "IsolateID")
  expect_equal(cfg$fig_dir, file.path("x", "figures"))
})

test_that("unknown settings warn", {
  expect_warning(rsv_config(not_a_setting = 1), "Unknown setting")
})

test_that("config file must define CFG_OVERRIDE", {
  f <- tempfile(fileext = ".R")
  writeLines("x <- 1", f)
  expect_error(rsv_config(config_file = f), "CFG_OVERRIDE")
  writeLines("CFG_OVERRIDE <- list(alpha = 0.1)", f)
  expect_equal(rsv_config(config_file = f)$alpha, 0.1)
})
