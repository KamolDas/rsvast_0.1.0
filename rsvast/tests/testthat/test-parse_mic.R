test_that("parse_mic splits value and qualifier", {
  r <- parse_mic(c(">64", "<=0.25", "0.5", "\u22654", NA, "abc"))
  expect_equal(r$MIC, c(64, 0.25, 0.5, 4, NA, NA))
  expect_equal(r$MIC_qualifier, c(">", "<=", "=", ">=", NA, NA))
})

test_that("parse_mic accepts numeric input", {
  r <- parse_mic(c(1, 2))
  expect_equal(r$MIC, c(1, 2))
  expect_equal(r$MIC_qualifier, c("=", "="))
})
