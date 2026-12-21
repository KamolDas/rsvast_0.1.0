test_that("MIC calls follow breakpoints", {
  expect_equal(call_mic(c(0.5, 4, 16), 2, 8), c("S", "I", "R"))
  expect_equal(call_mic(c(1, 4), 2, NA), c("S", "NON-S"))
  expect_equal(call_mic(c(1, 16), NA, 8), c("NON-R", "R"))
  expect_equal(call_mic(1, NA, NA), "NO_BP")
  expect_true(is.na(call_mic(NA_real_, 2, 8)))
})

test_that("zone calls run the other way round", {
  expect_equal(call_zone(c(22, 17, 10), 20, 12), c("S", "I", "R"))
})

test_that("combined call flags disagreement", {
  d <- data.frame(MIC = c(1, 16, 1), Zone = c(10, 25, 25),
                  MIC_S_max = 2, MIC_R_min = 8, Zone_S_min = 20, Zone_R_max = 12)
  out <- add_sir_calls(d)
  expect_equal(out$SIR_final, c("DISCORDANT", "DISCORDANT", "S"))
})

test_that("normalised response is log2(MIC / S breakpoint)", {
  d <- data.frame(MIC = c(1, 4), MIC_S_max = 2, Zone = c(20, 10), Zone_S_min = 20)
  out <- add_normalised_response(d)
  expect_equal(out$log2_MIC_ratio, c(-1, 1))
  expect_equal(out$Zone_ratio, c(1, 0.5))
})
