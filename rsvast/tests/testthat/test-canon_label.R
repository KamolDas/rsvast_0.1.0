test_that("canon_label standardises spelling", {
  expect_equal(canon_label("Pip-Tazo"), "pip/tazo")
  expect_equal(canon_label("TMP / SMX"), "tmp/smx")
  expect_equal(canon_label("_Cipro_"), "cipro")
  expect_equal(canon_label("a//b"), "a/b")
})
