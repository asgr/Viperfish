test_that("get_shark_path builds path from ini config", {
  cfg = tempfile(fileext = ".ini")
  writeLines(c(
    "[execution]",
    "output_directory = /data/out",
    "name_model = my_model",
    "[simulation]",
    "sim_name = mysim"
  ), cfg)
  expect_equal(Viperfish::get_shark_path(cfg), "/data/out/mysim/my_model")
})

test_that("get_shark_path errors on a missing file", {
  expect_error(Viperfish::get_shark_path(file.path(tempdir(), "does_not_exist.ini")))
})
