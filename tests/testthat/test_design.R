source(testthat::test_path("..", "..", "R", "kd_functions.R"))
root <- testthat::test_path("..", "..")

test_that("sample sheet is a balanced 2x2 design with explicit reference levels", {
  s <- read_samples(file.path(root, "config", "samples.tsv"))
  expect_equal(nrow(s), 12)
  expect_true(all(table(s$group) == 3))
  expect_equal(levels(s$group)[1], "CTRL")
  expect_equal(levels(s$siANGPTL3)[1], "no")
  expect_equal(levels(s$siPCSK9)[1], "no")
})

test_that("a sheet whose factorial columns disagree with group is rejected", {
  s <- fread(file.path(root, "config", "samples.tsv"), colClasses = "character")
  s[sample == "A3_1", siANGPTL3 := "no"]
  f <- tempfile(fileext = ".tsv"); fwrite(s, f, sep = "\t")
  expect_error(read_samples(f), "disagree")
})

test_that("run manifest: 4 lanes x 2 reads per sample, valid md5, every sample covered", {
  s <- read_samples(file.path(root, "config", "samples.tsv"))
  r <- fread(file.path(root, "config", "runs.tsv"))
  expect_equal(nrow(r), 96)
  expect_setequal(unique(r$sample), s$sample)
  expect_true(all(r[, .N, by = sample]$N == 8))
  expect_true(all(grepl("^[0-9a-f]{32}$", r$md5)))
  expect_false(anyDuplicated(r$url) > 0)
  expect_true(all(grepl("^https://", r$url)))
})
