testthat::test_that("read_counts works", {
  counts <- playbase.ingest::read_counts(
    playbase.ingest::example_file("counts.csv")
  )
  testthat::expect_equal(nrow(counts), 7439)
})

testthat::test_that("read_samples works", {
  samples <- playbase.ingest::read_samples(playbase.ingest::example_file("samples.csv"))
  testthat::expect_equal(nrow(samples), 18)
})

testthat::test_that("read_contrasts works", {
  contrasts <- playbase.ingest::read_contrasts(playbase.ingest::example_file("contrasts.csv"))
  testthat::expect_equal(nrow(contrasts), 6)
})

testthat::test_that("read_counts keeps sample columns with stray text cells", {
  file <- tempfile(fileext = ".csv")
  writeLines(c(
    "feature,symbol,s1,s2,s3",
    "f1,A1BG,10,n/a,30",
    "f2,A2M,11,\"1,234\",31",
    "f3,AAAS,12,22,abc",
    "f4,ABCA1,13,23,33"
  ), file)
  counts <- suppressMessages(playbase.ingest::read_counts(file))
  testthat::expect_equal(colnames(counts), c("s1", "s2", "s3"))
  testthat::expect_equal(unname(counts[, "s2"]), c(NA, 1234, 22, 23))
  testthat::expect_equal(attr(counts, "annotation_columns"), "symbol")
  testthat::expect_equal(attr(counts, "text_cells"), c(s2 = 1, s3 = 1))
})
