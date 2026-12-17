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

testthat::test_that("read_annot disambiguates duplicate IDs with an annotation column", {
  file <- tempfile(fileext = ".csv")
  writeLines(c(
    "feature,symbol,s1,s2",
    "A,a1,1,2",
    "A,a2,3,4",
    "B,b,5,6"
  ), file)
  x <- playbase.ingest::read_annot(file)
  testthat::expect_true(is.matrix(x))
  testthat::expect_equal(rownames(x), c("A_a1", "A_a2", "B_b"))
  testthat::expect_equal(unname(x[, "symbol"]), c("a1", "a2", "b"))
})

testthat::test_that("read_annot extracts multi-omics data_type and handles counts-only files", {
  file <- tempfile(fileext = ".csv")
  writeLines(c(
    "feature,symbol,s1,s2",
    "gx:TP53,TP53,1,2",
    "px:P12345,P12345,3,4",
    "mx:C001,C001,5,6"
  ), file)
  x <- suppressMessages(playbase.ingest::read_annot(file))
  testthat::expect_true(is.matrix(x))
  testthat::expect_equal(colnames(x), c("feature", "symbol", "data_type"))
  testthat::expect_equal(unname(x[, "data_type"]), c("gx", "px", "mx"))

  counts_only <- tempfile(fileext = ".csv")
  writeLines(c(
    "feature,s1,s2",
    "gx:TP53,1,2",
    "px:P12345,3,4"
  ), counts_only)
  y <- suppressMessages(playbase.ingest::read_annot(counts_only))
  testthat::expect_true(is.matrix(y))
  testthat::expect_equal(colnames(y), "data_type")
  testthat::expect_equal(unname(y[, "data_type"]), c("gx", "px"))
  testthat::expect_equal(rownames(y), c("gx:TP53", "px:P12345"))
})

testthat::test_that("read_annot returns NULL for a plain numeric-only file", {
  file <- tempfile(fileext = ".csv")
  writeLines(c(
    "feature,s1,s2",
    "TP53,1,2",
    "KRAS,3,4"
  ), file)
  testthat::expect_null(suppressMessages(playbase.ingest::read_annot(file)))
})

testthat::test_that("read_annot extracts uniprot_species suffix", {
  file <- tempfile(fileext = ".csv")
  writeLines(c(
    "feature,symbol,s1",
    "P12345_HUMAN,TP53,1",
    "P23456_MOUSE,KRAS,2",
    "P34567_RAT,ACTB,3"
  ), file)
  x <- suppressMessages(playbase.ingest::read_annot(file))
  testthat::expect_equal(colnames(x), c("feature", "symbol", "uniprot_species"))
  testthat::expect_equal(unname(x[, "uniprot_species"]), c("HUMAN", "MOUSE", "RAT"))
})

testthat::test_that("read_annot extracts PTM positions from suffix and CPTAC-style IDs", {
  suffix_file <- tempfile(fileext = ".csv")
  writeLines(c(
    "feature,symbol,s1",
    "P12345_S267,TP53,1",
    "P23456_T180,AKT1,2",
    "P34567_Y705,STAT3,3"
  ), suffix_file)
  x <- suppressMessages(playbase.ingest::read_annot(suffix_file))
  testthat::expect_equal(colnames(x), c("feature", "symbol", "ptm_position"))
  testthat::expect_equal(unname(x[, "ptm_position"]), c("S267", "T180", "Y705"))

  cptac_file <- tempfile(fileext = ".csv")
  writeLines(c(
    "feature,symbol,s1",
    "sp|P12345|TP53_HUMAN|S267|,TP53,1",
    "sp|P23456|AKT1_HUMAN|T180|,AKT1,2",
    "sp|P34567|STAT3_HUMAN|Y705|,STAT3,3"
  ), cptac_file)
  y <- suppressMessages(playbase.ingest::read_annot(cptac_file))
  testthat::expect_equal(colnames(y), c("feature", "symbol", "ptm_position"))
  testthat::expect_equal(unname(y[, "ptm_position"]), c("S267", "T180", "Y705"))
})

testthat::test_that("read_annot does not treat numeric suffixes as PTM positions", {
  file <- tempfile(fileext = ".csv")
  writeLines(c(
    "feature,symbol,s1",
    "TP53_1,TP53,1",
    "KRAS_2,KRAS,2",
    "MYC_3,MYC,3"
  ), file)
  x <- suppressMessages(playbase.ingest::read_annot(file))
  testthat::expect_false("ptm_position" %in% colnames(x))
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
