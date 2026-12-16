#' Test for pgx.crosscheckINPUT
# Define the test data
COUNTS <- data.frame(matrix(rnorm(40), nrow = 10))

colnames(COUNTS) <- c("sample1", "sample2", "sample3", "sample4")

rownames(COUNTS) <- paste0("gene", 1:10)

SAMPLES <- data.frame(
  type = c("A", "A", "B", "B"),
  group = c("high", "low", "high", "low")
)

rownames(SAMPLES) <- colnames(COUNTS)

CONTRASTS <- data.frame(
  `type:A_vs_B` = c("A", "A", "B", "B"),
  `group:high_vs_low` = c("high", "low", "high", "low")
)

# TODO: make test work with samples, counts and contrasts above

# Test 2: Check if the function returns a list
test_that("crosscheckINPUT function returns a list", {
  result <- playbase.ingest::pgx.crosscheckINPUT(
    playbase.ingest::read_samples(playbase.ingest::example_file("samples.csv")),
    playbase.ingest::read_counts(playbase.ingest::example_file("counts.csv")),
    playbase.ingest::read_contrasts(playbase.ingest::example_file("contrasts.csv"))
  )
  expect_type(result, "list")
  expect_equal(result$checks, list())
  expect_true(result$PASS)
})

# # Test 3: Check if the function handles non-matching samples
# test_that("crosscheckINPUT function handles non-matching sample and count names", {
#   SAMPLES_mismatch <- SAMPLES
#   rownames(SAMPLES_mismatch)[1] <- "mismatch"
#   suppressWarnings(result <- playbase.ingest::pgx.crosscheckINPUT(SAMPLES_mismatch, COUNTS, CONTRASTS))
#   expect_true(result$PASS)
#   expect_equal(result$checks$e19, c("mismatch", "sample1"))
#   expect_equal(result$checks$e17, c("sample2", "sample3", "sample4", "1", "2", "3", "4"))
# })

# Test 6: Check if the function handles non-matching order of sample and count names
# test_that("crosscheckINPUT function handles non-matching order of sample and count names", {
#   COUNTS_mismatch_order <- COUNTS[, 2:1]
#   result <- playbase.ingest::pgx.crosscheckINPUT(SAMPLES, COUNTS_mismatch_order, CONTRASTS)
#   expect_true(result$PASS)
#   expect_equal(result$checks$e19, c("sample3", "sample4"))
#   expect_equal(result$checks$e17, c("sample1", "sample2", "1", "2", "3", "4"))
# })

#' Test for contrasts_conversion_check

samples6 <- data.frame(
  group = rep(c("ctrl", "dpi3", "dpi7"), each = 2),
  row.names = paste0("s", 1:6)
)
counts6 <- matrix(1:36 * 100, nrow = 6, dimnames = list(paste0("g", 1:6), rownames(samples6)))

test_that("crosscheckINPUT reports samples missing from sample-wise contrasts", {
  contrasts <- data.frame(dpi3_vs_ctrl = samples6$group, row.names = rownames(samples6))
  contrasts[contrasts == "dpi7"] <- NA
  short <- contrasts[1:4, , drop = FALSE]
  result <- playbase.ingest::pgx.crosscheckINPUT(samples6, counts6, short)
  expect_false(result$PASS)
  expect_equal(result$checks$e35, c("s5", "s6"))

  # rows in another order than the samples keep their labels
  reordered <- contrasts[6:1, , drop = FALSE]
  result <- playbase.ingest::pgx.crosscheckINPUT(samples6, counts6, reordered)
  expect_true(result$PASS)
  expect_equal(unname(result$CONTRASTS[, 1]), c("ctrl", "ctrl", "dpi3", "dpi3", NA, NA))
})

test_that("crosscheckINPUT reports comparison groups without samples", {
  labels <- data.frame(
    `group:dpi14_vs_dpi3` = c(NA, NA, "dpi3", "dpi3", NA, NA),
    dpi7_vs_ctrl = c("ctrl", "ctrl", NA, NA, "dpi7", "dpi7"),
    row.names = rownames(samples6), check.names = FALSE
  )
  result <- suppressMessages(playbase.ingest::pgx.crosscheckINPUT(samples6, counts6, labels))
  expect_false(result$PASS)
  expect_equal(result$checks$e36, "group:dpi14_vs_dpi3: dpi14")

  # group-wise -1/0/1 design: a comparison with no +1 group has no samples
  design <- data.frame(
    dpi3_vs_ctrl = c(-1, 1, 0), dpi14_vs_ctrl = c(-1, 0, 0),
    row.names = c("ctrl", "dpi3", "dpi7")
  )
  result <- suppressMessages(playbase.ingest::pgx.crosscheckINPUT(samples6, counts6, design))
  expect_false(result$PASS)
  expect_equal(result$checks$e36, "dpi14_vs_ctrl: dpi14")
})
