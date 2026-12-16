#' Test for pgx.checkINPUT
# Load the necessary libraries

# Define the common test data
df <- data.frame(matrix(rnorm(20), nrow = 10))

colnames(df) <- c("sample1", "sample2")

rownames(df) <- paste0("gene", 1:10)

# Test 1:
test_that("checkINPUT function returns a list", {
  expect_type(playbase.ingest::pgx.checkINPUT(df, "SAMPLES"), "list")
})

# Test 2:
test_that("checkINPUT function handles non-existent datatype", {
  expect_error(playbase.ingest::pgx.checkINPUT(df, "NON_EXISTENT"))
})

# Test 3:
test_that("checkINPUT function handles duplicated column names", {
  df_dup <- cbind(df, df)
  check_result <- playbase.ingest::pgx.checkINPUT(df_dup, "COUNTS")
  expect_false(check_result$PASS)
  expect_equal(check_result$checks$e6, c("sample1", "sample2"))
})

# Test 4:
test_that("checkINPUT function handles duplicated row names", {
  df_dup <- as.matrix(df)
  rownames(df_dup)[1] <- rownames(df_dup)[2]

  # No pass for samples
  samples_check_result <- playbase.ingest::pgx.checkINPUT(df_dup, "SAMPLES")
  expect_false(samples_check_result$PASS)
  expect_equal(samples_check_result$checks$e1, "gene2")

  # Pass for counts
  counts_check_result <- playbase.ingest::pgx.checkINPUT(df_dup, "COUNTS")
  expect_true(counts_check_result$PASS)
  expect_equal(counts_check_result$checks$e7, "gene2")
})

# Test 5:
test_that("checkINPUT function handles zero count rows", {
  df_zero <- df
  df_zero[c(1, 5), ] <- 0
  check_result <- playbase.ingest::pgx.checkINPUT(df_zero, "COUNTS")
  expect_true(check_result$PASS)
  expect_equal(check_result$checks$e9, c("gene1", "gene5"))
})

# Test 6:
test_that("checkINPUT function handles zero count columns", {
  df_zero <- df
  df_zero[, 1] <- 0
  counts_zero_col_check <- playbase.ingest::pgx.checkINPUT(df_zero, "COUNTS")
  expect_true(counts_zero_col_check$PASS)
  expect_equal(counts_zero_col_check$checks$e10, "sample1")
})

# Test 7:
test_that("checkINPUT function handles valid contrast names", {
  df_contrasts <- df
  colnames(df_contrasts) <- c("sample1_sample2", "sample2_sample3")
  expect_equal(pgx.checkINPUT(df_contrasts, "CONTRASTS")$PASS, FALSE)
})

# Test 8:
test_that("checkINPUT function handles invalid contrast names", {
  df_contrasts <- df
  colnames(df_contrasts) <- c("sample1_sample2", "sample2_sample3")
  expect_equal(playbase.ingest::pgx.checkINPUT(df_contrasts, "CONTRASTS")$PASS, FALSE)
})

test_that("checkINPUT reports what read_counts left out", {
  raw <- data.frame(
    symbol = c("A1BG", "A2M", "AAAS"),
    s1 = c(10, 11, 12), s2 = c("n/a", "21", "22"),
    row.names = c("f1", "f2", "f3")
  )
  counts <- suppressMessages(playbase.ingest::read_counts(raw))
  check_result <- playbase.ingest::pgx.checkINPUT(counts, "COUNTS")
  expect_true(check_result$PASS)
  expect_equal(check_result$checks$e32, "symbol")
  expect_equal(check_result$checks$e33, "s2 (1)")
})

test_that("checkINPUT flags negative raw counts but not log-scale values", {
  counts <- matrix(c(1500, 2000, 3000, 4000, -500, 2500), nrow = 3,
                   dimnames = list(paste0("gene", 1:3), c("s1", "s2")))
  check_result <- playbase.ingest::pgx.checkINPUT(counts, "COUNTS")
  expect_true(check_result$PASS)
  expect_equal(check_result$checks$e34, "s2 (1)")

  npx <- matrix(c(-2.1, 0.5, 3.2, 1.1, -0.7, 2.4), nrow = 3,
                dimnames = list(paste0("protein", 1:3), c("s1", "s2")))
  check_result <- playbase.ingest::pgx.checkINPUT(npx, "COUNTS")
  expect_null(check_result$checks$e34)
  expect_false(is.null(check_result$checks$e29))
})
