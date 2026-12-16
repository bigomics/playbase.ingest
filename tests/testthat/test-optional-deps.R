## Heavy packages are Suggests: the upload core must run with Imports only.
## These checks read the package itself, so a new `pkg::fn()` call without a
## guard fails here.

heavy <- c(
  "AnnotationDbi", "ArrayExpress", "Biobase", "GEOquery", "msa",
  "MultiAssayExperiment", "OlinkAnalyze", "org.Hs.eg.db", "R.utils",
  "recount", "Seurat", "SummarizedExperiment"
)

ns_env <- asNamespace("playbase.ingest")

test_that("heavy packages are Suggests, not Imports", {
  desc <- read.dcf(system.file("DESCRIPTION", package = "playbase.ingest"),
    fields = c("Imports", "Suggests")
  )
  split_pkgs <- function(x) trimws(sub("\\(.*", "", strsplit(x, ",")[[1]]))
  imports <- split_pkgs(desc[, "Imports"])
  suggests <- split_pkgs(desc[, "Suggests"])
  expect_length(intersect(heavy, imports), 0)
  expect_true(all(heavy %in% suggests))
})

test_that("NAMESPACE imports no heavy package", {
  ns <- readLines(system.file("NAMESPACE", package = "playbase.ingest"))
  imports <- grep("^import", ns, value = TRUE)
  for (pkg in heavy) expect_false(any(grepl(pkg, imports, fixed = TRUE)), info = pkg)
})

test_that("every function calling `pkg::` for a heavy pkg guards that pkg", {
  ## A function that names a heavy package must itself check for it with
  ## `.require_pkgs()` (hard stop) or `requireNamespace()` (optional fallback).
  uses <- function(body_text, pkg) grepl(paste0("\\b", pkg, "::"), body_text)
  guards <- function(body_text, pkg) {
    grepl(paste0("\\.require_pkgs\\([^)]*\"", pkg, "\""), body_text) ||
      grepl(paste0("requireNamespace\\(\"", pkg, "\""), body_text)
  }
  unguarded <- character()
  for (nm in ls(ns_env, all.names = TRUE)) {
    f <- get(nm, envir = ns_env)
    if (!is.function(f)) next
    txt <- paste(deparse(body(f)), collapse = "\n")
    for (pkg in heavy) {
      if (uses(txt, pkg) && !guards(txt, pkg)) {
        unguarded <- c(unguarded, paste0(nm, " -> ", pkg))
      }
    }
  }
  expect_equal(unguarded, character())
})

test_that(".require_pkgs names the function and the missing package", {
  expect_invisible(playbase.ingest:::.require_pkgs("stats", "f"))
  expect_error(
    playbase.ingest:::.require_pkgs("notInstalledPkg", "read_x"),
    "read_x\\(\\) needs the 'notInstalledPkg' package; install it"
  )
  expect_error(
    playbase.ingest:::.require_pkgs(c("notA", "notB", "stats"), "g"),
    "'notA', 'notB' packages; install them"
  )
})

test_that("light upload readers do not need heavy packages", {
  ## Fails in a library without the heavy packages if a light path reaches one.
  counts <- playbase.ingest::read_counts(playbase.ingest::example_file("counts.csv"))
  samples <- playbase.ingest::read_samples(playbase.ingest::example_file("samples.csv"))
  m <- playbase.ingest::read.as_matrix(playbase.ingest::example_file("counts.csv"))
  expect_true(is.matrix(counts) || inherits(counts, "Matrix"))
  expect_gt(nrow(samples), 0)
  expect_equal(dim(m), dim(counts))
  expect_s3_class(playbase.ingest::PGX_CHECKS, "data.frame")
  chk <- playbase.ingest::pgx.checkINPUT(counts, "COUNTS")
  expect_type(chk, "list")
})

test_that("read_Olink_NPX stops with a clear message without OlinkAnalyze", {
  skip_if(requireNamespace("OlinkAnalyze", quietly = TRUE), "OlinkAnalyze installed")
  expect_error(playbase.ingest::read_Olink_NPX("x.csv"), "needs the 'OlinkAnalyze' package")
})

test_that("GEO readers stop with a clear message without GEOquery", {
  skip_if(requireNamespace("GEOquery", quietly = TRUE), "GEOquery installed")
  expect_error(
    playbase.ingest::pgx.getGEOexperimentInfo("GSE1234"),
    "needs the 'GEOquery' package"
  )
})
