#' Read counts, samples and contrasts files from a folder
#'
#' Picks the first file whose name matches
#' "count|expression|abundance|concentration|intensity", "sample" and
#' "contrast|comparison" respectively.
#'
#' @param dir Folder to search.
#' @param pattern Optional regular expression to pre-filter file names.
#' @return List with \code{counts}, \code{samples} and \code{contrasts}
#'   (NULL for any file not found).
#' @export
read_files <- function(dir = ".", pattern = NULL) {
  ff <- dir(dir, pattern = pattern)
  file1 <- head(grep("count|expression|abundance|concentration|intensity",
    ff,
    value = TRUE
  ), 1)
  file2 <- head(grep("sample", ff, value = TRUE), 1)
  file3 <- head(grep("contrast|comparison", ff, value = TRUE), 1)
  counts <- samples <- contrasts <- NULL
  if (length(file1)) counts <- read_counts(file.path(dir, file1))
  if (length(file2)) samples <- read_samples(file.path(dir, file2))
  if (length(file3)) contrasts <- read_contrasts(file.path(dir, file3))

  list(
    counts = counts,
    samples = samples,
    contrasts = contrasts
  )
}

#' Read counts data from file
#'
#' @param file Path to the file, or a matrix/data frame already read.
#' @param first Logical. Keep only the first of multiple feature names
#'   (separated by ";", "," or "|").
#' @param unique Logical. Make duplicated row names unique by appending a number.
#' @param paste_char Unused; kept for backward compatibility.
#'
#' @details Reads the table with \code{read.as_matrix()}. Leading annotation
#' columns (mostly text, or names like gene/id/compound/position) are dropped.
#' Text cells in the sample columns are read as missing values (NA); numbers
#' written with thousands separators (1,234) are read when the file's decimal
#' mark is a point. When row names are duplicated, the annotation column that
#' best disambiguates them is pasted onto the row names.
#'
#' What was dropped or read as missing is kept for \code{pgx.checkINPUT()},
#' which reports it: the dropped column names in the
#' \code{"annotation_columns"} attribute, and the number of text cells per
#' sample column in the \code{"text_cells"} attribute. Neither is set when
#' nothing was dropped or read as missing.
#'
#' @return Numeric matrix (features x samples).
#'
#' @examples
#' \dontrun{
#' counts <- read_counts(playbase.ingest::example_file("counts.csv"))
#' }
#' @export
read_counts <- function(file, first = FALSE, unique = FALSE, paste_char = "_") {
  dec <- "."
  if (is.character(file)) {
    df <- read.as_matrix(file, as.char = FALSE)
    dec <- detect_decimal(file)
    if (dec == "," && detect_delim(file) == ",") dec <- "."
  } else if (is.matrix(file) || is.data.frame(file)) {
    df <- file
  } else {
    message("[read_counts] ERROR: Input must be filename or matrix")
    return(NULL)
  }

  ## Read the text columns as numbers once. A column is annotation when most
  ## of its values are text, or when its name says so; a sample column with a
  ## few stray text cells ("n/a", "-") stays a sample column.
  is.text <- if (is.data.frame(df)) {
    !vapply(df, is.numeric, logical(1))
  } else {
    rep(!is.numeric(df), ncol(df))
  }
  values <- vector("list", ncol(df))
  n.text <- n.number <- stats::setNames(numeric(ncol(df)), colnames(df))
  for (j in which(is.text)) {
    x <- as.character(df[, j])
    values[[j]] <- parse_numbers(x, dec)
    missing <- is.na(values[[j]])
    n.number[j] <- sum(!missing)
    n.text[j] <- sum(!trimws(x[missing]) %in% c(NA, "", "NA", "na", "NaN"))
  }
  xannot.names <- "gene|^id$$|metabolite|compound|position|phospo.*site" ## possible numeric annotations
  is.xannot <- grepl(xannot.names, tolower(colnames(df)))
  char.cols <- which(n.text > n.number | is.xannot)
  last.charcol <- tail(char.cols, 1)

  ## NEED RETHINK. if the rownames are not unique, and some more
  ## character columns exists, then search for best column and paste
  ## after rownames.
  if (length(char.cols) > 0 && sum(duplicated(rownames(df)))) {
    ndup <- sapply(char.cols, function(k) {
      sum(duplicated(paste0(rownames(df), "_", df[, k])))
    })
    sel <- names(which.min(ndup))
    rownames(df) <- paste0(rownames(df), "_", df[, sel])
  }

  ## As expression values we take all columns after the last annotation
  ## column (if any).
  keep <- seq_len(ncol(df)) > max(0, last.charcol)
  dropped <- colnames(df)[!keep]
  if (length(dropped)) {
    message("[read_counts] extra annotation columns = ", paste(dropped, collapse = " "))
  }
  if (any(is.text[keep])) {
    kept <- which(keep)
    for (j in kept[!is.text[kept]]) values[[j]] <- as.numeric(df[, j])
    counts <- matrix(unlist(values[kept]), nrow(df),
      dimnames = list(rownames(df), colnames(df)[kept])
    )
  } else {
    counts <- df[, keep, drop = FALSE]
  }
  text.cells <- n.text[keep & n.text > 0]
  if (length(dropped)) attr(counts, "annotation_columns") <- dropped
  if (length(text.cells)) attr(counts, "text_cells") <- text.cells

  ## when multiple feature names, should we take only first feature?
  if (first) rownames(counts) <- first_feature(rownames(counts))

  ## if rownames are duplicated, we append a number behing
  if (unique) rownames(counts) <- make_unique(rownames(counts))
  return(counts)
}

## Numbers in one column of a table, NA for cells that are not numbers.
## Thousands separators are read only when the decimal mark is a point
## ("1,234" -> 1234); with a decimal comma "1,5" is 1.5.
#' @noRd
parse_numbers <- function(x, dec = ".") {
  values <- suppressWarnings(as.numeric(x))
  retry <- which(is.na(values) & !is.na(x))
  if (length(retry)) {
    y <- x[retry]
    if (dec == ",") {
      y <- sub(",", ".", y, fixed = TRUE)
    } else {
      grouped <- grepl("^[-+]?[0-9]{1,3}(,[0-9]{3})+(\\.[0-9]*)?$", y)
      y[grouped] <- gsub(",", "", y[grouped], fixed = TRUE)
    }
    values[retry] <- suppressWarnings(as.numeric(y))
  }
  values
}

#' Read samples data from file
#'
#' @param file Path to input sample data file. Should be a matrix with samples as rows and metadata as columns.
#'
#' @return dataframe the file with the data
#' @details This function reads the sample matrix with the meta-data information
#' of the counts and converts it to a dataframe.
#'
#' @examples
#' samples <- read_samples(playbase.ingest::example_file("samples.csv"))
#' @export
read_samples <- function(file) {
  df <- read.as_matrix(file)
  is_valid <- validate_samples(df)
  if (!is_valid) message("[read_samples] WARNING: Samples file has errors")
  return(as.data.frame(df))
}

#' Read contrasts data from file
#'
#' @param file string. path to file
#'
#' @return matrix. the file with the data
#'
#' @examples
#' contrasts <- read_contrasts(playbase.ingest::example_file("contrasts.csv"))
#' @export
read_contrasts <- function(file) {
  df <- read.as_matrix(file)
  is_valid <- validate_contrasts(df)
  if (!is_valid) message("[read_contrasts] WARNING: Contrasts file has errors")
  return(df)
}

#' Read gene/probe annotation file
#'
#' Keeps the annotation (character) columns and drops trailing numeric
#' columns such as intensities. Duplicated row names get the best
#' disambiguating column pasted on. When the feature names encode a
#' multi-omics prefix (\code{gx:}, \code{px:}, ...), a UniProt species
#' mnemonic suffix, or a PTM position, those are added as the
#' \code{data_type}, \code{uniprot_species} and \code{ptm_position}
#' columns.
#'
#' @param file Path to the file, or a matrix/data frame already read.
#' @param unique Unused; kept for backward compatibility.
#' @return Annotation matrix with features in rows, or NULL when the file has
#'   no annotation columns and its feature names carry none of that metadata.
#'   A counts-only file whose feature names do encode metadata returns a
#'   matrix with just the inferred column(s).
#' @export
read_annot <- function(file, unique = TRUE) {
  if (is.character(file)) {
    ## we read without rownames because we want to retain full header
    df <- read.as_matrix(file, row.names = NULL)
    rownames(df) <- df[, 1]
  } else if (is.matrix(file) || is.data.frame(file)) {
    df <- file
  } else {
    message("[read_annot] ERROR: input not valid.")
    return(NULL)
  }
  df <- as.matrix(df)

  ## add column title
  if (colnames(df)[1] == "") colnames(df)[1] <- "row.names"

  ## determine last character column
  df1 <- type.convert(data.frame(head(df, 20), check.names = FALSE), as.is = TRUE)
  col.type <- sapply(df1, class)
  xannot.names <- "gene|symbol|protein|compound|title|description|name|position"
  is.xannot <- grepl(xannot.names, tolower(colnames(df)))
  char.cols <- which(col.type == "character" | is.xannot)
  char.cols
  last.charcol <- tail(char.cols, 1)
  last.charcol

  ## if the rownames are not unique, and some more character columns
  ## exists, then search for best column and paste after rownames
  ## (first column). Done before dropping columns, and on the matrix so
  ## repeated row names are not made unique by data.frame().
  if (sum(duplicated(df[, 1])) && length(char.cols) > 1) {
    cand <- setdiff(char.cols, 1L)
    ndup <- sapply(cand, function(k) {
      sum(duplicated(paste0(df[, 1], "_", df[, k])))
    })
    names(ndup) <- colnames(df)[cand]
    ndup
    sel <- names(which.min(ndup))[1]
    rownames(df) <- paste0(rownames(df), "_", df[, sel])
  }

  ## drop numerical columns (these can be intensities). We check if we
  ## have equal or more than two columns. First column are rownames.
  if (length(char.cols) && last.charcol >= 2) {
    df <- df[, 1:last.charcol, drop = FALSE]
  } else {
    df <- df[, 0, drop = FALSE]
  }

  ## extend gene annotation table with prefix/postfix information
  probes <- rownames(df)
  n <- length(probes)
  has.ptm_position <- n > 0 && mean(
    grepl("_[STYKRNC][0-9]+$|[|][STYKRNC][0-9]+([|]|$)", probes)
  ) > 0.33
  has.uniprot_species <- n > 0 && mean(grepl("_[9A-Z]{3,5}$", probes)) > 0.88
  has.multiomics <- n > 0 && mean(grepl("^[A-Za-z][A-Za-z0-9]*:", probes)) > 0.88

  if (has.multiomics) {
    message("multi-omics detected in feature names")
    df <- cbind(df, data_type = sub(":.*", "", probes))
  }
  if (has.uniprot_species) {
    message("uniprot_species detected in feature names")
    df <- cbind(df, uniprot_species = sub(".*_", "", probes))
  }
  if (has.ptm_position) {
    message("ptm_position detected in feature names")
    df <- cbind(df, ptm_position = extract_ptm_position(probes))
  }

  ## if null or empty return NULL
  if (is.null(df) || NCOL(df) == 0) return(NULL)

  return(df)
}

## Extract the PTM site from feature names such as P12345_S267 or a
## CPTAC-style sp|P12345|GENE_HUMAN|S267| token.
#' @noRd
extract_ptm_position <- function(probes) {
  pos <- rep(NA_character_, length(probes))
  suffix <- grepl("_[STYKRNC][0-9]+$", probes)
  pos[suffix] <- sub(".*_", "", probes[suffix])
  pipe <- !suffix & grepl("[|][STYKRNC][0-9]+([|]|$)", probes)
  pos[pipe] <- vapply(
    strsplit(probes[pipe], "|", fixed = TRUE),
    function(tokens) {
      hit <- grep("^[STYKRNC][0-9]+$", tokens, value = TRUE)
      if (length(hit)) hit[1] else NA_character_
    },
    character(1)
  )
  pos
}

#' First name of multi-feature IDs
#'
#' @param x Character vector of feature IDs, possibly holding several names
#'   separated by ";", "," or "|".
#' @return Character vector with the first name of each ID.
#' @export
first_feature <- function(x) {
  unname(sapply(strsplit(x, split = "[;,\\|]"), "[[", 1))
}
