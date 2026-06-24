#!/usr/bin/env Rscript

# Convert a Seurat .rds/.rds.gz object to a 10x-style RNA count directory.
# This is useful for GEO datasets such as GSE198809 where the processed files
# are Seurat RDS objects rather than mtx/h5ad files.

suppressPackageStartupMessages({
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("The R package 'Matrix' is required. Install it in your R environment.")
  }
})

parse_args <- function(argv) {
  args <- list(
    rds = NULL,
    outdir = NULL,
    assay = "RNA",
    layer = "counts",
    source_name = "gse198809_cd4",
    sample_col = "auto",
    prefix = ""
  )
  i <- 1
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (!startsWith(key, "--")) {
      stop(sprintf("Unexpected positional argument: %s", key))
    }
    name <- sub("^--", "", key)
    if (!(name %in% names(args))) {
      stop(sprintf("Unknown argument: %s", key))
    }
    if (i == length(argv)) {
      stop(sprintf("Missing value for argument: %s", key))
    }
    args[[name]] <- argv[[i + 1]]
    i <- i + 2
  }
  if (is.null(args$rds) || is.null(args$outdir)) {
    stop("Required arguments: --rds <file.rds.gz> --outdir <directory>")
  }
  args
}

msg <- function(...) {
  cat(sprintf(...), "\n")
}

load_seurat_namespace <- function() {
  if (requireNamespace("SeuratObject", quietly = TRUE)) {
    suppressPackageStartupMessages(library(SeuratObject))
    return("SeuratObject")
  }
  if (requireNamespace("Seurat", quietly = TRUE)) {
    suppressPackageStartupMessages(library(Seurat))
    return("Seurat")
  }
  stop("Need either the R package 'SeuratObject' or 'Seurat' to read a Seurat RDS. Try: install.packages('SeuratObject') or install.packages('Seurat')")
}

format_hex <- function(raw_vec, max_n = 32) {
  if (length(raw_vec) == 0) {
    return("")
  }
  raw_vec <- raw_vec[seq_len(min(length(raw_vec), max_n))]
  paste(sprintf("%02x", as.integer(raw_vec)), collapse = " ")
}

raw_to_printable <- function(raw_vec, max_n = 160) {
  if (length(raw_vec) == 0) {
    return("")
  }
  raw_vec <- raw_vec[seq_len(min(length(raw_vec), max_n))]
  ints <- as.integer(raw_vec)
  ints[ints == 0L] <- 32L
  txt <- suppressWarnings(intToUtf8(ints, multiple = FALSE))
  gsub("[^[:print:]\t ]", ".", txt)
}

read_bytes <- function(path, n = 512) {
  con <- file(path, open = "rb")
  on.exit(close(con), add = TRUE)
  readBin(con, what = "raw", n = n)
}

is_gzip_magic <- function(raw_vec) {
  length(raw_vec) >= 2L && as.integer(raw_vec[[1]]) == 0x1f && as.integer(raw_vec[[2]]) == 0x8b
}

looks_like_html <- function(raw_vec) {
  txt <- tolower(raw_to_printable(raw_vec, max_n = 256))
  grepl("<html|<!doctype html|<head|<body|404 not found|forbidden|access denied|error", txt)
}

try_read_rds <- function(expr, label) {
  tryCatch(
    list(ok = TRUE, value = force(expr), error = NULL, label = label),
    error = function(e) list(ok = FALSE, value = NULL, error = conditionMessage(e), label = label)
  )
}

gunzip_to_temp <- function(path, suffix = ".rds") {
  tmp <- tempfile(fileext = suffix)
  in_con <- gzfile(path, open = "rb")
  out_con <- file(tmp, open = "wb")
  on.exit(close(in_con), add = TRUE)
  on.exit(close(out_con), add = TRUE)
  repeat {
    buf <- readBin(in_con, what = "raw", n = 1024L * 1024L)
    if (length(buf) == 0L) {
      break
    }
    writeBin(buf, out_con)
  }
  tmp
}

read_rds_any <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("Input RDS file does not exist: %s", path))
  }
  size <- file.info(path)$size
  msg("[diagnostic] RDS path: %s", normalizePath(path, mustWork = FALSE))
  msg("[diagnostic] RDS size: %s bytes", format(size, big.mark = ","))
  if (is.na(size) || size < 1024) {
    stop(sprintf(
      "Input file is too small to be the GSE198809 CD4 Seurat object (%s bytes). Delete it and re-download with OVERWRITE_DOWNLOAD=1.",
      size
    ))
  }

  first <- read_bytes(path, n = 512)
  msg("[diagnostic] first bytes: %s", format_hex(first, max_n = 24))
  if (looks_like_html(first)) {
    stop(paste(
      "Input file looks like HTML/text, not a Seurat RDS.",
      "This usually means the GEO download was an error page or partial file.",
      "Delete the file and rerun with OVERWRITE_DOWNLOAD=1. Preview:",
      raw_to_printable(first, max_n = 220),
      sep = "\n"
    ))
  }

  attempts <- list()
  attempts[[length(attempts) + 1L]] <- try_read_rds(readRDS(path), "readRDS(path)")

  if (is_gzip_magic(first)) {
    attempts[[length(attempts) + 1L]] <- try_read_rds({
      con <- gzfile(path, open = "rb")
      on.exit(close(con), add = TRUE)
      readRDS(con)
    }, "readRDS(gzfile(path))")

    # External .gz files from GEO can occasionally need one explicit gunzip
    # before readRDS sees the inner RDS stream. If the decompressed file is
    # itself gzip, gunzip once more and try again.
    tmp1 <- tryCatch(gunzip_to_temp(path, suffix = ".rds"), error = function(e) e)
    if (!inherits(tmp1, "error")) {
      attempts[[length(attempts) + 1L]] <- try_read_rds(readRDS(tmp1), "gunzip once -> readRDS(tmp)")
      first_tmp1 <- read_bytes(tmp1, n = 512)
      msg("[diagnostic] after one gunzip first bytes: %s", format_hex(first_tmp1, max_n = 24))
      if (looks_like_html(first_tmp1)) {
        stop(paste(
          "After gunzip, the file looks like HTML/text rather than RDS.",
          "Delete it and re-download with OVERWRITE_DOWNLOAD=1. Preview:",
          raw_to_printable(first_tmp1, max_n = 220),
          sep = "\n"
        ))
      }
      if (is_gzip_magic(first_tmp1)) {
        tmp2 <- tryCatch(gunzip_to_temp(tmp1, suffix = ".rds"), error = function(e) e)
        if (!inherits(tmp2, "error")) {
          attempts[[length(attempts) + 1L]] <- try_read_rds(readRDS(tmp2), "gunzip twice -> readRDS(tmp)")
          first_tmp2 <- read_bytes(tmp2, n = 512)
          msg("[diagnostic] after two gunzips first bytes: %s", format_hex(first_tmp2, max_n = 24))
        }
      }
    } else {
      msg("[diagnostic] explicit gunzip failed: %s", conditionMessage(tmp1))
    }
  }

  for (a in attempts) {
    if (isTRUE(a$ok)) {
      msg("[diagnostic] RDS read succeeded with: %s", a$label)
      return(a$value)
    }
    msg("[diagnostic] RDS read failed with %s: %s", a$label, a$error)
  }

  stop(paste(
    "Could not read the input as a Seurat RDS.",
    "Most likely causes:",
    "1. The file is a partial/corrupt download.",
    "2. The file is an HTML error page saved as .rds.gz.",
    "3. The file was resumed from an incompatible earlier partial download.",
    "Fix: remove the file and rerun with OVERWRITE_DOWNLOAD=1 SKIP_DOWNLOAD=0, or download it again with curl -L --fail.",
    sprintf("File: %s", path),
    sprintf("Size: %s bytes", format(size, big.mark = ",")),
    sprintf("First bytes: %s", format_hex(first, max_n = 32)),
    sep = "\n"
  ))
}

available_assays <- function(obj) {
  out <- character()
  try({ out <- names(obj@assays) }, silent = TRUE)
  out
}

get_assay_matrix <- function(obj, assay, layer) {
  assays <- available_assays(obj)
  if (length(assays) > 0 && !(assay %in% assays)) {
    msg("[warn] assay '%s' not found. Available assays: %s", assay, paste(assays, collapse = ", "))
    if ("RNA" %in% assays) {
      assay <- "RNA"
    } else {
      assay <- assays[[1]]
    }
    msg("[warn] using assay '%s'", assay)
  }

  # Seurat v5 uses layer=; Seurat v3/v4 uses slot=.
  mat <- NULL
  err <- NULL
  tryCatch({
    mat <- SeuratObject::GetAssayData(obj, assay = assay, layer = layer)
  }, error = function(e) {
    err <<- conditionMessage(e)
  })
  if (is.null(mat)) {
    tryCatch({
      mat <- SeuratObject::GetAssayData(obj, assay = assay, slot = layer)
    }, error = function(e) {
      err <<- paste(err, conditionMessage(e), sep = " | ")
    })
  }

  # Fall back to normalized data if counts are absent. The downstream Python
  # builder will report integer_like_fraction, so you can catch this.
  if (is.null(mat) && layer != "data") {
    msg("[warn] could not retrieve assay=%s layer/slot=%s: %s", assay, layer, err)
    msg("[warn] falling back to layer/slot='data'")
    tryCatch({
      mat <- SeuratObject::GetAssayData(obj, assay = assay, layer = "data")
    }, error = function(e) {
      tryCatch({
        mat <<- SeuratObject::GetAssayData(obj, assay = assay, slot = "data")
      }, error = function(e2) {
        stop(sprintf("Could not retrieve counts or data matrix from assay '%s': %s / %s", assay, conditionMessage(e), conditionMessage(e2)))
      })
    })
  }

  if (is.null(mat)) {
    stop(sprintf("Could not retrieve assay matrix for assay=%s layer/slot=%s", assay, layer))
  }
  if (!inherits(mat, "sparseMatrix")) {
    mat <- Matrix::Matrix(as.matrix(mat), sparse = TRUE)
  }
  list(matrix = mat, assay = assay)
}

make_unique <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x == ""] <- "NA"
  make.unique(x, sep = "-")
}

choose_sample_col <- function(meta, requested) {
  if (!is.null(requested) && requested != "auto") {
    if (!(requested %in% colnames(meta))) {
      stop(sprintf("Requested --sample-col '%s' is not in metadata. Available columns include: %s", requested, paste(head(colnames(meta), 30), collapse = ", ")))
    }
    return(requested)
  }
  candidates <- c(
    "Sample", "sample", "orig.ident", "orig_ident", "donor", "donor_id",
    "participant", "participant_id", "patient", "patient_id", "subject",
    "subject_id", "individual", "individual_id", "biosample", "library",
    "library_id", "GSM", "gsm", "geo_accession"
  )
  hit <- candidates[candidates %in% colnames(meta)]
  if (length(hit) > 0) {
    return(hit[[1]])
  }
  NA_character_
}

gzip_file <- function(path) {
  gz <- paste0(path, ".gz")
  if (file.exists(gz)) {
    file.remove(gz)
  }
  status <- suppressWarnings(system2("gzip", args = c("-f", path)))
  if (!identical(status, 0L)) {
    stop(sprintf("gzip failed for %s. Make sure gzip is available on PATH.", path))
  }
  gz
}

main <- function() {
  args <- parse_args(commandArgs(trailingOnly = TRUE))
  ns <- load_seurat_namespace()
  msg("[R] loaded namespace: %s", ns)
  msg("[load] %s", args$rds)
  obj <- read_rds_any(args$rds)
  msg("[load] object classes: %s", paste(class(obj), collapse = ", "))

  pulled <- get_assay_matrix(obj, assay = args$assay, layer = args$layer)
  mat <- pulled$matrix
  assay_used <- pulled$assay

  gene_names <- make_unique(rownames(mat))
  cell_names <- make_unique(colnames(mat))
  rownames(mat) <- gene_names
  colnames(mat) <- cell_names

  outdir <- normalizePath(args$outdir, mustWork = FALSE)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  meta <- NULL
  try({ meta <- obj@meta.data }, silent = TRUE)
  if (is.null(meta) || nrow(meta) == 0) {
    meta <- data.frame(row.names = cell_names)
  }
  meta <- as.data.frame(meta, stringsAsFactors = FALSE)
  if (!all(cell_names %in% rownames(meta))) {
    msg("[warn] metadata row names do not exactly match matrix cell names; keeping available metadata and filling missing rows")
    fixed <- data.frame(row.names = cell_names)
    common <- intersect(cell_names, rownames(meta))
    if (length(common) > 0) {
      fixed[common, colnames(meta)] <- meta[common, , drop = FALSE]
    }
    meta <- fixed
  } else {
    meta <- meta[cell_names, , drop = FALSE]
  }

  meta$cell_id <- cell_names
  meta$source <- args$source_name
  sample_col <- choose_sample_col(meta, args$sample_col)
  if (!is.na(sample_col)) {
    meta$Sample <- as.character(meta[[sample_col]])
    msg("[meta] using Sample column from metadata: %s", sample_col)
  } else {
    meta$Sample <- args$source_name
    msg("[meta] no sample-like metadata column found; using Sample=%s", args$source_name)
  }
  meta$seurat_assay_used <- assay_used
  meta$input_rds <- normalizePath(args$rds, mustWork = FALSE)

  prefix <- args$prefix
  matrix_path <- file.path(outdir, paste0(prefix, "matrix.mtx"))
  barcodes_path <- file.path(outdir, paste0(prefix, "barcodes.tsv"))
  features_path <- file.path(outdir, paste0(prefix, "features.tsv"))
  metadata_path <- file.path(outdir, "cell_metadata.tsv")

  msg("[write] matrix genes x cells: %s x %s", format(nrow(mat), big.mark = ","), format(ncol(mat), big.mark = ","))
  Matrix::writeMM(mat, file = matrix_path)
  write.table(cell_names, file = barcodes_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  features <- data.frame(gene_id = gene_names, gene_symbol = gene_names, feature_type = "Gene Expression")
  write.table(features, file = features_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.table(meta, file = metadata_path, sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

  matrix_gz <- gzip_file(matrix_path)
  barcodes_gz <- gzip_file(barcodes_path)
  features_gz <- gzip_file(features_path)
  metadata_gz <- gzip_file(metadata_path)

  summary <- data.frame(
    rds = normalizePath(args$rds, mustWork = FALSE),
    outdir = outdir,
    assay_used = assay_used,
    requested_layer_or_slot = args$layer,
    n_genes = nrow(mat),
    n_cells = ncol(mat),
    sample_col = ifelse(is.na(sample_col), "", sample_col),
    matrix = matrix_gz,
    barcodes = barcodes_gz,
    features = features_gz,
    metadata = metadata_gz
  )
  write.table(summary, file = file.path(outdir, "conversion_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  msg("[done] wrote 10x files to %s", outdir)
  msg("[done] metadata: %s", metadata_gz)
}

main()
