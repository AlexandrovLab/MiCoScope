# Exact input/cohort/output contracts for the batch module.
read_batch_table <- function(path) {
  header <- readLines(path, n = 1, warn = FALSE)
  if (length(header) != 1L || !nzchar(header)) stop("Empty table: ", path)
  delim <- if (grepl("\t", header, fixed = TRUE)) "\t" else ","
  x <- readr::read_delim(path, delim = delim, quote = '"',
                        col_types = readr::cols(.default = readr::col_character()),
                        name_repair = "minimal", na = character(), trim_ws = FALSE,
                        skip_empty_rows = FALSE, show_col_types = FALSE, progress = FALSE)
  if (nrow(readr::problems(x))) stop("Malformed table records: ", path)
  ids_ok(names(x), "column names")
  as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE)
}

ids_ok <- function(x, what) {
  if (!length(x) || anyNA(x) || any(!nzchar(trimws(x))) ||
      any(x != trimws(x)) || anyDuplicated(x))
    stop("Invalid or duplicate ", what)
  invisible(TRUE)
}

matrix_ok <- function(x, counts = FALSE, integer_counts = FALSE) {
  x <- as.matrix(x)
  if (!is.numeric(x) || !nrow(x) || !ncol(x) || any(!is.finite(x)))
    stop("Matrix must be nonempty, numeric and finite")
  ids_ok(rownames(x), "sample IDs")
  ids_ok(colnames(x), "taxon IDs")
  if (counts && any(x < 0)) stop("Counts must be nonnegative")
  if (integer_counts && (any(x != floor(x)) || any(x > 2^53)))
    stop("Input counts must be exactly representable nonnegative integers")
  invisible(TRUE)
}

load_and_prepare_data <- function(otu_path, meta_path) {
  otu <- read_batch_table(otu_path)
  tax_col <- args$taxon_column
  id_col <- args$sample_id_column
  if (is.null(tax_col) || !nzchar(tax_col) || !tax_col %in% names(otu))
    stop("Declared taxon column not found: ", tax_col)
  ids_ok(otu[[tax_col]], "taxon IDs")
  samples <- setdiff(names(otu), tax_col)
  ids_ok(samples, "sample IDs")
  vals <- as.matrix(otu[, samples, drop = FALSE])
  numbers <- suppressWarnings(as.numeric(vals))
  mat <- matrix(numbers, nrow = nrow(otu), ncol = length(samples),
                dimnames = list(otu[[tax_col]], samples))
  mat <- t(mat)
  matrix_ok(mat, counts = TRUE, integer_counts = TRUE)
  meta <- read_batch_table(meta_path)
  if (is.null(id_col) || !nzchar(id_col) || !id_col %in% names(meta))
    stop("Declared sample ID column not found: ", id_col)
  ids_ok(meta[[id_col]], "metadata sample IDs")
  missing <- setdiff(samples, meta[[id_col]])
  if (length(missing)) stop("Metadata missing for count-table samples: ", paste(missing, collapse = ", "))
  extra <- setdiff(meta[[id_col]], samples)
  if (length(extra)) message("Unused metadata rows: ", paste(extra, collapse = ", "))
  meta <- meta[match(samples, meta[[id_col]]), , drop = FALSE]
  rownames(meta) <- meta[[id_col]]
  list(otu = as.data.frame(mat, check.names = FALSE), meta = meta, unused_metadata = extra)
}

# Near-complete confounding between batch and a protected covariate. Complete
# confounding already stops the run (a covariate constant within a batch). This records, without stopping,
# covariates whose association with batch reaches `threshold`: Cramer's V for categorical covariates, and for
# numeric ones the share of their variance explained by batch (eta squared). The threshold is provisional.
confounding_note <- function(meta, batch_col, covars, threshold = 0.8) {
  b <- factor(meta[[batch_col]]); hits <- character()
  for (v in covars) {
    x <- meta[[v]]
    if (is.numeric(x)) {
      ss <- sum((x - mean(x))^2)
      if (!is.finite(ss) || ss == 0) next
      val <- sum(tapply(x, b, function(z) length(z) * (mean(z) - mean(x))^2)) / ss; kind <- "eta squared"
    } else {
      tab <- table(b, droplevels(factor(x)))
      if (min(dim(tab)) < 2L) next
      chi <- suppressWarnings(stats::chisq.test(tab, correct = FALSE)$statistic)
      val <- sqrt(as.numeric(chi) / (sum(tab) * (min(dim(tab)) - 1))); kind <- "Cramer's V"
    }
    if (is.finite(val) && val >= threshold) hits <- c(hits, sprintf("%s (%s %.2f)", v, kind, val))
  }
  if (length(hits)) paste0("batch nearly overlaps with ", paste(hits, collapse = ", "),
                           "; batch and these effects may not be separable") else NA_character_
}

# Review S19: "age:numeric,stage:categorical" -> c(age = "numeric", stage = "categorical").
parse_covariate_types <- function(spec) {
  if (is.null(spec) || !nzchar(trimws(spec)) || toupper(trimws(spec)) == "NULL") return(character())
  parts <- trimws(strsplit(spec, ",", fixed = TRUE)[[1]]); parts <- parts[nzchar(parts)]
  kv <- strsplit(parts, ":", fixed = TRUE)
  if (any(lengths(kv) != 2L)) stop("--covariate_types entries must be column:numeric or column:categorical (got '", spec, "')")
  out <- setNames(tolower(trimws(vapply(kv, `[`, "", 2))), trimws(vapply(kv, `[`, "", 1)))
  if (any(!out %in% c("numeric", "categorical")))
    stop("--covariate_types: type must be numeric or categorical (got ", paste(unique(out[!out %in% c("numeric", "categorical")]), collapse = ", "), ")")
  if (anyDuplicated(names(out))) stop("--covariate_types names a column twice")
  out
}

prepare_batch_cohort <- function(data, args, covars) {
  tab <- data$otu; meta <- data$meta
  if (anyDuplicated(covars) || args$batch_column %in% covars || any(!nzchar(covars)))
    stop("Covariates must be unique, nonempty and distinct from the batch column")
  # Decontamination controls are QC material, not study observations:
  # they leave the analysis cohort by default and stay only when the run declares --include_controls.
  control_values <- if (is.null(args$control_values)) character() else
    trimws(strsplit(args$control_values, ",", fixed = TRUE)[[1]])
  control_values <- control_values[nzchar(control_values) & toupper(control_values) != "NULL"]
  drop_controls <- length(control_values) > 0L && !isTRUE(args$include_controls)
  needed <- c(args$batch_column, covars, if (args$tumor_only || drop_controls) args$type_column)
  missing <- setdiff(needed, names(meta))
  if (length(missing)) stop("Missing required columns: ", paste(missing, collapse = ", "))
  ledger <- data.frame(sample = rownames(tab), status = "included", reason = "eligible",
                       stringsAsFactors = FALSE)
  exclude <- function(mask, reason) {
    ix <- which(mask & ledger$status == "included")
    ledger$status[ix] <<- "excluded"; ledger$reason[ix] <<- reason
  }
  missing_value <- function(x) is.na(x) | trimws(x) %in% c("", "NA")
  exclude(rowSums(tab) == 0, "all-zero after decontamination")
  if (drop_controls) {
    types <- trimws(meta[[args$type_column]])
    exclude(toupper(types) %in% toupper(control_values), "decontamination control (pass --include_controls to analyse)")
  }
  if (args$tumor_only) {
    types <- meta[[args$type_column]]
    exclude(missing_value(types), "missing sample type")
    wanted <- toupper(trimws(strsplit(args$tumor_value, ",", fixed = TRUE)[[1]]))
    exclude(!toupper(trimws(types)) %in% wanted, "outside requested tumor subset")
  }
  batch <- trimws(meta[[args$batch_column]])
  exclude(missing_value(batch) | batch == "Unknown", "missing or Unknown batch")
  meta[[args$batch_column]] <- factor(batch)
  # Review S19: a category stored as numbers (centre 1/2/3, stage 1-4) was fitted as a continuous term.
  # Declared types win; an undeclared column of whole numbers with <= 10 distinct values is categorical.
  declared <- parse_covariate_types(args$covariate_types)
  stray <- setdiff(names(declared), covars)
  if (length(stray)) message("NOTE: --covariate_types names column(s) that are not covariates in this run, ignored: ",
                             paste(stray, collapse = ", "))
  type_rows <- list()
  for (v in covars) {
    values <- trimws(meta[[v]])
    exclude(missing_value(values), paste0("missing covariate: ", v))
    values[missing_value(values)] <- NA_character_
    values <- type.convert(values, as.is = TRUE)
    if (is.numeric(values) && any(!is.finite(values[!is.na(values)])))
      stop("Non-finite covariate: ", v)
    seen <- values[!is.na(values)]
    k <- length(unique(seen))
    if (!is.na(declared[v]) && declared[[v]] == "numeric") {
      if (!is.numeric(values)) stop("Covariate ", v, " is declared numeric but holds non-numeric values")
      used <- "numeric"; basis <- "declared"
    } else if (!is.na(declared[v]) && declared[[v]] == "categorical") {
      used <- "categorical"; basis <- "declared"
    } else if (is.numeric(values) && all(abs(seen - round(seen)) < 1e-9) && k <= 10L) {
      used <- "categorical"
      basis <- sprintf("undeclared: whole numbers, %d distinct values (declare %s:numeric to keep it continuous)", k, v)
    } else if (is.numeric(values)) {
      used <- "numeric"; basis <- "undeclared: numeric"
    } else {
      used <- "categorical"; basis <- "undeclared: text"
    }
    meta[[v]] <- if (used == "categorical") factor(as.character(values)) else values
    type_rows[[v]] <- data.frame(covariate = v, type = used, distinct_values = k, basis = basis,
                                 stringsAsFactors = FALSE)
  }
  covariate_types <- if (length(type_rows)) do.call(rbind, type_rows) else
    data.frame(covariate = character(), type = character(), distinct_values = integer(), basis = character())
  sizes <- table(droplevels(meta[ledger$status == "included", args$batch_column]))
  small <- names(sizes)[sizes < 5L]
  exclude(as.character(meta[[args$batch_column]]) %in% small, "batch has fewer than 5 eligible samples")
  if (length(data$unused_metadata)) {
    ledger <- rbind(ledger, data.frame(sample = data$unused_metadata,
                         status = "unused", reason = "metadata row absent from count table"))
  }
  write.table(ledger, file.path(dirname(args$prefix), "batch_correction_sample_status.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  keep <- ledger$sample[ledger$status == "included"]
  if (!length(keep)) stop("No eligible samples after batch-cohort selection")
  tab <- tab[keep, , drop = FALSE]; meta <- droplevels(meta[keep, , drop = FALSE])
  if (nlevels(meta[[args$batch_column]]) < 2L) stop("At least two eligible batches are required")
  # Do not change the requested biological adjustment model to make a fit succeed.
  for (v in covars) {
    for (b in levels(meta[[args$batch_column]])) {
      x <- meta[meta[[args$batch_column]] == b, v]
      if (length(unique(x)) < 2L)
        stop("Requested covariate does not vary within batch: ", v, " / ", b,
             "; change the model explicitly rather than silently dropping the covariate")
    }
  }
  # Mixed sample types without sample type among the covariates. Following a synthetic check in which an
  # unprotected sample type lost much of a known tissue difference, sample type is added as a protected
  # covariate when every batch holds at least two types. A single-type batch blocks correction by default.
  # An explicit opt-out continues without adding protection. Record the choice for the report.
  sample_type_note <- NA_character_
  sample_type_blocked <- FALSE
  if (!is.null(args$type_column) && args$type_column %in% names(meta)) {
    types_now <- trimws(as.character(meta[[args$type_column]]))
    kept_types <- sort(unique(types_now))
    if (length(kept_types) > 1L && !(args$type_column %in% covars)) {
      mixed <- paste0("sample types mixed (", paste(kept_types, collapse = ", "), ")")
      per_batch <- tapply(types_now, as.character(meta[[args$batch_column]]), function(x) length(unique(x)))
      single <- names(per_batch)[per_batch < 2L]
      # A covariate that already splits the samples exactly as sample type does protects it already; adding a
      # copy makes two identical model terms and weakened the correction in a synthetic check (2026-11-18).
      same_as_type <- Filter(function(v) {
        x <- trimws(as.character(meta[[v]]))
        length(unique(x)) == length(kept_types) && length(unique(paste(x, types_now))) == length(kept_types)
      }, covars)
      if (length(same_as_type)) {
        sample_type_note <- paste0(mixed, "; sample type already protected by covariate ", same_as_type[1])
      } else if (isTRUE(args$no_protect_sample_type)) {
        sample_type_note <- paste0(mixed, "; sample type is not a protected covariate (protection turned off)")
      } else if (length(single)) {
        sample_type_blocked <- TRUE
        sample_type_note <- paste0(mixed, "; sample type could not be protected (single-type batches: ",
                                   paste(single, collapse = ", "), "); batch correction skipped")
      } else {
        # A syntactic copy: the TCGA type column is 'Sample Type_x', which a model formula cannot take.
        meta$sample_type_protected <- factor(types_now)
        covars <- c(covars, "sample_type_protected")
        sample_type_note <- paste0(mixed, "; sample type added as a protected covariate (sample_type_protected)")
      }
      ledger$reason[ledger$status == "included"] <- sample_type_note
      write.table(ledger, file.path(dirname(args$prefix), "batch_correction_sample_status.tsv"),
                  sep = "\t", quote = FALSE, row.names = FALSE)
      message("NOTE: ", sample_type_note)
    }
  }
  zero_taxa <- colSums(tab) == 0
  tab <- tab[, !zero_taxa, drop = FALSE]
  matrix_ok(tab, counts = TRUE, integer_counts = TRUE)
  write.table(data.frame(taxon = colnames(data$otu),
                         status = ifelse(colnames(data$otu) %in% colnames(tab), "included", "all-zero in analysis cohort")),
              file.path(dirname(args$prefix), "batch_correction_taxon_status.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  assign("dropped_empty_samples", ledger$sample[ledger$reason == "all-zero after decontamination"], envir = globalenv())
  # Sequencing depth by batch: always recorded so users can judge whether
  # depth differs between batches. With --depth_covariate, log10 total count joins the covariates. In a
  # synthetic check it kept more of a known tissue difference but left more batch effect when depth tracked
  # batch. Added before the overlap check so that check sees it.
  depth <- rowSums(tab)
  med <- tapply(depth, as.character(meta[[args$batch_column]]), stats::median)
  depth_summary <- paste0(paste(sprintf("%s %s", names(med), format(round(med), big.mark = ",", trim = TRUE)), collapse = "; "),
                          sprintf("; highest/lowest median %.2fx", max(med) / min(med)))
  if (isTRUE(args$depth_covariate)) {
    if ("log_depth" %in% names(meta)) stop("Metadata already has a column named log_depth; rename it or drop --depth_covariate")
    meta$log_depth <- log10(depth)
    covars <- c(covars, "log_depth")
  }
  conf <- confounding_note(meta, args$batch_column, covars)
  if (!is.na(conf)) message("NOTE: ", conf)
  list(otu = tab, meta = meta, sample_type_note = sample_type_note, sample_type_blocked = sample_type_blocked,
       covariates = covars, confounding_note = conf,
       depth_summary = depth_summary, covariate_types = covariate_types)
}

assert_same_matrix_ids <- function(x, reference) {
  if (!identical(rownames(x), rownames(reference)) || !identical(colnames(x), colnames(reference)))
    stop("Output sample/taxon IDs or order differ from the analysis input")
  invisible(TRUE)
}

batch_distance <- function(mat, meta, dist_meth, transformed = FALSE) {
  matrix_ok(mat, counts = !transformed)
  if (!identical(rownames(mat), rownames(meta))) stop("Count/metadata sample order differs")
  if (!transformed) {
    if (any(rowSums(mat) <= 0)) stop("Zero-total analysis sample cannot be evaluated")
    mat <- mat[, colSums(mat) > 0, drop = FALSE]
  }
  if (!ncol(mat)) stop("No features available for distance calculation")
  vegan::vegdist(mat, method = dist_meth)
}

reject_existing_batch_outputs <- function(root) {
  dirs <- file.path(root, c("corrected", "normalized", "pcoa_plots"))
  existing <- unlist(lapply(dirs, list.files, all.files = TRUE, no.. = TRUE, recursive = TRUE))
  if (length(existing) || any(file.exists(file.path(root, c("permanova_summary.tsv",
                                  "batch_correction_sample_status.tsv", "batch_correction_taxon_status.tsv", "batch_correction_quality.tsv",
                                  "batch_correction_methods.tsv", "batch_correction_run_settings.tsv")))))
    stop("Existing batch outputs: use a fresh output directory; filename-only reuse is not allowed")
}

# Single-batch guard (2026-09-30): Tune_ConQuR scores the uncorrected ("original") table of each prevalence
# bin with adonis2(tab ~ batchid) without the single-batch guard it applies to the corrected
# candidates. A bin whose nonzero samples all sit in one batch then stops the whole rank with
# "contrasts can be applied only to factors with 2 or more levels" (CRC50 Test 3 genus, 2026-10-06).
# This returns Tune_ConQuR with that guard added (NA when one batch is present, as for the
# candidates) and, when every score in a bin is NA, keeps the original table for that bin, which
# the methods ledger then records as "original". Each edit must match exactly once, so a ConQuR
# version with different code stops here rather than running unpatched. A GPL-3 modification at run
# time; the packaged ConQuR carries the adonis2-terms-v1 compatibility patch (conda_envs/local_channel/NOTICE.md).
guarded_tune_conqur <- function(f = ConQuR::Tune_ConQuR) {
  # ConQuR assigns with "=", which quote() would read as an argument name, hence str2lang.
  edits <- list(
    list(from = str2lang("R2[1, 2] = vegan::adonis2(formula = tab[index, ] ~ batchid[index], method = \"bray\", permutations = 999, by = \"terms\")[1, \"R2\"]"),
         to = str2lang(paste("R2[1, 2] = if (length(index) != 0 & length(unique(batchid[index])) != 1)",
                             "vegan::adonis2(formula = tab[index, ] ~ batchid[index], method = \"bray\", permutations = 999, by = \"terms\")[1, \"R2\"] else NA"))),
    list(from = str2lang("index_optimal = which.min(as.numeric(R2$batch_R2))"),
         to = str2lang(paste("index_optimal = if (all(is.na(as.numeric(R2$batch_R2)))) 1L",
                             "else which.min(as.numeric(R2$batch_R2))"))))
  hits <- integer(length(edits))
  walk <- function(x) {
    for (i in seq_along(edits)) if (identical(x, edits[[i]]$from)) {
      hits[i] <<- hits[i] + 1L
      return(edits[[i]]$to)
    }
    if (is.call(x)) for (j in seq_along(x)) if (!is.null(x[[j]]) && !identical(x[[j]], quote(expr = ))) x[[j]] <- walk(x[[j]])
    x
  }
  b <- walk(body(f))
  if (!all(hits == 1L))
    stop("Cannot apply the single-batch Tune_ConQuR guard: expected each edit once, matched ",
         paste(hits, collapse = "/"), "; check the installed ConQuR against params.conqur_sha")
  body(f) <- b
  f
}
