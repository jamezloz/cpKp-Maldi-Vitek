source("scripts_txt/00_shared_utils.R")

suppressPackageStartupMessages(library(data.table))

main <- function() {
  meta <- as.data.table(readRDS(file.path(TXT_MODULAR_OBJ, "txt_metadata_raw.rds")))
  mat  <- readRDS(file.path(TXT_MODULAR_OBJ, "txt_matrix_raw.rds"))
  # Index by position: 189 peak-list files share their name across sites
  stopifnot(identical(rownames(mat), as.character(meta$sample)))

  shared <- meta[, .(n = uniqueN(source_lab)), by = strain_id][n > 1]$strain_id
  ix <- which(meta$strain_id %in% shared)
  meta <- meta[ix]; mat <- mat[ix, , drop = FALSE]
  cat("shared strains:", length(shared), "| spectra:", nrow(mat), "\n")

  # The aggregation key carries the site, so the aggregated levels cannot mix
  # the two measurements of a shared strain
  levels <- list(
    replicate       = NULL,
    strain_protocol = paste(meta$strain_id, meta$treatment, meta$source_lab, sep = "|"),
    strain          = paste(meta$strain_id, meta$source_lab, sep = "|")
  )

  out <- list()
  for (nm in names(levels)) {
    key <- levels[[nm]]
    if (is.null(key)) {
      M <- mat; str <- meta$strain_id; lab <- meta$source_lab
    } else {
      idx <- split(seq_len(nrow(mat)), key)
      M <- t(vapply(idx, function(i) colMeans(mat[i, , drop = FALSE]), numeric(ncol(mat))))
      p <- tstrsplit(names(idx), "|", fixed = TRUE)
      str <- p[[1]]; lab <- p[[length(p)]]
    }
    D <- as.matrix(cosine_dist(M))
    ii <- which(upper.tri(D), arr.ind = TRUE)
    same_strain <- str[ii[, 1]] == str[ii[, 2]]
    cross_lab   <- lab[ii[, 1]] != lab[ii[, 2]]
    d <- D[ii]
    for (ss in c(TRUE, FALSE)) for (cl in c(TRUE, FALSE)) {
      s <- same_strain == ss & cross_lab == cl
      out[[length(out) + 1]] <- data.table(
        level = nm, rows = nrow(M), same_strain = ss, different_site = cl,
        n_pairs = sum(s),
        mean   = if (sum(s)) round(mean(d[s]), 4) else NA_real_,
        median = if (sum(s)) round(median(d[s]), 4) else NA_real_)
    }
  }
  res <- rbindlist(out)
  print(res)
  save_table(res, "distances_by_aggregation_level")
}

main()
