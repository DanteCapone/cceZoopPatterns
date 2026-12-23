environmental_variables <- c(
  "potemp2", "density2", "oxy_sat", "Sal2", "NO2", "nitracline_depth",
  "NO3", "fluorescence", "hypoxia_depth", "chl_max_depth", "PO4", "SIL",
  "NH4", "beam_depth", "chl_max", "mixedlayerdepths", "intergrated_chl",
  "day_night_0_1", "distance_from_shore", "PAR_1_depth_adj"
)

prepare_environmental_pca <- function(metadata) {
  if ("max_size" %in% names(metadata)) metadata <- dplyr::filter(metadata, max_size == .5)
  stations <- metadata %>%
    dplyr::group_by(cycle) %>%
    dplyr::mutate(PAR_1_depth_adj = ifelse(cycle %in% c(1, 2, 3), max(PAR_1_depth, na.rm = TRUE), PAR_1_depth)) %>%
    dplyr::ungroup() %>%
    dplyr::distinct(Sample_ID_short, .keep_all = TRUE)
  input <- stations %>%
    dplyr::select(Sample_ID_short, dplyr::all_of(environmental_variables)) %>%
    tibble::column_to_rownames("Sample_ID_short")
  stopifnot(all(vapply(input, is.numeric, logical(1))), !any(is.infinite(as.matrix(input))))
  imputed <- if(anyNA(input)) missMDA::imputePCA(input, ncp = 1)$completeObs else as.matrix(input)
  fit <- stats::prcomp(imputed, scale. = TRUE)
  orientation <- if (stats::cor(fit$x[, "PC1"], imputed[, "potemp2"]) > 0) -1 else 1
  fit$x[, "PC1"] <- fit$x[, "PC1"] * orientation
  fit$rotation[, "PC1"] <- fit$rotation[, "PC1"] * orientation
  list(input = input, imputed = imputed, fit = fit, stations = stations)
}

index_phyloseq <- function(ps) {
  mat <- as(phyloseq::otu_table(ps), "matrix")
  if (!phyloseq::taxa_are_rows(ps)) mat <- t(mat)
  if (any(!is.finite(mat) | mat < 0)) stop("Invalid abundance matrix.")
  ps <- phyloseq::prune_taxa(rowSums(mat) > 0, ps)
  long <- as.data.frame(phyloseq::otu_table(ps)) %>%
    tibble::rownames_to_column("ASV") %>%
    tidyr::pivot_longer(-ASV, names_to = "Sample_ID", values_to = "Counts")
  indexed <- eDNAindex(long, Sample_ID, ASV, Counts) %>%
    dplyr::select(ASV, Sample_ID, eDNA_index) %>%
    tidyr::pivot_wider(names_from = Sample_ID, values_from = eDNA_index) %>%
    tibble::column_to_rownames("ASV") %>% as.matrix()
  stopifnot(all(is.finite(indexed)), all(indexed >= 0 & indexed <= 1))
  phyloseq::otu_table(ps) <- phyloseq::otu_table(indexed, taxa_are_rows = TRUE)
  ps
}

summarize_asv_taxonomy <- function(taxonomy, barcode, stage, ids = taxonomy$Hash) {
  ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  tax <- taxonomy[match(unique(ids), taxonomy$Hash), , drop = FALSE]
  if (anyNA(tax$Hash)) stop("ASV identifiers absent from taxonomy.")
  counts <- vapply(ranks, function(rank) {
    vals <- unique(trimws(as.character(tax[[rank]])))
    sum(!is.na(vals) & nzchar(vals) & !grepl("^(other|unidentified|unassigned|NA|Kingdom|Phylum|Class|Order|Family|Genus|Species)$", vals, ignore.case = TRUE))
  }, integer(1))
  data.frame(Barcode = barcode, Filtering_stage = stage, Unique_ASVs = nrow(tax),
             as.list(counts), check.names = FALSE)
}

build_marker_counts <- function(marker, taxonomy, metadata) {
  runs <- lapply(1:2, function(run) {
    read.csv(input(paste0("ASV_table_", marker, "_run", run, ".csv"))) %>%
      dplyr::select(-dplyr::any_of("X")) %>%
      tidyr::pivot_longer(-Hash, names_to = "Library", values_to = "Counts")
  })
  long <- dplyr::bind_rows(runs) %>%
    dplyr::filter(!grepl("All|A1|B3|C5|Pool", Library, ignore.case = TRUE)) %>%
    tidyr::complete(Hash, Library, fill = list(Counts = 0)) %>%
    dplyr::mutate(Sample_ID = substr(Library, 1, nchar(Library) - 2)) %>%
    dplyr::group_by(Hash, Sample_ID) %>%
    dplyr::summarise(Counts = round(if (marker == "18s") sum(Counts) else mean(Counts)), .groups = "drop") %>%
    dplyr::filter(Hash %in% taxonomy$Hash, Sample_ID %in% metadata$Sample_ID)
  mat <- long %>%
    tidyr::pivot_wider(names_from = Sample_ID, values_from = Counts, values_fill = 0) %>%
    tibble::column_to_rownames("Hash") %>% as.matrix()
  tax <- taxonomy[match(rownames(mat), taxonomy$Hash), , drop = FALSE] %>%
    tibble::as_tibble() %>% tibble::column_to_rownames("Hash")
  meta <- metadata[match(colnames(mat), metadata$Sample_ID), , drop = FALSE] %>%
    tibble::as_tibble() %>% tibble::column_to_rownames("Sample_ID")
  stopifnot(!anyDuplicated(rownames(meta)), all(is.finite(mat)), all(colSums(mat) > 0))
  normalized <- round(sweep(mat, 2, colSums(mat), "/") * stats::median(colSums(mat)))
  ps <- phyloseq::phyloseq(phyloseq::otu_table(normalized, taxa_are_rows = TRUE),
                          phyloseq::tax_table(as.matrix(tax)), phyloseq::sample_data(meta))
  list(ps = ps, before_normalization = mat, run_reads = vapply(runs, function(x) sum(x$Counts), numeric(1)), run_features = vapply(runs, function(x) n_distinct(x$Hash), integer(1)), raw_ids = unique(unlist(lapply(runs, function(x) x$Hash))))
}

aggregate_marker_taxa <- function(ps, marker) {
  tax <- as(phyloseq::tax_table(ps), "matrix")
  tax[is.na(tax) | tax == ""] <- "other"
  if (marker == "18s") {
    labels <- tax[, "Genus"]
    keep <- !labels %in% c("other", "Genus", "Unidentified")
  } else {
    labels <- dplyr::case_when(
      !tax[, "Species"] %in% c("other", "Species") ~ tax[, "Species"],
      !tax[, "Genus"] %in% c("other", "Genus") ~ paste("Unidentified", tax[, "Genus"]),
      !tax[, "Family"] %in% c("other", "Family") ~ paste(tax[, "Family"], "sp."),
      !tax[, "Order"] %in% c("other", "Order") ~ paste(tax[, "Order"], "sp."),
      !tax[, "Class"] %in% c("other", "Class") ~ paste(tax[, "Class"], "sp."),
      TRUE ~ "Unidentified"
    )
    keep <- rep(TRUE, length(labels))
  }
  mat <- as(phyloseq::otu_table(ps), "matrix")
  summed <- rowsum(mat[keep, , drop = FALSE], labels[keep], reorder = FALSE)
  tax <- tax[match(rownames(summed), labels), , drop = FALSE]
  rownames(tax) <- rownames(summed)
  rank <- if (marker == "18s") "Genus" else "Species"
  tax[, rank] <- rownames(summed)
  if (marker == "18s") tax[, "Species"] <- NA_character_
  phyloseq::phyloseq(phyloseq::otu_table(summed, taxa_are_rows = TRUE),
                     phyloseq::tax_table(tax), phyloseq::sample_data(ps))
}


eDNAindex <- function(df, Sample_column, OTU_column, Counts_column) {
  require(dplyr)
  require(rlang)

  Sample_column <- rlang::enquo(Sample_column)
  OTU_column <- rlang::enquo(OTU_column)
  Counts_column <- rlang::enquo(Counts_column)
  counts <- rlang::eval_tidy(Counts_column, df)
  if (!is.numeric(counts) || any(!is.finite(counts) | counts < 0)) {
    stop("eDNAindex requires finite, nonnegative counts.")
  }

  df %>%
    dplyr::group_by(!!Sample_column, !!OTU_column) %>%
    dplyr::summarise(reads = sum(!!Counts_column), .groups = "drop") %>%
    dplyr::group_by(!!Sample_column) %>%
    dplyr::mutate(
      total_reads = sum(reads),
      row_prop = reads / dplyr::if_else(total_reads > 0, total_reads, 1)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::group_by(!!OTU_column) %>%
    dplyr::mutate(
      col_max = max(row_prop),
      eDNA_index = row_prop / dplyr::if_else(col_max > 0, col_max, 1)
    ) %>%
    dplyr::ungroup()
}
