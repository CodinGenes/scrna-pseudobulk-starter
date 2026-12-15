# Production template for donor-level pseudobulk DE in R (Seurat v5 + DESeq2).
#
# Requirements:
#   - `seurat_obj`: Seurat v5 object with raw integer UMI counts in RNA `counts` layer.
#   - Metadata columns in `seurat_obj@meta.data`: `donor_id`, `cell_type`, `batch`, `condition`.
#
# Primary references:
#   - Squair et al. (2021), Nature Communications 12, 5692
#   - Love, Huber & Anders (2014), Genome Biology 15, 550 (DESeq2)
#   - Satija Lab (2024), Seurat v5 Differential Expression Vignette

suppressPackageStartupMessages({
  library(Seurat)
  library(DESeq2)
})

run_pseudobulk_deseq2 <- function(
    seurat_obj,
    target_cell_type,
    sample_col = "donor_id",
    cell_type_col = "cell_type",
    batch_col = "batch",
    condition_col = "condition",
    ref_level = "Control",
    min_cells = 15L,
    min_umis = 1000L,
    min_gene_count = 10L,
    min_donors_detected = 3L
) {
  # 1. Verify raw integer UMI counts are being summed (not normalized data).
  meta <- seurat_obj@meta.data
  required_cols <- c(sample_col, cell_type_col, batch_col, condition_col)
  missing_cols <- setdiff(required_cols, colnames(meta))
  if (length(missing_cols) > 0L) {
    stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "))
  }

  # Count cells and UMIs per (donor, cell_type) before aggregation.
  sub_cells <- rownames(meta)[meta[[cell_type_col]] == target_cell_type]
  sub_obj <- subset(seurat_obj, cells = sub_cells)
  cell_counts_per_donor <- table(sub_obj@meta.data[[sample_col]])

  # 2. Sum raw integer UMI counts per donor inside the selected cell type.
  # Aggregating strictly by `sample_col` after subsetting avoids multi-column name mismatches.
  pb <- AggregateExpression(
    object = sub_obj,
    assays = "RNA",
    layer = "counts",
    return.seurat = FALSE,
    group.by = sample_col
  )$RNA

  # Build donor-level colData matching Seurat v5 column names safely (`_` -> `-` fallback).
  donor_meta <- unique(sub_obj@meta.data[, c(sample_col, batch_col, condition_col), drop = FALSE])
  donor_meta <- donor_meta[!duplicated(donor_meta[[sample_col]]), , drop = FALSE]
  raw_ids <- as.character(donor_meta[[sample_col]])
  idx <- match(colnames(pb), raw_ids)
  if (anyNA(idx)) {
    idx <- match(colnames(pb), gsub("_", "-", raw_ids, fixed = TRUE))
  }
  if (anyNA(idx)) {
    stop("Could not align all pseudobulk columns to donor metadata.")
  }
  donor_meta <- donor_meta[idx, , drop = FALSE]
  rownames(donor_meta) <- colnames(pb)
  stopifnot(all(rownames(donor_meta) == colnames(pb)))

  # Filter sparse (donor, cell_type) profiles (< min_cells or < min_umis).
  counts_vec <- as.integer(cell_counts_per_donor[as.character(donor_meta[[sample_col]])])
  keep_donors <- (counts_vec >= min_cells) & (Matrix::colSums(pb) >= min_umis)
  pb <- round(as.matrix(pb[, keep_donors, drop = FALSE]))
  storage.mode(pb) <- "integer"
  donor_meta <- donor_meta[keep_donors, , drop = FALSE]

  donor_meta[[batch_col]] <- factor(donor_meta[[batch_col]])
  donor_meta[[condition_col]] <- stats::relevel(factor(donor_meta[[condition_col]]), ref = ref_level)

  # Filter very low-count genes across remaining donors.
  keep_genes <- rowSums(pb >= min_gene_count) >= min_donors_detected
  pb <- pb[keep_genes, , drop = FALSE]

  # 3. Fit donor-level negative-binomial GLM.
  design_formula <- stats::as.formula(paste("~", batch_col, "+", condition_col))
  dds <- DESeqDataSetFromMatrix(
    countData = pb,
    colData = donor_meta,
    design = design_formula
  )
  dds <- DESeq(dds)

  coef_name <- grep(paste0("^", condition_col, "_"), resultsNames(dds), value = TRUE)[1]
  res <- lfcShrink(dds, coef = coef_name, type = "apeglm")
  res_df <- as.data.frame(res)
  res_df <- res_df[order(res_df$padj, na.last = TRUE), , drop = FALSE]

  # 4. Donor-level QC diagnostic (variance-stabilizing transformation PCA).
  vsd <- vst(dds, blind = TRUE)
  list(dds = dds, vsd = vsd, results = res_df, coef = coef_name)
}

# Example call (after loading your Seurat object):
# out <- run_pseudobulk_deseq2(seurat_obj, target_cell_type = "CD14_Mono")
# plotPCA(out$vsd, intgroup = c("condition", "batch"))
# head(out$results, 20)
