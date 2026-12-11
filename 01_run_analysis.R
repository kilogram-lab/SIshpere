suppressPackageStartupMessages({
  library(rhdf5)
  library(Matrix)
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})
set.seed(2026)

raw_dir <- Sys.getenv("SISHERE_RAW_DIR")
if (!nzchar(raw_dir)) {
  stop("Set SISHERE_RAW_DIR to the directory containing the supplied HDF5 and Feather files.")
}

results_dir <- file.path("03_results")
figure_dir <- file.path(results_dir, "figures")
table_dir <- file.path(results_dir, "tables")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c("raw_exp_mat.h5", "log_exp_mat_data.h5", "metadata.feather")
missing_files <- required_files[!file.exists(file.path(raw_dir, required_files))]
if (length(missing_files)) {
  stop("Missing input files: ", paste(missing_files, collapse = ", "))
}
metadata_path <- file.path(results_dir, "metadata.csv")
if (!file.exists(metadata_path)) {
  stop("Metadata CSV is missing. Run 00_export_metadata.py first.")
}

read_sparse_h5 <- function(path) {
  prefix <- "/exp_mat/"
  values <- h5read(path, paste0(prefix, "data"))
  indices <- h5read(path, paste0(prefix, "indices"))
  indptr <- h5read(path, paste0(prefix, "indptr"))
  cell_ids <- h5read(path, paste0(prefix, "cell_id"))
  features <- h5read(path, paste0(prefix, "feature_name"))

  if (length(indptr) != length(cell_ids) + 1L || indptr[1] != 0L ||
      tail(indptr, 1) != length(values) || length(indices) != length(values)) {
    stop("Invalid compressed sparse column arrays in ", basename(path))
  }
  if (any(indices < 0L | indices >= length(features))) {
    stop("Feature index outside valid range in ", basename(path))
  }
  if (anyDuplicated(cell_ids) || anyDuplicated(features)) {
    stop("Cell IDs and feature names must be unique in ", basename(path))
  }

  counts <- sparseMatrix(
    i = as.integer(indices) + 1L,
    p = as.integer(indptr),
    x = as.numeric(values),
    dims = c(length(features), length(cell_ids)),
    dimnames = list(features, cell_ids),
    repr = "C"
  )
  counts
}

raw_path <- file.path(raw_dir, "raw_exp_mat.h5")
log_path <- file.path(raw_dir, "log_exp_mat_data.h5")
counts <- read_sparse_h5(raw_path)
log_cells <- h5read(log_path, "/exp_mat/cell_id")
log_features <- h5read(log_path, "/exp_mat/feature_name")
if (!identical(colnames(counts), log_cells) || !identical(rownames(counts), log_features)) {
  stop("Raw and normalized HDF5 matrices do not have matching cell and feature order.")
}

metadata <- read.csv(metadata_path, stringsAsFactors = FALSE, check.names = FALSE)
if (anyDuplicated(metadata$cell_id)) stop("Duplicate cell_id values in metadata")
metadata_order <- match(colnames(counts), metadata$cell_id)
if (anyNA(metadata_order)) stop("Some expression matrix cells are absent from metadata")
metadata <- metadata[metadata_order, , drop = FALSE]
rownames(metadata) <- metadata$cell_id
if (anyNA(metadata$group1) || !setequal(unique(metadata$group1), c("NC", "SI"))) {
  stop("Expected complete group1 values NC and SI")
}
metadata$group1 <- factor(metadata$group1, levels = c("NC", "SI"))

raw_umi <- Matrix::colSums(counts)
raw_features <- Matrix::colSums(counts > 0)
mitochondrial_genes <- grep("^mt-", rownames(counts), value = TRUE, ignore.case = TRUE)
if (!length(mitochondrial_genes)) stop("No mouse mitochondrial genes matched ^mt-; inspect feature names")
percent_mt <- 100 * Matrix::colSums(counts[mitochondrial_genes, , drop = FALSE]) / pmax(raw_umi, 1)

metrics <- data.frame(
  cell_id = colnames(counts),
  group1 = metadata$group1,
  sample = metadata$sample,
  nCount_RNA = as.numeric(raw_umi),
  nFeature_RNA = as.numeric(raw_features),
  percent_mt = as.numeric(percent_mt),
  provided_nCount_RNA = metadata$nCount_RNA,
  provided_nFeature_RNA = metadata$nFeature_RNA,
  provided_percent_mt = metadata$percent_mt,
  stringsAsFactors = FALSE
)
metrics$pass_qc <- metrics$nFeature_RNA >= 200 & metrics$percent_mt <= 20 & metrics$nCount_RNA > 0
write.csv(metrics, file.path(table_dir, "cell_qc_metrics.csv"), row.names = FALSE)

sample_summary <- metrics |>
  group_by(sample, group1) |>
  summarise(
    cells = n(),
    cells_pass_qc = sum(pass_qc),
    median_umi = median(nCount_RNA),
    median_features = median(nFeature_RNA),
    median_percent_mt = median(percent_mt),
    .groups = "drop"
  )
write.csv(sample_summary, file.path(table_dir, "sample_qc_summary.csv"), row.names = FALSE)

sample_replicates <- metadata |>
  distinct(sample, group1) |>
  count(group1, name = "biological_samples")
write.csv(sample_replicates, file.path(table_dir, "biological_sample_counts.csv"), row.names = FALSE)

audit <- c(
  "SIshpere single-cell input audit",
  paste0("HDF5 input: ", basename(raw_path)),
  paste0("Genes: ", nrow(counts)),
  paste0("Cells: ", ncol(counts)),
  paste0("Nonzero entries: ", length(counts@x)),
  paste0("Mitochondrial features matched: ", length(mitochondrial_genes)),
  paste0("Cells passing broad QC (nFeature >= 200, percent.mt <= 20): ", sum(metrics$pass_qc)),
  paste0("Cells failing broad QC: ", sum(!metrics$pass_qc)),
  paste0("Biological samples per group: ", paste(paste(sample_replicates$group1, sample_replicates$biological_samples, sep = "="), collapse = "; ")),
  paste0("Raw matrix UMI agrees with supplied nCount_RNA for all cells: ", all(metrics$nCount_RNA == metrics$provided_nCount_RNA)),
  paste0("Raw matrix detected genes agree with supplied nFeature_RNA for all cells: ", all(metrics$nFeature_RNA == metrics$provided_nFeature_RNA)),
  "",
  "Interpretation limit: there is one biological sample per group. Cell-level counts are not biological replicates; group-level inferential differential expression is not performed."
)
writeLines(audit, file.path(results_dir, "input_audit.txt"), useBytes = TRUE)

qc_long <- metrics |>
  select(group1, nCount_RNA, nFeature_RNA, percent_mt) |>
  tidyr::pivot_longer(cols = c(nCount_RNA, nFeature_RNA, percent_mt), names_to = "metric", values_to = "value") |>
  mutate(metric = recode(metric,
    nCount_RNA = "UMI counts",
    nFeature_RNA = "Detected genes",
    percent_mt = "Mitochondrial reads (%)"
  ))
qc_plot <- ggplot(qc_long, aes(x = group1, y = value, fill = group1)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.25) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.7, linewidth = 0.25) +
  facet_wrap(~metric, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c(NC = "#4477AA", SI = "#CC6677")) +
  labs(title = "Per-cell quality metrics", x = NULL, y = NULL,
       subtitle = "Broad QC filter: detected genes >= 200 and mitochondrial fraction <= 20%") +
  theme_classic(base_size = 11) +
  theme(legend.position = "none", strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave(file.path(figure_dir, "01_qc_metrics.png"), qc_plot, device = grDevices::png, width = 11, height = 4.5, dpi = 300)
ggsave(file.path(figure_dir, "01_qc_metrics.pdf"), qc_plot, device = grDevices::cairo_pdf, width = 11, height = 4.5)

pass_cells <- metrics$cell_id[metrics$pass_qc]
counts_qc <- counts[, pass_cells, drop = FALSE]
metadata_rows <- match(colnames(counts_qc), metadata$cell_id)
if (anyNA(metadata_rows)) stop("Some filtered cells are absent from metadata")
metadata_qc <- metadata[metadata_rows, , drop = FALSE]
rownames(metadata_qc) <- colnames(counts_qc)
metadata_qc$cell_id <- NULL
options(Seurat.object.assay.version = "v3")
if (length(colnames(counts_qc)) != nrow(metadata_qc) ||
    !all(colnames(counts_qc) == rownames(metadata_qc))) {
  stop("Filtered count matrix columns and metadata rows are not in the same order")
}
seurat <- CreateSeuratObject(
  counts = counts_qc,
  meta.data = metadata_qc,
  project = "SIshpere_KPC_pancreatic_tumor",
  min.cells = 0,
  min.features = 0
)
seurat$percent.mt.recalculated <- percent_mt[pass_cells]
seurat <- NormalizeData(seurat, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
seurat <- FindVariableFeatures(seurat, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
seurat <- ScaleData(seurat, features = VariableFeatures(seurat), vars.to.regress = "percent.mt.recalculated", verbose = FALSE)
seurat <- RunPCA(seurat, features = VariableFeatures(seurat), npcs = 40, seed.use = 2026, verbose = FALSE)
elbow_plot <- ElbowPlot(seurat, ndims = 40) + ggtitle("PCA elbow plot") + theme_classic(base_size = 11)
ggsave(file.path(figure_dir, "02_pca_elbow.png"), elbow_plot, device = grDevices::png, width = 6, height = 4.5, dpi = 300)
ggsave(file.path(figure_dir, "02_pca_elbow.pdf"), elbow_plot, device = grDevices::cairo_pdf, width = 6, height = 4.5)

analysis_pcs <- 1:30
seurat <- FindNeighbors(seurat, dims = analysis_pcs, verbose = FALSE)
seurat <- FindClusters(seurat, resolution = 0.4, random.seed = 2026, verbose = FALSE)
seurat <- RunUMAP(seurat, dims = analysis_pcs, n.neighbors = 30, min.dist = 0.3,
                  umap.method = "uwot", metric = "cosine", seed.use = 2026, verbose = FALSE)

umap_cluster <- DimPlot(seurat, reduction = "umap", group.by = "seurat_clusters", label = TRUE,
                        repel = TRUE, pt.size = 0.25) +
  ggtitle("De novo clusters") + theme_classic(base_size = 11)
umap_group <- DimPlot(seurat, reduction = "umap", group.by = "group1", pt.size = 0.25,
                      cols = c(NC = "#4477AA", SI = "#CC6677")) +
  ggtitle("Treatment group") + theme_classic(base_size = 11)
ggsave(file.path(figure_dir, "03_umap_clusters.png"), umap_cluster, device = grDevices::png, width = 7, height = 6, dpi = 300)
ggsave(file.path(figure_dir, "03_umap_clusters.pdf"), umap_cluster, device = grDevices::cairo_pdf, width = 7, height = 6)
ggsave(file.path(figure_dir, "04_umap_group.png"), umap_group, device = grDevices::png, width = 7, height = 6, dpi = 300)
ggsave(file.path(figure_dir, "04_umap_group.pdf"), umap_group, device = grDevices::cairo_pdf, width = 7, height = 6)

cluster_counts <- seurat[[]] |>
  count(group1, seurat_clusters, name = "cells") |>
  group_by(group1) |>
  mutate(within_group_fraction = cells / sum(cells)) |>
  ungroup()
write.csv(cluster_counts, file.path(table_dir, "de_novo_cluster_composition.csv"), row.names = FALSE)
composition_plot <- ggplot(cluster_counts, aes(x = group1, y = within_group_fraction, fill = seurat_clusters)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.15) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(title = "Cell fractions by de novo cluster", x = NULL, y = "Fraction of cells", fill = "Cluster") +
  theme_classic(base_size = 11) +
  theme(legend.position = "right")
ggsave(file.path(figure_dir, "05_cluster_composition.png"), composition_plot, device = grDevices::png, width = 8, height = 6, dpi = 300)
ggsave(file.path(figure_dir, "05_cluster_composition.pdf"), composition_plot, device = grDevices::cairo_pdf, width = 8, height = 6)

if ("MouseRNAseqData_labels" %in% colnames(seurat[[]])) {
  label_umap <- DimPlot(seurat, reduction = "umap", group.by = "MouseRNAseqData_labels", pt.size = 0.25) +
    ggtitle("Supplied cell labels") + theme_classic(base_size = 11)
  ggsave(file.path(figure_dir, "08_umap_supplied_labels.png"), label_umap, device = grDevices::png, width = 8, height = 6, dpi = 300)
  ggsave(file.path(figure_dir, "08_umap_supplied_labels.pdf"), label_umap, device = grDevices::cairo_pdf, width = 8, height = 6)

  cluster_label_crosswalk <- seurat[[]] |>
    filter(!is.na(MouseRNAseqData_labels), nzchar(MouseRNAseqData_labels)) |>
    count(seurat_clusters, MouseRNAseqData_labels, name = "cells") |>
    group_by(seurat_clusters) |>
    mutate(within_cluster_fraction = cells / sum(cells)) |>
    arrange(seurat_clusters, desc(within_cluster_fraction)) |>
    ungroup()
  write.csv(cluster_label_crosswalk, file.path(table_dir, "cluster_to_supplied_label_crosswalk.csv"), row.names = FALSE)

  annotation <- seurat[[]] |>
    filter(!is.na(MouseRNAseqData_labels), nzchar(MouseRNAseqData_labels)) |>
    count(group1, MouseRNAseqData_labels, name = "cells") |>
    group_by(group1) |>
    mutate(within_group_fraction = cells / sum(cells)) |>
    ungroup()
  write.csv(annotation, file.path(table_dir, "provided_cell_label_composition.csv"), row.names = FALSE)
  annotation_plot <- ggplot(annotation, aes(x = group1, y = within_group_fraction, fill = MouseRNAseqData_labels)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.15) +
    scale_y_continuous(labels = scales::percent_format()) +
    labs(title = "Fractions by supplied cell labels", x = NULL, y = "Fraction of cells", fill = "Supplied label") +
    theme_classic(base_size = 11) +
    theme(legend.position = "right")
  ggsave(file.path(figure_dir, "06_provided_label_composition.png"), annotation_plot, device = grDevices::png, width = 9, height = 6, dpi = 300)
  ggsave(file.path(figure_dir, "06_provided_label_composition.pdf"), annotation_plot, device = grDevices::cairo_pdf, width = 9, height = 6)
}

markers <- FindAllMarkers(
  seurat,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox",
  verbose = FALSE
)
write.csv(markers, file.path(table_dir, "cluster_markers_wilcoxon.csv"), row.names = FALSE)
if (nrow(markers)) {
  fc_column <- intersect(c("avg_log2FC", "avg_logFC"), colnames(markers))[1]
  top_markers <- markers |>
    group_by(cluster) |>
    slice_max(order_by = .data[[fc_column]], n = 2, with_ties = FALSE) |>
    ungroup()
  write.csv(top_markers, file.path(table_dir, "top_cluster_markers.csv"), row.names = FALSE)
  marker_plot <- DotPlot(seurat, features = unique(top_markers$gene), group.by = "seurat_clusters") +
    RotatedAxis() + ggtitle("Top cluster markers (exploratory)") +
    theme_classic(base_size = 9) + theme(axis.text.x = element_text(size = 7))
  ggsave(file.path(figure_dir, "07_cluster_marker_dotplot.png"), marker_plot, device = grDevices::png, width = 15, height = 6.5, dpi = 300)
  ggsave(file.path(figure_dir, "07_cluster_marker_dotplot.pdf"), marker_plot, device = grDevices::cairo_pdf, width = 15, height = 6.5)
}

saveRDS(seurat, file.path(results_dir, "seurat_object.rds"), compress = "gzip")
writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo.txt"), useBytes = TRUE)

cat("Analysis complete. Results:", results_dir, "\n")
cat("Cells used:", ncol(seurat), "of", ncol(counts), "\n")
cat("Clusters:", nlevels(Idents(seurat)), "\n")
cat("No treatment-level inferential DE was run: one biological sample per group.\n")
