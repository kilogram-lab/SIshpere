suppressPackageStartupMessages({
  library(rhdf5)
  library(Matrix)
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})
source("plot_style.R")
set.seed(2026)

raw_dir <- Sys.getenv("SISHERE_RAW_DIR")
if (!nzchar(raw_dir)) {
  stop("Set SISHERE_RAW_DIR to the directory containing the supplied HDF5 and Feather files.")
}

results_dir <- file.path("..", "03result")
figure_dir <- file.path(results_dir, "figures")
table_dir <- file.path(results_dir, "tables")
intermediate_dir <- file.path(results_dir, "intermediate")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(intermediate_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c("raw_exp_mat.h5", "log_exp_mat_data.h5", "metadata.feather")
missing_files <- required_files[!file.exists(file.path(raw_dir, required_files))]
if (length(missing_files)) {
  stop("Missing input files: ", paste(missing_files, collapse = ", "))
}
metadata_path <- file.path(intermediate_dir, "metadata.csv")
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
  scale_fill_manual(values = NATURE_GROUP_COLORS) +
  labs(title = "Per-cell quality metrics", x = NULL, y = NULL,
       subtitle = "Broad QC filter: detected genes >= 200 and mitochondrial fraction <= 20%") +
  theme_nature(base_size = 11) +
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
elbow_plot <- ElbowPlot(seurat, ndims = 40) + ggtitle("PCA elbow plot") + theme_nature(base_size = 11)
ggsave(file.path(figure_dir, "02_pca_elbow.png"), elbow_plot, device = grDevices::png, width = 6, height = 4.5, dpi = 300)
ggsave(file.path(figure_dir, "02_pca_elbow.pdf"), elbow_plot, device = grDevices::cairo_pdf, width = 6, height = 4.5)

analysis_pcs <- 1:30
seurat <- FindNeighbors(seurat, dims = analysis_pcs, verbose = FALSE)
seurat <- FindClusters(seurat, resolution = 0.4, random.seed = 2026, verbose = FALSE)
seurat <- RunUMAP(seurat, dims = analysis_pcs, n.neighbors = 30, min.dist = 0.3,
                  umap.method = "uwot", metric = "cosine", seed.use = 2026, verbose = FALSE)

umap_cluster <- DimPlot(seurat, reduction = "umap", group.by = "seurat_clusters", label = TRUE,
                        repel = TRUE, pt.size = 0.25, cols = unname(nature_cluster_color_values(levels(seurat$seurat_clusters)))) +
  ggtitle("De novo clusters") + theme_nature(base_size = 11)
umap_group <- DimPlot(seurat, reduction = "umap", group.by = "group1", pt.size = 0.25,
                      cols = unname(NATURE_GROUP_COLORS)) +
  ggtitle("Treatment group") + theme_nature(base_size = 11)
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
  scale_fill_manual(values = nature_cluster_color_values(levels(cluster_counts$seurat_clusters))) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(title = "Cell fractions by de novo cluster", x = NULL, y = "Fraction of cells", fill = "Cluster") +
  theme_nature(base_size = 11) +
  theme(legend.position = "right")
ggsave(file.path(figure_dir, "05_cluster_composition.png"), composition_plot, device = grDevices::png, width = 8, height = 6, dpi = 300)
ggsave(file.path(figure_dir, "05_cluster_composition.pdf"), composition_plot, device = grDevices::cairo_pdf, width = 8, height = 6)

if ("MouseRNAseqData_labels" %in% colnames(seurat[[]])) {
  label_levels <- levels(factor(seurat$MouseRNAseqData_labels))
  label_umap <- DimPlot(seurat, reduction = "umap", group.by = "MouseRNAseqData_labels", pt.size = 0.25,
    cols = unname(nature_label_color_values(label_levels))) +
    ggtitle("Supplied cell labels") + theme_nature(base_size = 11)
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
    scale_fill_manual(values = nature_label_color_values(levels(factor(annotation$MouseRNAseqData_labels)))) +
    scale_y_continuous(labels = scales::percent_format()) +
    labs(title = "Fractions by supplied cell labels", x = NULL, y = "Fraction of cells", fill = "Supplied label") +
    theme_nature(base_size = 11) +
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
    scale_color_gradientn(colors = NATURE_EXPR_COLORS) +
    theme_nature(base_size = 12) + theme(axis.text.x = element_text(size = 10))
  ggsave(file.path(figure_dir, "07_cluster_marker_dotplot.png"), marker_plot, device = grDevices::png, width = 15, height = 6.5, dpi = 300)
  ggsave(file.path(figure_dir, "07_cluster_marker_dotplot.pdf"), marker_plot, device = grDevices::cairo_pdf, width = 15, height = 6.5)
}

cluster_review <- data.frame(
  seurat_clusters = as.character(0:13),
  provisional_annotation = c(
    "Mixed stromal/epithelial and myeloid signal; unresolved", "Macrophage/DC-enriched myeloid",
    "Ductal epithelial-like; supplied label discordant", "Mixed myeloid/stromal; unresolved",
    "Fibroblast/stromal", "Granulocyte-enriched", "T/NK lymphocyte",
    "Secretory epithelial-like; unresolved", "Mixed macrophage/epithelial signal; unresolved",
    "Endocrine beta-cell-like; supplied label discordant", "Endothelial-enriched",
    "Reg3g-positive epithelial-like; unresolved", "Endocrine Sst/Pyy-positive; supplied label discordant",
    "Krt16/Spink5-positive epithelial/stromal-like; unresolved"
  ),
  supporting_top_markers = c("Tff1, Mecom", "Ccl9, C1qb", "B4galnt2, Rundc1, Krt19", "Gm9750, Cavin1",
    "Mfap5, Lhfp, Col1a1", "Mmp9, Il36g", "Cd3d, Nkg7", "Zg16, Ctrl", "Ero1a, Saa3",
    "Ins1, Ins2", "Cd200, Fabp4, Pecam1", "Serpinb2, Reg3g", "Sst, Pyy", "Spink5, Krt16"),
  confidence = c("low", "moderate", "moderate", "low", "high", "high", "high", "low", "low",
    "high", "moderate", "low", "high", "low"),
  stringsAsFactors = FALSE
)
write.csv(cluster_review, file.path(table_dir, "cluster_annotation_review.csv"), row.names = FALSE)

# Canonical lineage evidence and operational candidate TAM annotation.
marker_panels <- list(
  macrophage = c("Csf1r", "Adgre1", "Lyz2", "Fcgr1", "Cd68", "C1qa", "C1qb", "C1qc", "Trem2"),
  monocyte = c("Ly6c2", "Ccr2", "Plac8", "S100a8", "S100a9"),
  dendritic = c("Itgax", "Flt3", "Xcr1", "Clec10a", "Ccr7"),
  neutrophil = c("Ly6g", "Mpo", "Retnlg", "S100a8", "S100a9"),
  T_NK = c("Cd3d", "Cd3e", "Trac", "Nkg7", "Klrk1", "Gzmb"),
  B_cell = c("Cd79a", "Ms4a1", "Cd19"),
  fibroblast = c("Col1a1", "Col1a2", "Dcn", "Lum", "Pdgfra", "Acta2"),
  endothelial = c("Pecam1", "Cdh5", "Kdr", "Emcn", "Vwf"),
  pericyte_smooth_muscle = c("Rgs5", "Pdgfrb", "Cspg4", "Tagln", "Myh11"),
  ductal_epithelial = c("Epcam", "Krt8", "Krt18", "Krt19", "Sox9"),
  acinar = c("Prss1", "Cela3b", "Amy2a", "Cpa1", "Ctrb1"),
  endocrine = c("Ins1", "Ins2", "Gcg", "Sst", "Pyy", "Chga")
)
all_panel_genes <- unique(unlist(marker_panels))
panel_genes <- intersect(all_panel_genes, rownames(seurat))
write.csv(data.frame(gene = setdiff(all_panel_genes, panel_genes)),
          file.path(table_dir, "marker_panel_genes_absent.csv"), row.names = FALSE)
if (length(panel_genes)) {
  panel_plot <- DotPlot(seurat, features = panel_genes, group.by = "seurat_clusters") +
    RotatedAxis() + ggtitle("Canonical lineage marker evidence by cluster") +
    scale_color_gradientn(colors = NATURE_EXPR_COLORS) + theme_nature(base_size = 9)
  ggsave(file.path(figure_dir, "09_lineage_marker_evidence.png"), panel_plot, device = grDevices::png, width = 17, height = 7, dpi = 300)
  ggsave(file.path(figure_dir, "09_lineage_marker_evidence.pdf"), panel_plot, device = grDevices::cairo_pdf, width = 17, height = 7)
  expr <- GetAssayData(seurat, assay = "RNA", layer = "counts")[panel_genes, , drop = FALSE]
  evidence <- do.call(rbind, lapply(levels(Idents(seurat)), function(cl) {
    cells <- colnames(seurat)[Idents(seurat) == cl]
    data.frame(cluster = cl, gene = panel_genes,
      pct_detected = Matrix::rowMeans(expr[, cells, drop = FALSE] > 0),
      mean_log_normalized = Matrix::rowMeans(GetAssayData(seurat, assay = "RNA", layer = "data")[panel_genes, cells, drop = FALSE]),
      panel = vapply(panel_genes, function(g) names(marker_panels)[vapply(marker_panels, function(x) g %in% x, logical(1))][1], character(1)))
  }))
  write.csv(evidence, file.path(table_dir, "cluster_canonical_marker_evidence.csv"), row.names = FALSE)
}

meta_now <- seurat[[]]
mac_label <- rep(FALSE, nrow(meta_now))
for (label_col in intersect(c("MouseRNAseqData_labels", "IMMGenData_labels"), colnames(meta_now)))
  mac_label <- mac_label | grepl("macrophage", meta_now[[label_col]], ignore.case = TRUE)
mac_identity <- intersect(c("Csf1r", "Adgre1", "Fcgr1", "Cd68", "C1qa", "C1qb", "C1qc", "Trem2"), rownames(seurat))
if (length(mac_identity) < 2) stop("Fewer than two macrophage identity genes detected in the matrix")
mac_expr <- GetAssayData(seurat, assay = "RNA", layer = "counts")[mac_identity, , drop = FALSE]
mac_support <- Matrix::colSums(mac_expr > 0)
seurat$macrophage_identity_markers_detected <- mac_support[colnames(seurat)]
exclusion_panels <- list(
  epithelial = c("Epcam", "Krt8", "Krt18", "Krt19", "Sox9"),
  endocrine = c("Ins1", "Ins2", "Gcg", "Sst", "Pyy", "Chga"),
  fibroblast = c("Col1a1", "Col1a2", "Dcn", "Lum", "Pdgfra"),
  endothelial = c("Pecam1", "Cdh5", "Kdr", "Emcn", "Vwf"),
  lymphoid = c("Cd3d", "Cd3e", "Trac", "Nkg7", "Cd79a", "Ms4a1")
)
nonmyeloid_support <- rep(FALSE, ncol(seurat))
for (genes in exclusion_panels) {
  genes <- intersect(genes, rownames(seurat))
  if (length(genes)) nonmyeloid_support <- nonmyeloid_support | Matrix::colSums(GetAssayData(seurat, assay = "RNA", layer = "counts")[genes, , drop = FALSE] > 0) >= 2
}
seurat$nonmyeloid_lineage_markers_detected <- nonmyeloid_support[colnames(seurat)]
seurat$candidate_TAM <- mac_label & seurat$macrophage_identity_markers_detected >= 2 & !seurat$nonmyeloid_lineage_markers_detected
seurat$TAM_annotation_status <- ifelse(seurat$candidate_TAM, "candidate_TAM",
  ifelse(mac_label & seurat$nonmyeloid_lineage_markers_detected, "macrophage_label_mixed_lineage",
    ifelse(mac_label, "macrophage_label_unconfirmed", "not_macrophage_labeled")))

# Broad whole-tissue lineages for the grouped UMAP. TAMs remain a top-level
# class here and are extracted/reclustered in the dedicated downstream script.
broad_cluster_map <- c(
  "0" = "Unresolved/mixed", "1" = "Myeloid (macrophage/DC)",
  "2" = "Epithelial", "3" = "Unresolved/mixed",
  "4" = "Fibroblast/stromal", "5" = "Granulocyte", "6" = "T/NK",
  "7" = "Epithelial", "8" = "Unresolved/mixed", "9" = "Endocrine",
  "10" = "Endothelial", "11" = "Epithelial", "12" = "Endocrine",
  "13" = "Unresolved/mixed"
)
broad_types <- unname(broad_cluster_map[as.character(seurat$seurat_clusters)])
broad_types[is.na(broad_types)] <- "Unresolved/mixed"
broad_types[seurat$candidate_TAM] <- "TAM"
# Resolve mixed clusters at cell level using canonical broad-lineage panels.
# A unique highest score of >=2 detected markers is required; otherwise the
# cell retains the cluster-level class or remains unresolved/mixed.
lineage_panels <- list(
  "T/NK" = c("Cd3d", "Cd3e", "Trac", "Cd247", "Nkg7"),
  "B cell" = c("Cd79a", "Ms4a1", "Cd19", "Cd74", "Cd37", "Cd22"),
  "Epithelial" = c("Epcam", "Krt8", "Krt18", "Krt19", "Sox9"),
  "Fibroblast/stromal" = c("Col1a1", "Col1a2", "Dcn", "Lum", "Pdgfra", "Acta2"),
  "Endothelial" = c("Pecam1", "Cdh5", "Kdr", "Emcn", "Vwf"),
  "Endocrine" = c("Ins1", "Ins2", "Gcg", "Sst", "Pyy", "Chga")
)
lineage_scores <- vapply(lineage_panels, function(genes) {
  genes <- intersect(genes, rownames(seurat))
  if (!length(genes)) return(rep(0L, ncol(seurat)))
  Matrix::colSums(GetAssayData(seurat, assay = "RNA", layer = "counts")[genes, , drop = FALSE] > 0)
}, numeric(ncol(seurat)))
if (is.null(dim(lineage_scores))) lineage_scores <- matrix(lineage_scores, ncol = 1,
  dimnames = list(NULL, names(lineage_panels)))
lineage_scores <- as.matrix(lineage_scores)
colnames(lineage_scores) <- names(lineage_panels)
best_score <- apply(lineage_scores, 1, max)
best_lineage <- colnames(lineage_scores)[max.col(lineage_scores, ties.method = "first")]
unique_best <- rowSums(lineage_scores == best_score) == 1
supported_lineage <- best_score >= 2 & unique_best & !seurat$candidate_TAM
broad_types[supported_lineage] <- best_lineage[supported_lineage]
cell_type_levels <- names(NATURE_BROAD_CELLTYPE_COLORS)
seurat$broad_cell_type <- factor(broad_types, levels = cell_type_levels)

broad_composition <- seurat[[]] |>
  count(group1, broad_cell_type, name = "cells", .drop = FALSE) |>
  group_by(group1) |>
  mutate(within_group_fraction = cells / sum(cells),
         within_group_percent = 100 * within_group_fraction) |>
  ungroup()
write.csv(broad_composition, file.path(table_dir, "broad_cell_type_composition.csv"), row.names = FALSE)

broad_umap <- DimPlot(
  seurat, reduction = "umap", group.by = "broad_cell_type", split.by = "group1",
  pt.size = 0.24, cols = unname(NATURE_BROAD_CELLTYPE_COLORS[cell_type_levels]), ncol = 2
) +
  ggtitle("Broad cell types by treatment group",
    subtitle = "Marker-supported lineages; ambiguous clusters shown as unresolved/mixed.") +
  theme_nature(base_size = 12) +
  theme(legend.position = "right", legend.title = element_blank(),
    legend.text = element_text(size = 12))
ggsave(file.path(figure_dir, "20_umap_broad_cell_types_by_group.png"), broad_umap,
  device = grDevices::png, width = 14, height = 7.5, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "20_umap_broad_cell_types_by_group.pdf"), broad_umap,
  device = grDevices::cairo_pdf, width = 14, height = 7.5, bg = "white")

write.csv(data.frame(marker = mac_identity), file.path(table_dir, "candidate_TAM_identity_markers_used.csv"), row.names = FALSE)
tam_counts <- seurat[[]] |>
  count(group1, TAM_annotation_status, name = "cells") |>
  group_by(group1) |> mutate(within_group_fraction = cells / sum(cells)) |> ungroup()
write.csv(tam_counts, file.path(table_dir, "candidate_TAM_counts_by_group.csv"), row.names = FALSE)
tam_umap <- DimPlot(seurat, reduction = "umap", group.by = "TAM_annotation_status", pt.size = 0.25,
  cols = unname(NATURE_TAM_STATUS_COLORS)) +
  ggtitle("Macrophage label and marker-supported candidate TAMs") + theme_nature(base_size = 11)
  ggsave(file.path(figure_dir, "10_candidate_TAM_umap.png"), tam_umap, device = grDevices::png, width = 8, height = 6, dpi = 300)
ggsave(file.path(figure_dir, "10_candidate_TAM_umap.pdf"), tam_umap, device = grDevices::cairo_pdf, width = 8, height = 6)

# M1/M2 signatures are exploratory graded programs, not mutually exclusive cell states.
m1_genes <- c("Marco", "Cxcl9", "Cxcl10", "Cxcl11", "Nos2", "Socs1")
m2_genes <- c("Mrc1", "Tgm2", "Retnla", "Chil3", "Arg1", "Ccl22", "Cd163")
m1_present <- intersect(m1_genes, rownames(seurat))
m2_present <- intersect(m2_genes, rownames(seurat))
coverage <- data.frame(signature = c(rep("M1", length(m1_present)), rep("M2", length(m2_present))),
                       gene = c(m1_present, m2_present))
coverage$detected_cells_fraction <- vapply(coverage$gene, function(g)
  mean(GetAssayData(seurat, assay = "RNA", layer = "counts")[g, ] > 0), numeric(1))
write.csv(coverage, file.path(table_dir, "M1_M2_signature_gene_coverage.csv"), row.names = FALSE)
score_signature <- function(genes) if (!length(genes)) rep(NA_real_, ncol(seurat)) else
  Matrix::colMeans(GetAssayData(seurat, assay = "RNA", layer = "data")[genes, , drop = FALSE])
seurat$M1_signature_score <- score_signature(m1_present)
seurat$M2_signature_score <- score_signature(m2_present)
tam_meta <- seurat[[]] |> filter(candidate_TAM)
tam_meta$cell_id <- rownames(tam_meta)
write.csv(tam_meta, file.path(table_dir, "candidate_TAM_cell_scores.csv"), row.names = FALSE)
if (nrow(tam_meta)) {
  score_summary <- tam_meta |> group_by(sample, group1) |>
    summarise(cells = n(), M1_mean = mean(M1_signature_score), M1_median = median(M1_signature_score),
      M2_mean = mean(M2_signature_score), M2_median = median(M2_signature_score), .groups = "drop")
  write.csv(score_summary, file.path(table_dir, "candidate_TAM_M1_M2_by_sample.csv"), row.names = FALSE)
  delta <- data.frame(signature = c("M1", "M2"),
    SI_minus_NC_mean = c(score_summary$M1_mean[score_summary$group1 == "SI"] - score_summary$M1_mean[score_summary$group1 == "NC"],
      score_summary$M2_mean[score_summary$group1 == "SI"] - score_summary$M2_mean[score_summary$group1 == "NC"]))
  delta$direction <- ifelse(delta$SI_minus_NC_mean > 0, "higher_in_SI", ifelse(delta$SI_minus_NC_mean < 0, "lower_in_SI", "equal"))
  delta$limitation <- "Descriptive only; one biological sample per group; no inferential p-values."
  write.csv(delta, file.path(table_dir, "candidate_TAM_prediction_direction.csv"), row.names = FALSE)
  score_long <- tam_meta |> select(group1, M1_signature_score, M2_signature_score) |>
    tidyr::pivot_longer(-group1, names_to = "signature", values_to = "score")
  score_plot <- ggplot(score_long, aes(group1, score, fill = group1)) +
    geom_violin(scale = "width", trim = TRUE, linewidth = 0.25) +
    geom_boxplot(width = 0.12, outlier.shape = NA, alpha = .7) + facet_wrap(~signature, scales = "free_y") +
    scale_fill_manual(values = NATURE_GROUP_COLORS) +
    labs(title = "M1/M2 signature scores in candidate TAMs", x = NULL, y = "Mean log-normalized expression",
      subtitle = "Descriptive cells; n = 1 biological sample per group") + theme_nature(base_size = 11) + theme(legend.position = "none")
  ggsave(file.path(figure_dir, "11_candidate_TAM_M1_M2_scores.png"), score_plot, device = grDevices::png, width = 9, height = 5, dpi = 300)
  ggsave(file.path(figure_dir, "11_candidate_TAM_M1_M2_scores.pdf"), score_plot, device = grDevices::cairo_pdf, width = 9, height = 5)
  polar_genes <- intersect(c(m1_genes, m2_genes), rownames(seurat))
  if (length(polar_genes)) {
    gene_long <- FetchData(seurat, vars = c("group1", "candidate_TAM", polar_genes)) |>
      filter(candidate_TAM) |> tidyr::pivot_longer(cols = all_of(polar_genes), names_to = "gene", values_to = "expression")
    gene_plot <- ggplot(gene_long, aes(group1, expression, fill = group1)) +
      geom_violin(scale = "width", trim = TRUE, linewidth = .2) + facet_wrap(~gene, scales = "free_y", ncol = 4) +
      scale_fill_manual(values = NATURE_GROUP_COLORS) +
      labs(title = "M1/M2 marker expression in candidate TAMs", x = NULL, y = "Log-normalized expression") +
      theme_nature(base_size = 9) + theme(legend.position = "none")
    ggsave(file.path(figure_dir, "12_candidate_TAM_polarization_markers.png"), gene_plot, device = grDevices::png, width = 12, height = 9, dpi = 300)
    ggsave(file.path(figure_dir, "12_candidate_TAM_polarization_markers.pdf"), gene_plot, device = grDevices::cairo_pdf, width = 12, height = 9)
  }
}

saveRDS(seurat, file.path(intermediate_dir, "seurat_object.rds"), compress = "gzip")
writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo.txt"), useBytes = TRUE)

cat("Analysis complete. Results:", results_dir, "\n")
cat("Cells used:", ncol(seurat), "of", ncol(counts), "\n")
cat("Clusters:", nlevels(Idents(seurat)), "\n")
cat("No treatment-level inferential DE was run: one biological sample per group.\n")
