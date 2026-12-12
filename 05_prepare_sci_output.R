suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
source("plot_style.R")

results_dir <- file.path("..", "03result")
source_figures <- file.path(results_dir, "figures")
out_dir <- Sys.getenv("SISHERE_MANUSCRIPT_OUT")
if (!nzchar(out_dir)) stop("Set SISHERE_MANUSCRIPT_OUT to the manuscript output directory.")
out_figures <- file.path(out_dir, "figures")
out_tables <- file.path(out_dir, "tables")
dir.create(out_figures, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)

# Copy only figures already produced by the project analysis scripts.
figure_map <- c(
  "01_QC_metrics" = "01_qc_metrics",
  "03_umap_clusters" = "03_umap_clusters",
  "04_umap_broad_cell_types_by_group" = "20_umap_broad_cell_types_by_group",
  "05_whole_tissue_cell_type_composition" = "21_whole_tissue_cell_type_composition_pie",
  "06_TAM_recluster_umap_by_group" = "16_candidate_TAM_recluster_by_group",
  "08_TAM_cell_type_composition" = "18_TAM_cell_type_composition_pie",
  "S1_top_cluster_markers" = "07_cluster_marker_dotplot"
)
for (dest in names(figure_map)) {
  for (ext in c("pdf", "png")) {
    source_file <- file.path(source_figures, paste0(figure_map[[dest]], ".", ext))
    if (!file.exists(source_file)) stop("Required analysis figure is missing: ", source_file)
    file.copy(source_file, file.path(out_figures, paste0(dest, ".", ext)), overwrite = TRUE)
  }
}

# A compact canonical marker dot plot replaces the crowded all-marker panel.
seurat <- readRDS(file.path(results_dir, "intermediate", "seurat_object.rds"))
lineage_markers <- c("Cd3d", "Trac", "Cd79a", "Ms4a1", "Csf1r", "Adgre1", "C1qa", "Trem2",
  "S100a8", "S100a9", "Epcam", "Krt19", "Col1a1", "Dcn", "Pecam1", "Cdh5", "Ins1", "Sst")
lineage_markers <- intersect(lineage_markers, rownames(seurat))
lineage_plot <- DotPlot(seurat, features = lineage_markers, group.by = "seurat_clusters") +
  RotatedAxis() + scale_color_gradientn(colors = NATURE_EXPR_COLORS) +
  labs(title = "Canonical lineage markers across transcriptomic clusters", x = NULL,
    y = "Cluster", color = "Average expression", size = "Percent expressed") +
  theme_nature(12) + theme(axis.text.x = element_text(size = 11), axis.text.y = element_text(size = 11))
ggsave(file.path(source_figures, "02_lineage_marker_dotplot.png"), lineage_plot,
  device = grDevices::png, width = 12, height = 7, dpi = 600, bg = "white")
ggsave(file.path(source_figures, "02_lineage_marker_dotplot.pdf"), lineage_plot,
  device = grDevices::cairo_pdf, width = 12, height = 7, bg = "white")
file.copy(file.path(source_figures, "02_lineage_marker_dotplot.png"),
  file.path(out_figures, "02_lineage_marker_dotplot.png"), overwrite = TRUE)
file.copy(file.path(source_figures, "02_lineage_marker_dotplot.pdf"),
  file.path(out_figures, "02_lineage_marker_dotplot.pdf"), overwrite = TRUE)

# TAM subcluster marker panel: descriptive support for the exploratory reclustering.
tam <- readRDS(file.path(results_dir, "intermediate", "candidate_TAM_reclustered.rds"))
tam_markers <- c("Csf1r", "Adgre1", "Lyz2", "C1qa", "Trem2", "Apoe", "Spp1",
  "H2-Ab1", "Cd74", "Ccr2", "Ly6c2", "S100a8", "S100a9", "Isg15", "Ifit1",
  "Stat1", "Nos2", "Il1b", "Tnf", "Cd86", "Mrc1", "Arg1", "Retnla", "Chil3", "Il10")
tam_markers <- intersect(tam_markers, rownames(tam))
tam_plot <- DotPlot(tam, features = tam_markers, group.by = "cluster_by_group") +
  RotatedAxis() + scale_color_gradientn(colors = NATURE_EXPR_COLORS) +
  labs(title = "Candidate TAM subcluster markers", x = NULL, y = "Subcluster",
    color = "Average expression", size = "Percent expressed") +
  theme_nature(12) + theme(axis.text.x = element_text(size = 10, angle = 50, hjust = 1),
    axis.text.y = element_text(size = 11))
ggsave(file.path(source_figures, "07_TAM_subcluster_marker_dotplot.png"), tam_plot,
  device = grDevices::png, width = 14, height = 8, dpi = 600, bg = "white")
ggsave(file.path(source_figures, "07_TAM_subcluster_marker_dotplot.pdf"), tam_plot,
  device = grDevices::cairo_pdf, width = 14, height = 8, bg = "white")
file.copy(file.path(source_figures, "07_TAM_subcluster_marker_dotplot.png"),
  file.path(out_figures, "07_TAM_subcluster_marker_dotplot.png"), overwrite = TRUE)
file.copy(file.path(source_figures, "07_TAM_subcluster_marker_dotplot.pdf"),
  file.path(out_figures, "07_TAM_subcluster_marker_dotplot.pdf"), overwrite = TRUE)
file.remove(file.path(out_figures, "07_TAM_cell_type_composition.png"),
  file.path(out_figures, "07_TAM_cell_type_composition.pdf"))

file.copy(file.path(results_dir, "tables", "sample_qc_summary.csv"),
  file.path(out_tables, "sample_QC_summary.csv"), overwrite = TRUE)
file.copy(file.path(results_dir, "tables", "biological_sample_counts.csv"),
  file.path(out_tables, "biological_sample_counts.csv"), overwrite = TRUE)
file.copy(file.path(results_dir, "tables", "broad_cell_type_composition.csv"),
  file.path(out_tables, "broad_cell_type_composition.csv"), overwrite = TRUE)
file.copy(file.path(results_dir, "tables", "candidate_TAM_cluster_counts_by_group.csv"),
  file.path(out_tables, "TAM_subcluster_composition.csv"), overwrite = TRUE)
file.copy(file.path(results_dir, "tables", "user_defined_TAM_class_composition.csv"),
  file.path(out_tables, "TAM_user_defined_class_composition.csv"), overwrite = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "R_sessionInfo.txt"), useBytes = TRUE)
cat("Selected, code-generated figures and tables copied to", normalizePath(out_dir, winslash = "/"), "\n")
