suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})
source("plot_style.R")

results_dir <- file.path("..", "03result")
figure_dir <- file.path(results_dir, "figures")
table_dir <- file.path(results_dir, "tables")
seurat <- readRDS(file.path(results_dir, "intermediate", "seurat_object.rds"))
meta <- seurat[[]]

# Broad cell-type proportions and group-specific full pie charts.
broad_levels <- names(NATURE_BROAD_CELLTYPE_COLORS)
broad_composition <- meta |>
  mutate(broad_cell_type = factor(as.character(broad_cell_type), levels = broad_levels)) |>
  count(group1, broad_cell_type, name = "cells", .drop = FALSE) |>
  group_by(group1) |>
  mutate(total_cells = sum(cells), fraction = cells / total_cells,
         percent = 100 * fraction) |>
  ungroup()
write.csv(broad_composition, file.path(table_dir, "broad_cell_type_composition.csv"), row.names = FALSE)

make_broad_pie <- function(group_name) {
  dat <- broad_composition |> filter(group1 == group_name)
  ggplot(dat, aes(x = 1, y = cells, fill = broad_cell_type)) +
    geom_col(width = 1, color = "white", linewidth = 0.45) +
    coord_polar(theta = "y") +
    scale_fill_manual(values = NATURE_BROAD_CELLTYPE_COLORS, drop = FALSE) +
    labs(title = paste0(group_name, " (n = ", unique(dat$total_cells), ")")) +
    theme_void(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 15),
      legend.position = "none", plot.background = element_rect(fill = "white", color = NA))
}

make_broad_key <- function(group_name) {
  dat <- broad_composition |> filter(group1 == group_name) |>
    mutate(label = sprintf("%s (%.1f%%)", broad_cell_type, percent),
      row = factor(as.character(broad_cell_type), levels = rev(broad_levels)))
  ggplot(dat, aes(y = row)) +
    geom_point(aes(x = 0, color = broad_cell_type), size = 3.2) +
    geom_text(aes(x = 0.14, label = label), hjust = 0, size = 4.0, color = "#222222") +
    scale_color_manual(values = NATURE_BROAD_CELLTYPE_COLORS, drop = FALSE) +
    scale_y_discrete(limits = rev(broad_levels)) +
    coord_cartesian(xlim = c(-0.05, 4.05), clip = "off") +
    theme_void(base_size = 12) +
    theme(legend.position = "none", plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(2, 8, 2, 0))
}

make_broad_group <- function(group_name) {
  wrap_plots(make_broad_pie(group_name), make_broad_key(group_name),
    ncol = 2, widths = c(1.05, 1.25))
}
broad_pie_figure <- wrap_plots(make_broad_group("NC"), make_broad_group("SI"), ncol = 2) +
  plot_annotation(title = "Whole-tissue broad cell-type composition",
    subtitle = "Each pie uses the total captured cells in its group as denominator; one biological sample per group.",
    theme = theme_nature(12))
ggsave(file.path(figure_dir, "21_whole_tissue_cell_type_composition_pie.png"), broad_pie_figure,
  device = grDevices::png, width = 17, height = 7.5, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "21_whole_tissue_cell_type_composition_pie.pdf"), broad_pie_figure,
  device = grDevices::cairo_pdf, width = 17, height = 7.5, bg = "white")

cluster_review <- read.csv(file.path(table_dir, "cluster_annotation_review.csv"),
  stringsAsFactors = FALSE, check.names = FALSE)
short_labels <- c(
  "Mixed stroma/epithelial/myeloid", "Macrophage/DC-enriched", "Ductal epithelial-like",
  "Mixed myeloid/stromal", "Fibroblast/stromal", "Granulocyte-enriched", "T/NK lymphocyte",
  "Secretory epithelial-like", "Mixed macrophage/epithelial", "Endocrine beta-like",
  "Endothelial-enriched", "Reg3g epithelial-like", "Sst/Pyy endocrine",
  "Krt16/Spink5 epithelial/stromal"
)
cluster_review$short_label <- short_labels[match(cluster_review$seurat_clusters, as.character(0:13))]
cluster_review$cluster <- factor(cluster_review$seurat_clusters, levels = as.character(0:13))

composition <- meta |>
  mutate(cluster = factor(as.character(seurat_clusters), levels = as.character(0:13))) |>
  count(group1, cluster, name = "cells") |>
  complete(group1, cluster, fill = list(cells = 0)) |>
  group_by(group1) |>
  mutate(total_cells = sum(cells), fraction = cells / total_cells, percent = 100 * fraction) |>
  ungroup() |>
  left_join(cluster_review |> select(cluster, short_label, provisional_annotation, supporting_top_markers, confidence), by = "cluster")
write.csv(composition, file.path(table_dir, "whole_tissue_cluster_composition.csv"), row.names = FALSE)

candidate_summary <- meta |>
  mutate(cell_class = ifelse(candidate_TAM, "Candidate TAM", "Other captured cells")) |>
  count(group1, cell_class, name = "cells") |>
  complete(group1, cell_class = names(NATURE_CAPTURED_CLASS_COLORS), fill = list(cells = 0)) |>
  group_by(group1) |>
  mutate(total_cells = sum(cells), fraction = cells / total_cells, percent = 100 * fraction) |>
  ungroup()
write.csv(candidate_summary, file.path(table_dir, "candidate_TAM_pie_chart_data.csv"), row.names = FALSE)

make_candidate_pie <- function(group_name) {
  dat <- candidate_summary |> filter(group1 == group_name)
  ggplot(dat, aes(x = 1, y = cells, fill = cell_class)) +
    geom_col(width = 1, color = "white", linewidth = 0.35) + coord_polar(theta = "y") +
    scale_fill_manual(values = NATURE_CAPTURED_CLASS_COLORS, drop = FALSE) +
    labs(title = paste0(group_name, " (n = ", unique(dat$total_cells), ")")) +
    theme_void(base_size = 12) + theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
      legend.position = "none", plot.background = element_rect(fill = "white", color = NA))
}
make_candidate_key <- function(group_name) {
  dat <- candidate_summary |> filter(group1 == group_name) |>
    mutate(short_label = recode(cell_class,
      "Candidate TAM" = "Candidate TAM",
      "Other captured cells" = "Other cells"),
      label = sprintf("%s (%.1f%%)", short_label, percent),
      column = if_else(cell_class == "Candidate TAM", 0.8, 3.0))
  ggplot(dat, aes(y = 1)) +
    geom_point(aes(x = column, color = cell_class), size = 3.5) +
    geom_text(aes(x = column + 0.15, label = label), hjust = 0, size = 4.2, color = "#222222") +
    scale_color_manual(values = NATURE_CAPTURED_CLASS_COLORS, drop = FALSE) +
    scale_y_continuous(breaks = NULL) +
    coord_cartesian(xlim = c(0.55, 5.2), ylim = c(0.75, 1.25), clip = "off") +
    theme_void(base_size = 12) +
    theme(legend.position = "none",
      plot.background = element_rect(fill = "white", color = NA), plot.margin = margin(4, 8, 4, 0))
}
make_candidate_group <- function(group_name) {
  make_candidate_pie(group_name) / make_candidate_key(group_name) +
    plot_layout(heights = c(4.2, 0.75))
}
candidate_figure <- (make_candidate_group("NC") | make_candidate_group("SI")) +
  plot_annotation(title = "Candidate TAM fraction among captured cells",
    subtitle = "Candidate TAMs use the marker-supported operational definition; one biological sample per group.",
    theme = theme_nature(12))
ggsave(file.path(figure_dir, "17_candidate_TAM_fraction_pie.png"), candidate_figure,
  device = grDevices::png, width = 12, height = 6.5, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "17_candidate_TAM_fraction_pie.pdf"), candidate_figure,
  device = grDevices::cairo_pdf, width = 12, height = 6.5, bg = "white")

make_pie <- function(group_name) {
  dat <- composition |> filter(group1 == group_name)
  ggplot(dat, aes(x = 1, y = cells, fill = cluster)) +
    geom_col(width = 1, color = "white", linewidth = 0.35) +
    coord_polar(theta = "y") +
    scale_fill_manual(values = nature_cluster_color_values(levels(dat$cluster)), drop = FALSE) +
    labs(title = paste0(group_name, " (n = ", unique(dat$total_cells), ")")) +
    theme_void(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
      plot.background = element_rect(fill = "white", color = NA),
      legend.position = "none")
}

make_key <- function(group_name) {
  dat <- composition |> filter(group1 == group_name) |>
    mutate(label = sprintf("C%s  %s  %s cells  (%.1f%%)", cluster, short_label, cells, percent),
      row = factor(as.character(cluster), levels = rev(as.character(0:13))))
  ggplot(dat, aes(y = row)) +
    geom_point(aes(x = 0, color = cluster), size = 3) +
    geom_text(aes(x = 0.12, label = label), hjust = 0, size = 4.0, color = "#222222") +
    scale_color_manual(values = nature_cluster_color_values(as.character(0:13)), drop = FALSE) +
    scale_y_discrete(limits = rev(as.character(0:13))) +
    coord_cartesian(xlim = c(-0.05, 3.35), clip = "off") +
    labs(title = paste0(group_name, " cluster labels and proportions")) +
    theme_void(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 12),
      legend.position = "none", plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(4, 8, 4, 0))
}

figure <- (make_pie("NC") | make_key("NC") | make_pie("SI") | make_key("SI")) +
  plot_layout(widths = c(1.0, 1.65, 1.0, 1.65), guides = "collect") +
  plot_annotation(title = "Whole-tissue cell composition by transcriptomic cluster",
    subtitle = "14 de novo clusters; marker-based cell labels are provisional. Each key lists every cluster, cell count, and within-group percentage. One biological sample per group.",
    theme = theme_nature(12))

ggsave(file.path(figure_dir, "19_whole_tissue_cell_composition_pie.png"), figure,
  device = grDevices::png, width = 19, height = 11, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "19_whole_tissue_cell_composition_pie.pdf"), figure,
  device = grDevices::cairo_pdf, width = 19, height = 11, bg = "white")

cat("Whole-tissue clusters:", length(unique(meta$seurat_clusters)), "\n")
print(composition |> select(group1, cluster, short_label, cells, total_cells, percent))
