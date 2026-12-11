suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  library(patchwork)
})
source("plot_style.R")

results_dir <- file.path("..", "03result")
figure_dir <- file.path(results_dir, "figures")
table_dir <- file.path(results_dir, "tables")
tam <- readRDS(file.path(results_dir, "intermediate", "candidate_TAM_reclustered.rds"))

# Preserve the user's cluster definitions while retaining every TAM subcluster
# as its own pie slice. Cluster 4 and 6 are explicitly flagged for lineage review.
cluster_levels <- as.character(0:6)
cluster_info <- tibble(
  cluster_detailed = cluster_levels,
  user_class = c("M1", "M1", "M1", "M2", "Review", "M1", "Review"),
  subtype = c(
    "Ccl8/Stab1/Ms4a7 chemokine-scavenger-like",
    "Innate-response/lipid-associated macrophage-like",
    "Nos2/Mmp12 inflammatory/remodeling-like",
    "S100a8/S100a9 myeloid-like; epithelial signal to review",
    "Cdh1/Epha2 epithelial-like; possible mixed/doublet",
    "Timd4/Marco resident/clearance-like",
    "Cpa1/Cela3b/Zg16 acinar-like; possible non-TAM"
  )
)

summary <- tam[[]] |>
  mutate(cluster_detailed = as.character(cluster_detailed)) |>
  count(group1, cluster_detailed, name = "cells") |>
  complete(group1, cluster_detailed = cluster_levels, fill = list(cells = 0)) |>
  left_join(cluster_info, by = "cluster_detailed") |>
  group_by(group1) |>
  mutate(total_TAMs = sum(cells), fraction = cells / total_TAMs,
    percent = 100 * fraction,
    slice_label = paste0("C", cluster_detailed, " · ", user_class)) |>
  ungroup() |>
  mutate(cluster_detailed = factor(cluster_detailed, levels = cluster_levels),
    slice_label = factor(slice_label, levels = paste0("C", cluster_levels, " · ", cluster_info$user_class)))

write.csv(summary |>
  mutate(cluster_detailed = as.character(cluster_detailed), slice_label = as.character(slice_label)),
  file.path(table_dir, "candidate_TAM_subcluster_composition.csv"), row.names = FALSE)

cluster_colors <- nature_cluster_color_values(cluster_levels)
slice_colors <- stats::setNames(unname(cluster_colors), paste0("C", cluster_levels, " · ", cluster_info$user_class))

make_pie <- function(group_name) {
  dat <- summary |> filter(group1 == group_name, cells > 0)
  ggplot(dat, aes(x = 1, y = cells, fill = slice_label)) +
    geom_col(width = 1, color = "white", linewidth = 0.55) +
    coord_polar(theta = "y", start = 0) +
    scale_fill_manual(values = slice_colors, drop = FALSE) +
    labs(title = paste0(group_name, " TAMs (n = ", unique(dat$total_TAMs), ")")) +
    theme_void(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
      legend.position = "none", plot.background = element_rect(fill = "white", color = NA))
}

make_key <- function(group_name) {
  dat <- summary |> filter(group1 == group_name) |>
    mutate(label = sprintf("C%s  %s  %s  %s cells  (%.1f%%)",
      cluster_detailed, user_class, subtype, cells, percent),
      row = factor(cluster_detailed, levels = rev(cluster_levels)))
  ggplot(dat, aes(y = row)) +
    geom_point(aes(x = 0, color = cluster_detailed), size = 3) +
    geom_text(aes(x = 0.12, label = label), hjust = 0, size = 3.15, color = "#222222") +
    scale_color_manual(values = cluster_colors, drop = FALSE) +
    scale_y_discrete(limits = rev(cluster_levels), labels = paste0("C", rev(cluster_levels))) +
    coord_cartesian(xlim = c(-0.05, 3.7), clip = "off") +
    labs(title = paste0(group_name, " TAM subclusters")) +
    theme_void(base_size = 9) +
    theme(plot.title = element_text(face = "bold", size = 11),
      legend.position = "none", plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(4, 8, 4, 0))
}

figure <- (make_pie("NC") | make_key("NC") | make_pie("SI") | make_key("SI")) +
  plot_layout(widths = c(1, 1.8, 1, 1.8)) +
  plot_annotation(title = "TAM subcluster composition within each group",
    subtitle = "Each pie is normalized to that group's total TAMs (100%). Cluster colors are consistent between groups; C4 and C6 are flagged for lineage review.",
    theme = theme_nature(12))

ggsave(file.path(figure_dir, "18_TAM_subcluster_composition_pie.png"), figure,
  device = grDevices::png, width = 18, height = 7.5, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "18_TAM_subcluster_composition_pie.pdf"), figure,
  device = grDevices::cairo_pdf, width = 18, height = 7.5, bg = "white")

cat("TAM subcluster composition (within-group TAM denominator):\n")
print(summary |> select(group1, cluster_detailed, user_class, subtype,
  cells, total_TAMs, percent))
cat("All pies are normalized within group; one biological sample per group.\n")
