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

meta <- tam[[]] |>
  mutate(cluster_detailed = as.character(cluster_detailed),
    user_defined_TAM_class = case_when(
      cluster_detailed %in% c("0", "1", "2", "5") ~ "M1 (clusters 0, 1, 2, 5)",
      cluster_detailed == "3" ~ "M2 (cluster 3)",
      cluster_detailed == "4" ~ "Epithelial-like; possible mixed/doublet (cluster 4)",
      cluster_detailed == "6" ~ "Acinar-like; possible non-macrophage (cluster 6)",
      TRUE ~ "Unassigned"
    ))

class_levels <- c("M1 (clusters 0, 1, 2, 5)", "M2 (cluster 3)",
  "Epithelial-like; possible mixed/doublet (cluster 4)",
  "Acinar-like; possible non-macrophage (cluster 6)")
summary <- meta |>
  count(group1, user_defined_TAM_class, name = "cells") |>
  complete(group1, user_defined_TAM_class = class_levels, fill = list(cells = 0)) |>
  mutate(user_defined_TAM_class = factor(user_defined_TAM_class, levels = class_levels)) |>
  group_by(group1) |>
  mutate(total_candidate_TAMs = sum(cells), fraction = cells / total_candidate_TAMs,
         percent = 100 * fraction) |>
  ungroup()
write.csv(summary, file.path(table_dir, "user_defined_TAM_class_composition.csv"), row.names = FALSE)

make_pie <- function(group_name) {
  dat <- summary |> filter(group1 == group_name)
  ggplot(dat, aes(x = 1, y = cells, fill = user_defined_TAM_class)) +
    geom_col(width = 1, color = "white", linewidth = 0.35) +
    coord_polar(theta = "y") +
    scale_fill_manual(values = NATURE_TAM_CLASS_COLORS, drop = FALSE) +
    labs(title = paste0(group_name, " (n = ", unique(dat$total_candidate_TAMs), ")")) +
    theme_void(base_size = 11) + theme(plot.title = element_text(face = "bold", hjust = 0.5),
      legend.position = "none", plot.background = element_rect(fill = "white", color = NA))
}
make_key <- function(group_name) {
  dat <- summary |> filter(group1 == group_name) |>
    mutate(label = sprintf("%s  %s cells  (%.1f%%)", user_defined_TAM_class, cells, percent),
      row = factor(user_defined_TAM_class, levels = rev(class_levels)))
  ggplot(dat, aes(y = row)) +
    geom_point(aes(x = 0, color = user_defined_TAM_class), size = 3) +
    geom_text(aes(x = 0.12, label = label), hjust = 0, size = 3.1, color = "#222222") +
    scale_color_manual(values = NATURE_TAM_CLASS_COLORS, drop = FALSE) +
    scale_y_discrete(limits = rev(class_levels)) + coord_cartesian(xlim = c(-0.05, 3.2), clip = "off") +
    labs(title = paste0(group_name, " class labels and proportions")) +
    theme_void(base_size = 9) + theme(plot.title = element_text(face = "bold", size = 10),
      legend.position = "none", plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(4, 8, 4, 0))
}
figure <- (make_pie("NC") | make_key("NC") | make_pie("SI") | make_key("SI")) +
  plot_layout(widths = c(1, 1.6, 1, 1.6)) +
  plot_annotation(title = "Candidate TAM composition using user-defined cluster labels",
    subtitle = "M1 = clusters 0, 1, 2, 5; M2 = cluster 3. Clusters 4 and 6 retain non-macrophage/mixed-lineage review flags.",
    theme = theme_nature(12))

ggsave(file.path(figure_dir, "18_user_defined_TAM_class_pie.png"), figure,
  device = grDevices::png, width = 17, height = 7, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "18_user_defined_TAM_class_pie.pdf"), figure,
  device = grDevices::cairo_pdf, width = 17, height = 7, bg = "white")

cat("User-defined TAM class composition:\n")
print(summary |> select(group1, user_defined_TAM_class, cells, total_candidate_TAMs, percent))
