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

# Apply the user's definitions, aggregating the four M1 clusters into one type.
class_levels <- c(
  "M1 (clusters 0, 1, 2, 5)",
  "M2 (cluster 3)",
  "Epithelial-like; possible mixed/doublet (cluster 4)",
  "Acinar-like; possible non-macrophage (cluster 6)"
)

meta <- tam[[]] |>
  mutate(cluster_detailed = as.character(cluster_detailed),
    user_defined_TAM_class = case_when(
      cluster_detailed %in% c("0", "1", "2", "5") ~ class_levels[[1]],
      cluster_detailed == "3" ~ class_levels[[2]],
      cluster_detailed == "4" ~ class_levels[[3]],
      cluster_detailed == "6" ~ class_levels[[4]],
      TRUE ~ "Unassigned"
    ))

summary <- meta |>
  count(group1, user_defined_TAM_class, name = "cells") |>
  complete(group1, user_defined_TAM_class = class_levels, fill = list(cells = 0)) |>
  mutate(user_defined_TAM_class = factor(user_defined_TAM_class, levels = class_levels)) |>
  group_by(group1) |>
  mutate(total_TAMs = sum(cells), fraction = cells / total_TAMs,
    percent = 100 * fraction) |>
  ungroup()

write.csv(summary |>
  mutate(user_defined_TAM_class = as.character(user_defined_TAM_class)),
  file.path(table_dir, "candidate_TAM_cell_type_composition.csv"), row.names = FALSE)

make_pie <- function(group_name) {
  dat <- summary |> filter(group1 == group_name, cells > 0)
  ggplot(dat, aes(x = 1, y = cells, fill = user_defined_TAM_class)) +
    geom_col(width = 1, color = "white", linewidth = 0.55) +
    coord_polar(theta = "y", start = 0) +
    scale_fill_manual(values = NATURE_TAM_CLASS_COLORS, drop = FALSE) +
    labs(title = paste0(group_name, " TAMs (n = ", unique(dat$total_TAMs), ")")) +
    theme_void(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
      legend.position = "none", plot.background = element_rect(fill = "white", color = NA))
}

make_key <- function(group_name) {
  dat <- summary |> filter(group1 == group_name) |>
    mutate(label = sprintf("%s  %s cells  (%.1f%%)", user_defined_TAM_class, cells, percent),
      row = factor(user_defined_TAM_class, levels = rev(class_levels)))
  ggplot(dat, aes(y = row)) +
    geom_point(aes(x = 0, color = user_defined_TAM_class), size = 3) +
    geom_text(aes(x = 0.12, label = label), hjust = 0, size = 3.15, color = "#222222") +
    scale_color_manual(values = NATURE_TAM_CLASS_COLORS, drop = FALSE) +
    scale_y_discrete(limits = rev(class_levels)) +
    coord_cartesian(xlim = c(-0.05, 3.8), clip = "off") +
    labs(title = paste0(group_name, " TAM cell types")) +
    theme_void(base_size = 9) +
    theme(plot.title = element_text(face = "bold", size = 11),
      legend.position = "none", plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(4, 8, 4, 0))
}

figure <- (make_pie("NC") | make_key("NC") | make_pie("SI") | make_key("SI")) +
  plot_layout(widths = c(1, 1.8, 1, 1.8)) +
  plot_annotation(title = "TAM cell-type composition within each group",
    subtitle = "M1 combines clusters 0, 1, 2, and 5; M2 is cluster 3. Each pie uses that group's total TAMs as denominator (100%).",
    theme = theme_nature(12))

ggsave(file.path(figure_dir, "18_TAM_cell_type_composition_pie.png"), figure,
  device = grDevices::png, width = 18, height = 7.5, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "18_TAM_cell_type_composition_pie.pdf"), figure,
  device = grDevices::cairo_pdf, width = 18, height = 7.5, bg = "white")

cat("TAM cell-type composition (within-group TAM denominator):\n")
print(summary |> select(group1, user_defined_TAM_class, cells, total_TAMs, percent))
cat("Each group has one biological sample; results are descriptive.\n")
