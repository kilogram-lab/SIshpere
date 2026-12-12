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

# Combine the user-defined M1 subclusters. C4 and C6 retain provisional labels.
class_levels <- c(
  "M1 (clusters 0, 1, 2, 5)",
  "M2 (cluster 3)",
  "Epithelial-like; possible mixed/doublet (cluster 4)",
  "Acinar-like; possible non-macrophage (cluster 6)"
)
short_labels <- c("M1-like", "M2-like", "Epithelial-like", "Acinar-like")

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
    labs(title = paste0(group_name, " (n = ", unique(dat$total_TAMs), " TAMs)")) +
    theme_void(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 15),
      legend.position = "none", plot.background = element_rect(fill = "white", color = NA))
}

make_key <- function(group_name) {
  dat <- summary |> filter(group1 == group_name) |>
    mutate(class_index = match(as.character(user_defined_TAM_class), class_levels),
      short_label = short_labels[class_index],
      label = sprintf("%s (%.1f%%)", short_label, percent),
      column = if_else(class_index %% 2L == 1L, 0.8, 3.0),
      row = if_else(class_index <= 2L, 2, 1))
  ggplot(dat, aes(y = row)) +
    geom_point(aes(x = column, color = user_defined_TAM_class), size = 3.5) +
    geom_text(aes(x = column + 0.15, label = label), hjust = 0, size = 4.5, color = "#222222") +
    scale_color_manual(values = NATURE_TAM_CLASS_COLORS, drop = FALSE) +
    scale_y_continuous(breaks = NULL) +
    coord_cartesian(xlim = c(0.55, 5.2), ylim = c(0.45, 2.55), clip = "off") +
    theme_void(base_size = 12) +
    theme(legend.position = "none", plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(0, 8, 4, 8))
}

make_group_panel <- function(group_name) {
  make_pie(group_name) / make_key(group_name) + plot_layout(heights = c(4.2, 0.95))
}

figure <- (make_group_panel("NC") | make_group_panel("SI")) +
  plot_annotation(title = "Exploratory candidate-TAM state composition",
    subtitle = "M1-like/M2-like labels follow the user-defined cluster mapping; each pie uses that group's candidate TAMs.",
    theme = theme_nature(13))

ggsave(file.path(figure_dir, "18_TAM_cell_type_composition_pie.png"), figure,
  device = grDevices::png, width = 12, height = 6.5, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "18_TAM_cell_type_composition_pie.pdf"), figure,
  device = grDevices::cairo_pdf, width = 12, height = 6.5, bg = "white")

cat("TAM cell-type composition (within-group TAM denominator):\n")
print(summary |> select(group1, user_defined_TAM_class, cells, total_TAMs, percent))
cat("Each group has one biological sample; results are descriptive.\n")
