suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})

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

group_n <- summary |>
  distinct(group1, total_candidate_TAMs) |>
  transmute(label = paste0(group1, " (n=", total_candidate_TAMs, ")")) |>
  pull(label) |>
  paste(collapse = "     ")

pie <- ggplot(summary, aes(x = 1, y = cells, fill = user_defined_TAM_class)) +
  geom_col(width = 1, color = "white", linewidth = 0.35) +
  coord_polar(theta = "y") +
  facet_wrap(~group1, nrow = 1) +
  scale_fill_manual(values = c("M1 (clusters 0, 1, 2, 5)" = "#4477AA",
    "M2 (cluster 3)" = "#CC6677",
    "Epithelial-like; possible mixed/doublet (cluster 4)" = "#DDAA33",
    "Acinar-like; possible non-macrophage (cluster 6)" = "#999999")) +
  labs(title = "Candidate TAM composition using user-defined cluster labels",
    subtitle = paste0(group_n, "\nCluster 4 and 6 retain non-macrophage/mixed-lineage review flags"),
    fill = "User-defined class") +
  theme_void(base_size = 11) +
  theme(strip.text = element_text(face = "bold", size = 14),
    legend.position = "bottom", legend.text = element_text(size = 9),
    plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = 10))

ggsave(file.path(figure_dir, "18_user_defined_TAM_class_pie.png"), pie,
  device = grDevices::png, width = 11, height = 6.5, dpi = 300)
ggsave(file.path(figure_dir, "18_user_defined_TAM_class_pie.pdf"), pie,
  device = grDevices::cairo_pdf, width = 11, height = 6.5)

cat("User-defined TAM class composition:\n")
print(summary |> select(group1, user_defined_TAM_class, cells, total_candidate_TAMs, percent))
