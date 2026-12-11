suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(scales)
})

results_dir <- file.path("..", "03result")
figure_dir <- file.path(results_dir, "figures")
table_dir <- file.path(results_dir, "tables")
seurat <- readRDS(file.path(results_dir, "intermediate", "seurat_object.rds"))
meta <- seurat[[]]

summary <- meta |>
  mutate(cell_class = ifelse(candidate_TAM, "Candidate TAM", "Other captured cells")) |>
  count(group1, cell_class, name = "cells") |>
  group_by(group1) |>
  mutate(total_cells = sum(cells), fraction = cells / total_cells,
         percent = 100 * fraction) |>
  ungroup()
write.csv(summary, file.path(table_dir, "candidate_TAM_pie_chart_data.csv"), row.names = FALSE)

tam_text <- summary |>
  filter(cell_class == "Candidate TAM") |>
  mutate(label = paste0(group1, ": ", cells, "/", total_cells,
                        " cells (", percent_format(accuracy = 0.1)(fraction), ")")) |>
  pull(label) |>
  paste(collapse = "     ")

pie <- ggplot(summary, aes(x = 1, y = cells, fill = cell_class)) +
  geom_col(width = 1, color = "white", linewidth = 0.35) +
  coord_polar(theta = "y") +
  facet_wrap(~group1, nrow = 1) +
  scale_fill_manual(values = c("Candidate TAM" = "#CC6677", "Other captured cells" = "#D9D9D9")) +
  labs(title = "Candidate TAM fraction among captured cells",
       subtitle = paste0(tam_text, "\nDescriptive only; one biological sample per group"),
       fill = NULL) +
  theme_void(base_size = 12) +
  theme(strip.text = element_text(face = "bold", size = 14),
        legend.position = "bottom", plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = 10, lineheight = 1.2))

ggsave(file.path(figure_dir, "17_candidate_TAM_fraction_pie.png"), pie,
       device = grDevices::png, width = 9, height = 5.5, dpi = 300)
ggsave(file.path(figure_dir, "17_candidate_TAM_fraction_pie.pdf"), pie,
       device = grDevices::cairo_pdf, width = 9, height = 5.5)

cat("Wrote candidate TAM fraction pie chart and table.\n")
print(summary |> filter(cell_class == "Candidate TAM") |>
  select(group1, cells, total_cells, percent))
