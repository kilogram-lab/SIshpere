# Shared Nature/NPG-inspired plotting palette for every SIshpere figure.
NATURE_NPG_PALETTE <- c(
  "#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F",
  "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85"
)

NATURE_GROUP_COLORS <- c(NC = "#3C5488", SI = "#E64B35")
NATURE_BROAD_CELLTYPE_COLORS <- c(
  "TAM" = "#3C5488",
  "Myeloid (macrophage/DC)" = "#4DBBD5",
  "T/NK" = "#00A087",
  "B cell" = "#6A3D9A",
  "Granulocyte" = "#8491B4",
  "Epithelial" = "#E64B35",
  "Fibroblast/stromal" = "#F39B7F",
  "Endothelial" = "#7E6148",
  "Endocrine" = "#B09C85",
  "Unresolved/mixed" = "#BDBDBD"
)
NATURE_EXPR_COLORS <- c("#F3F3F3", "#4DBBD5", "#3C5488")
NATURE_CLUSTER_COLORS <- setNames(c(
  "#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F",
  "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85",
  "#6A3D9A", "#B2DF8A", "#FF7F00", "#A6CEE3"
), as.character(0:13))

NATURE_SUPPLIED_LABEL_COLORS <- c(
  "Macrophages activated" = "#E64B35",
  "Macrophages" = "#3C5488",
  "Fibroblasts activated" = "#00A087",
  "Granulocytes" = "#F39B7F",
  "Dendritic cells" = "#4DBBD5",
  "NK cells" = "#8491B4",
  "Endothelial cells" = "#7E6148"
)

NATURE_TAM_STATUS_COLORS <- c(
  "candidate_TAM" = "#3C5488",
  "macrophage_label_mixed_lineage" = "#E6AB02",
  "macrophage_label_unconfirmed" = "#8491B4",
  "not_macrophage_labeled" = "#D9D9D9"
)

NATURE_TAM_CLASS_COLORS <- c(
  "M1 (clusters 0, 1, 2, 5)" = "#3C5488",
  "M2 (cluster 3)" = "#E64B35",
  "Epithelial-like; possible mixed/doublet (cluster 4)" = "#E6AB02",
  "Acinar-like; possible non-macrophage (cluster 6)" = "#8491B4"
)

NATURE_CAPTURED_CLASS_COLORS <- c(
  "Candidate TAM" = "#3C5488",
  "Other captured cells" = "#D9D9D9"
)

theme_nature <- function(base_size = 12) {
  # Keep labels legible across figures even when an older script requests a
  # smaller base size. Dense plots should be resized or simplified instead.
  base_size <- max(base_size, 12)
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      text = ggplot2::element_text(color = "#222222"),
      axis.text = ggplot2::element_text(color = "#333333"),
      axis.title = ggplot2::element_text(color = "#222222"),
      plot.title = ggplot2::element_text(face = "bold", color = "#222222"),
      plot.subtitle = ggplot2::element_text(color = "#444444"),
      legend.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.key = ggplot2::element_rect(fill = "white", color = NA),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA)
    )
}

nature_cluster_color_values <- function(levels) {
  keys <- as.character(levels)
  out <- NATURE_CLUSTER_COLORS[keys]
  missing <- is.na(out)
  if (any(missing)) out[missing] <- rep(NATURE_NPG_PALETTE, length.out = sum(missing))
  stats::setNames(unname(out), keys)
}

nature_label_color_values <- function(levels) {
  keys <- as.character(levels)
  out <- NATURE_SUPPLIED_LABEL_COLORS[keys]
  missing <- is.na(out)
  if (any(missing)) out[missing] <- rep(NATURE_NPG_PALETTE, length.out = sum(missing))
  stats::setNames(unname(out), keys)
}
