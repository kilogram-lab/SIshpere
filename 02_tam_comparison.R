suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})
set.seed(2026)

results_dir <- file.path("..", "03result")
figure_dir <- file.path(results_dir, "figures")
table_dir <- file.path(results_dir, "tables")
intermediate_dir <- file.path(results_dir, "intermediate")
seurat <- readRDS(file.path(intermediate_dir, "seurat_object.rds"))
meta <- seurat[[]]

# Fixed, biologically motivated marker sets are recorded before comparing groups.
# The result is an exploratory state classification, not a claim that M1 and M2
# are mutually exclusive macrophage identities.
m1_genes <- c("Nos2", "Cxcl9", "Cxcl10", "Cxcl11", "Il1b", "Tnf", "Cd86", "H2-Ab1")
m2_genes <- c("Mrc1", "Arg1", "Retnla", "Chil3", "Ccl22", "Cd163", "Il10", "Tgm2")
present <- list(M1 = intersect(m1_genes, rownames(seurat)), M2 = intersect(m2_genes, rownames(seurat)))
coverage <- bind_rows(lapply(names(present), function(state) {
  genes <- if (state == "M1") m1_genes else m2_genes
  tibble(state = state, gene = genes, present = genes %in% rownames(seurat))
}))
write.csv(coverage, file.path(table_dir, "M1_M2_predefined_marker_coverage.csv"), row.names = FALSE)

counts <- GetAssayData(seurat, assay = "RNA", layer = "counts")
detected <- function(genes) {
  genes <- intersect(genes, rownames(counts))
  if (!length(genes)) return(rep(0L, ncol(counts)))
  as.integer(Matrix::colSums(counts[genes, , drop = FALSE] > 0))
}
m1_n <- detected(present$M1)
m2_n <- detected(present$M2)
meta$m1_detected <- m1_n[match(rownames(meta), colnames(seurat))]
meta$m2_detected <- m2_n[match(rownames(meta), colnames(seurat))]
meta$state_primary <- case_when(
  meta$m1_detected >= 2 & meta$m2_detected < 2 ~ "M1_only",
  meta$m2_detected >= 2 & meta$m1_detected < 2 ~ "M2_only",
  meta$m1_detected >= 2 & meta$m2_detected >= 2 ~ "Mixed_M1_M2",
  TRUE ~ "Unresolved"
)
meta$macrophage_label <- meta$TAM_annotation_status != "not_macrophage_labeled"

denominators <- list(
  all_cells = rep(TRUE, nrow(meta)),
  supplied_macrophage_labeled = meta$macrophage_label,
  marker_supported_candidate_TAM = meta$candidate_TAM
)
denom_long <- bind_rows(lapply(names(denominators), function(dname) {
  keep <- denominators[[dname]]
  meta[keep, , drop = FALSE] |>
    as.data.frame() |>
    count(group1, state_primary, name = "cells") |>
    group_by(group1) |>
    mutate(denominator = dname, denominator_cells = sum(cells), fraction = cells / denominator_cells) |>
    ungroup()
}))
write.csv(denom_long, file.path(table_dir, "M1_M2_denominator_comparison.csv"), row.names = FALSE)

# Prespecified sensitivity: require >=1, >=2, or >=3 detected genes in each
# module. Dual-positive and neither-positive cells remain explicit categories.
threshold_results <- bind_rows(lapply(c(1L, 2L, 3L), function(k) {
  states <- case_when(
    meta$m1_detected >= k & meta$m2_detected < k ~ "M1_only",
    meta$m2_detected >= k & meta$m1_detected < k ~ "M2_only",
    meta$m1_detected >= k & meta$m2_detected >= k ~ "Mixed_M1_M2",
    TRUE ~ "Unresolved"
  )
  bind_rows(lapply(names(denominators), function(dname) {
    keep <- denominators[[dname]]
    tibble(group1 = meta$group1[keep], state = states[keep]) |>
      count(group1, state, name = "cells") |>
      group_by(group1) |> mutate(min_detected_per_module = k, denominator = dname,
        denominator_cells = sum(cells), fraction = cells / denominator_cells) |> ungroup()
  }))
}))
write.csv(threshold_results, file.path(table_dir, "M1_M2_threshold_sensitivity.csv"), row.names = FALSE)

# Directly compare each state's prevalence using both requested denominators.
prevalence <- bind_rows(lapply(names(denominators), function(dname) {
  keep <- denominators[[dname]]
  bind_rows(lapply(c("M1_positive", "M2_positive"), function(state) {
    positive <- if (state == "M1_positive") meta$m1_detected >= 2 else meta$m2_detected >= 2
    tibble(group1 = meta$group1, positive = positive, in_denominator = keep) |>
      filter(in_denominator) |>
      group_by(group1) |>
      summarise(state = state, denominator = dname, denominator_cells = n(), positive_cells = sum(positive),
        fraction = positive_cells / denominator_cells, .groups = "drop")
  }))
}))
write.csv(prevalence, file.path(table_dir, "M1_M2_positive_fraction_by_denominator.csv"), row.names = FALSE)
ratio_table <- prevalence |>
  select(group1, denominator, state, fraction) |>
  pivot_wider(names_from = state, values_from = fraction) |>
  mutate(M1_to_M2_positive_fraction_ratio = M1_positive / M2_positive)
write.csv(ratio_table, file.path(table_dir, "M1_to_M2_positive_fraction_ratio.csv"), row.names = FALSE)
prevalence_plot <- ggplot(prevalence, aes(x = denominator, y = fraction, fill = group1)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.72) +
  facet_wrap(~state, nrow = 1) + scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values = c(NC = "#4477AA", SI = "#CC6677")) +
  labs(title = "M1 and M2 marker-positive fractions by denominator", x = NULL, y = "Fraction positive",
    subtitle = "Each module is counted separately; dual-positive cells contribute to both; n = 1 sample per group") +
  theme_classic(base_size = 10) + theme(axis.text.x = element_text(angle = 25, hjust = 1))
ggsave(file.path(figure_dir, "15_M1_M2_denominator_comparison.png"), prevalence_plot, device = grDevices::png, width = 12, height = 5, dpi = 300)
ggsave(file.path(figure_dir, "15_M1_M2_denominator_comparison.pdf"), prevalence_plot, device = grDevices::cairo_pdf, width = 12, height = 5)

# Recompute the representation and clustering within marker-supported candidate
# TAMs only. Retain cluster identities and marker evidence without forcing every
# cluster into an M1/M2 bin.
tam_cells <- colnames(seurat)[seurat$candidate_TAM]
if (length(tam_cells) < 30) stop("Too few candidate TAM cells for a stable exploratory reclustering")
tam <- subset(seurat, cells = tam_cells)
tam <- NormalizeData(tam, verbose = FALSE)
tam <- FindVariableFeatures(tam, selection.method = "vst", nfeatures = min(2000, nrow(tam)), verbose = FALSE)
tam <- ScaleData(tam, features = VariableFeatures(tam), verbose = FALSE)
npcs <- min(25, length(VariableFeatures(tam)) - 1L)
tam <- RunPCA(tam, features = VariableFeatures(tam), npcs = npcs, seed.use = 2026, verbose = FALSE)
pcs <- seq_len(min(15, npcs))
tam <- FindNeighbors(tam, dims = pcs, verbose = FALSE)
tam <- FindClusters(tam, resolution = 0.3, random.seed = 2026, verbose = FALSE)
tam <- RunUMAP(tam, dims = pcs, n.neighbors = min(25, ncol(tam) - 1L), min.dist = 0.25,
  umap.method = "uwot", metric = "cosine", seed.use = 2026, verbose = FALSE)
tam$M1_marker_count <- m1_n[match(colnames(tam), colnames(seurat))]
tam$M2_marker_count <- m2_n[match(colnames(tam), colnames(seurat))]
tam$M1_M2_state <- meta$state_primary[match(colnames(tam), rownames(meta))]

umap_cluster <- DimPlot(tam, reduction = "umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE) +
  ggtitle("Candidate TAM reclustering") + theme_classic(base_size = 11)
ggsave(file.path(figure_dir, "13_candidate_TAM_recluster_umap.png"), umap_cluster, device = grDevices::png, width = 8, height = 6, dpi = 300)
ggsave(file.path(figure_dir, "13_candidate_TAM_recluster_umap.pdf"), umap_cluster, device = grDevices::cairo_pdf, width = 8, height = 6)

state_features <- unique(c(present$M1, present$M2, intersect(c("Csf1r", "Adgre1", "Lyz2", "C1qa", "C1qb", "Trem2"), rownames(tam))))
state_plot <- DotPlot(tam, features = state_features, group.by = "seurat_clusters") +
  RotatedAxis() + ggtitle("Macrophage identity and polarization markers by TAM subcluster") + theme_classic(base_size = 9)
state_features <- unique(c(
  intersect(c("Ptprc", "Csf1r", "Adgre1", "Lyz2", "Fcgr1", "Cd68", "Ms4a7", "C1qa", "C1qb", "C1qc", "Trem2", "Apoe", "Spp1"), rownames(tam)),
  present$M1, present$M2
))
state_plot <- DotPlot(tam, features = state_features, group.by = "seurat_clusters") +
  RotatedAxis() + ggtitle("Macrophage identity and polarization markers by TAM subcluster") + theme_classic(base_size = 9)
ggsave(file.path(figure_dir, "14_candidate_TAM_recluster_marker_dotplot.png"), state_plot, device = grDevices::png, width = 18, height = 6, dpi = 300)
ggsave(file.path(figure_dir, "14_candidate_TAM_recluster_marker_dotplot.pdf"), state_plot, device = grDevices::cairo_pdf, width = 18, height = 6)
umap_by_group <- DimPlot(tam, reduction = "umap", group.by = "seurat_clusters", split.by = "group1", label = TRUE, repel = TRUE) +
  ggtitle("Candidate TAM subclusters, shown separately by treatment group") + theme_classic(base_size = 11)
ggsave(file.path(figure_dir, "16_candidate_TAM_recluster_by_group.png"), umap_by_group, device = grDevices::png, width = 12, height = 6, dpi = 300)
ggsave(file.path(figure_dir, "16_candidate_TAM_recluster_by_group.pdf"), umap_by_group, device = grDevices::cairo_pdf, width = 12, height = 6)

tam_state_counts <- tam[[]] |>
  count(group1, seurat_clusters, M1_M2_state, name = "cells") |>
  group_by(group1) |> mutate(within_group_TAM_fraction = cells / sum(cells)) |> ungroup()
write.csv(tam_state_counts, file.path(table_dir, "candidate_TAM_recluster_state_counts.csv"), row.names = FALSE)
tam_cluster_summary <- tam[[]] |>
  group_by(seurat_clusters) |>
  summarise(cells = n(), samples = paste(sort(unique(sample)), collapse = ";"),
    NC_cells = sum(group1 == "NC"), SI_cells = sum(group1 == "SI"),
    M1_only = sum(M1_M2_state == "M1_only"), M2_only = sum(M1_M2_state == "M2_only"),
    Mixed = sum(M1_M2_state == "Mixed_M1_M2"), Unresolved = sum(M1_M2_state == "Unresolved"), .groups = "drop")
write.csv(tam_cluster_summary, file.path(table_dir, "candidate_TAM_recluster_summary.csv"), row.names = FALSE)
write.csv(tam[[]], file.path(table_dir, "candidate_TAM_recluster_cell_metadata.csv"))
saveRDS(tam, file.path(intermediate_dir, "candidate_TAM_reclustered.rds"), compress = "gzip")

cat("Wrote denominator, threshold sensitivity, and candidate TAM reclustering results to", results_dir, "\n")
cat("Candidate TAM cells:", length(tam_cells), "(NC", sum(tam$group1 == "NC"), "; SI", sum(tam$group1 == "SI"), ")\n")
cat("Groups remain n=1 biological sample each; cell-level group tests are not performed.\n")
