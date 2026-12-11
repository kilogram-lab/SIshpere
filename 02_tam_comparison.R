suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})
source("plot_style.R")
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
  scale_fill_manual(values = NATURE_GROUP_COLORS) +
  labs(title = "M1 and M2 marker-positive fractions by denominator", x = NULL, y = "Fraction positive",
    subtitle = "Each module is counted separately; dual-positive cells contribute to both; n = 1 sample per group") +
  theme_nature(base_size = 10) + theme(axis.text.x = element_text(angle = 25, hjust = 1))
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
resolution_grid <- c(0.3, 0.5, 0.8, 1.0)
resolution_cols <- character(length(resolution_grid))
for (i in seq_along(resolution_grid)) {
  r <- resolution_grid[i]
  r_name <- gsub("\\.", "p", format(r, nsmall = 1))
  col_name <- paste0("cluster_res_", r_name)
  tam <- FindClusters(tam, resolution = r, random.seed = 2026, verbose = FALSE)
  tam[[col_name]] <- as.character(Idents(tam))
  resolution_cols[i] <- col_name
}
chosen_resolution <- 0.8
chosen_col <- resolution_cols[which(resolution_grid == chosen_resolution)]
tam$cluster_detailed <- factor(tam[[chosen_col]][, 1])
Idents(tam) <- "cluster_detailed"
tam <- RunUMAP(tam, dims = pcs, n.neighbors = min(25, ncol(tam) - 1L), min.dist = 0.25,
  umap.method = "uwot", metric = "cosine", seed.use = 2026, verbose = FALSE)
tam$M1_marker_count <- m1_n[match(colnames(tam), colnames(seurat))]
tam$M2_marker_count <- m2_n[match(colnames(tam), colnames(seurat))]
tam$M1_M2_state <- meta$state_primary[match(colnames(tam), rownames(meta))]

resolution_summary <- bind_rows(lapply(seq_along(resolution_grid), function(i) {
  cl <- tam[[resolution_cols[i]]][, 1]
  tibble(resolution = resolution_grid[i], clusters = length(unique(cl)), smallest_cluster_cells = min(table(cl)))
}))
write.csv(resolution_summary, file.path(table_dir, "candidate_TAM_resolution_comparison.csv"), row.names = FALSE)

umap_cluster <- DimPlot(tam, reduction = "umap", group.by = "cluster_detailed", label = TRUE, repel = TRUE,
  cols = unname(nature_cluster_color_values(levels(tam$cluster_detailed)))) +
  ggtitle(paste0("Candidate TAM reclustering (resolution ", chosen_resolution, ")")) + theme_nature(base_size = 11)
ggsave(file.path(figure_dir, "13_candidate_TAM_recluster_umap.png"), umap_cluster, device = grDevices::png, width = 8, height = 6, dpi = 300)
ggsave(file.path(figure_dir, "13_candidate_TAM_recluster_umap.pdf"), umap_cluster, device = grDevices::cairo_pdf, width = 8, height = 6)

state_features <- unique(c(present$M1, present$M2, intersect(c("Csf1r", "Adgre1", "Lyz2", "C1qa", "C1qb", "Trem2"), rownames(tam))))
state_features <- unique(c(
  intersect(c("Ptprc", "Csf1r", "Adgre1", "Lyz2", "Fcgr1", "Cd68", "Ms4a7", "C1qa", "C1qb", "C1qc", "Trem2", "Apoe", "Spp1",
    "H2-Ab1", "H2-Aa", "Cd74", "Ccr2", "Ly6c2", "S100a8", "S100a9", "Isg15", "Ifit1", "Ifit3", "Stat1",
    "Mki67", "Top2a"), rownames(tam)),
  present$M1, present$M2
))
tam$cluster_by_group <- factor(paste0(tam$group1, "_C", tam$cluster_detailed),
  levels = as.vector(outer(levels(tam$group1), levels(tam$cluster_detailed), paste, sep = "_C")))
state_plot <- DotPlot(tam, features = state_features, group.by = "cluster_by_group") +
  RotatedAxis() + ggtitle("Canonical markers in each treatment × TAM subcluster") +
  scale_color_gradientn(colors = NATURE_EXPR_COLORS) + theme_nature(base_size = 8)
ggsave(file.path(figure_dir, "14_candidate_TAM_recluster_marker_dotplot.png"), state_plot, device = grDevices::png, width = 20, height = 8, dpi = 300)
ggsave(file.path(figure_dir, "14_candidate_TAM_recluster_marker_dotplot.pdf"), state_plot, device = grDevices::cairo_pdf, width = 20, height = 8)
umap_by_group <- DimPlot(tam, reduction = "umap", group.by = "cluster_detailed", split.by = "group1", label = TRUE, repel = TRUE,
  cols = unname(nature_cluster_color_values(levels(tam$cluster_detailed)))) +
  ggtitle("Candidate TAM subclusters, shown separately by treatment group") + theme_nature(base_size = 11)
ggsave(file.path(figure_dir, "16_candidate_TAM_recluster_by_group.png"), umap_by_group, device = grDevices::png, width = 12, height = 6, dpi = 300)
ggsave(file.path(figure_dir, "16_candidate_TAM_recluster_by_group.pdf"), umap_by_group, device = grDevices::cairo_pdf, width = 12, height = 6)

tam_state_counts <- tam[[]] |>
  count(group1, cluster_detailed, M1_M2_state, name = "cells") |>
  group_by(group1) |> mutate(within_group_TAM_fraction = cells / sum(cells)) |> ungroup()
write.csv(tam_state_counts, file.path(table_dir, "candidate_TAM_recluster_state_counts.csv"), row.names = FALSE)
tam_group_counts <- tam[[]] |>
  count(group1, cluster_detailed, name = "cells") |>
  complete(group1, cluster_detailed, fill = list(cells = 0)) |>
  group_by(group1) |> mutate(within_group_TAM_fraction = cells / sum(cells)) |> ungroup()
write.csv(tam_group_counts, file.path(table_dir, "candidate_TAM_cluster_counts_by_group.csv"), row.names = FALSE)
tam_cluster_summary <- tam[[]] |>
  group_by(cluster_detailed) |>
  summarise(cells = n(), samples = paste(sort(unique(sample)), collapse = ";"),
    NC_cells = sum(group1 == "NC"), SI_cells = sum(group1 == "SI"),
    M1_only = sum(M1_M2_state == "M1_only"), M2_only = sum(M1_M2_state == "M2_only"),
    Mixed = sum(M1_M2_state == "Mixed_M1_M2"), Unresolved = sum(M1_M2_state == "Unresolved"), .groups = "drop")
write.csv(tam_cluster_summary, file.path(table_dir, "candidate_TAM_recluster_summary.csv"), row.names = FALSE)
annotation_suggestions <- tibble(
  cluster_detailed = factor(as.character(0:6), levels = levels(tam$cluster_detailed)),
  suggested_label = c(
    "Ccl8/Stab1/Ms4a7 chemokine-scavenger TAM-like",
    "Innate-response/lipid-associated macrophage-like; tentative",
    "Nos2/Mmp12 inflammatory-remodeling macrophage-like; M1-like candidate",
    "S100a8/S100a9 myeloid-like with epithelial signal; review possible mixed/doublet",
    "Epha2/Cdh1 epithelial-adhesion-like; suspected non-macrophage/doublet",
    "Timd4/Marco macrophage-like; scavenging/resident-like candidate",
    "Cpa1/Cela3b/Zg16 acinar-like; suspected non-macrophage/doublet"
  ),
  M1_M2_tendency = c(
    "Mixed; weak M1-side tilt among single-positive cells",
    "Mixed M1/M2; M1-only cells exceed M2-only cells",
    "Predominantly dual-positive; inflammatory M1-marker tendency",
    "M1-leaning among classified cells; many unresolved and epithelial signals",
    "Not assigned: suspected epithelial admixture",
    "M1-marker leaning but mostly dual-positive; small SI-only group",
    "Not assigned: acinar signal suggests non-TAM contamination/doublet"
  ),
  polarization_basis = c(
    "M1-only 26.4%, M2-only 17.6%, dual 30.1%, unresolved 25.9%",
    "M1-only 32.5%, M2-only 9.1%, dual 48.1%, unresolved 10.4%",
    "M1-only 9.8%, M2-only 6.6%, dual 82.0%, unresolved 1.6%; Nos2/Mmp12 among top markers",
    "M1-only 38.0%, M2-only 7.4%, dual 15.7%, unresolved 38.9%",
    "M1-only 39.6%, M2-only 10.4%, dual 20.8%, unresolved 29.2%; epithelial-like top markers",
    "M1-only 27.6%, M2-only 3.4%, dual 62.1%, unresolved 6.9%; only SI cells",
    "Acinar markers Cpa1/Cela3b/Cpa2/Pnliprp2/Zg16; polarization interpretation withheld"
  ),
  evidence = c(
    "Top markers include Ccl8, Stab1, Ms4a7, Ccl12, Pf4",
    "Top markers include Ldlr, Vav3, Pstpip2, Ifi209; no single defining program",
    "Top markers include Mmp12, Nos2, Ccl24, Ass1",
    "Top markers include S100a8, S100a9 together with Tff1, Krt8, Tspan8",
    "Top markers include Cdh1, Epha2, Ccn1, Vsig1",
    "Top markers include Timd4, Marco, Prg4, Fabp7",
    "Top markers include Cpa1, Cela3b, Cpa2, Pnliprp2, Zg16"
  ),
  confidence = c("moderate", "low", "moderate", "low", "moderate", "low", "high"),
  interpretation_note = "Provisional labels from exploratory cluster markers; validate with the dot plot and do not force M1/M2 identity."
)
annotation_suggestions <- annotation_suggestions |>
  left_join(tam_cluster_summary, by = "cluster_detailed")
write.csv(annotation_suggestions, file.path(table_dir, "candidate_TAM_cluster_annotation_suggestions.csv"), row.names = FALSE)
Idents(tam) <- "cluster_detailed"
cluster_markers <- FindAllMarkers(tam, only.pos = TRUE, min.pct = 0.15, logfc.threshold = 0.25,
  test.use = "wilcox", verbose = FALSE)
write.csv(cluster_markers, file.path(table_dir, "candidate_TAM_recluster_markers.csv"), row.names = FALSE)
if (nrow(cluster_markers)) {
  fc_col <- intersect(c("avg_log2FC", "avg_logFC"), colnames(cluster_markers))[1]
  top10 <- cluster_markers |> group_by(cluster) |> slice_max(order_by = .data[[fc_col]], n = 10, with_ties = FALSE) |> ungroup()
  write.csv(top10, file.path(table_dir, "candidate_TAM_recluster_top10_markers.csv"), row.names = FALSE)
}
write.csv(tam[[]], file.path(table_dir, "candidate_TAM_recluster_cell_metadata.csv"))
saveRDS(tam, file.path(intermediate_dir, "candidate_TAM_reclustered.rds"), compress = "gzip")

cat("Wrote denominator, threshold sensitivity, and candidate TAM reclustering results to", results_dir, "\n")
cat("Candidate TAM cells:", length(tam_cells), "(NC", sum(tam$group1 == "NC"), "; SI", sum(tam$group1 == "SI"), ")\n")
cat("Groups remain n=1 biological sample each; cell-level group tests are not performed.\n")
