# SIshpere project instructions

- Keep all analysis and plotting code for this project in this repository.
- After code changes, review the diff for raw data, generated results, local-only paths, and secrets; commit and push code to `origin/main`.
- Generate figures by running the repository scripts against the input data. Do not create hand-made image files as substitutes for plots.
- Do not upload source matrices, metadata, Seurat objects, or other data-derived results; sibling `../03result/` is the designated local output directory and is not uploaded to GitHub.
- Name every figure with a sequential numeric prefix (`01_`, `02_`, ...), and generate plots only by running the analysis code from data.
- Read `EXPERT_MEMORY.md` and source `plot_style.R` for all figures. Keep the project's Nature/NPG palette, group colors, cluster mapping, white backgrounds, and full category labels consistent across plots.
- There is one biological sample per group in the supplied data. Do not treat cells as biological replicates for treatment-level inference.
