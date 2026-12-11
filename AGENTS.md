# SIshpere project instructions

- Keep all analysis and plotting code for this project in this repository.
- After code changes, review the diff for raw data, generated results, local-only paths, and secrets; commit and push code to `origin/main`.
- Generate figures by running the repository scripts against the input data. Do not create hand-made image files as substitutes for plots.
- Do not upload source matrices, metadata, Seurat objects, or other data-derived results; `03_results/` is ignored by Git.
- There is one biological sample per group in the supplied data. Do not treat cells as biological replicates for treatment-level inference.
