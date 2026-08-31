# Repository Map {#repo-map}

The tutorial uses the analysis scripts and helper functions stored in the repository.

## Shared functions

`scripts/functions_TutorialEpis.R` contains functions for:

- methylation-array preprocessing;
- PCA-based outlier detection;
- classifier training;
- classifier-score and heatmap visualisation.

The main practical workflows source this file before running the analyses.

## Williams workflow

`scripts/Williams_analysis.R` performs the de novo Williams syndrome analysis using `GSE119778` for discovery and internal validation.

Main outputs include:

```text
Williams/GSE119778/GRset_GSE119778.rds
Williams/GSE119778/Tables/DMPs_limma_GSE119778.xlsx
Williams/GSE119778/Tables/EpisignatureCpGs_GSE119778.xlsx
Williams/GSE119778/_classification_models_GSE119778.rds
Williams/GSE119778/Tables/Classification_predictions_GSE119778.xlsx
```

The independent `GSE66552` dataset is processed separately and restricted to the CpGs selected in `GSE119778` before external prediction.

## Kabuki workflow

The Kabuki workflow uses an established 150-CpG episignature [@arefeshghi2020episignatures].

`GSE97362` provides the array-based training cohort. `GSE116300`, `GSE218186`, and the array/long-read profiles from Hildonen et al. are used for evaluation [@hildonen2026longread].

The final `Kabuki_analysis.R` script combines the processed datasets at common episignature CpGs and generates the PCA, classifier scores, hierarchical clustering, cross-platform deviation analysis, and performance summaries.
