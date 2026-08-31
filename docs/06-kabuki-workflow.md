# Kabuki Syndrome Workflow {#kabuki}

The Kabuki example starts from a published episignature rather than discovering a new CpG panel. The fixed CpG set is evaluated across independent array cohorts and long-read methylation profiles [@arefeshghi2020episignatures; @hildonen2026longread].

`GSE97362` provides the array-based training cohort. `GSE116300`, `GSE218186`, and the Hildonen et al. array/ONT/PacBio profiles are used for evaluation.

## Load the trained SVM and harmonise datasets

All processed objects are restricted to the CpGs shared across datasets before being combined.


``` r
NDD_syndrome <- "Kabuki"
path_save <- file.path(project_root, "Kabuki")

mods <- readRDS(
  file.path(
    path_save,
    "GSE97362",
    "svm_model_GSE97362.rds"
  )
)

list_files <- list.files(
  path = path_save,
  pattern = "GRset_epis_",
  full.names = TRUE,
  recursive = TRUE
)

list_GRsets <- lapply(list_files, function(x) {
  GRset <- readRDS(x)
  assay(GRset, "CN") <- NULL
  GRset
})

common_cpgs <- lapply(list_GRsets, rownames) %>%
  Reduce(intersect, .)

GRset_common <- lapply(
  list_GRsets,
  function(x) x[common_cpgs, ]
) %>%
  Reduce(cbind, .)
```

Samples are labelled by training/testing status, phenotype, and technology.


``` r
GRset_common$Status <- factor(
  dplyr::case_when(
    colnames(GRset_common) %in% rownames(mods$trainingData) &
      GRset_common$Case_Cont == "Case" ~ "Train Kabuki",

    colnames(GRset_common) %in% rownames(mods$trainingData) &
      GRset_common$Case_Cont == "Control" ~ "Train Control",

    GRset_common$Diagnosis %in% c("CHARGE", "CHD7 variant") ~ "CHARGE",

    GRset_common$Dataset == "ONT_A" &
      GRset_common$Case_Cont == "Case" ~ "Kabuki_ONT_A",

    GRset_common$Dataset == "ONT_WGS" &
      GRset_common$Case_Cont == "Case" ~ "Kabuki_ONT_WGS",

    GRset_common$Dataset == "PacBio" &
      GRset_common$Case_Cont == "Case" ~ "Kabuki_PacBio",

    GRset_common$Dataset == "ONT_A" &
      GRset_common$Case_Cont == "Control" ~ "Control_ONT_A",

    GRset_common$Dataset == "ONT_WGS" &
      GRset_common$Case_Cont == "Control" ~ "Control_ONT_WGS",

    GRset_common$Dataset == "PacBio" &
      GRset_common$Case_Cont == "Control" ~ "Control_PacBio",

    GRset_common$Case_Cont == "Case" ~ "Test Kabuki",
    GRset_common$Case_Cont == "Control" ~ "Test Control"
  )
)

GRset_common$dataset_id <- GRset_common$Dataset
GRset_common$dataset_id[
  GRset_common$dataset_id %in% c(
    "PacBio", "ONT_A", "ONT_WGS", "Array"
  )
] <- "PMID41225292"
```

## PCA, classifier scores, and hierarchical clustering

PCA is calculated directly from the common episignature CpGs.


``` r
betas <- minfi::getBeta(GRset_common)
betas <- apply(betas, 1, as.numeric)
rownames(betas) <- colnames(GRset_common)

pca_res <- prcomp(
  betas,
  center = TRUE,
  scale. = FALSE
)

pca_df <- as.data.frame(pca_res$x[, 1:2]) %>%
  tibble::rownames_to_column("geo_accession") %>%
  dplyr::left_join(
    as.data.frame(colData(GRset_common)),
    by = "geo_accession"
  )
```

The array-trained SVM is then applied to every profile.


``` r
predictions_df <- predict(
  mods,
  betas,
  type = "prob"
) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("geo_accession") %>%
  dplyr::left_join(
    as.data.frame(colData(GRset_common)),
    by = "geo_accession"
  )
```

The same common CpGs are also used for hierarchical clustering. Together, PCA, classifier scores, and clustering show disease-associated separation while allowing platform-related structure to be inspected.

## Build array reference profiles

For the cross-platform comparison, the reference profiles are calculated **only from the array samples used to train the Kabuki classifier**. This keeps the reference definition independent of the validation profiles.


``` r
samples_keep <- predictions_df %>%
  dplyr::filter(
    Status %in% c("Train Control", "Train Kabuki")
  ) %>%
  dplyr::pull(geo_accession)

GRset_test <- GRset_common[
  ,
  colnames(GRset_common) %in% samples_keep
]

summary_betas <- as.data.frame(
  minfi::getBeta(GRset_test)
) %>%
  tibble::rownames_to_column("id") %>%
  tidyr::pivot_longer(
    -id,
    names_to = "geo_accession",
    values_to = "Beta"
  ) %>%
  dplyr::left_join(
    as.data.frame(colData(GRset_test)),
    by = "geo_accession"
  ) %>%
  dplyr::group_by(id, Case_Cont) %>%
  dplyr::reframe(
    mean_beta = mean(Beta),
    sd_beta = sd(Beta),
    n = dplyr::n()
  )
```

CHARGE samples and the training profiles are excluded from the platform-deviation analysis.


``` r
GRset_valid <- GRset_common[
  ,
  !colnames(GRset_common) %in% samples_keep &
    GRset_common$Status != "CHARGE"
]

diff_betas <- as.data.frame(
  minfi::getBeta(GRset_valid)
) %>%
  tibble::rownames_to_column("id") %>%
  tidyr::pivot_longer(
    -id,
    names_to = "geo_accession",
    values_to = "Beta"
  ) %>%
  dplyr::left_join(
    as.data.frame(colData(GRset_valid)),
    by = "geo_accession"
  ) %>%
  dplyr::left_join(
    summary_betas,
    by = c("id", "Case_Cont")
  ) %>%
  dplyr::mutate(
    beta_diff = Beta - mean_beta,
    z_score = beta_diff / sd_beta
  )
```

For each validation profile, the mean absolute beta-value deviation across episignature CpGs is calculated relative to the corresponding training case/control reference.


``` r
sample_deviation <- diff_betas %>%
  dplyr::group_by(
    geo_accession,
    Case_Cont,
    dataset_id,
    Status
  ) %>%
  dplyr::reframe(
    mean_abs_diff = mean(abs(beta_diff), na.rm = TRUE),
    mean_abs_z = mean(abs(z_score), na.rm = TRUE),
    mean_z = mean(z_score, na.rm = TRUE),
    sd_z = sd(z_score, na.rm = TRUE),
    n_cpg = dplyr::n()
  ) %>%
  dplyr::left_join(
    predictions_df %>%
      dplyr::select(geo_accession, Case),
    by = "geo_accession"
  )
```

High-confidence non-training array profiles are used as the array comparison distribution. Cases require a classifier score >0.75 and controls <0.25.


``` r
array_scores <- sample_deviation %>%
  dplyr::filter(
    dataset_id != "PMID41225292" &
      (
        Case_Cont == "Case" & Case > 0.75 |
        Case_Cont == "Control" & Case < 0.25
      )
  )

lr_scores <- sample_deviation %>%
  dplyr::filter(
    dataset_id == "PMID41225292"
  )
```

## Compare long-read and array deviations

The comparison is stratified by case/control status. A permutation test compares the mean absolute beta-value deviation in the long-read profiles with the corresponding array distribution.


``` r
perm_test <- function(x, y, n_perm = 10000) {
  obs <- mean(x) - mean(y)
  pooled <- c(x, y)

  perm <- replicate(n_perm, {
    idx <- sample(length(pooled), length(x))
    mean(pooled[idx]) - mean(pooled[-idx])
  })

  list(
    stat = obs,
    p_value = mean(abs(perm) >= abs(obs))
  )
}

array_case <- array_scores %>%
  dplyr::filter(Case_Cont == "Case")

lr_case <- lr_scores %>%
  dplyr::filter(Case_Cont == "Case")

array_control <- array_scores %>%
  dplyr::filter(Case_Cont == "Control")

lr_control <- lr_scores %>%
  dplyr::filter(Case_Cont == "Control")

perm_test(
  lr_case$mean_abs_diff,
  array_case$mean_abs_diff
)

perm_test(
  lr_control$mean_abs_diff,
  array_control$mean_abs_diff
)
```

The primary cross-platform comparison uses absolute beta-value differences. Standardised deviations relative to the array distributions can also be calculated for visualisation, but they are sensitive to the small reference sample and its variance.

## Classifier performance

Classifier performance is summarised in the non-training profiles using a 0.5 score threshold and an ROC curve.


``` r
res <- predictions_df %>%
  dplyr::filter(
    !Status %in% c("Train Control", "Train Kabuki")
  ) %>%
  dplyr::mutate(
    OBSERVED = factor(
      dplyr::case_when(
        Status %in% c(
          "Test Kabuki",
          "Kabuki_ONT_A",
          "Kabuki_ONT_WGS",
          "Kabuki_PacBio"
        ) ~ 1,
        TRUE ~ 0
      ),
      levels = c(0, 1)
    ),
    PREDICTED = factor(
      dplyr::if_else(Case >= 0.5, 1, 0),
      levels = c(0, 1)
    )
  )

caret::confusionMatrix(
  res$PREDICTED,
  reference = res$OBSERVED,
  positive = "1"
)

roc_dats <- pROC::roc(
  response = res$OBSERVED,
  predictor = res$Case
)

pROC::auc(roc_dats)
```

The Hildonen dataset contains multiple platform-specific profiles from the same individuals. In this descriptive performance summary, each methylation profile is treated as a separate observation; the results should therefore not be interpreted as an independent patient-level validation estimate.
