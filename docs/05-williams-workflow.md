# Williams Syndrome Workflow {#williams}

The Williams syndrome example derives a candidate episignature from `GSE119778` and evaluates it in held-out samples and the independent `GSE66552` cohort [@kimura2020williams; @strong2015williams].

`GSE119778` contains 34 Williams syndrome samples and 34 controls before the discovery/validation split. Seven cases and seven controls are reserved for within-dataset validation, leaving 27 cases and 27 controls for discovery.

## Prepare the discovery object

Load the processed methylation object and add the estimated blood-cell proportions.


``` r
geo_ID <- "GSE119778"
path_save <- file.path(project_root, "Williams", geo_ID)

GRset <- readRDS(
  file.path(path_save, paste0("GRset_", geo_ID, ".rds"))
)

GRset$Case_Cont <- factor(
  GRset$Case_Cont,
  levels = c("Control", "Case")
)

cell_counts <- readr::read_csv(
  file.path(path_save, "Tables", paste0("CellCounts_", geo_ID, ".csv")),
  show_col_types = FALSE
)

colData(GRset) <- as.data.frame(colData(GRset)) %>%
  dplyr::left_join(cell_counts, by = "geo_accession") %>%
  `rownames<-`(.$geo_accession) %>%
  S4Vectors::DataFrame()
```

## Define discovery and validation samples

The PCA outliers and randomly selected hold-outs are not used for DMP discovery or feature selection.


``` r
outlier_smpl <- readxl::read_xlsx(
  file.path(path_save, "Tables", paste0("PCA_outliers_", geo_ID, ".xlsx"))
) %>%
  dplyr::pull(geo_accession)

validation_smpl <- readxl::read_xlsx(
  file.path(path_save, "Tables", paste0("KeepOut_Validation_", geo_ID, ".xlsx"))
) %>%
  dplyr::pull(geo_accession)

GRset_Discovery <- GRset[
  ,
  !colnames(GRset) %in% c(outlier_smpl, validation_smpl)
]

annots <- minfi::getAnnotation(GRset_Discovery)
GRset_Discovery <- GRset_Discovery[
  !annots$chr %in% c("chrX", "chrY"),
]
```

## Differential methylation analysis

DMPs are identified from M-values with `limma`. The model includes case/control status, sex, and the estimated blood-cell fractions [@ritchie2015limma].


``` r
design <- model.matrix(
  ~ Case_Cont + Sex + CD8T + CD4T + NK + Bcell + Mono + Neu,
  data = as.data.frame(colData(GRset_Discovery))
)

fit <- limma::lmFit(
  object = minfi::getM(GRset_Discovery),
  design = design
)

fit <- limma::eBayes(fit)

tt <- limma::topTable(
  fit,
  coef = "Case_ContCase",
  number = Inf
)
```

The case-control effect size is calculated from beta-values.


``` r
deltaBeta <- as.data.frame(assay(GRset_Discovery, "Beta")) %>%
  tibble::rownames_to_column("id") %>%
  tidyr::pivot_longer(
    -id,
    names_to = "geo_accession",
    values_to = "Beta"
  ) %>%
  dplyr::left_join(
    as.data.frame(colData(GRset_Discovery)) %>%
      dplyr::select(geo_accession, Case_Cont),
    by = "geo_accession"
  ) %>%
  dplyr::group_by(id) %>%
  dplyr::reframe(
    deltaBeta =
      mean(Beta[Case_Cont == "Case"]) -
      mean(Beta[Case_Cont == "Control"])
  )

tt_annot <- tt %>%
  tibble::rownames_to_column("id") %>%
  dplyr::left_join(deltaBeta, by = "id")
```

For this example, DMPs are filtered at FDR < 0.01 and `|deltaBeta| > 0.10`.


``` r
thresholds_DMPs <- list(
  adj.P.Val = 0.01,
  deltaBeta = 0.1
)
```

## Feature selection

Significant DMPs are ranked by statistical evidence and effect size. The top 1,000 are retained.


``` r
tt_flt <- tt_annot %>%
  dplyr::filter(
    adj.P.Val < thresholds_DMPs[["adj.P.Val"]],
    abs(deltaBeta) > thresholds_DMPs[["deltaBeta"]]
  ) %>%
  dplyr::mutate(
    Pval_deltaBeta = -log10(adj.P.Val) * abs(deltaBeta)
  ) %>%
  dplyr::arrange(dplyr::desc(Pval_deltaBeta)) %>%
  dplyr::slice_head(n = 1000)
```

Highly correlated CpGs are removed at `|r| > 0.90`, and the remaining CpGs are ranked with `filterVarImp()`. CpGs above the median importance are retained.


``` r
beta_values <- minfi::getBeta(
  GRset_Discovery[tt_flt$id, ]
)

rm_CpG <- caret::findCorrelation(
  t(beta_values),
  cutoff = 0.9,
  verbose = TRUE,
  names = TRUE
)

var_Imp <- caret::filterVarImp(
  x = as.data.frame(
    t(beta_values[!rownames(beta_values) %in% rm_CpG, ])
  ),
  y = GRset_Discovery$Case_Cont,
  nonpara = TRUE
) %>%
  tibble::rownames_to_column("id") %>%
  dplyr::arrange(dplyr::desc(Case)) %>%
  dplyr::filter(Case > quantile(Case, 0.5)) %>%
  dplyr::select(id, Case) %>%
  dplyr::rename(Importance = Case)

tt_flt_Imp <- tt_flt %>%
  dplyr::left_join(var_Imp, by = "id") %>%
  dplyr::filter(!is.na(Importance))
```

The manuscript analysis retains 374 CpGs after this sequence.

## Unsupervised visualisation

PCA and hierarchical clustering are applied to the selected CpGs using all `GSE119778` samples. The `_D` and `_V` labels distinguish discovery and held-out samples.


``` r
pca_res <- prcomp(
  t(minfi::getBeta(GRset[tt_flt_Imp$id, ])),
  scale. = TRUE,
  center = TRUE
)

pca_df <- as.data.frame(pca_res$x[, 1:2]) %>%
  tibble::rownames_to_column("geo_accession") %>%
  dplyr::left_join(
    as.data.frame(colData(GRset)),
    by = "geo_accession"
  )
```

## Train classifiers

The shared training functions use repeated five-fold cross-validation with 10 repetitions for hyperparameter tuning. Class weighting is applied within the common training framework. The final model is refitted on all discovery samples using the selected hyperparameters.

The available wrappers are trained using both beta-values and M-values.


``` r
model_funs <- grep("_training_f", ls(), value = TRUE)

mods_beta <- purrr::set_names(model_funs) %>%
  purrr::map(function(fun_name) {
    fun <- get(fun_name)

    res <- fun(
      GRset_sbst = GRset_Discovery[tt_flt_Imp$id, ],
      repeats = 10,
      number = 5,
      sampling = NULL,
      beta_M = "Beta"
    )

    res$algorithm_name <- fun_name
    res$beta_M <- "Beta"
    res
  })

mods_m <- purrr::set_names(model_funs) %>%
  purrr::map(function(fun_name) {
    fun <- get(fun_name)

    res <- fun(
      GRset_sbst = GRset_Discovery[tt_flt_Imp$id, ],
      repeats = 10,
      number = 5,
      sampling = NULL,
      beta_M = "M"
    )

    res$algorithm_name <- fun_name
    res$beta_M <- "M"
    res
  })

names(mods_beta) <- paste0(names(mods_beta), "_Beta")
names(mods_m) <- paste0(names(mods_m), "_M")
mods <- c(mods_beta, mods_m)

saveRDS(
  mods,
  file.path(
    path_save,
    paste0("_classification_models_", geo_ID, ".rds")
  )
)
```

The model set includes linear SVM, elastic net, random forest, KNN, partial least squares, naive Bayes, gradient boosting, XGBoost, and neural-network classifiers, depending on the installed packages.

## Evaluate internal and external samples

Discovery and held-out samples are scored separately. `GSE66552` is then used as an independent external cohort containing Williams syndrome, typical controls, and 7q11.23 duplication samples.


``` r
GRset_Discovery <- GRset[
  ,
  !colnames(GRset) %in% c(outlier_smpl, validation_smpl)
]

GRset_Validation <- GRset[
  ,
  !colnames(GRset) %in% colnames(GRset_Discovery)
]

geo_ID_external <- "GSE66552"

GRset_external <- readRDS(
  file.path(
    project_root,
    "Williams",
    geo_ID_external,
    paste0("GRset_epi_", geo_ID_external, ".rds")
  )
)
```

For each fitted model, the corresponding beta- or M-value matrix is extracted and passed to `predict(..., type = "prob")`. Predictions are combined into a single table containing discovery (`_D`), internal validation (`_V`), and external (`_E`) samples.

The external samples are not used for DMP discovery, feature selection, hyperparameter tuning, or final model fitting.
