# Wrapper Functions {#wrapper-functions}

The helper functions used in the Williams and Kabuki workflows are shown below so they can be inspected directly. The shared functions are also available in `scripts/functions_TutorialEpis.R`.

## Preprocessing and quality control

### `read_idat_minfi()`

Reads Illumina IDAT files, performs sample- and probe-level quality control, normalises the data, removes probes affected by SNPs or cross-reactivity, and optionally estimates blood-cell proportions.


``` r
read_idat_minfi <- function(
  path_idat,
  pheno,
  estimate_cell_counts = TRUE,
  dataset_name = "",
  process_meth = "funnorm"
) {
  message("Reading IDATs...")
  RGset <- minfi::read.metharray.exp(base = path_idat)

  message("Sample detP values...")
  detP <- detectionP(RGset)
  sample_detP <- colMeans(detP)
  table(sample_detP < 0.05)
  RGset <- RGset[, sample_detP < 0.05]

  colData(RGset) <- data.frame(
    geo_accession = sub("_.*", "", colnames(RGset)),
    idat_name = colnames(RGset)
  ) %>%
    left_join(pheno, by = "geo_accession") %>%
    `rownames<-`(.$geo_accession) %>%
    DataFrame()

  message("Predict Sex... (QC)")

  MSet <- minfi::preprocessNoob(RGset)
  MSet <- mapToGenome(MSet)

  predSex <- as.data.frame(getSex(MSet)) %>%
    rownames_to_column(var = "geo_accession") %>%
    mutate(
      predSex = case_when(
        predictedSex == "M" ~ "Male",
        predictedSex == "F" ~ "Female",
        .default = NA
      )
    ) %>%
    dplyr::select(geo_accession, predSex)

  colData(RGset) <- as.data.frame(colData(RGset)) %>%
    left_join(predSex, by = "geo_accession") %>%
    `rownames<-`(.$geo_accession) %>%
    DataFrame()

  message("Process the data...")
  if (process_meth == "funnorm") {
    message("Using functional normalization...")
    GRset <- minfi::preprocessFunnorm(RGset, sex = RGset$predSex)
  } else if (process_meth == "noob") {
    message("Using noob normalization...")
    GRset <- minfi::preprocessNoob(RGset)
  } else if (process_meth == "quantile") {
    message("Using quantile normalization...")
    GRset <- minfi::preprocessQuantile(RGset)
  } else {
    stop("Invalid processing method. Choose 'funnorm', 'noob', or 'quantile'.")
  }

  message("Drop loci with SNPs...")
  GRset <- dropLociWithSnps(GRset, maf = 0.01)

  message("Drop reactive probes...")
  GRset <- maxprobes::dropXreactiveLoci(GRset)

  message("Filter out probes with low detection p-values...")
  detP <- detP[rownames(GRset), GRset$idat_name]

  keep <- rowSums(detP < 0.01) == ncol(GRset)
  GRset <- GRset[keep, ]

  GRset$Dataset <- dataset_name

  if (estimate_cell_counts) {
    message("Immune cell composition estimation...")
    library(FlowSorted.Blood.EPIC)

    cell_estimates <- estimateCellCounts2(
      RGset,
      compositeCellType = "Blood",
      processMethod = "preprocessNoob",
      probeSelect = "IDOL",
      cellTypes = c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu")
    )

    as.data.frame(cell_estimates$prop) %>%
      rownames_to_column(var = "geo_accession") %>%
      mutate(
        geo_accession = sub("_.*", "", geo_accession)
      ) %>%
      readr::write_csv(
        file = paste0(
          path_save,
          "Tables/CellCounts_",
          dataset_name,
          ".csv"
        )
      )
  }

  message("Finished processing the data.")
  return(GRset)
}
```

### `plot_custom_theme()`

Defines the common `ggplot2` theme used in the tutorial figures.


``` r
plot_custom_theme <- function() {
  theme_classic() +
    theme(
      legend.position = "right",
      axis.text = element_text(size = 13),
      axis.title = element_text(size = 15, face = "bold"),
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 12, face = "bold"),
      plot.title = element_text(
        size = 17,
        face = "bold",
        hjust = 0.5
      )
    )
}
```

### `detect_pca_outliers()`

Identifies unusual samples from PC1 and PC2 using Mahalanobis distance within case/control groups. This function is also defined directly in the Williams analysis script.


``` r
detect_pca_outliers <- function(
  pca_df,
  conf_level = 0.95,
  return_all = TRUE
) {
  chi_cutoff <- qchisq(conf_level, df = 2)

  result <- pca_df %>%
    group_by(Case_Cont) %>%
    mutate(
      D2 = mahalanobis(
        cbind(PC1, PC2),
        center = c(mean(PC1), mean(PC2)),
        cov = cov(cbind(PC1, PC2))
      ),
      outside = D2 > chi_cutoff
    ) %>%
    ungroup()

  if (return_all) {
    return(result)
  } else {
    return(result %>% filter(outside))
  }
}
```

## Classifier input and weighting

### `.prepare_binary_df()`

Extracts beta- or M-values and creates the binary outcome used by the classifier-training functions.


``` r
.prepare_binary_df <- function(
  GRset_sbst,
  beta_M = "Beta"
) {
  message("Using assay: ", beta_M)

  if (beta_M == "Beta") {
    X <- t(getBeta(GRset_sbst))
  } else if (beta_M == "M") {
    X <- t(getM(GRset_sbst))
  } else {
    stop("Invalid beta_M value. Choose 'Beta' or 'M'.")
  }

  df <- as.data.frame(X)

  df$Diagnosis <- factor(
    ifelse(
      GRset_sbst$Case_Cont == "Control",
      "Control",
      "Case"
    ),
    levels = c("Case", "Control")
  )

  df
}
```

### `.compute_class_weights()`

Calculates class weights from the case/control frequencies.


``` r
.compute_class_weights <- function(y) {
  tbl <- table(y)
  n <- sum(tbl)

  w_case <- n / (2 * tbl["Case"])
  w_control <- n / (2 * tbl["Control"])

  w_case <- as.numeric(w_case / w_control)
  w_control <- 1

  list(
    Case = w_case,
    Control = w_control
  )
}
```

### `.train_binary_model()`

Provides the common repeated cross-validation and final-refit framework used by the classifier wrappers.


``` r
.train_binary_model <- function(
  GRset_sbst,
  method,
  tune_grid,
  repeats = 10,
  number = 5,
  sampling = NULL,
  pre_process = c("center", "scale"),
  n_cores = 5,
  beta_M = "Beta"
) {
  message("*** Training ", method, " ***")

  M_vals <- .prepare_binary_df(
    GRset_sbst,
    beta_M
  )

  class_weights <- .compute_class_weights(
    M_vals$Diagnosis
  )

  sample_weights <- ifelse(
    M_vals$Diagnosis == "Case",
    class_weights$Case,
    class_weights$Control
  )

  cl <- makePSOCKcluster(n_cores)
  registerDoParallel(cl)

  on.exit({
    try(stopCluster(cl), silent = TRUE)
    registerDoSEQ()
  }, add = TRUE)

  tune_control <- caret::trainControl(
    method = "repeatedcv",
    number = number,
    repeats = repeats,
    classProbs = TRUE,
    sampling = sampling,
    summaryFunction = twoClassSummary
  )

  extra_args <- list()

  if (method == "svmLinear2") {
    extra_args$class.weights <- class_weights
  } else if (method == "glmnet") {
    extra_args$weights <- sample_weights
  } else if (method == "ranger") {
    extra_args$case.weights <- sample_weights
  } else if (method == "nnet") {
    extra_args$trace <- FALSE
    extra_args$maxit <- 500
  }

  mod_cv <- do.call(
    caret::train,
    c(
      list(
        Diagnosis ~ .,
        data = M_vals,
        method = method,
        trControl = tune_control,
        tuneGrid = tune_grid,
        preProcess = pre_process,
        metric = "ROC"
      ),
      extra_args
    )
  )

  best_grid <- mod_cv$bestTune

  final_control <- caret::trainControl(
    method = "none",
    classProbs = TRUE
  )

  mod_final <- do.call(
    caret::train,
    c(
      list(
        Diagnosis ~ .,
        data = M_vals,
        method = method,
        trControl = final_control,
        tuneGrid = best_grid,
        preProcess = pre_process
      ),
      extra_args
    )
  )

  mod_final$class_weights <- class_weights
  mod_final$sample_weights <- sample_weights

  return(mod_final)
}
```

## Classifier wrappers

### `svm_training_f()`


``` r
svm_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta"
) {
  svm_grid <- expand.grid(
    cost = 10^seq(
      -4,
      4,
      length.out = 40
    )
  )

  .train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "svmLinear2",
    tune_grid = svm_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = c("center", "scale"),
    beta_M = beta_M
  )
}
```

### `elastic_net_training_f()`


``` r
elastic_net_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta"
) {
  message("-- Elastic net training --")

  glmnet_grid <- expand.grid(
    alpha = seq(0, 1, by = 0.1),
    lambda = 10^seq(
      -5,
      1,
      length.out = 50
    )
  )

  .train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "glmnet",
    tune_grid = glmnet_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = NULL,
    beta_M = beta_M
  )
}
```

### `ranger_training_f()`


``` r
ranger_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta"
) {
  message("-- Ranger training --")

  p <- ncol(
    .prepare_binary_df(
      GRset_sbst,
      beta_M
    )
  ) - 1

  ranger_grid <- expand.grid(
    mtry = unique(
      round(
        seq(
          sqrt(p),
          min(500, p),
          length.out = 8
        )
      )
    ),
    splitrule = "gini",
    min.node.size = c(1, 5, 10)
  )

  .train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "ranger",
    tune_grid = ranger_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = NULL,
    beta_M = beta_M
  )
}
```

### `knn_training_f()`


``` r
knn_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta"
) {
  message("-- KNN training --")

  n_samples <- ncol(GRset_sbst)
  n_minority <- min(
    table(GRset_sbst$Diagnosis)
  )

  k_upper <- min(
    ceiling(1.5 * sqrt(n_samples)),
    floor(0.8 * n_minority)
  )

  k_upper <- max(k_upper, 3)
  k_seq <- seq(3, k_upper, by = 2)

  knn_grid <- expand.grid(
    kmax = k_seq,
    distance = 2,
    kernel = "optimal"
  )

  .train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "kknn",
    tune_grid = knn_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = c("center", "scale"),
    beta_M = beta_M
  )
}
```

### `pls_training_f()`


``` r
pls_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta"
) {
  message("-- PLS training --")

  pls_grid <- expand.grid(
    ncomp = 1:20
  )

  .train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "pls",
    tune_grid = pls_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = c("center", "scale"),
    beta_M = beta_M
  )
}
```

### `nb_training_f()`


``` r
nb_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta"
) {
  message("-- Naive Bayes training --")

  nb_grid <- expand.grid(
    usekernel = c(TRUE, FALSE),
    fL = c(0, 0.5, 1),
    adjust = c(0.5, 1, 2, 3, 5)
  )

  .train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "nb",
    tune_grid = nb_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = c("center", "scale"),
    beta_M = beta_M
  )
}
```

### `gbm_training_f()`


``` r
gbm_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta"
) {
  message("-- GBM training --")

  gbm_grid <- expand.grid(
    n.trees = c(100, 250, 500),
    interaction.depth = c(1, 2, 3),
    shrinkage = c(0.01, 0.05, 0.1),
    n.minobsinnode = 10
  )

  .train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "gbm",
    tune_grid = gbm_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = NULL,
    beta_M = beta_M
  )
}
```

### `xgb_training_f()`


``` r
xgb_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta"
) {
  message("-- XGBoost training --")

  xgb_grid <- expand.grid(
    nrounds = c(100, 250),
    max_depth = c(2, 4, 6),
    eta = c(0.01, 0.05, 0.1),
    gamma = 0,
    colsample_bytree = 0.8,
    min_child_weight = 1,
    subsample = 0.8
  )

  .train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "xgbTree",
    tune_grid = xgb_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = NULL,
    beta_M = beta_M
  )
}
```

### `nnet_training_f()`


``` r
nnet_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta"
) {
  message("-- Neural Network training --")

  nnet_grid <- expand.grid(
    size = c(1, 3, 5, 7, 10),
    decay = 10^seq(
      -5,
      -1,
      length.out = 5
    )
  )

  .train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "nnet",
    tune_grid = nnet_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = c("center", "scale"),
    beta_M = beta_M
  )
}
```

## Plotting helpers

### `svm_plt()`

Displays SVM case scores by sample group and dataset.


``` r
svm_plt <- function(
  predictions_df,
  col_pal,
  shape_pal
) {
  ggplot(
    predictions_df,
    aes(
      x = Status,
      y = Case,
      fill = Status
    )
  ) +
    geom_vline(
      xintercept = predictions_df$Status,
      color = "gray",
      linewidth = 0.5,
      alpha = 0.75
    ) +
    geom_hline(
      yintercept = c(0, 0.25, 0.5, 0.75, 1),
      linetype = "dashed",
      color = "gray",
      linewidth = 0.3,
      alpha = 0.75
    ) +
    ggbeeswarm::geom_quasirandom(
      aes(shape = dataset_id),
      size = 3,
      color = "black",
      varwidth = TRUE,
      width = 0.25,
      alpha = 0.75
    ) +
    labs(
      x = "Group",
      y = "Case probability"
    ) +
    scale_fill_manual(
      values = col_pal,
      guide = guide_legend(
        override.aes = list(
          fill = col_pal[
            levels(GRset_common$Status)
          ],
          colour = col_pal[
            levels(GRset_common$Status)
          ]
        )
      )
    ) +
    scale_shape_manual(
      values = shape_pal
    ) +
    plot_custom_theme() +
    theme(
      legend.position = "none",
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      )
    )
}
```

### `hclust_plt()`

Generates the Kabuki hierarchical-clustering heatmap.


``` r
hclust_plt <- function(
  betas,
  pheno,
  scale_betas = FALSE,
  target_names = FALSE,
  condition_cols,
  dataset_cols
) {
  mat <- as.data.frame(betas)

  meta <- as.data.frame(pheno) %>%
    `rownames<-`(.$geo_accession)

  meta <- meta[rownames(mat), ]

  stopifnot(
    identical(
      rownames(meta),
      rownames(mat)
    )
  )

  ha <- HeatmapAnnotation(
    Condition = meta$Status,
    Dataset = meta$dataset_id,
    Score = meta$Case,
    col = list(
      Condition = condition_cols,
      Dataset = dataset_cols,
      Score = circlize::colorRamp2(
        c(0, 0.5, 1),
        c("#D73027", "#F7F7F7", "#1A9850")
      )
    ),
    na_col = "grey90",
    annotation_legend_param = list(
      Condition = list(
        title = "Condition",
        title_gp = gpar(
          fontsize = 10,
          fontface = "bold"
        ),
        labels_gp = gpar(fontsize = 8)
      ),
      Dataset = list(
        title = "Dataset",
        title_gp = gpar(
          fontsize = 10,
          fontface = "bold"
        ),
        labels_gp = gpar(fontsize = 8)
      ),
      Score = list(
        title = "Score",
        title_gp = gpar(
          fontsize = 10,
          fontface = "bold"
        ),
        labels_gp = gpar(fontsize = 8)
      )
    )
  )

  if (scale_betas) {
    message("Scaling betas")

    beta_col_fun <- circlize::colorRamp2(
      c(-2, 0, 2),
      c("#2EC4B6", "#1D3557", "#FF4D8D")
    )

    mat <- t(scale(t(mat)))
  } else {
    message("Not scaling betas")

    beta_col_fun <- circlize::colorRamp2(
      c(0, 0.5, 1),
      c("#8C510A", "#121111", "#01665E")
    )

    mat <- as.matrix(mat)
  }

  if (!isFALSE(target_names)) {
    all_names <- rownames(mat)
    all_names[
      !all_names %in% target_names
    ] <- ""

    samples_col <- setNames(
      meta$Status,
      meta$geo_accession
    )

    samples_col <- setNames(
      col_pal[samples_col],
      names(samples_col)
    )

    samples_col[
      grepl("*.Array", names(samples_col))
    ] <- col_pal["Test Kabuki"]
  } else {
    all_names <- rep("", nrow(mat))
    samples_col <- "black"
  }

  pdf(
    paste0(
      "/PROJECTES/GENOMICS/aalegret/",
      "Epimutations_Episignatures/Datasets/",
      "tmp_plot.pdf"
    ),
    height = 5,
    width = 5
  )

  ht_plt <- Heatmap(
    t(mat),
    name = "Betas",
    col = beta_col_fun,
    top_annotation = ha,
    cluster_columns = TRUE,
    clustering_distance_columns = "euclidean",
    clustering_method_columns = "ward.D2",
    cluster_rows = TRUE,
    clustering_distance_rows = "euclidean",
    clustering_method_rows = "ward.D2",
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_labels = all_names,
    column_names_rot = 45,
    column_names_gp = gpar(
      fontsize = 5,
      col = samples_col
    ),
    heatmap_legend_param = list(
      title = "Betas",
      title_gp = gpar(
        fontsize = 12,
        fontface = "bold"
      ),
      labels_gp = gpar(fontsize = 10),
      direction = "horizontal",
      legend_width = unit(5, "cm")
    )
  )

  ht_plt <- ComplexHeatmap::draw(
    ht_plt,
    heatmap_legend_side = "bottom",
    annotation_legend_side = "left"
  )

  dev.off()

  file.remove(
    paste0(
      "/PROJECTES/GENOMICS/aalegret/",
      "Epimutations_Episignatures/Datasets/",
      "tmp_plot.pdf"
    )
  )

  return(ht_plt)
}
```

### `hclust_plt_williams()`

Generates the Williams syndrome hierarchical-clustering heatmap.


``` r
hclust_plt_williams <- function(
  betas,
  pheno,
  scale_betas = FALSE,
  target_names = FALSE,
  condition_cols
) {
  mat <- as.data.frame(t(betas))

  meta <- as.data.frame(pheno) %>%
    `rownames<-`(.$geo_accession)

  meta <- meta[rownames(mat), ]

  stopifnot(
    identical(
      rownames(meta),
      rownames(mat)
    )
  )

  ha <- HeatmapAnnotation(
    Condition = meta$Status,
    col = list(
      Condition = condition_cols
    )
  )

  if (scale_betas) {
    message("Scaling betas")

    beta_col_fun <- circlize::colorRamp2(
      c(-2, 0, 2),
      c("#2EC4B6", "#1D3557", "#FF4D8D")
    )

    mat <- t(scale(t(mat)))
  } else {
    message("Not scaling betas")

    beta_col_fun <- circlize::colorRamp2(
      c(0, 0.5, 1),
      c("#3939e0", "#121111", "#c01313")
    )

    mat <- as.matrix(mat)
  }

  pdf(
    paste0(
      "/PROJECTES/GENOMICS/aalegret/",
      "Epimutations_Episignatures/Datasets/",
      "tmp_plot.pdf"
    ),
    height = 5,
    width = 5
  )

  ht_plt <- Heatmap(
    t(mat),
    name = "Betas",
    col = beta_col_fun,
    top_annotation = ha,
    cluster_columns = TRUE,
    cluster_rows = TRUE,
    show_row_names = FALSE,
    show_column_names = FALSE,
    heatmap_legend_param = list(
      title = "Beta-value",
      title_gp = gpar(
        fontsize = 12,
        fontface = "bold"
      ),
      labels_gp = gpar(fontsize = 10),
      direction = "horizontal",
      legend_width = unit(5, "cm")
    )
  )

  ht_plt <- ComplexHeatmap::draw(
    ht_plt,
    heatmap_legend_side = "bottom",
    annotation_legend_side = "left"
  )

  dev.off()

  file.remove(
    paste0(
      "/PROJECTES/GENOMICS/aalegret/",
      "Epimutations_Episignatures/Datasets/",
      "tmp_plot.pdf"
    )
  )

  return(ht_plt)
}
```

### `make_brewer_palette()`

Creates a named colour palette for categorical annotations.


``` r
make_brewer_palette <- function(
  f,
  palette = "Set2"
) {
  f <- factor(f)
  n <- nlevels(f)

  cols <- if (n <= 2) {
    brewer.pal(
      3,
      palette
    )[seq_len(n)]
  } else {
    brewer.pal(
      n,
      palette
    )
  }

  setNames(
    cols,
    levels(f)
  )
}
```

## Kabuki-specific helpers

### `beta_to_m()`

Converts beta-values to M-values while constraining values away from 0 and 1.


``` r
beta_to_m <- function(
  beta_matrix,
  eps = 1e-6
) {
  beta <- pmin(
    pmax(beta_matrix, eps),
    1 - eps
  )

  log2(
    beta / (1 - beta)
  )
}
```

### `perm_test()`

Performs the permutation test used to compare long-read and array methylation deviations.


``` r
perm_test <- function(
  x,
  y,
  n_perm = 10000
) {
  obs <- mean(x) - mean(y)
  pooled <- c(x, y)

  perm <- replicate(
    n_perm,
    {
      idx <- sample(
        length(pooled),
        length(x)
      )

      mean(pooled[idx]) -
        mean(pooled[-idx])
    }
  )

  p <- mean(
    abs(perm) >= abs(obs)
  )

  list(
    stat = obs,
    p_value = p
  )
}
```

The Williams workflow does not define additional unique named helper functions beyond `detect_pca_outliers()`, which is shown above and is also present in the shared functions file.
