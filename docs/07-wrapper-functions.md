# Wrapper functions {#wrapper-functions}

The two workflows share the functions in `scripts/functions_TutorialEpis.R`. The classifier wrappers specify the tuning grids. Each calls `.train_binary_model()` to select the best combination by AUROC and refit the model.

## Packages


``` r
library(GEOquery)
library(minfi)
library(tidyverse)
library(limma)
library(caret)
library(ComplexHeatmap)
library(RColorBrewer)
library(grid)
```

## Array preprocessing


``` r
read_idat_minfi <- function(
  path_idat,
  pheno,
  estimate_cell_counts = TRUE,
  dataset_name = "",
  process_meth = "funnorm"
) {
  message("Reading IDATs...")
  RGset <- minfi::read.metharray.exp(base = path_idat) # Reads the IDATs.

  message("Sample detP values...")
  detP <- detectionP(RGset)
  sample_detP <- colMeans(detP)
  table(sample_detP < 0.05)
  RGset <- RGset[, sample_detP < 0.05]

  colData(RGset) <- data.frame(
    geo_accession = sub("_.*", "", colnames(RGset)),
    idat_name = colnames(RGset)
  ) %>%
    dplyr::left_join(pheno, by = "geo_accession") %>%
    `rownames<-`(.$geo_accession) %>%
    DataFrame()

  message("Predict Sex... (QC)")

  MSet <- minfi::preprocessNoob(RGset)
  MSet <- mapToGenome(MSet)

  predSex <- as.data.frame(getSex(MSet)) %>%
    rownames_to_column(var = "geo_accession") %>%
    dplyr::mutate("predSex" = case_when(
      predictedSex == "M" ~ "Male",
      predictedSex == "F" ~ "Female",
      .default = NA
    )) %>%
    dplyr::select(geo_accession, predSex)

  colData(RGset) <- as.data.frame(colData(RGset)) %>%
    dplyr::left_join(predSex, by = "geo_accession") %>%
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

  # For other array versions: sesame::getMask(platform = c(EPIC, EPICv2))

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
      cellTypes = c(
        "CD8T", "CD4T", "NK",
        "Bcell", "Mono", "Neu"
      )
    )
    as.data.frame(cell_estimates$prop) %>%
      rownames_to_column(var = "geo_accession") %>%
      dplyr::mutate(
        "geo_accession" = sub("_.*", "", geo_accession)
      ) %>%
      readr::write_csv(file = file.path(path_save, "Tables", paste0("CellCounts_", dataset_name, ".csv")))
  }
  message("Finished processing the data.")
  return(GRset)
}
```

## M-values and sample identifiers


``` r
beta_to_m <- function(beta, eps = 1e-6) {
  stopifnot(eps > 0, eps < 0.5)
  b <- pmin(pmax(beta, eps), 1 - eps)
  log2(b / (1 - b))
}

sample_info <- function(x) {
  d <- as.data.frame(colData(x))
  if (!"geo_accession" %in% names(d)) d$geo_accession <- colnames(x)
  stopifnot(!anyDuplicated(d$geo_accession),
            identical(as.character(d$geo_accession), colnames(x)))
  d
}
```

## Outliers in the first two principal components


``` r
detect_pca_outliers <- function(
  pca_df,
  conf_level = 0.95,
  return_all = TRUE
) {
  # Chi-square cutoff using the top 2 PCs.
  chi_cutoff <- qchisq(conf_level, df = 2)

  result <- pca_df %>%
    dplyr::group_by(Case_Cont) %>%
    dplyr::mutate(
      D2 = mahalanobis(
        cbind(PC1, PC2),
        center = c(mean(PC1), mean(PC2)),
        cov = cov(cbind(PC1, PC2))
      ),
      outside = D2 > chi_cutoff
    ) %>%
    dplyr::ungroup()
  if (return_all) {
    return(result)
  } else {
    return(result %>% dplyr::filter(outside))
  }
}
```

## Training data and class weights


``` r
.prepare_binary_df <- function(
  GRset_sbst, beta_M = "Beta"
) {
  message("Using assay: ", beta_M)
  if (beta_M == "Beta") {
    X <- t(getBeta(GRset_sbst))
  } else if (beta_M == "M") {
    X <- t(beta_to_m(minfi::getBeta(GRset_sbst)))
  } else {
    stop("Invalid beta_M value. Choose 'Beta' or 'M'.")
  }

  df <- as.data.frame(X)

  df$Diagnosis <- factor(
    ifelse(GRset_sbst$Case_Cont == "Control", "Control", "Case"),
    levels = c("Case", "Control") # Case = positive
  )
  df
}
# Class weights for imbalanced data.
.compute_class_weights <- function(y) {
  tbl <- table(y)
  n <- sum(tbl)

  w_case <- n / (2 * tbl["Case"])
  w_control <- n / (2 * tbl["Control"])

  # Use controls as the reference class.
  w_case <- as.numeric(w_case / w_control)
  w_control <- 1

  list(
    Case = w_case,
    Control = w_control
  )
}
```

## Cross-validation and refitting


``` r
.train_binary_model <- function(
  GRset_sbst,
  method,
  tune_grid,
  repeats = 10,
  number = 5,
  sampling = NULL,
  pre_process = c("center", "scale"),
  n_cores = getOption("episignatures.cores", 1L),
  beta_M = "Beta"
) {
  message("*** Training ", method, " ***")

  M_vals <- .prepare_binary_df(GRset_sbst, beta_M)

  class_weights <- .compute_class_weights(M_vals$Diagnosis)

  # glmnet and ranger use one weight per sample.
  sample_weights <- ifelse(
    M_vals$Diagnosis == "Case",
    class_weights$Case,
    class_weights$Control
  )

  if (n_cores > 1L) {
    cl <- parallel::makePSOCKcluster(n_cores)
    doParallel::registerDoParallel(cl)
    on.exit({
      parallel::stopCluster(cl)
      foreach::registerDoSEQ()
    }, add = TRUE)
  }

  # Select tuning parameters by AUROC.
  tune_control <- caret::trainControl(
    method = "repeatedcv",
    number = number,
    repeats = repeats,
    classProbs = TRUE,
    allowParallel = n_cores > 1L,
    sampling = sampling,
    summaryFunction = twoClassSummary
  )

  extra_args <- list()

  if (method == "svmLinear2") {
    extra_args$class.weights <- unlist(class_weights)
  } else if (method == "glmnet") {
    extra_args$weights <- sample_weights
  } else if (method == "ranger") {

    extra_args$weights <- sample_weights
  } else if (method == "nnet") {
    extra_args$trace <- FALSE
    extra_args$maxit <- 500
    extra_args$MaxNWts <- max(1000, 12 * ncol(M_vals))
  }

  mod_cv <- do.call(caret::train, c(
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
  ))

  best_grid <- mod_cv$bestTune

  # Refit with the selected tuning parameters.
  final_control <- caret::trainControl(
    method = "none",
    classProbs = TRUE
  )

  mod_final <- do.call(caret::train, c(
    list(
      Diagnosis ~ .,
      data = M_vals,
      method = method,
      trControl = final_control,
      tuneGrid = best_grid,
      preProcess = pre_process
    ),
    extra_args
  ))

  mod_final$tuning_results <- mod_cv$results
  mod_final$class_weights <- class_weights
  mod_final$sample_weights <- sample_weights

  return(mod_final)
}
```

## Linear SVM


``` r
svm_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta"
) {
  svm_grid <- expand.grid(
    cost = 10^seq(-4, 4, length.out = 40)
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

## Elastic net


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
    lambda = 10^seq(-5, 1, length.out = 50)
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

## Random forest


``` r
ranger_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta"
) {
  message("-- Ranger training --")
  p <- ncol(.prepare_binary_df(GRset_sbst, beta_M)) - 1

  ranger_grid <- expand.grid(
    mtry = unique(round(
      seq(
        sqrt(p),
        min(500, p),
        length.out = 8
      )
    )),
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

## Nearest neighbours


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
  n_minority <- min(table(GRset_sbst$Case_Cont))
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

## Partial least squares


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

## Gradient boosting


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
    n.minobsinnode = c(2, 3, 5)
  )

  .train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "gbm",
    tune_grid = gbm_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = c("zv"),
    beta_M = beta_M
  )
}
```

## Extreme gradient boosting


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

## Neural network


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
    decay = 10^seq(-5, -1, length.out = 5)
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

## Plot settings


``` r
plot_custom_theme <- function() {
  theme_classic() +
    theme(
      legend.position = "right",
      axis.text = element_text(size = 13),
      axis.title = element_text(size = 15, face = "bold"),
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 12, face = "bold"),
      plot.title = element_text(size = 17, face = "bold", hjust = 0.5)
    )
}

make_brewer_palette <- function(f, palette = "Set2") {
  f <- factor(f)
  n <- nlevels(f)
  cols <- if (n <= 2) {
    # take first n colors from a 3-color Brewer seed
    brewer.pal(3, palette)[seq_len(n)]
  } else {
    # regular Brewer behavior
    brewer.pal(n, palette)
  }
  setNames(cols, levels(f))
}
```

## Hierarchical clustering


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
  meta <- as.data.frame(pheno) %>% `rownames<-`(.$geo_accession)
  meta <- meta[rownames(mat), ]
  stopifnot(identical(rownames(meta), rownames(mat)))
  # Colour gradients.

  ha <- HeatmapAnnotation(
    Condition = meta$Status,
    Dataset = meta$dataset_id,
    Score = meta$Case,
    col = list(
      Condition = condition_cols,
      Dataset = dataset_cols,
      Score = circlize::colorRamp2(c(0, 0.5, 1), c("#D73027", "#F7F7F7", "#1A9850"))
    ),
    na_col = "grey90",
    annotation_legend_param = list(
      Condition = list(
        title = "Condition",
        title_gp = gpar(fontsize = 10, fontface = "bold"),
        labels_gp = gpar(fontsize = 8)
      ),
      Dataset = list(
        title = "Dataset",
        title_gp = gpar(fontsize = 10, fontface = "bold"),
        labels_gp = gpar(fontsize = 8)
      ),
      Score = list(
        title = "Score",
        title_gp = gpar(fontsize = 10, fontface = "bold"),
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
    beta_col_fun <- circlize::colorRamp2(c(0, 0.5, 1), c("#8C510A", "#121111", "#01665E"))
    mat <- as.matrix(mat)
  }
  if (!isFALSE(target_names)) {
    all_names <- rownames(mat)
    all_names[!all_names %in% target_names] <- ""
    samples_col <- setNames(meta$Status, meta$geo_accession)
    samples_col <- setNames(condition_cols[as.character(samples_col)], names(samples_col))

  } else {
    all_names <- rep("", nrow(mat))
    samples_col <- "black"
  }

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
    column_names_gp = gpar(fontsize = 5, col = samples_col),
    heatmap_legend_param = list(
      title = "Betas",
      title_position = "topcenter",
      title_gp = gpar(fontsize = 12, fontface = "bold"),
      labels_gp = gpar(fontsize = 10),
      direction = "horizontal",
      legend_width = unit(5, "cm")
    )
  )

  return(ht_plt)
}
save_heatmap <- function(x, meta, colours, filename) {
  ht <- hclust_plt(x, meta, condition_cols = colours,
                   dataset_cols = make_brewer_palette(meta$dataset_id))
  grDevices::png(filename, width = 3600, height = 1500, res = 300)
  on.exit(grDevices::dev.off())
  ComplexHeatmap::draw(ht, heatmap_legend_side = "bottom",
                       annotation_legend_side = "left")
}
```
