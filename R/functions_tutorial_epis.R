# -------------------------------------------------------------------------
# Project folders
# -------------------------------------------------------------------------

ensure_project_dirs <- function(path_save) {
  dirs <- c(
    path_save,
    file.path(path_save, "IDATs"),
    file.path(path_save, "Tables"),
    file.path(path_save, "Figures"),
    file.path(path_save, "tmp_data")
  )

  invisible(
    vapply(
      dirs,
      dir.create,
      logical(1),
      recursive = TRUE,
      showWarnings = FALSE
    )
  )
}


# -------------------------------------------------------------------------
# General plotting
# -------------------------------------------------------------------------

plot_custom_theme <- function() {
  ggplot2::theme_classic() +
    ggplot2::theme(
      legend.position = "right",
      axis.text = ggplot2::element_text(size = 13),
      axis.title = ggplot2::element_text(size = 15, face = "bold"),
      legend.text = ggplot2::element_text(size = 10),
      legend.title = ggplot2::element_text(size = 12, face = "bold"),
      plot.title = ggplot2::element_text(
        size = 17,
        face = "bold",
        hjust = 0.5
      )
    )
}


# -------------------------------------------------------------------------
# Array preprocessing and QC
# -------------------------------------------------------------------------

read_idat_minfi <- function(
  path_idat,
  pheno,
  path_save = NULL,
  estimate_cell_counts = TRUE,
  dataset_name = "",
  process_meth = c("funnorm", "noob", "quantile"),
  sample_detp_threshold = 0.05,
  probe_detp_threshold = 0.01,
  require_detected_in_all_samples = TRUE,
  sex_for_funnorm = c("reported", "predicted", "none")
) {
  process_meth <- match.arg(process_meth)
  sex_for_funnorm <- match.arg(sex_for_funnorm)

  if (estimate_cell_counts && is.null(path_save)) {
    stop("path_save is required when estimate_cell_counts = TRUE.")
  }

  message("Reading IDATs from: ", path_idat)
  RGset <- minfi::read.metharray.exp(base = path_idat)

  message("Sample detection P-values...")
  detP <- minfi::detectionP(RGset)
  sample_detP <- colMeans(detP, na.rm = TRUE)
  print(table(sample_detP < sample_detp_threshold))

  keep_samples <- sample_detP < sample_detp_threshold
  if (!any(keep_samples)) {
    stop("No samples passed the sample-level detection P-value threshold.")
  }

  RGset <- RGset[, keep_samples]

  sample_data <- data.frame(
    geo_accession = sub("_.*", "", colnames(RGset)),
    idat_name = colnames(RGset),
    stringsAsFactors = FALSE
  ) |>
    dplyr::left_join(pheno, by = "geo_accession")

  rownames(sample_data) <- sample_data$geo_accession
  sample_data$geo_accession <- NULL
  SummarizedExperiment::colData(RGset) <- S4Vectors::DataFrame(sample_data)

  message("Predicting sex for QC...")
  MSet <- minfi::preprocessNoob(RGset)
  MSet <- minfi::mapToGenome(MSet)

  predSex <- as.data.frame(minfi::getSex(MSet)) |>
    tibble::rownames_to_column(var = "geo_accession") |>
    dplyr::mutate(
      predSex = dplyr::case_when(
        predictedSex == "M" ~ "Male",
        predictedSex == "F" ~ "Female",
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::select(geo_accession, predSex)

  sample_data <- as.data.frame(SummarizedExperiment::colData(RGset)) |>
    tibble::rownames_to_column("geo_accession") |>
    dplyr::left_join(predSex, by = "geo_accession") |>
    dplyr::mutate(
      Concordant_Sex = dplyr::case_when(
        !"Sex" %in% names(.) ~ NA_character_,
        is.na(Sex) ~ NA_character_,
        Sex == predSex ~ "Concordant",
        TRUE ~ "Discordant"
      )
    )

  rownames(sample_data) <- sample_data$geo_accession
  sample_data$geo_accession <- NULL
  SummarizedExperiment::colData(RGset) <- S4Vectors::DataFrame(sample_data)

  message("Normalizing methylation data with: ", process_meth)

  if (process_meth == "funnorm") {
    sex_arg <- switch(sex_for_funnorm,
      reported = {
        if (!"Sex" %in% colnames(SummarizedExperiment::colData(RGset))) {
          stop("Reported Sex is unavailable. Use sex_for_funnorm = 'predicted' or 'none'.")
        }
        RGset$Sex
      },
      predicted = RGset$predSex,
      none = NULL
    )

    GRset <- minfi::preprocessFunnorm(
      RGset,
      sex = sex_arg
    )
  } else if (process_meth == "noob") {
    GRset <- minfi::preprocessNoob(RGset)
  } else {
    GRset <- minfi::preprocessQuantile(RGset)
  }

  message("Dropping loci with common SNPs...")
  GRset <- minfi::dropLociWithSnps(
    GRset,
    maf = 0.01
  )

  message("Dropping cross-reactive loci...")
  GRset <- maxprobes::dropXreactiveLoci(GRset)

  message("Filtering probes by detection P-value...")
  detP <- detP[
    rownames(GRset),
    GRset$idat_name,
    drop = FALSE
  ]

  if (require_detected_in_all_samples) {
    keep_probes <- rowSums(
      detP < probe_detp_threshold,
      na.rm = TRUE
    ) == ncol(GRset)
  } else {
    keep_probes <- rowMeans(
      detP < probe_detp_threshold,
      na.rm = TRUE
    ) >= 0.95
  }

  print(table(keep_probes))
  GRset <- GRset[keep_probes, ]
  GRset$Dataset <- dataset_name

  if (estimate_cell_counts) {
    message("Estimating blood cell composition...")
    ensure_project_dirs(path_save)

    cell_estimates <- FlowSorted.Blood.EPIC::estimateCellCounts2(
      RGset,
      compositeCellType = "Blood",
      processMethod = "preprocessNoob",
      probeSelect = "IDOL",
      cellTypes = c(
        "CD8T", "CD4T", "NK",
        "Bcell", "Mono", "Neu"
      )
    )

    as.data.frame(cell_estimates$prop) |>
      tibble::rownames_to_column(var = "geo_accession") |>
      dplyr::mutate(
        geo_accession = sub("_.*", "", geo_accession)
      ) |>
      readr::write_csv(
        file.path(
          path_save,
          "Tables",
          paste0("CellCounts_", dataset_name, ".csv")
        )
      )
  }

  message("Finished processing the data.")
  GRset
}


# -------------------------------------------------------------------------
# PCA-based outlier detection
# -------------------------------------------------------------------------

detect_pca_outliers <- function(
  pca_df,
  conf_level = 0.95,
  return_all = TRUE
) {
  required <- c("PC1", "PC2", "Case_Cont")
  missing_cols <- setdiff(required, names(pca_df))

  if (length(missing_cols) > 0) {
    stop(
      "pca_df is missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  chi_cutoff <- stats::qchisq(
    conf_level,
    df = 2
  )

  result <- pca_df |>
    dplyr::group_by(Case_Cont) |>
    dplyr::group_modify(function(.x, .y) {
      pc <- as.data.frame(.x[, c("PC1", "PC2")])

      if (
        nrow(pc) < 3 ||
          any(!stats::complete.cases(pc))
      ) {
        .x$D2 <- NA_real_
        .x$outside <- FALSE
        return(.x)
      }

      cov_mat <- stats::cov(pc)

      if (
        any(!is.finite(cov_mat)) ||
          abs(det(cov_mat)) < .Machine$double.eps
      ) {
        .x$D2 <- NA_real_
        .x$outside <- FALSE
        return(.x)
      }

      .x$D2 <- stats::mahalanobis(
        pc,
        center = c(
          mean(.x$PC1),
          mean(.x$PC2)
        ),
        cov = cov_mat
      )

      .x$outside <- .x$D2 > chi_cutoff
      .x
    }) |>
    dplyr::ungroup()

  if (return_all) {
    result
  } else {
    dplyr::filter(result, outside)
  }
}


# -------------------------------------------------------------------------
# Classifier preparation and weighting
# -------------------------------------------------------------------------

prepare_binary_df <- function(
  GRset_sbst,
  beta_M = c("Beta", "M")
) {
  beta_M <- match.arg(beta_M)
  message("Using assay: ", beta_M)

  X <- if (beta_M == "Beta") {
    t(minfi::getBeta(GRset_sbst))
  } else {
    t(minfi::getM(GRset_sbst))
  }

  df <- as.data.frame(
    X,
    check.names = FALSE
  )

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


compute_class_weights <- function(y) {
  y <- factor(
    y,
    levels = c("Case", "Control")
  )

  tbl <- table(y)

  if (
    !all(c("Case", "Control") %in% names(tbl)) ||
      any(tbl[c("Case", "Control")] == 0)
  ) {
    stop(
      "Both Case and Control classes are required for supervised training."
    )
  }

  n <- sum(tbl)

  w_case <- n / (2 * tbl[["Case"]])
  w_control <- n / (2 * tbl[["Control"]])

  list(
    Case = as.numeric(w_case / w_control),
    Control = 1
  )
}


train_binary_model <- function(
  GRset_sbst,
  method,
  tune_grid,
  repeats = 10,
  number = 5,
  sampling = NULL,
  pre_process = c("center", "scale"),
  n_cores = 5,
  beta_M = c("Beta", "M"),
  seed = 123
) {
  beta_M <- match.arg(beta_M)
  set.seed(seed)

  message(
    "*** Training ",
    method,
    " on ",
    beta_M,
    " values ***"
  )

  train_df <- prepare_binary_df(
    GRset_sbst,
    beta_M
  )

  class_weights <- compute_class_weights(
    train_df$Diagnosis
  )

  sample_weights <- ifelse(
    train_df$Diagnosis == "Case",
    class_weights$Case,
    class_weights$Control
  )

  n_cores <- max(
    1L,
    min(
      as.integer(n_cores),
      parallel::detectCores(logical = TRUE)
    )
  )

  cl <- parallel::makePSOCKcluster(n_cores)
  doParallel::registerDoParallel(cl)

  on.exit(
    {
      try(
        parallel::stopCluster(cl),
        silent = TRUE
      )
      foreach::registerDoSEQ()
    },
    add = TRUE
  )

  tune_control <- caret::trainControl(
    method = "repeatedcv",
    number = number,
    repeats = repeats,
    classProbs = TRUE,
    sampling = sampling,
    summaryFunction = caret::twoClassSummary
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
        data = train_df,
        method = method,
        trControl = tune_control,
        tuneGrid = tune_grid,
        preProcess = pre_process,
        metric = "ROC"
      ),
      extra_args
    )
  )

  final_control <- caret::trainControl(
    method = "none",
    classProbs = TRUE
  )

  mod_final <- do.call(
    caret::train,
    c(
      list(
        Diagnosis ~ .,
        data = train_df,
        method = method,
        trControl = final_control,
        tuneGrid = mod_cv$bestTune,
        preProcess = pre_process
      ),
      extra_args
    )
  )

  mod_final$cv_model <- mod_cv
  mod_final$class_weights <- class_weights
  mod_final$sample_weights <- sample_weights
  mod_final$algorithm_name <- method
  mod_final$beta_M <- beta_M

  mod_final
}


# Aliases matching the names used in the original analysis scripts.
.prepare_binary_df <- prepare_binary_df
.compute_class_weights <- compute_class_weights
.train_binary_model <- train_binary_model


# -------------------------------------------------------------------------
# Classifier wrappers
# -------------------------------------------------------------------------

svm_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta",
  n_cores = 5
) {
  svm_grid <- expand.grid(
    cost = 10^seq(
      -4,
      4,
      length.out = 40
    )
  )

  train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "svmLinear2",
    tune_grid = svm_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = c("center", "scale"),
    n_cores = n_cores,
    beta_M = beta_M
  )
}


elastic_net_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta",
  n_cores = 5
) {
  glmnet_grid <- expand.grid(
    alpha = seq(0, 1, by = 0.1),
    lambda = 10^seq(
      -5,
      1,
      length.out = 50
    )
  )

  train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "glmnet",
    tune_grid = glmnet_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = NULL,
    n_cores = n_cores,
    beta_M = beta_M
  )
}


ranger_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta",
  n_cores = 5
) {
  p <- ncol(
    prepare_binary_df(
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

  train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "ranger",
    tune_grid = ranger_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = NULL,
    n_cores = n_cores,
    beta_M = beta_M
  )
}


knn_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta",
  n_cores = 5
) {
  train_df <- prepare_binary_df(
    GRset_sbst,
    beta_M
  )

  n_samples <- nrow(train_df)
  n_minority <- min(
    table(train_df$Diagnosis)
  )

  k_upper <- min(
    ceiling(1.5 * sqrt(n_samples)),
    floor(0.8 * n_minority)
  )

  k_upper <- max(
    k_upper,
    3
  )

  k_seq <- seq(
    3,
    k_upper,
    by = 2
  )

  knn_grid <- expand.grid(
    kmax = k_seq,
    distance = 2,
    kernel = "optimal"
  )

  train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "kknn",
    tune_grid = knn_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = c("center", "scale"),
    n_cores = n_cores,
    beta_M = beta_M
  )
}


pls_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta",
  n_cores = 5
) {
  pls_grid <- expand.grid(
    ncomp = 1:20
  )

  train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "pls",
    tune_grid = pls_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = c("center", "scale"),
    n_cores = n_cores,
    beta_M = beta_M
  )
}


nb_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta",
  n_cores = 5
) {
  nb_grid <- expand.grid(
    usekernel = c(TRUE, FALSE),
    fL = c(0, 0.5, 1),
    adjust = c(0.5, 1, 2, 3, 5)
  )

  train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "nb",
    tune_grid = nb_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = c("center", "scale"),
    n_cores = n_cores,
    beta_M = beta_M
  )
}


gbm_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta",
  n_cores = 5
) {
  gbm_grid <- expand.grid(
    n.trees = c(100, 250, 500),
    interaction.depth = c(1, 2, 3),
    shrinkage = c(0.01, 0.05, 0.1),
    n.minobsinnode = 10
  )

  train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "gbm",
    tune_grid = gbm_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = NULL,
    n_cores = n_cores,
    beta_M = beta_M
  )
}


xgb_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta",
  n_cores = 5
) {
  xgb_grid <- expand.grid(
    nrounds = c(100, 250),
    max_depth = c(2, 4, 6),
    eta = c(0.01, 0.05, 0.1),
    gamma = 0,
    colsample_bytree = 0.8,
    min_child_weight = 1,
    subsample = 0.8
  )

  train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "xgbTree",
    tune_grid = xgb_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = NULL,
    n_cores = n_cores,
    beta_M = beta_M
  )
}


nnet_training_f <- function(
  GRset_sbst,
  repeats = 10,
  number = 5,
  sampling = NULL,
  beta_M = "Beta",
  n_cores = 5
) {
  nnet_grid <- expand.grid(
    size = c(1, 3, 5, 7, 10),
    decay = 10^seq(
      -5,
      -1,
      length.out = 5
    )
  )

  train_binary_model(
    GRset_sbst = GRset_sbst,
    method = "nnet",
    tune_grid = nnet_grid,
    repeats = repeats,
    number = number,
    sampling = sampling,
    pre_process = c("center", "scale"),
    n_cores = n_cores,
    beta_M = beta_M
  )
}


# -------------------------------------------------------------------------
# Prediction helpers
# -------------------------------------------------------------------------

model_predictor_names <- function(model) {
  setdiff(
    colnames(model$trainingData),
    c(".outcome", "Diagnosis")
  )
}


predict_model_on_grset <- function(
  model,
  GRset,
  beta_M = model$beta_M
) {
  if (is.null(beta_M)) {
    beta_M <- "Beta"
  }

  predictors <- model_predictor_names(model)
  missing_cpgs <- setdiff(
    predictors,
    rownames(GRset)
  )

  if (length(missing_cpgs) > 0) {
    stop(
      "External data are missing ",
      length(missing_cpgs),
      " model CpGs. Retrain on the common probe set or impute intentionally."
    )
  }

  meth_data <- if (identical(beta_M, "M")) {
    t(
      minfi::getM(
        GRset[predictors, ]
      )
    )
  } else {
    t(
      minfi::getBeta(
        GRset[predictors, ]
      )
    )
  }

  as.data.frame(
    stats::predict(
      model,
      newdata = meth_data,
      type = "prob"
    )
  ) |>
    tibble::rownames_to_column(
      var = "geo_accession"
    )
}


# -------------------------------------------------------------------------
# Classifier-score plotting
# -------------------------------------------------------------------------

svm_plt <- function(
  predictions_df,
  col_pal,
  shape_pal
) {
  ggplot2::ggplot(
    predictions_df,
    ggplot2::aes(
      x = Status,
      y = Case,
      fill = Status
    )
  ) +
    ggplot2::geom_hline(
      yintercept = c(
        0,
        0.25,
        0.5,
        0.75,
        1
      ),
      linetype = "dashed",
      color = "gray",
      linewidth = 0.3,
      alpha = 0.75
    ) +
    ggbeeswarm::geom_quasirandom(
      ggplot2::aes(
        shape = dataset_id
      ),
      size = 3,
      color = "black",
      varwidth = TRUE,
      width = 0.25,
      alpha = 0.75
    ) +
    ggplot2::labs(
      x = "Group",
      y = "Case probability"
    ) +
    ggplot2::scale_fill_manual(
      values = col_pal
    ) +
    ggplot2::scale_shape_manual(
      values = shape_pal
    ) +
    plot_custom_theme() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1
      )
    )
}


# -------------------------------------------------------------------------
# Hierarchical clustering
# -------------------------------------------------------------------------

hclust_plt <- function(
  betas,
  pheno,
  scale_betas = FALSE,
  target_names = FALSE,
  condition_cols,
  dataset_cols
) {
  mat <- as.matrix(betas)
  meta <- as.data.frame(pheno)

  if (!"geo_accession" %in% names(meta)) {
    stop("pheno must contain a 'geo_accession' column.")
  }

  if (is.null(rownames(mat))) {
    stop("betas must have sample names in its row names.")
  }

  rownames(meta) <- meta$geo_accession

  missing_samples <- setdiff(
    rownames(mat),
    rownames(meta)
  )

  if (length(missing_samples) > 0) {
    stop(
      "Metadata are missing ",
      length(missing_samples),
      " samples present in betas."
    )
  }

  meta <- meta[
    rownames(mat), ,
    drop = FALSE
  ]

  if (!identical(rownames(meta), rownames(mat))) {
    stop("Sample order could not be aligned between betas and pheno.")
  }

  if (!all(c("Status", "dataset_id", "Case") %in% names(meta))) {
    stop("pheno must contain Status, dataset_id, and Case columns.")
  }

  ha <- ComplexHeatmap::HeatmapAnnotation(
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
        title_gp = grid::gpar(
          fontsize = 10,
          fontface = "bold"
        ),
        labels_gp = grid::gpar(
          fontsize = 8
        )
      ),
      Dataset = list(
        title = "Dataset",
        title_gp = grid::gpar(
          fontsize = 10,
          fontface = "bold"
        ),
        labels_gp = grid::gpar(
          fontsize = 8
        )
      ),
      Score = list(
        title = "Score",
        title_gp = grid::gpar(
          fontsize = 10,
          fontface = "bold"
        ),
        labels_gp = grid::gpar(
          fontsize = 8
        )
      )
    )
  )

  if (scale_betas) {
    message("Scaling betas")

    mat <- t(
      scale(
        t(mat)
      )
    )

    beta_col_fun <- circlize::colorRamp2(
      c(-2, 0, 2),
      c("#2EC4B6", "#1D3557", "#FF4D8D")
    )
  } else {
    message("Not scaling betas")

    beta_col_fun <- circlize::colorRamp2(
      c(0, 0.5, 1),
      c("#8C510A", "#121111", "#01665E")
    )
  }

  if (isFALSE(target_names)) {
    sample_labels <- rep(
      "",
      nrow(mat)
    )
  } else {
    sample_labels <- rownames(mat)
    sample_labels[
      !sample_labels %in% target_names
    ] <- ""
  }

  sample_colours <- unname(
    condition_cols[
      as.character(meta$Status)
    ]
  )

  sample_colours[
    is.na(sample_colours)
  ] <- "black"

  ComplexHeatmap::Heatmap(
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
    column_labels = sample_labels,
    column_names_rot = 45,
    column_names_gp = grid::gpar(
      fontsize = 5,
      col = sample_colours
    ),
    heatmap_legend_param = list(
      title = "Betas",
      title_gp = grid::gpar(
        fontsize = 12,
        fontface = "bold"
      ),
      labels_gp = grid::gpar(
        fontsize = 10
      ),
      direction = "horizontal",
      legend_width = grid::unit(
        5,
        "cm"
      )
    )
  )
}


hclust_plt_williams <- function(
  betas,
  pheno,
  scale_betas = FALSE,
  target_names = FALSE,
  condition_cols
) {
  mat <- as.matrix(
    t(betas)
  )

  meta <- as.data.frame(pheno)

  if (!"geo_accession" %in% names(meta)) {
    stop("pheno must contain a 'geo_accession' column.")
  }

  if (is.null(rownames(mat))) {
    stop("betas must have sample names in its column names.")
  }

  rownames(meta) <- meta$geo_accession

  missing_samples <- setdiff(
    rownames(mat),
    rownames(meta)
  )

  if (length(missing_samples) > 0) {
    stop(
      "Metadata are missing ",
      length(missing_samples),
      " samples present in betas."
    )
  }

  meta <- meta[
    rownames(mat), ,
    drop = FALSE
  ]

  if (!"Status" %in% names(meta)) {
    stop("pheno must contain a Status column.")
  }

  ha <- ComplexHeatmap::HeatmapAnnotation(
    Condition = meta$Status,
    col = list(
      Condition = condition_cols
    )
  )

  if (scale_betas) {
    message("Scaling betas")

    mat <- t(
      scale(
        t(mat)
      )
    )

    beta_col_fun <- circlize::colorRamp2(
      c(-2, 0, 2),
      c("#2EC4B6", "#1D3557", "#FF4D8D")
    )
  } else {
    message("Not scaling betas")

    beta_col_fun <- circlize::colorRamp2(
      c(0, 0.5, 1),
      c("#3939e0", "#121111", "#c01313")
    )
  }

  if (isFALSE(target_names)) {
    sample_labels <- rep(
      "",
      nrow(mat)
    )
    show_labels <- FALSE
  } else {
    sample_labels <- rownames(mat)
    sample_labels[
      !sample_labels %in% target_names
    ] <- ""
    show_labels <- TRUE
  }

  ComplexHeatmap::Heatmap(
    t(mat),
    name = "Betas",
    col = beta_col_fun,
    top_annotation = ha,
    cluster_columns = TRUE,
    cluster_rows = TRUE,
    show_row_names = FALSE,
    show_column_names = show_labels,
    column_labels = sample_labels,
    column_names_rot = 45,
    heatmap_legend_param = list(
      title = "Beta-value",
      title_gp = grid::gpar(
        fontsize = 12,
        fontface = "bold"
      ),
      labels_gp = grid::gpar(
        fontsize = 10
      ),
      direction = "horizontal",
      legend_width = grid::unit(
        5,
        "cm"
      )
    )
  )
}


# -------------------------------------------------------------------------
# Colour palettes
# -------------------------------------------------------------------------

make_brewer_palette <- function(
  f,
  palette = "Set2"
) {
  f <- factor(f)
  n <- nlevels(f)

  if (n == 0) {
    return(
      stats::setNames(
        character(),
        character()
      )
    )
  }

  max_n <- RColorBrewer::brewer.pal.info[
    palette,
    "maxcolors"
  ]

  if (is.na(max_n)) {
    stop(
      "Unknown RColorBrewer palette: ",
      palette
    )
  }

  if (n <= max_n) {
    cols <- RColorBrewer::brewer.pal(
      max(3, n),
      palette
    )[seq_len(n)]
  } else {
    cols <- grDevices::colorRampPalette(
      RColorBrewer::brewer.pal(
        max_n,
        palette
      )
    )(n)
  }

  stats::setNames(
    cols,
    levels(f)
  )
}


# -------------------------------------------------------------------------
# Kabuki-specific helpers
# -------------------------------------------------------------------------

beta_to_m <- function(
  beta_matrix,
  eps = 1e-6
) {
  beta <- pmin(
    pmax(
      beta_matrix,
      eps
    ),
    1 - eps
  )
  log2(
    beta / (1 - beta)
  )
}
