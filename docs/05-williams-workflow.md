# Williams syndrome {#williams}

We use GSE119778 for discovery and internal validation [@kimura2020williams]. GSE66552 provides an external cohort of individuals with Williams syndrome, typically developing controls and individuals with the reciprocal 7q11.23 duplication (Dup7) [@strong2015williams].

Start with the processed objects and the cell estimates from Chapter 4. We match the cell estimates by GEO accession before fitting the model.


``` r
source("scripts/functions_TutorialEpis.R")
project_root <- Sys.getenv("EPI_ROOT", unset = "datasets")
set.seed(123)

geo_ID <- "GSE119778"
path_save <- file.path(project_root, "Williams", geo_ID, "")
path_figures <- file.path(path_save, "Figures", "")
tables <- file.path(path_save, "Tables")
dir.create(path_figures, recursive = TRUE, showWarnings = FALSE)
GRset <- readRDS(file.path(path_save, "GRset_GSE119778.rds"))
external <- readRDS(file.path(project_root, "Williams", "GSE66552", "GRset_GSE66552.rds"))
cells <- read_csv(file.path(tables, "CellCounts_GSE119778.csv"), show_col_types = FALSE)
ids <- sample_info(GRset)$geo_accession
stopifnot(
  !anyDuplicated(cells$geo_accession), all(ids %in% cells$geo_accession),
  all(c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu") %in% names(cells))
)
for (nm in c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu")) {
  colData(GRset)[[nm]] <- cells[[nm]][match(ids, cells$geo_accession)]
}
GRset$Slide <- str_split(GRset$idat_name, "_") %>%
  purrr::map_chr(~ .[2]) %>%
  as.factor()
GRset$Array <- str_split(GRset$idat_name, "_") %>%
  purrr::map_chr(~ .[3]) %>%
  as.factor()
GRset$Case_Cont <- factor(GRset$Case_Cont, levels = c("Control", "Case"))
```

## Inspect slide, array position and diagnosis

We rank autosomal CpGs by M-value variance across GSE119778. The three plots show the same PCA, with common axis limits. Compare the separation by diagnosis with the patterns by slide and array position.


``` r
annots <- minfi::getAnnotation(GRset)
stopifnot(identical(rownames(annots), rownames(GRset)))
auto <- !annots$chr %in% c("chrX", "chrY")
m_values <- beta_to_m(getBeta(GRset[auto, ]))
variance_betas <- apply(m_values, 1, var)
top_var <- head(sort(variance_betas, decreasing = TRUE), 10000)
pca_res <- prcomp(t(m_values[names(top_var), ]), scale. = TRUE, center = TRUE)

var_explained <- round(((pca_res$sdev**2) * 100) / (sum(pca_res$sdev**2)), 2)

pca_df <- as.data.frame(pca_res$x) %>%
  dplyr::select(PC1, PC2) %>%
  rownames_to_column(var = "geo_accession") %>%
  dplyr::left_join(as.data.frame(colData(GRset)), by = "geo_accession")

plt <- lapply(c("Slide", "Array", "Case_Cont"), function(col_var) {
  message(paste0("Plotting PCA - ", col_var))
  plt <- ggplot(data = pca_df, mapping = aes(x = PC1, y = PC2)) +
    stat_ellipse(mapping = aes(col = .data[[col_var]]), level = 0.95, alpha = 0.5, linewidth = 0.8, lty = 1, show.legend = FALSE) +
    geom_point(mapping = aes(col = .data[[col_var]], shape = Sex), size = 2.5, alpha = 0.8) +
    ggrepel::geom_text_repel(mapping = aes(label = geo_accession), size = 2, max.overlaps = 2) +
    labs(
      title = NULL,
      x = paste0("PC1 (", var_explained[1], "% var)"),
      y = paste0("PC2 (", var_explained[2], "% var)")
    ) +
    theme_classic() +
    scale_colour_manual(values = setNames(pals::isol(length(unique(pca_df[[col_var]]))), levels(pca_df[[col_var]]))) +
    theme(
      legend.position = "right",
      axis.text = element_text(size = 13),
      axis.title = element_text(size = 15, face = "bold"),
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 12, face = "bold"),
      plot.title = element_text(size = 17, face = "bold", hjust = 0.5)
    ) +
    guides(
      col = guide_legend(order = 1),
      shape = guide_legend(order = 2)
    )
  return(plt)
})

# Extract the coordinates of the first layer (stat_ellipse) in each plot.
ellipse_data <- lapply(plt, function(p) ggplot_build(p)$data[[1]])

# Compute shared limits from the sample scores and ellipse coordinates.
x_lim <- range(
  pca_df$PC1,
  unlist(lapply(ellipse_data, function(d) d$x)),
  finite = TRUE
)
y_lim <- range(
  pca_df$PC2,
  unlist(lapply(ellipse_data, function(d) d$y)),
  finite = TRUE
)

plt <- lapply(plt, function(p) {
  p + coord_cartesian(xlim = x_lim, ylim = y_lim)
})

# Equal widths for the plotting panels, with a legend for each plot.
pca_panel <- patchwork::wrap_plots(
  plt,
  nrow = 1,
  widths = c(1, 1, 1),
  axis_titles = "collect"
)

ggsave(
  paste0(path_figures, "PCA_", geo_ID, "_Rev1", ".png"),
  plot = pca_panel,
  width = 16, height = 5, bg = "white"
)
rm(m_values)
```

## Set aside the internal validation samples

Within each group, flag samples whose squared Mahalanobis distance in PC1 and PC2 exceeds the 95th percentile of a chi-squared distribution with two degrees of freedom. Hold these out along with five randomly selected samples per group. The chapter used 28 cases and 25 controls for discovery and 6 cases and 9 controls for validation.

Keep both original split files in `Tables/` to reproduce that partition. If neither exists, the code saves a new split. A different split can change the CpG counts and classifier scores.


``` r
out_file <- file.path(tables, "PCA_outliers_GSE119778.xlsx")
val_file <- file.path(tables, "KeepOut_Validation_GSE119778.xlsx")
if (file.exists(out_file) != file.exists(val_file)) stop("Supply both split files or neither.")
if (!file.exists(val_file)) {
  flagged <- detect_pca_outliers(pca_df)
  random <- flagged %>%
    dplyr::filter(!outside) %>%
    dplyr::group_by(Case_Cont) %>%
    dplyr::slice_sample(n = 5) %>%
    dplyr::ungroup()
  keep <- c("geo_accession", "Case_Cont", "D2", "outside")
  openxlsx::write.xlsx(flagged[flagged$outside, keep], out_file)
  openxlsx::write.xlsx(random[, keep], val_file)
}
held <- c(
  readxl::read_excel(out_file)$geo_accession,
  readxl::read_excel(val_file)$geo_accession
)
stopifnot(!anyDuplicated(held), all(held %in% ids))
print(table(GRset$Case_Cont, held_out = ids %in% held))
GRset_Discovery <- GRset[auto, !ids %in% held]
internal <- GRset[, ids %in% held]
```

## Estimate differential methylation

Fit the case–control contrast on clipped M-values with sex and six blood-cell fractions as covariates [@ritchie2015limma]. Report the unadjusted difference in mean β-values alongside the moderated test. Positive Δβ indicates higher methylation in cases.


``` r
design <- model.matrix(
  ~ Case_Cont + Sex + CD8T + CD4T + NK + Bcell + Mono + Neu,
  data = sample_info(GRset_Discovery)
)
stopifnot(nrow(design) == ncol(GRset_Discovery))
b <- getBeta(GRset_Discovery)
is_case <- GRset_Discovery$Case_Cont == "Case"
fit <- limma::eBayes(limma::lmFit(beta_to_m(b), design))
tt <- limma::topTable(fit, coef = "Case_ContCase", number = Inf, adjust.method = "BH")
deltaBeta <- tibble(
  id = rownames(b),
  deltaBeta = rowMeans(b[, is_case]) - rowMeans(b[, !is_case])
)
tt_annot <- tt %>%
  rownames_to_column(var = "id") %>%
  dplyr::left_join(deltaBeta, by = "id") %>%
  dplyr::select(id, P.Value, adj.P.Val, deltaBeta) %>%
  dplyr::left_join(as.data.frame(annots) %>% dplyr::select(Name, chr, pos, Relation_to_Island, UCSC_RefGene_Name), by = c("id" = "Name"))

tt_annot %>%
  openxlsx::write.xlsx(., file = paste0(path_save, "Tables/DMPs_limma_", geo_ID, ".xlsx"), rowNames = FALSE)
rm(b, fit)
```

## Plot the discovery results

The dashed lines mark the thresholds for the adjusted P value and the absolute difference in mean methylation.


``` r
thresholds_DMPs <- list(
  "adj.P.Val" = 0.01,
  "deltaBeta" = 0.1
)

plt_volcano <- tt_annot %>%
  dplyr::mutate(
    "logP" = -log10(adj.P.Val),
    "sign" = factor(case_when(
      adj.P.Val < thresholds_DMPs[["adj.P.Val"]] & deltaBeta > thresholds_DMPs[["deltaBeta"]] ~ "HyperM",
      adj.P.Val < thresholds_DMPs[["adj.P.Val"]] & deltaBeta < -thresholds_DMPs[["deltaBeta"]] ~ "HypoM",
      TRUE ~ "NS"
    ), levels = c("HypoM", "NS", "HyperM"))
  ) %>%
  ggplot(
    data = ., aes(x = deltaBeta, y = logP, col = sign)
  ) +
  geom_point(alpha = 0.2, size = 2) +
  geom_vline(xintercept = c(-thresholds_DMPs[["deltaBeta"]], thresholds_DMPs[["deltaBeta"]]), lty = 2, col = "gray") +
  geom_hline(yintercept = -log10(thresholds_DMPs[["adj.P.Val"]]), lty = 2, col = "gray") +
  scale_color_manual(values = c("NS" = "gray", "HyperM" = "#c01313", "HypoM" = "#3939e0")) +
  labs(title = "", x = "DeltaBeta (Case - Control)", y = "-log10(adjusted P value)", col = "") +
  plot_custom_theme() +
  guides(
    colour = guide_legend(title.hjust = 0.5, override.aes = list(size = 3, alpha = 0.4))
  )
ggsave(filename = paste0(path_figures, "Volcano_plt", geo_ID, ".png"), plot = plt_volcano, width = 5, height = 5, bg = "white")
```

## Select the CpG panel

Rank sites with FDR below 0.01 and |Δβ| above 0.10 by −log₁₀(adjusted P) × |Δβ|. The correlation filter takes a CpG-by-CpG matrix. Among the remaining sites, keep those with an individual AUROC strictly above the median. Ties at the median explain why fewer than half can remain.

In the chapter, 763 of the top 1,000 sites passed correlation filtering and 378 passed the AUROC filter. One site (`cg18029321`) was unavailable in GSE66552, leaving 377 shared CpGs. Only probe availability is checked in the external data at this stage.


``` r
tt_flt <- tt_annot %>%
  dplyr::filter(adj.P.Val < thresholds_DMPs[["adj.P.Val"]], abs(deltaBeta) > thresholds_DMPs[["deltaBeta"]]) %>%
  dplyr::mutate(
    "Pval_deltaBeta" = -log10(adj.P.Val) * abs(deltaBeta)
  ) %>%
  dplyr::arrange(dplyr::desc(Pval_deltaBeta)) %>%
  dplyr::slice_head(n = 1000)

beta_values <- getBeta(GRset_Discovery[tt_flt$id, ])

cpg_cor <- cor(t(beta_values), method = "spearman")
rm_CpG <- caret::findCorrelation(
  cpg_cor,
  cutoff = 0.9,
  verbose = FALSE,
  names = TRUE
)

# Rank the remaining sites by AUROC.
var_Imp <- caret::filterVarImp(
  x = as.data.frame(t(beta_values[!rownames(beta_values) %in% rm_CpG, ])),
  y = GRset_Discovery$Case_Cont,
  nonpara = TRUE
) %>%
  rownames_to_column(var = "id") %>%
  dplyr::arrange(dplyr::desc(Case)) %>%
  dplyr::filter(
    Case > quantile(Case, 0.5)
  ) %>%
  dplyr::select(id, Case) %>%
  dplyr::rename("Importance" = "Case")

tt_flt_Imp <- tt_flt %>%
  dplyr::left_join(var_Imp, by = "id") %>%
  dplyr::filter(!is.na(Importance))
tt_flt_Imp$shared <- tt_flt_Imp$id %in% rownames(external)
openxlsx::write.xlsx(tt_flt_Imp, file.path(tables, "Selected_before_matching.xlsx"))
panel <- dplyr::filter(tt_flt_Imp, shared)
openxlsx::write.xlsx(panel, file.path(tables, "EpisignatureCpGs_GSE119778.xlsx"))
print(c(
  ranked = nrow(tt_flt), decorrelated = nrow(beta_values) - length(rm_CpG),
  selected = nrow(tt_flt_Imp), shared = nrow(panel)
))
cpg <- panel$id
stopifnot(length(cpg) > 1, !anyDuplicated(cpg))
```

## Project the validation samples

Fit the PCA to discovery M-values, then project the held-out and external profiles onto the same axes. The suffixes D, V and E identify discovery, internal validation and external validation. Dup7 is shown separately from the external controls.


``` r
col_pal <- c(
  "Control_D" = "#1f77b4", # Blue shade for discovery controls
  "Williams_D" = "#d62728", # Red shade for discovery cases
  "Control_V" = "#aec7e8", # Lighter blue for validation controls
  "Williams_V" = "#ff9896", # Lighter red for validation cases
  "Control_E" = "#7f7f7f", # Gray for external controls
  "Williams_E" = "#bcbd22", # Yellow-green for external cases
  "Dup7_E" = "#2ca02c" # Green for Dup7
)
shape_pal <- c(
  "GSE66552" = 21,
  "GSE119778" = 22
)
groups <- list(D = GRset_Discovery[cpg, ], V = internal[cpg, ], E = external[cpg, ])
x <- lapply(groups, function(g) t(getBeta(g)))
meta <- purrr::imap_dfr(groups, function(g, split) {
  d <- sample_info(g)
  label <- if (split == "E") {
    recode_diagnosis <- c("WS" = "Williams", "TD control" = "Control", "Dup7" = "Dup7")
    unname(recode_diagnosis[as.character(d$Diagnosis)])
  } else {
    ifelse(d$Case_Cont == "Case", "Williams", "Control")
  }
  stopifnot(!anyNA(label))
  tibble(
    geo_accession = d$geo_accession, split = split,
    Status = paste(label, split, sep = "_"),
    dataset_id = if (split == "E") "GSE66552" else "GSE119778"
  )
})
meta$Status <- factor(meta$Status, levels = names(col_pal))
all_beta <- do.call(rbind, unname(x))
stopifnot(
  identical(rownames(all_beta), meta$geo_accession),
  !anyDuplicated(meta$geo_accession), !anyNA(meta$Status), all(is.finite(all_beta))
)
pc <- prcomp(beta_to_m(x$D), center = TRUE, scale. = TRUE)
scores <- predict(pc, newdata = beta_to_m(all_beta))
pct <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 2)
p <- ggplot(dplyr::bind_cols(meta, as.data.frame(scores[, 1:2])), aes(PC1, PC2)) +
  geom_point(aes(fill = Status, shape = dataset_id), size = 2.5) +
  scale_fill_manual(values = col_pal, guide = guide_legend(override.aes = list(shape = 21))) +
  scale_shape_manual(values = shape_pal) +
  plot_custom_theme() +
  labs(
    x = sprintf("PC1 (%.2f%%)", pct[1]), y = sprintf("PC2 (%.2f%%)", pct[2]),
    fill = "Condition", shape = "Dataset"
  )
ggsave(file.path(path_figures, "Projection.png"), p, width = 7, height = 5)
```

## Train the eight classifiers

Fit each algorithm twice, once on β-values and once on M-values. Five-fold cross-validation repeated ten times selects the tuning parameters by AUROC [@kuhn2008caret]. The CpG panel is fixed during tuning. We assess predictions on the two validation sets separately.

To reuse the fitted models in a later session, read the saved RDS file after restoring the same split and panel.


``` r
trainers <- list(
  elastic_net = elastic_net_training_f, gbm = gbm_training_f,
  knn = knn_training_f, nnet = nnet_training_f, pls = pls_training_f,
  rf = ranger_training_f, svm = svm_training_f, xgb = xgb_training_f
)
mods <- list()
set.seed(123)
for (assay_name in c("Beta", "M")) {
  for (algorithm in names(trainers)) {
    model <- trainers[[algorithm]](groups$D, repeats = 10, number = 5,
      beta_M = assay_name)
    model$algorithm_name <- algorithm
    model$beta_M <- assay_name
    mods[[paste(algorithm, assay_name, sep = "_")]] <- model
  }
}
saveRDS(mods, file.path(path_save, "NEW_classification_models_GSE119778.rds"))
```

## Compare predictions across cohorts

Read across the panels to see which algorithms assign a high Williams score to a Dup7 sample. The spreadsheet separates predictions from the counts above and below the 0.5 threshold. The heatmap uses the β-value SVM for its score annotation.


``` r
predictions_df <- purrr::map_dfr(mods, function(model) {
  x_new <- if (model$beta_M == "M") beta_to_m(all_beta) else all_beta
  stopifnot(identical(colnames(x_new), model$coefnames))
  prob <- predict(model, newdata = as.data.frame(x_new), type = "prob")
  stopifnot("Case" %in% names(prob), all(is.finite(prob$Case)))
  dplyr::mutate(meta,
    Case = prob$Case, Algorithm = paste0(model$algorithm_name, "_training_f"),
    beta_M = model$beta_M, positive = Case >= 0.5
  )
})
counts <- predictions_df %>%
  dplyr::filter(split != "D") %>%
  dplyr::count(Algorithm, beta_M, Status, positive, name = "profiles")
openxlsx::write.xlsx(
  list(Predictions = predictions_df, Validation = counts),
  file.path(tables, "Classification_predictions_GSE119778.xlsx")
)
plt_svm <- predictions_df %>%
  dplyr::mutate(
    Algorithm = paste0(sub("_training_f", "_", Algorithm), beta_M),
    Algorithm = factor(Algorithm, levels = unique(Algorithm))
  ) %>%
  ggplot(aes(x = Status, y = Case)) +
  geom_vline(xintercept = seq_along(col_pal), color = "gray", linewidth = 0.5, alpha = 0.75) +
  geom_hline(yintercept = c(0, 0.25, 0.5, 0.75, 1), linetype = "dashed", color = "gray", linewidth = 0.3, alpha = 0.75) +
  ggbeeswarm::geom_beeswarm(aes(shape = dataset_id, fill = Status), col = "black", size = 2, corral = "wrap", corral.width = 0.5, alpha = 0.75) +
  labs(x = "Condition", y = "Probability score", shape = "Dataset", fill = "Condition") +
  scale_fill_manual(values = col_pal) +
  scale_shape_manual(values = shape_pal) +
  plot_custom_theme() +
  theme(
    legend.position = "top",
    axis.text.x = element_blank()
  ) +
  guides(
    fill = guide_legend(nrow = 1, title.position = "top", title.hjust = 0.5, title.vjust = 0.5, override.aes = list(fill = col_pal[levels(predictions_df$Status)], colour = col_pal[levels(predictions_df$Status)])),
    shape = guide_legend(nrow = 1, title.position = "top", title.hjust = 0.5, title.vjust = 0.5)
  ) +
  facet_wrap(~Algorithm, nrow = 2)

ggsave(paste0(path_save, "Figures/ClassificationModel_predictions_", "Episignature", "_Rev1", ".png"), plt_svm, width = 12, height = 6, bg = "white")
svm_scores <- dplyr::filter(predictions_df, Algorithm == "svm_training_f", beta_M == "Beta")
save_heatmap(all_beta, svm_scores, col_pal, file.path(path_figures, "Williams_heatmap.png"))
writeLines(capture.output(sessionInfo()), file.path(tables, "sessionInfo.txt"))
```
