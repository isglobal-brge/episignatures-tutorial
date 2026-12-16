# Kabuki syndrome {#kabuki}

Here we apply the CpGs published by Aref-Eshghi et al. [@arefeshghi2020episignatures]. The linear SVM was trained on 11 cases and 96 controls from GSE97362 [@butcher2017chargekabuki]. Inverse-frequency weights give cases a relative weight of 96/11 and controls a weight of 1.

Start with the saved caret model and processed methylation profiles. We read the CpG list and sample annotations from the small CSV files distributed with the tutorial. These are extracts of Supplementary Tables 2 and 3. All scores come from the fitted SVM.


``` r
source("scripts/functions_TutorialEpis.R")
project_root <- Sys.getenv("EPI_ROOT", unset = "datasets")
set.seed(123)

path_save <- file.path(project_root, "Kabuki")
tables <- file.path(path_save, "Tables")
figures <- file.path(path_save, "Figures")
dir.create(tables, recursive = TRUE, showWarnings = FALSE)
dir.create(figures, recursive = TRUE, showWarnings = FALSE)
model <- readRDS(file.path(path_save, "GSE97362", "svm_model_GSE97362.rds"))
panel <- read_csv("data/kabuki_panel.csv", show_col_types = FALSE)
annotations <- read_csv("data/kabuki_annotations.csv", show_col_types = FALSE)
stopifnot(nrow(panel) == 153, !anyDuplicated(panel$id),
          !anyDuplicated(annotations$geo_accession))
files <- list.files(path_save, pattern = "^GRset_epis_.*[.]rds$",
                    full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
if (!length(files)) stop("No GRset_epis_*.rds files found under ", path_save)
objects <- lapply(files, readRDS)
```

## Match CpGs and samples

Four of the 153 published sites were unavailable in at least one source. Use the 149 shared sites in the order expected by the SVM. Combining β matrices separately from sample metadata allows for differences in the underlying array annotations.


``` r
cpg <- panel$id[panel$inclusion == "INCLUDED"]
available <- Reduce(intersect, lapply(objects, rownames))
features <- model$coefnames
if (is.null(features)) features <- grep("^cg", names(model$trainingData), value = TRUE)
stopifnot(length(cpg) == 149, all(cpg %in% available), !anyDuplicated(features),
          setequal(features, cpg))
betas <- do.call(rbind, lapply(objects, function(g) {
  x <- t(getBeta(g[features, ]))
  storage.mode(x) <- "double"
  x
}))
meta <- purrr::map_dfr(objects, function(g) {
  d <- sample_info(g)
  tibble(geo_accession = d$geo_accession, Dataset = as.character(d$Dataset),
         Diagnosis = if ("Diagnosis" %in% names(d)) as.character(d$Diagnosis) else NA_character_,
         Case_Cont = as.character(d$Case_Cont))
})
stopifnot(!anyDuplicated(meta$geo_accession), identical(rownames(betas), meta$geo_accession),
          identical(colnames(betas), features), all(is.finite(betas)))
write_csv(tibble(id = features), file.path(tables, "Kabuki_CpGs.csv"))
```

## Identify the training and validation groups

GSE97362 contributes both training and held-out arrays. The other arrays come from GSE116300, GSE218186 and Hildonen et al. [@sobreira2017kabuki; @geoGSE218186; @hildonen2026longread]. P01 and P02 each have a matched array and three long-read profiles. Keep their platform labels for the plots.


``` r
train_ids <- rownames(model$trainingData)
arrays <- c("GSE97362", "GSE116300", "GSE218186", "Array")
lr <- c("ONT_A", "ONT_WGS", "PacBio")
stopifnot(length(train_ids) == 107, all(train_ids %in% meta$geo_accession),
          all(meta$Dataset %in% c(arrays, lr)),
          all(c(arrays, lr) %in% meta$Dataset))
meta <- meta %>% dplyr::left_join(annotations, by = "geo_accession") %>%
  dplyr::mutate(training = geo_accession %in% train_ids,
         is_array = Dataset %in% arrays,
         dataset_id = if_else(Dataset %in% c(lr, "Array"), "Hildonen et al.", Dataset),
         Status = case_when(
           training & Case_Cont == "Case" ~ "Train Kabuki",
           training & Case_Cont == "Control" ~ "Train Control",
           Diagnosis %in% c("CHARGE", "CHD7 variant") ~ "CHARGE",
           !is_array & Case_Cont == "Case" ~ paste0("Kabuki_", Dataset),
           !is_array & Case_Cont == "Control" ~ paste0("Control_", Dataset),
           Case_Cont == "Case" ~ "Validation Kabuki",
           Case_Cont == "Control" ~ "Validation Control"
         ),
         Group = if_else(Status == "Validation Kabuki", Subgroup, Status))
stopifnot(!anyNA(meta$Group), all(meta$Dataset[meta$training] == "GSE97362"),
          sum(meta$Status == "Train Kabuki") == 11,
          sum(meta$Status == "Train Control") == 96,
          setequal(meta$geo_accession[meta$Group == "Train Kabuki"],
                   annotations$geo_accession[annotations$Subgroup == "Train Kabuki"]))
scores <- predict(model, newdata = as.data.frame(betas), type = "prob")
stopifnot("Case" %in% names(scores), all(is.finite(scores$Case)))
predictions_df <- dplyr::mutate(meta, Case = scores$Case, positive = Case >= 0.5)
write_csv(predictions_df, file.path(tables, "SVM_predictions.csv"))
```

## Summarise the array results

Only individuals with a reported pathogenic or likely pathogenic variant in *KMT2D* or *KDM6A* form the positive reference group. The negative group combines validation controls and CHARGE/*CHD7* profiles. For the other three subgroups, report how often the classifier gives a positive result. Their molecular status is uncertain.

The chapter reports 25/27 positives in the confirmed group, 3/21 among VUS carriers, 2/12 among individuals without a reported variant and 0/5 among carriers of variants in other genes. Thirteen confirmed evaluation cases also contributed to the original CpG selection. The overlap table separates those cases from the rest.


``` r
subgroups <- c("Test Kabuki", "Test Kabuki VUS", "Test Kabuki No Var",
               "Test Kabuki Other Genes")
validation <- predictions_df %>% dplyr::filter(is_array, !training)
cases <- dplyr::filter(validation, Status == "Validation Kabuki")
negative <- dplyr::filter(validation, Status %in% c("Validation Control", "CHARGE"))
confirmed <- dplyr::filter(cases, Group == "Test Kabuki")
stopifnot(all(cases$Group %in% subgroups), nrow(cases) == 65,
          nrow(confirmed) == 27, sum(negative$Status == "Validation Control") == 99,
          sum(negative$Status == "CHARGE") == 72)
by_group <- cases %>% dplyr::group_by(Group) %>%
  dplyr::summarise(total = n(), n_positive = sum(positive), n_negative = sum(!positive),
            positive_fraction = mean(positive), .groups = "drop")
overlap <- confirmed %>% dplyr::count(Discovery_overlap, positive)
previous <- cases %>% dplyr::count(Original, positive)
binary <- dplyr::filter(cases, Original %in% c("Epi_Pos", "Epi_Neg"))
agreement <- dplyr::summarise(binary, comparable = n(),
                       concordant = sum(positive == (Original == "Epi_Pos")))
print(by_group)
print(agreement)
```

## Calculate the ROC curve

Use continuous scores for the ROC curve. The threshold of 0.5 applies only to the binary classifications. The chapter reports an AUROC of 0.97 with a 95% DeLong confidence interval of 0.91–1.00.


``` r
test <- dplyr::bind_rows(negative, confirmed)
truth <- as.integer(test$Group == "Test Kabuki")
roc_fit <- pROC::roc(truth, test$Case, levels = c(0, 1), direction = "<", quiet = TRUE)
ci <- as.numeric(pROC::ci.auc(roc_fit, method = "delong", conf.level = 0.95))
metrics <- tibble(
  threshold = 0.5, tp = sum(confirmed$positive), fn = sum(!confirmed$positive),
  tn = sum(!negative$positive), fp = sum(negative$positive),
  sensitivity = tp / (tp + fn), specificity = tn / (tn + fp),
  balanced_accuracy = (sensitivity + specificity) / 2,
  auroc = as.numeric(pROC::auc(roc_fit)), lower = ci[1], upper = ci[3]
)
print(metrics)
openxlsx::write.xlsx(list(Subgroups = by_group, Performance = metrics,
                          Overlap = overlap, Previous = previous, Agreement = agreement),
                     file.path(tables, "Kabuki_validation.xlsx"))
roc_data <- tibble(fpr = 1 - roc_fit$specificities, tpr = roc_fit$sensitivities)
roc_plot <- ggplot(roc_data, aes(fpr, tpr)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey70") +
  geom_path(linewidth = 1) + coord_equal() + plot_custom_theme() +
  annotate("text", x = 0.55, y = 0.15,
           label = sprintf("AUROC %.2f [%.2f, %.2f]", metrics$auroc, ci[1], ci[3])) +
  labs(x = "1 - specificity", y = "Sensitivity")
ggsave(file.path(figures, "Kabuki_ROC.png"), roc_plot, width = 5, height = 5)
```

## Compare methylation profiles and classifier scores

The PCA and heatmap include all platforms. The PCA uses centred β-values without variance scaling. The heatmap uses Euclidean distances and Ward clustering. The score plot separates the four array subgroups and shows the long-read measurements by technology.


``` r
col_pal <- c(
  "Train Control" = "lightblue",
  "Train Kabuki" = "lightcoral",
  "Validation Control" = "dodgerblue",
  "Control_ONT_A" = "cornflowerblue",
  "Control_ONT_WGS" = "royalblue",
  "Control_PacBio" = "mediumblue",
  "Validation Kabuki" = "firebrick",
  "Kabuki_ONT_A" = "orangered",
  "Kabuki_ONT_WGS" = "#7a2607",
  "Kabuki_PacBio" = "darkred",
  "CHARGE" = "forestgreen"
)

shape_pal <- c(
  "GSE97362" = 21,
  "GSE116300" = 22,
  "GSE218186" = 23,
  "Hildonen et al." = 24
)
pc <- prcomp(betas, center = TRUE, scale. = FALSE)
pct <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 2)
pca_df <- dplyr::bind_cols(predictions_df, as.data.frame(pc$x[, 1:2]))
pca_plot <- ggplot(pca_df, aes(PC1, PC2, fill = Status, shape = dataset_id)) +
  geom_point(size = 2.5, colour = "black", alpha = 0.8) +
  scale_fill_manual(values = col_pal, guide = guide_legend(override.aes = list(shape = 21))) +
  scale_shape_manual(values = shape_pal) + plot_custom_theme() +
  labs(x = sprintf("PC1 (%.2f%%)", pct[1]), y = sprintf("PC2 (%.2f%%)", pct[2]),
       fill = "Condition", shape = "Dataset")
order_groups <- c("Train Control", "Validation Control", "Train Kabuki", subgroups,
                  "Control_ONT_A", "Kabuki_ONT_A", "Control_ONT_WGS", "Kabuki_ONT_WGS",
                  "Control_PacBio", "Kabuki_PacBio", "CHARGE")
score_plot <- ggplot(predictions_df, aes(factor(Group, levels = order_groups), Case)) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "grey60") +
  ggbeeswarm::geom_quasirandom(aes(fill = Status, shape = dataset_id),
                              size = 2.5, width = 0.2, alpha = 0.8) +
  scale_fill_manual(values = col_pal) + scale_shape_manual(values = shape_pal) +
  plot_custom_theme() + labs(x = "Group", y = "Probability score") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(figures, "Kabuki_PCA.png"), pca_plot, width = 8, height = 6)
ggsave(file.path(figures, "Kabuki_SVM.png"), score_plot, width = 9, height = 6)
save_heatmap(betas, predictions_df, col_pal, file.path(figures, "Kabuki_heatmap.png"))
```

## Compare the matched measurements

At each CpG, calculate a separate reference mean for training cases and controls. For each remaining profile, average the absolute differences from the corresponding reference across the 149 CpGs. Exclude CHARGE from this comparison.

The black points and bars summarise the CpG means and their standard deviation after restricting the comparison to case scores above 0.75 and control scores below 0.25. Individual points show the Hildonen profiles, including the matched arrays. Follow each symbol across technologies for P01 and P02. These are repeated measurements from two people.


``` r
reference <- sapply(c("Case", "Control"), function(group) {
  take <- meta$training & meta$Case_Cont == group
  colMeans(betas[take, , drop = FALSE])
})
keep <- !meta$training & meta$Status != "CHARGE"
profiles <- predictions_df[keep, ]
stopifnot(all(profiles$Case_Cont %in% colnames(reference)))
delta <- abs(betas[keep, , drop = FALSE] - t(reference[, profiles$Case_Cont, drop = FALSE]))
profiles$mean_diff <- rowMeans(delta)
profiles$high_score <- with(profiles, (Case_Cont == "Case" & Case > 0.75) |
                                      (Case_Cont == "Control" & Case < 0.25))
summary_df <- purrr::map_dfr(c("Control", "Case"), function(group) {
  take <- profiles$Case_Cont == group & profiles$high_score
  per_site <- colMeans(delta[take, , drop = FALSE])
  tibble(Case_Cont = group, mean_diff = mean(per_site), spread = sd(per_site),
         n_profiles = sum(take))
})
matched <- profiles %>% dplyr::filter(dataset_id == "Hildonen et al.") %>%
  dplyr::mutate(Sample = coalesce(str_extract(geo_accession, "P0[12]"), "Other"),
         Status = if_else(Status == "Validation Kabuki", "Kabuki_Array", Status))
write_csv(profiles, file.path(tables, "Profile_deviations.csv"))
write_csv(summary_df, file.path(tables, "Deviation_summary.csv"))
write_csv(matched, file.path(tables, "Hildonen_profiles.csv"))
dev_plot <- ggplot(summary_df, aes(Case_Cont, mean_diff)) +
  geom_errorbar(aes(ymin = mean_diff - spread, ymax = mean_diff + spread), width = 0.2) +
  geom_point(size = 3) +
  geom_jitter(data = matched, aes(fill = Status, shape = Sample),
              width = 0.2, height = 0, size = 2.5) +
  scale_fill_manual(values = c(col_pal, Kabuki_Array = "black"),
                    guide = guide_legend(override.aes = list(shape = 21))) +
  scale_shape_manual(values = c(Other = 21, P01 = 22, P02 = 23)) +
  scale_x_discrete(limits = c("Control", "Case")) +
  labs(x = "Group", y = "Mean absolute beta difference", fill = "Condition") +
  plot_custom_theme()
ggsave(file.path(figures, "Kabuki_deviation.png"), dev_plot, width = 7, height = 5)
ggsave(file.path(figures, "Kabuki_ROC_deviation.png"),
       patchwork::wrap_plots(roc_plot, dev_plot, nrow = 1), width = 12, height = 5)
writeLines(capture.output(sessionInfo()), file.path(tables, "sessionInfo.txt"))
```
