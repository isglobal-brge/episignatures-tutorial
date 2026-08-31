# Preprocessing and Quality Control {#preprocessing-qc}

The array workflows use the same main preprocessing steps before DMP analysis or classification.

## Read IDAT files


``` r
RGset <- minfi::read.metharray.exp(base = path_idat)
detP <- minfi::detectionP(RGset)
```

## Sample-level detection P values

Samples with high average detection P values are removed before normalisation.


``` r
sample_detP <- colMeans(detP)
RGset <- RGset[, sample_detP < 0.05]
```

## Attach phenotype data


``` r
colData(RGset) <- data.frame(
  geo_accession = sub("_.*", "", colnames(RGset)),
  idat_name = colnames(RGset)
) %>%
  dplyr::left_join(pheno, by = "geo_accession") %>%
  `rownames<-`(.$geo_accession) %>%
  S4Vectors::DataFrame()
```

## Sex prediction

Methylation-predicted sex provides a sample-level QC check.


``` r
MSet <- minfi::preprocessNoob(RGset)
MSet <- minfi::mapToGenome(MSet)

predSex <- as.data.frame(minfi::getSex(MSet)) %>%
  tibble::rownames_to_column("geo_accession") %>%
  dplyr::mutate(
    predSex = dplyr::case_when(
      predictedSex == "M" ~ "Male",
      predictedSex == "F" ~ "Female",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::select(geo_accession, predSex)
```

## Normalisation and probe filtering

The Williams discovery workflow uses functional normalisation. The Kabuki preprocessing scripts use the normalisation specified for each dataset.


``` r
GRset <- minfi::preprocessFunnorm(RGset, sex = RGset$predSex)

GRset <- minfi::dropLociWithSnps(GRset, maf = 0.01)
GRset <- maxprobes::dropXreactiveLoci(GRset)

detP_flt <- detP[rownames(GRset), GRset$idat_name]
keep <- rowSums(detP_flt < 0.01) == ncol(GRset)
GRset <- GRset[keep, ]
```

The shared helper can perform these steps using functional, noob, or quantile normalisation:


``` r
GRset <- read_idat_minfi(
  path_idat = path_idat,
  pheno = pheno,
  estimate_cell_counts = TRUE,
  dataset_name = geo_ID,
  process_meth = "funnorm"
)
```

## Blood-cell composition

For the Williams DMP model, immune-cell proportions are estimated with `FlowSorted.Blood.EPIC` and added as covariates [@salas2018blood].


``` r
library(FlowSorted.Blood.EPIC)

cell_estimates <- estimateCellCounts2(
  RGset,
  compositeCellType = "Blood",
  processMethod = "preprocessNoob",
  probeSelect = "IDOL",
  cellTypes = c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu")
)
```

## PCA for technical structure and outlier selection

The Williams workflow performs PCA using the 10,000 most variable autosomal CpGs among controls. PC1 and PC2 are then used to flag unusual samples within case/control groups.


``` r
annots <- array_annots(GRset)
rowData(GRset) <- annots[rownames(GRset), ]

GRset_noXY <- GRset[!rowData(GRset)$chr %in% c("chrX", "chrY"), ]

variance_betas <- apply(
  minfi::getM(GRset_noXY[, GRset_noXY$Case_Cont == "Control"]),
  1,
  var
)

top_var <- sort(variance_betas, decreasing = TRUE)[1:10000]

pca_res <- prcomp(
  t(minfi::getBeta(GRset_noXY[names(top_var), ])),
  scale. = TRUE
)

pca_df <- as.data.frame(pca_res$x[, 1:2]) %>%
  tibble::rownames_to_column("geo_accession") %>%
  dplyr::left_join(as.data.frame(colData(GRset_noXY)), by = "geo_accession")

outliers_df <- detect_pca_outliers(pca_df, conf_level = 0.95)
```

Samples flagged as PCA outliers and the additional randomly selected hold-outs are excluded from Williams DMP discovery and feature selection.
