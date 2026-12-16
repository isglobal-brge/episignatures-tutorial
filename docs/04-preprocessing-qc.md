# Preprocessing and Quality Control {#preprocessing-qc}

The array workflows use the same main preprocessing steps before DMP analysis or classification.

The steps below follow the GSE119778 preprocessing script. To run it in one step, use `source("scripts/Williams_preprocessing.R")`. The shared wrapper is an alternative for processing other cohorts.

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

RGset$predSex <- predSex$predSex[match(RGset$geo_accession, predSex$geo_accession)]
table(RGset$Sex, RGset$predSex)
```

## Normalisation and probe filtering

The Williams discovery workflow uses functional normalisation. The Kabuki preprocessing scripts use the normalisation specified for each dataset.


``` r
GRset <- minfi::preprocessFunnorm(RGset, sex = RGset$Sex)

GRset <- minfi::dropLociWithSnps(GRset, maf = 0.01)
GRset <- maxprobes::dropXreactiveLoci(GRset)

detP_flt <- detP[rownames(GRset), GRset$idat_name]
keep <- rowSums(detP_flt < 0.01) == ncol(GRset)
GRset <- GRset[keep, ]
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

saveRDS(GRset, file.path(path_save, "GRset_GSE119778.rds"))
as.data.frame(cell_estimates$prop) %>%
  rownames_to_column("geo_accession") %>%
  dplyr::mutate(geo_accession = sub("_.*", "", geo_accession)) %>%
  write_csv(file.path(path_save, "Tables", "CellCounts_GSE119778.csv"))
```

## Using the shared wrapper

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

The wrapper uses predicted sex for functional normalisation. The GSE119778 script uses the recorded sex after checking concordance. Continue to the [Williams workflow](#williams) for exploratory PCA and selection of the validation samples.
