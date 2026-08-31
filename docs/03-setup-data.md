# Setup and Data Organization {#setup-data}

## Folder structure

Use one folder per disorder and dataset, with separate folders for raw data, tables, and figures.

```text
Williams/
  GSE119778/
    IDATs/
    Tables/
    Figures/
  GSE66552/
    IDATs/
    Tables/
    Figures/

Kabuki/
  GSE97362/
  GSE116300/
  GSE218186/
  PMID41225292/
```

## Required packages

Install the required Bioconductor and CRAN packages once before running the tutorial.


``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "GEOquery", "minfi", "limma", "FlowSorted.Blood.EPIC",
  "ComplexHeatmap", "S4Vectors", "SummarizedExperiment",
  "Biobase", "maxprobes"
))

install.packages(c(
  "tidyverse", "caret", "doParallel", "e1071", "glmnet",
  "ranger", "kknn", "pls", "klaR", "gbm", "xgboost",
  "nnet", "data.table", "ggrepel", "ggpubr", "ggbeeswarm",
  "pals", "readxl", "openxlsx", "RColorBrewer", "patchwork",
  "pROC", "bookdown"
))
```

## Load packages and functions


``` r
library(GEOquery)
library(minfi)
library(tidyverse)
library(limma)
library(caret)
library(readxl)
library(openxlsx)

source("scripts/functions_TutorialEpis.R")
```

## Define paths

The analysis scripts use dataset-specific directories. Adapt `project_root` to the local installation.


``` r
project_root <- "path/to/project"

geo_ID <- "GSE119778"
path_save <- file.path(project_root, "Williams", geo_ID)
path_idat <- file.path(path_save, "IDATs")
path_figures <- file.path(path_save, "Figures")

dir.create(file.path(path_save, "Tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(path_figures, recursive = TRUE, showWarnings = FALSE)
```

## Retrieve GEO phenotype data

GEO metadata are retrieved with `GEOquery` and harmonised into the fields required by the analyses.


``` r
gse <- GEOquery::getGEO(
  GEO = "GSE119778",
  destdir = path_idat
)[[1]]

pheno <- Biobase::pData(gse) %>%
  dplyr::mutate(
    Sex = dplyr::case_when(
      `gender:ch1` == "Male" ~ "Male",
      `gender:ch1` == "Female" ~ "Female",
      TRUE ~ NA_character_
    ),
    Diagnosis = `diagnosis:ch1`,
    Case_Cont = dplyr::if_else(Diagnosis == "Control", "Control", "Case")
  ) %>%
  dplyr::select(title, geo_accession, Sex, Diagnosis, Case_Cont)

readr::write_csv(
  pheno,
  file.path(path_save, "pheno_GSE119778.csv")
)
```

The same principle is used for the remaining GEO datasets: preserve the original diagnosis information and create a consistent `Case_Cont` variable for binary analyses.
