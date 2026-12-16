# Setup and Data Organization {#setup-data}

## Required packages

Install the required Bioconductor and CRAN packages once before running the tutorial.


``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "GEOquery", "minfi", "limma", "FlowSorted.Blood.EPIC",
  "ComplexHeatmap", "S4Vectors", "SummarizedExperiment",
  "Biobase", "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  "IlluminaHumanMethylation450kmanifest"
))

install.packages(c(
  "tidyverse", "caret", "doParallel", "e1071", "glmnet",
  "ranger", "kknn", "pls", "gbm", "xgboost",
  "nnet", "remotes", "ggrepel", "ggbeeswarm",
  "pals", "readxl", "openxlsx", "RColorBrewer", "patchwork",
  "pROC", "bookdown", "bslib", "downlit", "xml2", "circlize", "foreach"
))
remotes::install_github("markgene/maxprobes")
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
Sys.setenv(EPI_ROOT = "path/to/project")
project_root <- Sys.getenv("EPI_ROOT")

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
