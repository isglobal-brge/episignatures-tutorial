# Files and inputs {#repo-map}

Run each script from the directory containing `index.Rmd`. The two analyses share `scripts/functions_TutorialEpis.R` and can be run separately. Set `EPI_ROOT` to the directory containing the Williams and Kabuki folders. The default is `datasets/`.

## Williams syndrome

`scripts/Williams_preprocessing.R` reads GSE119778 IDATs and writes the processed object and cell estimates. Skip this step if you have already saved them. The external GSE66552 object is required before selecting the final shared panel.

```text
Williams/GSE119778/GRset_GSE119778.rds
Williams/GSE119778/Tables/CellCounts_GSE119778.csv
Williams/GSE119778/Tables/PCA_outliers_GSE119778.xlsx
Williams/GSE119778/Tables/KeepOut_Validation_GSE119778.xlsx
Williams/GSE66552/GRset_GSE66552.rds
```

The two Excel files are optional as a pair. Each contains a `geo_accession` column. The discovery object needs `geo_accession`, `idat_name`, `Sex` and `Case_Cont`. The external object uses `Diagnosis` with values `WS`, `TD control` and `Dup7`. Sample names must match the accessions in the metadata.


``` r
source("scripts/Williams_analysis.R")
```

## Kabuki syndrome

The analysis uses a saved caret model with sample accessions in the row names of `trainingData`. Place one copy of each processed object under the appropriate folder. Files may be nested. Avoid keeping duplicate exports in the same directory.

```text
Kabuki/GSE97362/svm_model_GSE97362.rds
Kabuki/GSE97362/GRset_epis_*.rds
Kabuki/GSE116300/GRset_epis_*.rds
Kabuki/GSE218186/GRset_epis_*.rds
Kabuki/PMID41225292/GRset_epis_*.rds
```

Each object supplies β-values, sample identifiers and the fields `Dataset`, `Diagnosis` and `Case_Cont`. Use the GEO accession for each array cohort and `Array`, `ONT_A`, `ONT_WGS` or `PacBio` for the matched study. Preserve the `CHARGE` and `CHD7 variant` diagnosis labels. The files in `data/` supply the panel and the case annotations.


``` r
source("scripts/Kabuki_analysis.R")
```

Each workflow writes tables and figures into its analysis folder (`Williams/GSE119778/` or `Kabuki/`). The Williams models are saved in `NEW_classification_models_GSE119778.rds`.
