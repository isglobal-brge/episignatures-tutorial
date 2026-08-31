---
title: "Episignature Detection: A Practical Tutorial"
subtitle: "From methylation arrays to CpG panels, classifiers, and external validation"
author: "Albert Alegret-García, Alejandro Cáceres, Luis A. Pérez-Jurado, and Juan R. González"
site: bookdown::bookdown_site
documentclass: book
bibliography: references.bib
link-citations: yes
params:
  run_code: false
---

# Preface {-}

This online tutorial accompanies the book chapter on DNA methylation episignatures in rare disorders. It provides practical R workflows using public methylation datasets and is intended for readers who want to follow the main analytical steps from preprocessing to episignature testing.

Two complementary examples are presented:

1. **Williams syndrome:** de novo DMP analysis, CpG feature selection, classifier training, within-dataset validation, and external evaluation using `GSE119778` and `GSE66552`.
2. **Kabuki syndrome:** evaluation of an established episignature across independent array datasets and long-read methylation profiles using `GSE97362`, `GSE116300`, `GSE218186`, and the Hildonen et al. dataset.

The chapters are intended to be followed in order. Code blocks show the essential analysis steps, while the complete scripts and reusable functions are provided in the repository.

This tutorial is intended for research and teaching. Classifier scores and example workflows should not be interpreted as clinically validated diagnostic results.

## Rendering {-}

From the Bookdown directory:


``` r
bookdown::render_book(
  "index.Rmd",
  output_format = "bookdown::bs4_book",
  params = list(run_code = FALSE)
)
```
