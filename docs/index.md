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

This tutorial accompanies Chapter 19, *DNA Methylation Episignatures in Rare Disorders: From Discovery to Diagnostic Interpretation*.

How do we choose a small panel of CpGs from an array, and how well does that panel travel across cohorts? In the [Williams syndrome example](#williams), we select CpGs in one cohort and evaluate eight classifiers in a second cohort. In the [Kabuki syndrome example](#kabuki), we start with a published panel and compare measurements from arrays, Oxford Nanopore and PacBio.

If your data are already processed, check the [input files](#repo-map) and go straight to the relevant example. Run the code from the project directory. Rendering the book displays the code without loading methylation data or training any models.
