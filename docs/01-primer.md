# Primer for New Readers {#primer}

This tutorial is a practical companion to the chapter on DNA methylation episignatures in rare disorders. It uses public datasets to illustrate two complementary workflows:

1. **Williams syndrome**: de novo episignature discovery, feature selection, classifier training, and validation.
2. **Kabuki syndrome**: evaluation of an established episignature across independent array and long-read methylation datasets.

## Core concepts

An **episignature** is a reproducible, disease-associated DNA methylation pattern represented by a set of CpG sites whose combined profile can distinguish affected individuals from appropriate reference samples [@arefeshghi2020episignatures].

A **differentially methylated position (DMP)** is a CpG showing a statistically supported methylation difference between groups. DMP discovery and episignature construction are related but distinct steps: the DMP list is usually reduced to a smaller set of informative features before classification.

A **classifier score** is the numerical output of a trained model. In this tutorial, scores near 1 are more case-like and scores near 0 are more control-like. These scores are model outputs and should not be interpreted as calibrated clinical probabilities without appropriate validation.

## Beta-values and M-values

Illumina methylation arrays measure methylation at predefined CpG sites. Two representations are used:

- **Beta-values** range from 0 to 1 and are convenient for visualisation and interpretation.
- **M-values** are a logit transformation of beta-values and are used for differential methylation modelling [@du2010comparison].

## Discovery and testing

The Williams workflow follows the complete discovery sequence:

1. preprocess methylation-array data;
2. perform quality control;
3. define discovery and validation samples;
4. identify DMPs;
5. select a reduced CpG panel;
6. train classifiers using discovery samples only;
7. evaluate held-out and independent samples.

The Kabuki workflow starts from a published CpG panel and tests whether the established methylation signal is reproduced across datasets and measurement technologies.

Feature selection, hyperparameter tuning, and model fitting must be performed without using validation samples to avoid data leakage [@ambroise2002selection].
