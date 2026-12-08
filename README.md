# Predicting natural RSV neutralizing antibody titers from pre-F IgG across ages and in early infancy

This repository contains the Bayesian mixed-effects Tobit analyses from the manuscript. Model 1 predicts the RSV neutralizing antibody (nAb) titer of a serum sample from its pre-F IgG titer. Model 2 uses a single maternal pre-F IgG measurement at delivery to predict how infant nAb titers decline during the first six months of life.

## Required data

- **Model 1 (overall and age-specific)** uses paired serum pre-F IgG and nAb titers, participant ID, age and cohort. Prepare `training_data.xlsx` from the mother–neonate cohort and the 2021 cross-sectional survey, and `validation_data.xlsx` from the pediatric cohort and the 2024–2025 cross-sectional surveys.
- **Model 2** uses `mother-neonate_data.xlsx` from the mother–neonate cohort. Link each mother’s pre-F IgG titer at delivery to her infant’s longitudinal pre-F IgG and nAb measurements. Include mother and infant IDs, visit and age at sampling.

Place the Excel files beside the R scripts. Individual-level study data are available from the corresponding author upon reasonable request.

## How to run

The analysis uses R 4.4.0 and brms 2.23.0 with a working Stan C++ toolchain. Install the required packages in R:

```r
install.packages(c("brms", "rstan", "posterior", "loo", "readxl", "dplyr", "ggplot2",
                   "ggpubr", "cowplot", "patchwork", "bayesplot", "ragg", "scales"))
```

From the repository root, run any script independently. Figures (TIFF) and tables (CSV) are written to the same directory.

```sh
Rscript --vanilla "Model 1 - Overall model.R"
Rscript --vanilla "Model 1 - Age-specific model.R"
Rscript --vanilla "Model 2.R"
```

Each fit uses four chains. Model 2 also refits the model for each validation fold.

## Scripts and outputs

- `Model 1 - Overall model.R` generates Figures 3, 4 and S2.
- `Model 1 - Age-specific model.R` generates Figures S3–S6.
- `Model 2.R` generates Figures 5, S7 and S8 and the results for Table S3 (`cross-validation.csv`).
