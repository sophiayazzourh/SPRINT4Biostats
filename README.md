# SPRINT4Biostats

### Reproducible workflows for preparing and analyzing longitudinal clinical trial data

This repository accompanies the manuscript **“SPRINTing Ahead: Practical Guidance for Readying Public Data for Longitudinal Analyses”** (under review).

Using data from the *Systolic Blood Pressure Intervention Trial* (SPRINT), we illustrate a practical workflow for preparing complex clinical trial data for longitudinal statistical analyses.

The repository covers the main steps of data preparation, from extracting and harmonizing information across multiple source files to reconstructing longitudinal treatment histories and addressing missing data. It also provides illustrations of statistical analyses using the resulting longitudinal dataset.

## Overview

The workflow is organized around four components:

1. **Longitudinal data preparation:** extraction of baseline and follow-up variables, reconstruction of visit histories, harmonization of medication records, and multiple imputation of missing covariates.
2. **LLM-assisted medication harmonization:** an illustration of how a large language model can assist with medication-name standardization and pharmacological classification, alongside an expert-based approach.
3. **Longitudinal analysis using generalized estimating equations (GEE):** an illustration examining associations between treatment exposure histories and systolic blood pressure.
4. **Q-learning:** an illustration of sequential treatment decision-making using alternative reward definitions and regression models.

These components correspond to the methodological workflow and statistical illustrations presented in the accompanying manuscript.

## Repository structure

| File | Description |
|---|---|
| `rmarkdown/01_data_preparation.Rmd` | Data preparation and exploratory analysis |
| `rmarkdown/02_llm_harmonization.Rmd` | LLM-assisted medication harmonization |
| `rmarkdown/03_gee_analysis.Rmd` | Longitudinal analysis using GEE |
| `rmarkdown/04_qlearning.Rmd` | Q-learning illustration |
| `scripts/` | Numbered R scripts supporting data preparation, LLM harmonization, and Q-learning |
| `outputs/` | Locally generated intermediate files and results (excluded from Git) |
| `01_data_preparation.pdf`–`04_qlearning.pdf` | Rendered reports for convenient review on GitHub (add after rendering) |

The R Markdown documents in `rmarkdown/` provide the main entry points for reproducing the analyses, while the `scripts/` directory contains the associated R implementations.

## Data availability

The analyses use data from the SPRINT study, available to eligible researchers through the [NHLBI BioLINCC repository](https://biolincc.nhlbi.nih.gov/).

Individual-level data are not included in this repository. Researchers wishing to reproduce the analyses must obtain access to the SPRINT datasets independently and comply with the applicable data-use requirements.

## Reproducing the analyses

The analyses were implemented in **R**, with R Markdown documents combining executable code, statistical summaries, and visualizations.

To reproduce the workflow:

1. Obtain the required SPRINT datasets from BioLINCC.
2. Download or clone this repository.
3. Configure the local data directory in `rmarkdown/01_data_preparation.Rmd`.
4. Run the longitudinal data preparation workflow.
5. Execute the remaining R Markdown documents to reproduce the medication harmonization and statistical illustrations.

The preparation workflow generates the longitudinal datasets required for the subsequent analyses. Intermediate files and analysis outputs are stored locally in `outputs/` and are not distributed with the repository. Click **Knit** on an R Markdown file in RStudio: its PDF is generated automatically at the repository root. Run from the RStudio project (`SPRINT4Biostats.Rproj`); all analysis paths resolve relative to that root. Alternatively, run `Rscript render_reports.R` from the repository root to render all four reports sequentially. LaTeX is required for PDF rendering.

## Authors and contributions

**Sophia Yazzourh** — Longitudinal data preparation, medication harmonization, LLM-assisted workflow, and Q-learning illustration.

**Janie Coulombe** — GEE analysis and contributions to the medication harmonization and treatment-history reconstruction methodology.

The data preparation workflow also builds upon previous work by **Dany El-Riachi and Janie Coulombe**.

## Citation

If you use this repository, please cite the accompanying manuscript:

*Yazzourh et al. “SPRINTing Ahead: Practical Guidance for Readying Public Data for Longitudinal Analyses.” Manuscript under review.*

Full bibliographic information will be added upon publication.