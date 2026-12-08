# Reciprocal Links Between Well-Being and Pro-Environmental Behavior: A Network and Directed Acyclic Graph Analysis

[![Data License: CC BY 4.0](https://img.shields.io/badge/Data_License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![Code License: MIT](https://img.shields.io/badge/Code_License-MIT-blue.svg)](LICENSE)

This repository contains the de-identified dataset, variable codebook, and fully deterministic R analysis code accompanying the study:

> **Reciprocal links between well-being and pro-environmental behavior: A network and directed acyclic graph analysis**

---

## Repository Contents

| File | Description |
| --- | --- |
| `data_wellbeing_peb_clean.csv` | De-identified analytic dataset (*N* = 2,930 Chinese university students across 13 universities; 36 columns; 0 missing values). |
| `CODEBOOK.md` | Variable dictionary, item response scales, scoring direction verification, and composite subscale definitions (PEBS-19 & MHC-SF-14). |
| `Analysis_Code.R` | End-to-end deterministic R script reproducing all descriptive statistics, regularized Gaussian graphical modeling (EBICglasso), 4-algorithm community detection (Walktrap, Fast Greedy, Leiden, Louvain), single-core deterministic bootstrap accuracy and case-dropping stability (`CS_EI = 0.750`, `CS_BEI = 0.672`), gender-stratified split-half internal replication, gender Network Comparison Tests (NCT), and 5,000-bootstrap hill-climbing Bayesian DAG + Markov equivalence-class (CPDAG) analyses. |
| `LICENSE` | Dual license: CC BY 4.0 for data & documentation; MIT for R analysis code. |

---

## Quick Start (Reproducing All Analyses)

1. Clone or download this repository and set your R working directory to the repository root:
   ```r
   setwd("path/to/wellbeing-peb-network-dag")
   source("Analysis_Code.R")
   ```
2. Required R packages (`qgraph`, `bootnet`, `mgm`, `ggplot2`, `networktools`, `NetworkComparisonTest`, `bnlearn`, `tidyverse`, `igraph`, `psych`, `gridExtra`, `Hmisc`) are checked and installed automatically at the top of `Analysis_Code.R`.
3. Random seeds (`set.seed(123)`) and single-core bootstrapping (`nCores = 1`) are fixed for bit-for-bit reproducibility across operating systems.

---

## Ethics & Data Privacy

- All data were strictly de-identified prior to release; no participant names, student IDs, university identifiers, IP addresses, or other personal identifiers are stored.
- Ethical approval was obtained from the institutional ethics review board, and informed consent was obtained from all participants in accordance with the 1964 Declaration of Helsinki.

## License

- **Data & documentation** (`data_wellbeing_peb_clean.csv`, `CODEBOOK.md`, `README.md`): [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- **Analysis code** (`Analysis_Code.R`): [MIT License](LICENSE)
