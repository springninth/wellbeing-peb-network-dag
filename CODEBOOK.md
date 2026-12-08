# Data Codebook (`data_wellbeing_peb_clean.csv`)

- **Rows**: 2,930 complete observations (`0` missing values across all 36 columns).
- **Encoding**: UTF-8, comma-separated (`.csv`).
- **Privacy**: Fully de-identified; `ID` is an arbitrary anonymous record identifier.

---

## 1. Demographics (3 Columns)

| Column | Type | Coding / Range | Description |
| --- | --- | --- | --- |
| `ID` | Integer | Anonymous integer | Random anonymous participant identifier (no link to personal or institutional identity). |
| `Gender` | Integer | `1` = Man (`n = 864`, 29.49%); `2` = Woman (`n = 2,066`, 70.51%) | Self-reported gender. |
| `Age` | Integer | `18–40` (`M = 20.32`, `SD = 1.74`) | Age in years. |

---

## 2. Pro-Environmental Behavior Scale — PEBS (19 Columns)

Adapted from Markle (2013) (*Journal of Environmental Psychology*, 36, 17–25). All 19 items are aligned to Markle's 1–5 metric so that **higher values consistently indicate greater pro-environmental engagement**.

> **Important Scoring Verification Note**: The three meat-reduction items (`PEBS_Food1`, `PEBS_Food2`, `PEBS_Food3`) are already aligned to Markle's (2013) positive pro-environmental direction (`1 = No / do not reduce meat consumption`, `5 = Yes / reduced meat consumption`), so no additional reverse-coding is needed when running `Analysis_Code.R`.

| Subscale (Composite Node) | Columns | Item Count | Scoring Metric in File |
| --- | --- | --- | --- |
| **Conservation behavior (`CB`)** | `PEBS_Conservation1` – `PEBS_Conservation7` | 7 items | 1–5 ordinal frequency / energy-saving items (`M = 3.83`, `SD = 0.58`, Range `1–5`). |
| **Environmental citizenship (`EC`)** | `PEBS_Environmental_citizenship1` – `PEBS_Environmental_citizenship6` | 6 items | Mixed binary (`1`/`5`), 3-point (`1`/`3`/`5`), and 5-point (`1–5`) items per Markle (2013) (`M = 2.52`, `SD = 0.62`, Range `1–4.67`). |
| **Sustainable food consumption (`SFC`)** | `PEBS_Food1` – `PEBS_Food3` | 3 items | Binary meat-reduction items (`1 = No`, `5 = Yes`, higher = more sustainable; `M = 2.06`, `SD = 1.32`, Range `1–5`). |
| **Sustainable transportation (`Tra`)** | `PEBS_Transportation1` – `PEBS_Transportation3` | 3 items | 3-point frequency items (`1`/`3`/`5`, higher = more frequent sustainable travel; `M = 3.76`, `SD = 0.81`, Range `1–5`). |

- **Composite scoring**: Subscale scores (`CB`, `EC`, `SFC`, `Tra`) are computed as the arithmetic mean of their respective items.
- **Full-scale ordinal reliability**: Polychoric ordinal α = `0.72`, ordinal ω = `0.78` (computed on all 19 PEBS items).

---

## 3. Mental Health Continuum–Short Form — MHC-SF (14 Columns)

Chinese-validated 14-item MHC-SF (Keyes, 2002; Guo et al., 2015). All items are rated on a 6-point frequency scale over the past month (`0 = Never` to `5 = Every day`; higher scores indicate greater well-being).

| Subscale (Composite Node) | Columns | Item Count | Descriptive Summary | Cronbach's α |
| --- | --- | --- | --- | --- |
| **Emotional well-being (`EWB`)** | `Mental_Health_Continuum_EWB1` – `Mental_Health_Continuum_EWB3` | 3 items | `M = 3.15`, `SD = 1.01`, Range `0–5` | `0.87` |
| **Social well-being (`SWB`)** | `Mental_Health_Continuum_SWB1` – `Mental_Health_Continuum_SWB5` | 5 items | `M = 2.74`, `SD = 1.11`, Range `0–5` | `0.85` |
| **Psychological well-being (`PWB`)** | `Mental_Health_Continuum_PWB1` – `Mental_Health_Continuum_PWB6` | 6 items | `M = 3.10`, `SD = 1.11`, Range `0–5` | `0.93` |

- **Total scale Cronbach's α**: `0.94` (14 items).
- **Composite scoring**: Subscale scores (`EWB`, `SWB`, `PWB`) are computed as the arithmetic mean of their respective items.
