# Asthma treatment and indoor allergen sensitization

Are patients on asthma treatment more often sensitized to dust mite or cat?

**Negin Raei** · Supervisor: Dr. Nolwenn Le Meur
EHESP School of Public Health, MPH Biostatistics

This repository holds the R code behind the poster. It is a cross-sectional analysis of the Allergen Chip Challenge cohort, which includes allergen chips (ISAC V1, ISAC V2 and ALEX) from 11 French university hospitals, 2014-2023.

## Main result

Treated patients had **2.7 times the odds** of being sensitized to dust mite (Der p 1) or cat (Fel d 1): adjusted OR 2.70, 95% CI 2.14 to 3.40. The model is adjusted for age, chip type and gender.

| Sensitized to | No treatment (n = 897) | Treatment (n = 603) | Difference |
|---|---|---|---|
| Dust mite (Der p 1) | 24.9% | 46.9% | +22.1 pp |
| Cat (Fel d 1) | 27.6% | 53.2% | +25.6 pp |
| Mite or cat | 39.0% | 67.7% | +28.6 pp |

This is an association, not a causal effect. Treatment reflects asthma severity (confounding by indication), which was not measured.

## Methods in brief

- **Population:** 4,271 patients with an allergen chip. 2,771 were excluded because their asthma treatment was unknown (code 9), which leaves 1,500 analysed: 897 with no treatment and 603 on treatment.
- **Outcome:** sensitized = specific IgE ≥ 0.3 (ISU-E or kUA/L) to Der p 1 and/or Fel d 1.
- **Treatment levels** (from the data dictionary): 0 = none. Codes 1, 2 and 10 = low, 3 = medium, and 4 to 8 = high.
- **Tests:**
  - Pearson χ² without continuity correction, after checking that expected counts are ≥ 5.
  - Fisher's exact test for subgroups.
  - Wilson 95% CIs for proportions.
  - Wilcoxon and Kruskal-Wallis tests for IgE and age, which are not normally distributed (Shapiro-Wilk).
- **Model:** multiple logistic regression, `either ~ treatment + Age + Chip_Type + Gender`. There are 758 events for 5 terms (EPV ≈ 150). The adjusted OR uses a profile-likelihood CI and the crude ORs use Wald CIs.
- **Missing data:** complete cases. The script checks that age, gender, chip type and IgE are complete among the analysed patients.
- **Significance level:** α = 0.05, two-sided.

## How to run

1. Install R (version 4.1 or later) and the tidyverse:
   ```r
   install.packages("tidyverse")
   ```
2. Put `analysis.R` and the data file `allergenchipchallenge-data-corrected-final-hdh-sfa.csv` in the same folder.
3. Run the script:
   ```r
   source("analysis.R")
   ```
   It accepts the CSV with either comma or semicolon separators.

The script prints all tables and tests, draws the figures and saves the analysis dataset as `study_clean.Rdata`.

**Expected output:** 1,500 analysed patients (897 / 603) and 758 sensitized. `nobs(model1)` should be 1500, and the missing-value checks should all be 0.

## Data

The data are **not included** in this repository. They come from the Allergen Chip Challenge open database, provided by the Société Française d'Allergologie and the Health Data Hub. Please get them from that source, under its terms of use.

The results were produced from the full export of the data (4,271 rows × 263 columns). A later export of the file (4,271 × 256) has incomplete allergen values for most patients and does not reproduce these results.

## Files

| File | What it is |
|---|---|
| `analysis.R` | Full analysis: data preparation, descriptive tables, tests, logistic regression, and the numbers for Table 1 and Figures 1 to 3 |
| `README.md` | This page |
| `.gitignore` | Keeps the data file and R output out of the repository |

## References

1. GINA. Global Strategy for Asthma Management and Prevention, 2024.
2. Allergen Chip Challenge: a nationwide open database. J Allergy Clin Immunol 2026. doi:10.1016/j.jaci.2025.09.017
3. Lang TA, Altman DG. SAMPL guidelines for basic statistical reporting, 2013.

## Acknowledgments

Data: Société Française d'Allergologie and Health Data Hub.
