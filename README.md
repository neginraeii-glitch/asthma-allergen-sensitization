# Asthma treatment and indoor allergen sensitization

Are patients on asthma treatment more often sensitized to dust mite or cat?

**Author:** Negin Raei, EHESP School of Public Health, MPH Biostatistics
**Supervisor:** Dr. Nolwenn Le Meur

## Main result

Patients on asthma treatment had 2.7 times the odds of being sensitized to dust mite (Der p 1) and/or cat (Fel d 1) allergens (adjusted OR 2.70, 95% CI 2.14 to 3.40), after adjustment for age, chip type and gender. This is an association, not proof of causation.

## Study

- **Design:** cross-sectional analysis of the Allergen Chip Challenge cohort
- **Population:** 1,500 patients with known asthma-treatment status (897 untreated, 603 treated), out of 4,271 with an allergen chip (ISAC V1, ISAC V2, ALEX)
- **Outcome:** sensitized = specific IgE ≥ 0.3 to Der p 1 and/or Fel d 1
- **Model:** multiple logistic regression adjusted for age, chip type and gender

## Files

| File | Contents |
|---|---|
| `analysis.R` | Full R script: data preparation, descriptive tables, tests, stratified analyses and the adjusted model |
| `report.pdf` | Analysis report with all tables, results and interpretation |

## How to run

1. Install R and the `tidyverse` package: `install.packages("tidyverse")`
2. Put `analysis.R` and the data file `allergenchipchallenge-data-corrected-final-hdh-sfa.csv` in the same folder.
3. Set that folder as the working directory and run the script.

## Data availability

The data are **not** included in this repository. They come from the Allergen Chip Challenge (Société Française d'Allergologie and Health Data Hub) and are available on request from the data holders.

## Reference

Allergen Chip Challenge: a nationwide open database. J Allergy Clin Immunol 2026. doi:10.1016/j.jaci.2025.09.017
