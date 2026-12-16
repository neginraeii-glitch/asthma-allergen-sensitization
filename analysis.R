# Allergy challenge: asthma treatment and indoor-allergen sensitization
# Negin Raei - EHESP School of Public Health, MPH Biostatistics
#
# Put this script and the CSV in the same working directory.
# The data are NOT included in this repository (see README).

library(tidyverse)

chipdata <- read.csv2("allergenchipchallenge-data-corrected-final-hdh-sfa.csv")
dim(chipdata) # 4271 x 263
class(chipdata$Der_p_1)
class(chipdata$Treatment_of_athsma)

chipdata <- chipdata %>%
  mutate(
    Gender = factor(Gender, levels = c(0, 1), labels = c("Female", "Male")),
    Chip_Type = factor(Chip_Type, levels = c("ISAC_V1", "ISAC_V2", "ALEX")),
    code = str_trim(as.character(Treatment_of_athsma)),
    level = case_when(
      is.na(code) | code == "9" ~ NA_character_,
      str_detect(code, "[4-8]") ~ "High",
      str_detect(code, "3") ~ "Medium",
      str_detect(code, "[12]") ~ "Low",
      TRUE ~ "None"
    ),
    level = factor(level, levels = c("None", "Low", "Medium", "High")),
    derp1 = factor(if_else(Der_p_1 >= 0.3, "Yes", "No"), levels = c("No", "Yes")),
    feld1 = factor(if_else(Fel_d_1 >= 0.3, "Yes", "No"), levels = c("No", "Yes")),
    either = factor(if_else(Der_p_1 >= 0.3 | Fel_d_1 >= 0.3, "Yes", "No"),
                    levels = c("No", "Yes")),
    pattern = case_when(
      derp1 == "Yes" & feld1 == "Yes" ~ "Both",
      derp1 == "Yes" ~ "Mite only",
      feld1 == "Yes" ~ "Cat only",
      TRUE ~ "Neither"
    ),
    pattern = factor(pattern, levels = c("Neither", "Mite only", "Cat only", "Both"))
  )

study <- chipdata %>%
  filter(!is.na(level)) %>%
  mutate(
    treatment = factor(if_else(level == "None", "No treatment", "Treatment"),
                       levels = c("No treatment", "Treatment")),
    age_group = factor(if_else(Age < 18, "Under 18", "18 and over"),
                       levels = c("Under 18", "18 and over"))
  )

# Descriptive tables
nrow(study)
table(study$level)
round(prop.table(table(study$level)) * 100, 1)
table(study$treatment)
summary(study$Age)
table(study$Gender, study$level)
round(prop.table(table(study$Gender, study$level), margin = 2) * 100, 1)
table(study$Chip_Type, study$level)
round(prop.table(table(study$Chip_Type, study$level), margin = 2) * 100, 1)

# Figures
ggplot(study, aes(x = Age)) +
  geom_histogram(bins = 30, fill = "#5B8DB8", color = "white") +
  labs(title = "Distribution of age", x = "Age (years)", y = "Frequency")

ggplot(study, aes(x = level, y = Age, fill = level)) +
  geom_boxplot() +
  labs(title = "Age by treatment level", x = "Treatment level", y = "Age (years)") +
  theme_minimal()

# Age comparison
by(study$Age, study$level, shapiro.test)
kruskal.test(Age ~ level, data = study)

# Binary outcomes: proportions and association tests
for (v in c("derp1", "feld1", "either")) {
  print(table(study[[v]], study$treatment))
  print(round(prop.table(table(study[[v]], study$treatment), 2) * 100, 1))
  print(chisq.test(study[[v]], study$treatment))
  print(fisher.test(study[[v]], study$treatment))
}

table(study$either, study$level)
round(prop.table(table(study$either, study$level), 2) * 100, 1)
chisq.test(study$either, study$level)
fisher.test(study$either, study$level, simulate.p.value = TRUE)

treated <- study %>% filter(treatment == "Treatment")
fisher.test(treated$either, treated$level)

table(study$pattern, study$treatment)
round(prop.table(table(study$pattern, study$treatment), 2) * 100, 1)
chisq.test(study$pattern, study$treatment)
fisher.test(study$pattern, study$treatment, simulate.p.value = TRUE)

# Continuous IgE: rank-based comparisons
ggplot(study, aes(x = level, y = log10(Fel_d_1 + 1), fill = level)) +
  geom_boxplot() + facet_grid(. ~ Chip_Type) +
  labs(title = "Fel d 1 by treatment level", y = "log10(Fel d 1 + 1)")

ggplot(study, aes(x = level, y = log10(Der_p_1 + 1), fill = level)) +
  geom_boxplot() + facet_grid(. ~ Chip_Type) +
  labs(title = "Der p 1 by treatment level", y = "log10(Der p 1 + 1)")

by(study$Fel_d_1, study$treatment, shapiro.test)
wilcox.test(Fel_d_1 ~ treatment, data = study)
kruskal.test(Fel_d_1 ~ level, data = study)

by(study$Der_p_1, study$treatment, shapiro.test)
wilcox.test(Der_p_1 ~ treatment, data = study)
kruskal.test(Der_p_1 ~ level, data = study)

# Stratification by age and chip type
kids   <- study %>% filter(age_group == "Under 18")
adults <- study %>% filter(age_group == "18 and over")
fisher.test(kids$either, kids$treatment)
fisher.test(adults$either, adults$treatment)

alex  <- study %>% filter(Chip_Type == "ALEX")
isac1 <- study %>% filter(Chip_Type == "ISAC_V1")
isac2 <- study %>% filter(Chip_Type == "ISAC_V2")
fisher.test(alex$either, alex$treatment)
fisher.test(isac1$either, isac1$treatment)
fisher.test(isac2$either, isac2$treatment)

# Count of positive results across 15 shared allergens, excluding mite/cat
shared_allergens <- c("Bet_v_1", "Phl_p_1", "Art_v_1", "Amb_a_1", "Ole_e_1",
                      "Can_f_1", "Equ_c_1", "Alt_a_1", "Asp_f_1", "Ara_h_2",
                      "Gal_d_1", "Bos_d_5", "Bla_g_1", "Mal_d_1", "Pru_p_3")

study <- study %>%
  mutate(n_pos = rowSums(across(all_of(shared_allergens), ~ .x >= 0.3), na.rm = FALSE))

summary(study$n_pos)

ggplot(study, aes(x = treatment, y = n_pos, fill = treatment)) +
  geom_boxplot() +
  labs(title = "Polysensitization by treatment",
       x = "Asthma treatment", y = "Positive allergens (out of 15)")

wilcox.test(n_pos ~ treatment, data = study)
kruskal.test(n_pos ~ level, data = study)
wilcox.test(n_pos ~ treatment, data = kids)
wilcox.test(n_pos ~ treatment, data = adults)

# Gender-specific analyses (define subsets before using them)
men   <- study %>% filter(Gender == "Male")
women <- study %>% filter(Gender == "Female")
wilcox.test(n_pos ~ treatment, data = men)
wilcox.test(n_pos ~ treatment, data = women)

# Adjusted logistic regression; report odds ratios and 95% CIs
model1 <- glm(either ~ treatment + Age + Chip_Type + Gender,
              data = study, family = binomial)
summary(model1)
exp(cbind(OR = coef(model1), confint(model1)))

save(study, file = "study_clean.Rdata")
