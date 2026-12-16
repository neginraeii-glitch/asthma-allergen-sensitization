# Allergy challenge: asthma treatment and indoor-allergen sensitization
# Put this script and the CSV in the same working directory.
library(tidyverse)
datafile <- "allergenchipchallenge-data-corrected-final-hdh-sfa.csv"
# Read with the right separator: semicolon (French Excel, decimal comma) or comma (decimal point)
chipdata <- if (grepl(";", readLines(datafile, n=1, encoding="UTF-8"))) {
 read.csv2(datafile, fileEncoding="UTF-8-BOM")
} else {
 read.csv(datafile, fileEncoding="UTF-8-BOM")
}
stopifnot(all(c("Chip_Type","Age","Gender","Treatment_of_athsma","Der_p_1","Fel_d_1") %in% names(chipdata)))
dim(chipdata) # 4271 x 263
class(chipdata$Der_p_1)
class(chipdata$Treatment_of_athsma)
chipdata <- chipdata %>%
 mutate(
 Gender = factor(Gender, levels=c(0,1), labels=c("Female","Male")),
 Chip_Type = factor(Chip_Type, levels=c("ISAC_V1","ISAC_V2","ALEX")),
 code = str_trim(as.character(Treatment_of_athsma)),
 level = case_when(
 is.na(code) | code=="" | code=="9" ~ NA_character_, # blank or 9 = treatment unknown
 code=="10" ~ "Low", # LTRA +/- low-dose ICS (data dictionary code 10)
 str_detect(code,"[4-8]") ~ "High",
 str_detect(code,"3") ~ "Medium",
 str_detect(code,"[12]") ~ "Low",
 TRUE ~ "None"
 ),
 level = factor(level,levels=c("None","Low","Medium","High")),
 derp1 = factor(if_else(Der_p_1>=0.3,"Yes","No"),levels=c("No","Yes")),
 feld1 = factor(if_else(Fel_d_1>=0.3,"Yes","No"),levels=c("No","Yes")),
 either = factor(if_else(Der_p_1>=0.3 | Fel_d_1>=0.3,"Yes","No"),
 levels=c("No","Yes")),
 pattern = case_when(
 is.na(derp1) | is.na(feld1) ~ NA_character_, # missing IgE stays missing
 derp1=="Yes" & feld1=="Yes" ~ "Both",
 derp1=="Yes" ~ "Mite only",
 feld1=="Yes" ~ "Cat only",
 TRUE ~ "Neither"
 ),
 pattern = factor(pattern,levels=c("Neither","Mite only","Cat only","Both"))
 )
study <- chipdata %>% filter(!is.na(level)) %>%
 mutate(
 treatment=factor(if_else(level=="None","No treatment","Treatment"),
 levels=c("No treatment","Treatment")),
 age_group=factor(if_else(Age<18,"Under 18","18 and over"),
 levels=c("Under 18","18 and over"))
 )
# Descriptive tables
nrow(chipdata) # 4271 patients with an allergen chip
sum(is.na(chipdata$level)) # excluded: treatment unknown (2771)
nrow(study) # 1500 analysed
# Check the poster claim: no missing age, gender, chip or IgE among the 1,500 (all should be 0)
colSums(is.na(study[c("Age","Gender","Chip_Type","Der_p_1","Fel_d_1")]))
table(chipdata$code,useNA="always") # check which raw treatment codes exist
table(study$level)
round(prop.table(table(study$level))*100,1)
table(study$treatment)
summary(study$Age)
table(study$Gender,study$level)
round(prop.table(table(study$Gender,study$level),margin=2)*100,1)
table(study$Chip_Type,study$level)
round(prop.table(table(study$Chip_Type,study$level),margin=2)*100,1)
# Figures
ggplot(study,aes(x=Age)) +
 geom_histogram(bins=30,fill="#5B8DB8",color="white") +
 labs(title="Distribution of age",x="Age (years)",y="Frequency")
ggplot(study,aes(x=level,y=Age,fill=level)) +
 geom_boxplot() + labs(title="Age by treatment level",x="Treatment level",
 y="Age (years)") + theme_minimal()
# Age comparison
by(study$Age,study$level,shapiro.test)
kruskal.test(Age~level,data=study)
# Binary outcomes: proportions and association tests
for (v in c("derp1","feld1","either")) {
 print(table(study[[v]],study$treatment))
 print(round(prop.table(table(study[[v]],study$treatment),2)*100,1))
 print(chisq.test(study[[v]],study$treatment,correct=FALSE)) # no Yates correction: 78.6, 100.3, 118.3 as on the poster
 print(chisq.test(study[[v]],study$treatment,correct=FALSE)$expected) # all expected counts >= 5
 print(fisher.test(study[[v]],study$treatment))
}
table(study$either,study$level)
round(prop.table(table(study$either,study$level),2)*100,1)
chisq.test(study$either,study$level)
fisher.test(study$either,study$level,simulate.p.value=TRUE)
treated <- study %>% filter(treatment=="Treatment")
fisher.test(treated$either,treated$level)
table(study$pattern,study$treatment)
round(prop.table(table(study$pattern,study$treatment),2)*100,1)
chisq.test(study$pattern,study$treatment)
fisher.test(study$pattern,study$treatment,simulate.p.value=TRUE)
# Continuous IgE: rank-based comparisons
ggplot(study,aes(x=level,y=log10(Fel_d_1+1),fill=level)) +
 geom_boxplot() + facet_grid(.~Chip_Type) +
 labs(title="Fel d 1 by treatment level",y="log10(Fel d 1 + 1)")
ggplot(study,aes(x=level,y=log10(Der_p_1+1),fill=level)) +
 geom_boxplot() + facet_grid(.~Chip_Type) +
 labs(title="Der p 1 by treatment level",y="log10(Der p 1 + 1)")
by(study$Fel_d_1,study$treatment,shapiro.test)
wilcox.test(Fel_d_1~treatment,data=study)
kruskal.test(Fel_d_1~level,data=study)
by(study$Der_p_1,study$treatment,shapiro.test)
wilcox.test(Der_p_1~treatment,data=study)
kruskal.test(Der_p_1~level,data=study)
# Stratification by age and chip type
kids <- study %>% filter(age_group=="Under 18")
adults <- study %>% filter(age_group=="18 and over")
fisher.test(kids$either,kids$treatment)
fisher.test(adults$either,adults$treatment)
alex <- study %>% filter(Chip_Type=="ALEX")
isac1 <- study %>% filter(Chip_Type=="ISAC_V1")
isac2 <- study %>% filter(Chip_Type=="ISAC_V2")
fisher.test(alex$either,alex$treatment)
fisher.test(isac1$either,isac1$treatment)
fisher.test(isac2$either,isac2$treatment)
# Count of positive results across 15 shared allergens, excluding mite/cat
shared_allergens <- c("Bet_v_1","Phl_p_1","Art_v_1","Amb_a_1","Ole_e_1",
 "Can_f_1","Equ_c_1","Alt_a_1","Asp_f_1","Ara_h_2","Gal_d_1","Bos_d_5",
 "Bla_g_1","Mal_d_1","Pru_p_3")
study <- study %>% mutate(
 n_pos=rowSums(across(all_of(shared_allergens),~ .x>=0.3),na.rm=FALSE)
)
# recreate the age subsets so they include n_pos
kids <- study %>% filter(age_group=="Under 18")
adults <- study %>% filter(age_group=="18 and over")
summary(study$n_pos)
ggplot(study,aes(x=treatment,y=n_pos,fill=treatment)) +
 geom_boxplot() + labs(title="Polysensitization by treatment",
 x="Asthma treatment",y="Positive allergens (out of 15)")
wilcox.test(n_pos~treatment,data=study)
kruskal.test(n_pos~level,data=study)
wilcox.test(n_pos~treatment,data=kids)
wilcox.test(n_pos~treatment,data=adults)
# Gender-specific analyses (define subsets before using them)
men <- study %>% filter(Gender=="Male")
women <- study %>% filter(Gender=="Female")
wilcox.test(n_pos~treatment,data=men)
wilcox.test(n_pos~treatment,data=women)
# Adjusted logistic regression; report odds ratios and 95% CIs
model1 <- glm(either~treatment+Age+Chip_Type+Gender,
 data=study,family=binomial)
summary(model1)
exp(cbind(OR=coef(model1),confint(model1))) # profile-likelihood 95% CIs
nobs(model1) # should be 1500 (no rows dropped)
table(study$either) # events: 758 sensitized for 5 model terms (EPV about 150)

# ---------------------------------------------------------------
# Poster: Table 1 (previous version), Figure 1, Figure 2 and Figure 3
# ---------------------------------------------------------------
# Table 1: % sensitized with Wilson 95% CIs (one-sample prop.test, correct=FALSE),
# and difference in percentage points with a Wald 95% CI (two-sample prop.test)
for (v in c("derp1","feld1","either")) {
 n <- table(study$treatment[!is.na(study[[v]])]) # patients with a result for this allergen
 x <- table(study[[v]],study$treatment)["Yes",]
 print(v)
 print(round(prop.test(x["No treatment"],n["No treatment"],correct=FALSE)$conf.int*100,1))
 print(round(prop.test(x["Treatment"],n["Treatment"],correct=FALSE)$conf.int*100,1))
 print(round(prop.test(c(x["Treatment"],x["No treatment"]),
 c(n["Treatment"],n["No treatment"]),correct=FALSE)$conf.int*100,1))
}
# Figure 1: forest plot (adjusted OR with profile CI, then crude ORs with Wald CIs overall and by subgroup)
# The poster version adds the n and OR (95% CI) columns as text; the numbers are the same.
crude_or <- function(d,label) {
 m <- glm(either~treatment,data=d,family=binomial)
 or <- exp(cbind(coef(m),confint.default(m)))["treatmentTreatment",]
 data.frame(group=label,n=nrow(d),OR=or[1],low=or[2],high=or[3])
}
adj <- exp(cbind(coef(model1),confint(model1)))["treatmentTreatment",]
forest <- rbind(
 data.frame(group="All patients, adjusted*",n=nrow(study),OR=adj[1],low=adj[2],high=adj[3]),
 crude_or(study,"All patients, crude"),
 crude_or(kids,"Under 18"),
 crude_or(adults,"18 and over"),
 crude_or(isac1,"ISAC V1"),
 crude_or(isac2,"ISAC V2"),
 crude_or(alex,"ALEX")
)
rownames(forest) <- NULL
forest %>% mutate(across(c(OR,low,high),~ round(.x,2)))
forest$group <- factor(forest$group,levels=rev(forest$group))
ggplot(forest,aes(x=OR,y=group,color=group=="All patients, adjusted*")) +
 geom_vline(xintercept=1,linetype="dashed") +
 geom_errorbar(aes(xmin=low,xmax=high),width=0.2) +
 geom_point(size=3) +
 scale_x_log10(breaks=c(1,2,4,8)) +
 scale_color_manual(values=c("#0072B2","#E69F00"),guide="none") +
 labs(title="Odds ratio of sensitization, treated vs untreated",
 x="Odds ratio (log scale)",y="") + theme_minimal()
# Figure 2: sensitization pattern by treatment
pattern_pct <- study %>% count(treatment,pattern) %>%
 group_by(treatment) %>% mutate(pct=round(100*n/sum(n)))
pattern_pct
ggplot(pattern_pct,aes(x=pct,y=treatment,fill=pattern)) +
 geom_col(position=position_stack(reverse=TRUE)) +
 geom_text(aes(label=paste0(pct,"%")),position=position_stack(vjust=0.5,reverse=TRUE)) +
 scale_fill_manual(values=c("Neither"="#6b7280","Mite only"="#E69F00",
 "Cat only"="#56B4E9","Both"="#0072B2")) +
 labs(title="Sensitization pattern by asthma treatment",x="%",y="",fill="") +
 theme_minimal()
# Figure 3: % sensitized with Wilson 95% CIs by treatment, overall and by subgroup
fig3 <- bind_rows(
 study %>% group_by(treatment) %>% summarise(x=sum(derp1=="Yes",na.rm=TRUE),n=sum(!is.na(derp1))) %>% mutate(group="Dust mite (Der p 1)"),
 study %>% group_by(treatment) %>% summarise(x=sum(feld1=="Yes",na.rm=TRUE),n=sum(!is.na(feld1))) %>% mutate(group="Cat (Fel d 1)"),
 study %>% group_by(treatment) %>% summarise(x=sum(either=="Yes",na.rm=TRUE),n=sum(!is.na(either))) %>% mutate(group="Mite or cat"),
 kids %>% group_by(treatment) %>% summarise(x=sum(either=="Yes",na.rm=TRUE),n=sum(!is.na(either))) %>% mutate(group="Under 18"),
 adults %>% group_by(treatment) %>% summarise(x=sum(either=="Yes",na.rm=TRUE),n=sum(!is.na(either))) %>% mutate(group="18 and over"),
 isac1 %>% group_by(treatment) %>% summarise(x=sum(either=="Yes",na.rm=TRUE),n=sum(!is.na(either))) %>% mutate(group="ISAC V1"),
 isac2 %>% group_by(treatment) %>% summarise(x=sum(either=="Yes",na.rm=TRUE),n=sum(!is.na(either))) %>% mutate(group="ISAC V2"),
 alex %>% group_by(treatment) %>% summarise(x=sum(either=="Yes",na.rm=TRUE),n=sum(!is.na(either))) %>% mutate(group="ALEX")
) %>% rowwise() %>%
 mutate(pct=100*x/n,
 low=100*prop.test(x,n,correct=FALSE)$conf.int[1],
 high=100*prop.test(x,n,correct=FALSE)$conf.int[2]) %>% ungroup()
fig3 %>% mutate(across(c(pct,low,high),~ round(.x,1)))
fig3 %>% select(group,treatment,pct) %>% pivot_wider(names_from=treatment,values_from=pct) %>%
 mutate(difference_pp=round(Treatment-`No treatment`,1))
fig3$group <- factor(fig3$group,levels=rev(unique(fig3$group)))
ggplot(fig3,aes(x=pct,y=group,color=treatment)) +
 geom_line(aes(group=group),color="grey80") +
 geom_errorbar(aes(xmin=low,xmax=high),width=0,linewidth=1) +
 geom_point(size=3) +
 scale_color_manual(values=c("#6b7280","#0072B2")) +
 scale_x_continuous(limits=c(0,100)) +
 labs(title="% sensitized by asthma treatment",x="% sensitized (95% CI)",y="",color="") +
 theme_minimal()
save(study,file="study_clean.Rdata")
