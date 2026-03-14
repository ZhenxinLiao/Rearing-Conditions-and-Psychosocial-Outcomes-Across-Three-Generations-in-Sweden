
#==============================================================================
# FILENAME: adoption study
# PROJECT: 	phd study1
# PURPOSE:  data analysis for adoption study ( genaration 3)
# AUTHOR:zhenxin liao

# CREATED:	20241025
# UPDATED: 	20260119

# INPUT DATA: 20260119_adoption_fullsib_gen3.txt	,20260117_adoption_halfsib_gen3.txt

# OUTPUT: 	Table3, table F/G, Table C, Table O/P, Figure A/B

# R VERSION: 4.3.1



#==============================================================================
require(psych); 
require(GPArotation); 
require(car); 
require(drgee)
library(haven)
library(survival)
library(gtsummary)
library(dplyr)
library(ggplot2)
library(lubridate)

#1.READ IN FULL SIB DATA 
adopt1 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_adoption_fullsib_gen3.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)

#2.READ IN HALF SIB DATA
adopt1 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_adoption_halfsib_gen3.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)



#######################################################################
######################################################
# Time-to-event outcomeswas calculated as the number of days from birth to the earliest event date, death, migration, or end of follow-up (December 31, 2020)


adopt1<-adopt1 %>%
  rename(birth_c1 =birth_child_of_c1)
# Convert character dates to Date format (assuming they are stored as character)
adopt2 <- adopt1 %>%
  mutate(
    gymn_date = ymd(gymn_date),
    welfare_date = ymd(welfare_date),
    swesat_date = ymd(swesat_date),
    unempyear_date = ymd(unempyear_date),
    unemp180_date = ymd(unemp180_date),
    death_c1 = ymd(death_c1),
    migration = ymd(migration),
    birth_c1 = ymd(birth_c1),
    psyDate1 =ymd(psyDate1),
    date_crimes1 =ymd(date_crimes1),
    
  ) %>%
  mutate(
    gymnOTime = as.numeric(pmin(gymn_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    welfareOTime = as.numeric(pmin(welfare_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    swesatOTime = as.numeric(pmin(swesat_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    unempyearOTime = as.numeric(pmin(unempyear_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    psyOtime =as.numeric(pmin(psyDate1, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    CcOTime =as.numeric(pmin(date_crimes1, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    unemp180OTime = as.numeric(pmin(unemp180_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1)
  )



#################################
# Table D. Demographic characteristics of offspring of adopted-away versus home-reared siblings (generation 3).
#######################################

variables <- c("sex_child_of_c1","psy1", "crimes1",
               "gymn", "unemp180","education","welfare")

for (var in variables) {
  cat(var, "\n")  # print name
  print(table(adopt1[[var]], adopt1$adopt_c1))  
  cat("\n")  # next line
}

adopt2 %>%
  group_by(adopt_c1) %>%
  summarise(
    psy_func_mean = mean(psy_func, na.rm = TRUE),
    psy_func_sd   = sd(psy_func, na.rm = TRUE),
    its_mean      = mean(its, na.rm = TRUE),
    its_sd        = sd(its, na.rm = TRUE)
  ) %>%
  mutate(
    psy_func_summary = sprintf("%.2f ± %.2f", psy_func_mean, psy_func_sd),
    its_summary      = sprintf("%.2f ± %.2f", its_mean, its_sd)
  ) %>%
  select(adopt_c1, psy_func_summary, its_summary)



adopt2$birth_cohort <- cut(
  adopt2$birth_year,
  breaks = c(1960, 1970, 1980,1990,2000,2010,2021),
  right = FALSE,   # 左闭右开：[1950,1960)
  labels = c( "1960-1970", "1970-1980", "1980-1990", "1990-2000", "2000-2010", "2010-2020")
)
table(adopt2$birth_cohort, adopt2$adopt_c1, useNA = "ifany")


#calculate the mean age
end_date <- as.Date("2020-12-31")

adopt2$age_2020 <- as.numeric(
  floor((end_date - adopt2$birth_c1) / 365.25)
)


adopt2 %>%
  group_by(adopt_c1) %>%
  summarise(
    age_mean_sd = sprintf(
      "%.1f ± %.1f",
      mean(age_2020, na.rm = TRUE),
      sd(age_2020, na.rm = TRUE)
    )
  )
#migration &death

adopt2$mig_ind <- ifelse(
  !is.na(adopt2$migration) &
    adopt2$migration != as.Date("9999-12-31"),
  1, 0
)

table(adopt2$adopt_c1, adopt2$mig_ind)

range(
  adopt2$migration[adopt2$migration != as.Date("9999-12-31")],
  na.rm = TRUE
)


adopt2$dea_ind <- ifelse(
  !is.na(adopt2$death_c1) &
    adopt2$death_c1 != as.Date("9999-12-31"),
  1, 0
)

table( adopt2$dea_ind, adopt2$adopt_c1)

adopt2 <- adopt2 %>%
  mutate(gen2_birthyear = as.integer(substr(gen2_birth_c1, 1, 4)))


adopt2 %>%
  group_by(adopt_c1) %>%
  summarise(
    psy_func_mean = mean(psy_func, na.rm = TRUE),
    psy_func_sd   = sd(psy_func, na.rm = TRUE),
    its_mean      = mean(its, na.rm = TRUE),
    its_sd        = sd(its, na.rm = TRUE)
  ) %>%
  mutate(
    psy_func_summary = sprintf("%.2f ± %.2f", psy_func_mean, psy_func_sd),
    its_summary      = sprintf("%.2f ± %.2f", its_mean, its_sd)
  ) %>%
  select(adopt_c1, psy_func_summary, its_summary)

###########################################################
#prepare subsets for table F/G
adopt2_male <-adopt2%>% filter(sex_child_of_c1 == 1)

adopt2_female <- adopt2 %>% filter(sex_child_of_c1 == 2)
##################################################################################

adopt2_6580 <- adopt2 %>%
  dplyr::filter(birth_year >= 1965 & birth_year < 1980)

adopt2_8095 <- adopt2 %>%
  dplyr::filter(birth_year >= 1980 & birth_year < 1995)

adopt2_9510 <- adopt2 %>%
  dplyr::filter(birth_year >= 1995 & birth_year < 2010)



#Table 3. Within-cousin cluster associations between adoption status and outcomes in offspring of adopted-away versus home-reared siblings (generation 3).


result <- data.frame()

# define sCox function
sCox <- function(data, model, population, point_estimator, outcome_v, outcometime_v, outcome_v_name) {
  
  # Remove rows where outcome_v or outcometime_v is NA
  data <- data %>% filter(!is.na(.data[[outcome_v]]) & !is.na(.data[[outcometime_v]]))
  
  # Check if there are still observations after filtering
  if (nrow(data) == 0) {
    warning(paste("Skipping", outcome_v_name, "due to no available data after filtering."))
    return(NULL)  # Skip computation if no valid rows
  }
  #  Cox reg
  
  mylogit <- coxph(Surv(as.numeric(data[[outcometime_v]]), data[[outcome_v]]) ~ adopt_c1 + gen2_birthyear +  strata(fid), robust = TRUE, ties = "breslow", data = data)
  # extract results
  OUTPUT <- data.frame(
    Model = model,
    Population = population,
    Outcome = outcome_v_name,
    Estimator = point_estimator,
    HR = summary(mylogit)$coefficients[1, 2],
    CI_lower = summary(mylogit)$conf.int[1, 3],
    CI_upper = summary(mylogit)$conf.int[1, 4],
    P_value = summary(mylogit)$coefficients[1, 6]
  )
  
  # Append the results to the global `result` data frame
  assign("result", rbind(get("result", envir = .GlobalEnv), OUTPUT), envir = .GlobalEnv)
}


####################################3
# for table3. Within-cousin cluster associations between adoption status and outcomes in offspring of adopted-away versus home-reared siblings (generation 3).
result <- data.frame()
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOtime", "psy")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "Crime")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")

print(result)

#########################################
result <- data.frame()

# for table F/G.Within-cousin associations Between Adoption Status and Outcomes Among Males and females in Generation 3 
sCox(adopt2_male, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOTime", "psy")
sCox(adopt2_male, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "Crime")
sCox(adopt2_male, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2_male, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")


sCox(adopt2_female, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOTime", "psy")
sCox(adopt2_female, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "Crime")
sCox(adopt2_female, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2_female, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")


print(result)

###########################################################################
result <- data.frame()

# 批量调用 sCox 函数
sCox(adopt2_8095, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOtime", "psy")
sCox(adopt2_8095, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "Crime")
sCox(adopt2_8095, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2_8095, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")

print(result)

result <- data.frame()

# 批量调用 sCox 函数
sCox(adopt2_9510, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOtime", "psy")
sCox(adopt2_9510, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "Crime")
sCox(adopt2_9510, "Stratified Cox", "Risky offspring", "HR", "gymn", "gymnOTime", "Gymnasium eligibility")
sCox(adopt2_9510, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2_9510, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")


print(result)



result <- data.frame()

# 批量调用 sCox 函数
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "Crime")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOtime", "psy")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "gymn", "gymnOTime", "Gymnasium eligibility")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")


# 查看最终结果
print(result)  


######################################################################
# TABLE 3. Continuous outcomes (non-cognitive skills, general intelligence, highest education)
# Fixed effects linear regressions
# (For highest education, exclude those who died or migrated before age 30)
# also run for male/female (table F/G)

run_feols_fe_analysis <- function(data,
                                  outcome_var,
                                  exposure_var = "adopt_c1",
                                  covariates   = c("gen2_birthyear"),
                                  cluster_var  = "fid",
                                  vcov_cluster = TRUE) {
  
  # 1) Keep rows with non-missing outcome
  clean_data <- data[!is.na(data[[outcome_var]]), ]
  
  if (nrow(clean_data) == 0) {
    stop(paste("No data available for outcome:", outcome_var))
  }
  
  # 2) Education-specific restriction: exclude death/migration before age 30
  # NOTE: your code checks outcome_var == "education" (keep as-is)
  if (outcome_var == "education") {
    get_year <- function(x) as.integer(substr(as.character(x), 1, 4))
    
    byear <- get_year(clean_data$birth_c1)
    
    mig_year   <- ifelse(clean_data$migration == 99991231, NA_integer_, get_year(clean_data$migration))
    death_year <- ifelse(clean_data$death_c1  == 99991231, NA_integer_, get_year(clean_data$death_c1))
    
    mig_age   <- mig_year - byear
    death_age <- death_year - byear
    
    clean_data <- clean_data[
      (is.na(mig_age)   | mig_age   >= 30) &
        (is.na(death_age) | death_age >= 30),
    ]
    
    if (nrow(clean_data) == 0) stop("No data left after education-specific restrictions")
  }
  
  # 3) Build FE formula: outcome ~ exposure + covariates | fid
  rhs_terms <- c(exposure_var, covariates)
  rhs_terms <- rhs_terms[!is.na(rhs_terms) & rhs_terms != ""]
  
  fml_text <- paste0(
    outcome_var, " ~ ",
    paste(rhs_terms, collapse = " + "),
    " | ", cluster_var
  )
  fml <- as.formula(fml_text)
  
  # 4) Fit FE model
  # FE already accounts for within-family comparisons via | fid
  # vcov_cluster=TRUE adds cluster-robust SE at family level 
  if (vcov_cluster) {
    fit <- feols(fml, data = clean_data, vcov = as.formula(paste0("~", cluster_var)))
  } else {
    fit <- feols(fml, data = clean_data)
  }
  
  # 5) Extract results (only for exposure + covariates; FE term is absorbed)
  ct <- coeftable(fit)
  
  result_df <- data.frame(
    Variable  = rownames(ct),
    Estimate  = round(ct[, "Estimate"], 3),
    Std.Error = round(ct[, "Std. Error"], 3),
    p.value   = round(ct[, "Pr(>|t|)"], 5),
    row.names = NULL
  )
  
  return(result_df)
}
####################################################  
# Outcomes
outcome_vars <- c("education", "its", "psy_func")

results_list <- list()
#For table 3
for (outcome in outcome_vars) {
  results_list[[outcome]] <- run_feols_fe_analysis(adopt2, outcome)
}

print(results_list)
results_list <- list()

#For table F/G
for (outcome in outcome_vars) {
  results_list[[outcome]] <- run_feols_fe_analysis(adopt2_male, outcome)
}
print(results_list)

results_list <- list()
outcome_vars <- c("education") #female doesnt have data for its and psy_func

for (outcome in outcome_vars) {
  results_list[[outcome]] <- run_feols_fe_analysis(adopt2_female, outcome)
}


print(results_list)
#################################################################################
# TABLE 3. binary outcomes (Upper secondary education eligibility)
# Fixed effects logistic regressions
# also run for male/female (table F/G)

run_clogit_fe <- function(data,
                          outcome_var,
                          exposure_var = "adopt_c1",
                          covariates   = c("gen2_birthyear"),
                          strata_var   = "fid") {
  
  clean_data <- data[!is.na(data[[outcome_var]]), ]
  if (nrow(clean_data) == 0) stop(paste("No data available for outcome:", outcome_var))
  
  rhs_terms <- c(exposure_var, covariates)
  rhs_terms <- rhs_terms[!is.na(rhs_terms) & rhs_terms != ""]
  fml <- as.formula(paste0(outcome_var, " ~ ", paste(rhs_terms, collapse = " + "),
                           " + strata(", strata_var, ")"))
  
  fit <- clogit(fml, data = clean_data)
  s <- summary(fit)$coefficients
  data.frame(
    Variable  = rownames(s),
    Estimate  = round(s[, "coef"], 3),
    Std.Error = round(s[, "se(coef)"], 3),
    p.value   = round(s[, "Pr(>|z|)"], 5),
    row.names = NULL
  )
}

####################################################  
# Outcomes
res_gymn <- run_clogit_fe(
  data        = adopt2,     
  outcome_var = "gymn",
  exposure_var = "adopt_c1",
  covariates   = c("gen2_birthyear"),
  strata_var   = "fid"
)

res_gymn

res_gymn_male <- run_clogit_fe(
  data        = adopt2_male,     
  outcome_var = "gymn",
  exposure_var = "adopt_c1",
  covariates   = c("gen2_birthyear"),
  strata_var   = "fid"
)

res_gymn_male


res_gymn_female <- run_clogit_fe(
  data        = adopt2_female,     
  outcome_var = "gymn",
  exposure_var = "adopt_c1",
  covariates   = c("gen2_birthyear"),
  strata_var   = "fid"
)

res_gymn_female


##########################################################
