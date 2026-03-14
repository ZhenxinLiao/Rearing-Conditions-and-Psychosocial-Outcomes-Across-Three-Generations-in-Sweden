
#==============================================================================
# FILENAME: adoption study, all sensitivity analysis
# PROJECT: 	phd study1
# PURPOSE:  data analysis for adoption study (sensitivity analysis 1-6)
# AUTHOR:zhenxin liao

# CREATED:	20241025
# UPDATED: 	20260121


# R VERSION: 4.3.1


#==============================================================================

#sensitivity analysis 1:
#to explore potential sex-specific effects, we performed sex-stratified analyses in Generations 2 and 3. (Supplementary Tables F–G). 
#this has been analysis in script: mainanalysis_gen2.R, mainanalysis_gen3.R

#In addition, for Generation 2, we re-ran the main within-sibling models with sex included as an additional covariate.(supplemantary Table E)

#==============================================================================

#1.READ IN FULL SIB DATA 
adopt1 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_full_gen2_4254_outcome.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)
#2.READ IN HALF SIB DATA
adopt1 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_adoption_half_gen2_7796_outcome.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)
######################################################
# Time-to-event outcomeswas calculated as the number of days from birth to the earliest event date, death, migration, or end of follow-up (December 31, 2020)

adopt2 <- adopt1 %>%
  mutate(
    welfare_date = ymd(welfare_date),
    swesat_date = ymd(swesat_date),
    unempyear_date = ymd(unempyear_date),
    unemp180_date = ymd(unemp180_date),
    death_c1 = ymd(death_c1),
    migration = ymd(migration),
    birth_c1 = ymd(birth_c1),
    psyDate1= ymd(psyDate1),
    date_crimes1= ymd(date_crimes1)
    
  ) %>%
  mutate(
    psyOTime  = as.numeric(pmin(psyDate1, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    CcOTime = as.numeric(pmin(date_crimes1, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    welfareOTime = as.numeric(pmin(welfare_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    swesatOTime = as.numeric(pmin(swesat_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    unempyearOTime = as.numeric(pmin(unempyear_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    unemp180OTime = as.numeric(pmin(unemp180_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1)
  )
##########################################################
#table E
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
  # Fit the Cox regression model
  
  mylogit <- coxph(Surv(as.numeric(data[[outcometime_v]]), data[[outcome_v]]) ~ adopt_c1 + birthyear + sex_c1  +  strata(fid), robust = TRUE, ties = "breslow", data = data)
  # Extract model results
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
# for Table 2. Within-sibling cluster associations between adoption status and outcomes in the full sibling samples (generation 2).
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOTime", "psy")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "crime")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")

# see results
print(result)

#########################################

#################################################################################
# TABLE E. Continuous outcomes (non-cognitive skills, general intelligence, highest education)
# Fixed effects linear regressions
# (For highest education, exclude those who died or migrated before age 30)

run_feols_fe_analysis <- function(data,
                                  outcome_var,
                                  exposure_var = "adopt_c1",
                                  covariates   = c("birthyear","sex_c1"),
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
#For table 2
for (outcome in outcome_vars) {
  results_list[[outcome]] <- run_feols_fe_analysis(adopt2, outcome)
}
print(results_list)

#==============================================================================
#sensitivity analysis 2:
#to assess whether historical changes in adoption practices might have influenced the results,
#we conducted cohort-stratified analyses in generation 2 by birth periods (1950–1965 and 1965–1980)
#Table H, Table I
#==============================================================================

#1.READ IN FULL SIB DATA 
adopt1 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_full_gen2_4254_outcome.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)
#2.READ IN HALF SIB DATA
adopt1 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_adoption_half_gen2_7796_outcome.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)
######################################################
# Time-to-event outcomeswas calculated as the number of days from birth to the earliest event date, death, migration, or end of follow-up (December 31, 2020)

adopt2 <- adopt1 %>%
  mutate(
    welfare_date = ymd(welfare_date),
    swesat_date = ymd(swesat_date),
    unempyear_date = ymd(unempyear_date),
    unemp180_date = ymd(unemp180_date),
    death_c1 = ymd(death_c1),
    migration = ymd(migration),
    birth_c1 = ymd(birth_c1),
    psyDate1= ymd(psyDate1),
    date_crimes1= ymd(date_crimes1)
    
  ) %>%
  mutate(
    psyOTime  = as.numeric(pmin(psyDate1, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    CcOTime = as.numeric(pmin(date_crimes1, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    welfareOTime = as.numeric(pmin(welfare_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    swesatOTime = as.numeric(pmin(swesat_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    unempyearOTime = as.numeric(pmin(unempyear_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    unemp180OTime = as.numeric(pmin(unemp180_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1)
  )
##########################################################
#Subset:generation 2 born between 1950 and 1965
adopt2_5065 <- adopt2 %>%
  dplyr::filter(birthyear >= 1950 & birthyear < 1965)
#Subset:generation 2 born between 1965 and 1980
adopt2_6580 <- adopt2 %>%
  dplyr::filter(birthyear >= 1965 & birthyear < 1980)
##########################################################

#table H,I 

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
  # Fit the Cox regression model
  
  mylogit <- coxph(Surv(as.numeric(data[[outcometime_v]]), data[[outcome_v]]) ~ adopt_c1 + birthyear   +  strata(fid), robust = TRUE, ties = "breslow", data = data)
  # Extract model results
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
# for Table 2. Within-sibling cluster associations between adoption status and outcomes in the full sibling samples (generation 2).
sCox(adopt2_5065, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOTime", "psy")
sCox(adopt2_5065, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "crime")
sCox(adopt2_5065, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2_5065, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")

sCox(adopt2_6580, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOTime", "psy")
sCox(adopt2_6580, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "crime")
sCox(adopt2_6580, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2_6580, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")

# see results
print(result)

#########################################

#################################################################################
# TABLE H,I. Continuous outcomes (non-cognitive skills, general intelligence, highest education)
# Fixed effects linear regressions
# (For highest education, exclude those who died or migrated before age 30)

run_feols_fe_analysis <- function(data,
                                  outcome_var,
                                  exposure_var = "adopt_c1",
                                  covariates   = c("birthyear"),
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
#For table H,I
for (outcome in outcome_vars) {
  results_list[[outcome]] <- run_feols_fe_analysis(adopt2_5065, outcome)
}
for (outcome in outcome_vars) {
  results_list[[outcome]] <- run_feols_fe_analysis(adopt2_6580, outcome)
}
print(results_list)

#==============================================================================
#sensitivity analysis 2 continue:
#In addition, to address age heterogeneity and right-censoring in Generation 3,
#we performed cohort-stratified analyses by offspring birth periods (1965–1980, 1980–1995, and 1995–2010).
#Table I,J,K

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
####################################################################
#get subset
adopt2_6580 <- adopt2 %>%
  dplyr::filter(birth_year >= 1965 & birth_year < 1980)

adopt2_8095 <- adopt2 %>%
  dplyr::filter(birth_year >= 1980 & birth_year < 1995)

adopt2_9510 <- adopt2 %>%
  dplyr::filter(birth_year >= 1995 & birth_year < 2010)
####################################################################
# stratified Cox proportional hazard regression models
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

###########################################################################
result <- data.frame()

# 批量调用 sCox 函数
sCox(adopt2_6580, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOtime", "psy")
sCox(adopt2_6580, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "Crime")
sCox(adopt2_6580, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2_6580, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")

sCox(adopt2_8095, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOtime", "psy")
sCox(adopt2_8095, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "Crime")
sCox(adopt2_8095, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2_8095, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")

sCox(adopt2_9510, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOtime", "psy")
sCox(adopt2_9510, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "Crime")
sCox(adopt2_9510, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2_9510, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")


print(result)
################################################################################
# Fixed effects linear regressions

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
#For table J
for (outcome in outcome_vars) {
  results_list[[outcome]] <- run_feols_fe_analysis(adopt2_6580, outcome)
}
print(results_list)

#For table K
for (outcome in outcome_vars) {
  results_list[[outcome]] <- run_feols_fe_analysis(adopt2_8095, outcome)
}
print(results_list)

#For table L
for (outcome in outcome_vars) {
  results_list[[outcome]] <- run_feols_fe_analysis(adopt2_9510, outcome)
}
print(results_list)
#################################################################################
# binary outcomes (Upper secondary education eligibility)
# Fixed effects logistic regressions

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
res_gymn_6580 <- run_clogit_fe(
  data        = adopt2_6580,     
  outcome_var = "gymn",
  exposure_var = "adopt_c1",
  covariates   = c("gen2_birthyear"),
  strata_var   = "fid"
)

res_gymn_6580 #NO data available in this time period

res_gymn_8095 <- run_clogit_fe(
  data        = adopt2_8095,     
  outcome_var = "gymn",
  exposure_var = "adopt_c1",
  covariates   = c("gen2_birthyear"),
  strata_var   = "fid"
)

res_gymn_8095


res_gymn_9510 <- run_clogit_fe(
  data        = adopt2_9510,     
  outcome_var = "gymn",
  exposure_var = "adopt_c1",
  covariates   = c("gen2_birthyear"),
  strata_var   = "fid"
)

res_gymn_9510


#==============================================================================

#sensitivity analysis 3:
#(a) analyzed a subsample restricted to biological mothers who gave birth prior 
#to age 21 and adopted away their the firstborn child, such that adoption was likely attributable to external circumstances
#Table M

#(b) we examined the association between small-for-gestational-age status (available in a subsample born 1973-1980) 
#and adoption status using within-family logistic regression models with family fixed effects 
#to directly assess if observable perinatal health predicted adoption. 
#Table N

#==============================================================================

########################################################################
#(a)
#1.READ IN FULL SIB DATA 
adopt1 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260121_adoption_gen1_ses.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)
adopt_gen2 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_full_gen2_4254_outcome.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)


#2.READ IN HALF SIB DATA 
adopt1<- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260121_adoption_half_gen1_ses.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)
adopt_gen2 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_adoption_half_gen2_7796_outcome.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)

################################################################################
#firstborn adopted away & mom <21 at birth

# STEP 1: Extract birth years (child and mother)
adopt1$birthyear <- as.numeric(substr(adopt1$birth_c1, 1, 4))
adopt1$birthyear_mom <- as.numeric(substr(adopt1$birth_c1_M, 1, 4))

# STEP 2: Create birth order within each family (fid)
adopt2 <- adopt1 %>%
  group_by(fid) %>%
  arrange(birthyear, .by_group = TRUE) %>%   # sort siblings by birth year
  mutate(birth_order = row_number()) %>%     # 1 = firstborn, 2 = second, etc.
  ungroup()

# STEP 3: Compute maternal age at childbirth
adopt2 <- adopt2 %>%
  mutate(
    mom_age_at_birth = birthyear - birthyear_mom
  )

# STEP 4: Merge birth order and maternal age into Gen2 dataset
adopt2 <- adopt_gen2 %>%
  left_join(
    adopt2 %>%
      select(lopnr_c1, birthyear, birth_order, mom_age_at_birth),
    by = "lopnr_c1"
  )

# STEP 5: Identify families where:
#   - Firstborn child was adopted
#   - Mother was younger than 21 at childbirth

fid_firstborn_adopted_youngmom <- adopt2 %>%
  filter(
    birth_order == 1,          # firstborn
    adopt_c1 == 1,             # adopted
    mom_age_at_birth < 21      # young mother
  ) %>%
  pull(fid) %>%
  unique()

# STEP 6: Restrict dataset to those selected families
adopt_sub_firstborn_young <- adopt2 %>%
  filter(fid %in% fid_firstborn_adopted_youngmom)

adopt_sub <- adopt_gen2[
  adopt_gen2$lopnr_c1 %in% adopt_sub_firstborn_young$lopnr_c1,
]

###################################################
# Time-to-event outcomes was calculated as the number of days from birth to the earliest event date, death, migration, or end of follow-up (December 31, 2020)

adopt2 <- adopt_sub %>%
  mutate(
    welfare_date = ymd(welfare_date),
    swesat_date = ymd(swesat_date),
    unempyear_date = ymd(unempyear_date),
    unemp180_date = ymd(unemp180_date),
    death_c1 = ymd(death_c1),
    migration = ymd(migration),
    birth_c1 = ymd(birth_c1),
    psyDate1= ymd(psyDate1),
    date_crimes1= ymd(date_crimes1)
    
  ) %>%
  mutate(
    psyOTime  = as.numeric(pmin(psyDate1, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    CcOTime = as.numeric(pmin(date_crimes1, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    welfareOTime = as.numeric(pmin(welfare_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    swesatOTime = as.numeric(pmin(swesat_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    unempyearOTime = as.numeric(pmin(unempyear_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    unemp180OTime = as.numeric(pmin(unemp180_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1)
  )
##########################################################

#table M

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
  # Fit the Cox regression model
  
  mylogit <- coxph(Surv(as.numeric(data[[outcometime_v]]), data[[outcome_v]]) ~ adopt_c1 + birthyear   +  strata(fid), robust = TRUE, ties = "breslow", data = data)
  # Extract model results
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
# for Table 2. Within-sibling cluster associations between adoption status and outcomes in the full sibling samples (generation 2).
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOTime", "psy")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "crime")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")


# see results
print(result)

#########################################

#################################################################################
# TABLE M. Continuous outcomes (non-cognitive skills, general intelligence, highest education)
# Fixed effects linear regressions
# (For highest education, exclude those who died or migrated before age 30)

run_feols_fe_analysis <- function(data,
                                  outcome_var,
                                  exposure_var = "adopt_c1",
                                  covariates   = c("birthyear"),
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
#For table H,I
for (outcome in outcome_vars) {
  results_list[[outcome]] <- run_feols_fe_analysis(adopt2, outcome)
}
print(results_list)

##############################################################################
##############################################################################
#(b)
#1.READ IN FULL SIB DATA 
adopt1 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_full_gen2_4254_outcome_sga.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)
#2.READ IN HALF SIB DATA 
adopt1<- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_adoption_half_gen2_7796_sga.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)
############################################################################
#set the subset to be >=1973 when the medical birth register exists. 
adopt_full_1973 <- adopt1 %>%
  dplyr::filter(birthyear >= 1973)

##############################################################################
###################################################
# STEP 1: Construct SGA (Small for Gestational Age)
# Objective:
# 1) Within each Sex × Gestational Age (in weeks) stratum,
#    calculate the 10th percentile (p10) of birthweight.
# 2) Define SGA = 1 if birthweight < p10 within that stratum.
# 3) Later: Estimate association between SGA and adoption

full_sga <- adopt_full_1973 %>%
  mutate(
    ga_days  = as.numeric(gestationage),
    bw_g     = as.numeric(birthweight),
    sex      = as.factor(sex_c1),
    ga_week  = floor(ga_days / 7)   # Convert gestational age from days to completed weeks
    # Example: 232 days -> floor(232/7) = 33 weeks
  ) %>%
  
  filter(!is.na(ga_week), !is.na(bw_g), !is.na(sex),
         ga_week >= 22, ga_week <= 45,
         bw_g >= 300, bw_g <= 7000) %>%
  group_by(sex, ga_week) %>%
  mutate(
    bw_p10 = quantile(bw_g, probs = 0.10, na.rm = TRUE, type = 7),
    sga    = as.integer(bw_g < bw_p10)
  ) %>%
  ungroup()


# STEP 2: Family Fixed-Effects Logistic Regression
# Model:
#   Outcome: adopt_c1 (binary)
#   Exposure: sga (binary)
#   Fixed effect: fid (family ID)
#
# Interpretation:
#   The coefficient for SGA is identified from within-family
#   variation. In other words, we compare siblings within the
#   same family who differ in SGA status.
#
#   The coefficient is in log-odds scale.
#   exp(coef) gives the odds ratio (OR).

library(fixest)

m_sga <- feglm(
  adopt_c1~sga,
  family = "binomial",
  fixef = "fid",
  data = full_sga
)

summary(m_sga)

##################################################################
#sensitivity analysis 4: in mainanalysis_gen2.R
####################################################################
#sensitivity analysis 5:
#restricted the sample to individuals who were relocated to their adoptive parents 
#prior to age 5 in both the full- and maternal half-sibling samples.
#Supplementary Tables T and U

########################################################################
#FOR GENERATION 2:
#READ IN full sibling DATA (relocate age less than 5 years old)
adopt1 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_full_gen2_age5.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)

#READ IN half sibling DATA (relocate age less than 5 years old)
adopt1 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_half_gen2_age5.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)

###################################################
# Time-to-event outcomes was calculated as the number of days from birth to the earliest event date, death, migration, or end of follow-up (December 31, 2020)

adopt2 <- adopt1 %>%
  mutate(
    welfare_date = ymd(welfare_date),
    swesat_date = ymd(swesat_date),
    unempyear_date = ymd(unempyear_date),
    unemp180_date = ymd(unemp180_date),
    death_c1 = ymd(death_c1),
    migration = ymd(migration),
    birth_c1 = ymd(birth_c1),
    psyDate1= ymd(psyDate1),
    date_crimes1= ymd(date_crimes1)
    
  ) %>%
  mutate(
    psyOTime  = as.numeric(pmin(psyDate1, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    CcOTime = as.numeric(pmin(date_crimes1, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    welfareOTime = as.numeric(pmin(welfare_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    swesatOTime = as.numeric(pmin(swesat_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    unempyearOTime = as.numeric(pmin(unempyear_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1),
    unemp180OTime = as.numeric(pmin(unemp180_date, death_c1, migration, ymd("2020-12-31"), na.rm = TRUE) - birth_c1)
  )
##########################################################

#table T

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
  # Fit the Cox regression model
  
  mylogit <- coxph(Surv(as.numeric(data[[outcometime_v]]), data[[outcome_v]]) ~ adopt_c1 + birthyear   +  strata(fid), robust = TRUE, ties = "breslow", data = data)
  # Extract model results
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
# for Table 2. Within-sibling cluster associations between adoption status and outcomes in the full sibling samples (generation 2).
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOTime", "psy")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "crime")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")


# see results
print(result)

#########################################

#################################################################################
# TABLE T. Continuous outcomes (non-cognitive skills, general intelligence, highest education)
# Fixed effects linear regressions
# (For highest education, exclude those who died or migrated before age 30)

run_feols_fe_analysis <- function(data,
                                  outcome_var,
                                  exposure_var = "adopt_c1",
                                  covariates   = c("birthyear"),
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
#For table H,I
for (outcome in outcome_vars) {
  results_list[[outcome]] <- run_feols_fe_analysis(adopt2, outcome)
}
print(results_list)

####################################################  
#FOR GENERATION 3:
#READ IN full sibling DATA (relocate age less than 5 years old)
adopt1 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_full_gen3_age5.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)

#READ IN half sibling DATA (relocate age less than 5 years old)
adopt1 <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260119_half_gen3_age5.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)
#################################################### 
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

###########################################################

#Table U. 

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
# for tableU. Within-cousin cluster associations between adoption status and outcomes in offspring of adopted-away versus home-reared siblings (generation 3).
result <- data.frame()
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOtime", "psy")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "Crime")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
sCox(adopt2, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")

print(result)

######################################################################
# TABLE U. Continuous outcomes (non-cognitive skills, general intelligence, highest education)
# Fixed effects linear regressions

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
#################################################################################
# TABLE U. binary outcomes (Upper secondary education eligibility)
# Fixed effects logistic regressions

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

##########################################################

#--------------------------------------------------------------------------------------

#sensitivity analysis 6:
#to examine comparability and generalizability across different types of families, 
#in Generation 1, we examined the prevalence of different types of psychiatric diagnoses across biological and adoptive parents
#--------------------------------------------------------------------------------------

################################################################################

adopt_full <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260121_full_gen1_withpsy.txt",
  header = TRUE,
  na.strings = c(".", "", " ", "NA")
)

adopt_half <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260121_half_gen1_withpsy.txt",
  header = TRUE,
  na.strings = c(".", "", " ", "NA")
)

# Psychiatric diagnoses of interest
dx <- c("dep", "anx", "ocd", "ptsd", "bip", "scz", "alc", "drg")

################################################################################
# 1) FULL BIOLOGICAL PARENTS (mother + father)
#    One row per unique biological parent pair
################################################################################

sub_full <- adopt_full %>%
  filter(!is.na(LOPNRMOR) & !is.na(LOPNRFAR)) %>%   # keep valid parent IDs
  distinct(LOPNRMOR, LOPNRFAR, .keep_all = TRUE)   # one row per parent pair

# Create binary indicator:
# 1 = either mother OR father has the diagnosis
for (v in dx) {
  sub_full[[v]] <- as.integer(
    sub_full[[paste0(v, "_mor")]] == 1 |
      sub_full[[paste0(v, "_far")]] == 1
  )
}

# Calculate prevalence across parent pairs
prev_full <- sapply(
  dx,
  function(v) mean(sub_full[[v]] == 1, na.rm = TRUE)
)

prev_full_table <- data.frame(
  diagnosis = dx,
  prevalence = prev_full,
  prevalence_pct = prev_full * 100
)

prev_full_table


################################################################################
# 2) MATERNAL HALF-SIBLING COHORT
#    One row per unique biological mother
################################################################################

sub_half <- adopt_half %>%
  filter(!is.na(LOPNRMOR)) %>%              # keep valid mother ID
  distinct(LOPNRMOR, .keep_all = TRUE)      # one row per mother

# Create binary indicator:
# 1 = mother has the diagnosis
for (v in dx) {
  sub_half[[v]] <- as.integer(
    sub_half[[paste0(v, "_mor")]] == 1
  )
}

# Calculate prevalence across biological mothers
prev_half <- sapply(
  dx,
  function(v) mean(sub_half[[v]] == 1, na.rm = TRUE)
)

prev_half_table <- data.frame(
  diagnosis = dx,
  prevalence = prev_half,
  prevalence_pct = prev_half * 100
)

prev_half_table
#############################################################################################
