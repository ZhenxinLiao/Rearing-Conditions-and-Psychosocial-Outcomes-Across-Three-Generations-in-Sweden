
#==============================================================================
# FILENAME: adoption study
# PROJECT: 	phd study1
# PURPOSE:  data analysis for adoption study ( genaration 2)
# AUTHOR:zhenxin liao

# CREATED:	20241025
# UPDATED: 	20260119

# INPUT DATA: 20260119_full_gen2_4254_outcome.txt	,20260119_adoption_half_gen2_7796_outcome.txt

# OUTPUT: 	Table2, table F/G, Table C, Table O/P, Figure A/B

# R VERSION: 4.3.1


#==============================================================================
require(psych); 
require(GPArotation); 
require(car); 
require(drgee)
library(haven)
library(survival)
library(writexl)
library(dplyr)
library(gtsummary)
library(ggplot2)
library(lubridate)
library(tidyr)
library(fixest)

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
  
##############################################
#give the order to the siblings

adopt2 <- adopt1 %>%
  group_by(fid) %>%
  arrange(birthyear, .by_group = TRUE) %>%
  mutate(birth_order = row_number()) %>%
  ungroup()
######################################################
#Figure A. Distribution of birth order by adoption status in full-sibling sample

# Step 1: add family size
adopt2_with_nchild <- adopt2 %>%
  group_by(fid) %>%
  mutate(n_child = dplyr::n()) %>%
  ungroup()

# Step 2: prepare combined dataset
df_all <- adopt2_with_nchild %>%
  filter(n_child %in% 2:5) %>%
  mutate(
    adopt = factor(adopt_c1, levels = c(0, 1),
                   labels = c("No", "Yes")),   # changed to Yes/No
    birth_order = factor(birth_order)
  ) %>%
  count(n_child, adopt, birth_order, name = "n") %>%
  group_by(n_child, adopt) %>%
  mutate(percentage = round(n / sum(n) * 100, 2)) %>%
  ungroup()

# Step 3: plot with facets
cb_pal <- c("#18F16D", "#FFD700")

p_all <- ggplot(df_all, aes(x = birth_order, y = percentage, fill = adopt)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.8) +
  geom_text(aes(label = paste0(percentage, "%")),
            position = position_dodge(width = 0.8),
            vjust = -0.3, size = 3.8) +
  facet_wrap(~ n_child, nrow = 2,
             labeller = labeller(n_child = function(x) {
               paste0(x, "-child families")
             })) +
  scale_y_continuous(limits = c(0, 100),
                     expand = expansion(mult = c(0, 0.08)),
                     breaks = seq(0, 100, by = 20)) +
  scale_fill_manual(values = cb_pal) +
  labs(
    title = "Figure 1: Distribution of birth order by adoption status in full sibling sample",
    x = "Birth order within family",
    y = "Percentage of siblings (%)",
    fill = "Adopted"   # cleaner legend title
  ) +
  theme_minimal(base_size = 16) +
  theme(
    plot.title = element_text(face = "bold", margin = margin(b = 8)),
    axis.title.x = element_text(margin = margin(t = 6)),
    axis.title.y = element_text(margin = margin(r = 6)),
    legend.position = "bottom",
    legend.title = element_text(),
    panel.grid.minor = element_blank(),
    strip.text = element_text(size = 18, face = "bold")
  )

print(p_all)

# Step 4: save with large figure size for clarity
ggsave("figure1B-E_birth_order.png", p_all,
       width = 12, height = 8, dpi = 300)


######################################################
# Time-to-event outcomes was calculated as the number of days from birth to the earliest event date, death, migration, or end of follow-up (December 31, 2020)

adopt2 <- adopt2 %>%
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
# get the Intelligence score (Mean±SD) and Non-cognitive skills (Mean±SD) for table C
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


#################################
# TABLE C.Demographic characteristics of adopted-away versus home-reared siblings (generation 2).
#######################################
adopt_c1_counts <- table(adopt1$adopt_c1)
print(adopt_c1_counts)

variables <- c("sex_c1","psy1", "unemp180","welfare","crimes1","education")


for (var in variables) {
  cat(var, "\n")  # print name
  print(table(adopt2[[var]], adopt2$adopt_c1))  
  cat("\n")  # next line
}

#birthyear
adopt2$birth_cohort <- cut(
  adopt2$birthyear,
  breaks = c(1950, 1960, 1970, 1981),
  right = FALSE,   # ：[1950,1960)
  labels = c("1950-1960", "1960-1970", "1970-1980")
)
table(adopt2$birth_cohort, useNA = "ifany")
table(adopt2$birth_cohort, adopt2$adopt_c1, useNA = "ifany")

#calculate the mean age
end_date <- as.Date("2020-12-31")

adopt2$age_2020 <- floor(
  (end_date - adopt2$birth_c1) / 365.25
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

###########################################################
#prepare subsets for table F/G
adopt2_male <-adopt2%>% filter(sex_c1 == 1)

# Subset for females
adopt2_female <- adopt2 %>% filter(sex_c1 == 2)
  ##################################################################################
  #Table 2. Within-sibling cluster associations between adoption status and outcomes in the full-sibling samples (generation 2).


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
    
  mylogit <- coxph(Surv(as.numeric(data[[outcometime_v]]), data[[outcome_v]]) ~ adopt_c1 + birthyear  +  strata(fid), robust = TRUE, ties = "breslow", data = data)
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
  result <- data.frame()
  
  # for table F/G.Within-sibling associations Between Adoption Status and Outcomes Among Males and females in Generation 2 
  sCox(adopt2_male, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOTime", "psy")
   sCox(adopt2_male, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "Crime")
  sCox(adopt2_male, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
  sCox(adopt2_male, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")
  
  
  sCox(adopt2_female, "Stratified Cox", "Risky offspring", "HR", "psy1", "psyOTime", "psy")
  sCox(adopt2_female, "Stratified Cox", "Risky offspring", "HR", "crimes1", "CcOTime", "Crime")
  sCox(adopt2_female, "Stratified Cox", "Risky offspring", "HR", "welfare", "welfareOTime", "Welfare>20")
  sCox(adopt2_female, "Stratified Cox", "Risky offspring", "HR", "unemp180", "unemp180OTime", "Short-term(180) Unemployment")
  

  print(result)
  
 
  ########################################################################
  
  #################################################################################
  # TABLE 2. Continuous outcomes (non-cognitive skills, general intelligence, highest education)
  # Fixed effects linear regressions
  # (For highest education, exclude those who died or migrated before age 30)
  # also run for male/female (table F)
  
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
#For table 2
  for (outcome in outcome_vars) {
    results_list[[outcome]] <- run_feols_fe_analysis(adopt2, outcome)
  }
  print(results_list)
  
  results_list <- list()

#For table F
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
  
  
  
  
  
