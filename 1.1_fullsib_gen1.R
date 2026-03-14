#==============================================================================
# FILENAME: adoption study
# PROJECT: 	phd study1
# PURPOSE:  data analysis for adoption study (full sibling sample, genaration 1)
# AUTHOR:zhenxin liao

# CREATED:	20241025
# UPDATED: 	20260121

# INPUT DATA: 20260121_adoption_full_gen1_ses.txt

# OUTPUT: 	Table1

# R VERSION: 4.3.1


###################################################################
###################################################################
###################################################################

library(psych)
library(Hmisc)
library(dplyr)
library(gtsummary)

#READ IN ADOPTION full sib DATA
adopt_full <- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260121_adoption_full_gen1_ses.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)
#####################################################################
#Create derived parent-level SES indicators (bio vs adoptive)
adopt1 <- adopt_full %>%
  mutate(
    # Biological parents
    welfare_bio = ifelse(welfare_mor == 1 | welfare_far == 1, 1, 0),
    unemp180_bio = ifelse(unemp180_mor == 1 | unemp180_far == 1, 1, 0),
    edu_bio = pmax(edu_mor, edu_far, na.rm = TRUE),
    
    # Adoptive parents
    welfare_adopt = ifelse(welfare_ad1 == 1 | welfare_ad2 == 1, 1, 0),
    unemp180_adopt = ifelse(unemp180_ad1 == 1 | unemp180_ad2 == 1, 1, 0),
    edu_adopt = pmax(edu_ad1, edu_ad2, na.rm = TRUE)
  )

#####################################################################
# Biological parents
subdata_morfar <- adopt1 %>%
  filter(!is.na(LOPNRMOR) & !is.na(LOPNRFAR)) %>%
  distinct(LOPNRMOR, LOPNRFAR, .keep_all = TRUE)

# Adoptive parents
subdata_ad1 <- adopt1 %>%
  filter(lopnrparent1AD_c1 != -1 & !is.na(lopnrparent1AD_c1)& lopnrparent2AD_c1 != -1 & !is.na(lopnrparent2AD_c1)) %>%
  distinct(lopnrparent1AD_c1,lopnrparent2AD_c1, .keep_all = TRUE)


#####################################################################
binary_vars <- c("welfare_adopt",  "unemp180_adopt","edu_adopt",
                  "psyPAD", "crimePAD", "suiPAD","adopsy")

lapply(subdata_ad1[binary_vars], table, useNA = "ifany")

bio_vars <- c("biopsy","welfare_bio",  "unemp180_bio", "edu_bio",
                 "psyP", "crimeP", "suiP")

# Adoptive parents demographic
lapply(subdata_ad1[binary_vars], table, useNA = "ifany")
# Biological parents demographic
lapply(subdata_morfar[bio_vars], table, useNA = "ifany")



