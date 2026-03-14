#==============================================================================
# FILENAME: adoption study
# PROJECT: 	phd study1
# PURPOSE:  data analysis for adoption study (maternal half sibling sample, genaration 1)
# AUTHOR:zhenxin liao

# CREATED:	20241025
# UPDATED: 	20260121

# INPUT DATA: 20260121_adoption_half_gen1_ses.txt

# OUTPUT: 	Table1

# R VERSION: 4.3.1


###################################################################
###################################################################
###################################################################

library(psych)
library(Hmisc)
library(dplyr)
library(gtsummary)

#READ IN ADOPTION DATA

adopthalf<- read.delim(
  "Z:\\zhenxin liao phd\\study1\\20260121_adoption_half_gen1_ses.txt",
  h=T,na.strings=c(".",""," ","NA")
  
)

df_clean <- adopthalf[!(adopthalf$lopnrparent1AD_c1 == -1 & adopthalf$lopnrparent2AD_c1 == -1), ]


# match adoptive mother + adoptive status 
mom_vars <- c(
  "lopnrparent2AD_c1",
  grep("ad2$", names(df_clean), value = TRUE, ignore.case = TRUE),
  grep("adopsy", names(df_clean), value = TRUE, ignore.case = TRUE)
)

df_mother <- df_clean[, unique(mom_vars)]

remove_suffix <- function(df, suffix) {
  names(df) <- sub(paste0(suffix, "$"), "", names(df), ignore.case = TRUE)
  df
}

df_mother <- remove_suffix(df_mother, "ad2")

#adoptive mother subset
df_combined_unique <- df_mother %>%
  distinct(lopnrparent2AD_c1, .keep_all = TRUE)

names(df_combined_unique)
#########################################
#adoptive mother
binary_vars <- c("welfare_", "unemp180_", "edu_", "psyP", "crimeP", "suiP", "adopsy")

lapply(df_combined_unique[binary_vars], table, useNA = "ifany")
#########################################

#biological mother
adopt <- adopthalf %>%
  filter(!is.na(LOPNRMOR) ) %>%
  distinct(LOPNRMOR, .keep_all = TRUE)



adopt$biopsy <- apply(
  adopt[,
        c("psyM","suspM","crimeM","suiM")],
  1,
  sum
)

adopt$psyP <- adopt$psyM

adopt$crimeP <- apply(
  adopt[,
        c("suspM","crimeM")],
  1,
  sum
)

adopt$suiP <- adopt$suiM

columns_to_recode <- c("biopsy", "psyP", "crimeP","suiP",
                       "welfare_mor", "unemp180_mor", "edu_mor")  


#biological mother demographic
lapply(adopt[columns_to_recode], table, useNA = "ifany")





