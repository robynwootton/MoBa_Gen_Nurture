##############################################################
##Running genetic nurture analysis
#In this script, I run the trio PGS analysis but restricted to unrelated trios
#Robyn Wootton 
#Begun August 2022, checked Jan 24
#R version 4.0.3 (2020-10-10) -- "Bunny-Wunnies Freak Out"
##############################################################
rm(list=ls())

#load librarys
library(tidyverse)
library(tidyr)
library(haven)
library(kableExtra)
library(data.table)
library(forestplot)
library(reshape2)
library(RColorBrewer)
library(readxl)

##############################################################
## Load in Phenotypes
##############################################################
#read in the dataset from script 1
unrel <- read.csv("/pathname/Gen Nurture/Data/gen_nurture_dataset_082023_unrelated.csv", header=TRUE)
#subset to trios
unrel <- subset(unrel, unrel$full_trio==1)
#N = 29,996

###################################################################################
#####Unrelated TRIOS
#Use Hannah's Lavaan method to calculate the direct and indirect effects
###################################################################################

# Load lavaan
library(lavaan)

##CBCL Internalising aged 18months
Results <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  unrel$prs_MUM <- unrel[[col_name_mum]]
  unrel$prs_DAD <- unrel[[col_name_dad]]
  unrel$prs_CHILD <- unrel[[col_name_child]]
  
  # Define model
  Mediation_model <- '                      
  
                      # PGS (intercept & variance)
                      prs_MUM ~~ prs_MUM
                      prs_DAD ~~ prs_DAD
                      prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ prs_MUM 
                                   
                      #covariate effects (time invariant)
                      cbcl_int_c_18m  ~ KJONN
              
                      # time-invariant covariate (intercept & variance)
                      KJONN ~~ KJONN
                      KJONN ~ 1
                      
              #direct effects
              cbcl_int_c_18m ~ c*prs_MUM 
              cbcl_int_c_18m ~ f*prs_DAD              
              
              #mediator
              prs_CHILD ~ a*prs_MUM 
              prs_CHILD ~ d*prs_DAD

              cbcl_int_c_18m ~ b*prs_CHILD

              # indirect effects (maternal=a*b, paternal=d*b)
              ab := a*b
              db := d*b

              # total effects 
              total_mum := c + (a*b)
              total_dad := f + (d*b)

              '
  
  # Fit the model
  fitM <- sem(Mediation_model, data=unrel, estimator='ML')
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname//Gen Nurture/Results")
write.csv(Results, file="lavaan_int18_unrelated.csv", row.names = FALSE, quote=F)


##CBCL Externalising aged 18months
Results <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  unrel$prs_MUM <- unrel[[col_name_mum]]
  unrel$prs_DAD <- unrel[[col_name_dad]]
  unrel$prs_CHILD <- unrel[[col_name_child]]
  
  # Define model
  Mediation_model <- ' 
                      # PGS (intercept & variance)
                      prs_MUM ~~ prs_MUM
                      prs_DAD ~~ prs_DAD
                      prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ prs_MUM 
                                   
                      #covariate effects (time invariant)
                      cbcl_ext_c_18m  ~ KJONN
              
                      # time-invariant covariate (intercept & variance)
                      KJONN ~~ KJONN
                      KJONN ~ 1
                      
              #direct effects
              cbcl_ext_c_18m ~ c*prs_MUM 
              cbcl_ext_c_18m ~ f*prs_DAD              
              
              #mediator
              prs_CHILD ~ a*prs_MUM 
              prs_CHILD ~ d*prs_DAD

              cbcl_ext_c_18m ~ b*prs_CHILD

              # indirect effects (maternal=a*b, paternal=d*b)
              ab := a*b
              db := d*b

              # total effects 
              total_mum := c + (a*b)
              total_dad := f + (d*b)
              '
  
  # Fit the model
  fitM <- sem(Mediation_model, data=unrel, estimator='ML')
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname//Gen Nurture/Results")
write.csv(Results, file="lavaan_ext18_unrelated.csv", row.names = FALSE, quote=F)




##CBCL Internalising aged 3 years
Results <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  unrel$prs_MUM <- unrel[[col_name_mum]]
  unrel$prs_DAD <- unrel[[col_name_dad]]
  unrel$prs_CHILD <- unrel[[col_name_child]]
  
  # Define model
  Mediation_model <- ' # PGS (intercept & variance)
                      prs_MUM ~~ prs_MUM
                      prs_DAD ~~ prs_DAD
                      prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ prs_MUM 
                                   
                      #covariate effects (time invariant)
                      cbcl_int_c_3yr  ~ KJONN
              
                      # time-invariant covariate (intercept & variance)
                      KJONN ~~ KJONN
                      KJONN ~ 1
                      
              #direct effects
              cbcl_int_c_3yr ~ c*prs_MUM 
              cbcl_int_c_3yr ~ f*prs_DAD              
              
              #mediator
              prs_CHILD ~ a*prs_MUM 
              prs_CHILD ~ d*prs_DAD

              cbcl_int_c_3yr ~ b*prs_CHILD

              # indirect effects (maternal=a*b, paternal=d*b)
              ab := a*b
              db := d*b

              # total effects 
              total_mum := c + (a*b)
              total_dad := f + (d*b)
              '
  
  # Fit the model
  fitM <- sem(Mediation_model, data=unrel, estimator='ML')
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname//Gen Nurture/Results")
write.csv(Results, file="lavaan_int3_unrelated.csv", row.names = FALSE, quote=F)


##CBCL Externalising aged 3 years
Results <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  unrel$prs_MUM <- unrel[[col_name_mum]]
  unrel$prs_DAD <- unrel[[col_name_dad]]
  unrel$prs_CHILD <- unrel[[col_name_child]]
  
  # Define model
  Mediation_model <- ' # PGS (intercept & variance)
                      prs_MUM ~~ prs_MUM
                      prs_DAD ~~ prs_DAD
                      prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ prs_MUM 
                                   
                      #covariate effects (time invariant)
                      cbcl_ext_c_3yr  ~ KJONN
              
                      # time-invariant covariate (intercept & variance)
                      KJONN ~~ KJONN
                      KJONN ~ 1
                      
              #direct effects
              cbcl_ext_c_3yr ~ c*prs_MUM 
              cbcl_ext_c_3yr ~ f*prs_DAD              
              
              #mediator
              prs_CHILD ~ a*prs_MUM 
              prs_CHILD ~ d*prs_DAD

              cbcl_ext_c_3yr ~ b*prs_CHILD

              # indirect effects (maternal=a*b, paternal=d*b)
              ab := a*b
              db := d*b

              # total effects 
              total_mum := c + (a*b)
              total_dad := f + (d*b)
              '
  
  # Fit the model
  fitM <- sem(Mediation_model, data=unrel, estimator='ML')
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname//Gen Nurture/Results")
write.csv(Results, file="lavaan_ext3_unrelated.csv", row.names = FALSE, quote=F)


##CBCL Internalising aged 5 years
Results <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  unrel$prs_MUM <- unrel[[col_name_mum]]
  unrel$prs_DAD <- unrel[[col_name_dad]]
  unrel$prs_CHILD <- unrel[[col_name_child]]
  
  # Define model
  Mediation_model <- ' # PGS (intercept & variance)
                      prs_MUM ~~ prs_MUM
                      prs_DAD ~~ prs_DAD
                      prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ prs_MUM 
                                   
                      #covariate effects (time invariant)
                      cbcl_int_c_5yr  ~ KJONN
              
                      # time-invariant covariate (intercept & variance)
                      KJONN ~~ KJONN
                      KJONN ~ 1
                      
              #direct effects
              cbcl_int_c_5yr ~ c*prs_MUM 
              cbcl_int_c_5yr ~ f*prs_DAD              
              
              #mediator
              prs_CHILD ~ a*prs_MUM 
              prs_CHILD ~ d*prs_DAD

              cbcl_int_c_5yr ~ b*prs_CHILD

              # indirect effects (maternal=a*b, paternal=d*b)
              ab := a*b
              db := d*b

              # total effects 
              total_mum := c + (a*b)
              total_dad := f + (d*b)
              '
  
  # Fit the model
  fitM <- sem(Mediation_model, data=unrel, estimator='ML')
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname//Gen Nurture/Results")
write.csv(Results, file="lavaan_int5_unrelated.csv", row.names = FALSE, quote=F)



##CBCL Externalising aged 5 years
Results <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  unrel$prs_MUM <- unrel[[col_name_mum]]
  unrel$prs_DAD <- unrel[[col_name_dad]]
  unrel$prs_CHILD <- unrel[[col_name_child]]
  
  # Define model
  Mediation_model <- ' # PGS (intercept & variance)
                      prs_MUM ~~ prs_MUM
                      prs_DAD ~~ prs_DAD
                      prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ prs_MUM 
                                   
                      #covariate effects (time invariant)
                      cbcl_ext_c_5yr  ~ KJONN
              
                      # time-invariant covariate (intercept & variance)
                      KJONN ~~ KJONN
                      KJONN ~ 1
                      
              #direct effects
              cbcl_ext_c_5yr ~ c*prs_MUM 
              cbcl_ext_c_5yr ~ f*prs_DAD              
              
              #mediator
              prs_CHILD ~ a*prs_MUM 
              prs_CHILD ~ d*prs_DAD

              cbcl_ext_c_5yr ~ b*prs_CHILD

              # indirect effects (maternal=a*b, paternal=d*b)
              ab := a*b
              db := d*b

              # total effects 
              total_mum := c + (a*b)
              total_dad := f + (d*b)
              '
  
  # Fit the model
  fitM <- sem(Mediation_model, data=unrel, estimator='ML')
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname//Gen Nurture/Results")
write.csv(Results, file="lavaan_ext5_unrelated.csv", row.names = FALSE, quote=F)


##EAS Emotionality 18 months
Results <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  unrel$prs_MUM <- unrel[[col_name_mum]]
  unrel$prs_DAD <- unrel[[col_name_dad]]
  unrel$prs_CHILD <- unrel[[col_name_child]]
  
  # Define model
  Mediation_model <- ' # PGS (intercept & variance)
                      prs_MUM ~~ prs_MUM
                      prs_DAD ~~ prs_DAD
                      prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ prs_MUM 
                                   
                      #covariate effects (time invariant)
                      eas_emo_c_18m  ~ KJONN
              
                      # time-invariant covariate (intercept & variance)
                      KJONN ~~ KJONN
                      KJONN ~ 1
                      
              #direct effects
              eas_emo_c_18m ~ c*prs_MUM 
              eas_emo_c_18m ~ f*prs_DAD              
              
              #mediator
              prs_CHILD ~ a*prs_MUM 
              prs_CHILD ~ d*prs_DAD

              eas_emo_c_18m ~ b*prs_CHILD

              # indirect effects (maternal=a*b, paternal=d*b)
              ab := a*b
              db := d*b

              # total effects 
              total_mum := c + (a*b)
              total_dad := f + (d*b)
              '
  
  # Fit the model
  fitM <- sem(Mediation_model, data=unrel, estimator='ML')
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname//Gen Nurture/Results")
write.csv(Results, file="lavaan_eas18_unrelated.csv", row.names = FALSE, quote=F)


##EAS Emotionality 3 years
Results <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  unrel$prs_MUM <- unrel[[col_name_mum]]
  unrel$prs_DAD <- unrel[[col_name_dad]]
  unrel$prs_CHILD <- unrel[[col_name_child]]
  
  # Define model
  Mediation_model <- ' # PGS (intercept & variance)
                      prs_MUM ~~ prs_MUM
                      prs_DAD ~~ prs_DAD
                      prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ prs_MUM 
                                   
                      #covariate effects (time invariant)
                      eas_emo_c_3yr  ~ KJONN
              
                      # time-invariant covariate (intercept & variance)
                      KJONN ~~ KJONN
                      KJONN ~ 1
                      
              #direct effects
              eas_emo_c_3yr ~ c*prs_MUM 
              eas_emo_c_3yr ~ f*prs_DAD              
              
              #mediator
              prs_CHILD ~ a*prs_MUM 
              prs_CHILD ~ d*prs_DAD

              eas_emo_c_3yr ~ b*prs_CHILD

              # indirect effects (maternal=a*b, paternal=d*b)
              ab := a*b
              db := d*b

              # total effects 
              total_mum := c + (a*b)
              total_dad := f + (d*b)
              '
  
  # Fit the model
  fitM <- sem(Mediation_model, data=unrel, estimator='ML')
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname//Gen Nurture/Results")
write.csv(Results, file="lavaan_eas3_unrelated.csv", row.names = FALSE, quote=F)

##EAS Emotionality 5 years
Results <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  unrel$prs_MUM <- unrel[[col_name_mum]]
  unrel$prs_DAD <- unrel[[col_name_dad]]
  unrel$prs_CHILD <- unrel[[col_name_child]]
  
  # Define model
  Mediation_model <- ' # PGS (intercept & variance)
                      prs_MUM ~~ prs_MUM
                      prs_DAD ~~ prs_DAD
                      prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ prs_MUM 
                                   
                      #covariate effects (time invariant)
                      eas_emo_c_5yr  ~ KJONN
              
                      # time-invariant covariate (intercept & variance)
                      KJONN ~~ KJONN
                      KJONN ~ 1
                      
              #direct effects
              eas_emo_c_5yr ~ c*prs_MUM 
              eas_emo_c_5yr ~ f*prs_DAD              
              
              #mediator
              prs_CHILD ~ a*prs_MUM 
              prs_CHILD ~ d*prs_DAD

              eas_emo_c_5yr ~ b*prs_CHILD

              # indirect effects (maternal=a*b, paternal=d*b)
              ab := a*b
              db := d*b

              # total effects 
              total_mum := c + (a*b)
              total_dad := f + (d*b)
              '
  
  # Fit the model
  fitM <- sem(Mediation_model, data=unrel, estimator='ML')
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname//Gen Nurture/Results")
write.csv(Results, file="lavaan_eas5_unrelated.csv", row.names = FALSE, quote=F)


###################################################################################
#####Unrelated trios
##Trajectory models for CBCL
##################################################################################

##CBCL Internalising trajectories
Results <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  unrel$prs_MUM <- unrel[[col_name_mum]]
  unrel$prs_DAD <- unrel[[col_name_dad]]
  unrel$prs_CHILD <- unrel[[col_name_child]]
  
  # Define model
  Trajectory_mediation_model <- ' 
              #Growth parameters (latent variables)
                      i1 =~ 1*cbcl_int_c_18m + 1*cbcl_int_c_3yr + 1*cbcl_int_c_5yr 
                      s1 =~ 0*cbcl_int_c_18m + 1.5*cbcl_int_c_3yr + 3.5*cbcl_int_c_5yr 

                      #Obs variable variance
                      cbcl_int_c_18m ~~ cbcl_int_c_18m
                      cbcl_int_c_3yr ~~ cbcl_int_c_3yr
                      cbcl_int_c_5yr ~~ cbcl_int_c_5yr

                      #Growth parameter (co)variances
                      i1 ~~ i1
                      s1 ~~ s1
                      i1 ~~ s1

                      #Obs variable intercepts (fixed to 0)
                      cbcl_int_c_18m ~ 0*1 
                      cbcl_int_c_3yr ~ 0*1 
                      cbcl_int_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i1 ~ 1
                      s1 ~ 1
                      
                      # PGS (intercept & variance)
                      prs_MUM ~~ prs_MUM
                      prs_DAD ~~ prs_DAD
                      prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ prs_MUM 
          
              
              ##Effects on the intercept/slope
             #direct effects
              s1 ~ cs*prs_MUM 
              s1 ~ fs*prs_DAD 
              i1 ~ ci*prs_MUM 
              i1 ~ fi*prs_DAD
              
              #covariate effects (time invariant)
              i1 ~ KJONN
              s1 ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator
              prs_CHILD ~ a*prs_MUM 
              prs_CHILD ~ d*prs_DAD

              s1 ~ bs*prs_CHILD
              i1 ~ bi*prs_CHILD
              
              # indirect effects (maternal=a*b, paternal=d*b)
              abs := a*bs
              dbs := d*bs
              abi := a*bi
              dbi := d*bi

              # total effects 
              total_mum_s1 := cs + abs
              total_dad_s1 := fs + dbs
              total_mum_i1 := ci + abi
              total_dad_i1 := fi + dbi 
              '
  
  # Fit the model
  fitM <- sem(Trajectory_mediation_model, data=unrel, estimator='ML')
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname//Gen Nurture/Results")
write.csv(Results, file="lavaan_int_traj_unrelated.csv", row.names = FALSE, quote=F)



##CBCL Externalising trajectories
Results <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  unrel$prs_MUM <- unrel[[col_name_mum]]
  unrel$prs_DAD <- unrel[[col_name_dad]]
  unrel$prs_CHILD <- unrel[[col_name_child]]
  
  # Define model
  Trajectory_mediation_model <- ' 
              #Growth parameters (latent variables)
                      i1 =~ 1*cbcl_ext_c_18m + 1*cbcl_ext_c_3yr + 1*cbcl_ext_c_5yr 
                      s1 =~ 0*cbcl_ext_c_18m + 1.5*cbcl_ext_c_3yr + 3.5*cbcl_ext_c_5yr 

                      #Obs variable variance
                      cbcl_ext_c_18m ~~ cbcl_ext_c_18m
                      cbcl_ext_c_3yr ~~ cbcl_ext_c_3yr
                      cbcl_ext_c_5yr ~~ cbcl_ext_c_5yr

                      #Growth parameter (co)variances
                      i1 ~~ i1
                      s1 ~~ s1
                      i1 ~~ s1

                      #Obs variable intercepts (fixed to 0)
                      cbcl_ext_c_18m ~ 0*1 
                      cbcl_ext_c_3yr ~ 0*1 
                      cbcl_ext_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i1 ~ 1
                      s1 ~ 1
                      
                      # PGS (intercept & variance)
                      prs_MUM ~~ prs_MUM
                      prs_DAD ~~ prs_DAD
                      prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ prs_MUM 
          
              
              ##Effects on the intercept/slope
             #direct effects
              s1 ~ cs*prs_MUM 
              s1 ~ fs*prs_DAD 
              i1 ~ ci*prs_MUM 
              i1 ~ fi*prs_DAD
              
              #covariate effects (time invariant)
              i1 ~ KJONN
              s1 ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator
              prs_CHILD ~ a*prs_MUM 
              prs_CHILD ~ d*prs_DAD

              s1 ~ bs*prs_CHILD
              i1 ~ bi*prs_CHILD
              
              # indirect effects (maternal=a*b, paternal=d*b)
              abs := a*bs
              dbs := d*bs
              abi := a*bi
              dbi := d*bi

              # total effects 
              total_mum_s1 := cs + abs
              total_dad_s1 := fs + dbs
              total_mum_i1 := ci + abi
              total_dad_i1 := fi + dbi 
              '
  
  # Fit the model
  fitM <- sem(Trajectory_mediation_model, data=unrel, estimator='ML')
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname//Gen Nurture/Results")
write.csv(Results, file="lavaan_ext_traj_unrelated.csv", row.names = FALSE, quote=F)




##EAS Emotionality trajectories
Results <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  unrel$prs_MUM <- unrel[[col_name_mum]]
  unrel$prs_DAD <- unrel[[col_name_dad]]
  unrel$prs_CHILD <- unrel[[col_name_child]]
  
  # Define model
  Trajectory_mediation_model <- ' 
              #Growth parameters (latent variables)
                      i1 =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s1 =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

                      #Growth parameter (co)variances
                      i1 ~~ i1
                      s1 ~~ s1
                      i1 ~~ s1

                      #Obs variable intercepts (fixed to 0)
                      eas_emo_c_18m ~ 0*1 
                      eas_emo_c_3yr ~ 0*1 
                      eas_emo_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i1 ~ 1
                      s1 ~ 1
                      
                      # PGS (intercept & variance)
                      prs_MUM ~~ prs_MUM
                      prs_DAD ~~ prs_DAD
                      prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ prs_MUM 
          
              
              ##Effects on the intercept/slope
             #direct effects
              s1 ~ cs*prs_MUM 
              s1 ~ fs*prs_DAD 
              i1 ~ ci*prs_MUM 
              i1 ~ fi*prs_DAD
              
              #covariate effects (time invariant)
              i1 ~ KJONN
              s1 ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator
              prs_CHILD ~ a*prs_MUM 
              prs_CHILD ~ d*prs_DAD

              s1 ~ bs*prs_CHILD
              i1 ~ bi*prs_CHILD
              
              # indirect effects (maternal=a*b, paternal=d*b)
              abs := a*bs
              dbs := d*bs
              abi := a*bi
              dbi := d*bi

              # total effects 
              total_mum_s1 := cs + abs
              total_dad_s1 := fs + dbs
              total_mum_i1 := ci + abi
              total_dad_i1 := fi + dbi 
              '
  
  # Fit the model
  fitM <- sem(Trajectory_mediation_model, data=unrel, estimator='ML')
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname//Gen Nurture/Results")
write.csv(Results, file="lavaan_eas_traj_unrelated.csv", row.names = FALSE, quote=F)

