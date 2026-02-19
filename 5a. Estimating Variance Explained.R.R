##############################################################
##Running genetic nurture analysis
#In this script, I run the trio PGS analysis, estimating the variance explained by GT and GN 
#Robyn Wootton with (LOTS OF) help from Leo
#May 2024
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
#we will use the related individuals and account for relatedness using FIML
rel <- read.csv("/pathname/Gen Nurture/Data/gen_nurture_dataset_082023_related.csv", header=TRUE)
#we also do not subset to full trios because fiml will account for missingness

##############################################################
## Load in Phenotypes
##############################################################
#check which sex has more missingness
summary(rel$KJONN) #691 NAs
summary(rel$SEX_CHILD) #37694 NAs

cor.test(rel$KJONN, rel$SEX_CHILD)

#Alex has suggested that I just use KJONN to limit missingness (and very highly correlated)
#And say that sex was as defined by the medical birth registry (essentially sex assigned at birth by nurse based on genitals)
rel_sex <- rel

###################################################################################
#Trying to run on the full dataset
##Trajectory models for CBCL
##################################################################################
library(lavaan)


#Check NAs
rel <- rel_sex
colnames(rel)
rel$count_NA <- rowSums(is.na(rel[c(10:12, 52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<4)
#This model uses data from 113,276 related individuals (previously 113,322)
 

##################################################################################
################ Calculating R2 for each component ###############################
##########   (with assortative mating constrained to be zero)    #################
#################################################################################

##This is all with Leo's help
#doing this for the main models only
##NOTE. for this, we have constrained assortative mating to zero
##and we have not included KJONN

#################################
##CBCL Internalising trajectories

#Check NAs
rel <- rel_sex
colnames(rel)
rel$count_NA <- rowSums(is.na(rel[c(10:12,52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<4)
#This model uses data from 113,282 related individuals (previously 113,322)

#################################
##CBCL Internalising trajectories
Results <- c()

# rel$cbcl_int_c_18m <- scale(rel$cbcl_int_c_18m)
# rel$cbcl_int_c_3yr <- scale(rel$cbcl_int_c_3yr)
# rel$cbcl_int_c_5yr <- scale(rel$cbcl_int_c_5yr)


for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  rel$prs_MUM <- rel[[col_name_mum]]
  rel$prs_DAD <- rel[[col_name_dad]]
  rel$prs_CHILD <- rel[[col_name_child]]
  
  # Define model
  Trajectory_mediation_model <- ' 
                #Growth parameters (latent variables)
                      i1 =~ 1*cbcl_int_c_18m + 1*cbcl_int_c_3yr + 1*cbcl_int_c_5yr 
                      s1 =~ 0*cbcl_int_c_18m + 1.5*cbcl_int_c_3yr + 3.5*cbcl_int_c_5yr 

                      #Obs variable variance
                      cbcl_int_c_18m ~~ cbcl_int_c_18m
                      cbcl_int_c_3yr ~~ cbcl_int_c_3yr
                      cbcl_int_c_5yr ~~ cbcl_int_c_5yr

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
                      #prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ 0*prs_MUM 
                      
                      #Growth parameter (co)variances
                      #define the residual variance in intercept and slope
                      i1 ~~ resInt*i1
                      s1 ~~ resVarSlope*s1
                      i1 ~~ s1

              
              ##Effects on the intercept/slope
              #direct effects of mediation = genetic nurture
              s1 ~ ms*prs_MUM 
              s1 ~ fs*prs_DAD 
              i1 ~ mi*prs_MUM 
              i1 ~ fi*prs_DAD
              
              #covariate effects (time invariant)
              #i1 ~ KJONN
              #s1 ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             #KJONN ~~ KJONN
             #KJONN ~ 1
              
              #mediator
              prs_CHILD ~ m*prs_MUM 
              prs_CHILD ~ f*prs_DAD

              s1 ~ cs*prs_CHILD
              i1 ~ ci*prs_CHILD
              
              # Genetic Transmission (maternal=m*c, paternal=f*c)
              gt_m_s := m*cs
              gt_f_s := f*cs
              gt_m_i := m*ci
              gt_f_i := f*ci

              # total effects 
              total_mum_s1 := ms + gt_m_s
              total_dad_s1 := fs + gt_f_s
              total_mum_i1 := mi + gt_m_i
              total_dad_i1 := fi + gt_f_i
              
              
              # Residual variance of PGS
              prs_CHILD ~~ ResVarG*prs_CHILD
              
              # R2 for GT and GN for each parent separately (intercept)
              r2_gn_f_i := (fi^2) / ((fi^2)+resInt)
              r2_gt_f_i := (gt_f_i^2) / ((gt_f_i^2)+resInt)
              r2_gn_m_i := (mi^2) / ((mi^2)+resInt)
              r2_gt_m_i := (gt_m_i^2) / ((gt_m_i^2)+resInt)
              r2_total_i := ((gt_f_i)^2 + (gt_m_i)^2 + 2*gt_f_i*fi + 2*gt_m_i*mi + ci^2*ResVarG + fi^2 + mi^2) / (((gt_f_i)^2 + (gt_m_i)^2 + 2*gt_f_i*fi + 2*gt_m_i*mi + ci^2*ResVarG + fi^2 + mi^2)+resInt)
              
               # R2 for GT and GN for each parent separately (slope)
              r2_gn_f_s := (fs^2) / ((fs^2)+resVarSlope)
              r2_gt_f_s := (gt_f_s^2) / ((gt_f_s^2)+resVarSlope)
              r2_gn_m_s := (ms^2) / ((ms^2)+resVarSlope)
              r2_gt_m_s := (gt_m_s^2) / ((gt_m_s^2)+resVarSlope)
              r2_total_s := ((gt_f_s)^2 + (gt_m_s)^2 + 2*gt_f_s*fs + 2*gt_m_s*ms + cs^2*ResVarG + fs^2 + ms^2) / (((gt_f_s)^2 + (gt_m_s)^2 + 2*gt_f_s*fs + 2*gt_m_s*ms + cs^2*ResVarG + fs^2 + ms^2)+resVarSlope)
              
  '
  
  # Fit the model
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE, rsquare=T))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}


setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_int_traj_related_r2.csv", row.names = FALSE, quote=F)

rm(rel, fitM, PE, Results, Results_fit)


#################################
##CBCL Externalising trajectories

#Check NAs
rel <- rel_sex
rel$count_NA <- rowSums(is.na(rel[c(7:9,52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<4)
#This model uses data from 113,282 related individuals (previously 113,322)

#################################
##CBCL Exteralising trajectories
Results <- c()
Results_fit <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  rel$prs_MUM <- rel[[col_name_mum]]
  rel$prs_DAD <- rel[[col_name_dad]]
  rel$prs_CHILD <- rel[[col_name_child]]
  

  # Define model
  Trajectory_mediation_model <- ' 
                #Growth parameters (latent variables)
                      i1 =~ 1*cbcl_ext_c_18m + 1*cbcl_ext_c_3yr + 1*cbcl_ext_c_5yr 
                      s1 =~ 0*cbcl_ext_c_18m + 1.5*cbcl_ext_c_3yr + 3.5*cbcl_ext_c_5yr 

                      #Obs variable variance
                      cbcl_ext_c_18m ~~ cbcl_ext_c_18m
                      cbcl_ext_c_3yr ~~ cbcl_ext_c_3yr
                      cbcl_ext_c_5yr ~~ cbcl_ext_c_5yr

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
                      #prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ 0*prs_MUM 
                      
                      #Growth parameter (co)variances
                      #define the residual variance in intercept and slope
                      i1 ~~ resInt*i1
                      s1 ~~ resVarSlope*s1
                      i1 ~~ s1

              
              ##Effects on the intercept/slope
              #direct effects of mediation = genetic nurture
              s1 ~ ms*prs_MUM 
              s1 ~ fs*prs_DAD 
              i1 ~ mi*prs_MUM 
              i1 ~ fi*prs_DAD
              
              #covariate effects (time invariant)
              #i1 ~ KJONN
              #s1 ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             #KJONN ~~ KJONN
             #KJONN ~ 1
              
              #mediator
              prs_CHILD ~ m*prs_MUM 
              prs_CHILD ~ f*prs_DAD

              s1 ~ cs*prs_CHILD
              i1 ~ ci*prs_CHILD
              
              # Genetic Transmission (maternal=m*c, paternal=f*c)
              gt_m_s := m*cs
              gt_f_s := f*cs
              gt_m_i := m*ci
              gt_f_i := f*ci

              # total effects 
              total_mum_s1 := ms + gt_m_s
              total_dad_s1 := fs + gt_f_s
              total_mum_i1 := mi + gt_m_i
              total_dad_i1 := fi + gt_f_i
              
              
              # Residual variance of PGS
              prs_CHILD ~~ ResVarG*prs_CHILD
              
              # R2 for GT and GN for each parent separately (intercept)

              r2_gn_f_i := (fi^2) / ((fi^2)+resInt)
              r2_gt_f_i := (gt_f_i^2) / ((gt_f_i^2)+resInt)
              r2_gn_m_i := (mi^2) / ((mi^2)+resInt)
              r2_gt_m_i := (gt_m_i^2) / ((gt_m_i^2)+resInt)
              r2_total_i := ((gt_f_i)^2 + (gt_m_i)^2 + 2*gt_f_i*fi + 2*gt_m_i*mi + ci^2*ResVarG + fi^2 + mi^2) / (((gt_f_i)^2 + (gt_m_i)^2 + 2*gt_f_i*fi + 2*gt_m_i*mi + ci^2*ResVarG + fi^2 + mi^2)+resInt)
                
                # R2 for GT and GN for each parent separately (slope)
              r2_gn_f_s := (fs^2) / ((fs^2)+resVarSlope)
              r2_gt_f_s := (gt_f_s^2) / ((gt_f_s^2)+resVarSlope)
              r2_gn_m_s := (ms^2) / ((ms^2)+resVarSlope)
              r2_gt_m_s := (gt_m_s^2) / ((gt_m_s^2)+resVarSlope)
              r2_total_s := ((gt_f_s)^2 + (gt_m_s)^2 + 2*gt_f_s*fs + 2*gt_m_s*ms + cs^2*ResVarG + fs^2 + ms^2) / (((gt_f_s)^2 + (gt_m_s)^2 + 2*gt_f_s*fs + 2*gt_m_s*ms + cs^2*ResVarG + fs^2 + ms^2)+resVarSlope)
              
  '
  
  # Fit the model
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE, rsquare=T))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_ext_traj_related_r2.csv", row.names = FALSE, quote=F)

rm(rel, fitM, PE, Results, Results_fit)


#################################
##EAS Emotionality trajectories

#Check NAs
rel <- rel_sex
colnames(rel)
rel$count_NA <- rowSums(is.na(rel[c(18:20,52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<4)
#This model uses data from 113,282 related individuals (previously 113,322)

#################################
##EAS Emotionality trajectories
Results <- c()
Results_fit <- c()

for (col_name in c("mdd2019.pgs.pc_", "wb_gwama.pgs.pc_", "pos_aff.pgs.pc_","life_sat.pgs.pc_","anxd.pgs.pc_", "neurot2018.pgs.pc_")){
  
  #create the correct colnames for mum/dad/child
  col_name_mum <- paste0(col_name, "MUM")
  col_name_dad <- paste0(col_name, "DAD")
  col_name_child <- paste0(col_name, "CHILD")
  #PGS are already regressed for 20 PCs, gentoype batch and imputation batch
  rel$prs_MUM <- rel[[col_name_mum]]
  rel$prs_DAD <- rel[[col_name_dad]]
  rel$prs_CHILD <- rel[[col_name_child]]

  
  # Define model
  Trajectory_mediation_model <- ' 
                #Growth parameters (latent variables)
                      i1 =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s1 =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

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
                      #prs_CHILD ~~ prs_CHILD
                      prs_MUM ~ 1
                      prs_DAD ~ 1
                      prs_CHILD ~ 1
                      
                      # PGS covariance
                      prs_DAD ~~ 0*prs_MUM 
                      
                      #Growth parameter (co)variances
                      #define the residual variance in intercept and slope
                      i1 ~~ resInt*i1
                      s1 ~~ resVarSlope*s1
                      i1 ~~ s1

              
              ##Effects on the intercept/slope
              #direct effects of mediation = genetic nurture
              s1 ~ ms*prs_MUM 
              s1 ~ fs*prs_DAD 
              i1 ~ mi*prs_MUM 
              i1 ~ fi*prs_DAD
              
              #covariate effects (time invariant)
              #i1 ~ KJONN
              #s1 ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             #KJONN ~~ KJONN
             #KJONN ~ 1
              
              #mediator
              prs_CHILD ~ m*prs_MUM 
              prs_CHILD ~ f*prs_DAD

              s1 ~ cs*prs_CHILD
              i1 ~ ci*prs_CHILD
              
              # Genetic Transmission (maternal=m*c, paternal=f*c)
              gt_m_s := m*cs
              gt_f_s := f*cs
              gt_m_i := m*ci
              gt_f_i := f*ci

              # total effects 
              total_mum_s1 := ms + gt_m_s
              total_dad_s1 := fs + gt_f_s
              total_mum_i1 := mi + gt_m_i
              total_dad_i1 := fi + gt_f_i
              
              
              # Residual variance of PGS
              prs_CHILD ~~ ResVarG*prs_CHILD
              
              # R2 for GT and GN for each parent separately (intercept)

              r2_gn_f_i := (fi^2) / ((fi^2)+resInt)
              r2_gt_f_i := (gt_f_i^2) / ((gt_f_i^2)+resInt)
              r2_gn_m_i := (mi^2) / ((mi^2)+resInt)
              r2_gt_m_i := (gt_m_i^2) / ((gt_m_i^2)+resInt)
              r2_total_i := ((gt_f_i)^2 + (gt_m_i)^2 + 2*gt_f_i*fi + 2*gt_m_i*mi + ci^2*ResVarG + fi^2 + mi^2) / (((gt_f_i)^2 + (gt_m_i)^2 + 2*gt_f_i*fi + 2*gt_m_i*mi + ci^2*ResVarG + fi^2 + mi^2)+resInt)
              
                # R2 for GT and GN for each parent separately (slope)
              r2_gn_f_s := (fs^2) / ((fs^2)+resVarSlope)
              r2_gt_f_s := (gt_f_s^2) / ((gt_f_s^2)+resVarSlope)
              r2_gn_m_s := (ms^2) / ((ms^2)+resVarSlope)
              r2_gt_m_s := (gt_m_s^2) / ((gt_m_s^2)+resVarSlope)
              r2_total_s := ((gt_f_s)^2 + (gt_m_s)^2 + 2*gt_f_s*fs + 2*gt_m_s*ms + cs^2*ResVarG + fs^2 + ms^2) / (((gt_f_s)^2 + (gt_m_s)^2 + 2*gt_f_s*fs + 2*gt_m_s*ms + cs^2*ResVarG + fs^2 + ms^2)+resVarSlope)
              
  '
  
  # Fit the model
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE, rsquare=T))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_eas_traj_related_r2.csv", row.names = FALSE, quote=F)

rm(rel, fitM, PE, Results, Results_fit)














