##############################################################
##Running genetic nurture analysis
#In this script, I run the trio PGS analysis 
#Robyn Wootton 
#Begun August 2022, Checked Jan24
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

##Laurie - this is how I think it should have been done...
#get max and unique N for these models
rel$count_NA <- rowSums(is.na(rel[c(7:12, 18:20, 52)]))
table(rel$count_NA)
#no-one has all variables missing, so just count the genotypes now for each in trio
fathers <- rel
fathers <- subset(fathers, complete.cases(fathers$mdd2019.pgs.pc_DAD))
fathers <- fathers[order(fathers$f_id, decreasing=TRUE),]
fathers <- fathers[!duplicated(fathers$f_id),]
#53,032 fathers included
mothers <- rel
mothers <- subset(mothers, complete.cases(mothers$mdd2019.pgs.pc_MUM))
mothers <- mothers[order(mothers$m_id, decreasing=TRUE),]
mothers <- mothers[!duplicated(mothers$m_id),]
#77,216 mothers included
child <- rel
colnames(child)
child$count_NA <- rowSums(is.na(rel[c(7:12, 18:20, 52, 122)])) #check that they have at least one out of outcomes, sex or genotype
table(child$count_NA) #everyone has at least one var
#113,276 children (previously 113,322)

#################################
##CBCL Internalising trajectories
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
  
  
  
  # Define model with maternal and paternal allowed to vary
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE, rsquare=T))
 
  # Define model with maternal and paternal nurture intercepts constrained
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
              i1 ~ ci*prs_DAD
              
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
              total_dad_i1 := ci + dbi
              

              '
  
  # Fit the model
  fitM_int_cons <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  comp <- anova(fitM, fitM_int_cons)
  int_p <- comp$`Pr(>Chisq)`[2]
 
# Define model with maternal and paternal nurture slopes constrained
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
              s1 ~ cs*prs_DAD 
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
              total_dad_s1 := cs + dbs
              total_mum_i1 := ci + abi
              total_dad_i1 := fi + dbi
              

              '
  
  # Fit the model
  fitM_s_cons <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE) 
comp <- anova(fitM, fitM_s_cons)
s_p <- comp$`Pr(>Chisq)`[2]

#get the fitstats from the main model and add on this p-value
fit <- lavInspect(fitM, "fit")[c(3:8, 38)]
r2 <-  lavInspect(fitM, "rsquare")
fit$PGS <- col_name
fit <- do.call(data.frame, fit)
fit$int_p <- int_p
fit$s_p <- s_p
Results_fit <- rbind(Results_fit, fit)
PE <- parameterEstimates(fitM)
PE$pgs <- col_name
colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
Results<-rbind(Results, PE)
colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_int_traj_related.csv", row.names = FALSE, quote=F)
write.csv(Results_fit, file="lavaan_int_traj_related_fitstats.csv", row.names = FALSE, quote=F)


rm(rel, fitM, fitM_s_cons, fitM_int_cons, PE, Results, Results_fit)

#################################
##CBCL Externalising trajectories

#Check NAs
rel <- rel_sex
colnames(rel)
rel$count_NA <- rowSums(is.na(rel[c(7:9,52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<4)
#This model uses data from 113,282 related individuals (previously 113,322)

#################################
##CBCL Externalising trajectories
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  
  
  # Define model with maternal and paternal nurture intercepts constrained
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
              i1 ~ ci*prs_DAD
              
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
              total_dad_i1 := ci + dbi
              

              '
  
  # Fit the model
  fitM_int_cons <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  comp <- anova(fitM, fitM_int_cons)
  int_p <- comp$`Pr(>Chisq)`[2]
  
  # Define model with maternal and paternal nurture slopes constrained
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
              s1 ~ cs*prs_DAD 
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
              total_dad_s1 := cs + dbs
              total_mum_i1 := ci + abi
              total_dad_i1 := fi + dbi
              

              '
  
  # Fit the model
  fitM_s_cons <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE) 
  comp <- anova(fitM, fitM_s_cons)
  s_p <- comp$`Pr(>Chisq)`[2]
  
  #get the fitstats from the main model and add on this p-value
  fit <- lavInspect(fitM, "fit")[c(3:8, 38)]
  r2 <-  lavInspect(fitM, "rsquare")
  fit$PGS <- col_name
  fit <- do.call(data.frame, fit)
  fit$int_p <- int_p
  fit$s_p <- s_p
  Results_fit <- rbind(Results_fit, fit)
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
}


summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_ext_traj_related.csv", row.names = FALSE, quote=F)
write.csv(Results_fit, file="lavaan_ext_traj_related_fitstats.csv", row.names = FALSE, quote=F)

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
##CBCL Emotionality/temperament  trajectories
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))

  # Define model with maternal and paternal nurture intercepts constrained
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
              i1 ~ ci*prs_DAD
              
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
              total_dad_i1 := ci + dbi
              

              '
  
  # Fit the model
  fitM_int_cons <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  comp <- anova(fitM, fitM_int_cons)
  int_p <- comp$`Pr(>Chisq)`[2]
  
  # Define model with maternal and paternal nurture slopes constrained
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
              s1 ~ cs*prs_DAD 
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
              total_dad_s1 := cs + dbs
              total_mum_i1 := ci + abi
              total_dad_i1 := fi + dbi
              

              '
  
  # Fit the model
  fitM_s_cons <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE) 
  comp <- anova(fitM, fitM_s_cons)
  s_p <- comp$`Pr(>Chisq)`[2]
  
  #get the fitstats from the main model and add on this p-value
  fit <- lavInspect(fitM, "fit")[c(3:8, 38)]
  r2 <-  lavInspect(fitM, "rsquare")
  fit$PGS <- col_name
  fit <- do.call(data.frame, fit)
  fit$int_p <- int_p
  fit$s_p <- s_p
  Results_fit <- rbind(Results_fit, fit)
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_eas_traj_related.csv", row.names = FALSE, quote=F)
write.csv(Results_fit, file="lavaan_eas_traj_related_fitstats.csv", row.names = FALSE, quote=F)

rm(rel, fitM, PE, Results, Results_fit)



###################################################################################
##Univariate models for the full sample
##################################################################################


##############
#Internalising at 18 months
library(lavaan)

#Check NAs
rel <- rel_sex
rel$count_NA <- rowSums(is.na(rel[c(10, 52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<2)
#This model uses data from 113,282 related individuals (previously 113,322)

#Run the model
Results <- c()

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
              cbcl_int_c_18m ~ c*prs_MUM 
              cbcl_int_c_18m ~ f*prs_DAD  
              
              #covariate effects (time invariant)
              cbcl_int_c_18m  ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
             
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_int18_related.csv", row.names = FALSE, quote=F)


rm(rel, fitM, PE, Results)


##############
#Internalising at 3 years
library(lavaan)

#Check NAs
rel <- rel_sex
rel$count_NA <- rowSums(is.na(rel[c(12, 52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<2)
#This model uses data from 113,322 related individuals

#Run the model
Results <- c()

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
              cbcl_int_c_3yr ~ c*prs_MUM 
              cbcl_int_c_3yr ~ f*prs_DAD  
              
              #covariate effects (time invariant)
              cbcl_int_c_3yr  ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
             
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_int3_related.csv", row.names = FALSE, quote=F)


rm(rel, fitM, PE, Results)


##############
#Internalising at 5 years
library(lavaan)

#Check NAs
rel <- rel_sex
rel$count_NA <- rowSums(is.na(rel[c(11, 52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<2)
#This model uses data from 113,282 related individuals (previously 113,322)

#Run the model
Results <- c()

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
              cbcl_int_c_5yr ~ c*prs_MUM 
              cbcl_int_c_5yr ~ f*prs_DAD  
              
              #covariate effects (time invariant)
              cbcl_int_c_5yr  ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
             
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_int5_related.csv", row.names = FALSE, quote=F)


rm(rel, fitM, PE, Results)


##############
#Externalising at 18 months
library(lavaan)

#Check NAs
rel <- rel_sex
rel$count_NA <- rowSums(is.na(rel[c(7, 52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<2)
#This model uses data from 113,282 related individuals (previously 113,322)

#Run the model
Results <- c()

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
              cbcl_ext_c_18m ~ c*prs_MUM 
              cbcl_ext_c_18m ~ f*prs_DAD  
              
              #covariate effects (time invariant)
              cbcl_ext_c_18m  ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
             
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_ext18_related.csv", row.names = FALSE, quote=F)


rm(rel, fitM, PE, Results)



##############
#Externalising at 3 years
library(lavaan)

#Check NAs
rel <- rel_sex
rel$count_NA <- rowSums(is.na(rel[c(9, 52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<2)
#This model uses data from 113,282 related individuals (previously 113,322)

#Run the model
Results <- c()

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
              cbcl_ext_c_3yr ~ c*prs_MUM 
              cbcl_ext_c_3yr ~ f*prs_DAD  
              
              #covariate effects (time invariant)
              cbcl_ext_c_3yr  ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
             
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_ext3_related.csv", row.names = FALSE, quote=F)


rm(rel, fitM, PE, Results)


##############
#Externalising at 5 years
library(lavaan)

#Check NAs
rel <- rel_sex
rel$count_NA <- rowSums(is.na(rel[c(8, 52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<2)
#This model uses data from 113,282 related individuals (previously 113,322)

#Run the model
Results <- c()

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
              cbcl_ext_c_5yr ~ c*prs_MUM 
              cbcl_ext_c_5yr ~ f*prs_DAD  
              
              #covariate effects (time invariant)
              cbcl_ext_c_5yr  ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
             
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_ext5_related.csv", row.names = FALSE, quote=F)


rm(rel, fitM, PE, Results)



##############
#Emotionality at 18 months
library(lavaan)

#Check NAs
rel <- rel_sex
rel$count_NA <- rowSums(is.na(rel[c(18, 52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<2)
#This model uses data from 113,282 related individuals (previously 113,322)

#Run the model
Results <- c()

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
              eas_emo_c_18m ~ c*prs_MUM 
              eas_emo_c_18m ~ f*prs_DAD  
              
              #covariate effects (time invariant)
              eas_emo_c_18m  ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
             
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_eas18_related.csv", row.names = FALSE, quote=F)


rm(rel, fitM, PE, Results)



##############
#Emotionality at 3 years
library(lavaan)

#Check NAs
rel <- rel_sex
rel$count_NA <- rowSums(is.na(rel[c(19, 52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<2)
#This model uses data from 113,282 related individuals (previously 113,322)

#Run the model
Results <- c()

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
              eas_emo_c_3yr ~ c*prs_MUM 
              eas_emo_c_3yr ~ f*prs_DAD  
              
              #covariate effects (time invariant)
              eas_emo_c_3yr  ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
             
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_eas3_related.csv", row.names = FALSE, quote=F)


rm(rel, fitM, PE, Results)


##############
#Emotionality at 5 years
library(lavaan)

#Check NAs
rel <- rel_sex
rel$count_NA <- rowSums(is.na(rel[c(20, 52)]))
table(rel$count_NA)
rel <- subset(rel, rel$count_NA<2)
#This model uses data from 113,282 related individuals (previously 113,322)

#Run the model
Results <- c()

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
              eas_emo_c_5yr ~ c*prs_MUM 
              eas_emo_c_5yr ~ f*prs_DAD  
              
              #covariate effects (time invariant)
              eas_emo_c_5yr  ~ KJONN
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
             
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_eas5_related.csv", row.names = FALSE, quote=F)


rm(rel, fitM, PE, Results)




##################################################################################
#################### Constraining assortative mating to be zero #################
#################################################################################

#doing this for the main models only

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
                      prs_DAD ~~ 0*prs_MUM 
          
              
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  fit <- lavInspect(fitM, "fit")[c(3:8, 38)]
  fit$PGS <- col_name
  fit <- do.call(data.frame, fit)
  Results_fit <- rbind(Results_fit, fit)
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_int_traj_related_am0.csv", row.names = FALSE, quote=F)
write.csv(Results_fit, file="lavaan_int_traj_related_fitstats_am0.csv", row.names = FALSE, quote=F)

rm(rel, fitM, PE, Results, Results_fit)

#Generate a table comparing fit stats
fitstats <- read.csv("/pathname/Gen Nurture/Results/lavaan_int_traj_related_fitstats.csv", header=T)
fitstats_am0 <- read.csv("/pathname/Gen Nurture/Results/lavaan_int_traj_related_fitstats_am0.csv", header=T)

#Table that compares the fit stats
fitstats$aic_uncons <- fitstats$aic
fitstats_am0$aic_cons <- fitstats_am0$aic
all_fit <- merge(fitstats, fitstats_am0, by="PGS", all=T)
all_fit <- subset(all_fit, select=c("PGS", "aic_uncons", "aic_cons"))
all_fit$diff <- all_fit$aic_uncons-all_fit$aic_cons 
#Save the model comparisons
write.csv(all_fit, "/pathname/Gen Nurture/Results/am_modelcompar_int.csv", row.names=F, quote=F)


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
                      prs_DAD ~~ 0*prs_MUM 
          
              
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  fit <- lavInspect(fitM, "fit")[c(3:8, 38)]
  fit$PGS <- col_name
  fit <- do.call(data.frame, fit)
  Results_fit <- rbind(Results_fit, fit)
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_ext_traj_related_am0.csv", row.names = FALSE, quote=F)
write.csv(Results_fit, file="lavaan_ext_traj_related_fitstats_am0.csv", row.names = FALSE, quote=F)

rm(rel, fitM, PE, Results, Results_fit)

#Generate a table comparing fit stats
fitstats <- read.csv("/pathname/Gen Nurture/Results/lavaan_ext_traj_related_fitstats.csv", header=T)
fitstats_am0 <- read.csv("/pathname/Gen Nurture/Results/lavaan_ext_traj_related_fitstats_am0.csv", header=T)

#Table that compares the fit stats
fitstats$aic_uncons <- fitstats$aic
fitstats_am0$aic_cons <- fitstats_am0$aic
all_fit <- merge(fitstats, fitstats_am0, by="PGS", all=T)
all_fit <- subset(all_fit, select=c("PGS", "aic_uncons", "aic_cons"))
all_fit$diff <- all_fit$aic_uncons-all_fit$aic_cons 
#Save the model comparisons
write.csv(all_fit, "/pathname/Gen Nurture/Results/am_modelcompar_ext.csv", row.names=F, quote=F)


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
                      prs_DAD ~~ 0*prs_MUM 
          
              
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
  fitM <- sem(Trajectory_mediation_model, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
  print(summary(fitM, standardized=TRUE, ci=TRUE))
  fit <- lavInspect(fitM, "fit")[c(3:8, 38)]
  fit$PGS <- col_name
  fit <- do.call(data.frame, fit)
  Results_fit <- rbind(Results_fit, fit)
  PE <- parameterEstimates(fitM)
  PE$pgs <- col_name
  colnames(PE) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  Results<-rbind(Results, PE)
  colnames(Results) <- c("lhs", "op", "rhs", "label", "est", "se", "z", "pvalue", "ci.lower", "ci.upper", "PGS")
  
}

summary(rel)

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="lavaan_eas_traj_related_am0.csv", row.names = FALSE, quote=F)
write.csv(Results_fit, file="lavaan_eas_traj_related_fitstats_am0.csv", row.names = FALSE, quote=F)

rm(rel, fitM, PE, Results, Results_fit)

#Generate a table comparing fit stats
fitstats <- read.csv("/pathname/Gen Nurture/Results/lavaan_eas_traj_related_fitstats.csv", header=T)
fitstats_am0 <- read.csv("/pathname/Gen Nurture/Results/lavaan_eas_traj_related_fitstats_am0.csv", header=T)

#Table that compares the fit stats
fitstats$aic_uncons <- fitstats$aic
fitstats_am0$aic_cons <- fitstats_am0$aic
all_fit <- merge(fitstats, fitstats_am0, by="PGS", all=T)
all_fit <- subset(all_fit, select=c("PGS", "aic_uncons", "aic_cons"))
all_fit$diff <- all_fit$aic_uncons-all_fit$aic_cons 
#Save the model comparisons
write.csv(all_fit, "/pathname/Gen Nurture/Results/am_modelcompar_eas.csv", row.names=F, quote=F)




 

