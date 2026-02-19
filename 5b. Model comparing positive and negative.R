##############################################################
##Are genetic nurture effects for positive and negative MH traits equal?
#In this script, I create one giant model that simultaneously estimates all MH traits
#Then I gradually constrain to test if positive GN is sig greater than negative GN
#Robyn Wootton 
#Jan 2025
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
rel <- read.csv("/pathname/Data/gen_nurture_dataset_082023_related.csv", header=TRUE)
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

###################################################################################
#In order to compare positive and negative mental health, they need to be in the same direction
#So I am flipping the positive PGS effects
##################################################################################

#flip the positive PGS so all in the same direction
rel$wb_gwama.pgs.pc_CHILD <- -1*rel$wb_gwama.pgs.pc_CHILD
rel$wb_gwama.pgs.pc_DAD <- -1*rel$wb_gwama.pgs.pc_DAD
rel$wb_gwama.pgs.pc_MUM <- -1*rel$wb_gwama.pgs.pc_MUM
rel$pos_aff.pgs.pc_CHILD <- -1*rel$pos_aff.pgs.pc_CHILD
rel$pos_aff.pgs.pc_DAD <- -1*rel$pos_aff.pgs.pc_DAD
rel$pos_aff.pgs.pc_MUM <- -1*rel$pos_aff.pgs.pc_MUM
rel$life_sat.pgs.pc_CHILD <- -1*rel$life_sat.pgs.pc_CHILD
rel$life_sat.pgs.pc_DAD <- -1*rel$life_sat.pgs.pc_DAD
rel$life_sat.pgs.pc_MUM <- -1*rel$life_sat.pgs.pc_MUM

###############################################################################
######################    Internalising Traits      ###########################
###############################################################################
###############################################################################
#### Estimating the fully unconstrained model
###############################################################################
# Define model completely unconstrained 
Trajectory_mediation_model_uncons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*cbcl_int_c_18m + 1*cbcl_int_c_3yr + 1*cbcl_int_c_5yr 
                      s =~ 0*cbcl_int_c_18m + 1.5*cbcl_int_c_3yr + 3.5*cbcl_int_c_5yr 

                      #Obs variable variance
                      cbcl_int_c_18m ~~ cbcl_int_c_18m
                      cbcl_int_c_3yr ~~ cbcl_int_c_3yr
                      cbcl_int_c_5yr ~~ cbcl_int_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      cbcl_int_c_18m ~ 0*1 
                      cbcl_int_c_3yr ~ 0*1 
                      cbcl_int_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ cidep*mdd2019.pgs.pc_MUM 
              i ~ fidep*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ cianx*anxd.pgs.pc_MUM 
              i ~ fianx*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ cipos*pos_aff.pgs.pc_MUM 
              i ~ fipos*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ cils*life_sat.pgs.pc_MUM 
              i ~ fils*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ciwb*wb_gwama.pgs.pc_MUM 
              i ~ fiwb*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := cidep + abi_dep
              total_dad_idep := fidep + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := cianx + abi_anx
              total_dad_ianx := fianx + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := cipos + abi_pos
              total_dad_ipos := fipos + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := cils + abi_ls
              total_dad_ils := fils + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ciwb + abi_wb
              total_dad_iwb := fiwb + dbi_wb
              

              '

# Fit the model
fitM_uncons <- sem(Trajectory_mediation_model_uncons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_uncons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_uncons)


###############################################################################
#### Intercepts
### Constrain within MH domains to be the same
#### Check there is within-domain consistency 
###############################################################################
# Define model with within-domain MH constrained 
Trajectory_mediation_model_wd_int_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*cbcl_int_c_18m + 1*cbcl_int_c_3yr + 1*cbcl_int_c_5yr 
                      s =~ 0*cbcl_int_c_18m + 1.5*cbcl_int_c_3yr + 3.5*cbcl_int_c_5yr 

                      #Obs variable variance
                      cbcl_int_c_18m ~~ cbcl_int_c_18m
                      cbcl_int_c_3yr ~~ cbcl_int_c_3yr
                      cbcl_int_c_5yr ~~ cbcl_int_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      cbcl_int_c_18m ~ 0*1 
                      cbcl_int_c_3yr ~ 0*1 
                      cbcl_int_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ ci*mdd2019.pgs.pc_MUM 
              i ~ fi*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ ci*anxd.pgs.pc_MUM 
              i ~ fi*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ ci*neurot2018.pgs.pc_MUM 
              i ~ fi*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ ci2*pos_aff.pgs.pc_MUM 
              i ~ fi2*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ ci2*life_sat.pgs.pc_MUM 
              i ~ fi2*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ci2*wb_gwama.pgs.pc_MUM 
              i ~ fi2*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := ci + abi_dep
              total_dad_idep := fi + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := ci + abi_anx
              total_dad_ianx := fi + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := ci + abi_neu
              total_dad_ineu := fi + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := ci2 + abi_pos
              total_dad_ipos := fi2 + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := ci2 + abi_ls
              total_dad_ils := fi2 + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ci2 + abi_wb
              total_dad_iwb := fi2 + dbi_wb
              

              '

# Fit the model
fitM_wd_int_cons <- sem(Trajectory_mediation_model_wd_int_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_neg_int_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_neg_int_cons)

#Test whether this is significantly different from the fully unconstrained?
anova(fitM_uncons, fitM_wd_int_cons)
#p=0.22
#so there is no significant difference between the within-domain intercepts


###############################################################################
#### Intercepts
### Finally, constrain all intercepts to be the same
#### Check there is between-domain consistency 
###############################################################################
# Define model with all intercepts constrained 
Trajectory_mediation_model_int_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*cbcl_int_c_18m + 1*cbcl_int_c_3yr + 1*cbcl_int_c_5yr 
                      s =~ 0*cbcl_int_c_18m + 1.5*cbcl_int_c_3yr + 3.5*cbcl_int_c_5yr 

                      #Obs variable variance
                      cbcl_int_c_18m ~~ cbcl_int_c_18m
                      cbcl_int_c_3yr ~~ cbcl_int_c_3yr
                      cbcl_int_c_5yr ~~ cbcl_int_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      cbcl_int_c_18m ~ 0*1 
                      cbcl_int_c_3yr ~ 0*1 
                      cbcl_int_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ ci*mdd2019.pgs.pc_MUM 
              i ~ fi*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ ci*anxd.pgs.pc_MUM 
              i ~ fi*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ ci*neurot2018.pgs.pc_MUM 
              i ~ fi*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ ci*pos_aff.pgs.pc_MUM 
              i ~ fi*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ ci*life_sat.pgs.pc_MUM 
              i ~ fi*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ci*wb_gwama.pgs.pc_MUM 
              i ~ fi*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := ci + abi_dep
              total_dad_idep := fi + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := ci + abi_anx
              total_dad_ianx := fi + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := ci + abi_neu
              total_dad_ineu := fi + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := ci + abi_pos
              total_dad_ipos := fi + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := ci + abi_ls
              total_dad_ils := fi + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ci + abi_wb
              total_dad_iwb := fi + dbi_wb
              

              '

# Fit the model
fitM_int_cons <- sem(Trajectory_mediation_model_int_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_int_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_int_cons)

#Test whether this is significantly different from the model constrained within-domain
anova(fitM_wd_int_cons, fitM_int_cons)
#p=0.24
#so there is no significant difference between the positive and negative intercepts (because constraining them doesn't significantly change model fit)


###############################################################################
#### Slopes
#### First, constraining within-domain genetic nurture slopes
#### Testing within-domain similarity 
###############################################################################
# Define model where within-domain slopes are constrained 
Trajectory_mediation_model_wd_slop_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*cbcl_int_c_18m + 1*cbcl_int_c_3yr + 1*cbcl_int_c_5yr 
                      s =~ 0*cbcl_int_c_18m + 1.5*cbcl_int_c_3yr + 3.5*cbcl_int_c_5yr 

                      #Obs variable variance
                      cbcl_int_c_18m ~~ cbcl_int_c_18m
                      cbcl_int_c_3yr ~~ cbcl_int_c_3yr
                      cbcl_int_c_5yr ~~ cbcl_int_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      cbcl_int_c_18m ~ 0*1 
                      cbcl_int_c_3yr ~ 0*1 
                      cbcl_int_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ cidep*mdd2019.pgs.pc_MUM 
              i ~ fidep*mdd2019.pgs.pc_DAD
              s ~ cs*mdd2019.pgs.pc_MUM 
              s ~ fs*mdd2019.pgs.pc_DAD 
              i ~ cianx*anxd.pgs.pc_MUM 
              i ~ fianx*anxd.pgs.pc_DAD
              s ~ cs*anxd.pgs.pc_MUM 
              s ~ fs*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ cs*neurot2018.pgs.pc_MUM 
              s ~ fs*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cs2*pos_aff.pgs.pc_MUM 
              s ~ fs2*pos_aff.pgs.pc_DAD 
              i ~ cipos*pos_aff.pgs.pc_MUM 
              i ~ fipos*pos_aff.pgs.pc_DAD
              s ~ cs2*life_sat.pgs.pc_MUM 
              s ~ fs2*life_sat.pgs.pc_DAD 
              i ~ cils*life_sat.pgs.pc_MUM 
              i ~ fils*life_sat.pgs.pc_DAD
              s ~ cs2*wb_gwama.pgs.pc_MUM 
              s ~ fs2*wb_gwama.pgs.pc_DAD 
              i ~ ciwb*wb_gwama.pgs.pc_MUM 
              i ~ fiwb*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := cs + abs_dep
              total_dad_sdep := fs + dbs_dep
              total_mum_idep := cidep + abi_dep
              total_dad_idep := fidep + dbi_dep
              total_mum_sanx := cs + abs_anx
              total_dad_sanx := fs + dbs_anx
              total_mum_ianx := cianx + abi_anx
              total_dad_ianx := fianx + dbi_anx
              total_mum_sneu := cs + abs_neu
              total_dad_sneu := fs + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cs2 + abs_pos
              total_dad_spos := fs2 + dbs_pos
              total_mum_ipos := cipos + abi_pos
              total_dad_ipos := fipos + dbi_pos
              total_mum_sls := cs2 + abs_ls
              total_dad_sls := fs2 + dbs_ls
              total_mum_ils := cils + abi_ls
              total_dad_ils := fils + dbi_ls
              total_mum_swb := cs2 + abs_wb
              total_dad_swb := fs2 + dbs_wb
              total_mum_iwb := ciwb + abi_wb
              total_dad_iwb := fiwb + dbi_wb
              

              '

# Fit the model
fitM_wd_slop_cons <- sem(Trajectory_mediation_model_wd_slop_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_wd_slop_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_wd_slop_cons)

#Test whether that significantly worsens fit
anova(fitM_uncons, fitM_wd_slop_cons)
#p=0.39
#So there is no significant difference between models, so no within-domain variation in slope for negative PGS


###############################################################################
#### Slopes
#### Finally, constraining all genetic nurture slopes to be the same
#### Testing between-domain similarity 
###############################################################################
# Define model with slopes constrained 
Trajectory_mediation_model_slop_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*cbcl_int_c_18m + 1*cbcl_int_c_3yr + 1*cbcl_int_c_5yr 
                      s =~ 0*cbcl_int_c_18m + 1.5*cbcl_int_c_3yr + 3.5*cbcl_int_c_5yr 

                      #Obs variable variance
                      cbcl_int_c_18m ~~ cbcl_int_c_18m
                      cbcl_int_c_3yr ~~ cbcl_int_c_3yr
                      cbcl_int_c_5yr ~~ cbcl_int_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      cbcl_int_c_18m ~ 0*1 
                      cbcl_int_c_3yr ~ 0*1 
                      cbcl_int_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ cidep*mdd2019.pgs.pc_MUM 
              i ~ fidep*mdd2019.pgs.pc_DAD
              s ~ cs*mdd2019.pgs.pc_MUM 
              s ~ fs*mdd2019.pgs.pc_DAD 
              i ~ cianx*anxd.pgs.pc_MUM 
              i ~ fianx*anxd.pgs.pc_DAD
              s ~ cs*anxd.pgs.pc_MUM 
              s ~ fs*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ cs*neurot2018.pgs.pc_MUM 
              s ~ fs*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cs*pos_aff.pgs.pc_MUM 
              s ~ fs*pos_aff.pgs.pc_DAD 
              i ~ cipos*pos_aff.pgs.pc_MUM 
              i ~ fipos*pos_aff.pgs.pc_DAD
              s ~ cs*life_sat.pgs.pc_MUM 
              s ~ fs*life_sat.pgs.pc_DAD 
              i ~ cils*life_sat.pgs.pc_MUM 
              i ~ fils*life_sat.pgs.pc_DAD
              s ~ cs*wb_gwama.pgs.pc_MUM 
              s ~ fs*wb_gwama.pgs.pc_DAD 
              i ~ ciwb*wb_gwama.pgs.pc_MUM 
              i ~ fiwb*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := cs + abs_dep
              total_dad_sdep := fs + dbs_dep
              total_mum_idep := cidep + abi_dep
              total_dad_idep := fidep + dbi_dep
              total_mum_sanx := cs + abs_anx
              total_dad_sanx := fs + dbs_anx
              total_mum_ianx := cianx + abi_anx
              total_dad_ianx := fianx + dbi_anx
              total_mum_sneu := cs + abs_neu
              total_dad_sneu := fs + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cs + abs_pos
              total_dad_spos := fs + dbs_pos
              total_mum_ipos := cipos + abi_pos
              total_dad_ipos := fipos + dbi_pos
              total_mum_sls := cs + abs_ls
              total_dad_sls := fs + dbs_ls
              total_mum_ils := cils + abi_ls
              total_dad_ils := fils + dbi_ls
              total_mum_swb := cs + abs_wb
              total_dad_swb := fs + dbs_wb
              total_mum_iwb := ciwb + abi_wb
              total_dad_iwb := fiwb + dbi_wb
              

              '

# Fit the model
fitM_slop_cons <- sem(Trajectory_mediation_model_slop_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_slop_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_slop_cons)

#Test whether that significantly worsens fit compared to the within domain constraints
anova(fitM_wd_slop_cons, fitM_slop_cons)
#p=0.07
#So there is no significant difference between models, so no between-domain variation 




###############################################################################
######################    Externalising Traits      ###########################
###############################################################################
###############################################################################
#### Estimating the fully unconstrained model
###############################################################################
# Define model completely unconstrained 
Trajectory_mediation_model_uncons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*cbcl_ext_c_18m + 1*cbcl_ext_c_3yr + 1*cbcl_ext_c_5yr 
                      s =~ 0*cbcl_ext_c_18m + 1.5*cbcl_ext_c_3yr + 3.5*cbcl_ext_c_5yr 

                      #Obs variable variance
                      cbcl_ext_c_18m ~~ cbcl_ext_c_18m
                      cbcl_ext_c_3yr ~~ cbcl_ext_c_3yr
                      cbcl_ext_c_5yr ~~ cbcl_ext_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      cbcl_ext_c_18m ~ 0*1 
                      cbcl_ext_c_3yr ~ 0*1 
                      cbcl_ext_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ cidep*mdd2019.pgs.pc_MUM 
              i ~ fidep*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ cianx*anxd.pgs.pc_MUM 
              i ~ fianx*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ cipos*pos_aff.pgs.pc_MUM 
              i ~ fipos*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ cils*life_sat.pgs.pc_MUM 
              i ~ fils*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ciwb*wb_gwama.pgs.pc_MUM 
              i ~ fiwb*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := cidep + abi_dep
              total_dad_idep := fidep + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := cianx + abi_anx
              total_dad_ianx := fianx + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := cipos + abi_pos
              total_dad_ipos := fipos + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := cils + abi_ls
              total_dad_ils := fils + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ciwb + abi_wb
              total_dad_iwb := fiwb + dbi_wb
              

              '

# Fit the model
fitM_uncons <- sem(Trajectory_mediation_model_uncons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_uncons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_uncons)


###############################################################################
#### Intercepts
### Constrain within-domain MH to be the same
#### Check there is within-domain consistency 
###############################################################################
# Define model with within-domain MH constrained 
Trajectory_mediation_model_wd_int_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*cbcl_ext_c_18m + 1*cbcl_ext_c_3yr + 1*cbcl_ext_c_5yr 
                      s =~ 0*cbcl_ext_c_18m + 1.5*cbcl_ext_c_3yr + 3.5*cbcl_ext_c_5yr 

                      #Obs variable variance
                      cbcl_ext_c_18m ~~ cbcl_ext_c_18m
                      cbcl_ext_c_3yr ~~ cbcl_ext_c_3yr
                      cbcl_ext_c_5yr ~~ cbcl_ext_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      cbcl_ext_c_18m ~ 0*1 
                      cbcl_ext_c_3yr ~ 0*1 
                      cbcl_ext_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ ci*mdd2019.pgs.pc_MUM 
              i ~ fi*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ ci*anxd.pgs.pc_MUM 
              i ~ fi*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ ci*neurot2018.pgs.pc_MUM 
              i ~ fi*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ ci2*pos_aff.pgs.pc_MUM 
              i ~ fi2*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ ci2*life_sat.pgs.pc_MUM 
              i ~ fi2*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ci2*wb_gwama.pgs.pc_MUM 
              i ~ fi2*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := ci + abi_dep
              total_dad_idep := fi + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := ci + abi_anx
              total_dad_ianx := fi + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := ci + abi_neu
              total_dad_ineu := fi + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := ci2 + abi_pos
              total_dad_ipos := fi2 + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := ci2 + abi_ls
              total_dad_ils := fi2 + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ci2 + abi_wb
              total_dad_iwb := fi2 + dbi_wb
              

              '

# Fit the model
fitM_wd_int_cons <- sem(Trajectory_mediation_model_wd_int_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_wd_int_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_wd_int_cons)

#Test whether this is significantly different from the fully unconstrained?
anova(fitM_uncons, fitM_wd_int_cons)
#p=0.77
#so there is no significant difference between the intercepts for negative MH PGS


###############################################################################
#### Intercepts
### Finally, constrain all intercepts to be the same
#### Check there is between-domain consistency 
###############################################################################
# Define model with all intercepts constrained 
Trajectory_mediation_model_int_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*cbcl_ext_c_18m + 1*cbcl_ext_c_3yr + 1*cbcl_ext_c_5yr 
                      s =~ 0*cbcl_ext_c_18m + 1.5*cbcl_ext_c_3yr + 3.5*cbcl_ext_c_5yr 

                      #Obs variable variance
                      cbcl_ext_c_18m ~~ cbcl_ext_c_18m
                      cbcl_ext_c_3yr ~~ cbcl_ext_c_3yr
                      cbcl_ext_c_5yr ~~ cbcl_ext_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      cbcl_ext_c_18m ~ 0*1 
                      cbcl_ext_c_3yr ~ 0*1 
                      cbcl_ext_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ ci*mdd2019.pgs.pc_MUM 
              i ~ fi*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ ci*anxd.pgs.pc_MUM 
              i ~ fi*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ ci*neurot2018.pgs.pc_MUM 
              i ~ fi*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ ci*pos_aff.pgs.pc_MUM 
              i ~ fi*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ ci*life_sat.pgs.pc_MUM 
              i ~ fi*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ci*wb_gwama.pgs.pc_MUM 
              i ~ fi*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := ci + abi_dep
              total_dad_idep := fi + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := ci + abi_anx
              total_dad_ianx := fi + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := ci + abi_neu
              total_dad_ineu := fi + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := ci + abi_pos
              total_dad_ipos := fi + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := ci + abi_ls
              total_dad_ils := fi + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ci + abi_wb
              total_dad_iwb := fi + dbi_wb
              

              '

# Fit the model
fitM_int_cons <- sem(Trajectory_mediation_model_int_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_int_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_int_cons)

#Test whether this is significantly different from the fully unconstrained?
anova(fitM_wd_int_cons, fitM_int_cons)
#p=0.03
#so there is a significant difference between the positive and negative intercepts (because constraining them worsens model fit)


###############################################################################
#### Slopes
#### First, constraining within-domain genetic nurture slopes
#### Testing within-domain similarity 
###############################################################################
# Define model where within-domain slopes are constrained 
Trajectory_mediation_model_wd_slop_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*cbcl_ext_c_18m + 1*cbcl_ext_c_3yr + 1*cbcl_ext_c_5yr 
                      s =~ 0*cbcl_ext_c_18m + 1.5*cbcl_ext_c_3yr + 3.5*cbcl_ext_c_5yr 

                      #Obs variable variance
                      cbcl_ext_c_18m ~~ cbcl_ext_c_18m
                      cbcl_ext_c_3yr ~~ cbcl_ext_c_3yr
                      cbcl_ext_c_5yr ~~ cbcl_ext_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      cbcl_ext_c_18m ~ 0*1 
                      cbcl_ext_c_3yr ~ 0*1 
                      cbcl_ext_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ cidep*mdd2019.pgs.pc_MUM 
              i ~ fidep*mdd2019.pgs.pc_DAD
              s ~ cs*mdd2019.pgs.pc_MUM 
              s ~ fs*mdd2019.pgs.pc_DAD 
              i ~ cianx*anxd.pgs.pc_MUM 
              i ~ fianx*anxd.pgs.pc_DAD
              s ~ cs*anxd.pgs.pc_MUM 
              s ~ fs*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ cs*neurot2018.pgs.pc_MUM 
              s ~ fs*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cs2*pos_aff.pgs.pc_MUM 
              s ~ fs2*pos_aff.pgs.pc_DAD 
              i ~ cipos*pos_aff.pgs.pc_MUM 
              i ~ fipos*pos_aff.pgs.pc_DAD
              s ~ cs2*life_sat.pgs.pc_MUM 
              s ~ fs2*life_sat.pgs.pc_DAD 
              i ~ cils*life_sat.pgs.pc_MUM 
              i ~ fils*life_sat.pgs.pc_DAD
              s ~ cs2*wb_gwama.pgs.pc_MUM 
              s ~ fs2*wb_gwama.pgs.pc_DAD 
              i ~ ciwb*wb_gwama.pgs.pc_MUM 
              i ~ fiwb*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := cs + abs_dep
              total_dad_sdep := fs + dbs_dep
              total_mum_idep := cidep + abi_dep
              total_dad_idep := fidep + dbi_dep
              total_mum_sanx := cs + abs_anx
              total_dad_sanx := fs + dbs_anx
              total_mum_ianx := cianx + abi_anx
              total_dad_ianx := fianx + dbi_anx
              total_mum_sneu := cs + abs_neu
              total_dad_sneu := fs + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cs2 + abs_pos
              total_dad_spos := fs2 + dbs_pos
              total_mum_ipos := cipos + abi_pos
              total_dad_ipos := fipos + dbi_pos
              total_mum_sls := cs2 + abs_ls
              total_dad_sls := fs2 + dbs_ls
              total_mum_ils := cils + abi_ls
              total_dad_ils := fils + dbi_ls
              total_mum_swb := cs2 + abs_wb
              total_dad_swb := fs2 + dbs_wb
              total_mum_iwb := ciwb + abi_wb
              total_dad_iwb := fiwb + dbi_wb
              

              '

# Fit the model
fitM_wd_slop_cons <- sem(Trajectory_mediation_model_wd_slop_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_wd_slop_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_wd_slop_cons)

#Test whether that significantly worsens fit
anova(fitM_uncons, fitM_wd_slop_cons)
#p=0.75
#So there is no significant difference between models, so no within-domain variation in slope for negative PGS


###############################################################################
#### Slopes
#### Finally, constraining all genetic nurture slopes to be the same
#### Testing between-domain similarity 
###############################################################################
# Define model with slopes constrained 
Trajectory_mediation_model_slop_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*cbcl_ext_c_18m + 1*cbcl_ext_c_3yr + 1*cbcl_ext_c_5yr 
                      s =~ 0*cbcl_ext_c_18m + 1.5*cbcl_ext_c_3yr + 3.5*cbcl_ext_c_5yr 

                      #Obs variable variance
                      cbcl_ext_c_18m ~~ cbcl_ext_c_18m
                      cbcl_ext_c_3yr ~~ cbcl_ext_c_3yr
                      cbcl_ext_c_5yr ~~ cbcl_ext_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      cbcl_ext_c_18m ~ 0*1 
                      cbcl_ext_c_3yr ~ 0*1 
                      cbcl_ext_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ cidep*mdd2019.pgs.pc_MUM 
              i ~ fidep*mdd2019.pgs.pc_DAD
              s ~ cs*mdd2019.pgs.pc_MUM 
              s ~ fs*mdd2019.pgs.pc_DAD 
              i ~ cianx*anxd.pgs.pc_MUM 
              i ~ fianx*anxd.pgs.pc_DAD
              s ~ cs*anxd.pgs.pc_MUM 
              s ~ fs*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ cs*neurot2018.pgs.pc_MUM 
              s ~ fs*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cs*pos_aff.pgs.pc_MUM 
              s ~ fs*pos_aff.pgs.pc_DAD 
              i ~ cipos*pos_aff.pgs.pc_MUM 
              i ~ fipos*pos_aff.pgs.pc_DAD
              s ~ cs*life_sat.pgs.pc_MUM 
              s ~ fs*life_sat.pgs.pc_DAD 
              i ~ cils*life_sat.pgs.pc_MUM 
              i ~ fils*life_sat.pgs.pc_DAD
              s ~ cs*wb_gwama.pgs.pc_MUM 
              s ~ fs*wb_gwama.pgs.pc_DAD 
              i ~ ciwb*wb_gwama.pgs.pc_MUM 
              i ~ fiwb*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := cs + abs_dep
              total_dad_sdep := fs + dbs_dep
              total_mum_idep := cidep + abi_dep
              total_dad_idep := fidep + dbi_dep
              total_mum_sanx := cs + abs_anx
              total_dad_sanx := fs + dbs_anx
              total_mum_ianx := cianx + abi_anx
              total_dad_ianx := fianx + dbi_anx
              total_mum_sneu := cs + abs_neu
              total_dad_sneu := fs + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cs + abs_pos
              total_dad_spos := fs + dbs_pos
              total_mum_ipos := cipos + abi_pos
              total_dad_ipos := fipos + dbi_pos
              total_mum_sls := cs + abs_ls
              total_dad_sls := fs + dbs_ls
              total_mum_ils := cils + abi_ls
              total_dad_ils := fils + dbi_ls
              total_mum_swb := cs + abs_wb
              total_dad_swb := fs + dbs_wb
              total_mum_iwb := ciwb + abi_wb
              total_dad_iwb := fiwb + dbi_wb
              

              '

# Fit the model
fitM_slop_cons <- sem(Trajectory_mediation_model_slop_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_slop_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_slop_cons)

#Test whether that significantly worsens fit
anova(fitM_wd_slop_cons, fitM_slop_cons)
#p=0.006
#So there is a significant difference between models, so there is between-domain variation 



###############################################################################
######################    Irritable Temperaments    ###########################
###############################################################################
###############################################################################
#### Estimating the fully unconstrained model
###############################################################################
# Define model completely unconstrained 
Trajectory_mediation_model_uncons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      eas_emo_c_18m ~ 0*1 
                      eas_emo_c_3yr ~ 0*1 
                      eas_emo_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ cidep*mdd2019.pgs.pc_MUM 
              i ~ fidep*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ cianx*anxd.pgs.pc_MUM 
              i ~ fianx*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ cipos*pos_aff.pgs.pc_MUM 
              i ~ fipos*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ cils*life_sat.pgs.pc_MUM 
              i ~ fils*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ciwb*wb_gwama.pgs.pc_MUM 
              i ~ fiwb*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := cidep + abi_dep
              total_dad_idep := fidep + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := cianx + abi_anx
              total_dad_ianx := fianx + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := cipos + abi_pos
              total_dad_ipos := fipos + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := cils + abi_ls
              total_dad_ils := fils + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ciwb + abi_wb
              total_dad_iwb := fiwb + dbi_wb
              

              '

# Fit the model
fitM_uncons <- sem(Trajectory_mediation_model_uncons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_uncons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_uncons)


###############################################################################
#### Intercepts
### Constrain within-domain MH to be the same
#### Check there is within-domain consistency 
###############################################################################
# Define model with within-domain MH constrained 
Trajectory_mediation_model_wd_int_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      eas_emo_c_18m ~ 0*1 
                      eas_emo_c_3yr ~ 0*1 
                      eas_emo_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ ci*mdd2019.pgs.pc_MUM 
              i ~ fi*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ ci*anxd.pgs.pc_MUM 
              i ~ fi*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ ci*neurot2018.pgs.pc_MUM 
              i ~ fi*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ ci2*pos_aff.pgs.pc_MUM 
              i ~ fi2*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ ci2*life_sat.pgs.pc_MUM 
              i ~ fi2*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ci2*wb_gwama.pgs.pc_MUM 
              i ~ fi2*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := ci + abi_dep
              total_dad_idep := fi + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := ci + abi_anx
              total_dad_ianx := fi + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := ci + abi_neu
              total_dad_ineu := fi + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := ci2 + abi_pos
              total_dad_ipos := fi2 + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := ci2 + abi_ls
              total_dad_ils := fi2 + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ci2 + abi_wb
              total_dad_iwb := fi2 + dbi_wb
              

              '

# Fit the model
fitM_wd_int_cons <- sem(Trajectory_mediation_model_wd_int_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_wd_int_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_wd_int_cons)

#Test whether this is significantly different from the fully unconstrained?
anova(fitM_uncons, fitM_wd_int_cons)
#p=0.006
#There is a significant difference between the intercepts within domain
#So we need to explore whether this is due to negative or positive domain

###############################################################################
#### Intercepts
### Constrain negative MH to be the same only
#### Check there is within-domain consistency 
###############################################################################
# Define model with negative MH constrained 
Trajectory_mediation_model_neg_int_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      eas_emo_c_18m ~ 0*1 
                      eas_emo_c_3yr ~ 0*1 
                      eas_emo_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ ci*mdd2019.pgs.pc_MUM 
              i ~ fi*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ ci*anxd.pgs.pc_MUM 
              i ~ fi*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ ci*neurot2018.pgs.pc_MUM 
              i ~ fi*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ cipos*pos_aff.pgs.pc_MUM 
              i ~ fipos*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ cils*life_sat.pgs.pc_MUM 
              i ~ fils*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ciwb*wb_gwama.pgs.pc_MUM 
              i ~ fiwb*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := ci + abi_dep
              total_dad_idep := fi + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := ci + abi_anx
              total_dad_ianx := fi + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := ci + abi_neu
              total_dad_ineu := fi + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := cipos + abi_pos
              total_dad_ipos := fipos + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := cils + abi_ls
              total_dad_ils := fils + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ciwb + abi_wb
              total_dad_iwb := fiwb + dbi_wb
              

              '

# Fit the model
fitM_neg_int_cons <- sem(Trajectory_mediation_model_neg_int_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_neg_int_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_neg_int_cons)

#Test whether this is significantly different from the fully unconstrained?
anova(fitM_uncons, fitM_neg_int_cons)
#p=0.001
#There is a significant difference between the intercepts for negative MH PGS!
#Interesting - looking at the figure it looks as though this is because of neuroticism 


###############################################################################
#### Intercepts
### Next constrain Positive MH to be the same
#### Check there is within-domain consistency 
###############################################################################
# Define model with positive MH constrained 
Trajectory_mediation_model_pos_int_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      eas_emo_c_18m ~ 0*1 
                      eas_emo_c_3yr ~ 0*1 
                      eas_emo_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ cidep*mdd2019.pgs.pc_MUM 
              i ~ fidep*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ cianx*anxd.pgs.pc_MUM 
              i ~ fianx*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ ci*pos_aff.pgs.pc_MUM 
              i ~ fi*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ ci*life_sat.pgs.pc_MUM 
              i ~ fi*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ci*wb_gwama.pgs.pc_MUM 
              i ~ fi*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := cidep + abi_dep
              total_dad_idep := fidep + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := cianx + abi_anx
              total_dad_ianx := fianx + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := ci + abi_pos
              total_dad_ipos := fi + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := ci + abi_ls
              total_dad_ils := fi + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ci + abi_wb
              total_dad_iwb := fi + dbi_wb
              

              '

# Fit the model
fitM_pos_int_cons <- sem(Trajectory_mediation_model_pos_int_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_pos_int_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_pos_int_cons)

#Test whether this is significantly different from the fully unconstrained?
anova(fitM_uncons, fitM_pos_int_cons)
#p=0.12
#so there is no significant difference between the intercepts for positive MH PGS (because constraining them doesn't significantly change model fit)

###############################################################################
#### Intercepts
### Running one final model where I constrain anx and dep to be the same, and all others to be the same
#### Will test if the reason for the difference is neuro
###############################################################################
# Define model with all intercepts constrained 
Trajectory_mediation_model_int_cons_test <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      eas_emo_c_18m ~ 0*1 
                      eas_emo_c_3yr ~ 0*1 
                      eas_emo_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ ci1*mdd2019.pgs.pc_MUM 
              i ~ fi1*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ ci1*anxd.pgs.pc_MUM 
              i ~ fi1*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ ci2*neurot2018.pgs.pc_MUM 
              i ~ fi2*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ ci2*pos_aff.pgs.pc_MUM 
              i ~ fi2*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ ci2*life_sat.pgs.pc_MUM 
              i ~ fi2*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ci2*wb_gwama.pgs.pc_MUM 
              i ~ fi2*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := ci1 + abi_dep
              total_dad_idep := fi1 + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := ci1 + abi_anx
              total_dad_ianx := fi1 + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := ci2 + abi_neu
              total_dad_ineu := fi2 + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := ci2 + abi_pos
              total_dad_ipos := fi2 + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := ci2 + abi_ls
              total_dad_ils := fi2 + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ci2 + abi_wb
              total_dad_iwb := fi2 + dbi_wb
              

              '

# Fit the model
fitM_int_cons_test <- sem(Trajectory_mediation_model_int_cons_test, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_int_cons_test, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_int_cons_test)

#Test whether this is significantly different from the fully unconstrained?
anova(fitM_uncons, fitM_int_cons_test)
#p=0.02*
#This is still significant, so that suggests that positive MH is different to negative for this trait (not just that neuro is different to anx/dep)

anova(fitM_int_cons, fitM_int_cons_test)
#But when neuro is grouped with positive then that is a better fitting model than dep/anx/neu v. pos


###############################################################################
#### Intercepts
### Running one final model where I constrain anx and dep to be the same, and all others to be the same
#### Will test if the reason for the difference is neuro
###############################################################################
# Define model with all intercepts constrained 
Trajectory_mediation_model_int_cons_test2 <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      eas_emo_c_18m ~ 0*1 
                      eas_emo_c_3yr ~ 0*1 
                      eas_emo_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ ci1*mdd2019.pgs.pc_MUM 
              i ~ fi1*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ ci1*anxd.pgs.pc_MUM 
              i ~ fi1*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ ci2*pos_aff.pgs.pc_MUM 
              i ~ fi2*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ ci2*life_sat.pgs.pc_MUM 
              i ~ fi2*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ci2*wb_gwama.pgs.pc_MUM 
              i ~ fi2*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := ci1 + abi_dep
              total_dad_idep := fi1 + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := ci1 + abi_anx
              total_dad_ianx := fi1 + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := ci2 + abi_pos
              total_dad_ipos := fi2 + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := ci2 + abi_ls
              total_dad_ils := fi2 + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ci2 + abi_wb
              total_dad_iwb := fi2 + dbi_wb
              

              '

# Fit the model
fitM_int_cons_test2 <- sem(Trajectory_mediation_model_int_cons_test2, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_int_cons_test2, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_int_cons_test2)

#Test whether this is significantly different from the fully unconstrained?
anova(fitM_uncons, fitM_int_cons_test2)
#p=0.05
#This is still significant, so that suggests that positive MH is different to negative for this trait (not just that neuro is different to anx/dep)

anova(fitM_int_cons, fitM_int_cons_test)
#But when neuro is grouped with positive then that is a better fitting model than dep/anx/neu v. pos



###############################################################################
#### Intercepts
### Finally, constrain all intercepts to be the same
#### Check there is between-domain consistency 
###############################################################################
# Define model with all intercepts constrained 
Trajectory_mediation_model_int_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      eas_emo_c_18m ~ 0*1 
                      eas_emo_c_3yr ~ 0*1 
                      eas_emo_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ ci*mdd2019.pgs.pc_MUM 
              i ~ fi*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ ci*anxd.pgs.pc_MUM 
              i ~ fi*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ ci*neurot2018.pgs.pc_MUM 
              i ~ fi*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ ci*pos_aff.pgs.pc_MUM 
              i ~ fi*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ ci*life_sat.pgs.pc_MUM 
              i ~ fi*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ci*wb_gwama.pgs.pc_MUM 
              i ~ fi*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := ci + abi_dep
              total_dad_idep := fi + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := ci + abi_anx
              total_dad_ianx := fi + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := ci + abi_neu
              total_dad_ineu := fi + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := ci + abi_pos
              total_dad_ipos := fi + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := ci + abi_ls
              total_dad_ils := fi + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ci + abi_wb
              total_dad_iwb := fi + dbi_wb
              

              '

# Fit the model
fitM_int_cons <- sem(Trajectory_mediation_model_int_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_int_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_int_cons)

#Test whether this is significantly different from the fully unconstrained?
anova(fitM_uncons, fitM_int_cons)
#p=0.00097***
anova(fitM_wd_int_cons, fitM_int_cons)
#p=0.01
anova(fitM_int_cons_test, fitM_int_cons)
#There is a significant difference between the intercepts (but because neuro is different, we can't say it is positive greater than neg)

anova(fitM_neg_int_cons, fitM_int_cons)
anova(fitM_pos_int_cons, fitM_int_cons)
#So I think that neuroticism is more similar to positive in this case
#Running one additional model to test this


###############################################################################
#### Intercepts
### Finally, finally, allow neuroticism to be free, check within-domain consistency
#### Check there is within-domain consistency if ignoring neuro
###############################################################################
# Define model 
Trajectory_mediation_model_wd_neu_int_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      eas_emo_c_18m ~ 0*1 
                      eas_emo_c_3yr ~ 0*1 
                      eas_emo_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ ci*mdd2019.pgs.pc_MUM 
              i ~ fi*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ ci*anxd.pgs.pc_MUM 
              i ~ fi*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ ci2*pos_aff.pgs.pc_MUM 
              i ~ fi2*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ ci2*life_sat.pgs.pc_MUM 
              i ~ fi2*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ci2*wb_gwama.pgs.pc_MUM 
              i ~ fi2*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := ci + abi_dep
              total_dad_idep := fi + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := ci + abi_anx
              total_dad_ianx := fi + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := ci2 + abi_pos
              total_dad_ipos := fi2 + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := ci2 + abi_ls
              total_dad_ils := fi2 + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ci2 + abi_wb
              total_dad_iwb := fi2 + dbi_wb
              

              '

# Fit the model
fitM_int_neu_cons <- sem(Trajectory_mediation_model_wd_neu_int_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_int_neu_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_int_neu_cons)

#Test whether this is significantly different from the fully unconstrained?
anova(fitM_uncons, fitM_int_neu_cons)
#p=0.05


###############################################################################
#### Intercepts
### Finally, finally, allow neuroticism to be free, check between-domain consistency
#### Check there is between-domain consistency if ignoring neuro
###############################################################################
# Define model 
Trajectory_mediation_model_neu_int_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      eas_emo_c_18m ~ 0*1 
                      eas_emo_c_3yr ~ 0*1 
                      eas_emo_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ ci*mdd2019.pgs.pc_MUM 
              i ~ fi*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ ci*anxd.pgs.pc_MUM 
              i ~ fi*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ ci*pos_aff.pgs.pc_MUM 
              i ~ fi*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ ci*life_sat.pgs.pc_MUM 
              i ~ fi*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ci*wb_gwama.pgs.pc_MUM 
              i ~ fi*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := ci + abi_dep
              total_dad_idep := fi + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := ci + abi_anx
              total_dad_ianx := fi + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := ci + abi_pos
              total_dad_ipos := fi + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := ci + abi_ls
              total_dad_ils := fi + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ci + abi_wb
              total_dad_iwb := fi + dbi_wb
              

              '

# Fit the model
fitM_int_neu_bd_cons <- sem(Trajectory_mediation_model_neu_int_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_int_neu_bd_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_int_neu_bd_cons)

#Test whether this is significantly different from the fully unconstrained?
anova(fitM_int_neu_cons, fitM_int_neu_bd_cons)
#p=0.007


###############################################################################
#### SLOPES
#### I am re-estimating the fully unconstrained model
###############################################################################
# The direction of slope change was consistent across postive and negative before flipping (and slope direction is just about rate of change)
# So flipping here is falsely inducing difference

#First of all flip positive PGS back
#flip the positive PGS so all in the same direction
rel$wb_gwama.pgs.pc_CHILD <- -1*rel$wb_gwama.pgs.pc_CHILD
rel$wb_gwama.pgs.pc_DAD <- -1*rel$wb_gwama.pgs.pc_DAD
rel$wb_gwama.pgs.pc_MUM <- -1*rel$wb_gwama.pgs.pc_MUM
rel$pos_aff.pgs.pc_CHILD <- -1*rel$pos_aff.pgs.pc_CHILD
rel$pos_aff.pgs.pc_DAD <- -1*rel$pos_aff.pgs.pc_DAD
rel$pos_aff.pgs.pc_MUM <- -1*rel$pos_aff.pgs.pc_MUM
rel$life_sat.pgs.pc_CHILD <- -1*rel$life_sat.pgs.pc_CHILD
rel$life_sat.pgs.pc_DAD <- -1*rel$life_sat.pgs.pc_DAD
rel$life_sat.pgs.pc_MUM <- -1*rel$life_sat.pgs.pc_MUM

#Define model completely unconstrained 
Trajectory_mediation_model_uncons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      eas_emo_c_18m ~ 0*1 
                      eas_emo_c_3yr ~ 0*1 
                      eas_emo_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ cidep*mdd2019.pgs.pc_MUM 
              i ~ fidep*mdd2019.pgs.pc_DAD
              s ~ csdep*mdd2019.pgs.pc_MUM 
              s ~ fsdep*mdd2019.pgs.pc_DAD 
              i ~ cianx*anxd.pgs.pc_MUM 
              i ~ fianx*anxd.pgs.pc_DAD
              s ~ csanx*anxd.pgs.pc_MUM 
              s ~ fsanx*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ csneu*neurot2018.pgs.pc_MUM 
              s ~ fsneu*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cspos*pos_aff.pgs.pc_MUM 
              s ~ fspos*pos_aff.pgs.pc_DAD 
              i ~ cipos*pos_aff.pgs.pc_MUM 
              i ~ fipos*pos_aff.pgs.pc_DAD
              s ~ csls*life_sat.pgs.pc_MUM 
              s ~ fsls*life_sat.pgs.pc_DAD 
              i ~ cils*life_sat.pgs.pc_MUM 
              i ~ fils*life_sat.pgs.pc_DAD
              s ~ cswb*wb_gwama.pgs.pc_MUM 
              s ~ fswb*wb_gwama.pgs.pc_DAD 
              i ~ ciwb*wb_gwama.pgs.pc_MUM 
              i ~ fiwb*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := csdep + abs_dep
              total_dad_sdep := fsdep + dbs_dep
              total_mum_idep := cidep + abi_dep
              total_dad_idep := fidep + dbi_dep
              total_mum_sanx := csanx + abs_anx
              total_dad_sanx := fsanx + dbs_anx
              total_mum_ianx := cianx + abi_anx
              total_dad_ianx := fianx + dbi_anx
              total_mum_sneu := csneu + abs_neu
              total_dad_sneu := fsneu + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cspos + abs_pos
              total_dad_spos := fspos + dbs_pos
              total_mum_ipos := cipos + abi_pos
              total_dad_ipos := fipos + dbi_pos
              total_mum_sls := csls + abs_ls
              total_dad_sls := fsls + dbs_ls
              total_mum_ils := cils + abi_ls
              total_dad_ils := fils + dbi_ls
              total_mum_swb := cswb + abs_wb
              total_dad_swb := fswb + dbs_wb
              total_mum_iwb := ciwb + abi_wb
              total_dad_iwb := fiwb + dbi_wb
              

              '

# Fit the model
fitM_uncons <- sem(Trajectory_mediation_model_uncons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_uncons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_uncons)

###############################################################################
#### Slopes
#### First, constraining within-domain genetic nurture slopes
#### Testing within-domain similarity 
###############################################################################
# Define model where within-domain slopes are constrained 
Trajectory_mediation_model_wd_slop_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      eas_emo_c_18m ~ 0*1 
                      eas_emo_c_3yr ~ 0*1 
                      eas_emo_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ cidep*mdd2019.pgs.pc_MUM 
              i ~ fidep*mdd2019.pgs.pc_DAD
              s ~ cs*mdd2019.pgs.pc_MUM 
              s ~ fs*mdd2019.pgs.pc_DAD 
              i ~ cianx*anxd.pgs.pc_MUM 
              i ~ fianx*anxd.pgs.pc_DAD
              s ~ cs*anxd.pgs.pc_MUM 
              s ~ fs*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ cs*neurot2018.pgs.pc_MUM 
              s ~ fs*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cs2*pos_aff.pgs.pc_MUM 
              s ~ fs2*pos_aff.pgs.pc_DAD 
              i ~ cipos*pos_aff.pgs.pc_MUM 
              i ~ fipos*pos_aff.pgs.pc_DAD
              s ~ cs2*life_sat.pgs.pc_MUM 
              s ~ fs2*life_sat.pgs.pc_DAD 
              i ~ cils*life_sat.pgs.pc_MUM 
              i ~ fils*life_sat.pgs.pc_DAD
              s ~ cs2*wb_gwama.pgs.pc_MUM 
              s ~ fs2*wb_gwama.pgs.pc_DAD 
              i ~ ciwb*wb_gwama.pgs.pc_MUM 
              i ~ fiwb*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := cs + abs_dep
              total_dad_sdep := fs + dbs_dep
              total_mum_idep := cidep + abi_dep
              total_dad_idep := fidep + dbi_dep
              total_mum_sanx := cs + abs_anx
              total_dad_sanx := fs + dbs_anx
              total_mum_ianx := cianx + abi_anx
              total_dad_ianx := fianx + dbi_anx
              total_mum_sneu := cs + abs_neu
              total_dad_sneu := fs + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cs2 + abs_pos
              total_dad_spos := fs2 + dbs_pos
              total_mum_ipos := cipos + abi_pos
              total_dad_ipos := fipos + dbi_pos
              total_mum_sls := cs2 + abs_ls
              total_dad_sls := fs2 + dbs_ls
              total_mum_ils := cils + abi_ls
              total_dad_ils := fils + dbi_ls
              total_mum_swb := cs2 + abs_wb
              total_dad_swb := fs2 + dbs_wb
              total_mum_iwb := ciwb + abi_wb
              total_dad_iwb := fiwb + dbi_wb
              

              '

# Fit the model
fitM_wd_slop_cons <- sem(Trajectory_mediation_model_wd_slop_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_wd_slop_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_wd_slop_cons)

#Test whether that significantly worsens fit
anova(fitM_uncons, fitM_wd_slop_cons)
#p=0.97
#So there is no significant difference between models, so no within-domain variation in slope for negative PGS



###############################################################################
#### Slopes
#### Finally, constraining all genetic nurture slopes to be the same
#### Testing between-domain similarity 
###############################################################################
# Define model with slopes constrained 
Trajectory_mediation_model_slop_cons <- ' 
                #Growth parameters (latent variables)
                      i =~ 1*eas_emo_c_18m + 1*eas_emo_c_3yr + 1*eas_emo_c_5yr 
                      s =~ 0*eas_emo_c_18m + 1.5*eas_emo_c_3yr + 3.5*eas_emo_c_5yr 

                      #Obs variable variance
                      eas_emo_c_18m ~~ eas_emo_c_18m
                      eas_emo_c_3yr ~~ eas_emo_c_3yr
                      eas_emo_c_5yr ~~ eas_emo_c_5yr

                      #Growth parameter (co)variances
                      i ~~ i
                      s ~~ s
                      i ~~ s

                      #Obs variable intercepts (fixed to 0)
                      eas_emo_c_18m ~ 0*1 
                      eas_emo_c_3yr ~ 0*1 
                      eas_emo_c_5yr ~ 0*1 

                      #Growth parameter intercepts (freely estimated)
                      i ~ 1
                      s ~ 1
                      
                      # PGS (intercept & variance)
                      ## Negative MH PGS
                      mdd2019.pgs.pc_MUM ~~ mdd2019.pgs.pc_MUM
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_DAD
                      mdd2019.pgs.pc_CHILD ~~ mdd2019.pgs.pc_CHILD
                      mdd2019.pgs.pc_MUM ~ 1
                      mdd2019.pgs.pc_DAD ~ 1
                      mdd2019.pgs.pc_CHILD ~ 1
                      anxd.pgs.pc_MUM ~~ anxd.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_DAD
                      anxd.pgs.pc_CHILD ~~ anxd.pgs.pc_CHILD
                      anxd.pgs.pc_MUM ~ 1
                      anxd.pgs.pc_DAD ~ 1
                      anxd.pgs.pc_CHILD ~ 1
                      neurot2018.pgs.pc_MUM ~~ neurot2018.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_DAD
                      neurot2018.pgs.pc_CHILD ~~ neurot2018.pgs.pc_CHILD
                      neurot2018.pgs.pc_MUM ~ 1
                      neurot2018.pgs.pc_DAD ~ 1
                      neurot2018.pgs.pc_CHILD ~ 1
                      ## Positive MH PGS
                      wb_gwama.pgs.pc_MUM ~~ wb_gwama.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_DAD
                      wb_gwama.pgs.pc_CHILD ~~ wb_gwama.pgs.pc_CHILD
                      wb_gwama.pgs.pc_MUM ~ 1
                      wb_gwama.pgs.pc_DAD ~ 1
                      wb_gwama.pgs.pc_CHILD ~ 1
                      pos_aff.pgs.pc_MUM ~~ pos_aff.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_DAD
                      pos_aff.pgs.pc_CHILD ~~ pos_aff.pgs.pc_CHILD
                      pos_aff.pgs.pc_MUM ~ 1
                      pos_aff.pgs.pc_DAD ~ 1
                      pos_aff.pgs.pc_CHILD ~ 1
                      life_sat.pgs.pc_MUM ~~ life_sat.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_DAD
                      life_sat.pgs.pc_CHILD ~~ life_sat.pgs.pc_CHILD
                      life_sat.pgs.pc_MUM ~ 1
                      life_sat.pgs.pc_DAD ~ 1
                      life_sat.pgs.pc_CHILD ~ 1
                                            
                      
                      # PGS covariance
                      mdd2019.pgs.pc_DAD ~~ mdd2019.pgs.pc_MUM
                      anxd.pgs.pc_DAD ~~ anxd.pgs.pc_MUM
                      neurot2018.pgs.pc_DAD ~~ neurot2018.pgs.pc_MUM
                      wb_gwama.pgs.pc_DAD ~~ wb_gwama.pgs.pc_MUM
                      pos_aff.pgs.pc_DAD ~~ pos_aff.pgs.pc_MUM
                      life_sat.pgs.pc_DAD ~~ life_sat.pgs.pc_MUM
          
              
              ##Direct Effects on the intercept/slope (e.g. genetic nurture effects)
             #direct effects (negative MH)
              i ~ cidep*mdd2019.pgs.pc_MUM 
              i ~ fidep*mdd2019.pgs.pc_DAD
              s ~ cs*mdd2019.pgs.pc_MUM 
              s ~ fs*mdd2019.pgs.pc_DAD 
              i ~ cianx*anxd.pgs.pc_MUM 
              i ~ fianx*anxd.pgs.pc_DAD
              s ~ cs*anxd.pgs.pc_MUM 
              s ~ fs*anxd.pgs.pc_DAD 
              i ~ cineu*neurot2018.pgs.pc_MUM 
              i ~ fineu*neurot2018.pgs.pc_DAD
              s ~ cs*neurot2018.pgs.pc_MUM 
              s ~ fs*neurot2018.pgs.pc_DAD 
              #direct effects (positive MH)
              s ~ cs*pos_aff.pgs.pc_MUM 
              s ~ fs*pos_aff.pgs.pc_DAD 
              i ~ cipos*pos_aff.pgs.pc_MUM 
              i ~ fipos*pos_aff.pgs.pc_DAD
              s ~ cs*life_sat.pgs.pc_MUM 
              s ~ fs*life_sat.pgs.pc_DAD 
              i ~ cils*life_sat.pgs.pc_MUM 
              i ~ fils*life_sat.pgs.pc_DAD
              s ~ cs*wb_gwama.pgs.pc_MUM 
              s ~ fs*wb_gwama.pgs.pc_DAD 
              i ~ ciwb*wb_gwama.pgs.pc_MUM 
              i ~ fiwb*wb_gwama.pgs.pc_DAD
              
              #covariate effects (time invariant)
              i ~ KJONN
              s ~ KJONN
              
              
            # time-invariant covariate (intercept & variance)
             KJONN ~~ KJONN
             KJONN ~ 1
              
              #mediator effects (a = mum to child, d = dad to child, b=child to outcome)
              ##Negative MH mediators
              mdd2019.pgs.pc_CHILD ~ adep*mdd2019.pgs.pc_MUM 
              mdd2019.pgs.pc_CHILD ~ ddep*mdd2019.pgs.pc_DAD
              i ~ bidep*mdd2019.pgs.pc_CHILD
              s ~ bsdep*mdd2019.pgs.pc_CHILD
              anxd.pgs.pc_CHILD ~ aanx*anxd.pgs.pc_MUM 
              anxd.pgs.pc_CHILD ~ danx*anxd.pgs.pc_DAD
              i ~ bianx*anxd.pgs.pc_CHILD
              s ~ bsanx*anxd.pgs.pc_CHILD
              neurot2018.pgs.pc_CHILD ~ aneu*neurot2018.pgs.pc_MUM 
              neurot2018.pgs.pc_CHILD ~ dneu*neurot2018.pgs.pc_DAD
              i ~ bineu*neurot2018.pgs.pc_CHILD
              s ~ bsneu*neurot2018.pgs.pc_CHILD
              ##Positive MH mediators
              wb_gwama.pgs.pc_CHILD ~ awb*wb_gwama.pgs.pc_MUM 
              wb_gwama.pgs.pc_CHILD ~ dwb*wb_gwama.pgs.pc_DAD
              s ~ bswb*wb_gwama.pgs.pc_CHILD
              i ~ biwb*wb_gwama.pgs.pc_CHILD
              pos_aff.pgs.pc_CHILD ~ apos*pos_aff.pgs.pc_MUM 
              pos_aff.pgs.pc_CHILD ~ dpos*pos_aff.pgs.pc_DAD
              s ~ bspos*pos_aff.pgs.pc_CHILD
              i ~ bipos*pos_aff.pgs.pc_CHILD
              life_sat.pgs.pc_CHILD ~ als*life_sat.pgs.pc_MUM
              life_sat.pgs.pc_CHILD ~ dls*life_sat.pgs.pc_DAD
              s ~ bsls*life_sat.pgs.pc_CHILD
              i ~ bils*life_sat.pgs.pc_CHILD
              
               # indirect effects (maternal=a*b, paternal=d*b)
               # (i.e. the genetic transmission path mediated by child genotype)
               ## Negative MH 
              abs_dep := adep*bsdep
              dbs_dep := ddep*bsdep
              abi_dep := adep*bidep
              dbi_dep := ddep*bidep
              abs_anx := aanx*bsanx
              dbs_anx := danx*bsanx
              abi_anx := aanx*bianx
              dbi_anx := danx*bianx
              abs_neu := aneu*bsneu
              dbs_neu := dneu*bsneu
              abi_neu := aneu*bineu
              dbi_neu := dneu*bineu
              ## Positive MH 
              abs_wb := awb*bswb
              dbs_wb := dwb*bswb
              abi_wb := awb*biwb
              dbi_wb := dwb*biwb
              abs_ls := als*bsls
              dbs_ls := dls*bsls
              abi_ls := als*bils
              dbi_ls := dls*bils
              abs_pos := apos*bspos
              dbs_pos := dpos*bspos
              abi_pos := apos*bipos
              dbi_pos := dpos*bipos

              
              # total effects (genetic transmission + genetic nurture)
              total_mum_sdep := cs + abs_dep
              total_dad_sdep := fs + dbs_dep
              total_mum_idep := cidep + abi_dep
              total_dad_idep := fidep + dbi_dep
              total_mum_sanx := cs + abs_anx
              total_dad_sanx := fs + dbs_anx
              total_mum_ianx := cianx + abi_anx
              total_dad_ianx := fianx + dbi_anx
              total_mum_sneu := cs + abs_neu
              total_dad_sneu := fs + dbs_neu
              total_mum_ineu := cineu + abi_neu
              total_dad_ineu := fineu + dbi_neu
              total_mum_spos := cs + abs_pos
              total_dad_spos := fs + dbs_pos
              total_mum_ipos := cipos + abi_pos
              total_dad_ipos := fipos + dbi_pos
              total_mum_sls := cs + abs_ls
              total_dad_sls := fs + dbs_ls
              total_mum_ils := cils + abi_ls
              total_dad_ils := fils + dbi_ls
              total_mum_swb := cs + abs_wb
              total_dad_swb := fs + dbs_wb
              total_mum_iwb := ciwb + abi_wb
              total_dad_iwb := fiwb + dbi_wb
              

              '

# Fit the model
fitM_slop_cons <- sem(Trajectory_mediation_model_slop_cons, data=rel, cluster = "m_id",  missing="fiml", check.vcov = FALSE)
print(summary(fitM_slop_cons, standardized=TRUE, ci=TRUE, rsquare=T))
summary(fitM_slop_cons)

#Test whether that significantly worsens fit
anova(fitM_wd_slop_cons, fitM_slop_cons)
#p=0.01
#So there is a significant difference between models, so there is between-domain variation 



