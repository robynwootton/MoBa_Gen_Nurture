##############################################################
##Running genetic nurture analysis
#In this script, I check that the maternal and paternal PGS 
#predict the mental health in the parents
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
library(lavaan)

packageVersion('lavaan')

##############################################################
## Load in Phenotypes
##############################################################
#read in the dataset from script 2
#I am going to use the unrelated trios
#because I can't account for relatedness in the these validation checks

gen <- read.csv("/pathname/Gen Nurture/Data/gen_nurture_dataset_082023_unrelated.csv", header=TRUE)

##############################################################
## Look at the correlation between PGS
##############################################################

#Look at the correlations between maternal PGS
mum_cor <- round(cor(gen %>%
                     select(c("mdd2019.pgs.pc_MUM", "wb_gwama.pgs.pc_MUM", "life_sat.pgs.pc_MUM", "pos_aff.pgs.pc_MUM", "anxd.pgs.pc_MUM", "neurot2018.pgs.pc_MUM")), use= "pairwise.complete.obs"),2)
mum_cor[upper.tri(mum_cor)]<- ""
mum_cor
write.csv(mum_cor, "/pathname/Gen Nurture/Results/mum_weightedPGS_cor.csv", quote=F)

#Look at the correlations between paternal PGS
dad_cor <- round(cor(gen %>%
                       select(c("mdd2019.pgs.pc_DAD", "wb_gwama.pgs.pc_DAD", "life_sat.pgs.pc_DAD", "pos_aff.pgs.pc_DAD", "anxd.pgs.pc_DAD", "neurot2018.pgs.pc_DAD")), use= "pairwise.complete.obs"),2)
dad_cor[upper.tri(dad_cor)]<- ""
dad_cor
write.csv(dad_cor, "/pathname/Gen Nurture/Results/dad_weightedPGS_cor.csv", quote=F)

#########################################################################
## Look at the correlation between mum and dad PGS - assortative mating
#########################################################################

#Look at the correlations between maternal PGS and pateral PGS
##MDD
mdd <- cor.test(gen$mdd2019.pgs.pc_DAD, gen$mdd2019.pgs.pc_MUM, method="pearson")
res1<-c()
res1$trait <- "Major Depression"
res1$estimate <- paste0(round(mdd$estimate,3), "(", round(mdd$conf.int[1],3), ", ",round(mdd$conf.int[2],3), ")")
res1$pvalue <- round(mdd$p.value,3)

##Anxiety
anx <- cor.test(gen$anxd.pgs.pc_DAD, gen$anxd.pgs.pc_MUM, method="pearson")
res2<-c()
res2$trait <- "Anxiety"
res2$estimate <- paste0(round(anx$estimate,3), "(", round(anx$conf.int[1],3), ", ",round(anx$conf.int[2],3), ")")
res2$pvalue <- round(anx$p.value,3)

##Neuroticism
neur <- cor.test(gen$neurot2018.pgs.pc_DAD, gen$neurot2018.pgs.pc_MUM, method="pearson")
res3<-c()
res3$trait <- "Neuroticism"
res3$estimate <- paste0(round(neur$estimate,3), "(", round(neur$conf.int[1],3), ", ",round(neur$conf.int[2],3), ")")
res3$pvalue <- round(neur$p.value,3)

##wellbeing
wb <- cor.test(gen$wb_gwama.pgs.pc_DAD, gen$wb_gwama.pgs.pc_MUM, method="pearson")
res4<-c()
res4$trait <- "Wellbeing"
res4$estimate <- paste0(round(wb$estimate,3), "(", round(wb$conf.int[1],3), ", ",round(wb$conf.int[2],3), ")")
res4$pvalue <- round(wb$p.value,3)

##Life Satisfaction
ls <- cor.test(gen$life_sat.pgs.pc_DAD, gen$life_sat.pgs.pc_MUM, method="pearson")
res5<-c()
res5$trait <- "Life Satisfaction"
res5$estimate <- paste0(round(ls$estimate,3), "(", round(ls$conf.int[1],3), ", ",round(ls$conf.int[2],3), ")")
res5$pvalue <- round(ls$p.value,3)

##Positive Affect
pa <- cor.test(gen$pos_aff.pgs.pc_DAD, gen$pos_aff.pgs.pc_MUM, method="pearson")
res6<-c()
res6$trait <- "Positive Affect"
res6$estimate <- paste0(round(pa$estimate, 3), "(", round(pa$conf.int[1],3), ", ",round(pa$conf.int[2],3), ")")
res6$pvalue <- round(pa$p.value,3)

#Join the results together
res <- rbind(res1, res2, res3, res4, res5, res6) 
write.csv(res, "/pathname/Gen Nurture/Results/assortative_mating_corr.csv", quote=F)

################################################################################
####                   Get N For these analyses                           ######
################################################################################

fathers <- gen
colnames(fathers)
fathers$count_NA <- rowSums(is.na(fathers[c(45, 14, 22, 35:38)])) #check that these correspond to fathers phenotypes for validation
table(fathers$count_NA) #some are missing for everything - remove
fathers <- subset(fathers, fathers$count_NA<7)
fathers <- subset(fathers, complete.cases(fathers$mdd2019.pgs.pc_DAD))
fathers <- fathers[order(fathers$f_id, decreasing=TRUE),]
fathers <- fathers[!duplicated(fathers$f_id),]
#27,822 fathers (previously 27,873)
mothers <- gen
colnames(mothers)
mothers$count_NA <- rowSums(is.na(mothers[c(13, 15:17, 21, 23:34, 39:44)]))
table(mothers$count_NA) #some are missing for everything - remove
mothers <- subset(mothers, mothers$count_NA<23)
mothers <- mothers[order(mothers$m_id, decreasing=TRUE),]
mothers <- mothers[!duplicated(mothers$m_id),]
#29,191 mothers (previously 29,244)

################################################################################
####                   Validate depression PGS                            ######
################################################################################
#Note. I don't need to covary for PCs, genotype batch or imputation batch 
#because these are already regressed out in genotools

#Mums
Results <- c()

for (col_name in c("scl_dep_m_q3", "scl_dep_m_6m", "scl_dep_m_18m","scl_dep_m_5yr","scl_dep_m_3yr","scl_dep_m_8yr")){
  var <- col_name
  model<-lm(gen[[col_name]] ~ gen$mdd2019.pgs.pc_MUM) #define your model here
  model2<-summary(model) #save the output of your model here
  coef<-model2$coefficients[2,1]#save the bits of the model you want
  SE<-model2$coefficients[2,2]
  lci <- coef-(1.96*SE)
  uci <- coef+(1.96*SE)
  P<-model2$coefficients[2,4]
  Output<-cbind(var, coef, SE,lci, uci, P) #stick them all together
  Results<-rbind(Results, Output)
  colnames(Results) <- c("Outcome", "Estimate", "SE", "LCI","UCI", "Pvalue") #name your columns
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="dep_mum_validation.csv", row.names = FALSE, quote=F)


##Dads

Results <- c()

for (col_name in c("scl_dep_f_far","scl_dep_f_far2")){
  var <- col_name
  model<-lm(gen[[col_name]] ~ gen$mdd2019.pgs.pc_DAD) #define your model here
  model2<-summary(model) #save the output of your model here
  coef<-model2$coefficients[2,1]#save the bits of the model you want
  SE<-model2$coefficients[2,2]
  lci <- coef-(1.96*SE)
  uci <- coef+(1.96*SE)
  P<-model2$coefficients[2,4]
  Output<-cbind(var, coef, SE,lci, uci, P) #stick them all together
  Results<-rbind(Results, Output)
  colnames(Results) <- c("Outcome", "Estimate", "SE", "LCI","UCI", "Pvalue") #name your columns
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="dep_dad_validation.csv", row.names = FALSE, quote=F)


################################################################################
####                   Validate wellbeing PGS                             ######
################################################################################

#The wellbeing spectrum variable that we used captures both positive affect and LS
#(as well as absence of depression and neuroticism)
#So I will check to see if it predicts all

#Mums

Results <- c()

for (col_name in c("scl_dep_m_q3","scl_dep_m_6m", "scl_dep_m_18m","scl_dep_m_5yr","scl_dep_m_3yr","scl_dep_m_8yr", "des_enjoy_m_q3", 
                     "des_enjoy_m_6m", "des_enjoy_m_18m", "des_enjoy_m_3yr", "swls_full_m_q1", "swls_full_m_q3", "swls_full_m_6m", 
                   "swls_full_m_3yr", "swls_full_m_5yr", "swls_full_m_8yr", "ipip_neu_m_q5yr")){
  var <- col_name
  model<-lm(gen[[col_name]] ~ gen$wb_gwama.pgs.pc_MUM) #define your model here
  model2<-summary(model) #save the output of your model here
  coef<-model2$coefficients[2,1]#save the bits of the model you want
  SE<-model2$coefficients[2,2]
  lci <- coef-(1.96*SE)
  uci <- coef+(1.96*SE)
  P<-model2$coefficients[2,4]
  Output<-cbind(var, coef, SE,lci, uci, P) #stick them all together
  Results<-rbind(Results, Output)
  colnames(Results) <- c("Outcome", "Estimate", "SE", "LCI","UCI", "Pvalue") #name your columns
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="wb_spec_mum_validation.csv", row.names = FALSE, quote=F)


##Dads

Results <- c()

for (col_name in c("scl_dep_f_far","scl_dep_f_far2", "ipip_neu_f_qfar", "des_enjoy_f_far", "swls_full_f_far", "swls_full_f_far2" )){
  var <- col_name
  model<-lm(gen[[col_name]] ~ gen$wb_gwama.pgs.pc_DAD ) #define your model here
  model2<-summary(model) #save the output of your model here
  coef<-model2$coefficients[2,1]#save the bits of the model you want
  SE<-model2$coefficients[2,2]
  lci <- coef-(1.96*SE)
  uci <- coef+(1.96*SE)
  P<-model2$coefficients[2,4]
  Output<-cbind(var, coef, SE,lci, uci, P) #stick them all together
  Results<-rbind(Results, Output)
  colnames(Results) <- c("Outcome", "Estimate", "SE", "LCI","UCI", "Pvalue") #name your columns
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="wb_spec_dad_validation.csv", row.names = FALSE, quote=F)


################################################################################
####               Validate Life Satisfaction PGS                         ######
################################################################################

#Mums

Results <- c()

for (col_name in c("swls_full_m_q1", "swls_full_m_q3", "swls_full_m_6m", "swls_full_m_3yr", "swls_full_m_5yr", "swls_full_m_8yr")){
  var <- col_name
  model<-lm(gen[[col_name]] ~ gen$life_sat.pgs.pc_MUM) #define your model here
  model2<-summary(model) #save the output of your model here
  coef<-model2$coefficients[2,1]#save the bits of the model you want
  SE<-model2$coefficients[2,2]
  lci <- coef-(1.96*SE)
  uci <- coef+(1.96*SE)
  P<-model2$coefficients[2,4]
  Output<-cbind(var, coef, SE,lci, uci, P) #stick them all together
  Results<-rbind(Results, Output)
  colnames(Results) <- c("Outcome", "Estimate", "SE", "LCI","UCI", "Pvalue") #name your columns
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="ls_spec_mum_validation.csv", row.names = FALSE, quote=F)


##Dads

Results <- c()

for (col_name in c("swls_full_f_far", "swls_full_f_far2" )){
  var <- col_name
  model<-lm(gen[[col_name]] ~ gen$life_sat.pgs.pc_DAD ) #define your model here
  model2<-summary(model) #save the output of your model here
  coef<-model2$coefficients[2,1]#save the bits of the model you want
  SE<-model2$coefficients[2,2]
  lci <- coef-(1.96*SE)
  uci <- coef+(1.96*SE)
  P<-model2$coefficients[2,4]
  Output<-cbind(var, coef, SE,lci, uci, P) #stick them all together
  Results<-rbind(Results, Output)
  colnames(Results) <- c("Outcome", "Estimate", "SE", "LCI","UCI", "Pvalue") #name your columns
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="ls_spec_dad_validation.csv", row.names = FALSE, quote=F)



################################################################################
####                 Validate Positive Affect PGS                         ######
################################################################################

#We don't have an exact PA measure in Moba
#This Differential Emotional Scale is happiness, joy and gladness

#Mums

Results <- c()

for (col_name in c("des_enjoy_m_q3", "des_enjoy_m_6m", "des_enjoy_m_18m", "des_enjoy_m_3yr")){
  var <- col_name
  model<-lm(gen[[col_name]] ~ gen$pos_aff.pgs.pc_MUM ) #define your model here
  model2<-summary(model) #save the output of your model here
  coef<-model2$coefficients[2,1]#save the bits of the model you want
  SE<-model2$coefficients[2,2]
  lci <- coef-(1.96*SE)
  uci <- coef+(1.96*SE)
  P<-model2$coefficients[2,4]
  Output<-cbind(var, coef, SE,lci, uci, P) #stick them all together
  Results<-rbind(Results, Output)
  colnames(Results) <- c("Outcome", "Estimate", "SE", "LCI","UCI", "Pvalue") #name your columns
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="pa_spec_mum_validation.csv", row.names = FALSE, quote=F)


##Dads

Results <- c()

for (col_name in c( "des_enjoy_f_far")){
  var <- col_name
  model<-lm(gen[[col_name]] ~ gen$pos_aff.pgs.pc_DAD) #define your model here
  model2<-summary(model) #save the output of your model here
  coef<-model2$coefficients[2,1]#save the bits of the model you want
  SE<-model2$coefficients[2,2]
  lci <- coef-(1.96*SE)
  uci <- coef+(1.96*SE)
  P<-model2$coefficients[2,4]
  Output<-cbind(var, coef, SE,lci, uci, P) #stick them all together
  Results<-rbind(Results, Output)
  colnames(Results) <- c("Outcome", "Estimate", "SE", "LCI","UCI", "Pvalue") #name your columns
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="pa_spec_dad_validation.csv", row.names = FALSE, quote=F)


#it does associate even though not quite the same measure

################################################################################
####       Validate Neuroticism PGS (from the spectrum GWAS)              ######
################################################################################

#Mums

Results <- c()

for (col_name in c( "ipip_neu_m_q5yr")){
  var <- col_name
  model<-lm(gen[[col_name]] ~ gen$neurot2018.pgs.pc_MUM ) #define your model here
  model2<-summary(model) #save the output of your model here
  coef<-model2$coefficients[2,1]#save the bits of the model you want
  SE<-model2$coefficients[2,2]
  lci <- coef-(1.96*SE)
  uci <- coef+(1.96*SE)
  P<-model2$coefficients[2,4]
  Output<-cbind(var, coef, SE,lci, uci, P) #stick them all together
  Results<-rbind(Results, Output)
  colnames(Results) <- c("Outcome", "Estimate", "SE", "LCI","UCI", "Pvalue") #name your columns
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="neuro_mum_validation.csv", row.names = FALSE, quote=F)


##Dads

Results <- c()

for (col_name in c("ipip_neu_f_qfar")){
  var <- col_name
  model<-lm(gen[[col_name]] ~ gen$neurot2018.pgs.pc_DAD ) #define your model here
  model2<-summary(model) #save the output of your model here
  coef<-model2$coefficients[2,1]#save the bits of the model you want
  SE<-model2$coefficients[2,2]
  lci <- coef-(1.96*SE)
  uci <- coef+(1.96*SE)
  P<-model2$coefficients[2,4]
  Output<-cbind(var, coef, SE,lci, uci, P) #stick them all together
  Results<-rbind(Results, Output)
  colnames(Results) <- c("Outcome", "Estimate", "SE", "LCI","UCI", "Pvalue") #name your columns
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="neur_dad_validation.csv", row.names = FALSE, quote=F)

################################################################################
####       Validate Anxiety PGS              ######
################################################################################

#Mums

Results <- c()

for (col_name in c( "scl_anx_m_6m","scl_anx_m_18m", "scl_anx_m_5yr", "scl_anx_m_3yr", "scl_anx_m_8yr")){
  var <- col_name
  model<-lm(gen[[col_name]] ~ gen$anxd.pgs.pc_MUM ) #define your model here
  model2<-summary(model) #save the output of your model here
  coef<-model2$coefficients[2,1]#save the bits of the model you want
  SE<-model2$coefficients[2,2]
  lci <- coef-(1.96*SE)
  uci <- coef+(1.96*SE)
  P<-model2$coefficients[2,4]
  Output<-cbind(var, coef, SE,lci, uci, P) #stick them all together
  Results<-rbind(Results, Output)
  colnames(Results) <- c("Outcome", "Estimate", "SE", "LCI","UCI", "Pvalue") #name your columns
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="anx_mum_validation.csv", row.names = FALSE, quote=F)


##Dads

Results <- c()

for (col_name in c("scl_anx_f_far",  "scl_anx_f_far2")){
  var <- col_name
  model<-lm(gen[[col_name]] ~ gen$anxd.pgs.pc_DAD ) #define your model here
  model2<-summary(model) #save the output of your model here
  coef<-model2$coefficients[2,1]#save the bits of the model you want
  SE<-model2$coefficients[2,2]
  lci <- coef-(1.96*SE)
  uci <- coef+(1.96*SE)
  P<-model2$coefficients[2,4]
  Output<-cbind(var, coef, SE,lci, uci, P) #stick them all together
  Results<-rbind(Results, Output)
  colnames(Results) <- c("Outcome", "Estimate", "SE", "LCI","UCI", "Pvalue") #name your columns
  
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="anx_dad_validation.csv", row.names = FALSE, quote=F)


##################################################################################
### Checks for assortative mating ###############################################
##################################################################################

#Correlations between parental and child PGS 
#depression
dep_am_cor <- gen %>%
  as.data.frame() %>%                
  select(mdd2019.pgs.pc_DAD, mdd2019.pgs.pc_MUM, mdd2019.pgs.pc_CHILD) %>%         
  as.matrix() %>%                   
  cor() 
dep_am_cor[upper.tri(dep_am_cor)]<- ""
write.csv(dep_am_cor, "/pathname/Gen Nurture/Results/depression_assortativemating_cor.csv", quote=F)

#anxiety
anx_am_cor <- gen %>%
  as.data.frame() %>%                
  select(anxd.pgs.pc_DAD, anxd.pgs.pc_MUM, anxd.pgs.pc_CHILD) %>%         
  as.matrix() %>%                   
  cor() 
anx_am_cor[upper.tri(anx_am_cor)]<- ""
write.csv(anx_am_cor, "/pathname/Gen Nurture/Results/anxiety_assortativemating_cor.csv", quote=F)

#wellbeing
wb_am_cor <- gen %>%
  as.data.frame() %>%                
  select(wb_gwama.pgs.pc_DAD, wb_gwama.pgs.pc_MUM, wb_gwama.pgs.pc_CHILD) %>%         
  as.matrix() %>%                   
  cor()
wb_am_cor[upper.tri(wb_am_cor)]<- ""
write.csv(wb_am_cor, "/pathname/Gen Nurture/Results/wb_assortativemating_cor.csv", quote=F)

#neuroticism
neu_am_cor <- gen %>%
  as.data.frame() %>%                
  select(neurot2018.pgs.pc_DAD, neurot2018.pgs.pc_MUM, neurot2018.pgs.pc_CHILD) %>%         
  as.matrix() %>%                   
  cor()
neu_am_cor[upper.tri(neu_am_cor)]<- ""
write.csv(neu_am_cor, "/pathname/Gen Nurture/Results/neuro_assortativemating_cor.csv", quote=F)

#positive affect
pa_am_cor <- gen %>%
  as.data.frame() %>%                
  select(pos_aff.pgs.pc_DAD, pos_aff.pgs.pc_MUM, pos_aff.pgs.pc_CHILD) %>%         
  as.matrix() %>%                   
  cor()
pa_am_cor[upper.tri(pa_am_cor)]<- ""
write.csv(pa_am_cor, "/pathname/Gen Nurture/Results/pa_assortativemating_cor.csv", quote=F)

#life sat
ls_am_cor <- gen %>%
  as.data.frame() %>%                
  select(life_sat.pgs.pc_DAD, life_sat.pgs.pc_MUM, life_sat.pgs.pc_CHILD) %>%         
  as.matrix() %>%                   
  cor()
ls_am_cor[upper.tri(ls_am_cor)]<- ""
write.csv(ls_am_cor, "/pathname/Gen Nurture/Results/ls_assortativemating_cor.csv", quote=F)



################################################################################
####           Does parent mental health predict offspring                ######
####             emotional and behavioural difficulties?                  ######
################################################################################

#Internalising Problems
Results <- c()

for (col_name in c("scl_dep_m_18m", 
                   "scl_anx_m_18m", 
                   "ipip_neu_m_q5yr",
                   "des_enjoy_m_18m", 
                   "swls_full_m_3yr",  
                   "scl_dep_f_far",
                   "scl_anx_f_far",  
                   "ipip_neu_f_qfar", 
                   "des_enjoy_f_far", 
                   "swls_full_f_far" )){
  for (col_name2 in c("cbcl_int_c_18m","cbcl_int_c_3yr","cbcl_int_c_5yr", 
                      "cbcl_ext_c_18m", "cbcl_ext_c_3yr", "cbcl_ext_c_5yr", 
                      "eas_emo_c_18m", "eas_emo_c_3yr", "eas_emo_c_5yr" )){
  parent_var <- col_name
  child_var <- col_name2
  model<-lm(gen[[col_name2]] ~ gen[[col_name]]+gen$birth_yr+gen$KJONN) #define your model here
  model2<-summary(model) #save the output of your model here
  coef<-model2$coefficients[2,1]#save the bits of the model you want
  SE<-model2$coefficients[2,2]
  lci <- coef-(1.96*SE)
  uci <- coef+(1.96*SE)
  P<-model2$coefficients[2,4]
  Output<-cbind(parent_var, child_var, coef, SE,lci, uci, P) #stick them all together
  Results<-rbind(Results, Output)
  colnames(Results) <- c("Exposure", "Outcome", "Estimate", "SE", "LCI","UCI", "Pvalue") #name your columns
  
}
}

setwd("/pathname/Gen Nurture/Results")
write.csv(Results, file="pheno_asso.csv", row.names = FALSE, quote=F)



 