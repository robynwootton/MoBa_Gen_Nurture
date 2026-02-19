##############################################################
##Running genetic nurture analysis
#Robyn Wootton
#Begun August 2022, checked Jan 2024
#R version 4.0.3 (2020-10-10) -- "Bunny-Wunnies Freak Out"
##############################################################
rm(list=ls())

#remove older version of phenotools
#remove.packages("phenotools")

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
#Parent measures to validate PRS:
#SCL depression
#neuroticism (from International Personality Item Pool (IPIP) Big-Five factor markers)
#wellbeing
#SCL anxiety

#Child measures as outcomes
#The Child Behaviour Checklist (CBCL) at ages 18 months, 36 months and 5 years

#Covariates
#child sex
#year of birth
#birth related variables
#age at data collection
#parental sociodemographic and health related variables

##Extract the variables from phenotools
#Install the latest version of the phenotools package
install.packages("/pathname/phenotools_0.3.1.zip", repos=NULL, type = "binary")
library("phenotools")
library(dplyr)
library(haven)
library(tidyr)

#find the variables
phenovars <- available_variables(source = "moba")
phenovars$var_name

#Find the variables e.g.
#phen8 <- subset(phenovars, phenovars$questionnaire=="Q8yrs")

##Scales we want to extract:
#cbcl_ext_c_18m
#cbcl_ext_c_5yr
#cbcl_ext_c_3yr
#cbcl_int_c_18m
#cbcl_int_c_5yr
#cbcl_int_c_3yr
#scl_anx_m_q3
#scl_dep_m_q3
#scl_anx_m_6m
#scl_dep_m_6m
#scl_anx_m_18m
#scl_dep_m_18m
#scl_anx_m_5yr
#scl_dep_m_5yr
#scl_anx_m_3yr
#scl_dep_m_3yr
#scl_anx_m_8yr
#scl_dep_m_8yr
#scl_anx_f_far
#scl_dep_f_far
#scl_anx_f_far2
#scl_dep_f_far2
#ipip_neu_m_q5yr
#ipip_neu_f_qfar
#des_enjoy_m_q3
#des_enjoy_f_far
#des_enjoy_m_6m
#des_enjoy_m_18m
#des_enjoy_m_3yr
#swls_m_q1
#swls_m_q3
#swls_m_6m
#swls_m_3yr
#swls_m_5yr
#swls_m_8yr
#swls_f_far
#swls_f_far2
#eas_emo_c_18m
#eas_emo_c_3yr
#eas_emo_c_5yr   

#Missing from phenotools = SES and happiness vars
#I can't find any better than the differential enjoyment scale for happiness


##Use phenotools to read in the outcomes
pheno <- curate_dataset(variables_required=c("scl_anx_m_q3", "scl_dep_m_q3","cbcl_ext_c_18m", "cbcl_ext_c_5yr", "cbcl_ext_c_3yr" , "cbcl_int_c_18m", "cbcl_int_c_5yr",
                                             "cbcl_int_c_3yr",  "scl_anx_m_6m" ,"scl_dep_m_6m", "scl_anx_m_18m",
                                             "scl_dep_m_18m", "scl_anx_m_5yr", "scl_dep_m_5yr", "scl_anx_m_3yr", "scl_dep_m_3yr", "scl_anx_m_8yr",
                                             "scl_dep_m_8yr", "ipip_neu_m_q5yr", "eas_emo_c_18m", "eas_emo_c_3yr", "eas_emo_c_5yr",
                                             "des_enjoy_m_q3", "des_enjoy_m_6m", "des_enjoy_m_18m",
                                             "des_enjoy_m_3yr", "swls_full_m_q1", "swls_full_m_q3", "swls_full_m_6m", "swls_full_m_3yr", "swls_full_m_5yr", "swls_full_m_8yr",
                                             "scl_anx_f_far", "scl_dep_f_far", "scl_anx_f_far2", "scl_dep_f_far2","ipip_neu_f_qfar", "des_enjoy_f_far", "swls_full_f_far", "swls_full_f_far2"),
                        pheno_data_root_dir="/pathname/MoBaPhenoData/PDB2306_MoBa_V12/SPSS/",
                        PDB="2306",
                        moba_data_version=12,
                        completion_threshold=0.5,
                        return_items=FALSE,
                        consistent_items=FALSE,
                        out_format="merged_df")
summary(pheno)
head(pheno)

#Read in SES variables
ses_m <- read_spss("/pathname/MoBaPhenoData/PDB2306_MoBa_v12/SPSS/PDB2306_Q1_v12.sav")
ses_m <- subset(ses_m, select=c("PREG_ID_2306", "AA1315","AA1316", "AA1317", "AA1355", "AA1353"))
pheno <- merge(pheno, ses_m, by.x="preg_id", by.y="PREG_ID_2306", all.x=T)

#AA1315 = Mother's income
#AA1316 = Mother reported father income
#AA1317 = Is it possible for your household to manage financially without your income? 1-No, 2-Yes, but with difficulty, 3-Yes, without difficulty
#AA1355 = maternal smoking
#AA1353 = father smoking

#Get sex from MBRN (1=male and 2=female)
sex <- read_spss("/pathname/MoBaPhenoData/PDB2306_MoBa_v12/SPSS/PDB2306_MBRN_541_v12.sav")
sex <- subset(sex, select=c("PREG_ID_2306", "BARN_NR", "KJONN"))
#Clean the sex var
table(sex$KJONN)
sex$KJONN[sex$KJONN==0] <- NA
sex$KJONN[sex$KJONN==3] <- NA
#merge into data
pheno <- merge(pheno, sex, by.x=c("preg_id","BARN_NR"), by.y=c("PREG_ID_2306","BARN_NR"), all.x=T)

#Save the pheno only data
write.csv(pheno, "/pathname/Gen Nurture/Data/gen_nurture_phenonly_082023.csv", row.names=F, quote=F)

##############################################################################
## Read in the polygenic scores for the full sample (created on genotools)
##############################################################################
#read in the PGS
pgs <- read.csv("/pathname/Gen Nurture/Data/PGS/genotools/PGS-PCA_weighted.csv", header=T)
str(pgs)

#if you read in multiple files from andrea, then merge on genetic id here

#Subset to the PGS-PCA only
pgs_pca <- subset(pgs, select=c("IID", "mdd2019.pgs.pc", "wb_gwama.pgs.pc", "life_sat.pgs.pc", "pos_aff.pgs.pc", 
                                "anxd.pgs.pc", "neurot2018.pgs.pc" ))

rm(pgs)

##Check the PRS distribution and standardise
hist(pgs_pca$mdd2019.pgs.pc)
mean(pgs_pca$mdd2019.pgs.pc, na.rm=T)
sd(pgs_pca$mdd2019.pgs.pc, na.rm=T)

hist(pgs_pca$wb_gwama.pgs.pc)
mean(pgs_pca$wb_gwama.pgs.pc, na.rm=T)
sd(pgs_pca$wb_gwama.pgs.pc, na.rm=T)

hist(pgs_pca$life_sat.pgs.pc)
mean(pgs_pca$life_sat.pgs.pc, na.rm=T)
sd(pgs_pca$life_sat.pgs.pc, na.rm=T)

hist(pgs_pca$pos_aff.pgs.pc)
mean(pgs_pca$pos_aff.pgs.pc, na.rm=T)
sd(pgs_pca$pos_aff.pgs.pc, na.rm=T)

hist(pgs_pca$anxd.pgs.pc)
mean(pgs_pca$anxd.pgs.pc, na.rm=T)
sd(pgs_pca$anxd.pgs.pc, na.rm=T)

hist(pgs_pca$neurot2018.pgs.pc)
mean(pgs_pca$neurot2018.pgs.pc, na.rm=T)
sd(pgs_pca$neurot2018.pgs.pc, na.rm=T)

#All nice and normally distributed
#And they are already scaled to mean = 0 and SD = 1

########################################################################################
##Merge in the genetic linker file
########################################################################################
#Read in the linkage file
setwd ("/pathname/genetic/MoBaPsychGen_v1")
link <- read.table("MoBaPsychGen_v1-ec-eur-batch-basic-qc-cov.txt", header=T, sep="\t")
head(link)

#merge FID from the fam file into the linker file (will use later)
fam <- read.table("/pathname/genetic/MoBaPsychGen_v1/MoBaPsychGen_v1-ec-eur-batch-basic-qc.fam", header=F)
colnames(fam) <- c("FID_fam", "IID","FatherID", "MotherID", "sex", "Phenotype" )
head(fam)
#subset to the vars I want
fam <- subset(fam, select=c("FID_fam", "IID"))
link_fam <- merge(link, fam, by="IID",  all.x=T)
summary(link_fam)

#####################################################################################
##Merge in mother, father and child trio data
########################################################################################
#GENOTYPE README:
#There are significant genotyping plate, genotyping batch, and imputation batch effects.
#Therefore, we highly recommend including these as covarates in all analyses.
#The ID_2306 column contains the F_ID_2306 for fathers, the M_ID_2306 for mothers, and the PREG_ID_BARN_NR for children (created using the command paste(child$PREG_ID, child$BARN_NR, sep="_") in R).

#So because mothers and fathers can have multiple children in MoBa...
#I will match on child genotype, because that will help me identify the PREG_ID that links mum and dad

##Children
link_child <- subset(link_fam, link_fam$Role=="Child")
link_child <- merge(link_child, pgs_pca, by="IID", all.x=T)
colnames(link_child) <- paste(colnames(link_child), "CHILD", sep="_")
#N = 76,530
data_child <- pheno
#Now link to the genetic IDs
data_child$PREG_ID_BARN_NR <- paste(data_child$preg_id, data_child$BARN_NR, sep="_")
gen_child <- merge(data_child, link_child, by.x="PREG_ID_BARN_NR", by.y="ID_2306_CHILD", all.x=T)
#Count how many genetic IDs there are
table(is.na(gen_child$SENTRIXID))
#N = 76,418

## Mothers
link_mothers <- subset(link_fam, link_fam$Role=="Mother")
link_mothers <- merge(link_mothers, pgs_pca, by="IID", all.x=T)
colnames(link_mothers) <- paste(colnames(link_mothers), "MUM", sep="_")
#N = 77,564
#Read in the mother ID
setwd ("/pathname/MoBaPhenoData/PDB2306_MoBa_v12/SPSS")
id_vars <- read_sav("PDB2306_SV_INFO_v12.sav")
m_id <- id_vars[c("PREG_ID_2306", "M_ID_2306")]
#merge in the dataset that contains mother ID
phen_mum <- pheno[c("preg_id", "BARN_NR")]
data_mothers <- merge(phen_mum, m_id, by.x="preg_id", by.y="PREG_ID_2306", all.x=T)
#Now link to the genetic IDs
gen_mothers <- merge(data_mothers, link_mothers, by.x="M_ID_2306", by.y="ID_2306_MUM", all.x=T)
#Count how many genetic IDs there are
table(is.na(gen_mothers$SENTRIXID))
#N=94,476 (because of women with multiple births and multiple pregnancies in MoBa)

##Fathers
link_fathers <- subset(link_fam, link_fam$Role=="Father")
link_fathers <- merge(link_fathers, pgs_pca, by="IID", all.x=T)
colnames(link_fathers) <- paste(colnames(link_fathers), "DAD", sep="_")
#N = 53,315
#merge in the father ID
d_id <- id_vars[c("PREG_ID_2306", "F_ID_2306")]
phen_dad <- pheno[c("preg_id", "BARN_NR")]
data_fathers <- merge(phen_dad, d_id, by.x="preg_id", by.y="PREG_ID_2306", all.x=T)
#Now link to the genetic IDs
gen_fathers <- merge(data_fathers, link_fathers, by.x="F_ID_2306", by.y="ID_2306_DAD", all.x=T)
#Count how many genetic IDs there are
table(is.na(gen_fathers$SENTRIXID))
#N=64,097 (because of men with multiple births and multiple pregnancies in MoBa)

###################################################################################
# Merge child, mother and father datasets
###################################################################################

#merge on pregnancy ID
dataset_merged <- merge(gen_child, gen_mothers, by=c("preg_id","BARN_NR"), all=T)
dataset_merged <- merge(dataset_merged, gen_fathers, by=c("preg_id","BARN_NR"), all=T)
#N = 114,124

#But the problem is that first child isn't necessarily the child that these men/women had together?
#Check for duplicate IDs
sum(duplicated(na.omit(dataset_merged$SENTRIXID_CHILD))) #0
sum(duplicated(na.omit(dataset_merged$SENTRIXID_MUM))) #16,955
sum(duplicated(na.omit(dataset_merged$SENTRIXID_DAD))) #10,816

#Subset this dataset to those who have maternal, paternal and child PGS
#This should be the same for all of the PRS so I can just use one as a guide
dataset_merged$full_trio <- ifelse(!is.na(dataset_merged$mdd2019.pgs.pc_CHILD) & !is.na(dataset_merged$mdd2019.pgs.pc_MUM) & !is.na(dataset_merged$mdd2019.pgs.pc_DAD), 1, 0)
table(dataset_merged$full_trio)
#N=42,191 related trios (see below for N related trios WITH phen data)

#Save the dataset
write.csv(dataset_merged, "/pathname/Gen Nurture/Data/gen_nurture_dataset_082023_related.csv", row.names=F, quote=F)

#Create N related trios for table 1 
rel_trios <- subset(dataset_merged, dataset_merged$full_trio==1)
colnames(rel_trios)
rel_trios <- rel_trios[c(7:12, 18:20)]
desc <- psych::describe(rel_trios)
#save
write.csv(desc, "/pathname/Gen Nurture/Results/N_trios_related.csv", row.names=T, quote=F)

#Create N full sample mothers for table 1
rel_mothers <- subset(dataset_merged, complete.cases(dataset_merged$mdd2019.pgs.pc_MUM))
colnames(rel_mothers)
#remove duplicates (because some mothers have multiple children)
rel_mothers <- rel_mothers %>%
  arrange(m_id) %>%
  distinct(m_id, .keep_all = TRUE)
rel_mothers <- rel_mothers[c(7:12, 18:20)]
desc <- psych::describe(rel_mothers)
#save
write.csv(desc, "/pathname/Gen Nurture/Results/N_mothers_related.csv", row.names=T, quote=F)

#Create N full sample fathers for table 1
rel_fathers <- subset(dataset_merged, complete.cases(dataset_merged$mdd2019.pgs.pc_DAD))
colnames(rel_fathers)
#remove duplicates (because some mothers have multiple children)
rel_fathers <- rel_fathers %>%
  arrange(f_id) %>%
  distinct(f_id, .keep_all = TRUE)
rel_fathers <- rel_fathers[c(7:12, 18:20)]
desc <- psych::describe(rel_fathers)

#save
write.csv(desc, "/pathname/Gen Nurture/Results/N_fathers_related.csv", row.names=T, quote=F)
                      
#Create N full sample children for table 1
rel_child <- subset(dataset_merged, complete.cases(dataset_merged$mdd2019.pgs.pc_CHILD))
colnames(rel_child)
rel_child <- rel_child[c(7:12, 18:20)]
desc <- psych::describe(rel_child)

#save
write.csv(desc, "/pathname/Gen Nurture/Results/N_child_related.csv", row.names=T, quote=F)

###################################################################################
## Now to create an unrelated trio sample 
###################################################################################
#Restrict to full trios (because we will need this for analysis anyway)
trios <- subset(dataset_merged, dataset_merged$full_trio==1)

#Check how many are duplicated across families
sum(duplicated(na.omit(trios$FID_CHILD))) #12,140
sum(duplicated(na.omit(trios$FID_fam_CHILD))) #12,140 (which is good because I hoped these were equal)

#Now we will drop one of each trio with a duplicated FID
#We will prioritise those with child phenotype data

#create a var that counts pheno data
colnames(trios)
trios$phen_count <- apply(trios[c(7:12)], 1, function(x) sum(is.na(x))) ####CHECK col numbers each time
table(trios$phen_count)
#check it worked:
View(select(trios, cbcl_ext_c_18m, cbcl_ext_c_5yr, cbcl_ext_c_3yr, cbcl_int_c_18m, cbcl_int_c_5yr, cbcl_int_c_3yr, phen_count))

#Now arrange the FID in order, ordered by the number of phenotype vars are complete
sum(is.na(trios$FID_CHILD)) #0
sorted <- trios %>%
  arrange(FID_CHILD, phen_count)
#Check that has ordered them correctly (when FID is duplicated then the families with the lowest number of NAs for CBCL observations should come first)
View(select(sorted, preg_id, FID_CHILD, phen_count))

#Now keep only the first occurence of each FID
#(The more phen data they have, then they are listed firs, so keeping the first occurence maximises the phen data)
sorted <- trios %>%
  arrange(FID_CHILD, phen_count) %>%
  distinct(FID_CHILD, .keep_all = TRUE)
#Check if this has worked
View(select(sorted, preg_id, FID_CHILD, phen_count))

#check for duplicates
sum(duplicated(na.omit(sorted$FID_CHILD))) #0
sum(duplicated(na.omit(sorted$FID_fam_CHILD))) #0
#N = 30,051

#Save the unrelated trios
write.csv(sorted, "/pathname/Gen Nurture/Data/gen_nurture_dataset_082023_unrelated.csv", row.names=F, quote=F)

#Create N for table 1
unrel_trios <- subset(sorted, sorted$full_trio==1)
colnames(unrel_trios)
unrel_trios <- unrel_trios[c(7:12, 18:20)]
desc <- psych::describe(unrel_trios)

#save
write.csv(desc, "/pathname/Gen Nurture/Results/N_trios_unrelated.csv", row.names=T, quote=F)

trios<- read.csv("/pathname/Gen Nurture/Data/gen_nurture_dataset_082023_unrelated.csv", header=T)

#behavioural difficulties
colnames(trios)
#N = 29,996
mothers <- trios
mothers <- subset(mothers, complete.cases(mothers$mdd2019.pgs.pc_MUM))
mothers <- mothers[order(mothers$m_id, decreasing=TRUE),]
mothers <- mothers[!duplicated(mothers$m_id),]
#N = 29,996
child <- trios
colnames(child)
child$count_NA <- rowSums(is.na(child[c(7:9)])) #check that they have at least one out of outcomes, sex or genotype
table(child$count_NA) 
#those with zero missing = 12,015

#emotional difficulties
child <- trios
colnames(child)
child$count_NA <- rowSums(is.na(child[c(10:12)])) #check that they have at least one out of outcomes, sex or genotype
table(child$count_NA) 
#those with zero missing = 12,002

#irritable temperaments
child <- trios
colnames(child)
child$count_NA <- rowSums(is.na(child[c(18:20)])) #check that they have at least one out of outcomes, sex or genotype
table(child$count_NA) 
#those with zero missing = 11,945




