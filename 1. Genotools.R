###############################################################################
###Extract Polygenic Scores
##Robyn Wootton
#R version 4.0.3 (2020-10-10) -- "Bunny-Wunnies Freak Out"
###############################################################################

#Load in genotools CHECK VERSIOn
install.packages("genotools_0.2.1.zip",  repos=NULL, type = "binary")

library(genotools)
vignette("genotools")

#Install other necessary dependencies
library(dplyr)
library(tidyverse)

#Find which PGS are available
pgs <- available_pgs(geno_data="MoBaPsychGen_v1-ec-eur-batch-basic-qc",
                     pgs_directory="/pathname/",
                     pgs_software="prsice2",
                     pgs_meta=genotools::pgs_metadata)

depression_search <- dplyr::filter(pgs, grepl("depress",Phenotype) | grepl("mdd",Pheno_shortname) )
#mdd2019
wellbeing_search <- dplyr::filter(pgs, grepl("well",Phenotype) | grepl("wb",Pheno_shortname) | grepl("life",Pheno_shortname) | grepl("pos",Pheno_shortname))
#wb_gwama, life_sat, pos_aff
anxiety_search <- dplyr::filter(pgs, grepl("anx",Phenotype) | grepl("anx",Pheno_shortname) )
#anxd corresponds to lifetime anxiety disorder
neuro_search <- dplyr::filter(pgs, grepl("neur",Phenotype) | grepl("neur",Pheno_shortname) )
#neurot2018 (this is also Luciano)

#Extract the PGS
my_pgs <- fetch_pgs(c("mdd2019","wb_gwama", "life_sat","pos_aff", "anxd", "neurot2018"),
                            thresholds=c(1),
                            threshold_range=TRUE,
                            geno_data = "MoBaPsychGen_v1-ec-eur-batch-basic-qc",
                            pgs_directory="//pathname/common/pgs_directory/pgs",
                            pgs_software="prsice2",
                            pgs_meta=genotools::pgs_metadata,
                            maf="0.01",
                            clump="250_1_0.1")



#Regress the PGS onto 20PCs, genotyping batch and imputation batch
my_pgs_procd <- process_pgs(my_pgs,
                                  regress_pgs = TRUE,
                                  geno_data = "MoBaPsychGen_v1-ec-eur-batch-basic-qc",
                                  covs_dir = "//pathname/MoBaPsychGen_v1",
                                  return_covs=TRUE,
                                  analysis_type = NULL)

#Generate PGS-PCA
# We only want to create the PCs based on the residualised scores in this instance
my_pgs_procd_onlyres <- my_pgs_procd %>%
  select(IID, matches("res"))

my_pgs_procd_PCA <- pgs_pca(dat= my_pgs_procd_onlyres,
                                  indid = "IID",
                                  pgs_var_stem = c("mdd2019","wb_gwama", "life_sat","pos_aff", "anxd", "neurot2018"),
                                  return = "pcs")

##Save the PGS-PCA
write.csv(my_pgs_procd_PCA, "/pathname/genotools/PGS-PCA_weighted.csv", row.names = F, quote=F)

# Let's see how the scores at different thresholds correlate with the PC
#mdd
check <- round(cor(my_pgs_procd_PCA %>%
                     select(matches("mdd2019")), use= "pairwise.complete.obs"),2)
check[upper.tri(check)]<- ""
check %>% knitr::kable()
#wb
check <- round(cor(my_pgs_procd_PCA %>%
                     select(matches("wb_gwama")), use= "pairwise.complete.obs"),2)
check[upper.tri(check)]<- ""
check %>% knitr::kable()
#happ
check <- round(cor(my_pgs_procd_PCA %>%
                     select(matches("pos_aff")), use= "pairwise.complete.obs"),2)
check[upper.tri(check)]<- ""
check %>% knitr::kable()
#life_sat
check <- round(cor(my_pgs_procd_PCA %>%
                     select(matches("life_sat")), use= "pairwise.complete.obs"),2)
check[upper.tri(check)]<- ""
check %>% knitr::kable()
#anx
check <- round(cor(my_pgs_procd_PCA %>%
                     select(matches("anxd")), use= "pairwise.complete.obs"),2)
check[upper.tri(check)]<- ""
check %>% knitr::kable()
#neuro
check <- round(cor(my_pgs_procd_PCA %>%
                     select(matches("neurot2018")), use= "pairwise.complete.obs"),2)
check[upper.tri(check)]<- ""
check %>% knitr::kable()
#This one correlates really highly at most thresholds (some of the others don't correlate very highly)

##I need to get the PGS log files for each variable I used
get_pgs_log(c("mdd2019","anxd","wb_gwama", "life_sat","pos_aff", "neurot2018"),
            geno_data = "MoBaPsychGen_v1-ec-eur-batch-basic-qc",
            pgs_directory="//pathname//pgs_directory/pgs",
            pgs_software="prsice2",
            maf="0.01",
            clump="250_1_0.1")

###############################################################################
##Generate scripts for the variables that aren't available
###############################################################################
#These were wellbeing GWAMA, postive affect and life satisfaction
##Wellbeing
make_prsice( user= "p471-robynew",
             jobname = "wb_gwama",
             outcome_type="continuous",
             cpu_time="05:00:00",
             memory="32G",
             inputs_dir="/pathame/",
             outputs_dir="/pathname/common/raw_prsice_output/",
             sumstats_filename = "N_GWAMA_WBspectrum_no23andME.txt_04072019.txt",
             genotype_dir="/pathname/MoBaPsychGen_v1",
             genotype_data="MoBaPsychGen_v1-ec-eur-batch-basic-qc",
             prsice_dir="/pathname/common/prsice/",
             A1 ="A1",
             A2 = "A2",
             stat = "BETA",
             pvalue = "PVAL",
             snp = "MarkerName",
             chr ="CHR",
             bp = "BP",
             thresholds = "5e-08,5e-07,5e-06,5e-05,5e-04,0.001,0.01,0.005,0.1,0.5,1",
             clump_kb = "250",
             clump_p = "1.000000",
             clump_r2 = "0.100000",
             lower = "5e-08",
             maf = "0.01",
             mhc= "exclude",
             add_metadata = TRUE,
             pmid ="30643256")

##Happiness
make_prsice( user= "p471-robynew",
             jobname = "sub_happ",
             outcome_type="continuous",
             cpu_time="05:00:00",
             memory="32G",
             inputs_dir="//pathname/",
             outputs_dir="/pathname/common/raw_prsice_output/",
             sumstats_filename = "MA_PAno23andMe_18022020.txt",
             genotype_dir="/pathname/MoBaPsychGen_v1",
             genotype_data="MoBaPsychGen_v1-ec-eur-batch-basic-qc",
             prsice_dir="/pathname/common/prsice/",
             A1 ="A1",
             A2 = "A2",
             stat = "BETA",
             pvalue = "P",
             snp = "RS",
             chr ="CHR",
             bp = "BP",
             thresholds = "5e-08,5e-07,5e-06,5e-05,5e-04,0.001,0.01,0.005,0.1,0.5,1",
             clump_kb = "250",
             clump_p = "1.000000",
             clump_r2 = "0.100000",
             lower = "5e-08",
             maf = "0.01",
             mhc= "exclude",
             add_metadata = TRUE,
             pmid ="30643256")

##Life Satisfaction
make_prsice( user= "p471-robynew",
             jobname = "life_sat",
             outcome_type="continuous",
             cpu_time="05:00:00",
             memory="32G",
             inputs_dir="/pathname/",
             outputs_dir="/pathname//raw_prsice_output/robyn",
             sumstats_filename = "/common/gwas_sumstats/MA_LSno23andMe_18022020.txt",
             genotype_dir="/pathname/MoBaPsychGen_v1",
             genotype_data="MoBaPsychGen_v1-ec-eur-batch-basic-qc",
             prsice_dir="/pathname/prsice/",
             A1 ="A1",
             A2 = "A2",
             stat = "BETA",
             pvalue = "P",
             snp = "RS",
             chr ="CHR",
             bp = "BP",
             thresholds = "5e-08,5e-07,5e-06,5e-05,5e-04,0.001,0.01,0.005,0.1,0.5,1",
             clump_kb = "250",
             clump_p = "1.000000",
             clump_r2 = "0.100000",
             lower = "5e-08",
             maf = "0.01",
             mhc= "exclude",
             add_metadata = TRUE,
             pmid ="30643256")

##These are merged in at the top of the script now
