##################################################
########## PQLseq2 MATRIX PREPROCESSING ########## 
##################################################
# author: amy longtin (amy.l.longtin@vanderbilt.edu)

## loading libraries and data ----
library(tidyverse)
library(dplyr)
library(ggplot2)
library(PQLseq)
library(bsseq)
library(data.table)

metadata <- read.delim('your metadata')
mcounts <- fread('your methylation counts matrix')
coverage <- fread('your total counts matrix')
plink <- fread('your vcf as a raw file', select = c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"))
kinmat <- readRDS('your grm')
snp_cpg_pairs <- fread('your SNP-CpG pairs')


#### filtering dataframes so that everything matches and can be fed to the PQLseq loop ----
# changing snp nomenclature so it matches the other dataframes
colnames(plink) <- gsub(":(\\d+)_.*", "_\\1", colnames(plink))

## creating the covariates matrix (individual, age, sex, unique reads)
# including only samples in the rds object
filt_metadata <- metadata %>%
  filter(lid_pid %in% colnames(mcounts))

# selecting which columns i want (sex, age, uniquely mapped reads)
covariates_matrix <- filt_metadata[,c(1:5, 16, 20)]
covariates_matrix$perc_uniq_reads <- covariates_matrix$unique/covariates_matrix$reads

## snp-cpg pairs
# again matching the chr-position nomenclature to the other dataframes
snp_cpg_pairs$cpgREGION <- paste(snp_cpg_pairs$V1, snp_cpg_pairs$V4, snp_cpg_pairs$V5, sep = "_")
snp_cpg_pairs$cpgREGION <- gsub("chr", "", snp_cpg_pairs$cpgREGION)
snp_cpg_pairs$snp <- paste(snp_cpg_pairs$V6, snp_cpg_pairs$V8, sep = "_")
snp_cpg_pairs$snp <- gsub("chr", "", snp_cpg_pairs$snp)
snp_cpg_pairs <- snp_cpg_pairs[,c(1:8,16,17)]

#### matching the order of everything to the plink order ----
## renaming the mcounts and coverage matrices from vantageID to monkeyID  
colnames(mcounts) == covariates_matrix$lid_pid
  # all true
colnames(coverage) == covariates_matrix$lid_pid
  # all true
colnames(mcounts) <- covariates_matrix$monkey_id
colnames(coverage) <- covariates_matrix$monkey_id
covariates_matrix <- covariates_matrix[,-c(2:5)]


# ordering mcounts and coverage matrices so that they are the same as the plink order
remove_from_plink <- setdiff(plink$FID, colnames(mcounts))
filtered_plink <- plink %>%
  filter(!FID %in% remove_from_plink)
remove_from_rds <- setdiff(colnames(mcounts), filtered_plink$FID)
filtered_mcounts <- mcounts %>%
  select(-all_of(remove_from_rds))
filtered_coverage <- coverage %>%
  select(-all_of(remove_from_rds))
filtered_plink$FID == colnames(filtered_mcounts)
  # all true
filtered_plink$FID == colnames(filtered_coverage)
  # all true
covariates_matrix <- covariates_matrix %>%
  filter(monkey_id %in% colnames(filtered_mcounts))


## ordering the covariates matrix  
filtered_plink$FID == covariates_matrix$monkey_id
  # all true
row.names(covariates_matrix) <- covariates_matrix$monkey_id
covariates_matrix$binomial_sex <- ifelse(covariates_matrix$individual_sex == "M", 1, 0)
covariates_matrix <- covariates_matrix[,3:5]

## ordering the kin matrix
kinmat <- as.data.frame(kinmat)
kinmat_final <- kinmat %>%
  select(all_of(colnames(filtered_mcounts))) %>%
  filter(row.names(kinmat) %in% colnames(filtered_mcounts))

## saving matrices for later reading in ----
saveRDS(filtered_mcounts, file = 'your methylation counts matrix for PQLseq2')
saveRDS(filtered_coverage, file = 'your total counts matrix for PQLseq2')
saveRDS(covariates_matrix, file = 'your covariates matrix for PQLseq2')
saveRDS(kinmat_final, file = 'your kinship matrix for PQLseq2')
