########################################
########## PQLseq2 SUBMISSION ########## 
########## MAIN EFFECT meQTLs ##########
########################################
####### author: amy longtin (amy.l.longtin@vanderbilt.edu)


```bash
nano your_job_name.R
```
```R
#!/usr/bin/env /packages/apps/spack/21/opt/spack/linux-rocky8-zen3/gcc-11.2.0/r-4.3.2-pi2xzok5wvekmeawc35yyxkto2o3on5t/bin/Rscript

print(as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID")))
in_args <- commandArgs(trailingOnly = TRUE)
print(as.numeric(in_args[1]))

## loading in libraries and data ----
.libPaths(c("/packages/apps/spack/21/opt/spack/linux-rocky8-zen3/gcc-11.2.0/r-4.3.2-pi2xzok5wvekmeawc35yyxkto2o3on5t/rlib/R/library",.libPaths()))
library(doParallel)
library(parallel)
library(Rcpp)
library(Matrix)
library(tidyverse)
library(dplyr)
library(PQLseq2)
library(bsseq)
library(data.table)

mcounts <- readRDS('your methylation counts matrix for PQLseq2')
counts <- readRDS('/your total counts matrix for PQLseq2')
covariates_matrix <- readRDS('your covariates matrix for PQLseq2')
plink <- fread('your vcf as a raw file')
kinmat_final <- readRDS('your kinship matrix for PQLseq2')
snp_cpg_pairs <- fread('your SNP-CpG pairs')

## some light preprocessing ----
# snp-cpg pairs column cleanup
snp_cpg_pairs$cpgREGION <- paste(snp_cpg_pairs$V1, snp_cpg_pairs$V4, snp_cpg_pairs$V5, sep = "_")
snp_cpg_pairs$cpgREGION <- gsub("chr", "", snp_cpg_pairs$cpgREGION)
snp_cpg_pairs$snp <- paste(snp_cpg_pairs$V6, snp_cpg_pairs$V8, sep = "_")
snp_cpg_pairs$snp <- gsub("chr", "", snp_cpg_pairs$snp)
snp_cpg_pairs <- snp_cpg_pairs[,c(1:8,16,17)]

# plink file cleanup
colnames(plink) <- gsub(":(\\d+)_.*", "_\\1", colnames(plink))
remove_from_plink <- c()
filtered_plink <- plink %>%
  filter(!FID %in% remove_from_plink)

### Parallelizing PQLseq ------------
### Store command line arguments
in_args <- commandArgs(trailingOnly = TRUE)

nmodels <- nrow(snp_cpg_pairs)
nchunks <- as.numeric(in_args[1])
thischunk <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
chunksize <- nmodels %/% nchunks
row_start <- (chunksize * (thischunk - 1)) + 1
row_end <- ifelse(nchunks == thischunk, nmodels, chunksize * thischunk)


results_df <- do.call(rbind, lapply(X = row_start:row_end, FUN = function(x){
  focal_mcounts <- mcounts[which(row.names(mcounts) %in% snp_cpg_pairs$cpgREGION[x]),]
  focal_cov <- counts[which(row.names(counts) %in% snp_cpg_pairs$cpgREGION[x]),]
  plink_df <- as.data.frame(filtered_plink)
  focal_snp <- plink_df %>%
    dplyr::select(snp_cpg_pairs$snp[x])
  row.names(focal_snp) <- plink_df$FID
  covariates_matrix_sub <- covariates_matrix[match(row.names(focal_snp), row.names(covariates_matrix)),]

  fit <- tryCatch({
    PQLseq2::pqlseq2(Y = focal_mcounts, 
                     x = focal_snp, 
                     K = kinmat_final,
                     lib_size = focal_cov, 
                     W = covariates_matrix_sub, 
                     model = "BMM",
                     ncores = 16)
  }, error = function(e) {
    return(data.frame(converged = "ERROR", site = snp_cpg_pairs$cpgREGION[x], message = as.character(e$message)))
  })

  if ("converged" %in% colnames(fit) && fit$converged == "ERROR") {
    return(fit)
  }

  fit$n <- as.numeric(fit$n)
  fit$cpg_site <- row.names(focal_mcounts)
  fit$snp_pos <- colnames(focal_snp)

  return(fit)
}))

### save output 
write.csv(results_df, paste0("your output file path and file name", formatC(thischunk, width = 6, flag = 0), ".csv"))

### Print info 
print(paste0("n(models) = ", nmodels,
             "\nn(chunks) = ", nchunks,
             "\nchunk #", thischunk,
             "\nchunk size = ", chunksize,
             "\n start at row: ", row_start,
             "\n end at row: ", row_end))

### end R session
q(save="no")
```
```bash
sbatch --mem=20G -t 0-4 -c 16 --array=1-${your number of chunks} your_job_name.R ${your number of chunks}
```