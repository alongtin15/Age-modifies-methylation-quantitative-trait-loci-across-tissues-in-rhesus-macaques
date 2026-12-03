########################################
########## PQLseq2 SUBMISSION ########## 
### MAIN EFFECT & GxAge APPROACH #1 ####
########################################
####### author: amy longtin (amy.l.longtin@vanderbilt.edu)
# this script was used to test main effect meQTLs (i.e., across all samples) and binned age models as in approach #1 (in which infants, younger adults, and older adults were modeled seperately)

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
library(data.table)

mcounts <- readRDS("your methylation counts matrix for all individuals, infants, younger adults, or older adults")
counts <- readRDS("your total counts matrix for all individuals, infants, younger adults, or older adults")
covariates_matrix <- readRDS("your covariates matrix for all individuals, infants, younger adults, or older adults")
plink <- fread("your vcf for all individuals, infants, younger adults, or older adults")
kinmat_final <- readRDS("your kinship matrix for all individuals, infants, younger adults, or older adults")
snp_cpg_pairs <- readRDS("your SNP-CpG pairs")
colnames(snp_cpg_pairs) <- c("cpg_site","snp_pos")

## some light preprocessing of the plink file
colnames(plink) <- gsub(":(\\d+)_.*", "_\\1", colnames(plink))
filtered_plink <- plink[plink$FID %in% row.names(covariates_matrix),]

## making sure all of the dataframes are in the same order (based on the filtered_plink order)
plink_order <- filtered_plink$FID
mcounts <- mcounts[,plink_order]
counts <- counts[,plink_order]
covariates_matrix <- covariates_matrix[plink_order,]
kinmat_final <- kinmat_final[plink_order,plink_order]

### parallelizing PQLseq ------------
### Store command line arguments
in_args <- commandArgs(trailingOnly = TRUE)
nmodels <- nrow(snp_cpg_pairs)
nchunks <- as.numeric(in_args[1])
thischunk <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
chunksize <- nmodels %/% nchunks
row_start <- (chunksize * (thischunk - 1)) + 1
row_end <- ifelse(nchunks == thischunk, nmodels, chunksize * thischunk)

result_template <- data.frame(
  outcome = NA_character_,
  n = NA_integer_,
  intercept = NA_real_,
  se_intercept = NA_real_,
  beta = NA_real_,
  se_beta = NA_real_,
  pvalue = NA_real_,
  h2 = NA_real_,
  sigma2 = NA_real_,
  converged = NA_character_,
  elapsed_time = NA_real_,
  cpg_site = NA_character_,
  snp_pos = NA_character_,
  stringsAsFactors = FALSE
)

covariates_matrix$age_scaled <- scale(covariates_matrix$age_at_sampling)
results_df <- do.call(rbind, lapply(row_start:row_end, function(x) {
  ## outcome + coverage
  focal_mcounts <- mcounts[snp_cpg_pairs$cpg_site[x], , drop = FALSE]
  focal_cov     <- counts[snp_cpg_pairs$cpg_site[x], , drop = FALSE]
  ## SNP
  snp_name <- snp_cpg_pairs$snp_pos[x]
  if (is.na(snp_name) || !snp_name %in% colnames(filtered_plink)) {
    out <- result_template
    out$converged <- "SNP_NOT_FOUND"
    out$cpg_site <- snp_cpg_pairs$cpg_site[x]
    out$snp_pos  <- snp_name
    return(out)
  }

  focal_snp <- filtered_plink[, snp_name, with = FALSE]
  row.names(focal_snp) <- filtered_plink$FID
  ## covariates (subset only — no mutation)
  cov_sub <- covariates_matrix[
    match(row.names(focal_snp), row.names(covariates_matrix)), ]
  ## kinship (subset + reorder)
  K_sub <- kinmat_final[
    row.names(focal_snp),
    row.names(focal_snp)]
  
  ## design matrix
  new_covariates <- data.frame(
  age = cov_sub$age_scaled,
  binomial_sex = cov_sub$binomial_sex,
  perc_uniq_reads = cov_sub$perc_uniq_reads,
  row.names = row.names(cov_sub))


  ## alignment check
  stopifnot(
    identical(colnames(focal_mcounts), colnames(focal_cov)),
    identical(colnames(focal_mcounts), row.names(focal_snp)),
    identical(colnames(focal_mcounts), row.names(K_sub)),
    identical(colnames(focal_mcounts), row.names(new_covariates))
  )

  ## model fit
  fit <- tryCatch({
    tmp <- PQLseq2::pqlseq2(
      Y = focal_mcounts,
      x = focal_snp,
      K = K_sub,
      lib_size = focal_cov,
      W = new_covariates,
      model = "BMM",
      ncores = 16
    )
    out <- result_template

    common_cols <- intersect(colnames(tmp), colnames(out))
    out[1, common_cols] <- tmp[1, common_cols]
    out$converged <- as.character(tmp$converged[1])
    out

  }, error = function(e) {
    
    out <- result_template
    out$converged <- "ERROR"
    out$elapsed_time <- NA_real_
    out
  })

  fit$cpg_site <- snp_cpg_pairs$cpg_site[x]
  fit$snp_pos  <- snp_cpg_pairs$snp_pos[x]

  fit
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

### SUBMITTED AS: sbatch -t 0-1 -c 16 --mem=20GB --array=1-${num_chunks} your_job_name.R ${num_chunks} ###
```

```bash
sbatch -t 0-1 -c 16 --mem=20GB --array=1-${num_chunks} your_job_name.R ${num_chunks}
```