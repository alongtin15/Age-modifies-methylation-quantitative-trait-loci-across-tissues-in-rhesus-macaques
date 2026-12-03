##############################################################
########## meQTL MASHR ACROSS TISSUES OR AGE GROUPS ########## 
##############################################################
####### author: amy longtin (amy.l.longtin@vanderbilt.edu)

```bash
nano your_script_name.R
```

```R
###### SUBMITTED USING your_script_name.slurm
## loading in libraries and data ----
.libPaths(c("/packages/apps/spack/21/opt/spack/linux-rocky8-zen3/gcc-11.2.0/r-4.3.2-pi2xzok5wvekmeawc35yyxkto2o3on5t/rlib/R/library",.libPaths()))
library(mashr)
library(tidyverse)
library(data.table)
library(flashier)
set.seed(112233)
group_list <- c("XX","YY","ZZ")

# loading model results (and some slight adjustments)
for (i in group_list) {
  df <- read_csv(paste0("pqlseq output for",i,".csv"))
  colnames(df)[1] <- "model"
  df <- df %>% filter(!is.na(model) | converged == "FALSE")
  df$meQTL <- paste(df$cpg_site, df$snp_pos, sep = ".")
  df <- na.omit(df[!duplicated(df$meQTL),])
  df$fdr_pval <- p.adjust(df$pvalue, method = "fdr")

  assign(paste0(age,"_df"),df)
}

## prepping models for mashR ----
# making all of the ages into one object
list <- lapply(paste0(group_list,"_df"),get)
names(list) <- group_list

# finding the common meQTLs and filtering for only common sites
common_meQTLs <- Reduce(intersect, lapply(list, function(df) df$meQTL))
age_list <- lapply(list, function(df) {
  df <- as.data.frame(df)
  rownames(df) <- df$meQTL
  df <- df[common_meQTLs,]
})

# identifying the strong common sites (fdr_pval < 0.05)
strong_common <- Reduce(union, lapply(list, function(df) {
  df$meQTL[df$fdr_pval < 0.05]
}))

# getting set up for mashR
coef <- as.data.frame(setNames(lapply(list, `[[`,"beta"),names(ist)))
rownames(coef) <- common_meQTLs
se <- as.data.frame(setNames(lapply(list, `[[`,"se_beta"),names(list)))
rownames(se) <- common_meQTLs
data.all <- mash_set_data(as.matrix(coef),as.matrix(se))
data.strong = mash_set_data(as.matrix(coef[strong_common,]), as.matrix(se[strong_common,]))

## filtering by chr
# chromosomes <- 1:20
# subset_mash_by_chr <- function(data, chr) {
  # pattern <- paste0("^", chr, "_")
  # rows <- grepl(pattern, rownames(data$Bhat))
  # mash_set_data(data$Bhat[rows, ], data$Shat[rows, ])
# }
# dataALL_by_chr <- lapply(chromosomes, function(chr) subset_mash_by_chr(data.all, chr))
# names(dataALL_by_chr) <- paste0("chr", chromosomes)
# dataSTRONG_by_chr <- lapply(chromosomes, function(chr) subset_mash_by_chr(data.strong, chr))
# names(dataSTRONG_by_chr) <- paste0("chr", chromosomes)

## running mashR on a chr by chr basis ----
# making a function to run mashR across the lists
lets_do_mashR <- function(data.all, data.strong) {
  # estimate correlations and update mash objects
  # https://stephenslab.github.io/mashr/articles/intro_correlations.html
  V.simple = estimate_null_correlation_simple(data.all)
  data.all.cor = mash_update_data(data.all, V=V.simple)
  data.strong.cor = mash_update_data(data.strong, V=V.simple)
  
  # https://stephenslab.github.io/mashr/articles/intro_mash_dd.html
  U.pca = cov_pca(data.strong.cor,2)
  U.f = cov_flash(data.strong.cor)
  U.ed = cov_ed(data.strong.cor, c(U.f, U.pca))
  U.c = cov_canonical(data.all.cor)
  m   = mash(data.all.cor, c(U.c,U.ed))
  return(m)
}
# mash.chrs <- mapply(lets_do_mashR, dataALL_by_chr, dataSTRONG_by_chr, SIMPLIFY = FALSE)
mash.chrs <- lets_do_mashR(data.all, data.strong)
saveRDS(mash.chrs, file = paste0("your output directory and file"))

### end R session
q(save="no")

# write out and exit the nano
```

```bash
nano your_script_name.slurm
#!/bin/bash
#SBATCH --mem=150GB
#SBATCH --cpus-per-task=16
#SBATCH -t 0-10

ml gsl-2.7.1-gcc-11.2.0
ml r-4.3.2-gcc-11.2.0

Rscript your_script_name.R

# write out and exit the nano
sbatch your_script_name.slurm
```
