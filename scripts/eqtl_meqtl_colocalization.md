#################################################
########## eQTL / meQTL COLOCALIZATION ########## 
#################################################
####### author: amy longtin (amy.l.longtin@vanderbilt.edu)

```bash
nano your_coloc_script.R
```

```R
###### SUBMITTED USING your_coloc_script.slurm
## loading in libraries and data ----
.libPaths(c("/packages/apps/spack/21/opt/spack/linux-rocky8-zen3/gcc-11.2.0/r-4.3.2-pi2xzok5wvekmeawc35yyxkto2o3on5t/rlib/R/library",.libPaths()))
library(tidyverse)
library(data.table)
library(mashr)
library(biomaRt)
library(GenomicRanges)
library(coloc)

tissue_list <- c("liver","muscle","spleen")
args <- commandArgs(TRUE)
task_id <- as.numeric(args[1])
tissue_oi <- tissue_list[task_id]
print(paste0("processing tissue: ",tissue_oi))

# meQTL data
meQTL_mash <- readRDS("your meQTL mashR object")
meQTL_lfsr <- lapply(meQTL_mash, function(x) get_lfsr(x))
meQTL_lfsr <- do.call(rbind.data.frame, meQTL_lfsr)
meQTL_lfsr <- meQTL_lfsr[,c("liver","skeletal_muscle","spleen")]
threshold <- 0.05
meQTL_lfsr$sig_tissues <- apply(meQTL_lfsr < threshold, 1, sum)
meQTL_pm <- lapply(meQTL_mash, function(x) get_pm(x))
meQTL_pm <- do.call(rbind.data.frame, meQTL_pm)
meQTL_pm <- meQTL_pm[,c("liver","skeletal_muscle","spleen")]
meQTL_psd <- lapply(meQTL_mash, function(x) get_psd(x))
meQTL_psd <- do.call(rbind.data.frame, meQTL_psd)
meQTL_psd <- meQTL_psd[,c("liver","skeletal_muscle","spleen")]

# eQTL data
eQTL_mash <- readRDS("your eQTL mashR object")
eQTL_lfsr <- lapply(eQTL_mash, function(x) get_lfsr(x))
eQTL_lfsr <- do.call(rbind.data.frame, eQTL_lfsr)
eQTL_lfsr$sig_tissues <- apply(eQTL_lfsr < threshold, 1, sum)
eQTL_pm <- lapply(eQTL_mash, function(x) get_pm(x))
eQTL_pm <- do.call(rbind.data.frame, eQTL_pm)
eQTL_psd <- lapply(eQTL_mash, function(x) get_psd(x))
eQTL_psd <- do.call(rbind.data.frame, eQTL_psd)

## bringing in the gemma outputs to get the MAF
liver_gemma <- readRDS("/scratch/alongti2/cayo_eQTL/liver/gemma_out_03oct25/liver_GEMMAresults_wGenes_17oct25.rds")
colnames(liver_gemma)[2] <- "snp"
liver_gemma$snp <- gsub(":","_",liver_gemma$snp)
liver_gemma <- liver_gemma[,c("snp","af")]
spleen_gemma <- readRDS('/scratch/alongti2/cayo_eQTL/spleen/gemma_out_03oct25/spleen_GEMMAresults_wGenes_17oct25.rds')
colnames(spleen_gemma)[2] <- "snp"
spleen_gemma$snp <- gsub(":","_",spleen_gemma$snp)
spleen_gemma <- spleen_gemma[,c("snp","af")]
muscle_gemma <- readRDS('/scratch/alongti2/cayo_eQTL/skeletal_muscle/gemma_out_03oct25/skeletal_muscle_GEMMAresults_wGenes_17oct25.rds')
colnames(muscle_gemma)[2] <- "snp"
muscle_gemma$snp <- gsub(":","_",muscle_gemma$snp)
muscle_gemma <- muscle_gemma[,c("snp","af")]

### defining the CpG-Gene pairs based on CpG regionst that are within 20kb of a gene's TSS
meQTLs_in_promoters <- readRDS("/scratch/alongti2/cayo_meQTL/mashR_april26/meQTLs_in_promoters_ofGenes_09april26.rds")
meQTLs_in_promoters2 <- as.data.frame(meQTLs_in_promoters)
colstokeep <- c("first.X.seqnames","first.X.start","first.X.end","first.X.meQTL_id",
                "second.X.seqnames","second.X.start","second.X.end","second.X.strand","second.X.geneID")
meQTLs_in_promoters2 <- meQTLs_in_promoters2[,colstokeep]
colnames(meQTLs_in_promoters2) <- c("cpg_chr","cpg_start","cpg_end","meQTL_id",
                                    "gene_chr","gene_promoterStart","gene_promoterEnd","gene_strand","geneID")
meQTLs_in_promoters2$cpg_id <- paste(meQTLs_in_promoters2$cpg_chr,meQTLs_in_promoters2$cpg_start,meQTLs_in_promoters2$cpg_end,sep = "_")
meQTLs_in_promoters2$meQTL_gene_pairs <- paste(meQTLs_in_promoters2$cpg_id,meQTLs_in_promoters2$geneID,sep = ".")
unique_meQTL_gene_pairs <- meQTLs_in_promoters2[!duplicated(meQTLs_in_promoters2$meQTL_gene_pairs),9:11]

### preparing pm and psd matrices (from both the eQTLs and meQTLs)
## meQTL dfs
# posterior means matrix
colnames(meQTL_pm)[2] <- "muscle"
meQTL_pm$meQTL <- row.names(meQTL_pm)
meQTL_pm <- separate(meQTL_pm,meQTL,into = c("chr","cpg","snp"),sep = "\\.",remove = F)

# psd matrix
colnames(meQTL_psd)[2] <- "muscle"
meQTL_psd$meQTL <- row.names(meQTL_psd)
meQTL_psd <- separate(meQTL_psd,meQTL,into = c("chr","cpg","snp"),sep = "\\.",remove = F)

## eQTL dfs
# posterior means matrix
eQTL_pm$eQTL <- row.names(eQTL_pm)
eQTL_pm <- separate(eQTL_pm,eQTL,into = c("gene","snp"),sep = "_",remove = F)
eQTL_pm <- separate(eQTL_pm,gene,into = c("chr","gene"),sep="\\.")
eQTL_pm$snp <- gsub(":","_",eQTL_pm$snp)

# psd matrix
eQTL_psd$eQTL <- row.names(eQTL_psd)
eQTL_psd <- separate(eQTL_psd,eQTL,into = c("gene","snp"),sep = "_",remove = F)
eQTL_psd <- separate(eQTL_psd,gene,into = c("chr","gene"),sep = "\\.")
eQTL_psd$snp <- gsub(":","_",eQTL_psd$snp)


### making a loop to run coloc.abf
liver_meQTL_sampleSize = 200
liver_eQTL_sampleSize = 237

muscle_meQTL_sampleSize = 195
muscle_eQTL_sampleSize = 231

spleen_meQTL_sampleSize = 222
spleen_eQTL_sampleSize = 232

for (tissue in tissue_oi){
  meQTL_n <- get(paste0(tissue,"_meQTL_sampleSize"))
  eQTL_n <- get(paste0(tissue,"_eQTL_sampleSize"))
  gemma <- get(paste0(tissue,"_gemma"))
  
  res_list <- lapply(1:nrow(unique_meQTL_gene_pairs),function(i){
    # identifying the focal CpG region and gene for this iteration of the loop
    cpg_site <- unique_meQTL_gene_pairs$cpg_id[i]
    gene_id <- unique_meQTL_gene_pairs$geneID[i]
    
    # subsetting the eQTL and meQTL pm and psd dfs to only include the CpG/gene of interest
    meQTL_pm_coloc <- meQTL_pm[meQTL_pm$cpg == cpg_site, ]
    meQTL_psd_coloc <- meQTL_psd[meQTL_psd$cpg == cpg_site, ]
    
    eQTL_pm_coloc <- eQTL_pm[eQTL_pm$gene == gene_id, ]
    eQTL_psd_coloc <- eQTL_psd[eQTL_psd$gene == gene_id, ]
    
    # finding the shared SNPs between the meQTLs and eQTLs for the given CpG and eGene
    matching_snps <- intersect(meQTL_pm_coloc$snp,eQTL_pm_coloc$snp)
    
    # further subsetting the eQTL and meQTL pm and psd dfs so that they only have the snps shared by both QTL type
    meQTL_pm_coloc <- meQTL_pm_coloc[match(matching_snps,meQTL_pm_coloc$snp), ]
    meQTL_psd_coloc <- meQTL_psd_coloc[match(matching_snps,meQTL_psd_coloc$snp), ]
    
    eQTL_pm_coloc <- eQTL_pm_coloc[match(matching_snps,eQTL_pm_coloc$snp), ]
    eQTL_psd_coloc <- eQTL_psd_coloc[match(matching_snps,eQTL_psd_coloc$snp), ]
    
    gemma_coloc <- gemma[match(matching_snps,gemma$snp),]
    
    # now making the datasets for coloc.abf()
    meQTL_coloc <- list(beta = meQTL_pm_coloc[[tissue]],
                        varbeta = meQTL_psd_coloc[[tissue]]^2,
                        snp = meQTL_pm_coloc$snp,
                        N = meQTL_n,
                        MAF = gemma_coloc$af,
                        type = "quant")
    eQTL_coloc <- list(beta = eQTL_pm_coloc[[tissue]],
                       varbeta = eQTL_psd_coloc[[tissue]]^2,
                       snp = eQTL_pm_coloc$snp,
                       N = eQTL_n,
                       MAF = gemma_coloc$af,
                       type = "quant")
    out <- coloc.abf(meQTL_coloc, eQTL_coloc)
    
    tissue_short <- as.data.frame(t(out$summary))
    tissue_short$tissue_oo <- tissue
    tissue_short$cpg <- cpg_site
    tissue_short$gene <- gene_id
    tissue_short$n_snps <- length(matching_snps)
    
    tissue_long <- as.data.frame(out$results)
    tissue_long$cpg <- cpg_site
    tissue_long$gene <- gene_id
    tissue_long$tissue_oo <- tissue
    
    list(short = tissue_short, long = tissue_long)
  })
  
  res_list <- res_list[!sapply(res_list,is.null)]
  short_df <- do.call(rbind,lapply(res_list,function(x) x$short))
  long_df <- do.call(rbind,lapply(res_list,function(x) x$long))
  
  saveRDS(short_df,file = paste0("your output directory and file name start",tissue,"_shortDF.rds"))
  saveRDS(long_df,file = paste0("your output directory and file name start",tissue,"_longDF.rds"))
}

### end R session
q(save="no")

# write out and exit the nano
```

```bash
nano your_coloc_script.slurm
#!/bin/bash
#SBATCH --mem=75GB
#SBATCH --cpus-per-task=16
#SBATCH -t 0-4

ml gsl-2.7.1-gcc-11.2.0
ml r-4.3.2-gcc-11.2.0

Rscript your_coloc_script.R $SLURM_ARRAY_TASK_ID

# write out and exit the nano
sbatch --array=1-XX your_coloc_script.slurm
```
