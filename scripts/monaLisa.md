####################################################
########## TFBS ENRICHMENT WITH MONALISA  ########## 
####################################################
####### author: amy longtin (amy.l.longtin@vanderbilt.edu)

# STEP 1: preparing per-tissue .bed files of tissue-dependent lead SNP meQTLs
```R
library(tidyverse)
library(data.table)
library(ggplot2)
library(mashr)
library(GenomicRanges)
library(ggcorrplot)
library(monaLisa)
library(JASPAR2020)
library(BSgenome.Mmulatta.UCSC.rheMac10)
library(TFBSTools)
library(SummarizedExperiment)
tissue_list <- c("adrenal","heart","kidney", "liver", "lung", "omental", "pituitary","skeletal_muscle","spleen", "thymus", "thyroid", "whole_blood")

meQTL_mash <- readRDS("your mashR object")
meQTL_lfsr <- lapply(meQTL_mash, function(x) get_lfsr(x))
meQTL_lfsr <- do.call(rbind.data.frame, meQTL_lfsr)
threshold <- 0.05
meQTL_lfsr$sig_tissues <- apply(meQTL_lfsr < threshold, 1, sum)
leadSNPsharing_df <- readRDS("your lead SNP effect size sharing matrix")
leadSNP_df <- data.frame(row.names = rownames(meQTL_lfsr),
                         meQTL = rownames(meQTL_lfsr))
leadSNP_df$shared_all <- ifelse(leadSNP_df$meQTL %in% leadSNPsharing_df$meQTL[leadSNPsharing_df$sum_shared == 12],1,0)
for (tissue in tissue_list) {
  leadSNP_df[[paste0(tissue,"_specific")]] <- ifelse(leadSNP_df$meQTL %in% leadSNPsharing_df$meQTL[leadSNPsharing_df$sum_shared == 1 & leadSNPsharing_df[[tissue]] == 1],1,0)
}

column_order <- c("snp_chr","snp_start","snp_end","snp","TSS_id","anno")
for (tissue in tissue_list){
  tissue_specific <- leadSNP_df %>% 
    dplyr::select(meQTL, !!paste0(tissue, "_specific")) %>% 
    filter(.data[[paste0(tissue, "_specific")]] == 1)
  tissue_specific <- separate(tissue_specific, meQTL, into = c("chr","cpg","snp"),sep = "\\.",remove = F)
  tissue_specific <- separate(tissue_specific, snp, into = c("snp_chr","snp_end"),sep = "_",remove = F)
  tissue_specific$snp_start <- as.numeric(tissue_specific$snp_end) - 1
  tissue_specific$TSS_id <- paste("TSS",1:nrow(tissue_specific),sep = "_")
  tissue_specific$anno <- paste0(tissue,"_specific_leadSNP")
  tissue_specific <- tissue_specific[,column_order]
  
  write.table(tissue_specific, file = paste0("your output directory and file name start",tissue,".bed"),
              row.names = F, col.names = F, quote = F, sep = '\t')
}

shared <- leadSNP_df %>%
  dplyr::select(meQTL, shared_all) %>%
  filter(shared_all == 1)
shared <- separate(shared, meQTL, into = c("chr","cpg","snp"),sep = "\\.",remove = F)
shared <- separate(shared, snp, into = c("snp_chr","snp_end"),sep = "_",remove = F)
shared$snp_start <- as.numeric(shared$snp_end) - 1
shared$anno <- "shared_leadSNP"
shared$TSS_id <- paste0("TSS_",1:nrow(shared))
shared <- shared[,column_order]
write.table(shared, file = 'your tissue shared bed file',
            row.names = F, col.names = F, quote = F, sep = '\t')

background_snps <- fread('your vcf as a bed file')
background_snps <- background_snps[,c(1:4)]
colnames(background_snps) <- c("chr","snp_start","snp_end","snp")
background_snps$anno <- "background_SNPs"
background_snps$TSS_id <- paste0("TSS_",1:nrow(background_snps))
background_snps$chr <- gsub("chr","",background_snps$chr)
colnames(background_snps)[1] <- "snp_chr"
background_snps <- background_snps[, ..column_order]
write.table(background_snps, file = 'your snps for monalisa as a bed file',
            row.names = F, col.names = F, quote = F, sep = '\t')
```

# STEP 2: run monaLisa
```bash
nano monaLisa.R
```

```R
###### SUBMITTED USING monaLisa.slurm
## loading libraries and data ----
.libPaths(c("/packages/apps/spack/21/opt/spack/linux-rocky8-zen3/gcc-11.2.0/r-4.3.2-pi2xzok5wvekmeawc35yyxkto2o3on5t/rlib/R/library",.libPaths()))
library(tidyverse)
library(data.table)
library(mashr)
library(monaLisa)
library(JASPAR2020)
library(BSgenome.Mmulatta.UCSC.rheMac10)
library(TFBSTools)
library(SummarizedExperiment)
tissue_oi <- c("adrenal","heart","kidney", "liver", "lung", "omental", "pituitary",
               "skeletal_muscle","spleen", "thymus", "thyroid", "whole_blood")

for (tissue in tissue_oi){
  tissue_bed <- read.delim(paste0("your .bed files",tissue,".bed"), header = F)
  colnames(tissue_bed) <- c("chr","start","end","snp_pos","TSS_ID","annotation")
  assign(paste0(tissue,"_bed"), tissue_bed)
}

shared_bed <- read.delim("your tissue shared lead SNP bed file", header = F)
colnames(shared_bed) <- c("chr","start","end","snp_pos","TSS_ID","annotation")

background_bed <- read.delim("your background bed file", header = F)
colnames(background_bed) <- c("chr","start","end","snp_pos","TSS_ID","annotation")

pwms <- getMatrixSet(JASPAR2020, opts = list(matrixtype = "PWM", tax_group = "vertebrates"))

# trying on all tissues
tissue_oi2 <- c("adrenal", "heart","kidney", "liver", "lung", "omental", "pituitary",
                "skeletal_muscle","spleen", "thymus", "thyroid", "whole_blood","background","shared")
for (tissue in tissue_oi2) {
  tissue_bed <- get(paste0(tissue,"_bed"))
  granges <- GRanges(seqnames = paste0("chr", tissue_bed$chr),
                     ranges = IRanges(start = tissue_bed$start, end = as.numeric(tissue_bed$end)))
  granges <- resize(granges, width = 101, fix = "center")
  
  assign(paste0(tissue,"_granges"),granges)
}
specific_v_shared <- getSeq(BSgenome.Mmulatta.UCSC.rheMac10, c(adrenal_granges,heart_granges,kidney_granges,liver_granges,lung_granges,omental_granges,pituitary_granges,skeletal_muscle_granges,spleen_granges,thymus_granges,thyroid_granges,whole_blood_granges,shared_granges, background_granges))
bins_specific_v_shared <- factor(rep(
  c("adrenal","heart","kidney", "liver", "lung", "omental", "pituitary",
    "skeletal_muscle","spleen", "thymus", "thyroid", "whole_blood","shared","background"),
  times = c(length(adrenal_granges),
            length(heart_granges),
            length(kidney_granges),
            length(liver_granges),
            length(lung_granges),
            length(omental_granges),
            length(pituitary_granges),
            length(skeletal_muscle_granges),
            length(spleen_granges),
            length(thymus_granges),
            length(thyroid_granges),
            length(whole_blood_granges),
            length(shared_granges),
            length(background_granges))
))
se_specific_v_shared <- calcBinnedMotifEnrR(seqs = specific_v_shared, bins = bins_specific_v_shared,
                                            pwmL = pwms, verbose = T)
saveRDS(se_specific_v_shared, file = "your output directory and file name")
q(save="no")

# write out and exit the nano
```

```bash
nano monaLisa.sh
#!/bin/bash
#SBATCH -t 0-6
#SBATCH --mem=150GB
#SBATCH --cpus-per-task=8

ml gsl-2.7.1-gcc-11.2.0
ml r-4.3.2-gcc-11.2.0

Rscript monaLisa.R

# write out and exit the nano
sbatch monaLisa.sh
```
