###################################################
########## GENE EXPRESSION NORMALIZATION ########## 
###################################################
# author: amy longtin (amy.l.longtin@vanderbilt.edu)

## loading in data and libraries ----
library(tidyverse)
library(data.table)
library(ggplot2)
library(edgeR)
library(biomaRt)

metadata <- readRDS('your metadata matrix')
counts <- readRDS('your raw gene expression matrix')

## making normalized counts matrix for each tissue ----
# filtering for samples in the metadata
counts <- counts[,colnames(counts) %in% metadata$sample]

# make dge object
dge <- DGEList(counts)
dge <- calcNormFactors(dge, method='TMM')
cpm <- cpm(dge)

# calculate cpm and filter for med cpm > 3 in each matrix
keep <- rownames(cpm[apply(cpm, 1, function(x){median(x) > 3}),])
counts2 <- counts[keep,]

# PCA on the whole dataset
dge_treat <- DGEList(counts2)
dge_treat <- calcNormFactors(dge_treat, method='TMM')
v <- voom(dge_treat)
counts_norm <- v$E
saveRDS(counts_norm, file = 'your normalized counts matrix for GEMMA')