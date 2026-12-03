##################################################################
########## LEAD SNP AND EFFECT SIZE SHARING ESTIMATIONS ########## 
##################################################################
####### author: amy longtin (amy.l.longtin@vanderbilt.edu)


## loading in libraries and data ----
library(tidyverse)
library(data.table)
library(ggplot2)
library(mashr)
library(GenomicRanges)
library(ggcorrplot)
library(BSgenome.Mmulatta.UCSC.rheMac10)
tissue_list <- c("adrenal","heart","kidney", "liver", "lung", "omental", "pituitary","skeletal_muscle","spleen", "thymus", "thyroid", "whole_blood")

mash <- readRDS("your mashR object")
lfsr <- lapply(mash, function(x) get_lfsr(x))
lfsr <- do.call(rbind.data.frame, lfsr)
threshold <- 0.05
lfsr$sig_tissues <- apply(lfsr < threshold, 1, sum)
pm <- lapply(mash, function(x) get_pm(x))
pm <- do.call(rbind.data.frame, pm)
psd <- lapply(mash, function(x) get_psd(x))
psd <- do.call(rbind.data.frame, psd)

# generating a z statistic matrix
zstat <- pm / psd

# identifying the lead SNP per row (so per meQTL in the df) along with the tissue it's from
zstat <- zstat %>%
  mutate(max_abs_z = apply(zstat, 1, function(x) max(abs(x))),
         lead_tissue = apply(zstat,1,function(x) names(which.max(abs(x)))))

# grouping the data by CpG region and finding the highest zstat$abs_max_z for that region
zstat$meQTL <- rownames(zstat)
zstat <- separate(zstat, meQTL, into = c("chr","cpg","snp"),sep = "\\.")

zstat_lead <- zstat %>%
  group_by(cpg) %>%
  filter(max_abs_z == max(max_abs_z, na.rm = TRUE)) %>%
  ungroup()
length(unique(zstat$cpg)) == dim(zstat_lead)[1]     # checking that the there is 1 lead SNP per CpG region
  # TRUE

# filtering the zstat_lead df for only meQTLs that are significant in their indicated tissue
zstat_lead <- as.data.frame(zstat_lead)
zstat_lead$meQTL <- paste(zstat_lead$chr,zstat_lead$cpg,zstat_lead$snp,sep=".")
rownames(zstat_lead) <- zstat_lead$meQTL

indices <- cbind(rownames(zstat_lead), zstat_lead$lead_tissue)
lead_lfsr <- meQTL_lfsr[indices]
zstat_lead$sig_meQTL <- ifelse(lead_lfsr < 0.05, "Y", "N")
saveRDS(zstat_lead,file = 'your zstatistic matrix')

# now determining sharing of lead SNPs across tissues
effectsize_sharing_df <- data.frame(meQTL = zstat_lead$meQTL[zstat_lead$sig_meQTL == "Y"],
                                    adrenal = NA, heart = NA, kidney = NA,
                                    liver = NA, lung = NA, omental = NA,
                                    pituitary = NA, skeletal_muscle = NA,
                                    spleen = NA, thymus = NA, thyroid = NA,
                                    whole_blood = NA)
mag <- 1.5
for (tissue in tissue_list) {
  # extracting the significant lead SNPs for a given tissue
  tissue_lead <- zstat_lead %>%
    filter(sig_meQTL == "Y") %>%
    filter(lead_tissue == tissue)
  
  # adding to the pre-made df that the meQTLs indicated by the tissue can be marked as significant
  effectsize_sharing_df[[paste(tissue)]] <- ifelse(effectsize_sharing_df$meQTL %in% tissue_lead$meQTL,1,effectsize_sharing_df[[paste(tissue)]])
  
  # extracting the beta values from the corresponding meQTLs
  tissue_betas <- meQTL_pm[rownames(meQTL_pm) %in% tissue_lead$meQTL,tissue,drop=FALSE]
  
  # creating a new list of tissues that exclude the tissue currently being tested
  tissue_list2 <- setdiff(tissue_list,tissue)
  for (other in tissue_list2) {
    # grabbing the beta values for the meQTLs with a lead SNP in the target tissue but in this tissue
    other_betas <- meQTL_pm[rownames(meQTL_pm) %in% tissue_lead$meQTL,other,drop=FALSE]
    
    # ifelse statement to test if the query tissue's beta values are within 2 degrees of magnitude of the target tissue's beta values
    shared_status <- ifelse(
      sign(other_betas) == sign(tissue_betas) &
        abs(other_betas) / abs(tissue_betas) > (1 / mag) &
        abs(other_betas) / abs(tissue_betas) < mag, 1, 0
    )
    shared_status <- as.data.frame(shared_status)
    
    # adding a "1" to the pre-made df for the corresponding tissue column if shared with that tissue, "NA" if not
    effectsize_sharing_df[[paste(other)]] <- ifelse(effectsize_sharing_df$meQTL %in% rownames(shared_status)[shared_status[[paste0(other)]] == 1],
                                                    1,effectsize_sharing_df[[paste(other)]])
  }
}
effectsize_sharing_df$sum_shared <- rowSums(effectsize_sharing_df[,-1],na.rm=T)       # finding the number of tissues which share a given lead SNP
saveRDS(effectsize_sharing_df,file = "your lead SNP effect size sharing matrix")

