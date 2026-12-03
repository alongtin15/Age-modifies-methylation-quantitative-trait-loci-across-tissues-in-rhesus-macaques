#################################################
########## CHROMHMM ENRICHMENT TESTING ########## 
#################################################
####### author: amy longtin (amy.l.longtin@vanderbilt.edu)
# this specific script example tests for the enrichment of tissue-dependent lead SNPs in chromHMM regions of certain annotations, can be easily altered for tissue-shared, etc.
# tissue can easily be swapped out for age group as well

lead_snp_df <- readRDS("your lead SNP effect size sharing matrix")
zstat_df <- readRDS("your zstatistic matrix")
chromHMM_files_list <- c('adrenal_E080_coreMarks_hg38torheMac10.bed',
                         'heart_E105_coreMarks_hg38torheMac10.bed',
                         'kidney_E086_coreMarks_hg38torheMac10.bed',
                         'liver_E066_coreMarks_hg38torheMac10.bed',
                         'lung_E096_coreMarks_hg38torheMac10.bed',
                         'omental_E063_coreMarks_hg38torheMac10.bed',
                         'skeletal_muscle_E108_coreMarks_hg38torheMac10.bed',
                         'spleen_E113_coreMarks_hg38torheMac10.bed',
                         'thymus_E112_coreMarks_hg38torheMac10.bed',
                         'whole_blood_E062_coreMarks_hg38torheMac10.bed')
for (file in chromHMM_files_list) {
  name <- tools::file_path_sans_ext(basename(file))
  assign(name, read.delim(file, header = FALSE))
}

tissue_oi2 <- c("adrenal","heart","kidney", "liver", "lung", "omental",
                "skeletal_muscle","spleen", "thymus", "whole_blood")
annotation_list <- c("5_TxWk","7_Enh","6_EnhG","4_Tx","15_Quies","9_Het","1_TssA","14_ReprPCWk",
                     "13_ReprPC","11_BivFlnk","12_EnhBiv","10_TssBiv","2_TssAFlnk","8_ZNF/Rpts","3_TxFlnk")

for (tissue in tissue_oi2){
  tissue_zstat <- zstat_df %>%
    dplyr::select(tissue,meQTL,cpg,snp,chr,sig_meQTL)
  tissue_specific_meQTLs <- na.omit(lead_snp_df$meQTL[lead_snp_df[[tissue]] == 1 & lead_snp_df$sum_shared == 1])        # swap numbers here if not testing tissue-dependent
  tissue_zstat$tissue_specific_lead <- ifelse(tissue_zstat$meQTL %in% tissue_specific_meQTLs,1,0)
  tissue_zstat$lead_SNP_sig <- ifelse(tissue_zstat$tissue_specific_lead == 1 & tissue_zstat$sig_meQTL == "Y",1,0)
  
  tissue_zstat <- separate(tissue_zstat, snp, into = c("snp_chr","snp_end"), sep = "_")
  tissue_zstat$snp_start <- as.numeric(tissue_zstat$snp_end) - 1
  
  tissue_granges <- GRanges(
    seqnames = paste0("chr",tissue_zstat$snp_chr),
    ranges = IRanges(start = tissue_zstat$snp_start, end = as.numeric(tissue_zstat$snp_end)),
    cpg_id = tissue_zstat$cpg,
    meQTL_id = tissue_zstat$meQTL,
    is_leadSNP_sig = tissue_zstat$lead_SNP_sig)
  chromHMM_df <- get(ls(pattern = paste0(tissue, ".*coreMarks_hg38torheMac10")))
  
  for(annotation in annotation_list){
    annotation_df <- chromHMM_df %>%
      filter(V4 == annotation)
    annotation_df <- annotation_df[,1:4]
    
    annotation_granges <- GRanges(
      seqnames = annotation_df$V1,
      ranges = IRanges(start = annotation_df$V2, end = annotation_df$V3),
      annotation_id = annotation_df$V4)
    
    annotation_matches <- findOverlapPairs(tissue_granges,annotation_granges)
    
    tissue_granges_df <- as.data.frame(tissue_granges)
    tissue_granges_df$anno_YN <- ifelse(tissue_granges_df$meQTL_id %in% annotation_matches@first@elementMetadata@listData[["meQTL_id"]],1,0)
    anno_FT <- fisher.test(table(tissue_granges_df$is_leadSNP_sig,
                                 tissue_granges_df$anno_YN,
                                 dnn = c("leadSNP_sig","annotation_YN")))
    assign(paste0(tissue,"_",annotation,"_FTresults"), anno_FT)
  }
  
  tissue_chromHMM_FTresults <- as.data.frame(matrix(NA,nrow = 15,ncol = 5))
  rownames(tissue_chromHMM_FTresults) <- annotation_list
  colnames(tissue_chromHMM_FTresults) <- c("OR","pvalue","conf.low","conf.high","tissue")
  tissue_chromHMM_FTresults$tissue <- tissue
  
  for (annotation in annotation_list) {
    anno_FT <- get(paste0(tissue,"_",annotation,"_FTresults"))
    
    tissue_chromHMM_FTresults[annotation, "pvalue"] <- anno_FT$p.value
    tissue_chromHMM_FTresults[annotation, "OR"] <- anno_FT$estimate[[1]]
    tissue_chromHMM_FTresults[annotation, "conf.low"] <- anno_FT$conf.int[[1]]
    tissue_chromHMM_FTresults[annotation, "conf.high"] <- anno_FT$conf.int[[2]]
  }
  tissue_chromHMM_FTresults$annotation <- rownames(tissue_chromHMM_FTresults)
  assign(paste0(tissue,"_chromHMM_FTresults"),tissue_chromHMM_FTresults)
}

all_chromHMM_FTresults <- rbind(adrenal_chromHMM_FTresults,heart_chromHMM_FTresults,
                                kidney_chromHMM_FTresults, liver_chromHMM_FTresults,
                                lung_chromHMM_FTresults, omental_chromHMM_FTresults,
                                skeletal_muscle_chromHMM_FTresults,spleen_chromHMM_FTresults,
                                thymus_chromHMM_FTresults,whole_blood_chromHMM_FTresults)
saveRDS(all_chromHMM_FTresults, file = "your chromHMM enrichment results")

all_chromHMM_FTresults$fdr_pval <- p.adjust(all_chromHMM_FTresults$pvalue,method = "fdr")
all_chromHMM_FTresults$sig_shape <- NA
all_chromHMM_FTresults$sig_shape <- ifelse(all_chromHMM_FTresults$pvalue > 0.05 & all_chromHMM_FTresults$fdr_pval > 0.1, "n.s.",all_chromHMM_FTresults$sig_shape)
all_chromHMM_FTresults$sig_shape <- ifelse(all_chromHMM_FTresults$pvalue <= 0.05 & all_chromHMM_FTresults$fdr_pval > 0.1, "p-value<0.05",all_chromHMM_FTresults$sig_shape)
all_chromHMM_FTresults$sig_shape <- ifelse(all_chromHMM_FTresults$fdr_pval <= 0.1, "fdr<0.1",all_chromHMM_FTresults$sig_shape)
all_chromHMM_FTresults$annotation_f = factor(all_chromHMM_FTresults$annotation, levels=c("1_TssA", "2_TssAFlnk", "3_TxFlnk", "4_Tx",
                                                                                         "5_TxWk", "6_EnhG", "7_Enh", "8_ZNF/Rpts",
                                                                                         "9_Het", "10_TssBiv", "11_BivFlnk", "12_EnhBiv",
                                                                                         "13_ReprPC", "14_ReprPCWk", "15_Quies"),
                                             labels=c("Active TSS","Flanking active TSS","Transcr. at gene 5' and 3'",
                                                      "Strong transcription", "Weak transcription", "Genic enhancers",
                                                      "Enhancers", "ZNP genes & repeats", "Heterochromatin",
                                                      "Bivalent/Poised TSS", "Flanking bivalent TSS/Enh", "Bivalent enhancer",
                                                      "Repressed polycomb", "Weak repressed polycomb", "Quiescent"))
write.table(all_chromHMM_FTresults, file = "/scratch/alongti2/cayo_meQTL/mashR_april26/leadSNP_meQTL_TSpecific_chromHMMenrich_SItable_12aug26.txt",
            row.names = F, col.names = T, quote = F, sep = "\t")
all_chromHMM_FTresults %>% filter(!OR == 0 & !pvalue == 1) %>%
  ggplot(aes(x = annotation_f, y = log2(OR), color = tissue, shape = sig_shape,alpha = sig_shape)) +
  geom_boxplot(aes(x = annotation_f,group = annotation_f), color = "gray50", outliers = F) +
  geom_jitter(size = 6, width = 0.2) +
  theme_bw(base_size = 40) +
  scale_color_manual(values = c("#1c9e76", "#93752c", "#bd6332", "#7e6ea2", "#b34a9c",
                                "#cf3f76", "#9fa811", "#e0a603", "#b78416", "#666666"),
                     labels = c("Adrenal", "Heart", "Kidney", "Liver", "Lung",
                                "Adipose", "Muscle", "Spleen", "Thymus", "Blood")) +
  scale_alpha_manual(values = c("p-value<0.05" = 1, "fdr<0.1" = 1,"n.s." = 0.3)) +
  scale_shape_manual(limits = c("n.s.","p-value<0.05","fdr<0.1"),
                     labels = c("n.s.", "p-value < 0.05", "FDR < 0.1"),
                     values = c(16,15,17)) +
  labs(y = "log2(Odds Ratio)",title = "Tissue-dependent",color = "Tissue", shape = "Significance",alpha = "Significance") +
  theme(axis.text.x = element_text(angle = 70, hjust = 1),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        legend.position = "none",
        title = element_blank()) +
  geom_hline(yintercept = 0, linetype = "dashed")
# saved as 12x10 portrait


