##########################################################
########## meQTL ENRICHMENT NEAR GWAS NCD GENES ########## 
##########################################################
####### author: amy longtin (amy.l.longtin@vanderbilt.edu)

# STEP 1: downloading GWAS catalogue
```bash
## downloading the tsv associations file from https://www.ebi.ac.uk/gwas/docs/file-downloads
wget https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations.tsv
```

# STEP 2: lifting over coordinates from hg38 to rheMac10
```R
## loading libraries and data ---
library(tidyverse)
library(data.table)
library(liftOver)
library(GenomicRanges)
library(rtracklayer)

chain <- import.chain("hg38ToRheMac10.over.chain")
gwas <- fread("gwas_catalog_v1.0-associations_e115_r2026-02-10_full.zip")
cols_to_keep <- c("PUBMEDID","DATE","DISEASE/TRAIT","INITIAL SAMPLE SIZE","REPLICATION SAMPLE SIZE",
                  "CHR_ID","CHR_POS","REPORTED GENE(S)","MAPPED_GENE","SNP_GENE_IDS","STRONGEST SNP-RISK ALLELE","SNPS","CONTEXT",
                  "RISK ALLELE FREQUENCY","P-VALUE","PVALUE_MLOG","P-VALUE (TEXT)","OR or BETA","95% CI (TEXT)",
                  "PLATFORM [SNPS PASSING QC]","CNV")
gwas <- gwas[,..cols_to_keep]
colnames(gwas) <- c("pubmed_id","pub_date","disease_trait","sample_size","rep_sample_size","chr_id","chr_pos","reported_genes",
                    "mapped_gene","snp_gene_id","strongest_snp_risk_allele","snps","context","risk_allele_freq","pval",
                    "pval_mlog","pval_text","OR_beta","CI_95_text","snps_pass_qc","cnv")
gwas$chr_pos_start <- as.numeric(gwas$chr_pos) - 1
gwas <- gwas[!is.na(as.numeric(gwas$chr_pos) | gwas$chr_pos_start),]
gwas_granges <- GRanges(seqnames = paste0("chr",gwas$chr_id),
                        ranges = IRanges(start = gwas$chr_pos_start, end = as.numeric(gwas$chr_pos)),
                        snpID = gwas$snps,
                        pubmed_id = gwas$pubmed_id,
                        trait = gwas$disease_trait,
                        reported_genes = gwas$reported_genes,
                        mapped_genes = gwas$mapped_gene,
                        risk_allele_freq = gwas$risk_allele_freq,
                        pval = gwas$pval,
                        beta = gwas$OR_beta)
lifted_gwas <- liftOver(gwas_granges,chain)
mmul10_gwas <- as.data.frame(lifted_gwas)
mmul10_gwas <- mmul10_gwas[,-c(1,2,6,7)]
saveRDS(mmul10_gwas, file = "mmul10_gwas_lifted.rds")
```

# STEP 3: enrichment test using a Fisher's exact test
```R
## this specific code is testing for enrichment of infant-assocaited meQTL sites, can be swapped out for other age groups / conditions
library(tidyverse)
library(data.table)
library(liftOver)
library(GenomicRanges)
library(rtracklayer)

mmul10_gwas <- readRDS("mmul10_gwas_lifted.rds")
mmul10_genes <- readRDS("mmul10_genepostomatchGWAS_19feb26.rds")
comb_lfsr <- readRDS("your lead SNP effect size sharing matrix")
comb_lfsr <- separate(comb_lfsr, meQTL, into = c("cpg","snp"),sep = "\\.",remove = F)
comb_lfsr <- separate(comb_lfsr, snp, into = c("snp_chr","snp_end"), sep = "_", remove = F)
comb_lfsr$snp_end <- as.numeric(comb_lfsr$snp_end)
comb_lfsr$snp_start <- comb_lfsr$snp_end - 1

gwas_keywords <- c("cancer","stroke","diabetes","dementia","heart failure","pulmonary disease","myocardial infarction")
gwas_keywords2 <- c("cancer","stroke","diabetes","dementia","pulmonary disease","myocardial infarction")
pattern <- paste(gwas_keywords, collapse = "|")
ncd_gwas <- mmul10_gwas %>%
  filter(grepl(pattern, trait, ignore.case = TRUE))
ncd_gwas$disease <- NA
for (word in gwas_keywords){
  ncd_gwas$disease <- ifelse(grepl(word, ncd_gwas$trait, ignore.case = T),word,ncd_gwas$disease)
}
ncd_gwas2 <- merge(mmul10_genes,ncd_gwas,by = "reported_genes",keep.all = T)
ncd_gwas3 <- unique(ncd_gwas2[c("mmulatta_homolog_ensembl_gene","disease")])
ncd_gwas3 <- ncd_gwas2[!duplicated(ncd_gwas2[c("mmulatta_homolog_ensembl_gene","disease")]),]

for (tissue in tissue_list){
  tissue_all <- comb_lfsr[comb_lfsr$tissue_oi == tissue,]
  tissue_all$infant_only <- ifelse(tissue_all$sharing_status == "infant_only",1,0)			# swap here for different conditions
  tissue_granges <- GRanges(
    seqnames = paste0("chr",tissue_all$snp_chr),
    ranges = IRanges(start = tissue_all$snp_start, end = as.numeric(tissue_all$snp_end)),
    meQTL_id = tissue_all$meQTL,
    infant_only = tissue_all$infant_only
  )
  
  for (gwas in gwas_keywords2) {
    gwas_trait_df <- ncd_gwas3[ncd_gwas3$disease == gwas,]
    gwas_trait_df$genestart_minus100kb <- ifelse(gwas_trait_df$start_position > 100000,gwas_trait_df$start_position - 100000,0)
    gwas_trait_df$geneend_plus100kb <- gwas_trait_df$end_position + 100000
    gwas_granges <- GRanges(
      seqnames = paste0("chr",gwas_trait_df$chromosome_name),
      ranges = IRanges(start = gwas_trait_df$genestart_minus100kb, end = gwas_trait_df$geneend_plus100kb),
      mmul10_gene = gwas_trait_df$mmulatta_homolog_ensembl_gene,
      hg38_reportedgenes = gwas_trait_df$reported_genes
    )
    
    gwas_matches <- findOverlapPairs(tissue_granges,gwas_granges)
    
    tissue_granges_df <- as.data.frame(tissue_granges)
    tissue_granges_df$gwas_YN <- ifelse(tissue_granges_df$meQTL_id %in% gwas_matches@first@elementMetadata@listData[["meQTL_id"]],1,0)
    gwas_FT <- fisher.test(table(tissue_granges_df$infant_only,
                                 tissue_granges_df$gwas_YN,
                                 dnn = c("infant_only?","gwas_yesno")))
    assign(paste0(tissue,"_infant_",gwas,"_FTresults"), gwas_FT)
  }
  
  tissue_gwas_results <- as.data.frame(matrix(NA,nrow = 7,ncol = 5))
  rownames(tissue_gwas_results) <- gwas_keywords
  colnames(tissue_gwas_results) <- c("OR","pvalue","conf.low","conf.high")
  tissue_gwas_results$tissue_oo <- tissue
  for (gwas in gwas_keywords2) {
    gwas_FT <- get(paste0(tissue,"_infant_",gwas,"_FTresults"))
    tissue_gwas_results[gwas, "pvalue"] <- gwas_FT$p.value
    tissue_gwas_results[gwas, "OR"] <- gwas_FT$estimate[[1]]
    tissue_gwas_results[gwas, "conf.low"] <- gwas_FT$conf.int[[1]]
    tissue_gwas_results[gwas, "conf.high"] <- gwas_FT$conf.int[[2]]
  }
  tissue_gwas_results$gwas <- rownames(tissue_gwas_results)
  assign(paste0(tissue,"_infant_gwas_FTresults"),tissue_gwas_results)
}
allInfant_gwas_FTresults <- rbind(adrenal_infant_gwas_FTresults,heart_infant_gwas_FTresults,kidney_infant_gwas_FTresults,
                                  liver_infant_gwas_FTresults,lung_infant_gwas_FTresults,omental_infant_gwas_FTresults,
                                  skeletal_muscle_infant_gwas_FTresults,spleen_infant_gwas_FTresults,
                                  thymus_infant_gwas_FTresults,thyroid_infant_gwas_FTresults,whole_blood_infant_gwas_FTresults)
allInfant_gwas_FTresults <- allInfant_gwas_FTresults[!is.na(allInfant_gwas_FTresults$OR),-5]
allInfant_gwas_FTresults$fdr_pval <- p.adjust(allInfant_gwas_FTresults$pvalue,method = "fdr")
allInfant_gwas_FTresults$fdr_sig <- ifelse(allInfant_gwas_FTresults$fdr_pval < 0.1, "Y","N")
allInfant_gwas_FTresults$pval_sig <-ifelse(allInfant_gwas_FTresults$pvalue < 0.05,"Y","N")
saveRDS(allInfant_gwas_FTresults, file = "infantonly_GWAStraitenrichment.rds")
```

# STEP 4: plotting
```R
library(tidyverse)
library(data.table)
library(liftOver)
library(GenomicRanges)
library(rtracklayer)

age_associated_gwas_FTresults <- readRDS("/scratch/alongti2/cayo_meQTL/mashR_april26/ageAssociated_GWAStraitenrichment_08june26.rds")
ggplot(age_associated_gwas_FTresults, aes(x = gwas, y = log2(OR), group = tissue_oo, color = tissue_oo, shape = fdr_sig, alpha = fdr_sig)) +
  geom_point(size = 4) +
  theme_bw(base_size = 40) +
  scale_color_manual(values = c("#269f79", "#94762a", "#bd6532", "#7d6eaa", "#b04c95","#cd3e7d", "#a3a623", "#e5a505", "#b18711","#8f703b", "#686868"),
                     labels = c("Adrenal", "Heart",   "Kidney",  "Liver",   "Lung",   "Adipose", "Muscle",  "Spleen",  "Thymus", "Thyroid", "Blood")) +
  scale_alpha_manual(values = c("Y" = 1, "N" = 0.3)) +
  scale_x_discrete(labels = c("Cancer","Dementia","Diabetes","MI","COPD","Stroke")) +
  labs(y = "log2(Odds Ratio)",color = "Tissue", shape = "FDR < 0.10",alpha = "FDR < 0.10") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank(),
        legend.position = "none",
        axis.title.y = element_blank(),
        axis.text.y = element_blank()) +
  geom_hline(yintercept = 0, linetype = "dashed")
# saved as 8x8
```