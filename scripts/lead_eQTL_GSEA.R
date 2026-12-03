##############################################################
########## GSEA OF TISSUE-DEPENDENT LEAD SNP eGENES ########## 
##############################################################
####### author: amy longtin (amy.l.longtin@vanderbilt.edu)


## loading libraries and data ----
library(org.Mmu.eg.db)
library(clusterProfiler)
library(enrichplot)
library(ggplot2)
organism = "org.Mmu.eg.db"
set.seed(112233)

tissue <- readRDS("your tissue dependent lead SNP egenes")

tissue_up <- unique(subset(tissue, (beta>0  ))$gene)
ens2entrez <- mapIds(
  org.Mmu.eg.db,
  keys     = unique(tissue$gene),
  keytype  = "ENSEMBL",
  column   = "ENTREZID",
  multiVals = "first"
)
tissue_up_entrez <- na.omit(unique(ens2entrez[tissue_up]))
universe_entrez <- na.omit(unique(ens2entrez))
tissue_up_kegg <- enrichKEGG(
  gene     = tissue_up_entrez,
  organism = "mcc",  # Macaca mulatta
  pvalueCutoff = 0.05
)
tissue_up_kegg_results <- tissue_up_kegg@result
tissue_up_kegg_results <- na.omit(tissue_up_kegg_results[!is.na(tissue_up_kegg_results$category),])
tissue_up_kegg_results <- tissue_up_kegg_results |>
  arrange(p.adjust)
tissue_up_kegg_results$Description <- gsub(
  " - Macaca mulatta \\(rhesus monkey\\)",
  "",
  tissue_up_kegg_results$Description
)
ggplot(tissue_up_kegg_results[1:10,], aes(reorder(Description,FoldEnrichment),FoldEnrichment,fill = category)) +
  geom_col() +
  theme_bw(base_size = 20) +
  scale_fill_manual(values = c("#006457","#80a4c2")) +
  labs(x = "", y = "Fold Enrichment",fill = "Category") +
  theme(axis.text.x = element_blank()) +
  coord_flip()

