# Age-modifies-methylation-quantitative-trait-loci-across-tissues-in-rhesus-macaques
This repository contains code writted for "Age modifies methylation quantitative trait loci across tissues in rhesus macaques " by Longtin et al..

Most steps were run using the Arizona State University Sol Computing cluster (doi: 10.1145/3569951.3597573). Paths to directories and file names were generalized to allow for individual tailoring. 

Please see Longtin et al., 2026 (bioRxiv doi: ####) for details regarding methods, analyses, and results.


# QTL MAPPING, MASHR, AND IDENTIFICATION OF LEAD SNPs / EFFECT SIZE SHARING
	1. vcf_filtering_and_making_grm.sh
	2. meQTL mapping
		a. making_snpcpg_pairs.sh
		b. pqlseq2_matrix_preprocessing.sh
		c. pqlseq_maineffectmeQTL_GxAgeapproach1.md 
					OR 
		   GxAgeapproach2_pqlseq.md
	3. eQTL mapping
		a. gene_expression_normalization.R
		b. making_kinmat_forGEMMA_eQTLs.sh
		c. GEMMAscript_for_eQTLmapping.sh
	4. across_tissuesORagegroups_mashR.md
	5. leadSNP_effectsizesharingestimations.R

# MAIN EFFECT meQTL ANALYSES
	1. xcondition_chromHMMenrichment_testingandplotting.R
	2. monaLisa.md
	3. eGTEX_dataprocessing.md (followed by across_tissuesORagegroups_mashR.md AND leadSNP_effectsizesharingestimations.R)

# eQTL ANALYSES
	1. lead_eQTL_GSEA.R
	2. eqtl_meqtl_colocalization.md

# GxAge meQTL ANALYSES
	1. xcondition_chromHMMenrichment_testingandplotting.R
	2. meqtl_nearGWAS_NCDgenes.md
	3. sLDSC_geneset.md
