############################################
########## VCF FILTERING PIPELINE ########## 
############################################
# author: amy longtin (amy.l.longtin@vanderbilt.edu)

# this script uses Plink (v1.90), bcftools, vcftools (v0.1.14), tabix (v2013-12-16), bedtools (v2.30.0), bedops (v2.4.41), and gcta (v1.94.1)
module load plink/1.90
module load tabix-2013-12-16-gcc-12.1.0
module load vcftools-0.1.14-gcc-11.2.0
module load bcftools-1.10.2-gcc-12.1.0
module load bedtools2-2.30.0-gcc-11.2.0


######
# FILTERING FOR JUST INCLUDED SAMPLES & THOSE WITH FILTER='PASS', INFO/INFO>0.8 #
######
bcftools view -S {your_sample_list} --force-samples -o ${your_output_vcf1} -Oz ${your_vcf}
bcftools filter -i 'INFO/INFO>0.8 && FILTER="PASS"' -o ${your_output_vcf2} -Oz ${your_output_vcf1}
tabix -p vcf ${your_output_vcf2}



######
# ADDING SNP IDs TO VCF FILE #
######
bcftools annotate --set-id '%CHROM:%POS' -o ${your_output_vcf3} -Oz ${your_output_vcf2}
tabix -p vcf ${your_output_vcf3}



######
# FILTERING FOR GENO, MAF, & HWE #
######
plink --vcf ${your_output_vcf3} \
        --allow-extra-chr --chr-set ${autosome_num} \
        --geno 0.1 --snps-only --maf 0.05 \
        --hwe 10e-6 \
        --recode vcf --out ${your_output_vcf4}



######
# FILTERING FOR LINKAGE DISEQUILIBRIUM #
######

# identify SNPs to remove based on LD
plink --vcf ${your_output_vcf4} \
 --indep-pairwise 20 kb 1 0.95 --recode vcf \
 --out ${your_LDinfo_files}

# remove SNPs identified by previous step
plink --vcf ${your_output_vcf4} \
        --make-bed --exclude ${your_LDinfo_files}.prune.out \
        --recode vcf --out ${your_output_vcf5}



######
# MAKING THE VCF INTO A BINARY (PREP FOR INTERSECT w/ CpG REGION WINDOWS) #
######
vcf2bed < ${your_output_vcf5} > ${your_vcf_as_a_bedfile}




######
# RECODING THE VCF TO A .RAW FILE FOR USE IN R #
######
plink --bfile ${your_output_vcf5} --recode A --out ${your_vcf_as_a_raw_file}




######
# MAKING A RELATEDNESS MATRIX #
######
$gcta \
        --bfile ${your_output_vcf5} \
        --make-grm-bin \
        --out ${your_grm} \
        --autosome \
        --autosome-num ${autosome_num} \
        --thread-num ${threads}

