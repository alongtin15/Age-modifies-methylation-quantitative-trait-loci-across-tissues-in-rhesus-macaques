############################################
########## MAKING SNP-CpG REGIONS ########## 
############################################
# author: amy longtin (amy.l.longtin@vanderbilt.edu)

module load bedtools2-2.30.0-gcc-11.2.0

bed_from_vcf=${your_vcf_as_a_bed_file}
bed_from_dnam=${your_cpg_sites_plusminusXkb}

bedtools intersect -a ${bed_from_dnam} -b ${bed_from_vcf} -wa -wb > ${your_SNPCpGpairs}

# ^ done for each tissue