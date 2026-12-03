##########################################
########## GEMMA KINSHIP MATRIX ########## 
##########################################
# author: amy longtin (amy.l.longtin@vanderbilt.edu)

awk '{print $1,$2,0}' ${your filtered vcf}.fam > dummy.pheno

gemma-0.98.5-linux-static-AMD64 \
  -bfile ${your filtered vcf} \
  -gk 1 \
  -p dummy.pheno \
  -o ${kinship matrix for GEMMA}