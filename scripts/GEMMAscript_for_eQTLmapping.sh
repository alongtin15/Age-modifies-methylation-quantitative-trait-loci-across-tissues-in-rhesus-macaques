######################################
########## GEMMA SUBMISSION ########## 
### MAIN EFFECT & GxAge APPROACH #1 ##
######################################
####### author: amy longtin (amy.l.longtin@vanderbilt.edu)

nano your_script_name.sh
#!/bin/bash
#SBATCH -t 0-4:00:00
#SBATCH --mem=40GB
#SBATCH --cpus-per-task=4

module load plink/1.90
export PATH=${your path to GEMMA}

CHUNK_SIZE=100

# file paths
GENOTYPE_DIR="your path to vcf"
GENOTYPE_BFILE="your vcf bfile name"
OUTPUT_DIR="path to your output directory"
GENE_FILE="your list of genes being tested"
PHENOTYPE_FILE="$OUTPUT_DIR/your normalized gene expression matrix"
COVARIATES_FILE="$OUTPUT_DIR/your covariates matrix"
RELATED_FILE="$GENOTYPE_DIR/your kinship matrix"

START_LINE=$(( (SLURM_ARRAY_TASK_ID - 1) * CHUNK_SIZE + 1 )) # skip header
END_LINE=$(( START_LINE + CHUNK_SIZE - 1 ))

echo "[$(date)] Starting chunk $SLURM_ARRAY_TASK_ID (lines $START_LINE-$END_LINE)"

# Process SNP-gene pairs
sed -n "${START_LINE},${END_LINE}p" "$GENE_FILE" | while read -r geneID chr start end; do
	echo "processing gene: $geneID ($chr:$start-$end)"

	# get the column number for the geneID
	column=$(head -n 1 "$PHENOTYPE_FILE" | tr '\t' '\n' | grep -n "^$geneID$" | cut -d ':' -f 1)

    if [[ -z "$column" ]]; then
        echo "Warning: Column for gene $geneID not found in $PHENOTYPE_FILE. Skipping to the next gene."
        continue
    fi

    # add +/- 100kb to the start and end positions of the genes
    start_with_window=$((start - 100000))
    end_with_window=$((end + 100000))
    if [ "$start_with_window" -lt 0 ]; then
    start_with_window=0
    fi

    # create a new bed file with the new positions
    echo -e "${chr}\t${start_with_window}\t${end_with_window}" > "$OUTPUT_DIR/gene_window_${geneID}.bed"

    # subsetting the genotype data for SNPs within the gene's window
    plink --bfile "$GENOTYPE_BFILE" --chr "$chr" --from-bp "$start_with_window" --to-bp "$end_with_window" --make-bed --out "$OUTPUT_DIR/${geneID}_genotype"

    # extract the correct column (gene) from the phenotype (counts) file
    awk -v col="$column" '{print $col}' "$PHENOTYPE_FILE" | tail -n +2 > "$OUTPUT_DIR/${geneID}_phenotype.txt"

    gemma-0.98.5-linux-static-AMD64 -bfile "$OUTPUT_DIR/${geneID}_genotype" \
    	-miss 1 -k "$RELATED_FILE" \
    	-p "$OUTPUT_DIR/${geneID}_phenotype.txt" -c "$COVARIATES_FILE" \
    	-lmm 4 -o "${geneID}_output file name" \
    	-outdir "your output directory"

    echo "finished processing gene: $gene_name"

    rm -f "${geneID}_genotype.bed" "${geneID}_genotype.bim" "${geneID}_genotype.fam" "${geneID}_genotype.log" "${geneID}_genotype.nosex" "${geneID}_phenotype.txt" "gene_window_${geneID}.bed"

done

# write out and exit the nano 
sbatch --array=X-XX your_script_name.sh


