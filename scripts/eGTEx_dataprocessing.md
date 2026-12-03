#####################################################################
########## eGTEx meQTL DOWNLOAD, SPLITTING, AND FILTERING  ########## 
#####################################################################
####### author: amy longtin (amy.l.longtin@vanderbilt.edu)

# STEP 1: downloading the eGTEx meQTL release
```bash
##############################
# DOWNLOADING DATA FROM GTEx #
##############################

# data found at https://gtexportal.org/home/downloads/egtex/methylation
# kidney
wget https://storage.googleapis.com/egtex/methylation/epic-arrays/mQTLs/KidneyCortex.mQTLs.conditional.txt.gz

# lung
wget https://storage.googleapis.com/egtex/methylation/epic-arrays/mQTLs/Lung.mQTLs.conditional.txt.gz

# skeletal muscle
wget https://storage.googleapis.com/egtex/methylation/epic-arrays/mQTLs/MuscleSkeletal.mQTLs.conditional.txt.gz

# colon
wget https://storage.googleapis.com/egtex/methylation/epic-arrays/mQTLs/Colon.mQTLs.conditional.txt.gz

# whole blood
wget https://storage.googleapis.com/egtex/methylation/epic-arrays/mQTLs/WholeBlood.mQTLs.conditional.txt.gz
```

# STEP 2: splitting the *.conditional.txt.gz files in to chunks of 4M (to make them easier to work with) #

```bash
nano splitting.slurm
#!/bin/bash
#SBATCH --mem=100GB
#SBATCH --cpus-per-task=10
#SBATCH -t 0-4

gunzip -c KidneyCortex.mQTLs.regular.txt.gz | \
split -l 4000000 - GTEx_split_kidney_regular_meQTL_15dec25_ --additional-suffix=.txt

# write out and exit the nano
sbatch splitting.slurm
```

# STEP 3: applying filtering parameters to the eGTEx meQTLs to match our meQTL parameters
```bash
nano filtering.R
```

```R
###### SUBMITTED USING filtering.slurm
## loading libraries and data ----
.libPaths(c("/packages/apps/spack/21/opt/spack/linux-rocky8-zen3/gcc-11.2.0/r-4.3.2-pi2xzok5wvekmeawc35yyxkto2o3on5t/rlib/R/library",.libPaths()))
library(tidyverse)
library(data.table)

args <- commandArgs(TRUE)
task_id <- as.numeric(args[1])
samples <- read.delim('your tissue file names',header=F)
sampleID <- samples[task_id,]
file_base <- 'your tissue file base name'

df <- fread(paste0(file_base,sampleID,".txt"))

## my meQTL data is filtered for SNPs ±20kb of a CpG and MAF > 0.05, doing the same for this data
column_names <- c("cpg_id","variant_id","snp2cpg","ma_samples","ma_count","maf","pval_nominal","beta","se_beta")
colnames(df) <- column_names

df_filt <- df %>%
  filter(maf > 0.05 & abs(snp2cpg) < 10000)

saveRDS(df_filt, file = paste0('your output directory and file name',sampleID,'.rds'))
q(save="no")

# write out and exit the nano
```

```bash
nano filtering.slurm
#!/bin/bash
#SBATCH --mem=10GB
#SBATCH --cpus-per-task=2
#SBATCH -t 0-1

ml gsl-2.7.1-gcc-11.2.0
ml r-4.3.2-gcc-11.2.0

Rscript filtering.R $SLURM_ARRAY_TASK_ID

# write out and exit the nano
sbatch --array=1-XX filtering.slurm
```



# STEP 4: collapsing the tissue's chunks
```bash
nano collapsing.R
```

```R
###### SUBMITTED USING collapsing.slurm
## loading libraries and data ----
.libPaths(c("/packages/apps/spack/21/opt/spack/linux-rocky8-zen3/gcc-11.2.0/r-4.3.2-pi2xzok5wvekmeawc35yyxkto2o3on5t/rlib/R/library",.libPaths()))
library(tidyverse)
library(data.table)

file_path <- 'your file path'
rds_file_names <- read.delim('list of filtered file names', 
                             header = FALSE) |> 
  pull(1)

comb <- do.call(rbind,lapply(rds_file_names, function(x) {
                  df <- readRDS(paste0(file_path, x))
                  return(df)
                }))
saveRDS(comb, file = 'your collapsed, filtered file')
q(save="no")

# write out and exit the nano
```

```bash
nano collapsing.slurm
#!/bin/bash
#SBATCH --mem=100GB
#SBATCH --cpus-per-task=10
#SBATCH -t 0-2

ml gsl-2.7.1-gcc-11.2.0
ml r-4.3.2-gcc-11.2.0

Rscript collapsing.R

# write out and exit the nano
# sbatch collapsing.slurm
```
