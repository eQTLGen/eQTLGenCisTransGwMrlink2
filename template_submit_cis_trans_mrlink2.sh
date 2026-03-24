#!/bin/bash

#SBATCH --time=12:00:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=6G
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --job-name="MRLink2"

# Here load needed system tools (Java 1.8 is required, one of singularity or anaconda - python 2.7 are needed,
# depending on the method for dependancy management)

module load Java/11.0.16

set -f

nextflow_path=[path to nextflow executable]

empirical="[path to per-gene meta-analysis results]"
ld_panel="[PC-based LD panel]"
finemapped=[File with fine-mapped lead variants]
ref=[SNP reference: 1000G-30x_index.parquet]
gtf=[gene reference: Homo_sapiens.GRCh38.106.gtf.gz]
output_folder=[output folder]
cis_trans_filter=[optional file with cis-trans pairs to test]

NXF_VER=23.04.4 ${nextflow_path}/nextflow run main.nf \
--finemapped ${finemapped} \
--eqtl_files ${empirical} \
--ld_reference ${ld_panel} \
--allele_info ${ref} \
--gtf ${gtf} \
--OutputDir ${output_folder} \
--minN_thresh 0 \
--maxN_thresh 0.8 \
--i2_thresh 100 \
--normalise_effects false \
--reverse_mr true \
--combine_single_file true \
--cis_trans_filter ${cis_trans_filter} \
-profile slurm,singularity \
-resume
