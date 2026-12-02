#!/bin/bash
#SBATCH -N 1  # Number of nodes
#SBATCH -n 8  # Number of tasks (cores)
#SBATCH -t 1:00:00  # Time limit
#SBATCH -p single  # Partition
#SBATCH -A <ALLOCATION>  # Allocation
#SBATCH -o slurm-%x-%j.out-%N  # Standard output
#SBATCH -e slurm-%x-%j.err-%N  # Standard error
#SBATCH --job-name=vcf2nexus  # Job name

# Convert dataset 3 (set3.snps.vcf: all Thraupis species + Tangara chilensis outgroup;
# see 01_SNP_calling/ddRADseq_processing.md, section 6.3) to NEXUS for SNAPP.
# vcf2phylip: https://github.com/edgardomortiz/vcf2phylip
# -n writes a NEXUS file. The NEXUS was loaded in BEAUti (SNAPP template) to build
# SNAPP_set3.xml (this folder), which was run in BEAST 2.

WORKDIR="/work/<USER>/thraupis_radseq/datasets/set3"

module load python/3.9.7-anaconda  # Python

# VCF to NEXUS
python ~/software/vcf2phylip.py \
-i $WORKDIR/set3.snps.vcf \
--output-folder $WORKDIR \
-n
