#!/bin/bash
#SBATCH -N 1  # Request 1 node for the job
#SBATCH -n 8  # Request 8 CPU cores (adjust based on script requirements)
#SBATCH -t 1:00:00  # Set a maximum runtime of 1 hour
#SBATCH -p single  # Submit the job to the single partition
#SBATCH -A <ALLOCATION>  # Charge the job to your HPC allocation
#SBATCH -o slurm-%x-%j.out-%N  # Define the standard output file with job and node details
#SBATCH -e slurm-%x-%j.err-%N  # Define the standard error file with job and node details
#SBATCH --job-name=vcf2nexus  # job name

# Convert dataset 3 (set3.snps.vcf: all Thraupis species + Tangara chilensis outgroup;
# see 01_SNP_calling/ddRADseq_processing.md, section 6.3) to NEXUS for SNAPP.
# vcf2phylip: https://github.com/edgardomortiz/vcf2phylip
# -n writes a NEXUS file. The NEXUS was loaded in BEAUti (SNAPP template) to build
# SNAPP_set3.xml (this folder), which was run in BEAST 2.

WORKDIR="/work/<USER>/thraupis_radseq/datasets/set3"

# Load the necessary module
module load python/3.9.7-anaconda  # Load Python module (ensure it's the correct version)

# Run vcf2phylip script to convert VCF to NEXUS format
python ~/software/vcf2phylip.py \
-i $WORKDIR/set3.snps.vcf \
--output-folder $WORKDIR \
-n
