#!/bin/bash
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -p single
#SBATCH -A <ALLOCATION>
#SBATCH -o slurm-%x-%j.out-%N
#SBATCH -e slurm-%x-%j.err-%N
#SBATCH --job-name=vcf2bed
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=END,FAIL

set -e
source ~/miniforge3/etc/profile.d/conda.sh
conda activate feems_e

WORKDIR=/home/<USER>/work/thraupis-radseq-260916/feems_100/plink_files
INPUT=/home/<USER>/work/thraupis-radseq-260916/datasets/set1/set1.snps.vcf
mkdir -p "$WORKDIR"
cd "$WORKDIR"

which plink   # confirms plink is in feems_e
date

# Step 1: convert + filter (--make-bed sorts the variants)
plink --vcf "$INPUT" \
      --double-id \
      --allow-extra-chr \
      --biallelic-only strict \
      --snps-only just-acgt \
      --make-bed \
      --out thraupis_sorted

# Step 2: assign chrom:pos IDs on the sorted data
plink --bfile thraupis_sorted \
      --allow-extra-chr \
      --set-missing-var-ids @:# \
      --make-bed \
      --out thraupis_feems

date

