#!/bin/bash
#SBATCH -N 1
#SBATCH -n 8
#SBATCH -t 01:00:00
#SBATCH -p single
#SBATCH -A <ALLOCATION>
#SBATCH --job-name=feems_thraupis
#SBATCH -o slurm-%x-%j.out-%N
#SBATCH -e slurm-%x-%j.err-%N
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=END,FAIL

cd /home/<USER>/work/thraupis-radseq-260916/feems_100

source ~/miniforge3/etc/profile.d/conda.sh
conda activate feems_e

python run_feems.py

