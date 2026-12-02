#!/bin/bash
#SBATCH -A <ALLOCATION>        # Allocation/Project Name
#SBATCH -N 1                     # Number of nodes
#SBATCH -n 64                    # Number of tasks (processors)
#SBATCH -t 168:00:00              # Set maximum job duration to 168 hours
#SBATCH -p single                # Partition/queue
#SBATCH -J snapp-thraupis_2        # Job Name
#SBATCH -o snapp.out           # Standard Output Log File
#SBATCH -e snapp.err           # Standard Error Log File
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=ALL


module load beast2/2.7.7
packagemanager -add SNAPP

# Generate a random seed based on the current time and process ID
SEED=$(( ( $RANDOM << 15 ) + $RANDOM ))

# Print the seed to log it
echo "Using random seed: $SEED"

# Run SNAPP using BEAST with the random seed
beast -seed $SEED -threads 64 ~/work/thraupis_radseq/7-SNAPP/chilensis-thraupis2/chilensis-thraupis.xml

