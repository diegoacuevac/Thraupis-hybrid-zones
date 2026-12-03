# PopCluster - *Thraupis*

This folder has two files that work together:

- `PopCluster_steps.md` (this file): steps run on the cluster (renaming, VCF → `.ped`, parameter file, PopCluster run).
- `PopCluster_plots.R`: ancestry bar plots made locally in R from the PopCluster output.

PopCluster was run twice, once per dataset (see the dataset table in `01_SNP_calling/ddRADseq_processing.md`):

- **set1** (`set1.snps.vcf`, 79 individuals, 3,238 SNPs): *T. episcopus* + *T. sayaca*, K = 1–5.
- **set2** (`set2.snps.vcf`, 48 individuals, 3,152 SNPs): *T. episcopus* only (≥0.95 *episcopus* ancestry in set1, K = 2), K = 1–5.

Steps for each dataset: shorten sample names → convert VCF to PLINK `.ped` → write the `.PcPjt` parameter file → run PopCluster → plot ancestry in R (`PopCluster_plots.R`).

| Section | Dataset | Rename file | `.ped` | `.PcPjt` | Plots in `PopCluster_plots.R` |
|---|---|---|---|---|---|
| 2 | set1 | `rename_set1.txt` | `thraupis_set1.ped` | `popcluster_set1.PcPjt` | set1, K = 2, 3, 4 |
| 3 | set2 | `rename_set2.txt` | `thraupis_set2.ped` | `popcluster_set2.PcPjt` | set2, K = 3 |

Placeholders: `<USER>` cluster username, `<ALLOCATION>` HPC allocation, `<EMAIL>` notification email, `<HPC_HOST>` cluster login address.

## 1. Install PopCluster
```bash
# Download PopCluster
# Go to https://www.zsl.org/about-zsl/resources/software/popcluster
# Scroll down and fill in the form to download the software.
# Download the Linux version (PopClusterLnx_15_07_2025.zip) and upload it to the programs folder on the cluster.
scp PopClusterLnx_15_07_2025.zip <USER>@<HPC_HOST>:~/programs
# Log in to the cluster
cd ~/programs
# Unzip
unzip PopClusterLnx_15_07_2025.zip
# Make PopCluster executable
chmod u+x PopCluster/Bin/PopClusterLnx
# Test run with the example file
PopCluster/Bin/PopClusterLnx INP:~/programs/PopCluster/Example/ant377NoScale.PcPjt
```
## 2. set1: *T. episcopus* + *T. sayaca*

### 2.1 Rename samples
PopCluster allows sample names of up to 20 characters, so the samples were renamed. `rename_set1.txt` (in this folder) has the old and new names:
```text
episcopus_COP356_nortevenezuela.sorted  epis_COP356
episcopus_COP457_nortevenezuela.sorted  epis_COP457
episcopus_COP560_nortevenezuela.sorted  epis_COP560
episcopus_IAvH13033_nortecolombia.sorted        epis_IAvH13033
episcopus_IAvH2371_cauca.sorted epis_IAvH2371
episcopus_IAvH5545_llanos.sorted        epis_IAvH5545
episcopus_IAvH8237_llanos.sorted        epis_IAvH8237
episcopus_ICN39244_llanos.sorted        epis_ICN39244
episcopus_ICN39247_amazonas.sorted      epis_ICN39247
episcopus_ICN39336_llanos.sorted        epis_ICN39336
episcopus_ICN39349_pacifico.sorted      epis_ICN39349
episcopus_ICN39350_pacifico_b.sorted    epis_ICN39350
episcopus_ICN39439_nortecolombia.sorted epis_ICN39439
episcopus_KU94901_amazonas.sorted       epis_KU94901
episcopus_KU94943_amazonas.sorted       epis_KU94943
episcopus_LSUMZ29040_centroamerica.sorted       epis_LSUMZ29040
episcopus_LSUMZ42467_amazonas.sorted    epis_LSUMZ42467
episcopus_LSUMZ45869_amazonas.sorted    epis_LSUMZ45869
episcopus_LSUMZ66979_pacifico.sorted    epis_LSUMZ66979
episcopus_LSUMZ67065_pacifico.sorted    epis_LSUMZ67065
episcopus_LSUMZ69717_trinidadtobago.sorted      epis_LSUMZ69717
episcopus_LSUMZ7270_amazonas.sorted     epis_LSUMZ7270
episcopus_LSUMZ9620_amazonas.sorted     epis_LSUMZ9620
episcopus_LSUMZB89602_amazonas.sorted   epis_LSUMZB89602
episcopus_LSUMZB89936_amazonas.sorted   epis_LSUMZB89936
episcopus_MPEGT16560_amazonas.sorted    epis_MPEGT16560
episcopus_MPEGT17045_amazonas.sorted    epis_MPEGT17045
episcopus_MPEGT2917_amazonas.sorted     epis_MPEGT2917
episcopus_MPEGT3943_amazonas.sorted     epis_MPEGT3943
episcopus_MPEGT6170_amazonas.sorted     epis_MPEGT6170
episcopus_MSB33795_pacifico.sorted      epis_MSB33795
episcopus_MSB34276_amazonas.sorted      epis_MSB34276
episcopus_MSB34296_amazonas.sorted      epis_MSB34296
episcopus_MSBNK222540_trinidadtobago.sorted     epis_MSBNK222540
episcopus_MSBNK222588_trinidadtobago.sorted     epis_MSBNK222588
episcopus_MSBNK222624_trinidadtobago.sorted     epis_MSBNK222624
episcopus_MZUSP100215_amazonas.sorted   epis_MZUSP100215
episcopus_MZUSP100216_amazonas.sorted   epis_MZUSP100216
episcopus_MZUSP82463_amazonas.sorted    epis_MZUSP82463
episcopus_MZUSP93478_amazonas.sorted    epis_MZUSP93478
episcopus_MZUSP95739_amazonas.sorted    epis_MZUSP95739
episcopus_MZUSP96537_amazonas.sorted    epis_MZUSP96537
episcopus_UWBM100919_centroamerica.sorted       epis_UWBM100919
episcopus_UWBM104316_centroamerica.sorted       epis_UWBM104316
episcopus_UWBM105690_centroamerica.sorted       epis_UWBM105690
episcopus_UWBM106484_centroamerica.sorted       epis_UWBM106484
episcopus_UWBM112363_centroamerica.sorted       epis_UWBM112363
episcopus_UWBM56024_centroamerica.sorted        epis_UWBM56024
hybrid_KU115635_amazonas_b.sorted       hybr_KU115635
hybrid_MPEGT11969_amazonas.sorted       hybr_MPEGT11969
hybrid_MSB27433_amazonas.sorted hybr_MSB27433
hybrid_MSB36846_amazonas.sorted hybr_MSB36846
hybrid_MZUSP101479_amazonas.sorted      hybr_MZUSP101479
hybrid_MZUSP107246_amazonas.sorted      hybr_MZUSP107246
hybrid_MZUSP90269_cerrado.sorted        hybr_MZUSP90269
hybrid_MZUSP98621_chaco.sorted  hybr_MZUSP98621
hybrid_MZUSPUFG4362_cerrado.sorted      hybr_MZUSPUFG4362
sayaca_KU90310_chaco.sorted     saya_KU90310
sayaca_LSUMZ14874_chaco.sorted  saya_LSUMZ14874
sayaca_LSUMZ31420_chaco.sorted  saya_LSUMZ31420
sayaca_MPEGT15286_cerrado.sorted        saya_MPEGT15286
sayaca_MZUSP101783_cerrado.sorted       saya_MZUSP101783
sayaca_MZUSP80873_cerrado_b.sorted      saya_MZUSP80873
sayaca_MZUSP81048_mataatlantica.sorted  saya_MZUSP81048
sayaca_MZUSP83391_cerrado.sorted        saya_MZUSP83391
sayaca_MZUSP83392_cerrado.sorted        saya_MZUSP83392
sayaca_MZUSP84475_cerrado.sorted        saya_MZUSP84475
sayaca_MZUSP85893_mataatlantica.sorted  saya_MZUSP85893
sayaca_MZUSP88702_cerrado.sorted        saya_MZUSP88702
sayaca_MZUSP90261_cerrado.sorted        saya_MZUSP90261
sayaca_MZUSP90262_cerrado.sorted        saya_MZUSP90262
sayaca_MZUSP91727_mataatlantica.sorted  saya_MZUSP91727
sayaca_MZUSP91826_mataatlantica.sorted  saya_MZUSP91826
sayaca_MZUSP91832_mataatlantica.sorted  saya_MZUSP91832
sayaca_MZUSP94729_cerrado.sorted        saya_MZUSP94729
sayaca_MZUSP98620_cerrado.sorted        saya_MZUSP98620
sayaca_UWBM70145_chaco.sorted   saya_UWBM70145
sayaca_UWBM70188_chaco.sorted   saya_UWBM70188
sayaca_UWBM77256_chaco.sorted   saya_UWBM77256
```
```bash
conda activate genomics_env
bcftools reheader -s rename_set1.txt -o set1.renamed.snps.vcf set1.snps.vcf
```
### 2.2 Convert VCF to PLINK `.ped`
`--export ped 12` writes a `.ped`/`.map` pair with alleles coded 1/2, the input format used by PopCluster (`DataForm = 4`).
```bash
#!/bin/bash
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 10:00:00
#SBATCH -p single
#SBATCH -A <ALLOCATION>
#SBATCH -o slurm-%x-%j.out-%N
#SBATCH -e slurm-%x-%j.err-%N
#SBATCH --job-name=vcf2ped
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=END,FAIL

VCF_FILE=/work/<USER>/thraupis_radseq/datasets/set1/set1.renamed.snps.vcf
WORKDIR=/work/<USER>/thraupis_radseq/datasets/set1/popcluster

cd $WORKDIR

source ~/miniforge3/etc/profile.d/conda.sh
conda activate plink2_env

date

plink2 --vcf $VCF_FILE --const-fid 1 --allow-extra-chr --export ped 12 --out thraupis_set1

date
```
```bash
# Check the new names
awk '{print $2}' thraupis_set1.ped | head

epis_COP356
epis_COP457
epis_COP560
epis_IAvH13033
epis_IAvH2371
epis_IAvH5545
epis_IAvH8237
epis_ICN39244
epis_ICN39247
epis_ICN39336
```
### 2.3 PopCluster parameter file (`.PcPjt`)
Parameter file of the final run (`popcluster_set1.PcPjt`): weak scaling, hybridization model, K = 1–5, 10 replicates per K. Exploratory runs also combined Scaling 0/1 with the Admixture/Hybridization models.
```PcPjt
79          !Integer, NumIndiv,      #Individuals
3238           !Integer, NumLoci,       #Loci
1            !Boolean, AllSNP,        All loci are SNP (1/0=Y/N)
0            !String,  MisValue,      Missing allele or PopData
777          !Integer, ISeed,         Seed of random number
thraupis_set1.ped     !String,  DataName,      Genotype file name
thraupis_set1         !String,  OutFile,       Output file name
1            !Integer, Scaling,       0/1/2/3/4=No/Weak/Medium/Strong/VeryStrong scaling
1            !Integer, K_Low,         Minimum K value
5           !Integer, K_High,        Maximum K value
10            !Integer, NumRun,        #Replicate runs per K value
0            !Integer, QFindMthd,     Search method (0/1=AssignPrb/Relatedness)
0            !Boolean, OutAlleleFre,  Whether to output allele frequency or not (1/0=Y/N)
0            !Boolean, PopDataQ,      Whether PopData available or not (1/0=Y/N)
0            !Boolean, PopFlagQ,      Whether PopFlag available or not (1/0=Y/N)
3            !Integer, Model,         1/2/3/4=Mixture/Admixture/Hybridization/Migration model
0            !Boolean, LocusFst,      Whether to estimate locus F-statistics or not (1/0=Y/N)
1            !Boolean, UseKMeans,     Whether to use K-Means clustering method or not (1/0=Y/N)
0            !Boolean, IndivLocQ,     Whether IndivLoc data available or not (1/0=Y/N)
4            !Integer, DataForm,      0/1/2/3/4/5=Indiv data in 1-row/2-rows/1-col/bytes/.ped/.bed
0            !Boolean, LocusAdmixQ,   Whether to compute individual-locus admixture or not (1/0=Y/N)
0            !Integer, Mthd_R,        0/1/2: Compute relatedness = No/Wang/LynchRitland
0            !Boolean, KinshipQ,      Whether to infer kinship or not (1/0=Y/N)
0            !Integer, FrePrior,      0/1/2=Undefined/equal/unequal prior allele freq
```

### 2.4 Run PopCluster on the cluster
```bash
#!/bin/bash
#SBATCH -N 1                                  # Number of nodes
#SBATCH -n 1                                  # Number of tasks (PopCluster here runs on 1 core)
#SBATCH -t 7-00:00:00                         # Time limit: (D-HH:MM:SS)
#SBATCH -p single                             # Partition (queue) to submit to
#SBATCH -A <ALLOCATION>                       # Allocation/account charged for the job
#SBATCH -o slurm-%x-%j.out-%N                 # Stdout file: jobname-jobID.out-node
#SBATCH -e slurm-%x-%j.err-%N                 # Stderr file: jobname-jobID.err-node
#SBATCH --job-name=PopCluster_set1             # Job name shown in squeue and used for %x
#SBATCH --mail-user=<EMAIL>                    # Email address for notifications
#SBATCH --mail-type=END,FAIL                  # Email when the job ends or fails

date

# The .PcPjt file and thraupis_set1.ped must be in the same folder
cd /work/<USER>/thraupis_radseq/datasets/set1/popcluster
~/programs/PopCluster/Bin/PopClusterLnx INP:/work/<USER>/thraupis_radseq/datasets/set1/popcluster/popcluster_set1.PcPjt

date
```
Results (`thraupis_set1.K`, file paths removed). Best K by DLK2 = 3; by FST/FIS = 1. All 10 replicates of each K reached the same log-likelihood.

| K | Best run | LogL mean | DLK1 | DLK2 | FST/FIS |
|---|---|---|---|---|---|
| 1 | R_1 | -67903.27 | - | - | 0.721 |
| 2 | R_1 | -57187.73 | 0.171 | 1.602 | 0.322 |
| 3 | R_1 | -56115.48 | 0.019 | 2.000 | 0.276 |
| 4 | R_1 | -56268.37 | -0.003 | 0.757 | 0.325 |
| 5 | R_1 | -56608.89 | -0.006 | - | 0.276 |

### 2.5 Ancestry bar plots (R)

Made in R with `PopCluster_plots.R` (this folder), sections "set1, K = 2", "set1, K = 3" and "set1, K = 4". Input: PopCluster ancestry proportions of the best replicate for each K, exported as CSV (one row per individual, one column per cluster).

## 3. set2: *T. episcopus* only

Individuals with <0.95 *T. episcopus* ancestry in the set1 analysis (K = 2) were excluded.

### 3.1 Rename samples
Same naming scheme as set1 (max. 20 characters). `rename_set2.txt` (in this folder):
```text
episcopus_IAvH2371_cauca.sorted epis_IAvH2371
episcopus_LSUMZ29040_centroamerica.sorted       epis_LSUMZ29040
episcopus_UWBM100919_centroamerica.sorted       epis_UWBM100919
episcopus_UWBM104316_centroamerica.sorted       epis_UWBM104316
episcopus_UWBM105690_centroamerica.sorted       epis_UWBM105690
episcopus_UWBM106484_centroamerica.sorted       epis_UWBM106484
episcopus_UWBM112363_centroamerica.sorted       epis_UWBM112363
episcopus_UWBM56024_centroamerica.sorted        epis_UWBM56024
episcopus_ICN39247_amazonas.sorted      epis_ICN39247
episcopus_LSUMZ42467_amazonas.sorted    epis_LSUMZ42467
episcopus_LSUMZ7270_amazonas.sorted     epis_LSUMZ7270
episcopus_MPEGT17045_amazonas.sorted    epis_MPEGT17045
episcopus_MPEGT6170_amazonas.sorted     epis_MPEGT6170
episcopus_MSB34276_amazonas.sorted      epis_MSB34276
episcopus_MSB34296_amazonas.sorted      epis_MSB34296
episcopus_COP356_nortevenezuela.sorted  epis_COP356
episcopus_COP457_nortevenezuela.sorted  epis_COP457
episcopus_COP560_nortevenezuela.sorted  epis_COP560
episcopus_IAvH13033_nortecolombia.sorted        epis_IAvH13033
episcopus_IAvH5545_llanos.sorted        epis_IAvH5545
episcopus_IAvH8237_llanos.sorted        epis_IAvH8237
episcopus_ICN39244_llanos.sorted        epis_ICN39244
episcopus_ICN39336_llanos.sorted        epis_ICN39336
episcopus_ICN39439_nortecolombia.sorted epis_ICN39439
episcopus_KU94901_amazonas.sorted       epis_KU94901
episcopus_KU94943_amazonas.sorted       epis_KU94943
episcopus_LSUMZ45869_amazonas.sorted    epis_LSUMZ45869
episcopus_LSUMZ69717_trinidadtobago.sorted      epis_LSUMZ69717
episcopus_LSUMZB89602_amazonas.sorted   epis_LSUMZB89602
episcopus_LSUMZB89936_amazonas.sorted   epis_LSUMZB89936
episcopus_MPEGT16560_amazonas.sorted    epis_MPEGT16560
episcopus_MPEGT2917_amazonas.sorted     epis_MPEGT2917
episcopus_MSBNK222540_trinidadtobago.sorted     epis_MSBNK222540
episcopus_MSBNK222588_trinidadtobago.sorted     epis_MSBNK222588
episcopus_MSBNK222624_trinidadtobago.sorted     epis_MSBNK222624
episcopus_MZUSP100215_amazonas.sorted   epis_MZUSP100215
episcopus_MZUSP100216_amazonas.sorted   epis_MZUSP100216
episcopus_MZUSP82463_amazonas.sorted    epis_MZUSP82463
episcopus_MZUSP93478_amazonas.sorted    epis_MZUSP93478
episcopus_MZUSP95739_amazonas.sorted    epis_MZUSP95739
episcopus_MZUSP96537_amazonas.sorted    epis_MZUSP96537
hybrid_MPEGT11969_amazonas.sorted       hybr_MPEGT11969
hybrid_MZUSP101479_amazonas.sorted      hybr_MZUSP101479
episcopus_ICN39349_pacifico.sorted      epis_ICN39349
episcopus_ICN39350_pacifico_b.sorted    epis_ICN39350
episcopus_LSUMZ66979_pacifico.sorted    epis_LSUMZ66979
episcopus_LSUMZ67065_pacifico.sorted    epis_LSUMZ67065
episcopus_MSB33795_pacifico.sorted      epis_MSB33795
```
```bash
conda activate genomics_env
bcftools reheader -s rename_set2.txt -o set2.renamed.snps.vcf set2.snps.vcf
```
### 3.2 Convert VCF to PLINK `.ped`
`--export ped 12` writes a `.ped`/`.map` pair with alleles coded 1/2, the input format used by PopCluster (`DataForm = 4`).
```bash
#!/bin/bash
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -p single
#SBATCH -A <ALLOCATION>
#SBATCH -o slurm-%x-%j.out-%N
#SBATCH -e slurm-%x-%j.err-%N
#SBATCH --job-name=vcf2ped
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=END,FAIL

VCF_FILE=/work/<USER>/thraupis_radseq/datasets/set2/set2.renamed.snps.vcf
WORKDIR=/work/<USER>/thraupis_radseq/datasets/set2/popcluster

cd $WORKDIR

source ~/miniforge3/etc/profile.d/conda.sh
conda activate plink2_env

date

plink2 --vcf $VCF_FILE --const-fid 1 --allow-extra-chr --export ped 12 --out thraupis_set2

date
```
```bash
# Check the new names
awk '{print $2}' thraupis_set2.ped | head

epis_IAvH2371
epis_LSUMZ29040
epis_UWBM100919
epis_UWBM104316
epis_UWBM105690
epis_UWBM106484
epis_UWBM112363
epis_UWBM56024
epis_ICN39247
epis_LSUMZ42467
```
### 3.3 PopCluster parameter file (`.PcPjt`)
Parameter file of the final run (`popcluster_set2.PcPjt`): no scaling, admixture model, K = 1–5, 20 replicates per K. Exploratory runs also combined Scaling 0/1 with the Admixture/Hybridization models.
```PcPjt
48          !Integer, NumIndiv,      #Individuals
3152           !Integer, NumLoci,       #Loci
1            !Boolean, AllSNP,        All loci are SNP (1/0=Y/N)
0            !String,  MisValue,      Missing allele or PopData
777          !Integer, ISeed,         Seed of random number
thraupis_set2.ped     !String,  DataName,      Genotype file name
thraupis_set2         !String,  OutFile,       Output file name
0            !Integer, Scaling,       0/1/2/3/4=No/Weak/Medium/Strong/VeryStrong scaling
1            !Integer, K_Low,         Minimum K value
5           !Integer, K_High,        Maximum K value
20            !Integer, NumRun,        #Replicate runs per K value
0            !Integer, QFindMthd,     Search method (0/1=AssignPrb/Relatedness)
0            !Boolean, OutAlleleFre,  Whether to output allele frequency or not (1/0=Y/N)
0            !Boolean, PopDataQ,      Whether PopData available or not (1/0=Y/N)
0            !Boolean, PopFlagQ,      Whether PopFlag available or not (1/0=Y/N)
2            !Integer, Model,         1/2/3/4=Mixture/Admixture/Hybridization/Migration model
0            !Boolean, LocusFst,      Whether to estimate locus F-statistics or not (1/0=Y/N)
1            !Boolean, UseKMeans,     Whether to use K-Means clustering method or not (1/0=Y/N)
0            !Boolean, IndivLocQ,     Whether IndivLoc data available or not (1/0=Y/N)
4            !Integer, DataForm,      0/1/2/3/4/5=Indiv data in 1-row/2-rows/1-col/bytes/.ped/.bed
0            !Boolean, LocusAdmixQ,   Whether to compute individual-locus admixture or not (1/0=Y/N)
0            !Integer, Mthd_R,        0/1/2: Compute relatedness = No/Wang/LynchRitland
0            !Boolean, KinshipQ,      Whether to infer kinship or not (1/0=Y/N)
0            !Integer, FrePrior,      0/1/2=Undefined/equal/unequal prior allele freq
```

### 3.4 Run PopCluster on the cluster
```bash
#!/bin/bash
#SBATCH -N 1                                  # Number of nodes
#SBATCH -n 1                                  # Number of tasks (PopCluster here runs on 1 core)
#SBATCH -t 7-00:00:00                         # Time limit: (D-HH:MM:SS)
#SBATCH -p single                             # Partition (queue) to submit to
#SBATCH -A <ALLOCATION>                       # Allocation/account charged for the job
#SBATCH -o slurm-%x-%j.out-%N                 # Stdout file: jobname-jobID.out-node
#SBATCH -e slurm-%x-%j.err-%N                 # Stderr file: jobname-jobID.err-node
#SBATCH --job-name=PopCluster_set2             # Job name shown in squeue and used for %x
#SBATCH --mail-user=<EMAIL>                    # Email address for notifications
#SBATCH --mail-type=END,FAIL                  # Email when the job ends or fails

date

# The .PcPjt file and thraupis_set2.ped must be in the same folder
cd /work/<USER>/thraupis_radseq/datasets/set2/popcluster
~/programs/PopCluster/Bin/PopClusterLnx INP:/work/<USER>/thraupis_radseq/datasets/set2/popcluster/popcluster_set2.PcPjt

date
```

Results (`thraupis_set2.K`, file paths removed). Best K by DLK2 = 2; by FST/FIS = 1.

| K | Best run | LogL mean | LogL max | DLK1 | DLK2 | FST/FIS |
|---|---|---|---|---|---|---|
| 1 | R_1 | -121570.26 | -121570.26 | - | - | 0.769 |
| 2 | R_1 | -112763.49 | -112763.49 | 0.075 | 0.774 | 0.117 |
| 3 | R_4 | -110917.29 | -109109.80 | 0.033 | 0.353 | 0.050 |
| 4 | R_2 | -108332.45 | -107471.54 | 0.015 | 0.078 | 0.042 |
| 5 | R_1 | -106243.75 | -106243.75 | 0.011 | - | 0.178 |

### 3.5 Ancestry bar plots (R)

Made in R with `PopCluster_plots.R` (this folder), section "set2, K = 3". Input format: same as section 2.5.
