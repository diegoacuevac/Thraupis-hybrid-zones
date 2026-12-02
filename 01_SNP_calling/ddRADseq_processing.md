# ddRADseq analysis of *Thraupis episcopus* and *T. sayaca*: from raw reads to filtered SNPs

Pipeline: demultiplexing → alignment → alignment QC → Stacks reference-based SNP calling → SNP filtering and export.

> **Placeholders to replace before running**
> - `<USER>`: cluster username
> - `<ALLOCATION>`: HPC allocation/project account
> - `<EMAIL>`: notification email
>
> `#PBS` / `#SBATCH` directives cannot expand shell variables, so replace placeholders there manually.
> Directory names (e.g., `0raw-reeds`, `imput_files`) are kept exactly as in the executed pipeline.
> All jobs use the same project folder, `WORKDIR=/work/<USER>/thraupis_radseq`, and the four SNP datasets are written to `$WORKDIR/datasets/set1` … `set4`.

## SNP datasets

All four datasets come from the same Stacks catalog (section 5) and are filtered with `populations` (section 6). Stacks writes `populations.snps.vcf`, which was renamed to `setN.snps.vcf` in each folder.

| Dataset | Samples | N samples | SNPs | Mean missing data ± SD (%) | Used for |
|---|---|---|---|---|---|
| `set1.snps.vcf` | *T. episcopus* and *T. sayaca* | 79 | 3,238 | 5.26 ± 2.83 | PCA, PopCluster, TriangulaR (*episcopus* × *sayaca*), FEEMS |
| `set2.snps.vcf` | *T. episcopus* only (≥0.95 *T. episcopus* ancestry in the set1 PopCluster run, K = 2) | 48 | 3,152 | 5.53 ± 2.88 | PopCluster, TriangulaR (*cana* × *episcopus*) |
| `set3.snps.vcf` | All *Thraupis* species (2 individuals per species, except *T. abbas* ×1 and *T. episcopus* ×3) + outgroup *Tangara chilensis* | 15 | 5,664 | 8.56 ± 4.40 | SNAPP |
| `set4.snps.vcf` | *T. sayaca* and cis-Andean *T. episcopus*; populations are numbered sampling points along the transect | 57 | 3,450 | 6.66 ± 2.49 | HZAR |

Missing data = mean and sample SD of `F_MISS` from `vcftools --missing-indv` (tables in each dataset section below).

## Software

| Tool | Version / source |
|---|---|
| Stacks | 2.68 (<https://catchenlab.life.illinois.edu/stacks/manual/>) |
| BWA | conda (`mapping` environment) |
| SAMtools | 1.9 |
| BCFtools | 1.24 |

---

## 1. Install Stacks

Download the latest release from the Catchen lab website and compile on the cluster:

```bash
tar xfvz stacks-2.xx.tar.gz
cd stacks-2.xx
./configure
make
```

If `./configure` fails with `Regular expressions are not functional, you need g++ 4.9.0 or greater`, load a newer compiler and rerun:

```bash
module avail              # list available modules
module load gcc/9.3.0
./configure
make
```

---

## 2. Demultiplexing (`process_radtags`)

Run once per pool (change the pool name and barcode in the file names), then merge all outputs. Example for pool 1 (barcode TGACCA):

```bash
#!/bin/bash
#PBS -q single
#PBS -l nodes=1:ppn=16
#PBS -l walltime=72:00:00
#PBS -N demultiplex_pool1
#PBS -A <ALLOCATION>
#PBS -m abe
#PBS -M <EMAIL>

WORKDIR="/work/<USER>/thraupis_radseq"
STACKS_BIN="$HOME/software/stacks-2.68/bin"

# -c clean, -q quality filter, -r rescue barcodes; SphI/EcoRI double digest
# --inline_index: barcode inline in the read, index in the FASTQ header
$STACKS_BIN/process_radtags \
  -1 $WORKDIR/0raw-reeds/Thraupis_pool_1_TGACCA.R1.fastq.gz \
  -2 $WORKDIR/0raw-reeds/Thraupis_pool_1_TGACCA.R2.fastq.gz \
  -i gzfastq \
  -b $WORKDIR/1Demultiplex_process_radtags/thraupis_tags.txt \
  -o $WORKDIR/1Demultiplex_process_radtags/output_process_radtags/ \
  -c -q -r \
  --inline_index \
  --renz_1 sphI \
  --renz_2 ecoRI
```

---

## 3. Alignment to the reference genome

Reference: *Diglossa brunneiventris* (GCA_019023105.1), the closest relative within Thraupidae with an available chromosome-level genome.

### 3.1 Conda environment

```bash
conda create -n mapping bwa samtools=1.9
```

### 3.2 Index the genome

Submit from **outside** the conda environment so `source activate` works.

```bash
#!/bin/bash
#PBS -A <ALLOCATION>
#PBS -l nodes=1:ppn=1
#PBS -l walltime=4:00:00
#PBS -q single
#PBS -N bwa_index
#PBS -o bwa_index.out
#PBS -e bwa_index.err

WORKDIR="/work/<USER>/thraupis_radseq"

cd $PBS_O_WORKDIR
source activate mapping

bwa index $WORKDIR/diglossa-genome/GCA_019023105.1_LSU_DiBr_2.0_genomic.fna
```

### 3.3 Align reads (`bwa mem`)

```bash
#!/bin/bash
#PBS -q single
#PBS -l nodes=1:ppn=16
#PBS -l walltime=72:00:00
#PBS -N bwa_alignment
#PBS -A <ALLOCATION>

WORKDIR="/work/<USER>/thraupis_radseq"
GENOME="$WORKDIR/diglossa-genome/GCA_019023105.1_LSU_DiBr_2.0_genomic.fna"
READS_DIR="$WORKDIR/2bwa-aligment/input_process_radtags"
OUTPUT_DIR="$WORKDIR/2bwa-aligment/output_aligment/"

mkdir -p "$OUTPUT_DIR"
source activate mapping

# Paired-end reads: R1 files drive the loop, R2 is derived from the sample name
for READ1 in $READS_DIR/*.1.fq.gz; do
    BASENAME=$(basename $READ1 .1.fq.gz)
    READ2="$READS_DIR/${BASENAME}.2.fq.gz"

    echo "Running bwa mem on $BASENAME"
    bwa mem -t 16 $GENOME $READ1 $READ2 > $OUTPUT_DIR/${BASENAME}.sam
    echo "Alignment completed for $BASENAME"
done
```

### 3.4 SAM to sorted, indexed BAM

```bash
#!/bin/bash
#PBS -q single
#PBS -l nodes=1:ppn=16
#PBS -l walltime=72:00:00
#PBS -N sam_to_bam
#PBS -A <ALLOCATION>

WORKDIR="/work/<USER>/thraupis_radseq"
input_dir="$WORKDIR/2bwa-aligment/output_aligment/"
output_dir="$WORKDIR/2bwa-aligment/output_dir_samtobam/"

mkdir -p "$output_dir"
module load samtools || { echo "Error loading samtools"; exit 1; }

for sam_file in "$input_dir"/*.sam; do
    base_name=$(basename "$sam_file" .sam)
    bam_file="$output_dir/$base_name.bam"
    sorted_bam_file="$output_dir/$base_name.sorted.bam"

    samtools view -bS "$sam_file" > "$bam_file"
    samtools sort "$bam_file" -o "$sorted_bam_file"
    rm "$bam_file"                         # drop the unsorted BAM to save space
    samtools index "$sorted_bam_file"

    echo "Processed $sam_file -> $sorted_bam_file"
done

echo "All SAM files processed."
```

---

## 4. Alignment QC

Alignment statistics (`samtools flagstat`) and per-site coverage (`samtools depth`) were obtained with the same loop. The script below runs `samtools depth`; swap the command for `flagstat` as indicated.

```bash
#!/bin/bash
#PBS -N samtools_qc
#PBS -l nodes=1:ppn=8
#PBS -l walltime=02:00:00
#PBS -j oe
#PBS -o /work/<USER>/thraupis_radseq/3QC_bam/imput_files/flagstat_logs
#PBS -m abe
#PBS -M <EMAIL>
#PBS -A <ALLOCATION>

WORKDIR="/work/<USER>/thraupis_radseq"
BAM_DIR="$WORKDIR/3QC_bam/imput_files"

mkdir -p ${BAM_DIR}/flagstat_logs

for bamfile in ${BAM_DIR}/*.sorted.bam; do   # .bai index files are not matched
    base_name=$(basename "${bamfile}" .sorted.bam)

    samtools depth "${bamfile}" > "${BAM_DIR}/flagstat_logs/${base_name}_depth.txt"
    # Alternative: samtools flagstat "${bamfile}" > "${BAM_DIR}/flagstat_logs/${base_name}_flagstat.txt"

    echo "Completed ${bamfile}"
done

echo "All BAM files processed."
```

---

## 5. Stacks reference-based pipeline (`ref_map.pl`)

```bash
#!/bin/bash
#SBATCH -A <ALLOCATION>
#SBATCH -N 1
#SBATCH -n 8
#SBATCH -t 12:00:00
#SBATCH -p single
#SBATCH -J ref_map_thraupis
#SBATCH -o ref_map.out
#SBATCH -e ref_map.err
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=ALL

WORKDIR="/work/<USER>/thraupis_radseq"
STACKS_BIN="$HOME/software/stacks-2.68/bin"

cd $WORKDIR/4ref_map/

OUTPUT_DIR="$WORKDIR/4ref_map/stacks"
POP_MAP="$WORKDIR/4ref_map/popmap.txt"
SAMPLES_DIR="$WORKDIR/4ref_map/input.files"

mkdir -p $OUTPUT_DIR

$STACKS_BIN/ref_map.pl -T 8 \
  --samples $SAMPLES_DIR \
  --popmap $POP_MAP \
  -o $OUTPUT_DIR
```

---

## 6. SNP filtering and export (`populations`)

Each dataset uses its own popmap (sample → population), stored in the dataset folder as `popmap_setN.txt` (copies in the repository folder `popmaps/`). After each run, rename the output VCF:

```bash
mv populations.snps.vcf setN.snps.vcf   # N = 1, 2, 3 or 4
```

### 6.1 Dataset 1 (set1): *T. episcopus* and *T. sayaca*

Used for: PCA, PopCluster, TriangulaR (*episcopus* × *sayaca*), FEEMS.

Filters: SNP present in ≥3 populations (`-p`), ≥75% of samples per population (`-r`) and overall (`-R`), minor allele frequency ≥0.05, observed heterozygosity ≤0.6, genotype depth ≥5, Hardy-Weinberg statistics computed (`--hwe`), and one SNP per locus (`--write-single-snp`) to limit linkage. Output in VCF format.

```bash
#!/bin/bash
#SBATCH -A <ALLOCATION>
#SBATCH -N 1
#SBATCH -n 8
#SBATCH -t 72:00:00
#SBATCH -p single
#SBATCH --job-name=populations_set1
#SBATCH -o populations-%j.out
#SBATCH -e populations-%j.err
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=END,FAIL

WORKDIR="/work/<USER>/thraupis_radseq"
STACKS_BIN="$HOME/software/stacks-2.68/bin"
OUT="$WORKDIR/datasets/set1"

cd $OUT

date   # record start time

$STACKS_BIN/populations \
  -P $WORKDIR/4ref_map/stacks/ \
  -O $OUT \
  -M $OUT/popmap_set1.txt \
  -p 3 \
  -r 0.75 \
  -R 0.75 \
  --min-maf 0.05 \
  --max-obs-het 0.6 \
  --min-gt-depth 5 \
  --write-single-snp \
  --vcf \
  --hwe \
  -t 8

date   # record end time
```

#### set1 summary: per-individual missing data (vcftools) and SNP statistics (bcftools)

```bash
# Interactive session on the cluster
srun -A <ALLOCATION> -t 1:00:00 -p single -N 1 -n 8 --pty bash
cd /work/<USER>/thraupis_radseq/datasets/set1
module load vcftools/0.1.16
# Missing data per individual, sorted from most to least missing (F_MISS = fraction missing)
vcftools --vcf set1.snps.vcf --missing-indv --out set1
sort -r -k 5 set1.imiss | column -t

INDV                                         N_DATA  N_GENOTYPES_FILTERED  N_MISS  F_MISS
episcopus_COP457_nortevenezuela.sorted       3238    0                     670     0.206918
episcopus_COP560_nortevenezuela.sorted       3238    0                     426     0.131563
sayaca_MZUSP83392_cerrado.sorted             3238    0                     366     0.113033
episcopus_MSBNK222588_trinidadtobago.sorted  3238    0                     343     0.10593
episcopus_UWBM106484_centroamerica.sorted    3238    0                     293     0.090488
episcopus_LSUMZ45869_amazonas.sorted         3238    0                     290     0.0895615
sayaca_LSUMZ14874_chaco.sorted               3238    0                     272     0.0840025
hybrid_MZUSP101479_amazonas.sorted           3238    0                     264     0.0815318
sayaca_MZUSP98620_cerrado.sorted             3238    0                     259     0.0799876
episcopus_MZUSP93478_amazonas.sorted         3238    0                     251     0.077517
sayaca_MZUSP83391_cerrado.sorted             3238    0                     247     0.0762817
episcopus_UWBM105690_centroamerica.sorted    3238    0                     244     0.0753552
sayaca_MZUSP91832_mataatlantica.sorted       3238    0                     219     0.0676343
episcopus_COP356_nortevenezuela.sorted       3238    0                     214     0.0660902
sayaca_MZUSP91727_mataatlantica.sorted       3238    0                     209     0.064546
hybrid_MZUSPUFG4362_cerrado.sorted           3238    0                     208     0.0642372
episcopus_UWBM104316_centroamerica.sorted    3238    0                     208     0.0642372
episcopus_UWBM56024_centroamerica.sorted     3238    0                     207     0.0639284
episcopus_MPEGT2917_amazonas.sorted          3238    0                     206     0.0636195
episcopus_LSUMZ9620_amazonas.sorted          3238    0                     199     0.0614577
episcopus_IAvH2371_cauca.sorted              3238    0                     198     0.0611489
sayaca_MZUSP85893_mataatlantica.sorted       3238    0                     197     0.06084
sayaca_MZUSP90261_cerrado.sorted             3238    0                     193     0.0596047
sayaca_MZUSP88702_cerrado.sorted             3238    0                     193     0.0596047
episcopus_LSUMZ7270_amazonas.sorted          3238    0                     193     0.0596047
episcopus_LSUMZ66979_pacifico.sorted         3238    0                     192     0.0592959
episcopus_IAvH13033_nortecolombia.sorted     3238    0                     189     0.0583694
sayaca_UWBM70188_chaco.sorted                3238    0                     187     0.0577517
episcopus_LSUMZ42467_amazonas.sorted         3238    0                     186     0.0574429
episcopus_ICN39439_nortecolombia.sorted      3238    0                     183     0.0565164
sayaca_LSUMZ31420_chaco.sorted               3238    0                     182     0.0562075
episcopus_LSUMZB89602_amazonas.sorted        3238    0                     180     0.0555899
episcopus_MPEGT6170_amazonas.sorted          3238    0                     176     0.0543545
episcopus_ICN39349_pacifico.sorted           3238    0                     174     0.0537369
hybrid_MPEGT11969_amazonas.sorted            3238    0                     173     0.053428
episcopus_MZUSP100216_amazonas.sorted        3238    0                     173     0.053428
hybrid_MSB27433_amazonas.sorted              3238    0                     169     0.0521927
sayaca_UWBM70145_chaco.sorted                3238    0                     166     0.0512662
sayaca_MZUSP81048_mataatlantica.sorted       3238    0                     166     0.0512662
episcopus_MSBNK222624_trinidadtobago.sorted  3238    0                     166     0.0512662
episcopus_ICN39244_llanos.sorted             3238    0                     163     0.0503397
episcopus_KU94943_amazonas.sorted            3238    0                     156     0.0481779
episcopus_UWBM112363_centroamerica.sorted    3238    0                     155     0.0478691
episcopus_MPEGT3943_amazonas.sorted          3238    0                     155     0.0478691
episcopus_MZUSP100215_amazonas.sorted        3238    0                     149     0.0460161
episcopus_IAvH8237_llanos.sorted             3238    0                     144     0.0444719
episcopus_IAvH5545_llanos.sorted             3238    0                     144     0.0444719
hybrid_MSB36846_amazonas.sorted              3238    0                     139     0.0429277
episcopus_MSB34296_amazonas.sorted           3238    0                     136     0.0420012
episcopus_LSUMZ69717_trinidadtobago.sorted   3238    0                     134     0.0413836
episcopus_MZUSP96537_amazonas.sorted         3238    0                     129     0.0398394
episcopus_KU94901_amazonas.sorted            3238    0                     129     0.0398394
sayaca_UWBM77256_chaco.sorted                3238    0                     122     0.0376776
episcopus_UWBM100919_centroamerica.sorted    3238    0                     118     0.0364422
episcopus_ICN39247_amazonas.sorted           3238    0                     114     0.0352069
sayaca_MZUSP90262_cerrado.sorted             3238    0                     112     0.0345893
sayaca_MZUSP91826_mataatlantica.sorted       3238    0                     110     0.0339716
sayaca_MPEGT15286_cerrado.sorted             3238    0                     108     0.0333539
hybrid_MZUSP90269_cerrado.sorted             3238    0                     108     0.0333539
episcopus_ICN39350_pacifico_b.sorted         3238    0                     106     0.0327363
episcopus_MSB33795_pacifico.sorted           3238    0                     100     0.0308833
hybrid_MZUSP107246_amazonas.sorted           3238    0                     99      0.0305744
episcopus_LSUMZ67065_pacifico.sorted         3238    0                     98      0.0302656
episcopus_MSBNK222540_trinidadtobago.sorted  3238    0                     93      0.0287214
hybrid_KU115635_amazonas_b.sorted            3238    0                     92      0.0284126
episcopus_MZUSP95739_amazonas.sorted         3238    0                     89      0.0274861
episcopus_MZUSP82463_amazonas.sorted         3238    0                     89      0.0274861
episcopus_LSUMZ29040_centroamerica.sorted    3238    0                     88      0.0271773
sayaca_MZUSP94729_cerrado.sorted             3238    0                     87      0.0268684
sayaca_MZUSP84475_cerrado.sorted             3238    0                     86      0.0265596
sayaca_KU90310_chaco.sorted                  3238    0                     86      0.0265596
sayaca_MZUSP80873_cerrado_b.sorted           3238    0                     82      0.0253243
episcopus_MPEGT16560_amazonas.sorted         3238    0                     79      0.0243978
hybrid_MZUSP98621_chaco.sorted               3238    0                     77      0.0237801
episcopus_MSB34276_amazonas.sorted           3238    0                     77      0.0237801
episcopus_LSUMZB89936_amazonas.sorted        3238    0                     74      0.0228536
episcopus_ICN39336_llanos.sorted             3238    0                     68      0.0210006
sayaca_MZUSP101783_cerrado.sorted            3238    0                     66      0.020383
episcopus_MPEGT17045_amazonas.sorted         3238    0                     58      0.0179123


# SNP statistics
conda activate genomics_env   # conda environment with bcftools
bcftools --version            # bcftools 1.24
bcftools stats set1.snps.vcf > stats_set1.txt
cat stats_set1.txt

# Summary (full report in stats_setN.txt; only the key lines are shown):
SN      0       number of samples:      79
SN      0       number of records:      3238
SN      0       number of SNPs: 3238
SN      0       number of multiallelic sites:   0
# TSTV  [2]id   [3]ts   [4]tv   [5]ts/tv        [6]ts (1st ALT) [7]tv (1st ALT) [8]ts/tv (1st ALT)
TSTV    0       2264    974     2.32    2264    974     2.32
```

### 6.2 Dataset 2 (set2): *T. episcopus* only

Used for: PopCluster and TriangulaR (*cana* × *episcopus*).

Only individuals with ≥0.95 ancestry assigned to *T. episcopus* in the set1 PopCluster analysis (K=2) were included. Same filters as set1.

```bash
#!/bin/bash
#SBATCH -A <ALLOCATION>
#SBATCH -N 1
#SBATCH -n 16
#SBATCH -t 01:00:00
#SBATCH -p single
#SBATCH --job-name=populations_set2
#SBATCH -o populations-%j.out
#SBATCH -e populations-%j.err
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=END,FAIL

WORKDIR="/work/<USER>/thraupis_radseq"
STACKS_BIN="$HOME/software/stacks-2.68/bin"
INPUT="$WORKDIR/4ref_map/stacks"
OUT="$WORKDIR/datasets/set2"

cd $OUT

date   # record start time

$STACKS_BIN/populations \
  -P $INPUT \
  -O $OUT \
  -M $OUT/popmap_set2.txt \
  -p 3 \
  -r 0.75 \
  -R 0.75 \
  --min-maf 0.05 \
  --max-obs-het 0.6 \
  --min-gt-depth 5 \
  --write-single-snp \
  --vcf \
  --hwe \
  -t 8

date   # record end time
```

#### set2 summary: per-individual missing data (vcftools) and SNP statistics (bcftools)

```bash
# Interactive session on the cluster
srun -A <ALLOCATION> -t 1:00:00 -p single -N 1 -n 8 --pty bash
cd /work/<USER>/thraupis_radseq/datasets/set2
module load vcftools/0.1.16
# Missing data per individual, sorted from most to least missing (F_MISS = fraction missing)
vcftools --vcf set2.snps.vcf --missing-indv --out set2
sort -r -k 5 set2.imiss | column -t

INDV                                         N_DATA  N_GENOTYPES_FILTERED  N_MISS  F_MISS
episcopus_COP457_nortevenezuela.sorted       3152    0                     610     0.193528
episcopus_COP560_nortevenezuela.sorted       3152    0                     389     0.123414
episcopus_MSBNK222588_trinidadtobago.sorted  3152    0                     307     0.0973985
episcopus_UWBM106484_centroamerica.sorted    3152    0                     269     0.0853426
episcopus_MZUSP93478_amazonas.sorted         3152    0                     250     0.0793147
episcopus_LSUMZ45869_amazonas.sorted         3152    0                     249     0.0789975
hybrid_MZUSP101479_amazonas.sorted           3152    0                     247     0.0783629
episcopus_MPEGT6170_amazonas.sorted          3152    0                     235     0.0745558
episcopus_UWBM104316_centroamerica.sorted    3152    0                     218     0.0691624
episcopus_UWBM105690_centroamerica.sorted    3152    0                     215     0.0682107
episcopus_LSUMZ42467_amazonas.sorted         3152    0                     215     0.0682107
episcopus_LSUMZ66979_pacifico.sorted         3152    0                     211     0.0669416
episcopus_UWBM56024_centroamerica.sorted     3152    0                     209     0.0663071
episcopus_LSUMZ7270_amazonas.sorted          3152    0                     200     0.0634518
episcopus_ICN39349_pacifico.sorted           3152    0                     189     0.0599619
episcopus_IAvH2371_cauca.sorted              3152    0                     188     0.0596447
episcopus_MSB34296_amazonas.sorted           3152    0                     187     0.0593274
episcopus_MPEGT2917_amazonas.sorted          3152    0                     172     0.0545685
episcopus_UWBM112363_centroamerica.sorted    3152    0                     167     0.0529822
episcopus_ICN39247_amazonas.sorted           3152    0                     164     0.0520305
episcopus_IAvH13033_nortecolombia.sorted     3152    0                     163     0.0517132
episcopus_COP356_nortevenezuela.sorted       3152    0                     163     0.0517132
episcopus_LSUMZB89602_amazonas.sorted        3152    0                     162     0.0513959
episcopus_ICN39439_nortecolombia.sorted      3152    0                     162     0.0513959
episcopus_MSB34276_amazonas.sorted           3152    0                     159     0.0504442
hybrid_MPEGT11969_amazonas.sorted            3152    0                     157     0.0498096
episcopus_MSBNK222624_trinidadtobago.sorted  3152    0                     146     0.0463198
episcopus_MZUSP100216_amazonas.sorted        3152    0                     145     0.0460025
episcopus_MSB33795_pacifico.sorted           3152    0                     144     0.0456853
episcopus_MPEGT17045_amazonas.sorted         3152    0                     140     0.0444162
episcopus_ICN39350_pacifico_b.sorted         3152    0                     135     0.0428299
episcopus_ICN39244_llanos.sorted             3152    0                     134     0.0425127
episcopus_LSUMZ67065_pacifico.sorted         3152    0                     132     0.0418782
episcopus_IAvH5545_llanos.sorted             3152    0                     126     0.0399746
episcopus_MZUSP100215_amazonas.sorted        3152    0                     123     0.0390228
episcopus_LSUMZ29040_centroamerica.sorted    3152    0                     122     0.0387056
episcopus_UWBM100919_centroamerica.sorted    3152    0                     120     0.0380711
episcopus_LSUMZ69717_trinidadtobago.sorted   3152    0                     120     0.0380711
episcopus_KU94901_amazonas.sorted            3152    0                     118     0.0374365
episcopus_MZUSP96537_amazonas.sorted         3152    0                     117     0.0371193
episcopus_KU94943_amazonas.sorted            3152    0                     117     0.0371193
episcopus_IAvH8237_llanos.sorted             3152    0                     108     0.034264
episcopus_MSBNK222540_trinidadtobago.sorted  3152    0                     92      0.0291878
episcopus_MZUSP82463_amazonas.sorted         3152    0                     86      0.0272843
episcopus_MZUSP95739_amazonas.sorted         3152    0                     81      0.025698
episcopus_ICN39336_llanos.sorted             3152    0                     78      0.0247462
episcopus_MPEGT16560_amazonas.sorted         3152    0                     68      0.0215736
episcopus_LSUMZB89936_amazonas.sorted        3152    0                     61      0.0193528


# SNP statistics
conda activate genomics_env   # conda environment with bcftools
bcftools --version            # bcftools 1.24
bcftools stats set2.snps.vcf > stats_set2.txt
cat stats_set2.txt

# Summary (full report in stats_setN.txt; only the key lines are shown):
SN      0       number of samples:      48
SN      0       number of records:      3152
SN      0       number of SNPs: 3152
SN      0       number of multiallelic sites:   0
# TSTV  [2]id   [3]ts   [4]tv   [5]ts/tv        [6]ts (1st ALT) [7]tv (1st ALT) [8]ts/tv (1st ALT)
TSTV    0       2170    982     2.21    2170    982     2.21
```

### 6.3 Dataset 3 (set3): all *Thraupis* species + *Tangara chilensis* (outgroup)

Used for: SNAPP species tree (see `05_Phylogeny_SNAPP/`).

Two individuals per *Thraupis* species (*T. abbas* ×1, *T. episcopus* ×3) and *Tangara chilensis* as outgroup. Some filters were relaxed relative to set1 because there are few individuals per population: ≥50% of samples per population (`-r 0.5`), observed heterozygosity ≤0.7 and genotype depth ≥3. A minor allele count ≥3 was added, and HWE statistics were not computed. The other filters (`-p`, `-R`, minor allele frequency, one SNP per locus) are the same as in set1.

```bash
#!/bin/bash
#SBATCH -A <ALLOCATION>              # Allocation/Project Name
#SBATCH -N 1                         # Number of nodes
#SBATCH -n 8                         # Number of tasks (cores)
#SBATCH -t 12:00:00                  # Walltime (HH:MM:SS)
#SBATCH -p single                    # Partition/queue name
#SBATCH --job-name=populations_set3   # Job name
#SBATCH -o populations-%j.out        # Standard output
#SBATCH -e populations-%j.err        # Standard error
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=END,FAIL

WORKDIR="/work/<USER>/thraupis_radseq"
STACKS_BIN="$HOME/software/stacks-2.68/bin"
OUT="$WORKDIR/datasets/set3"

cd $OUT

# Filter SNPs
$STACKS_BIN/populations \
-P $WORKDIR/4ref_map/stacks/ \
-O $OUT \
-M $OUT/popmap_set3.txt \
-p 3 \
-r 0.5 \
-R 0.75 \
--min-maf 0.05 \
--min-mac 3 \
--max-obs-het 0.7 \
--min-gt-depth 3 \
--write-single-snp \
--vcf \
-t 8
```

#### set3 summary: per-individual missing data (vcftools) and SNP statistics (bcftools)

```bash
# Interactive session on the cluster
srun -A <ALLOCATION> -t 1:00:00 -p single -N 1 -n 8 --pty bash
cd /work/<USER>/thraupis_radseq/datasets/set3
module load vcftools/0.1.16
# Missing data per individual, sorted from most to least missing (F_MISS = fraction missing)
vcftools --vcf set3.snps.vcf --missing-indv --out set3
sort -r -k 5 set3.imiss | column -t

INDV                                       N_DATA  N_GENOTYPES_FILTERED  N_MISS  F_MISS
glaucocolpa_IAvH17041_na.sorted            5664    0                     987     0.174258
chilensis_MZUSP94299_na.sorted             5664    0                     920     0.162429
glaucocolpa_IAvH17042_na.sorted            5664    0                     870     0.153602
ornata_MZUSP91644_na.sorted                5664    0                     521     0.0919845
palmarum_MZUSP81818_na.sorted              5664    0                     516     0.0911017
palmarum_MZUSP91049_na.sorted              5664    0                     511     0.0902189
abbas_UWBM70095_na.sorted                  5664    0                     466     0.082274
episcopus_LSUMZ29040_centroamerica.sorted  5664    0                     386     0.0681497
cyanoptera_MZUSP92226_na.sorted            5664    0                     373     0.0658545
episcopus_LSUMZ67065_pacifico.sorted       5664    0                     358     0.0632062
cyanoptera_PUCRS5577_na_b.sorted           5664    0                     355     0.0626766
ornata_MZUSP101542_na.sorted               5664    0                     296     0.0522599
sayaca_MZUSP101783_cerrado.sorted          5664    0                     262     0.0462571
sayaca_KU90310_chaco.sorted                5664    0                     262     0.0462571
episcopus_ICN39336_llanos.sorted           5664    0                     191     0.0337218


# SNP statistics
conda activate genomics_env   # conda environment with bcftools
bcftools --version            # bcftools 1.24
bcftools stats set3.snps.vcf > stats_set3.txt
cat stats_set3.txt

# Summary (full report in stats_setN.txt; only the key lines are shown):
SN      0       number of samples:      15
SN      0       number of records:      5664
SN      0       number of SNPs: 5664
SN      0       number of multiallelic sites:   0
# TSTV  [2]id   [3]ts   [4]tv   [5]ts/tv        [6]ts (1st ALT) [7]tv (1st ALT) [8]ts/tv (1st ALT)
TSTV    0       4059    1605    2.53    4059    1605    2.53
```

### 6.4 Dataset 4 (set4): cis-Andean *T. episcopus* and *T. sayaca*

Used for: HZAR cline analyses (`--hzar` writes the HZAR input file).

*T. sayaca* and cis-Andean *T. episcopus*. In `popmap_set4.txt` each population is a numbered sampling point along the transect. Same filters as set1.

```bash
#!/bin/bash
#SBATCH -A <ALLOCATION>
#SBATCH -N 1
#SBATCH -n 16
#SBATCH -t 01:00:00
#SBATCH -p single
#SBATCH --job-name=populations_set4
#SBATCH -o slurm-%x-%j.out
#SBATCH -e slurm-%x-%j.err
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=END,FAIL

WORKDIR="/work/<USER>/thraupis_radseq"
STACKS_BIN="$HOME/software/stacks-2.68/bin"
INPUT="$WORKDIR/4ref_map/stacks"
OUT="$WORKDIR/datasets/set4"

cd $OUT

date   # record start time

$STACKS_BIN/populations \
  -P $INPUT \
  -O $OUT \
  -M $OUT/popmap_set4.txt \
  -p 3 \
  -r 0.75 \
  -R 0.75 \
  --min-maf 0.05 \
  --max-obs-het 0.6 \
  --min-gt-depth 5 \
  --write-single-snp \
  --vcf \
  --hzar \
  --hwe \
  -t 16

date   # record end time
```

#### set4 summary: per-individual missing data (vcftools) and SNP statistics (bcftools)

```bash
# Interactive session on the cluster
srun -A <ALLOCATION> -t 1:00:00 -p single -N 1 -n 8 --pty bash
cd /work/<USER>/thraupis_radseq/datasets/set4
module load vcftools/0.1.16
# Missing data per individual, sorted from most to least missing (F_MISS = fraction missing)
vcftools --vcf set4.snps.vcf --missing-indv --out set4
sort -r -k 5 set4.imiss | column -t

INDV                                    N_DATA  N_GENOTYPES_FILTERED  N_MISS  F_MISS
sayaca_MZUSP83392_cerrado.sorted        3450    0                     443     0.128406
sayaca_MZUSP98620_cerrado.sorted        3450    0                     380     0.110145
hybrid_MZUSP98621_chaco.sorted          3450    0                     380     0.110145
sayaca_MZUSP90262_cerrado.sorted        3450    0                     374     0.108406
sayaca_MZUSP90261_cerrado.sorted        3450    0                     374     0.108406
episcopus_LSUMZ45869_amazonas.sorted    3450    0                     362     0.104928
episcopus_MZUSP100216_amazonas.sorted   3450    0                     347     0.10058
episcopus_MZUSP100215_amazonas.sorted   3450    0                     347     0.10058
sayaca_MZUSP83391_cerrado_b.sorted      3450    0                     344     0.0997101
hybrid_MZUSP101479_amazonas.sorted      3450    0                     321     0.0930435
sayaca_LSUMZ14874_chaco.sorted          3450    0                     320     0.0927536
sayaca_KU90310_chaco.sorted             3450    0                     314     0.0910145
sayaca_MZUSP101783_cerrado.sorted       3450    0                     298     0.0863768
sayaca_MZUSP91832_mataatlantica.sorted  3450    0                     289     0.0837681
episcopus_MZUSP93478_amazonas.sorted    3450    0                     274     0.0794203
hybrid_MZUSP90269_cerrado.sorted        3450    0                     266     0.0771014
hybrid_MZUSP107246_amazonas.sorted      3450    0                     266     0.0771014
hybrid_MZUSPUFG4362_cerrado.sorted      3450    0                     263     0.0762319
sayaca_MZUSP91727_mataatlantica.sorted  3450    0                     260     0.0753623
episcopus_MSB34296_amazonas.sorted      3450    0                     253     0.0733333
episcopus_MSB34276_amazonas.sorted      3450    0                     253     0.0733333
episcopus_LSUMZ9620_amazonas.sorted     3450    0                     253     0.0733333
episcopus_MPEGT2917_amazonas.sorted     3450    0                     251     0.0727536
sayaca_MZUSP85893_mataatlantica.sorted  3450    0                     244     0.0707246
sayaca_UWBM70188_chaco.sorted           3450    0                     241     0.0698551
sayaca_MZUSP88702_cerrado.sorted        3450    0                     240     0.0695652
episcopus_LSUMZ7270_amazonas.sorted     3450    0                     237     0.0686957
sayaca_LSUMZ31420_chaco.sorted          3450    0                     228     0.066087
hybrid_MPEGT11969_amazonas.sorted       3450    0                     219     0.0634783
episcopus_LSUMZ42467_amazonas.sorted    3450    0                     216     0.0626087
sayaca_UWBM70145_chaco.sorted           3450    0                     215     0.0623188
sayaca_MZUSP81048_mataatlantica.sorted  3450    0                     215     0.0623188
episcopus_LSUMZB89602_amazonas.sorted   3450    0                     212     0.0614493
episcopus_MPEGT6170_amazonas.sorted     3450    0                     209     0.0605797
hybrid_MSB27433_amazonas.sorted         3450    0                     206     0.0597101
episcopus_ICN39244_llanos.sorted        3450    0                     197     0.0571014
episcopus_MPEGT3943_amazonas.sorted     3450    0                     196     0.0568116
episcopus_IAvH8237_llanos.sorted        3450    0                     189     0.0547826
episcopus_KU94943_amazonas.sorted       3450    0                     183     0.0530435
hybrid_MSB36846_amazonas.sorted         3450    0                     172     0.0498551
episcopus_KU94901_amazonas.sorted       3450    0                     169     0.0489855
episcopus_IAvH5545_llanos.sorted        3450    0                     169     0.0489855
sayaca_UWBM77256_chaco.sorted           3450    0                     161     0.0466667
sayaca_MZUSP91826_mataatlantica.sorted  3450    0                     153     0.0443478
sayaca_MPEGT15286_cerrado.sorted        3450    0                     152     0.044058
episcopus_MZUSP96537_amazonas.sorted    3450    0                     152     0.044058
episcopus_ICN39247_amazonas.sorted      3450    0                     138     0.04
sayaca_MZUSP94729_cerrado.sorted        3450    0                     128     0.0371014
sayaca_MZUSP84475_cerrado.sorted        3450    0                     127     0.0368116
episcopus_MZUSP82463_amazonas.sorted    3450    0                     127     0.0368116
hybrid_KU115635_amazonas_b.sorted       3450    0                     126     0.0365217
episcopus_MZUSP95739_amazonas.sorted    3450    0                     121     0.0350725
episcopus_MPEGT16560_amazonas.sorted    3450    0                     120     0.0347826
sayaca_MZUSP80873_cerrado_b.sorted      3450    0                     114     0.0330435
episcopus_LSUMZB89936_amazonas.sorted   3450    0                     105     0.0304348
episcopus_ICN39336_llanos.sorted        3450    0                     100     0.0289855
episcopus_MPEGT17045_amazonas.sorted    3450    0                     87      0.0252174


# SNP statistics
conda activate genomics_env   # conda environment with bcftools
bcftools --version            # bcftools 1.24
bcftools stats set4.snps.vcf > stats_set4.txt
cat stats_set4.txt

# Summary (full report in stats_setN.txt; only the key lines are shown):
SN      0       number of samples:      57
SN      0       number of records:      3450
SN      0       number of SNPs: 3450
SN      0       number of multiallelic sites:   0
# TSTV  [2]id   [3]ts   [4]tv   [5]ts/tv        [6]ts (1st ALT) [7]tv (1st ALT) [8]ts/tv (1st ALT)
TSTV    0       2416    1034    2.34    2416    1034    2.34
```