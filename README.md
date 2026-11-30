# *Thraupis* hybrid zones: ddRADseq analyses

Code used to process ddRADseq data and analyse two hybrid zones in *Thraupis* tanagers:

1. ***T. episcopus* × *T. sayaca*** (cis-Andean)
2. **Within *T. episcopus***: subspecies *episcopus* (cis-Andean) × *cana* (trans-Andean)

## Repository structure

Folders are numbered in the order the analyses were run.

```
01_SNP_calling/       ddRADseq_processing.md   raw reads -> Stacks -> SNP datasets set1-set4
02_PCA/               PCA_set1.R
03_PopCluster/        PopCluster_steps.md      cluster steps (rename, VCF -> .ped, run)
                      PopCluster_plots.R       ancestry bar plots (R)
                      rename_set1.txt, rename_set2.txt
04_TriangulaR/        TriangulaR_set1_set2.R
05_Phylogeny_SNAPP/   vcf2nexus_set3.sh        VCF -> NEXUS
                      SNAPP_set3.xml           BEAST 2 / SNAPP input
06_HZAR/              (to be added)
popmaps/              population maps used by Stacks and the R scripts
```

## Workflow

| Step | Files | Dataset |
|---|---|---|
| 1. Demultiplexing, alignment to the *Diglossa brunneiventris* genome, Stacks SNP calling, SNP filtering | [`01_SNP_calling/ddRADseq_processing.md`](01_SNP_calling/ddRADseq_processing.md) | produces set1–set4 |
| 2. PCA | [`02_PCA/PCA_set1.R`](02_PCA/PCA_set1.R) | set1 |
| 3. PopCluster (ancestry): cluster steps, then plots in R; one run per dataset | [`03_PopCluster/PopCluster_steps.md`](03_PopCluster/PopCluster_steps.md), [`03_PopCluster/PopCluster_plots.R`](03_PopCluster/PopCluster_plots.R) | set1, set2 |
| 4. TriangulaR (hybrid index vs. interclass heterozygosity) | [`04_TriangulaR/TriangulaR_set1_set2.R`](04_TriangulaR/TriangulaR_set1_set2.R) | set1, set2 |
| 5. Phylogeny (SNAPP species tree) | [`05_Phylogeny_SNAPP/vcf2nexus_set3.sh`](05_Phylogeny_SNAPP/vcf2nexus_set3.sh), [`05_Phylogeny_SNAPP/SNAPP_set3.xml`](05_Phylogeny_SNAPP/SNAPP_set3.xml) | set3 |
| 6. HZAR clines | *to be added* | set4 |

## SNP datasets

All datasets come from the same Stacks 2.68 catalog and were filtered with `populations` (one SNP per locus). The output `populations.snps.vcf` was renamed `setN.snps.vcf`.

| VCF | Samples | Individuals | SNPs |
|---|---|---|---|
| `set1.snps.vcf` | *T. episcopus* + *T. sayaca* (incl. putative hybrids) | 79 | 3,238 |
| `set2.snps.vcf` | *T. episcopus* only (≥0.95 *episcopus* ancestry in set1 PopCluster, K = 2) | 48 | 3,152 |
| `set3.snps.vcf` | All *Thraupis* species (~2 individuals each) + *Tangara chilensis* (outgroup) | 15 | 5,664 |
| `set4.snps.vcf` | cis-Andean *T. episcopus* + *T. sayaca*, grouped by sampling locality | 57 | 3,450 |

Filter settings for each dataset are in `01_SNP_calling/ddRADseq_processing.md`, section 6.

## Population maps (`popmaps/`)

Tab-separated files mapping each sample to a population, used by Stacks `populations` and the R scripts.

| File | Used by | Populations (column 2) |
|---|---|---|
| `popmap_set1.txt` | Stacks, set1 | episcopus, hybrid, sayaca |
| `popmap_set2.txt` | Stacks, set2 | cana, coelestis, episcopus, quaesita |
| `popmap_set3.txt` | Stacks, set3 | one population per species (abbas, chilensis, cyanoptera, episcopus, glaucocolpa, ornata, palmarum, sayaca) |
| `popmap_set4.txt` | Stacks, set4 | numeric sampling-locality codes |
| `popmap_set1_PCA.txt` | PCA (set1) | cana, episcopus, hybrid, Mixed, quaesita, sayaca |
| `popmap_set1_TriangulaR.txt` | TriangulaR (set1, 64 cis-Andean ind.; short names) | episcopus, hybrid, sayaca |
| `popmap_set2_TriangulaR.txt` | TriangulaR (set2; short names) | cana, episcopus, Mixed, quaesita |

## Sample names

Samples are named `species_catalognumber_region.sorted` (e.g. `episcopus_LSUMZ29040_centroamerica.sorted`). PopCluster requires names of 20 characters or fewer, so the names were shortened with `03_PopCluster/rename_set1.txt` and `03_PopCluster/rename_set2.txt`.

## Running the code

- Cluster scripts (SLURM/PBS) contain placeholders: `<USER>`, `<ALLOCATION>`, `<EMAIL>`, `<HPC_HOST>`. Replace them before submitting.
- R scripts are meant to be run from their own folder: VCF/CSV inputs are read from the working directory and popmaps from `../popmaps/`. Edit the paths at the top of each script if your files are elsewhere.
- VCF files are not included in this repository.

## Software

Stacks 2.68, BWA, SAMtools 1.9, BCFtools 1.24, VCFtools 0.1.16, PLINK 2, PopCluster (Linux, 15/07/2025 release), vcf2phylip, BEAST 2 + SNAPP, R (vcfR, adegenet, ggplot2, tidyr, triangulaR, ggrepel).

## License

MIT (see [`LICENSE`](LICENSE)).
