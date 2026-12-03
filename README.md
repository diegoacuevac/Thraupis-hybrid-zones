# *Thraupis* hybrid zones: ddRADseq analyses

Code used to process ddRADseq data and analyse two hybrid zones in *Thraupis* tanagers:

1. ***T. episcopus* × *T. sayaca***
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
                      chilensis-thraupis1/, chilensis-thraupis2/
                                               SLURM scripts of the two SNAPP runs (start, resume) and run settings
                      densiTree_set3.R         DensiTree plot of the SNAPP posterior (R)
06_FEEMS/             feems260618.md           FEEMS steps (install, input files, run)
                      plot_feems.R             migration surface map (R)
                      feems100_20261130/       run scripts (VCF -> PLINK, FEEMS), sample coordinates,
                                               boundary polygon and results (nodes, edges, log)
07_HZAR/              transect_distances.R     transect and distance (km) of each sample (R)
                      transect_thraupis.csv    output of transect_distances.R; input of Hzar261202.R
                      Hzar261202.R             cline fitting with HZAR (R)
popmaps/              population maps used by Stacks and the R scripts
```

## Workflow

| Step | Files | Dataset |
|---|---|---|
| 1. Demultiplexing, alignment to the *Diglossa brunneiventris* genome, Stacks SNP calling, SNP filtering | [`01_SNP_calling/ddRADseq_processing.md`](01_SNP_calling/ddRADseq_processing.md) | produces set1–set4 |
| 2. PCA | [`02_PCA/PCA_set1.R`](02_PCA/PCA_set1.R) | set1 |
| 3. PopCluster (ancestry): cluster steps, then plots in R. K = 1–5 with 10 (set1) or 20 (set2) replicate runs per K; best K by DLK2 (3 for set1, 2 for set2); only the best run per K is plotted | [`03_PopCluster/PopCluster_steps.md`](03_PopCluster/PopCluster_steps.md), [`03_PopCluster/PopCluster_plots.R`](03_PopCluster/PopCluster_plots.R) | set1, set2 |
| 4. TriangulaR (hybrid index vs. interclass heterozygosity) | [`04_TriangulaR/TriangulaR_set1_set2.R`](04_TriangulaR/TriangulaR_set1_set2.R) | set1, set2 |
| 5. Phylogeny (SNAPP species tree): each individual is a separate tip; two runs of 75 million steps, 10% burn-in, 13,502 combined trees | [`05_Phylogeny_SNAPP/vcf2nexus_set3.sh`](05_Phylogeny_SNAPP/vcf2nexus_set3.sh), [`05_Phylogeny_SNAPP/SNAPP_set3.xml`](05_Phylogeny_SNAPP/SNAPP_set3.xml), [`05_Phylogeny_SNAPP/chilensis-thraupis1/`](05_Phylogeny_SNAPP/chilensis-thraupis1/), [`05_Phylogeny_SNAPP/chilensis-thraupis2/`](05_Phylogeny_SNAPP/chilensis-thraupis2/), [`05_Phylogeny_SNAPP/densiTree_set3.R`](05_Phylogeny_SNAPP/densiTree_set3.R) | set3 |
| 6. FEEMS (effective migration surface): 100 grid, λ = 0.2336 selected by cross-validation | [`06_FEEMS/feems260618.md`](06_FEEMS/feems260618.md), [`06_FEEMS/feems100_20261130/`](06_FEEMS/feems100_20261130/), [`06_FEEMS/plot_feems.R`](06_FEEMS/plot_feems.R) | set1 |
| 7. HZAR clines: diagnostic SNPs (allele frequency ≥ 0.9 at one end of the transect and ≤ 0.1 at the other; 216 loci), 15 models per locus, best model by AIC | [`07_HZAR/transect_distances.R`](07_HZAR/transect_distances.R), [`07_HZAR/transect_thraupis.csv`](07_HZAR/transect_thraupis.csv), [`07_HZAR/Hzar261202.R`](07_HZAR/Hzar261202.R) | set4 |

## SNP datasets

All datasets come from the same Stacks 2.68 catalog and were filtered with `populations` (one SNP per locus). The output `populations.snps.vcf` was renamed `setN.snps.vcf`.

| VCF | Samples | N samples | SNPs | Mean missing data ± SD (%) |
|---|---|---|---|---|
| `set1.snps.vcf` | *T. episcopus* and *T. sayaca* | 79 | 3,238 | 5.26 ± 2.83 |
| `set2.snps.vcf` | *T. episcopus* only (≥0.95 *T. episcopus* ancestry in the set1 PopCluster run, K = 2) | 48 | 3,152 | 5.53 ± 2.88 |
| `set3.snps.vcf` | All *Thraupis* species (2 individuals per species, except *T. abbas* ×1 and *T. episcopus* ×3) + outgroup *Tangara chilensis* | 15 | 5,664 | 8.56 ± 4.40 |
| `set4.snps.vcf` | *T. sayaca* and cis-Andean *T. episcopus*; populations are numbered sampling points along the transect | 57 | 3,450 | 6.66 ± 2.49 |

Missing data: mean and sample SD of the per-individual fraction of missing genotypes (`vcftools --missing-indv`).

Filter settings for each dataset are in `01_SNP_calling/ddRADseq_processing.md`, section 6.

## Population maps (`popmaps/`)

Tab-separated files mapping each sample to a population, used by Stacks `populations` and the R scripts.

| File | Used by | Description |
|---|---|---|
| `popmap_set1.txt` | Stacks, set1 | *T. episcopus* and *T. sayaca* |
| `popmap_set2.txt` | Stacks, set2 | Individuals with ≥0.95 *T. episcopus* ancestry in the set1 PopCluster run (K = 2) |
| `popmap_set3.txt` | Stacks, set3 | All *Thraupis* species (2 individuals per species, except *T. abbas* ×1 and *T. episcopus* ×3) + outgroup *Tangara chilensis*; one population per species |
| `popmap_set4.txt` | Stacks, set4 | *T. sayaca* and cis-Andean *T. episcopus*; numbers are the population (sampling point) along the transect |
| `popmap_set1_PCA.txt` | PCA (set1) | cana, episcopus, hybrid, Mixed, quaesita, sayaca |
| `popmap_set1_TriangulaR.txt` | TriangulaR (set1, 79 ind.; short names) | episcopus, hybrid, sayaca |
| `popmap_set2_TriangulaR.txt` | TriangulaR (set2; short names) | cana, episcopus, Mixed, quaesita |

## Sample names

Samples are named `species_catalognumber_region.sorted` (e.g. `episcopus_LSUMZ29040_centroamerica.sorted`). PopCluster requires names of 20 characters or fewer, so the names were shortened with `03_PopCluster/rename_set1.txt` and `03_PopCluster/rename_set2.txt`.

## Running the code

- Cluster scripts (SLURM/PBS) contain placeholders: `<USER>`, `<ALLOCATION>`, `<EMAIL>`, `<HPC_HOST>`. Replace them before submitting.
- R scripts are meant to be run from their own folder: VCF/CSV inputs are read from the working directory and popmaps from `../popmaps/`. Edit the paths at the top of each script if your files are elsewhere.
- The SNAPP scripts call `chilensis-thraupis.xml`, which is identical to `SNAPP_set3.xml`. SNAPP logs and tree files are not included in this repository.
- FEEMS PLINK files, grid files (available from the FEEMS repository), the WorldClim elevation raster (downloaded by `plot_feems.R`) and figures are not included in this repository.
- VCF files, `set4.hzar.csv` (Stacks output used by HZAR) and `epis-saya.csv` (sample coordinates; the same columns are in `transect_thraupis.csv`) are not included in this repository.

## Software

Stacks 2.68, BWA, SAMtools 1.9, BCFtools 1.24, VCFtools 0.1.16, PLINK 1.9 (FEEMS) and PLINK 2 (PopCluster), PopCluster (Linux, 15/07/2025 release), vcf2phylip, BEAST 2.7.7 + SNAPP 1.6.1, Python (feems 2.0, scikit-learn, pandas-plink, cartopy), R (vcfR, adegenet, ggplot2, tidyr, triangulaR, ggrepel, ape, sf, rnaturalearth, patchwork, terra, geodata, geosphere, dplyr, hzar 0.2-5).

## License

MIT (see [`LICENSE`](LICENSE)).
