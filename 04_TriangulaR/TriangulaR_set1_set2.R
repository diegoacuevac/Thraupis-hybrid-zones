########## TriangulaR: hybrid index vs. interclass heterozygosity ##########
# Two hybrid zones:
#   1. T. episcopus x T. sayaca      -> set1.renamed.snps.vcf + popmaps/popmap_set1_TriangulaR.txt (64 ind.)
#   2. T. e. cana x T. e. episcopus  -> set2.renamed.snps.vcf + popmaps/popmap_set2_TriangulaR.txt (48 ind.)
#      (trans-Andean cana/quaesita vs. cis-Andean episcopus)
# The VCFs are the renamed ones made in the PopCluster step (03_PopCluster/PopCluster_steps.md,
# sections 2.1 and 3.1), so sample IDs are the short names (e.g. epis_COP356).
# Popmaps: two tab-separated columns, no header (sample ID, population).
# Only SNPs with an allele-frequency difference >= 0.9 between the two parental
# populations (p1, p2) are used to compute the hybrid index and heterozygosity.

# Set working directory to the folder with the VCFs; figures are saved here.
# Popmaps are read from ../popmaps/ (relative to this script's folder, 04_TriangulaR)
setwd("./")
list.files()

# install.packages("devtools")
# devtools::install_github("omys-omics/triangulaR")   # install TriangulaR (run once)
library(triangulaR)
library(vcfR)
library(ggplot2)
library(ggrepel)   # only needed for the optional point labels

########## 1. T. episcopus x T. sayaca (set1) ##########

data <- read.vcfR("set1.renamed.snps.vcf") # Read VCF file with the SNPs (short sample names)
colnames(data@gt)                  # check sample names match the popmap
popmap <- read.table("../popmaps/popmap_set1_TriangulaR.txt", header = FALSE) # Read popmap file
colnames(popmap) <- c("id", "pop") # Set column names

# Keep SNPs with allele-frequency difference >= 0.9 between parental populations
test.triangular <- alleleFreqDiff(vcfR = data,
                                  pm = popmap,
                                  p1 = "episcopus",
                                  p2 = "sayaca",
                                  difference = 0.9)

# Hybrid index and interclass heterozygosity per individual
hib.het <- hybridIndex(vcfR = test.triangular,
                       pm = popmap,
                       p1 = "episcopus",
                       p2 = "sayaca")

# Shapes and colours follow the alphabetical order of populations: episcopus, hybrid, sayaca
formas <- c(16, 17, 15)
colores <- c("#005b8e", "black", "#5ec5ff")

# Plot
png("epis-saya_triangular.png", width = 1000, height = 1000, res = 100)
triangle.plot(hib.het) +
  #geom_text_repel(aes(label = id)) + #Add labels to points
  geom_point(aes(shape = pop, color = pop), size = 8) +
  scale_shape_manual(values = formas) +
  scale_color_manual(values = colores) +
  theme(legend.position = "none",
        axis.title = element_text(size = 30, family = "Arial"), # Increases axis titles
        axis.text = element_text(size = 30)                     # Increases axis numbers
        )
dev.off()

########## 2. T. e. cana (quaesita) x T. e. episcopus (set2) ##########

data <- read.vcfR("set2.renamed.snps.vcf") # Read VCF file with the SNPs (short sample names)

popmap <- read.table("../popmaps/popmap_set2_TriangulaR.txt", header = FALSE) # Read popmap file
colnames(popmap) <- c("id", "pop") # Set column names

# Parental populations: quaesita (trans-Andean) and episcopus (cis-Andean)
test.triangular <- alleleFreqDiff(vcfR = data,
                                  pm = popmap,
                                  p1 = "quaesita",
                                  p2 = "episcopus",
                                  difference = 0.9)

hib.het <- hybridIndex(vcfR = test.triangular,
                       pm = popmap,
                       p1 = "quaesita",
                       p2 = "episcopus")

# Shapes and colours follow the alphabetical order of the populations in popmap_set2_TriangulaR.txt (cana, episcopus, Mixed, quaesita)
formas <- c(18, 16, 25, 8)
colores <- c("#F0E442", "#005b8e", "black", "#D55E00")

# Plot
png("cana-epis_triangular.png", width = 1000, height = 1000, res = 100)
triangle.plot(hib.het) +
  #geom_text_repel(aes(label = id)) + #Add labels to points
  geom_point(aes(shape = pop, color = pop), fill = "white", size = 8) +
  scale_shape_manual(values = formas) +
  scale_color_manual(values = colores) +
  theme(legend.position = "none",
        axis.title = element_text(size = 30, family = "Arial"), # Increases axis titles
        axis.text = element_text(size = 30)                     # Increases axis numbers
  )
dev.off()
