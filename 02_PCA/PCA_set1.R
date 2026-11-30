########## PCA: Thraupis episcopus and T. sayaca ##########
# Input:  set1.snps.vcf (79 individuals, 3,238 SNPs; see 01_SNP_calling/ddRADseq_processing.md, section 6.1)
#         popmaps/popmap_set1_PCA.txt (two columns, no header: sample ID, population).
#         Same samples as popmap_set1.txt, but with the groups shown in the PCA figure
#         (cana, episcopus, hybrid, Mixed, quaesita, sayaca).
# Output: PCA.png (PC1 vs PC2)

# install.packages(c("vcfR", "adegenet", "ggplot2"))   # run once

library(vcfR)
library(adegenet)
library(ggplot2)

dir    <- "./"                              # folder with set1.snps.vcf; the figure is saved here too
popmap <- "../popmaps/popmap_set1_PCA.txt"  # path relative to this script's folder (02_PCA)

# Read SNPs and convert to a genlight object
vcf <- read.vcfR(paste0(dir, "set1.snps.vcf"))
gl  <- vcfR2genlight(vcf)

# Assign each individual to its population (matched by sample ID)
pop_info <- read.table(popmap,
                       header = FALSE, col.names = c("SampleID", "Population"))
pop(gl) <- as.factor(pop_info$Population[match(indNames(gl), pop_info$SampleID)])

# PCA (10 axes retained) and % variance explained by each axis
pca <- glPca(gl, nf = 10)
pca_var <- pca$eig / sum(pca$eig) * 100
pca_var

pca_df <- data.frame(PC1 = pca$scores[, 1], PC2 = pca$scores[, 2], Population = pop(gl))

# Colours, fills and shapes per population (must match the names in the popmap)
cols <- c(cana = "black", episcopus = "#1F5C8F", hybrid = "black",
          Mixed = "black", quaesita = "#D46128", sayaca = "#6CC1ED")
fills <- c(cana = "#EEE541", episcopus = "#1F5C8F", hybrid = "black",
           Mixed = "white", quaesita = "#D46128", sayaca = "#6CC1ED")
shapes <- c(cana = 23, episcopus = 21, hybrid = 24,
            Mixed = 25, quaesita = 8, sayaca = 22)

p <- ggplot(pca_df, aes(PC1, PC2, color = Population, fill = Population, shape = Population)) +
  geom_point(size = 10, stroke = 0.5) +
  scale_color_manual(values = cols) +
  scale_fill_manual(values = fills) +
  scale_shape_manual(values = shapes) +
  labs(x = paste0("PC1 (", round(pca_var[1], 1), "%)"),
       y = paste0("PC2 (", round(pca_var[2], 1), "%)")) +
  theme_minimal(base_family = "Arial") +
  theme(text = element_text(size = 30),
        axis.title = element_text(size = 30),
        axis.text = element_text(size = 30),
        legend.title = element_text(size = 30),
        legend.text = element_text(size = 30, face = "italic"),
        legend.key.size = unit(0.5, "cm"),
        legend.key.spacing.y = unit(0.5, "cm"),
        panel.grid.major = element_line(color = "gray85", linewidth = 0.5),
        axis.line = element_line(color = "gray70", linewidth = 1),
        axis.ticks = element_line(color = "gray70", linewidth = 1))
p   # preview
ggsave(paste0(dir, "PCA.png"), p, width = 20, height = 10, dpi = 100)   # 2000 x 1000 px
