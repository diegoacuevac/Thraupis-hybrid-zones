########## PopCluster ancestry bar plots ##########
# Companion to PopCluster_steps.md (cluster steps). Run this locally after
# PopCluster has finished for set1 and set2.
# Input: PopCluster ancestry proportions (best replicate for each K), exported as CSV
#        with one row per individual and one column per cluster.
#   - set1 (set1.snps.vcf, T. episcopus + T. sayaca, 79 ind.): K = 2, 3, 4
#   - set2 (set2.snps.vcf, T. episcopus only, 48 ind.):        K = 3
# Notes:
#   - Cluster names are assigned by column position. PopCluster labels clusters
#     arbitrarily, so check the order against each CSV before plotting.
#   - Dashed vertical lines mark group boundaries (x = last individual of a group + 0.5).
#   - Legend labels are left blank on purpose; they were added when editing the figure.

library(ggplot2)
library(tidyr)

dir <- "./"   # folder with the PopCluster CSV files; figures are saved here too

# ---- set1, K = 2 ----
df <- read.csv(file.path(dir, "PopCluster_k2_r1.csv"), stringsAsFactors = FALSE)
df <- df[, 1:3]   # individual + one column per cluster
colnames(df) <- c("individual", "T. episcopus", "T. sayaca")
df$individual <- factor(df$individual, levels = unique(df$individual))  # keep input order
df_long <- pivot_longer(df, -individual, names_to = "Cluster", values_to = "Proportion")

p <- ggplot(df_long, aes(individual, Proportion, fill = Cluster)) +
  geom_col(width = 1) +
  scale_fill_manual(values = c("T. episcopus" = "#005b8e",
                               "T. sayaca"    = "#5ec5ff")) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x  = element_blank(),
        axis.text.y  = element_text(size = 30, margin = margin(r = 0), color = "gray20"),
        axis.title   = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth = 0.4),
        panel.grid   = element_blank(),
        legend.title = element_blank(),
        #legend.text  = element_text(size = 30, color = "gray10", face = "italic"),
        legend.text = element_blank(),
        legend.key.size = unit(1, "cm"),
        plot.margin  = margin(10, 10, 10, 15)) +
  # group boundaries after individuals 48 and 56 (row order of the CSV)
  annotate("segment", x = 48.5, xend = 48.5, y = 0, yend = 1,
           linetype = "longdash", linewidth = 1, color = "black") +
  annotate("segment", x = 56.5, xend = 56.5, y = 0, yend = 1,
           linetype = "longdash", linewidth = 1, color = "black")
p   # preview
ggsave(file.path(dir, "PopCluster_k2.png"), p, width = 17, height = 5, dpi = 100)   # 1700 x 500 px


# ---- set1, K = 3 ----
df <- read.csv(file.path(dir, "PopCluster_k3_r1.csv"), stringsAsFactors = FALSE)
df <- df[, 1:4]
colnames(df) <- c("individual", "T. e. cana", "T. e. episcopus", "T. sayaca")
df$individual <- factor(df$individual, levels = unique(df$individual))
df_long <- pivot_longer(df, -individual, names_to = "Cluster", values_to = "Proportion")

p <- ggplot(df_long, aes(individual, Proportion, fill = Cluster)) +
  geom_col(width = 1) +
  scale_fill_manual(values = c("T. e. cana"      = "#F0E442",
                               "T. e. episcopus" = "#005b8e",
                               "T. sayaca"       = "#5ec5ff")) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x  = element_blank(),
        axis.text.y  = element_text(size = 30, margin = margin(r = 0), color = "gray20"),
        axis.title   = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth = 0.4),
        panel.grid   = element_blank(),
        legend.title = element_blank(),
        #legend.text  = element_text(size = 30, color = "gray10", face = "italic"),
        legend.text = element_blank(),
        legend.key.size = unit(1, "cm"),
        plot.margin  = margin(10, 10, 10, 15)) +
  # group boundaries after individuals 48 and 56 (row order of the CSV)
  annotate("segment", x = 48.5, xend = 48.5, y = 0, yend = 1,
           linetype = "longdash", linewidth = 1, color = "black") +
  annotate("segment", x = 56.5, xend = 56.5, y = 0, yend = 1,
           linetype = "longdash", linewidth = 1, color = "black")
p
ggsave(file.path(dir, "PopCluster_k3.png"), p, width = 17, height = 5, dpi = 100)


# ---- set1, K = 4 ----
df <- read.csv(file.path(dir, "PopCluster_k4_r1.csv"), stringsAsFactors = FALSE)
df <- df[, 1:5]
colnames(df) <- c("individual", "T. e. cana", "T. e. episcopus", "T. e. coelestis", "T. sayaca")
df$individual <- factor(df$individual, levels = unique(df$individual))
df_long <- pivot_longer(df, -individual, names_to = "Cluster", values_to = "Proportion")

p <- ggplot(df_long, aes(individual, Proportion, fill = Cluster)) +
  geom_col(width = 1) +
  scale_fill_manual(values = c("T. e. cana"      = "#F0E442",
                               "T. e. episcopus" = "#005b8e",
                               "T. e. coelestis" = "#D55E00",
                               "T. sayaca"       = "#5ec5ff")) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x  = element_blank(),
        axis.text.y  = element_text(size = 30, margin = margin(r = 0), color = "gray20"),
        axis.title   = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth = 0.4),
        panel.grid   = element_blank(),
        legend.title = element_blank(),
        #legend.text  = element_text(size = 30, color = "gray10", face = "italic"),
        legend.text = element_blank(),
        legend.key.size = unit(1, "cm"),
        plot.margin  = margin(10, 10, 10, 15)) +
  # group boundaries after individuals 48 and 56 (row order of the CSV)
  annotate("segment", x = 48.5, xend = 48.5, y = 0, yend = 1,
           linetype = "longdash", linewidth = 1, color = "black") +
  annotate("segment", x = 56.5, xend = 56.5, y = 0, yend = 1,
           linetype = "longdash", linewidth = 1, color = "black")

p
ggsave(file.path(dir, "PopCluster_k4.png"), p, width = 17, height = 5, dpi = 100)


# ---- set2, K = 3 (T. episcopus only: quaesita / cana / episcopus) ----
# The CSV comes from the PopCluster run on set2
df <- read.csv(file.path(dir, "PopCluster2026Nov_epis-saya.csv"),
               stringsAsFactors = FALSE)
df <- df[, 1:4]
colnames(df) <- c("individual", "T. e. quaesita", "T. e. cana", "T. e. episcopus")
df$individual <- factor(df$individual, levels = unique(df$individual))
df_long <- pivot_longer(df, -individual, names_to = "Cluster", values_to = "Proportion")

p <- ggplot(df_long, aes(individual, Proportion, fill = Cluster)) +
  geom_col(width = 1) +
  scale_fill_manual(values = c("T. e. quaesita"  = "#D55E00",
                               "T. e. cana"      = "#F0E442",
                               "T. e. episcopus" = "#005b8e")) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x  = element_blank(),
        axis.text.y  = element_text(size = 30, margin = margin(r = 0), color = "gray20"),
        axis.title   = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth = 0.4),
        panel.grid   = element_blank(),
        legend.title = element_blank(),
        #legend.text  = element_text(size = 30, color = "gray10", face = "italic"),
        legend.text = element_blank(),
        legend.key.size = unit(1, "cm"),
        plot.margin  = margin(10, 10, 10, 15))+
  # group boundaries after individuals 11 and 15
  annotate("segment", x = 11.5, xend = 11.5, y = 0, yend = 1,
           linetype = "longdash", linewidth = 1, color = "black") +
  annotate("segment", x = 15.5, xend = 15.5, y = 0, yend = 1,
           linetype = "longdash", linewidth = 1, color = "black")
p
ggsave(file.path(dir, "episcopus-PopCluster-k3.png"), p, width = 17, height = 5, dpi = 100)
