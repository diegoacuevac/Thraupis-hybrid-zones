########## HZAR clines for Thraupis RADseq data ##########
########## 18 May 2026 ##########
########## Diego Cueva ##########
########## Coded with help from Claude and Gemini ##########

# Geographic clines of diagnostic SNPs along the T. sayaca - T. episcopus transect
#
# Input:
#   set4.hzar.csv           Stacks `populations --hzar` output (01_SNP_calling, section 6.4)
#   transect_thraupis.csv   transect point (pto_tra) and distance in km (dist_tra) of each
#                           individual; made with transect_distances.R
# Output:
#   inputHzar_thraupis.csv  HZAR input with transect distances
#   Top_SNPs_0.9.csv        diagnostic SNPs
#   Hzar_median.png         cline plot
#   hzar20261202.RData      full workspace (results in hzar_results)
#
# Run sections 1-2 once; afterwards, load the packages and start from section 3.

# Folder with the input files; outputs are saved here
setwd("./")

# ── Install missing packages ─────────────────────────────────────────────────
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")
deps <- c("MCMCpack", "foreach", "coda", "doParallel") # HZAR dependencies
for (p in deps) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
# HZAR is archived on CRAN: install v0.2-5 from source
if (!requireNamespace("hzar", quietly = TRUE)) {
  install.packages("https://cran.r-project.org/src/contrib/Archive/hzar/hzar_0.2-5.tar.gz",
                   repos = NULL, type = "source")
}

library(dplyr)
library(hzar)
# MASS (loaded by hzar) masks dplyr::select; restore it
select <- dplyr::select
packageVersion("hzar")  # should show 0.2-5

########## 1. Build HZAR input (run once) ##########

# Stacks output (skip = 1 drops the comment line)
raw_thraupis <- read.csv("set4.hzar.csv", skip = 1, check.names = FALSE)

# Transect distance (km) of each individual
dist_thraupis <- read.csv("transect_thraupis.csv")

# Replace the Stacks distances (all 0) with transect distances, one row per transect point.
# Columns per SNP: allele frequencies (.A, .B) and number of alleles sampled (.N)
input_thraupis <- dist_thraupis %>%
  select(pto_tra, Distance = dist_tra) %>%
  distinct() %>%
  left_join(raw_thraupis %>% select(-Distance), by = c("pto_tra" = "Population")) %>%
  rename(Population = pto_tra) %>%
  select(Population, Distance, everything())

write.csv(input_thraupis, "inputHzar_thraupis.csv", row.names = FALSE)

########## 2. Select diagnostic SNPs (run once) ##########
# Diagnostic: frequency >= 0.9 at one end and <= 0.1 at the other (delta p >= 0.8)

# Parental populations: the 5 sites closest to each end of the transect
start_point <- input_thraupis %>% arrange(Distance) %>% head(5) %>% pull(Population) # Sayaca
end_point   <- input_thraupis %>% arrange(Distance) %>% tail(5) %>% pull(Population) # Episcopus

start_data <- input_thraupis[input_thraupis$Population %in% start_point, ]
end_data   <- input_thraupis[input_thraupis$Population %in% end_point, ]

# Locus names without the .A / .B / .N suffix
loci_names <- unique(gsub("\\..*", "", colnames(input_thraupis)[-(1:2)]))

# Allele A frequency in each parental group, weighted by sample size (N)
diagnostic <- data.frame(locus = loci_names, start_freq = NA, end_freq = NA)

for (i in seq_along(loci_names)) {
  col_a <- paste0(loci_names[i], ".A")
  col_n <- paste0(loci_names[i], ".N")
  
  diagnostic$start_freq[i] <- sum(start_data[[col_a]] * start_data[[col_n]], na.rm = TRUE) /
    sum(start_data[[col_n]], na.rm = TRUE)
  diagnostic$end_freq[i]   <- sum(end_data[[col_a]] * end_data[[col_n]], na.rm = TRUE) /
    sum(end_data[[col_n]], na.rm = TRUE)
}

hi <- 0.9   # nearly fixed at one end
lo <- 0.1   # nearly absent at the other end

top_snps <- diagnostic %>%
  filter(!is.na(start_freq), !is.na(end_freq)) %>%
  mutate(delta_p = abs(start_freq - end_freq)) %>%
  filter((start_freq >= hi & end_freq <= lo) | (start_freq <= lo & end_freq >= hi)) %>%
  arrange(desc(delta_p))

nrow(top_snps)
write.csv(top_snps, "Top_SNPs_0.9.csv", row.names = FALSE)

########## 3. Load data and start from here ##########
########## 24 May 2026 ##########

input_thraupis <- read.csv("inputHzar_thraupis.csv")
colnames(input_thraupis) <- gsub("^X", "", colnames(input_thraupis)) # remove the 'X' added by read.csv

top_snps_0.9 <- read.csv("Top_SNPs_0.9.csv")

# Diagnostic loci from section 2
best_loci <- top_snps_0.9$locus
length(best_loci)   # 216 loci

# ── Polarize alleles ─────────────────────────────────────────────────────────
# Flip loci so that allele A goes from ~0 (Sayaca) to ~1 (Episcopus) and all clines
# have the same direction. Only .A is flipped because .B is not used in HZAR.
start_point <- input_thraupis %>% arrange(Distance) %>% head(5) %>% pull(Population)
start_rows  <- input_thraupis$Population %in% start_point

for (loc in best_loci) {
  a <- paste0(loc, ".A")
  n <- paste0(loc, ".N")
  f <- sum(input_thraupis[start_rows, a] * input_thraupis[start_rows, n], na.rm = TRUE) /
    sum(input_thraupis[start_rows, n], na.rm = TRUE)
  if (f > 0.5) input_thraupis[[a]] <- 1 - input_thraupis[[a]]
}

# Optional check: every column should start near 0
# input_thraupis[order(input_thraupis$Distance), paste0(best_loci, ".A")]

########## 4. Run HZAR ##########

# 15 models = 3 scaling x 5 tails
#   scaling: frequencies at the cline ends are 0 and 1 (none), observed min and max (fixed)
#            or estimated (free)
#   tails:   no tails (none), one tail (left, right), equal tails (mirror) or independent tails (both)
model_grid <- expand.grid(scaling = c("none", "fixed", "free"),
                          tails   = c("none", "left", "right", "mirror", "both"),
                          stringsAsFactors = FALSE)

hzar_results <- data.frame()  # best model and parameters of each locus
data_groups  <- list()        # best-fit HZAR object of each locus

for (locus_id in best_loci) {
  
  cat("\n── Locus:", locus_id, "──\n")
  
  col_a <- paste0(locus_id, ".A")
  col_n <- paste0(locus_id, ".N")
  
  # Exclude sites without data (N = 0)
  p_obs <- ifelse(input_thraupis[[col_n]] == 0, NA, input_thraupis[[col_a]])
  valid <- !is.na(p_obs)
  
  if (sum(valid) < 5) { cat("SKIPPED — insufficient data\n"); next }
  
  dist_v <- input_thraupis$Distance[valid]
  
  locus_obj <- tryCatch(
    hzar.doMolecularData1DPops(distance = dist_v,
                               pObs     = p_obs[valid],
                               nEff     = input_thraupis[[col_n]][valid],
                               siteID   = as.character(input_thraupis$Population[valid])),
    error = function(e) { cat("ERROR creating object:", e$message, "\n"); NULL }
  )
  if (is.null(locus_obj)) next
  
  # ── Fit all 15 models ──────────────────────────────────────────────────────
  model_results <- list()
  
  for (m in seq_len(nrow(model_grid))) {
    sc  <- model_grid$scaling[m]
    tl  <- model_grid$tails[m]
    mid <- paste0("scaling=", sc, " tails=", tl)
    cat("  Fitting:", mid, "... ")
    
    fit <- tryCatch({
      cline_model <- hzar.makeCline1DFreq(locus_obj, scaling = sc, tails = tl)
      # Limit the center to the sampled transect (+/- 1 km) and the width to its length
      cline_model <- hzar.model.addBoxReq(cline_model, min(dist_v) - 1, max(dist_v) + 1)
      fit_request <- hzar.first.fitRequest.old.ML(model = cline_model, obsData = locus_obj,
                                             verbose = FALSE)
      fit_request$mcmcParam$chainLength <- 50000
      fit_request$mcmcParam$burnin      <- 10000
      hzar.doFit(fit_request)
    }, error = function(e) { cat("ERROR:", e$message, "\n"); NULL })
    
    if (is.null(fit)) next
    
    dg  <- hzar.fit2DataGroup(fit)
    # AIC = -2 logL + 2k (k = number of free parameters)
    aic <- -2 * dg$ML.cline$logLike + 2 * ncol(dg$ML.cline$param.free)
    cat("AIC =", round(aic, 2), "\n")
    
    model_results[[mid]] <- list(data_group = dg, AIC = aic)
  }
  
  if (length(model_results) == 0) { cat("No models fitted\n"); next }
  
  # ── Best model by AIC ──────────────────────────────────────────────────────
  best_name  <- names(which.min(sapply(model_results, `[[`, "AIC")))
  data_group <- model_results[[best_name]]$data_group
  
  # 2-log-likelihood support limits (similar to a 95% CI)
  params <- hzar.getLLCutParam(data_group, c("center", "width"))
  
  data_groups[[locus_id]] <- data_group
  
  hzar_results <- rbind(hzar_results,
                        data.frame(locus      = locus_id,
                                   best_model = best_name,
                                   AIC        = model_results[[best_name]]$AIC,
                                   center     = data_group$ML.cline$param.free$center,
                                   width      = data_group$ML.cline$param.free$width,
                                   center_low = params$center2LLLow,
                                   center_hi  = params$center2LLHigh,
                                   width_low  = params$width2LLLow,
                                   width_hi   = params$width2LLHigh))
}

########## 5. Plot ##########
png("Hzar_median.png", width = 3200, height = 1800, res = 300)

# Empty plot
plot(0, type = "n",
     xlim = range(input_thraupis$Distance), ylim = c(0, 1),
     xlab = "Distance (km)", ylab = "Allele frequency",
     main = paste("HZAR clines — Top", length(data_groups), "SNPs"))

# Medians across loci
avg_center <- median(hzar_results$center)
avg_width  <- median(hzar_results$width)

# Cyan band: median upper limit of the width
rect(xleft   = (avg_center - median(hzar_results$width_hi) / 2),
     xright  = (avg_center + median(hzar_results$width_hi) / 2),
     ybottom = par("usr")[3], ytop = par("usr")[4],
     col = adjustcolor("cyan3", alpha.f = 0.2), border = NA)

# Red band: median support limits of the center
rect(xleft   = median(hzar_results$center_low),
     xright  = median(hzar_results$center_hi),
     ybottom = par("usr")[3], ytop = par("usr")[4],
     col = adjustcolor("brown1", alpha.f = 0.2), border = NA)

# Best-fit cline of each locus
for (locus_id in names(data_groups)) {
  hzar.plot.cline(data_groups[[locus_id]]$ML.cline, lwd = 0.2, add = TRUE)
}

abline(v = avg_center, col = "brown1", lty = 1, lwd = 2)                 # median center
abline(v = avg_center - avg_width / 2, col = "cyan3", lty = 2, lwd = 2)       # median width
abline(v = avg_center + avg_width / 2, col = "cyan3", lty = 2, lwd = 2)
dev.off()

# Save the workspace
save.image(file = "hzar20261202.RData")