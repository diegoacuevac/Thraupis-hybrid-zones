##### DensiTree of SNAPP posterior #####
##### Diego Cueva #####
##### 28 Nov 2026 #####
# Input:  out.combined10k.trees - 13,502 posterior trees from two SNAPP runs of SNAPP_set3.xml
#         (BEAST 2.7.7, SNAPP 1.6.1). Each run was cut at 75 million steps; 10% burn-in was
#         removed and trees were resampled every 10,000 steps in LogCombiner (6,751 per run).
# Output: thraupis_NoOutGroup.trees (outgroup removed), densitree_thraupis.png/.tif

# Package (install once if needed: install.packages("ape"))
library(ape)

setwd("./")   # folder with out.combined10k.trees; outputs are written here

# 1. Read trees ---------------------------------------------------------------
# read.nexus() applies the Translate block and drops the BEAST [&theta=...]
# annotations. Burn-in (10% per run) was already removed in LogCombiner.
trees <- read.nexus("out.combined10k.trees")

# 2. Prune the outgroup -------------------------------------------------------
trees <- lapply(trees, drop.tip, tip = "chilensis_MZUSP94299_na")
class(trees) <- "multiPhylo"
write.nexus(trees, file = "thraupis_NoOutGroup.trees")

# 3. Topologies and their posterior frequencies -------------------------------
uniq <- unique(trees, use.edge.length = FALSE)        # unique rooted topologies
topo <- attr(uniq, "old.index")                       # topology ID of each tree
freq <- sort(table(topo), decreasing = TRUE)
pp   <- setNames(as.numeric(freq) / length(trees), names(freq))
print(round(100 * pp, 1))                             # % of posterior per topology

n_col      <- 3                                       # topologies with their own colour
top_ids    <- names(pp)[seq_len(n_col)]
group_cols <- c("gray50",            # 1st (most frequent) topology
                "lightgoldenrod1",   # 2nd topology
                "mediumpurple1",     # 3rd topology
                "cyan")              # all remaining topologies
group <- match(as.character(topo), top_ids)
group[is.na(group)] <- n_col + 1

# 4. Tip order and labels -----------------------------------------------------
# Tips follow the ladderized majority-rule (rooted) consensus tree
cons      <- ladderize(consensus(trees, p = 0.5, rooted = TRUE), right = FALSE)
tip_order <- cons$tip.label[cons$edge[cons$edge[, 2] <= Ntip(cons), 2]]
n_tip     <- length(tip_order)

# Italic "T. species" + voucher (+ locality when known)
make_label <- function(x) {
  p   <- strsplit(x, "_")[[1]]
  loc <- if (p[3] == "na") "" else paste0(" (", p[3], ")")
  bquote(italic(.(paste0("T. ", p[1]))) ~ .(paste0(p[2], loc)))
}
tip_labels <- do.call(expression, lapply(tip_order, make_label))

# 5. Curved-branch coordinates (DensiTree "arc" style) --------------------------
# Each branch is a quarter-ellipse: it leaves the parent node vertically and
# reaches the child horizontally. Tips sit at x = 0, the root at x = -height.
# Internal nodes are placed at the mean y of their children.
n_pts <- 25
tt    <- seq(0, pi / 2, length.out = n_pts)
fx    <- 1 - cos(tt)
fy    <- sin(tt)

tree_curves <- function(tr) {
  tr    <- reorder(tr, "postorder")
  e     <- tr$edge
  n     <- Ntip(tr)
  depth <- node.depth.edgelength(tr)
  x     <- depth - max(depth)
  y     <- s <- k <- numeric(n + tr$Nnode)
  y[1:n] <- match(tr$tip.label, tip_order)
  for (i in seq_len(nrow(e))) {             # children before parents
    p <- e[i, 1]
    s[p] <- s[p] + y[e[i, 2]]
    k[p] <- k[p] + 1
    y[p] <- s[p] / k[p]
  }
  xp <- x[e[, 1]]; yp <- y[e[, 1]]; xc <- x[e[, 2]]; yc <- y[e[, 2]]
  X  <- cbind(xp + outer(xc - xp, fx), NA)  # NA separates branches
  Y  <- cbind(yp + outer(yc - yp, fy), NA)
  list(x = as.vector(t(X)), y = as.vector(t(Y)))
}

curves <- lapply(trees, tree_curves)
max_h  <- max(sapply(trees, function(t) max(node.depth.edgelength(t))))

# 6. Plot ----------------------------------------------------------------------
# alpha: transparency of each tree (raise if too faint, lower if too saturated)
# lwd:   line width of each tree
plot_densitree <- function(alpha = 0.03, lwd = 0.5, cex = 0.8) {
  par(mar = c(3.5, 0.5, 0.5, 13), xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(xlim = c(-max_h * 1.02, 0), ylim = c(0.4, n_tip + 0.6))

  # Draw "other" topologies first and the most frequent topology last (on top)
  for (g in rev(seq_along(group_cols))) {
    idx <- which(group == g)
    if (length(idx) == 0) next
    lines(unlist(lapply(curves[idx], `[[`, "x")),
          unlist(lapply(curves[idx], `[[`, "y")),
          col = adjustcolor(group_cols[g], alpha.f = alpha), lwd = lwd)
  }

  text(0, seq_len(n_tip), tip_labels, pos = 4, offset = 0.4,
       cex = cex, xpd = NA)

  ticks <- pretty(c(0, max_h))
  ticks <- ticks[ticks <= max_h * 1.02]
  axis(1, at = -ticks, labels = format(ticks, drop0trailing = TRUE),
       cex.axis = cex, tcl = -0.3, mgp = c(3, 0.4, 0), lwd = 0.8)
  mtext("Expected substitutions per site", side = 1, line = 2, cex = cex)

  leg <- c(sprintf("Topology %d (%.1f%%)", seq_len(n_col), 100 * pp[top_ids]),
           sprintf("Other (%.1f%%)", 100 * (1 - sum(pp[top_ids]))))
  legend("topleft", legend = leg, col = group_cols, lwd = 2.5,
         bty = "n", cex = cex, inset = c(0.01, 0.01))
}

# 7. Export --------------------------------------------------------------------
# Raster output: 13,502 overlaid trees would make a vector PDF very heavy.
png("densitree_thraupis.png", width = 8, height = 5.5, units = "in", res = 600)
plot_densitree(); dev.off()

tiff("densitree_thraupis.tif", width = 8, height = 5.5, units = "in", res = 600,
     compression = "lzw")
plot_densitree(); dev.off()
