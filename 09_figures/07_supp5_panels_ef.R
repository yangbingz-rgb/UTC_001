###############################################################################
# Extended Data Fig. 5 -- panels e and f (CellChat native renderings)
#
# e : CellChat circle plots for the C and LC arms (network interaction count)
# f : CellChat chord diagrams for MIF and SPP1 signalling in the LC arm
#
# CellChat draws with base graphics / circlize, so each panel is written through
# an explicit graphics device at the size used in the assembled figure.
###############################################################################

HERE <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
OUT  <- file.path(HERE, "panels")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages(library(CellChat))
CC <- "C:/Users/ZYB/biomn/data/velocity/cellchat"

save_dev <- function(file, w, h, expr, res = 600) {
  png(file, width = w, height = h, units = "in", res = res, bg = "white")
  on.exit(dev.off(), add = TRUE)
  force(expr)
}

## ------------------------------------------------------------------ panel e
for (tag in c("C", "LC")) {
  x <- readRDS(file.path(CC, paste0("cellchat_", tag, ".rds")))
  cat(sprintf("panel e [%s]: idents=%d cells=%d\n", tag, length(levels(x@idents)), nrow(x@meta)))
  save_dev(file.path(OUT, paste0("e_circle_", tag, ".png")), 2.50, 2.50, {
    par(mar = c(1, 1, 2, 1))
    netVisual_circle(x@net$count,
                     vertex.weight = as.numeric(table(x@idents)),
                     weight.scale = TRUE, label.edge = FALSE,
                     title.name = paste0(tag, "  (count)"),
                     vertex.label.cex = 0.95, edge.width.max = 3)
  })
}

## ------------------------------------------------------------------ panel f
x <- readRDS(file.path(CC, "cellchat_LC.rds"))
for (pw in c("MIF", "SPP1")) {
  ok <- pw %in% x@netP$pathways
  cat(sprintf("panel f [%s]: pathway present = %s\n", pw, ok))
  if (!ok) next
  f <- file.path(OUT, paste0("f_chord_", pw, ".png"))
  png(f, width = 2.60, height = 2.60, units = "in", res = 600, bg = "white")
  r <- try({
    netVisual_chord_gene(x, signaling = pw, lab.cex = 0.62,
                         legend.pos.x = 8, legend.pos.y = 22,
                         title.name = paste0(pw, "  (LC)"))
  }, silent = TRUE)
  dev.off()
  if (inherits(r, "try-error")) cat("   chord failed:", conditionMessage(attr(r, "condition")), "\n")
}

cat("\ne/f written to", OUT, "\n")
