## ---- R package audit ----
want <- list(
  "Core scRNA"        = c("Seurat","SeuratObject","Matrix","hdf5r","harmony"),
  "Trajectory"        = c("monocle3","slingshot","SingleCellExperiment","trajectories","leidenbase","igraph"),
  "Annotation"        = c("SingleR","celldex","ImmGenData","scran","scater","BiocParallel"),
  "CellChat"          = c("CellChat","NMF","ComplexHeatmap","presto","Circlize","ggalluvial","svglite"),
  "Plotting"          = c("ggplot2","patchwork","dplyr","tidyr","pheatmap","ggrepel","cowplot","RColorBrewer","viridis"),
  "Other"             = c("limma","edgeR","DESeq2","clusterProfiler","org.Mm.eg.db","enrichplot","SCP","paletteer","ggpubr","survival","survminer","Cairo","ragg","showtext")
)
allp <- c(unique(unlist(want)),
          c("CellChatDB.mouse","CellChatDB.human"))   # data pkgs (may be in CellChat)
miss <- character(0)
for (g in names(want)) {
  cat("\n### ", g, "\n", sep="")
  for (p in want[[g]]) {
    ok <- requireNamespace(p, quietly=TRUE)
    if (!ok) { miss <- c(miss, p) }
    cat(sprintf("  %-22s %s%s\n", p, ifelse(ok,"OK","MISSING"),
                ifelse(ok, paste0("  ", tryCatch(as.character(packageVersion(p)), error=function(e) "")), "")))
  }
}
cat("\n=== MISSING (", length(miss), ") ===\n", sep="")
cat(paste(miss, collapse=", "), "\n")

cat("\n=== key versions ===\n")
for (p in c("Seurat","SeuratObject","monocle3","CellChat","SingleR","ggplot2","Matrix","harmony")) {
  v <- tryCatch(as.character(packageVersion(p)), error=function(e) "NA")
  cat(sprintf("  %-14s %s\n", p, v))
}
cat("\nR version:", R.version.string, "\n")
cat("libPaths:\n"); print(.libPaths())
cat("\n=== presto present? ===\n"); cat("presto:", requireNamespace("presto", quietly=TRUE), "\n")
