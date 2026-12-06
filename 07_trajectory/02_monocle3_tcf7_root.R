#!/usr/bin/env Rscript
# --- Chinese/CJK plot text via showtext (see cjk_setup.R) ---
source("C:/Users/ZYB/biomn/scripts/cjk_setup.R")
# =============================================================================
# LACO_exp1 -- CD8 T cell Monocle3 pseudotime: Tcf7 (TCF-1) trajectory N/C/LC
# Reproduces the R-Studio Monocle3 single-cell pseudotime figure.
# Data: C:\RNA seq projects\LACO_exp1\{N,C,LC}\sample_filtered_feature_bc_matrix
# =============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(monocle3)
  library(harmony)
  library(SingleCellExperiment)
  library(ggplot2)
  library(dplyr)
  library(Matrix)
})

set.seed(1234)
options(stringsAsFactors = FALSE, future.globals.maxSize = 8 * 1024^3)

base_dir <- "C:/RNA seq projects/LACO_exp1"
out_dir  <- "C:/Users/ZYB/biomn/data/laco_cd8_monocle3"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
groups <- c("N", "C", "LC")
gcol   <- c(N = "grey45", C = "#3B6FB6", LC = "#D1495B")

log_step <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")

# ---------------------------------------------------------------------------
# 1. Load, merge, QC, cluster
# ---------------------------------------------------------------------------
if (!file.exists(file.path(out_dir, "02_clustered.rds"))) {
  mats <- list()
  for (g in groups) {
    d <- Read10X(file.path(base_dir, g, "sample_filtered_feature_bc_matrix"))
    if (is.list(d)) d <- d[[1]]
    colnames(d) <- paste0(g, "_", colnames(d))
    mats[[g]] <- d
    log_step(g, "loaded:", nrow(d), "genes x", ncol(d), "cells")
  }
  common <- Reduce(intersect, lapply(mats, rownames))
  mat <- do.call(cbind, lapply(mats, function(x) x[common, , drop = FALSE]))
  rm(mats); gc()
  log_step("merged:", nrow(mat), "genes x", ncol(mat), "cells")

  obj <- CreateSeuratObject(counts = mat, project = "LACO_exp1")
  obj$group <- factor(sub("_.*$", "", colnames(obj)), levels = groups)
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")

  obj <- subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 &
                      percent.mt < 15 & nCount_RNA > 500)
  log_step("after QC:", ncol(obj), "cells |", paste(names(table(obj$group)),
        table(obj$group), sep = "=", collapse = " "))

  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
  obj <- RunHarmony(obj, group.by.vars = "group", verbose = FALSE)
  obj <- RunUMAP(obj, reduction = "harmony", dims = 1:30, verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:30, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.6, verbose = FALSE)
  log_step("clusters:", length(levels(obj$seurat_clusters)))

  saveRDS(obj, file.path(out_dir, "02_clustered.rds"))
} else {
  obj <- readRDS(file.path(out_dir, "02_clustered.rds"))
  log_step("loaded checkpoint 02_clustered.rds:", ncol(obj), "cells")
}

# ---------------------------------------------------------------------------
# 2. Identify CD8 T clusters by canonical markers
# ---------------------------------------------------------------------------
mk <- c("Cd3e","Cd8a","Cd8b1","Trbc2","Cd4","Foxp3","Il7r","Sell","Tcf7",
        "Pdcd1","Havcr2","Tox","Gzma","Nkg7","Klrb1c","Ncr1","Mki67",
        "Cd79a","Ms4a1","Lyz2","S100a8","Col1a1","Epcam","Pecam1")
mk <- mk[mk %in% rownames(obj)]
avg <- AverageExpression(obj, features = mk, group.by = "seurat_clusters",
                         assays = "RNA", verbose = FALSE)$RNA
lavg <- log1p(as.matrix(avg))
write.csv(round(lavg, 3), file.path(out_dir, "cluster_marker_logavg.csv"))
log_step("cluster marker table written")

# AverageExpression prefixes cluster levels with 'g' when they start with a digit -> strip it
cd8_clusters <- sub("^g", "", colnames(lavg)[ lavg["Cd3e", ] > 0.5 &
                                lavg["Cd8a", ] > 0.25 &
                                lavg["Cd8a", ] >= lavg["Cd4", ] ])
log_step("CD8 T clusters:", paste(cd8_clusters, collapse = ","))

# refinement: drop clear B-cell contamination (Lyz2 ambient RNA is common in T cells,
# so it is NOT used as a filter)
if ("Cd79a" %in% rownames(lavg)) {
  keep <- lavg["Cd79a", paste0("g", cd8_clusters)] < 0.5
  cd8_clusters <- cd8_clusters[keep]
  log_step("CD8 T clusters after B contamination filter:", paste(cd8_clusters, collapse = ","))
}
if (length(cd8_clusters) == 0) stop("No CD8 T clusters detected")

cd8 <- subset(obj, idents = cd8_clusters)
cd8$group <- droplevels(factor(cd8$group, levels = groups))
log_step("CD8 T cells:", ncol(cd8), "|", paste(names(table(cd8$group)),
      table(cd8$group), sep = "=", collapse = " "))
saveRDS(cd8, file.path(out_dir, "02b_cd8_subset.rds"))

# ---------------------------------------------------------------------------
# 3. Monocle3 trajectory
# ---------------------------------------------------------------------------
cds_path <- file.path(out_dir, "03_cd8_cds.rds")
if (!file.exists(cds_path)) {
  counts <- GetAssayData(cd8, assay = "RNA", layer = "counts")
  cell_meta <- data.frame(group = as.character(cd8$group),
                          seurat_cluster = as.character(Idents(cd8)),
                          row.names = colnames(counts))
  gene_meta <- data.frame(gene_short_name = rownames(counts),
                          row.names = rownames(counts))
  cds <- new_cell_data_set(counts, cell_metadata = cell_meta,
                           gene_metadata = gene_meta)
  cds <- preprocess_cds(cds, num_dim = 30)
  log_step("preprocess_cds done")
  # use the harmony-corrected PCA for the manifold
  he <- Embeddings(cd8, "harmony")[, 1:30]
  he <- he[colnames(cds), , drop = FALSE]
  SingleCellExperiment::reducedDims(cds)$PCA <- he
  cds <- reduce_dimension(cds, reduction_method = "UMAP",
                          preprocess_method = "PCA")
  cds <- cluster_cells(cds, reduction_method = "UMAP")
  cds <- learn_graph(cds, use_partition = TRUE)
  log_step("graph learned | partitions:",
           length(unique(partitions(cds))))
  saveRDS(cds, cds_path)
} else {
  cds <- readRDS(cds_path)
  log_step("loaded checkpoint 03_cd8_cds.rds")
}

# --- root selection: progenitor / naive pole (Tpex-like) --------------------
score_prog <- colMeans(as.matrix(t(GetAssayData(cd8, assay = "RNA", layer = "data")
      [intersect(c("Tcf7","Sell","Lef1","Il7r","Ccr7","Cd7","Bach2"), rownames(cd8)), , drop = FALSE])))
score_exh  <- colMeans(as.matrix(t(GetAssayData(cd8, assay = "RNA", layer = "data")
      [intersect(c("Pdcd1","Havcr2","Tox","Ctla4","Lag3","Entpd1","Tigit"), rownames(cd8)), , drop = FALSE])))

orders <- list()
add_order <- function(nm, roots = NULL) {
  c2 <- tryCatch(
    order_cells(cds, reduction_method = "UMAP", root_cells = roots),
    error = function(e) { log_step("order_cells", nm, "failed:", conditionMessage(e)); NULL })
  if (!is.null(c2)) {
    orders[[nm]] <<- pseudotime(c2)
    log_step("order_cells", nm, "ok | range", round(range(pseudotime(c2), na.rm = TRUE), 2)[1],
             "-", round(range(pseudotime(c2), na.rm = TRUE), 2)[2])
  }
  invisible(c2)
}

cds_prog <- add_order("prog_root", names(sort(score_prog, decreasing = TRUE))[1:5])
cds_exh  <- add_order("exh_root",  names(sort(score_exh,  decreasing = TRUE))[1:5])
cds_def  <- add_order("default_root", NULL)

saveRDS(list(prog = pseudotime(cds_prog), exh = pseudotime(cds_exh),
             default = pseudotime(cds_def)), file.path(out_dir, "03_pseudotimes.rds"))

# ---------------------------------------------------------------------------
# 4. Tcf7 trajectory plots
# ---------------------------------------------------------------------------
expr_tcf7 <- as.numeric(GetAssayData(cd8, assay = "RNA", layer = "data")["Tcf7", ])
grp <- as.character(cd8$group)

plot_traj <- function(pt, tag) {
  df <- data.frame(pseudotime = pt, Tcf7 = expr_tcf7, group = factor(grp, levels = groups))
  df <- df[is.finite(df$pseudotime), ]
  p <- ggplot(df, aes(pseudotime, Tcf7, color = group, fill = group)) +
    geom_point(size = 0.15, alpha = 0.18) +
    geom_smooth(method = "loess", span = 0.7, se = TRUE, alpha = 0.20, linewidth = 0.9) +
    scale_color_manual(values = gcol, drop = FALSE) +
    scale_fill_manual(values = gcol, drop = FALSE) +
    labs(title = "Tcf7 (TCF-1) Trajectory Across Groups",
         subtitle = paste0("Monocle3 pseudotime | root = ", tag),
         x = "pseudotime", y = "log-normalized expression") +
    theme_classic(base_size = 12)
  ggsave(file.path(out_dir, paste0("Tcf7_trajectory_", tag, ".png")), p,
         width = 7, height = 4.5, dpi = 300)
  # binned means per group (for numeric verification)
  br <- seq(min(df$pseudotime), max(df$pseudotime), length.out = 31)
  df$bin <- cut(df$pseudotime, br, include.lowest = TRUE, labels = FALSE)
  agg <- df %>% group_by(group, bin) %>%
    summarise(pt_mid = mean(pseudotime), Tcf7_mean = mean(Tcf7),
              n = n(), .groups = "drop")
  write.csv(agg, file.path(out_dir, paste0("Tcf7_binned_", tag, ".csv")), row.names = FALSE)
  # native monocle3 plot
  g <- rowData(cds)$gene_short_name == "Tcf7"
  sub <- cds[which(g), ]
  ok <- tryCatch({
    p2 <- plot_genes_in_pseudotime(sub, color_cells_by = "group", min_expr = 0) +
      scale_color_manual(values = gcol, drop = FALSE) + ggtitle(paste0("Monocle3 native | root = ", tag))
    ggsave(file.path(out_dir, paste0("Tcf7_monocle3_native_", tag, ".png")), p2,
           width = 6, height = 4.5, dpi = 300); TRUE
  }, error = function(e) { log_step("native plot failed:", conditionMessage(e)); FALSE })
  # peak location per group
  pk <- agg %>% group_by(group) %>% slice_max(Tcf7_mean, n = 1) %>%
    mutate(frac = pt_mid / max(df$pseudotime))
  print(as.data.frame(pk))
  invisible(p)
}

# NOTE: the pseudotime must be attached to the SAME cds used for rowData subsetting
# -> regenerate cds objects with pseudotime stored, then plot.
for (nm in c("prog_root", "exh_root", "default_root")) {
  cd <- switch(nm, prog_root = cds_prog, exh_root = cds_exh, default_root = cds_def)
  if (is.null(cd)) next
  cds <- cd
  assign("cds", cd, envir = .GlobalEnv)
  plot_traj(orders[[nm]], nm)
}

# ---------------------------------------------------------------------------
# 5. Supporting UMAP figures (on the primary prog-root object)
# ---------------------------------------------------------------------------
cds <- cds_prog
for (col in c("group", "seurat_cluster")) {
  p <- plot_cells(cds, color_cells_by = col, label_cell_groups = (col != "group"),
                  show_trajectory_graph = FALSE, cell_size = 0.5) +
       ggtitle(paste0("CD8 T cells | ", col))
  ggsave(file.path(out_dir, paste0("cd8_umap_", col, ".png")), p, width = 6, height = 5, dpi = 300)
}
p <- plot_cells(cds, color_cells_by = "pseudotime", show_trajectory_graph = TRUE,
                cell_size = 0.5, label_principal_points = TRUE) +
     ggtitle("CD8 T Monocle3 trajectory (root = progenitor pole)")
ggsave(file.path(out_dir, "cd8_umap_trajectory.png"), p, width = 6.5, height = 5, dpi = 300)

# pseudotime summary per group
sm <- data.frame(group = as.character(colData(cds)$group),
                 pseudotime = pseudotime(cds))
write.csv(sm, file.path(out_dir, "pseudotime_per_cell.csv"), row.names = FALSE)
cat("\n== pseudotime summary (prog root) ==\n"); print(aggregate(pseudotime ~ group, sm, function(x)
  c(n = length(x), mean = round(mean(x, na.rm = TRUE), 2))))

log_step("ALL DONE ->", out_dir)
