# --- Chinese/CJK plot text via showtext (see cjk_setup.R) ---
source("C:/Users/ZYB/biomn/scripts/cjk_setup.R")
# -*- coding: utf-8 -*-
###############################################################################
# May dataset (C:\RNA seq projects\免疫景观) — reproduce ORIGINAL trajectory
# (lymphoid gate + Cd4 root) AND run the requested CLEAN CD8 gate + naive root.
###############################################################################
suppressPackageStartupMessages({
  library(Seurat); library(monocle3); library(ggplot2); library(dplyr)
})
set.seed(1)
options(warn = 1)

RDS <- "C:/RNA seq projects/免疫景观/R 运行保存条件/Seurat_CART_LC_Project_Final_v1_2024.rds"
OUT <- "C:/Users/ZYB/biomn/data/laco_cd8_monocle3/MAY_DATASET"
WS  <- "C:/Users/ZYB/.openclaw/workspace/tmp/laco_cd8/MAY"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(WS, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS(RDS)
DefaultAssay(obj) <- "RNA"
cat("loaded:", ncol(obj), "cells\n")
cat("layers:", paste(Layers(obj[["RNA"]]), collapse=","), "\n")

expr <- GetAssayData(obj, assay = "RNA", layer = "data")   # genes x cells, log-norm
cat("expr dims:", paste(dim(expr), collapse=" x "), "  max:", round(max(expr),2), "\n")
gn <- rownames(expr)
G <- function(g) if (g %in% gn) as.numeric(expr[g, ]) else rep(0, ncol(expr))

meta   <- obj@meta.data
grp    <- as.character(meta$orig.ident)
ctype  <- as.character(meta$celltype)
umap   <- obj@reductions$umap@cell.embeddings
cat("celltype table:\n"); print(table(ctype))

# ---- gates ---------------------------------------------------------------
# ORIGINAL (per M&M): lymphoid cells = CD8 subsets + CD4 + NK + NKT
lymph_types <- c("Naive_CD8","Effector_CD8","Terminal_Tex","Exhausted_CD8",
                 "Cycling_CD8","CD4_T","NK_cells","Treg","Treg/CD4")
keep_lymph <- ctype %in% lymph_types

# CLEAN CD8 T: Cd3+ & Cd8+ , exclude CD4/Foxp3/gdT/myeloid/B/stromal/endo/epi
Cd3e<-G("Cd3e"); Cd3d<-G("Cd3d"); Cd8a<-G("Cd8a"); Cd8b1<-G("Cd8b1")
Cd4<-G("Cd4"); Foxp3<-G("Foxp3"); Trdc<-G("Trdc"); Tcrg<-G("Tcrg-C1")
Lyz2<-G("Lyz2"); Cd68<-G("Cd68"); Adgre1<-G("Adgre1"); Cd79a<-G("Cd79a"); Ms4a1<-G("Ms4a1")
Col1a1<-G("Col1a1"); Pecam1<-G("Pecam1"); Epcam<-G("Epcam")
cd3p <- (Cd3e>0.5)|(Cd3d>0.5); cd8p <- (Cd8a>0.5)|(Cd8b1>0.5)
nont <- (Cd4>0.5)|(Foxp3>0.5)|(Trdc>0.5)|(Tcrg>0.5)|(Lyz2>1.0)|(Cd68>0.5)|
        (Adgre1>0.5)|(Cd79a>0.5)|(Ms4a1>0.5)|(Col1a1>0.5)|(Pecam1>0.5)|(Epcam>0.5)
keep_clean <- cd3p & cd8p & !nont

cat("\nORIGINAL lymphoid gate n =", sum(keep_lymph), " group:", paste(names(table(grp[keep_lymph])), table(grp[keep_lymph]), collapse=" "))
cat("\nCLEAN CD8 gate n      =", sum(keep_clean), " group:", paste(names(table(grp[keep_clean])), table(grp[keep_clean]), collapse=" "), "\n")

# ---- trajectory runner ---------------------------------------------------
run_traj <- function(keep, root_mode, tag) {
  cat("\n==================== ", tag, " (n=", sum(keep), ") ====================\n", sep="")
  idx <- which(keep)
  e <- expr[, idx, drop=FALSE]
  md <- data.frame(group = grp[idx], celltype = ctype[idx], row.names = colnames(e))
  gd <- data.frame(gene_short_name = rownames(e), row.names = rownames(e))
  cds <- new_cell_data_set(e, cell_metadata = md, gene_metadata = gd)
  cds <- preprocess_cds(cds, num_dim = 20)
  cds@int_colData$reducedDims$UMAP <- umap[idx, , drop=FALSE]
  cds <- cluster_cells(cds, reduction_method = "UMAP")
  cds <- learn_graph(cds, use_partition = FALSE)

  Tcf7<-G("Tcf7")[idx]; Sell<-G("Sell")[idx]; Pdcd1<-G("Pdcd1")[idx]
  Havcr2<-G("Havcr2")[idx]; Cd4v<-G("Cd4")[idx]
  if (root_mode == "cd4") {
    root_cell <- colnames(e)[which.max(Cd4v - 0.5*Tcf7)]
  } else {
    root_cell <- colnames(e)[which.max(Tcf7 + Sell - Pdcd1 - Havcr2)]
  }
  cat("root cell:", root_cell, " Tcf7=", round(Tcf7[which(colnames(e)==root_cell)],2),
      " Cd4=", round(Cd4v[which(colnames(e)==root_cell)],2), "\n")
  cds <- order_cells(cds, root_cells = root_cell)
  pt <- pseudotime(cds)
  df <- data.frame(cell=colnames(e), group=grp[idx], celltype=ctype[idx],
                   pt=pt, Tcf7=G("Tcf7")[idx], Cd4=Cd4v, Pdcd1=Pdcd1,
                   Tcf7raw=G("Tcf7")[idx])
  df <- df[is.finite(df$pt), ]
  write.csv(df, file.path(OUT, paste0(tag, "_percell.csv")), row.names=FALSE)

  cat("pt range:", paste(round(range(df$pt),2), collapse="-"), "\n")
  cat("median pt by group:\n"); print(round(tapply(df$pt, df$group, median),3))
  cat("mean pt by celltype:\n"); print(round(tapply(df$pt, df$celltype, mean),3))

  # LOESS Tcf7 vs pseudotime by group (span 0.45, like original)
  GCOL <- c(N="#737373", C="#6BAED6", LC="#D1495B")
  p <- ggplot(df, aes(x=pt, y=Tcf7, color=group, fill=group)) +
       geom_smooth(method="loess", span=0.45, se=TRUE, alpha=0.15, size=1.2) +
       scale_color_manual(values=GCOL) + scale_fill_manual(values=GCOL) +
       labs(title=paste0(tag, ": Tcf7 trajectory"),
            x="Pseudotime (path length)", y="Tcf7 log-normalized", color="Group", fill="Group") +
       theme_bw(base_size=13)
  ggsave(file.path(OUT, paste0(tag, "_Tcf7_traj.png")), p, width=7, height=5, dpi=200)
  ggsave(file.path(WS,  paste0(tag, "_Tcf7_traj.png")), p, width=7, height=5, dpi=200)

  # also facet by group (like their plot_genes_in_pseudotime facet)
  p2 <- ggplot(df, aes(x=pt, y=Tcf7)) +
        geom_point(size=0.15, color="grey70") +
        geom_smooth(method="loess", span=0.45, color="#D1495B", se=TRUE) +
        facet_wrap(~group, ncol=3) +
        labs(title=paste0(tag, ": Tcf7 dynamics by group"), x="Pseudotime", y="Tcf7") +
        theme_bw(base_size=12)
  ggsave(file.path(WS, paste0(tag, "_Tcf7_facet.png")), p2, width=12, height=4, dpi=180)

  # KS test LC vs N / LC vs C on pseudotime
  ks <- function(a,b) { t<-suppressWarnings(ks.test(a,b)); c(D=round(unname(t$statistic),3), p=signif(t$p.value,3)) }
  cat("KS pt  LC vs N :", paste(ks(df$pt[df$group=="LC"], df$pt[df$group=="N"]), collapse="  "), "\n")
  cat("KS pt  LC vs C :", paste(ks(df$pt[df$group=="LC"], df$pt[df$group=="C"]), collapse="  "), "\n")
  # peak location of LC loess
  for (g in c("N","C","LC")) {
    d <- df[df$group==g,]; d <- d[order(d$pt),]
    if (nrow(d)>50) {
      lo <- loess(Tcf7 ~ pt, data=d, span=0.45)
      grid <- seq(min(d$pt), max(d$pt), length.out=200)
      pr <- predict(lo, grid)
      pk <- grid[which.max(pr)]
      cat(sprintf("  %s: n=%d  loess peak at pt=%.2f (val %.3f); start(0)=%.3f\n",
                  g, nrow(d), pk, max(pr), pr[1]))
    }
  }
  invisible(df)
}

df_orig  <- run_traj(keep_lymph, "cd4",   "ORIG_lymphoid_Cd4root")
df_clean <- run_traj(keep_clean, "naive", "CLEAN_CD8_naiveroot")

cat("\nALL DONE\n")
