# -*- coding: utf-8 -*-
###############################################################################
# CellChat 2.2 on celltype_v3 (mouse). Stage 1 = compute + save objects.
#   - sparse input (avoid dense coercion)
#   - do.fast = FALSE (presto not installed)
###############################################################################
suppressPackageStartupMessages({library(Seurat); library(CellChat); library(patchwork)})
options(stringsAsFactors=FALSE)
OUT <- "C:/Users/ZYB/biomn/data/laco_cd8_monocle3/MAY_DATASET"
CC  <- file.path(OUT,"cellchat"); dir.create(CC, showWarnings=FALSE)

obj  <- readRDS(file.path(OUT,"seurat_obj_final_mapped_v3.rds"))
grp  <- as.character(obj$orig.ident)

mapn <- c(Naive_Tscm_CD8="Naive/Tscm", Tpex_CD8="Tpex", Effector_CD8="Effector",
          Cycling_CD8="Cycling", Terminal_Tex="Terminal/Tex")
labs <- as.character(obj$celltype_v3)
obj$cc_label <- ifelse(labs %in% names(mapn), mapn[labs], labs)

db <- CellChatDB.mouse
pw <- unique(db$interaction$pathway_name)
cat("DB interactions:", nrow(db$interaction), " pathways:", length(pw), "\n")
cat("CD40 present:", "CD40" %in% pw, "\n")

dinput <- LayerData(obj, assay="RNA", layer="data")   # sparse dgCMatrix
cat("dinput class:", class(dinput)[1], "dim:", paste(dim(dinput), collapse="x"), "\n")
meta   <- data.frame(labels=obj$cc_label, row.names=colnames(obj))

grps <- c("N","C","LC")
lst <- list()
for (g in grps) {
  cells <- colnames(obj)[grp==g]
  cat("\n=== group", g, "n=", length(cells), "===\n"); flush.console()
  sub <- dinput[, cells, drop=FALSE]
  cat("  sub class:", class(sub)[1], "\n"); flush.console()
  cc <- createCellChat(object=sub, meta=meta[cells,,drop=FALSE], group.by="labels")
  cc@DB <- db
  cc <- subsetData(cc)
  cat("  subsetData ok, genes kept:", nrow(cc@data), "\n"); flush.console()
  cc <- identifyOverExpressedGenes(cc, do.fast=FALSE)
  cat("  overExpGenes ok\n"); flush.console()
  cc <- identifyOverExpressedInteractions(cc)
  cat("  overExpInteractions ok\n"); flush.console()
  cc <- computeCommunProb(cc, type="triMean")
  cat("  computeCommunProb ok\n"); flush.console()
  cc <- filterCommunication(cc, min.cells=10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name="netP")
  lst[[g]] <- cc
  saveRDS(cc, file.path(CC, paste0("cellchat_", g, ".rds")))
  cat(g, ": LR pairs=", nrow(cc@net$prob[,,1]), " pathways=", length(cc@netP$pathways), "\n"); flush.console()
}
names(lst) <- grps
saveRDS(lst, file.path(CC,"cellchat_list.rds"))

ccm <- mergeCellChat(lst, add.names=grps)
saveRDS(ccm, file.path(CC,"cellchat_merged.rds"))
cat("\nSTAGE1 DONE\n")
