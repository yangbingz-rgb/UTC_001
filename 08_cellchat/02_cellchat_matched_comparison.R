suppressMessages(library(CellChat)); suppressMessages(library(Matrix))
setwd("C:/Users/ZYB/biomn/data/velocity/cellchat")
set.seed(42)
cat("load...\n")
expr <- as(readMM("expr.mtx"),"CsparseMatrix")
genes <- read.delim("genes.tsv", header=FALSE)[,1]
meta <- read.csv("meta.csv", stringsAsFactors=FALSE)
rownames(expr) <- genes; colnames(expr) <- as.character(meta$cell)

# composition-matching: equal n per ctype = min across groups
tab <- table(meta$ctype, meta$group)
common <- apply(tab, 1, min)
common <- common[common >= 10]          # need >=10 for filterCommunication
cat("matched n per ctype:\n"); print(common)
tot <- sum(common); cat("total cells/group:", tot, "\n")

idx_keep <- list()
for (g in c("N","C","LC")) {
  sel <- c()
  for (ct in names(common)) {
    pool <- which(meta$group==g & meta$ctype==ct)
    sel <- c(sel, sample(pool, common[ct]))
  }
  idx_keep[[g]] <- sort(sel)
  cat(g, "cells:", length(sel), "\n")
}

CellChatDB <- CellChatDB.mouse
allpw <- list()
for (g in c("N","C","LC")) {
  idx <- idx_keep[[g]]
  sub_meta <- meta[idx,,drop=FALSE]; rownames(sub_meta) <- sub_meta$cell
  sub_expr <- expr[, idx, drop=FALSE]
  cc <- createCellChat(object=sub_expr, meta=sub_meta, group.by="ctype")
  cc@DB <- CellChatDB
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc, do.fast=FALSE)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type="triMean")
  cc <- filterCommunication(cc, min.cells=10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  saveRDS(cc, paste0("cellchat_matched_",g,".rds"))
  allpw[[g]] <- cc@netP$pathways
  cat(g, "done; pathways:", length(cc@netP$pathways), "\n")
}

alln <- sort(unique(unlist(lapply(allpw, names))))
getS <- function(lst, p){ if(is.null(lst[[p]])) return(0); sum(lst[[p]]$pathway.strength) }
df <- data.frame(pathway=alln,
  N=sapply(alln, function(p) getS(allpw[["N"]],p)),
  C=sapply(alln, function(p) getS(allpw[["C"]],p)),
  LC=sapply(alln, function(p) getS(allpw[["LC"]],p)), stringsAsFactors=FALSE)
df$C_minus_N <- df$C-df$N; df$LC_minus_C <- df$LC-df$C; df$LC_minus_N <- df$LC-df$N
write.csv(df, "cellchat_matched_pathway_strength.csv", row.names=FALSE)
cat("\n=== MATCHED: key pathways ===\n")
key <- intersect(c("MHC-I","MHC-II","PD-L1","GALECTIN","TGFb","ICAM","ADGRE","CXCL","CD86","CD80","Prostaglandin","SPP1","MIF","THBS","APP"), df$pathway)
print(df[df$pathway %in% key,], digits=3)
cat("\nDONE MATCHED\n")
