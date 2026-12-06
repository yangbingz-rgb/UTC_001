###############################################################################
# Figure 5 (a-j) RStudio reproduction script
# LACO-Stim manuscript, v4.4 (2026-10-15)
#
# Environment used for verification:
#   R 4.6.0 (2026-xx), Seurat 5.x, Matrix 1.6-x, ggplot2 3.5.x
#   zellkonverter (Bioconductor 3.19+) for .h5ad import
#
# IMPORTANT
#   Panels a-i were originally drawn in Python (anndata/scanpy/scVelo/matplotlib),
#   not in R. The code below re-derives the same quantities from the same h5ad
#   files and re-draws them in R. RNA-velocity streamlines (c, d) cannot be
#   regenerated in R without scVelo; those panels are re-plotted as UMAPs.
###############################################################################

## ---------------------------------------------------------------- 0. setup
pkgs <- c("Seurat", "ggplot2", "dplyr", "tidyr", "patchwork",
          "zellkonverter", "SingleCellExperiment", "data.table")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE))
  stop("Install missing package: ", p)

library(Seurat); library(ggplot2); library(dplyr); library(patchwork)

DATA <- "C:/Users/ZYB/biomn/data"
FIG  <- "C:/Users/ZYB/.openclaw/workspace/ms_fig5_pub"
OUT  <- "C:/Users/ZYB/.openclaw/workspace/ms_fig5_R_repro"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

GROUP_ORDER <- c("N", "C", "LC")
GCOLOR <- c(N = "#4C72B0", C = "#DD8452", LC = "#55A868")

read_h5ad_as_seurat <- function(path) {
  sce <- zellkonverter::readH5AD(path, reader = "R", useZarr = FALSE)
  as.Seurat(sce, counts = "X", data = "X")   # X is already log-normalized
}

## ================================================================ 5a / 5b
## 34,163 CD45+ cells (37,095 profiled minus stromal/endothelial/epithelial)
a <- read_h5ad_as_seurat(file.path(DATA, "laco_exp1_velocity.h5ad"))

stromal <- c("Epithelial", "Endothelial", "Fibroblast", "Stromal", "Stem")
cd45 <- subset(a, subset = singler_simple %in% setdiff(unique(a$singler_simple), stromal))
cat("CD45+ cells:", ncol(cd45), "\n")
print(table(cd45$group))

## UMAP coordinates are stored in the h5ad; keep them
umap <- as.data.frame(Embeddings(a, "umap"))
colnames(umap) <- c("UMAP1", "UMAP2")
umap$group <- a$group
umap$celltype <- a$singler_simple
umap <- umap[umap$celltype %in% setdiff(unique(a$singler_simple), stromal), ]

p5a <- ggplot(umap, aes(UMAP1, UMAP2, colour = celltype)) +
  geom_point(size = 0.15, alpha = 0.55) +
  facet_wrap(~ factor(group, levels = GROUP_ORDER), nrow = 1) +
  theme_classic(base_size = 8) +
  theme(legend.key.size = unit(3, "mm")) +
  guides(colour = guide_legend(override.aes = list(size = 1.5)))
ggsave(file.path(OUT, "Fig5a_umap_celltype_split_R.png"), p5a,
       width = 11, height = 3.6, dpi = 300)

## 5b: composition. NOTE the original Python code divided by CD45+ cells,
## while the v4.4 legend states "% of all profiled cells (n = 37,095)".
## Both variants are produced so the discrepancy is explicit.
comp_cd45 <- umap %>% count(group, celltype) %>%
  group_by(group) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()

comp_all <- as.data.frame(table(group = a$group, celltype = a$singler_simple)) %>%
  group_by(group) %>% mutate(pct = 100 * Freq / sum(Freq)) %>%
  ungroup() %>% rename(n = Freq)

p5b <- ggplot(comp_cd45, aes(group, pct, fill = celltype)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.2) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(y = "% of CD45+ cells", x = NULL) +
  theme_classic(base_size = 8)
ggsave(file.path(OUT, "Fig5b_composition_R.png"), p5b,
       width = 5.2, height = 3.4, dpi = 300)
write.csv(comp_cd45, file.path(OUT, "Fig5b_source_check_CD45denominator.csv"), row.names = FALSE)
write.csv(comp_all,  file.path(OUT, "Fig5b_source_check_allcells.csv"), row.names = FALSE)

## ================================================================ 5c / 5d
## CD8+ T-cell velocity object: n = 969 (N), 696 (C), 2,927 (LC)
cd8 <- read_h5ad_as_seurat(file.path(DATA, "laco_exp1_cd8t_velocity.h5ad"))
cat("CD8 T cells:", ncol(cd8), "\n"); print(table(cd8$group))

umap8 <- as.data.frame(Embeddings(cd8, "umap"))
colnames(umap8) <- c("UMAP1", "UMAP2")
umap8$group <- cd8$group
umap8$state <- cd8$state

## 5c equivalent (original = scVelo streamlines, not reproducible in R)
p5c <- ggplot(umap8, aes(UMAP1, UMAP2, colour = state)) +
  geom_point(size = 0.4, alpha = 0.7) +
  facet_wrap(~ factor(group, levels = GROUP_ORDER), nrow = 1) +
  theme_classic(base_size = 8)
ggsave(file.path(OUT, "Fig5c_cd8_state_umap_R.png"), p5c,
       width = 11, height = 3.6, dpi = 300)

## 5d: state composition (the quantitative half of panel d)
state_pct <- as.data.frame(prop.table(table(cd8$group, cd8$state), 1) * 100)
colnames(state_pct) <- c("group", "state", "pct")
p5d <- ggplot(state_pct, aes(group, pct, fill = state)) +
  geom_col(width = 0.55, colour = "white", linewidth = 0.2) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(y = "% of CD8+ T cells", x = NULL) +
  theme_classic(base_size = 8)
ggsave(file.path(OUT, "Fig5d_cd8_state_composition_R.png"), p5d,
       width = 5.2, height = 3.4, dpi = 300)
write.csv(state_pct, file.path(OUT, "Fig5d_state_pct_check.csv"), row.names = FALSE)
cat("Tex % by group (expect 52.9 / 54.6 / 38.0):\n"); print(state_pct)

## ================================================================ 5e
## Clonotype size vs stemness-minus-exhaustion axis, n = 1,508, Spearman r = -0.48
tcr <- read_h5ad_as_seurat(file.path(DATA, "laco_exp1_tcr_annotated.h5ad"))
tcr_meta <- tcr@meta.data
tcr_meta$bc <- sub("-.*$", "", rownames(tcr_meta))
cd8_meta <- cd8@meta.data
cd8_meta$bc <- sub("-.*$", "", rownames(cd8_meta))

key_t <- paste(tcr_meta$bc, tcr_meta$group, sep = "|")
key_c <- paste(cd8_meta$bc, cd8_meta$group, sep = "|")

cd8_meta$tcr_clonotype <- tcr_meta$tcr_clonotype[match(key_c, key_t)]
cd8_meta$has_tcr      <- tcr_meta$has_tcr[match(key_c, key_t)]
cd8_meta$stem_minus_tex <- cd8$stem_minus_tex

e <- cd8_meta[cd8_meta$has_tcr %in% c(TRUE, "True"), ]
clone_n <- table(e$tcr_clonotype)
e$clone_size <- as.integer(clone_n[e$tcr_clonotype])

ct <- cor.test(e$clone_size, e$stem_minus_tex, method = "spearman")
cat(sprintf("5e: n = %d, Spearman r = %.3f, P = %.2e\n",
            nrow(e), ct$estimate, ct$p.value))

p5e <- ggplot(e, aes(clone_size, stem_minus_tex, colour = group)) +
  geom_point(aes(size = sqrt(clone_size)), alpha = 0.6) +
  scale_x_log10() +
  scale_colour_manual(values = GCOLOR) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
  labs(x = "Clonotype size (cells)", y = "Stemness - exhaustion axis score") +
  theme_classic(base_size = 9)
ggsave(file.path(OUT, "Fig5e_clone_axis_R.png"), p5e,
       width = 6, height = 5, dpi = 300)

## ================================================================ 5f
## Module-score reprogramming (14 modules x 7 subtypes). Pure CSV -> ggplot.
mt   <- read.csv("C:/Users/ZYB/.openclaw/workspace/figs_spp1tam/main_module_subtype_table.csv")
cons <- read.csv("C:/Users/ZYB/.openclaw/workspace/figs_spp1tam/main_module_consistency.csv")
pool <- read.csv("C:/Users/ZYB/.openclaw/workspace/figs_spp1tam/main_pooled_module_scores.csv")

mods <- pool[[1]]
mt$module  <- factor(mt$module,  levels = mods)
mt$subtype <- factor(mt$subtype, levels = unique(mt$subtype))

p5f_left <- ggplot(mt, aes(subtype, module, fill = d_LC_C)) +
  geom_tile() +
  geom_text(aes(label = ifelse(is.na(q_LC_C), "",
                               ifelse(q_LC_C < 0.001, "***",
                                      ifelse(q_LC_C < 0.01, "**",
                                             ifelse(q_LC_C < 0.05, "*", ""))))),
            size = 2.6) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-1.6, 1.6)) +
  theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 32, hjust = 1))

ggsave(file.path(OUT, "Fig5f_left_heatmap_R.png"), p5f_left,
       width = 7.5, height = 6, dpi = 300)

## 5f right: LC-C vs C-N discordance scatter
p5f_right <- ggplot(mt, aes(d_LC_C, d_C_N)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(aes(colour = (!is.na(q_LC_C) & q_LC_C < 0.05) &
                           (!is.na(q_C_N)  & q_C_N  < 0.05)), size = 1.6) +
  scale_colour_manual(values = c("grey55", "#C0392B")) +
  labs(x = "LC - C", y = "C - N") +
  theme_classic(base_size = 9) +
  theme(legend.position = "none")
ggsave(file.path(OUT, "Fig5f_right_discordance_R.png"), p5f_right,
       width = 4.6, height = 4.4, dpi = 300)

## ================================================================ 5g
mac <- read.csv("C:/Users/ZYB/.openclaw/workspace/laco_mc38/laco_exp1_mac_sub.csv",
                row.names = 1, check.names = FALSE)
mac$group <- trimws(gsub("['\"]", "", as.character(mac$group)))
tab <- table(mac$mac_subtype, mac$group)[, GROUP_ORDER]
pct <- 100 * sweep(tab, 2, colSums(tab), "/")
print(round(pct, 2))
write.csv(round(pct, 2), file.path(OUT, "Fig5g_check.csv"))

p5g <- as.data.frame(pct) %>%
  ggplot(aes(Var2, Freq, fill = Var1)) +
  geom_col(width = 0.55, colour = "white", linewidth = 0.2) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "% of macrophage compartment") +
  theme_classic(base_size = 8)
ggsave(file.path(OUT, "Fig5g_mac_subtypes_R.png"), p5g,
       width = 5.5, height = 3.4, dpi = 300)

## ================================================================ 5h
nk <- read_h5ad_as_seurat(file.path(DATA, "laco_exp1_nk_velocity.h5ad"))
gd <- read_h5ad_as_seurat(file.path(DATA, "laco_exp1_gdt_velocity.h5ad"))

box_score <- function(obj, y, title) {
  df <- data.frame(group = obj$group, score = obj@meta.data[[y]])
  ggplot(df, aes(group, score, fill = group)) +
    geom_boxplot(width = 0.55, outlier.shape = NA) +
    scale_fill_manual(values = GCOLOR) +
    labs(title = title, x = NULL, y = "Module score") +
    theme_classic(base_size = 9) + theme(legend.position = "none")
}
p5h_nk <- box_score(nk, "cyt_score", "NK cytotoxic score")
p5h_gd <- box_score(gd, "cyt_score", "gdT cytotoxic score")

## Treg fraction of T-lineage with Wilson 95% CI
d <- as.data.frame(table(group = cd45$group, ct = cd45$singler_simple))
tline <- c("CD8 T", "CD4 T", "Treg", "gdT", "ILC", "T (other)")
tt <- d %>% filter(ct %in% tline) %>% group_by(group) %>%
  summarise(nT = sum(Freq), nTreg = sum(Freq[ct == "Treg"]), .groups = "drop") %>%
  mutate(p = nTreg / nT, lo = Hmisc::binconf(nTreg, nT)[, 2],
         hi = Hmisc::binconf(nTreg, nT)[, 3], pct = p * 100)
print(tt)

p5h_treg <- ggplot(tt, aes(group, pct, fill = group)) +
  geom_col(width = 0.55) + geom_errorbar(aes(ymin = lo * 100, ymax = hi * 100), width = 0.15) +
  scale_fill_manual(values = GCOLOR) +
  labs(y = "Treg % of T-lineage", x = NULL) +
  theme_classic(base_size = 9) + theme(legend.position = "none")

ggsave(file.path(OUT, "Fig5h_innate_R.png"),
       p5h_nk | p5h_gd | p5h_treg, width = 9, height = 3, dpi = 300)

## ================================================================ 5i
## WARNING: the numbers in the original Python script are hard-coded and were
## not traced to a CSV. Do NOT quote them until they are re-derived.
## Template for re-deriving panel 5i-b (composition of all profiled cells):
comp_all_wide <- comp_all %>%
  mutate(pop = case_when(
    celltype %in% c("CD8 T", "CD4 T", "Treg", "gdT", "ILC", "T (other)") ~ "all T",
    celltype == "CD8 T" ~ "CD8 T",
    celltype %in% c("Macrophage", "Monocyte", "DC", "Neutrophil",
                    "Eosinophil", "Mast", "Basophil", "Microglia") ~ "myeloid",
    TRUE ~ "other")) %>%
  group_by(group, pop) %>% summarise(pct = sum(pct), .groups = "drop")
print(comp_all_wide)

## ================================================================ 5j
## Already an R script: cross_presentation/dump_fig5j_scores.R
## It reads a DIFFERENT object (MC38 CD40 reference myeloid atlas):
##   C:/RNA seq projects/MC38_CD40_reference/MC38_LACO_Atlas_results/
##   MC38_IRCS_MouseMyeloid_v1.0/MC38_Myeloid_IRCS_Input_v1.0.rds
## Box plots are then rendered in Python (make_fig5j.py). To redraw in R:
dc  <- read.csv("C:/Users/ZYB/.openclaw/workspace/cross_presentation/fig5j_scores_allDC.csv")
mods_j <- setdiff(colnames(dc), c("cell", "group", "celltype"))
long <- tidyr::pivot_longer(dc, all_of(mods_j), names_to = "module", values_to = "score")
p5j <- ggplot(long, aes(group, score, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.62) +
  facet_wrap(~ module, scales = "free_y", ncol = 6) +
  scale_fill_manual(values = GCOLOR) +
  theme_classic(base_size = 8) + theme(legend.position = "none")
ggsave(file.path(OUT, "Fig5j_DC_modules_R.png"), p5j,
       width = 13, height = 6, dpi = 300)

cat("\nAll outputs written to:", OUT, "\n")
