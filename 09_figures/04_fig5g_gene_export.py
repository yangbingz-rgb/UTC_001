# -*- coding: utf-8 -*-
"""Panel g v2: gene-level violins (NK: 7 genes; gdT: Il17a/Cxcl10/Pdcd1)."""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
R = r'''## Panel g v2 - gene-level violin plots (no composite score)
THIS_DIR <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(patchwork)})

BASE <- 8.5; TICK <- BASE - 1.2; LEG <- BASE - 1.7
GROUP_ORDER <- c("N", "C", "LC")
GCOLOR <- c(N = "#4C72B0", C = "#DD8452", LC = "#55A868")

th <- theme_classic(base_size = BASE) +
  theme(axis.text.x = element_text(size = TICK, colour = "black"),
        axis.text.y = element_text(size = TICK - 0.8, colour = "black"),
        axis.title = element_text(size = BASE - 1.0),
        axis.line = element_line(linewidth = 0.35),
        axis.ticks = element_line(linewidth = 0.35),
        strip.background = element_blank(),
        strip.text = element_text(size = LEG, face = "bold", margin = margin(0, 0, 1, 0)),
        plot.title = element_text(size = BASE - 0.8, face = "bold", hjust = 0),
        plot.margin = margin(2, 3, 1, 1),
        panel.spacing.x = unit(1.6, "mm"))

star <- function(q) ifelse(is.na(q), "", ifelse(q < 0.001, "***",
                          ifelse(q < 0.01, "**", ifelse(q < 0.05, "*", ""))))

viol <- function(df, genes, ttl, nlab) {
  d <- df[, c("group", genes)]
  long <- tidyr::pivot_longer(d, cols = all_of(genes), names_to = "gene", values_to = "expr")
  long$gene <- factor(long$gene, levels = genes)
  long$group <- factor(long$group, levels = GROUP_ORDER)

  ## BH-corrected LC vs C per gene
  st <- long %>% group_by(gene) %>% summarise(
    p = suppressWarnings(wilcox.test(expr[group == "LC"], expr[group == "C"])$p.value),
    ymax = max(expr), .groups = "drop") %>%
    mutate(q = p.adjust(p, "BH"), lab = star(q),
           y = ymax * 1.06 + 0.02)

  ggplot(long, aes(group, expr, fill = group)) +
    geom_violin(scale = "width", trim = TRUE, width = 0.80, linewidth = 0.20,
                colour = "grey35") +
    geom_boxplot(width = 0.16, outlier.shape = NA, fill = NA,
                 linewidth = 0.18, colour = "grey25") +
    geom_text(data = st, aes(x = 2.5, y = y, label = lab), inherit.aes = FALSE,
              size = 2.3, vjust = 0) +
    facet_wrap(~ gene, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = GCOLOR, guide = "none") +
    labs(title = ttl, subtitle = nlab, x = NULL, y = "log1p-normalized expression") +
    th + theme(plot.subtitle = element_text(size = LEG - 0.3, colour = "grey30"))
}

nk <- read.csv(file.path(THIS_DIR, "data", "nk_panelg_genes.csv"), stringsAsFactors = FALSE)
gd <- read.csv(file.path(THIS_DIR, "data", "gdt_panelg_genes.csv"), stringsAsFactors = FALSE)

NK <- c("Ccl5", "Gzmb", "Prf1", "Tigit", "Klrc1", "Pdcd1", "Havcr2")
GD <- c("Il17a", "Cxcl10", "Pdcd1")

nk_n <- paste(sprintf("%s %d", GROUP_ORDER, as.integer(table(factor(nk$group, GROUP_ORDER)))), collapse = " / ")
gd_n <- paste(sprintf("%s %d", GROUP_ORDER, as.integer(table(factor(gd$group, GROUP_ORDER)))), collapse = " / ")

p1 <- viol(nk, NK, "NK cells", nk_n)
p2 <- viol(gd, GD, "gdT cells", gd_n)

p <- (p1 / p2) + plot_layout(heights = c(1, 1))
ggsave(file.path(THIS_DIR, "g_innate_genes_candidate.png"), p,
       width = 3.85, height = 2.42, dpi = 600, bg = "white")
ggsave(file.path(THIS_DIR, "g_innate_genes_candidate.pdf"), p,
       width = 3.85, height = 2.42, bg = "white", device = cairo_pdf)
cat("wrote g_innate_genes_candidate.*\n")
'''
p = r"C:\Users\ZYB\Documents\BaiduSyncdisk\LACO-stim文章\For Submitting (2026-10-08)\bioRxiv submitting\Final versions\10.19\Figure5_pub_v2\panel_g_genes.R"
open(p, "w", encoding="utf-8").write(R)
print("written", p)
