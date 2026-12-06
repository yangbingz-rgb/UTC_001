# --- Chinese/CJK plot text via showtext (see cjk_setup.R) ---
source("C:/Users/ZYB/biomn/scripts/cjk_setup.R")
suppressPackageStartupMessages({library(ggplot2)})
D  <- "C:/Users/ZYB/biomn/data/laco_cd8_monocle3/MAY_DATASET"
WS <- "C:/Users/ZYB/.openclaw/workspace/tmp/laco_cd8/MAY"
GCOL <- c(N="#737373", C="#6BAED6", LC="#D1495B")

mk <- function(fn, title) {
  df <- read.csv(file.path(D, fn))
  df$group <- factor(df$group, levels = c("N","C","LC"))
  ggplot(df, aes(x = pt, y = Tcf7, color = group, fill = group)) +
    geom_smooth(method = "loess", span = 0.45, se = TRUE, alpha = 0.15, linewidth = 1.2) +
    scale_color_manual(values = GCOL) + scale_fill_manual(values = GCOL) +
    coord_cartesian(ylim = c(0, 1.05)) +
    labs(title = title, x = "Pseudotime (path length)",
         y = "Tcf7 (log-normalized)", color = "Group", fill = "Group") +
    theme_bw(base_size = 13)
}
p1 <- mk("ORIG_lymphoid_Cd4root_percell.csv",
         "ORIGINAL: lymphoid gate, root = Cd4-high cluster")
p2 <- mk("CLEAN_CD8_naiveroot_percell.csv",
         "CLEAN: CD3+CD8+ gate, root = most naive CD8")

if (!requireNamespace("patchwork", quietly = TRUE)) install.packages("patchwork", repos="https://cloud.r-project.org")
library(patchwork)
fig <- p1 + p2 + plot_annotation(
  title = "May dataset: the Tcf7 mid-trajectory hump REQUIRES the Cd4 root + lymphoid gate",
  tag_levels = "A",
  theme = theme(plot.title = element_text(face = "bold", size = 13)))
ggsave(file.path(D, "FIG_MAY_orig_vs_clean.png"), fig, width = 14, height = 5.4, dpi = 250)
ggsave(file.path(WS,"FIG_MAY_orig_vs_clean.png"), fig, width = 14, height = 5.4, dpi = 250)
cat("saved FIG_MAY_orig_vs_clean.png\n")
