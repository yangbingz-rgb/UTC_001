###############################################################################
# Extended Data Fig. 5 -- panels a, b, g, i  (data-driven, R)
#
# Same typographic standard as Figure 5: every panel is rendered at the exact
# size it occupies in the assembled ED figure, with a single 8.5 pt base font.
# Panel letters are added later by the assembler.
#
# sources
#   a : laco_exp1_cd8t_velocity.h5ad (obs: group, state, stem_minus_tex)
#   b : CLEAN_CD8_naiveroot_percell.csv  (Monocle3 pseudotime, 2,416 CD8 cells)
#   g : cellchat_matched_pathway_strength.csv + S7d_percell_genes.csv
#   i : fig5j_scores_allDC.csv (995 MC38 DC)
###############################################################################

HERE <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
ROOT <- normalizePath(file.path(HERE, ".."), winslash = "/")
DAT  <- file.path(HERE, "data")
OUT  <- file.path(HERE, "panels")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork)
})

BASE <- 9.8
TICK <- BASE - 1
LEG  <- BASE - 1.9

GROUP_ORDER <- c("N", "C", "LC")
GCOLOR <- c(N = "#4C72B0", C = "#DD8452", LC = "#55A868")

th <- theme_classic(base_size = BASE) +
  theme(axis.text  = element_text(colour = "black", size = TICK),
        axis.title = element_text(size = BASE),
        axis.line  = element_line(linewidth = 0.4),
        axis.ticks = element_line(linewidth = 0.4),
        plot.title = element_text(size = BASE, face = "bold", hjust = 0),
        legend.text = element_text(size = LEG),
        legend.key.size = unit(2.4, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"),
        plot.margin = margin(3, 4, 2, 1))

save_panel <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 600, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, bg = "white", device = cairo_pdf)
  cat(sprintf("   %-16s %.2f x %.2f in\n", name, w, h))
}

read_obs <- function(path, cols) {
  f <- hdf5r::H5File$new(path, mode = "r"); on.exit(try(f$close_all(), silent = TRUE))
  obsg <- f[["obs"]]; allcn <- names(obsg)
  idxn <- tryCatch(hdf5r::h5attr(obsg, "_index"), error = function(e) allcn[1])
  use  <- unique(c(intersect(cols, allcn), idxn))
  out <- list()
  for (cn in use) {
    node <- obsg[[cn]]
    out[[cn]] <- if (inherits(node, "H5Group") && "categories" %in% names(node)) {
      cats <- node[["categories"]][]; codes <- node[["codes"]][]
      ifelse(codes < 0, NA_character_, cats[codes + 1L])
    } else if (inherits(node, "H5Group") && "values" %in% names(node)) {
      v <- node[["values"]][]
      if ("mask" %in% names(node)) v[as.logical(node[["mask"]][])] <- NA
      v
    } else node[]
  }
  m <- as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
  rownames(m) <- as.character(m[[idxn]]); m
}

p_star <- function(p) ifelse(is.na(p), "ns",
                      ifelse(p < 0.0001, "****",
                      ifelse(p < 0.001, "***",
                      ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))))

## ===================================================================== a
cat("panel a\n")
cd8 <- read_obs(file.path("C:/Users/ZYB/biomn/data", "laco_exp1_cd8t_velocity.h5ad"),
                c("group", "state", "stem_minus_tex"))
cd8 <- cd8[cd8$group %in% GROUP_ORDER, ]
cd8$group <- factor(cd8$group, levels = GROUP_ORDER)
cd8$stem_minus_tex <- as.numeric(cd8$stem_minus_tex)

pw <- list()
cmb <- list(c("N", "C"), c("N", "LC"), c("C", "LC"))
for (i in seq_along(cmb)) {
  x <- cd8$stem_minus_tex[cd8$group == cmb[[i]][1]]
  y <- cd8$stem_minus_tex[cd8$group == cmb[[i]][2]]
  pw[[i]] <- data.frame(g1 = cmb[[i]][1], g2 = cmb[[i]][2],
                        p = suppressWarnings(wilcox.test(x, y)$p.value))
}
pw <- bind_rows(pw); pw$q <- p.adjust(pw$p, "BH")
pw$lab <- p_star(pw$q)
cat("   a boxplot pairwise (BH q):", paste(pw$g1, pw$g2, signif(pw$q, 2), sep = ":", collapse = " "), "\n")

ymax <- max(cd8$stem_minus_tex, na.rm = TRUE)
pa_l <- ggplot(cd8, aes(group, stem_minus_tex, fill = group)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60", linewidth = 0.3) +
  geom_boxplot(width = 0.62, outlier.size = 0.25, outlier.alpha = 0.35,
               linewidth = 0.32) +
  scale_fill_manual(values = GCOLOR, guide = "none") +
  annotate("segment", x = 1, xend = 2, y = ymax * 1.05, yend = ymax * 1.05,
           linewidth = 0.3) +
  annotate("segment", x = 1, xend = 1, y = ymax * 1.02, yend = ymax * 1.05, linewidth = 0.3) +
  annotate("segment", x = 2, xend = 2, y = ymax * 1.02, yend = ymax * 1.05, linewidth = 0.3) +
  annotate("text", x = 1.5, y = ymax * 1.08, label = pw$lab[1], size = 2.9) +
  annotate("segment", x = 1, xend = 3, y = ymax * 1.20, yend = ymax * 1.20, linewidth = 0.3) +
  annotate("segment", x = 1, xend = 1, y = ymax * 1.17, yend = ymax * 1.20, linewidth = 0.3) +
  annotate("segment", x = 3, xend = 3, y = ymax * 1.17, yend = ymax * 1.20, linewidth = 0.3) +
  annotate("text", x = 2, y = ymax * 1.23, label = pw$lab[2], size = 2.9) +
  labs(x = NULL, y = "Stemness - exhaustion axis score") +
  th + theme(plot.margin = margin(3, 3, 2, 1))

# state composition, raw annotation incl. "Other"
st_order <- c("Naive", "Tpex", "Effector", "Tex", "Other")
st_col <- c(Naive = "#8E44AD", Tpex = "#2E86C1", Effector = "#229954",
            Tex = "#C0392B", Other = "#B0B0B0")
sc <- cd8 %>% count(group, state) %>% group_by(group) %>%
  mutate(pct = 100 * n / sum(n)) %>% ungroup() %>%
  mutate(group = factor(group, levels = GROUP_ORDER),
         state = factor(state, levels = rev(st_order)))
pa_r <- ggplot(sc, aes(group, pct, fill = state)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.18) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 100.001), breaks = c(0, 50, 100)) +
  scale_fill_manual(values = st_col, name = NULL,
                    guide = guide_legend(ncol = 1)) +
  labs(x = NULL, y = "% of CD8+ T cells") + th

save_panel(pa_l + pa_r + plot_layout(widths = c(1, 0.92)), "a_stemness_state", 4.15, 2.40)

## ===================================================================== b
cat("panel b\n")
pt <- read.csv(file.path(DAT, "CLEAN_CD8_naiveroot_percell.csv"))
pt$group <- factor(pt$group, levels = GROUP_ORDER)
nb <- table(pt$group)[GROUP_ORDER]
cat("   b n by group:", paste(names(nb), nb, sep = "=", collapse = " "), "\n")
leg_lab <- sprintf("%s (n=%d)", GROUP_ORDER, as.integer(nb))
BCOL <- c(N = "#6E7B8B", C = "#2E86C1", LC = "#C0392B")

# per-group density, each scaled to its own maximum (as in the original figure)
dens <- do.call(rbind, lapply(GROUP_ORDER, function(g) {
  x <- pt$pt[pt$group == g]
  d <- density(x, adjust = 1.1, from = 0, to = 10, n = 512)
  data.frame(group = g, x = d$x, y = d$y / max(d$y))
}))
dens$group <- factor(dens$group, levels = GROUP_ORDER)

pb <- ggplot(dens, aes(x, y, colour = group, fill = group)) +
  annotate("rect", xmin = 0, xmax = 5.5, ymin = 0, ymax = Inf,
           fill = "grey92", alpha = 0.55) +
  annotate("text", x = 2.4, y = 1.02, label = "stem-like",
           size = 2.9, fontface = "italic", colour = "grey35") +
  geom_ribbon(aes(ymin = 0, ymax = y), alpha = 0.22, colour = NA) +
  geom_line(linewidth = 0.55) +
  scale_x_continuous(limits = c(0, 10), breaks = seq(0, 10, 2), expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 1.12)) +
  scale_colour_manual(values = BCOL, labels = leg_lab, name = "Group") +
  scale_fill_manual(values = BCOL, labels = leg_lab, name = "Group") +
  labs(x = "Monocle3 pseudotime", y = "Cell density\n(normalized per group)") +
  th + theme(legend.position = "top",
             legend.direction = "horizontal",
             legend.title = element_text(size = LEG),
             legend.margin = margin(0, 0, 1, 0),
             legend.box.spacing = unit(1, "mm"),
             plot.margin = margin(2, 3, 2, 1))
save_panel(pb, "b_pseudotime", 3.15, 2.40)

## ===================================================================== g
cat("panel g\n")
key <- c("MHC-I", "MHC-II", "GALECTIN", "PD-L1", "CXCL", "ADGRE", "CD86")
ms <- read.csv(file.path(DAT, "cellchat_matched_pathway_strength.csv"))
ms <- ms[ms$pathway %in% key, ]
ms$pathway <- factor(ms$pathway, levels = key)
long <- ms %>% select(pathway, N, C, LC) %>%
  pivot_longer(-pathway, names_to = "group", values_to = "strength") %>%
  mutate(group = factor(group, levels = GROUP_ORDER))

pg_l <- ggplot(long, aes(pathway, strength, fill = group)) +
  geom_col(position = position_dodge(0.78), width = 0.74,
           colour = "black", linewidth = 0.14) +
  scale_y_log10(limits = c(0.1, 40), breaks = 10^c(-1, 0, 1),
                expand = expansion(mult = c(0, 0.04))) +
  scale_fill_manual(values = GCOLOR, name = NULL) +
  annotate("text", x = 0.55, y = 33, hjust = 0, size = 2.5, colour = "grey25",
           label = "C \u2191\u2191 vs baseline; LC \u2248 baseline;\nGalectin < baseline") +
  labs(x = NULL, y = "Pathway interaction strength\n(composition-matched, log scale)") +
  th + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = LEG + 0.4),
             legend.position = c(0.93, 0.92),
             legend.background = element_rect(fill = "white", colour = NA))

# per-cell changes: macrophage (M\u03c6) and T-cell compartments
s7d <- read.csv(file.path(DAT, "S7d_percell_genes.csv"))
gm <- s7d[s7d$compartment == "Myeloid" & s7d$subset == "Macrophage", ]
gt <- s7d[s7d$compartment == "T cells", ]

mk <- c("H2-Ab1", "H2-Eb1", "H2-Aa", "Cd74", "Lgals9", "Cd274", "Ptgs2")
tk <- c("Pdcd1", "Cd274", "Lgals9", "Ptgs2", "Ptger2")

rr <- bind_rows(
  gm %>% filter(gene %in% mk) %>% mutate(row = paste0(gene, "  (M\u03c6)")) %>%
    arrange(match(gene, mk)),
  gt %>% filter(gene %in% tk) %>% mutate(row = paste0(gene, "  (T)")) %>%
    arrange(match(gene, tk))
)
rr$row <- factor(rr$row, levels = rev(rr$row))
rr$y <- as.numeric(rr$row)
rl <- rr %>% select(row, y, dN = delta_LC_minus_N, dC = delta_LC_minus_C,
                    qN = q_LC_vs_N, qC = q_LC_vs_C) %>%
  pivot_longer(c(dN, dC), names_to = "contrast", values_to = "delta") %>%
  mutate(q = ifelse(contrast == "dN", qN, qC),
         contrast = factor(ifelse(contrast == "dN", "LC - N", "LC - C"),
                           levels = c("LC - N", "LC - C")))

sep_y <- length(mk) + 0.5
pg_r <- ggplot(rl, aes(x = delta, y = y, colour = contrast)) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = 2, colour = "grey82", linewidth = 0.25) +
  geom_hline(yintercept = sep_y, linetype = 3, colour = "grey55", linewidth = 0.3) +
  geom_segment(aes(x = 0, xend = delta, y = y, yend = y), linewidth = 0.28, alpha = 0.55) +
  geom_point(size = 1.5, alpha = 0.95) +
  geom_text(data = subset(rl, q < 0.05), aes(label = "*"), vjust = -0.85,
            size = 3.0, show.legend = FALSE) +
  scale_y_continuous(breaks = rr$y, labels = as.character(rr$row),
                     expand = expansion(add = 0.7)) +
  scale_colour_manual(values = c("LC - N" = "#2E86C1", "LC - C" = "#DD8452"), name = NULL) +
  labs(x = "\u0394 log1p-CPM (per cell)", y = NULL) +
  th + theme(axis.text.y = element_text(size = LEG - 0.6),
             legend.position = "bottom",
             panel.grid.major.y = element_blank())

save_panel(pg_l + pg_r + plot_layout(widths = c(1, 1.05)), "g_cellchat", 6.90, 3.10)

## ===================================================================== i
cat("panel i\n")
dc <- read.csv(file.path(DAT, "fig5j_scores_allDC.csv"))
dc$group <- factor(dc$group, levels = GROUP_ORDER)
mods <- c(CrossPresentation_Core = "Cross-presentation\ncore",
          cDC1_Identity          = "cDC1 identity",
          MHCII_Presentation     = "MHC-II",
          DCLicensing_Costim     = "DC licensing /\ncostim",
          NegReg_Tolerogenic     = "Tolerogenic /\nneg. regulators",
          TLR_IFN_Sensing        = "TLR / IFN\nsensing")

brk <- list()
for (m in names(mods)) {
  for (e in list(c("C", "N"), c("LC", "N"))) {
    x <- dc[[m]][dc$group == e[1]]; y <- dc[[m]][dc$group == e[2]]
    brk[[length(brk) + 1]] <- data.frame(module = m, g1 = e[1], g2 = e[2],
      p = suppressWarnings(wilcox.test(x, y)$p.value))
  }
}
brk <- bind_rows(brk); brk$lab <- p_star(brk$p)
cat("   i contrasts:\n"); print(brk[, c("module", "g1", "g2", "p", "lab")])

pi <- ggplot(dc %>% select(all_of(names(mods)), group) %>%
               pivot_longer(-group, names_to = "module", values_to = "score"),
             aes(group, score, fill = group)) +
  geom_boxplot(width = 0.6, outlier.size = 0.25, outlier.alpha = 0.35,
               linewidth = 0.3) +
  facet_wrap(~ factor(module, levels = names(mods)), scales = "free_y", nrow = 2,
             labeller = as_labeller(mods)) +
  scale_fill_manual(values = GCOLOR, guide = "none") +
  labs(x = NULL, y = "Module score") +
  th + theme(strip.text = element_text(size = LEG + 0.4, face = "bold"),
             panel.spacing = unit(2, "mm"))
save_panel(pi, "i_dc_modules", 6.90, 2.50)

cat("\npanels written to", OUT, "\n")
