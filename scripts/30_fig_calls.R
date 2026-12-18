# =============================================================================
# 30_fig_calls.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: main Fig. 7, what a user of CellChat v2 or COMMOT reads (significance calls and the top of the ranking), in the AD cortex and in
#   the breast cancer tutorial section; 600 dpi PNG and PDF, 180 mm wide.
#   a  AD cortex: per cell-type pair, real-pair call rate minus decoy call rate, for each decoy type.
#   b  AD cortex: share of documented (real) pairs among the k top-ranked tests of each section, against their share among all tests (1/7).
#   c  AD cortex: pair types among the 10 top-ranked tests of each section, against their share among all tests.
#   d  Tutorial section: fraction of tests called significant, for real pairs and each decoy type.
#   e  Tutorial section: as a.
#   f  Tutorial section: as b.
#   Plotted values are checked against the tables of scripts 28 and 29 (any mismatch stops the script).
# Input: PROJ_DIR/results/28_tutorial_ccc/, PROJ_DIR/results/29_call_level/.
# Output: figure and plotting data under PROJ_DIR/results/30_fig_calls/; log.
# Environment: R 4.2 or later with ggplot2 and patchwork. Run the whole script with the Source button; under a minute.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
RES_DIR  <- file.path(PROJ_DIR, "results")
OUT_DIR  <- file.path(RES_DIR, "30_fig_calls")
LOG_DIR  <- file.path(PROJ_DIR, "logs")
FIG_W <- 180   # mm
FIG_H <- 175   # mm
DPI   <- 600

for (d in c(OUT_DIR, LOG_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("Could not create directory; check that the path is writable: ", d)
  }
}
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "30_fig_calls_%Y%m%d_%H%M%S.log"))
LOG_CON <- file(LOG_FILE, open = "a", encoding = "UTF-8")
log_msg <- function(...) {
  txt <- paste0(format(Sys.time(), "[%H:%M:%S] "), paste0(..., collapse = ""), "\n")
  cat(txt)
  cat(txt, file = LOG_CON)
  flush(LOG_CON)
}
check <- function(cond, what) {
  if (!isTRUE(cond)) {
    log_msg("Check FAILED: ", what)
    close(LOG_CON)
    stop("Check failed: ", what)
  }
  log_msg("Check passed: ", what)
}
log_msg("Log file: ", LOG_FILE)
log_msg("R version: ", R.version.string)
for (p in c("ggplot2", "patchwork")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    close(LOG_CON)
    stop("Package ", p, " is required")
  }
  log_msg("  ", p, " ", as.character(packageVersion(p)))
}
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
FONT <- "Arial"   # Arial on Windows; its metric equivalent (Liberation Sans) elsewhere
update_geom_defaults("text", list(family = FONT))
rd <- function(...) {
  f <- file.path(RES_DIR, ...)
  if (!file.exists(f)) {
    close(LOG_CON)
    stop("Input not found: ", f, " (run scripts 28 and 29 first)")
  }
  read.csv(f, stringsAsFactors = FALSE)
}

# ---- Style (as in scripts 15 and 18-20; smallest text 7 pt at 180 mm) ---------------
TYPES   <- c("real", "swap_receptor", "swap_ligand", "matched", "homophilic")
TY_COL  <- c(real = "#000000", swap_receptor = "#0072B2", swap_ligand = "#D55E00", matched = "#009E73", homophilic = "#999999")
TY_LAB  <- c(real = "Real", swap_receptor = "Receptor-\nswapped", swap_ligand = "Ligand-\nswapped", matched = "Expression-\nmatched", homophilic = "Self-pair")
TY_ABB  <- c(real = "Real", swap_receptor = "RS", swap_ligand = "LS", matched = "EM", homophilic = "Self")
MET_COL <- c("CellChat v2" = "#7B3294", "COMMOT" = "#E08214")
MET_SHP <- c("CellChat v2" = 16, "COMMOT" = 17)
AD <- "AD cortex"; TU <- "Breast cancer tutorial"
th <- theme_classic(base_size = 8, base_family = FONT) +
  theme(axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 8),
        strip.background = element_blank(), strip.text = element_text(size = 8),
        legend.key.size = unit(3, "mm"), legend.title = element_blank(), legend.text = element_text(size = 7),
        legend.background = element_blank(),
        plot.title = element_text(size = 8, hjust = 0), plot.tag = element_text(face = "bold", size = 10))

# ---- Data ---------------------------------------------------------------------------
tk  <- rd("29_call_level", "29_topk_per_section.csv")
tks <- rd("29_call_level", "29_topk_summary.csv")
tty <- rd("29_call_level", "29_topk_pair_types.csv")
cpd <- rd("29_call_level", "29_call_cell_type_pairs.csv")
ct  <- rd("29_call_level", "29_call_tests.csv")
tk  <- tk[tk$scope == "all tests", ]
tks <- tks[tks$scope == "all tests", ]
check(all(c(AD, TU) %in% tks$dataset), "top-k summaries for both datasets")
check(all(abs(tk$expected_share - 1 / 7) < 1e-9), "real pairs are one in seven of the tests of every section in both datasets")

# b, f: top-k share of real pairs
topk_panel <- function(ds, ttl, legend) {
  d <- tk[tk$dataset == ds, ]
  d$k_lab <- factor(paste("Top", d$k), levels = paste("Top", c(10, 20, 50)))
  m <- aggregate(share_real ~ method + k, d, mean)
  m$k_lab <- factor(paste("Top", m$k), levels = levels(d$k_lab))
  for (i in seq_len(nrow(m))) {
    ref <- tks$share_real[tks$dataset == ds & tks$method == m$method[i] & tks$k == m$k[i]]
    check(abs(ref - m$share_real[i]) < 1e-12, paste0(ds, ", ", m$method[i], ", top ", m$k[i], ": plotted mean equals Table S19 (", round(ref, 3), ")"))
  }
  one <- length(unique(d$section)) == 1
  p <- ggplot(d, aes(k_lab, share_real, colour = method, shape = method)) +
    geom_hline(yintercept = 1 / 7, linetype = "dashed", colour = "grey40", linewidth = 0.4)
  if (!one) {
    p <- p + geom_point(position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.7, seed = 1), size = 0.6, alpha = 0.35)
  }
  p <- p + geom_point(data = m, position = position_dodge(width = 0.7), size = 2.4) +
    scale_colour_manual(values = MET_COL) + scale_shape_manual(values = MET_SHP) +
    scale_y_continuous(labels = function(v) paste0(100 * v, "%"), limits = c(0, NA), expand = expansion(mult = c(0.02, 0.08))) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = "Documented pairs among\nthe top-ranked tests", title = ttl) + th
  if (legend) p else p + guides(colour = "none", shape = "none")
}
pa <- topk_panel(AD, "AD cortex: top of the ranking (37 sections)", TRUE)
pf <- topk_panel(TU, "Tutorial section: top of the ranking", FALSE)

# c: pair types among the top 10 (AD cortex)
db <- tty[tty$dataset == AD & tty$k == 10, ]
check(abs(sum(db$share_of_top[db$method == "CellChat v2"]) - 1) < 1e-9 && abs(sum(db$share_of_top[db$method == "COMMOT"]) - 1) < 1e-9,
      "panel c: pair-type shares of the top 10 sum to one for each method")
db$dtype <- factor(db$dtype, levels = TYPES)
pb <- ggplot(db, aes(dtype)) +
  geom_col(aes(y = share_of_all_tests), fill = "grey85", width = 0.75) +
  geom_point(aes(y = share_of_top, colour = dtype), size = 2.2) +
  facet_wrap(~method, nrow = 1) +
  scale_colour_manual(values = TY_COL, guide = "none") +
  scale_x_discrete(labels = TY_ABB) +
  scale_y_continuous(labels = function(v) paste0(100 * v, "%"), limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Share of tests", title = "AD cortex: pair types in the top 10") + th

# a, e: real minus decoy call rate per cell-type pair, by decoy type
cp_panel <- function(ds, ttl) {
  d <- cpd[cpd$dataset == ds & cpd$decoys %in% c("swap_receptor", "swap_ligand", "matched"), ]
  d$dtype <- factor(d$decoys, levels = c("swap_receptor", "swap_ligand", "matched"))
  s <- ct[ct$dataset == ds & ct$decoys %in% levels(d$dtype), ]
  for (i in seq_len(nrow(s))) {
    v <- d$real_minus_decoy_call_rate[d$method == s$method[i] & d$decoys == s$decoys[i]]
    check(sum(v > 0) == s$cp_real_more[i] && sum(v < 0) == s$cp_real_fewer[i],
          paste0(ds, ", ", s$method[i], ", ", s$decoys[i], ": plotted cell-type pairs (", sum(v > 0), " higher, ", sum(v < 0), " lower) equal Table S18"))
  }
  s$dtype <- factor(s$decoys, levels = levels(d$dtype))
  s$lab <- paste0(s$cp_real_more, ":", s$cp_real_fewer)
  pd <- position_dodge(width = 0.75)
  ggplot(d, aes(dtype, real_minus_decoy_call_rate, colour = method, shape = method)) +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
    geom_point(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75, seed = 2), size = 0.9, alpha = 0.7) +
    stat_summary(aes(group = method), fun = median, geom = "crossbar", width = 0.32, linewidth = 0.3, position = pd, show.legend = FALSE) +
    geom_text(data = s, aes(x = dtype, y = Inf, label = lab, colour = method, group = method), position = pd, vjust = 1.1, size = 7 / .pt,
              show.legend = FALSE, inherit.aes = FALSE) +
    scale_colour_manual(values = MET_COL, guide = "none") + scale_shape_manual(values = MET_SHP, guide = "none") +
    scale_x_discrete(labels = TY_LAB[levels(d$dtype)]) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    labs(x = NULL, y = "Real minus decoy call rate\n(per cell-type pair)", title = ttl) + th
}
pc <- cp_panel(AD, "AD cortex: significance calls (30 cell-type pairs)")
pe <- cp_panel(TU, "Tutorial section: significance calls (17 cell-type pairs)")

# d: tutorial call rates by pair type
s28 <- rbind(cbind(method = "CellChat v2", rd("28_tutorial_ccc", "28_cellchat_summary.csv")),
             cbind(method = "COMMOT", rd("28_tutorial_ccc", "28_commot_summary.csv")))
st <- ct[ct$dataset == TU & ct$decoys == "all decoys", ]
dd <- do.call(rbind, lapply(seq_len(nrow(st)), function(i) {
  data.frame(method = st$method[i], dtype = c("real", "swap_receptor", "swap_ligand", "matched"),
             rate = c(st$call_rate_real[i], st$call_rate_swap_receptor[i], st$call_rate_swap_ligand[i], st$call_rate_matched[i]))
}))
for (m in unique(dd$method)) {
  ref <- s28[s28$method == m, ]
  for (tp in c("swap_ligand", "swap_receptor", "matched")) {
    check(abs(ref$sig_rate_decoy[ref$decoy_type == tp] - dd$rate[dd$method == m & dd$dtype == tp]) < 1e-12,
          paste0("panel d, ", m, ", ", tp, ": call rate equals the script 28 summary"))
  }
  check(abs(ref$sig_rate_real[1] - dd$rate[dd$method == m & dd$dtype == "real"]) < 1e-12, paste0("panel d, ", m, ", real: call rate equals the script 28 summary"))
}
dd$dtype <- factor(dd$dtype, levels = TYPES[1:4])
pd_ <- ggplot(dd, aes(dtype, rate, fill = dtype)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * rate)), vjust = -0.3, size = 7 / .pt) +
  facet_wrap(~method, nrow = 1) +
  scale_fill_manual(values = TY_COL, guide = "none") +
  scale_x_discrete(labels = TY_ABB) +
  scale_y_continuous(labels = function(v) paste0(100 * v, "%"), expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Tests called significant", title = "Tutorial section: calls by pair type") + th

layout <- "
AAABB
CCCDD
EEEFF
"
fig <- (pc + pa + pb + pd_ + pe + pf + plot_layout(design = layout, guides = "collect") + plot_annotation(tag_levels = "a")) &
  theme(legend.position = "bottom")
ggsave(file.path(OUT_DIR, "fig_calls.png"), fig, width = FIG_W, height = FIG_H, units = "mm", dpi = DPI, bg = "white")
ggsave(file.path(OUT_DIR, "fig_calls.pdf"), fig, width = FIG_W, height = FIG_H, units = "mm", device = cairo_pdf)
log_msg("Saved fig_calls.png / .pdf (", FIG_W, " x ", FIG_H, " mm, ", DPI, " dpi)")
write.csv(cpd[cpd$dataset == AD, ], file.path(OUT_DIR, "fig_calls_a_data.csv"), row.names = FALSE)
write.csv(tk[tk$dataset == AD, ], file.path(OUT_DIR, "fig_calls_b_data.csv"), row.names = FALSE)
write.csv(db, file.path(OUT_DIR, "fig_calls_c_data.csv"), row.names = FALSE)
write.csv(dd, file.path(OUT_DIR, "fig_calls_d_data.csv"), row.names = FALSE)
write.csv(cpd[cpd$dataset == TU, ], file.path(OUT_DIR, "fig_calls_e_data.csv"), row.names = FALSE)
write.csv(tk[tk$dataset == TU, ], file.path(OUT_DIR, "fig_calls_f_data.csv"), row.names = FALSE)
log_msg("Done.")
close(LOG_CON)
