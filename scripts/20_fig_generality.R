# =============================================================================
# 20_fig_generality.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: main Fig. 6 (generality: cellular-resolution Stereo-seq and two other inference principles, CellChat v2 and COMMOT), 600 dpi PNG + PDF, 180 mm wide.
#   a  Stereo-seq: correlation of real-pair activity with each decoy type's activity (both kernels).
#   b  Stereo-seq: correlation of activity with receptor expression; coefficient of variation of ligand supply (both kernels).
#   c  Stereo-seq: replacement design - median ΔR² (real - decoy) per cell-type pair (both kernels).
#   d  CellChat v2 spatial mode: fraction significant for real pairs and each decoy type (section x pair).
#   e  CellChat v2: mean fraction of same-position decoys out-scored by the real pair in probability (95% CI).
#   f  COMMOT: fraction significant for real pairs and each decoy type (section x pair).
#   g  COMMOT: mean fraction of same-position decoys out-scored by the real pair (95% CI).
#   h  COMMOT: correlation of received signal with the real pair's received signal (by decoy type).
#   Numbers in the figure are checked item by item against the summary tables of 16, 17 and 23 (any mismatch stops the script).
# Input: result tables under PROJ_DIR/results/16_stereoseq/, 17_cellchat/ and 23_commot/.
# Output: figures and plotting data tables under PROJ_DIR/results/20_fig_generality/; log.
# Environment: Windows + RStudio. Run the whole script with the Source button; about 1 minute.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "20_fig_generality")
RES_DIR  <- file.path(PROJ_DIR, "results")
IN <- c(m16 = "16_stereoseq/16_mechanism_per_edge.csv", ms16 = "16_stereoseq/16_mechanism_summary.csv",
        r16 = "16_stereoseq/16_replacement_per_model.csv", rs16 = "16_stereoseq/16_replacement_summary.csv",
        qc16 = "16_stereoseq/16_sample_qc_celltypes.csv",
        n17 = "17_cellchat/17_cellchat_per_section_pair.csv", e17 = "17_cellchat/17_cellchat_per_edge.csv", s17 = "17_cellchat/17_cellchat_summary.csv",
        n23 = "23_commot/23_commot_per_section_pair.csv", e23 = "23_commot/23_commot_per_edge.csv", s23 = "23_commot/23_commot_summary.csv",
        m23 = "23_commot/23_commot_mechanism_per_edge.csv", ms23 = "23_commot/23_commot_mechanism_summary.csv")
FIG_W <- 180   # mm
DPI   <- 600

for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, OUT_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "20_fig_generality_%Y%m%d_%H%M%S.log"))

while (sink.number() > 0) sink()
LOG_CON <- file(LOG_FILE, open = "a", encoding = "UTF-8")
LOG_STATE <- new.env()
LOG_STATE$on <- TRUE

log_write <- function(txt) {
  if (isTRUE(LOG_STATE$on)) {
    cat(txt, file = LOG_CON)
    flush(LOG_CON)
  }
}

log_close <- function() {
  if (isTRUE(LOG_STATE$on)) {
    LOG_STATE$on <- FALSE
    while (sink.number() > 0) sink()
    close(LOG_CON)
  }
  options(error = NULL)
}

sink(LOG_CON, split = TRUE)
globalCallingHandlers(NULL)
globalCallingHandlers(
  message = function(m) log_write(conditionMessage(m)),
  warning = function(w) log_write(paste0("[警告] ", conditionMessage(w), "\n"))
)
options(error = function() {
  log_write(paste0("[错误] ", geterrmessage()))
  log_close()
})

log_msg <- function(...) {
  cat(format(Sys.time(), "[%H:%M:%S] "), paste0(..., collapse = ""), "\n", sep = "")
}

check <- function(cond, what) {
  if (!isTRUE(cond)) {
    stop("核对不通过：", what)
  }
  log_msg("核对通过：", what)
}

log_msg("日志文件：", LOG_FILE)
log_msg("R 版本：", R.version.string)
for (p in c("ggplot2", "patchwork")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("缺少 R 包 ", p)
  log_msg("  ", p, " ", as.character(packageVersion(p)))
}
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
for (f in IN) {
  if (!file.exists(file.path(RES_DIR, f))) stop("找不到 ", f, "（需先运行 16、17、23 号脚本）")
}
rd <- function(k) read.csv(file.path(RES_DIR, IN[k]), check.names = FALSE, stringsAsFactors = FALSE)

DEC_COL <- c(swap_ligand = "#D55E00", swap_receptor = "#0072B2", matched = "#009E73", homophilic = "#999999")
DEC_LAB <- c(swap_ligand = "Ligand\nswapped", swap_receptor = "Receptor\nswapped", matched = "Expression-\nmatched genes", homophilic = "Homophilic\nself-pair")
DEC_SHORT <- c(swap_ligand = "Ligand\nswap", swap_receptor = "Receptor\nswap", matched = "Matched\ngenes", homophilic = "Homo-\nphilic")
DEC_ROT <- c(swap_ligand = "Ligand swap", swap_receptor = "Receptor swap", matched = "Matched genes", homophilic = "Self-pair decoys")
th_rot <- theme(axis.text.x = element_text(angle = 40, hjust = 1, vjust = 1))
KER_COL <- c("stMLnet_1/d" = "#7F7F7F", diffusion_K0 = "#CC79A7")
KER_LAB <- c("stMLnet_1/d" = "stMLnet kernel (1/d, untruncated)", diffusion_K0 = "Diffusion kernel (K0, 600 µm)")
th <- theme_classic(base_size = 8) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 7.5),
        legend.key.size = unit(3, "mm"), legend.title = element_text(size = 7), legend.text = element_text(size = 6.5),
        plot.tag = element_text(face = "bold", size = 10))
save_fig <- function(p, name, h) {
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = FIG_W, height = h, units = "mm", dpi = DPI, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = FIG_W, height = h, units = "mm", device = cairo_pdf)
  log_msg("已保存：", name, ".png / .pdf（", FIG_W, " x ", h, " mm，", DPI, " dpi）")
}

# =============================================================================
# Stereo-seq (16)
# =============================================================================
log_msg("==== Stereo-seq ====")
qc <- rd("qc16")
log_msg("Stereo-seq 样本 ", nrow(qc), " 个；质控后细胞核合计 ", format(sum(qc$n_cells), big.mark = ","),
        "；每样本检出基因中位数范围 ", min(qc$median_genes), "–", max(qc$median_genes))
me <- rd("m16")
ms <- rd("ms16")
me$kernel <- factor(me$kernel, levels = names(KER_COL))
mech_a <- me[me$decoy_type %in% c("swap_ligand", "swap_receptor", "matched") & is.finite(me$rho_activity), ]
for (kn in names(KER_COL)) {
  for (tp in c("swap_ligand", "swap_receptor", "matched")) {
    v <- mech_a$rho_activity[mech_a$kernel == kn & mech_a$decoy_type == tp]
    s <- ms[ms$kernel == kn & ms$metric == paste0("rho_activity_real_vs_", tp), ]
    if (!nrow(s) || s$n == 0) next
    check(length(v) == s$n && abs(median(v) - s$median) < 1e-6, paste0(kn, " / ", tp, "：n = ", s$n, "，ρ 中位数 ", round(s$median, 3), "（与 16 汇总表一致）"))
  }
}
mech_a$decoy_type <- factor(mech_a$decoy_type, levels = names(DEC_LAB))
pA <- ggplot(mech_a, aes(decoy_type, rho_activity, fill = kernel)) +
  geom_violin(position = position_dodge(0.8), width = 0.75, colour = "#333333", linewidth = 0.25, scale = "width") +
  geom_boxplot(aes(group = interaction(decoy_type, kernel)), position = position_dodge(0.8), width = 0.14, outlier.size = 0.3,
               fill = "white", linewidth = 0.25) +   # grouped by decoy type x kernel, with boxes matching violins one to one
  scale_fill_manual(values = KER_COL, labels = KER_LAB, name = NULL) +
  scale_x_discrete(labels = DEC_LAB) +
  labs(x = NULL, y = "Spearman ρ with real-pair activity", title = "Stereo-seq, cellular resolution") + th +
  theme(legend.position = "top", plot.title = element_text(size = 8, face = "bold"))
e1 <- me[!duplicated(paste(me$kernel, me$cp, me$edge)), ]
for (kn in names(KER_COL)) {
  s1 <- ms[ms$kernel == kn & ms$metric == "rho_activity_vs_receptor", ]
  s2 <- ms[ms$kernel == kn & ms$metric == "cv_ligand_supply", ]
  v1 <- e1$rho_receptor[e1$kernel == kn & is.finite(e1$rho_receptor)]
  v2 <- e1$cv_supply[e1$kernel == kn & is.finite(e1$cv_supply)]
  check(length(v1) == s1$n && abs(median(v1) - s1$median) < 1e-6, paste0(kn, "：活性与受体表达 ρ 中位数 ", round(s1$median, 3), "（n = ", s1$n, "，与 16 汇总表一致）"))
  check(length(v2) == s2$n && abs(median(v2) - s2$median) < 1e-6, paste0(kn, "：配体供给变异系数中位数 ", round(s2$median, 3), "（n = ", s2$n, "，与 16 汇总表一致）"))
}
pB1 <- ggplot(e1[is.finite(e1$rho_receptor), ], aes(kernel, rho_receptor, fill = kernel)) +
  geom_violin(width = 0.7, colour = "#333333", linewidth = 0.25, scale = "width", show.legend = FALSE) +
  geom_boxplot(width = 0.14, outlier.size = 0.3, fill = "white", linewidth = 0.25, show.legend = FALSE) +
  scale_fill_manual(values = KER_COL) + scale_x_discrete(labels = c("1/d", "Diffusion")) +
  labs(x = NULL, y = "ρ(activity, receptor expression)") + th
pB2 <- ggplot(e1[is.finite(e1$cv_supply) & e1$cv_supply > 0, ], aes(kernel, cv_supply, fill = kernel)) +
  geom_violin(width = 0.7, colour = "#333333", linewidth = 0.25, scale = "width", show.legend = FALSE) +
  geom_boxplot(width = 0.14, outlier.size = 0.3, fill = "white", linewidth = 0.25, show.legend = FALSE) +
  scale_fill_manual(values = KER_COL) + scale_x_discrete(labels = c("1/d", "Diffusion")) + scale_y_log10() +
  labs(x = NULL, y = "CV of ligand supply across receiver cells") + th
rf <- rd("r16")
rs <- rd("rs16")
set_type <- c("real", "swap_receptor", "swap_receptor", "swap_ligand", "swap_ligand", "matched", "matched")
cpd <- list()
for (kn in names(KER_COL)) {
  d <- rf[rf$kernel == kn, ]
  if (!nrow(d)) next
  w <- reshape(d[, c("cp", "Target", "set", "r2")], idvar = c("cp", "Target"), timevar = "set", direction = "wide")
  w <- w[!is.na(w$r2.0), ]
  log_msg(kn, "：", nrow(w), " 个靶基因模型，", length(unique(w$cp)), " 个类型对；真实组 R² 中位数 ", round(median(w$r2.0), 3))
  for (tp in c("swap_ligand", "swap_receptor", "matched")) {
    sc <- intersect(paste0("r2.", which(set_type == tp) - 1), names(w))
    dlt <- w$r2.0 - rowMeans(w[, sc, drop = FALSE], na.rm = TRUE)
    ok <- is.finite(dlt)
    cpm <- tapply(dlt[ok], w$cp[ok], median)
    s <- rs[rs$kernel == kn & rs$decoy_type == tp, ]
    check(nrow(s) == 1 && length(cpm) == s$n_cp && sum(cpm > 0) == s$cp_real_higher,
          paste0(kn, " / ", tp, "：类型对层面真实组更高 ", s$cp_real_higher, " / ", s$n_cp, "，p = ", signif(s$sign_p, 2), "（与 16 汇总表一致）"))
    cpd[[paste(kn, tp)]] <- data.frame(kernel = kn, decoy_type = tp, cp = names(cpm), delta = as.numeric(cpm),
                                       label = sprintf("%d/%d\np=%s", s$cp_real_higher, s$n_cp, signif(s$sign_p, 2)))
  }
}
cpd <- do.call(rbind, cpd)
cpd$kernel <- factor(cpd$kernel, levels = names(KER_COL))
cpd$decoy_type <- factor(cpd$decoy_type, levels = names(DEC_LAB))
lab_c <- unique(cpd[, c("kernel", "decoy_type", "label")])
lab_c$y <- max(cpd$delta) * 1.25
set.seed(1)
pC <- ggplot(cpd, aes(decoy_type, delta, colour = decoy_type)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_jitter(width = 0.15, size = 1.3, show.legend = FALSE) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "black", show.legend = FALSE) +
  geom_text(data = lab_c, aes(decoy_type, y, label = label), size = 1.8, colour = "#333333", inherit.aes = FALSE) +
  facet_wrap(~kernel, labeller = labeller(kernel = c("stMLnet_1/d" = "1/d kernel", diffusion_K0 = "Diffusion kernel"))) +
  scale_colour_manual(values = DEC_COL) + scale_x_discrete(labels = DEC_SHORT) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.25))) +
  labs(x = NULL, y = "Median ΔR² per cell-type pair\n(real − decoy)") + th

# =============================================================================
# CellChat v2 (17) and COMMOT (23): the same tests, drawn the same way
# =============================================================================
sig_table <- function(net, summ, tool) {
  # real pairs and decoys on the same edges: the 162 edges with swapped and matched decoys, and the 18 homophilic edges with self-pair decoys
  homo <- unique(net$edge[net$dtype == "homophilic"])
  net$grp <- ifelse(net$dtype == "real", ifelse(net$edge %in% homo, "real_self", "real"), net$dtype)
  sg <- aggregate(sig ~ grp, net, function(v) c(rate = mean(v), n = length(v)))
  sg <- data.frame(dtype = sg$grp, rate = sg$sig[, "rate"], n = sg$sig[, "n"])
  pooled <- mean(net$sig[net$dtype == "real"])
  for (tp in summ$decoy_type) {
    s <- summ[summ$decoy_type == tp, ]
    check(abs(sg$rate[sg$dtype == tp] - s$sig_rate_decoy) < 1e-9 && abs(pooled - s$sig_rate_real) < 1e-9,
          paste0(tool, " 显著比例：", tp, " ", round(s$sig_rate_decoy, 4), "，对应的真实配对 ", round(sg$rate[sg$dtype == if (tp == "homophilic") "real_self" else "real"], 4),
                 "，全部 180 条真实配对合并 ", round(pooled, 4), "（与汇总表一致）"))
  }
  sg$lo <- sg$rate - 1.96 * sqrt(sg$rate * (1 - sg$rate) / sg$n)
  sg$hi <- sg$rate + 1.96 * sqrt(sg$rate * (1 - sg$rate) / sg$n)
  sg$dtype <- factor(sg$dtype, levels = c("real", "swap_ligand", "swap_receptor", "matched", "real_self", "homophilic"))
  sg$tool <- tool
  sg
}
edge_log <- function(er, tool) {
  # per edge: the real pair's fraction significant across sections versus the mean of its decoys (logged, for citation in the text)
  er_hi <- er[order(-er$sig_real), ]
  log_msg(tool, " 逐边：真实配对显著比例 > 诱饵均值的边 ", sum(er$sig_real > er$sig_decoy), " 条，< 的 ", sum(er$sig_real < er$sig_decoy),
          " 条，相等 ", sum(er$sig_real == er$sig_decoy), " 条（共 ", nrow(er), " 条；符号检验 p = ",
          signif(binom.test(sum(er$sig_real > er$sig_decoy), sum(er$sig_real != er$sig_decoy))$p.value, 2), "）")
  log_msg(tool, " 逐边：真实配对在超过一半切片中显著的边 ", sum(er$sig_real > 0.5), " 条，最高 ", round(max(er$sig_real), 3), "；前 6 条：")
  print(head(er_hi[, c("edge", "sig_real", "sig_decoy")], 6), row.names = FALSE, digits = 3)
}
win_table <- function(er, summ, tool) {
  wr <- do.call(rbind, lapply(names(DEC_LAB), function(tp) {
    w <- er[[paste0("win_", tp)]]
    w <- w[!is.na(w)]
    if (!length(w)) return(NULL)
    s <- summ[summ$decoy_type == tp, ]
    check(nrow(s) == 1 && length(w) == s$n_edges && abs(mean(w) - s$win_mean) < 1e-9,
          paste0(tool, " 胜率 ", tp, "：", round(s$win_mean, 3), "（n = ", s$n_edges, "，与汇总表一致）"))
    data.frame(decoy_type = tp, mean = mean(w), lo = mean(w) - 1.96 * sd(w) / sqrt(length(w)), hi = mean(w) + 1.96 * sd(w) / sqrt(length(w)),
               n = length(w), tool = tool)
  }))
  wr$decoy_type <- factor(wr$decoy_type, levels = names(DEC_LAB))
  wr
}
sig_panel <- function(sg, title) {
  ggplot(sg, aes(dtype, rate, fill = dtype)) +
    geom_col(width = 0.65, show.legend = FALSE) +
    geom_errorbar(aes(ymin = pmax(lo, 0), ymax = hi), width = 0.2, linewidth = 0.3) +
    scale_fill_manual(values = c(real = "#333333", real_self = "#333333", DEC_COL)) +
    geom_vline(xintercept = 4.5, linewidth = 0.3, linetype = 3, colour = "grey50") +
    scale_x_discrete(labels = c(real = "Real pairs", real_self = "Real self-pairs", DEC_ROT)) +
    scale_y_continuous(breaks = function(l) if (max(l) > 0.2) seq(0, 0.3, 0.1) else seq(0, 0.1, 0.02), labels = scales::percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.1))) +
    labs(x = NULL, y = "Significant calls (p < 0.05)\nper section × pair", title = title) + th + th_rot +
    theme(plot.title = element_text(size = 8, face = "bold"))
}
win_panel <- function(wr, ylab) {
  ggplot(wr, aes(decoy_type, mean, colour = decoy_type)) +
    geom_hline(yintercept = 0.5, linetype = 2, colour = "grey50") +
    geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.4, linewidth = 0.4, show.legend = FALSE) +
    scale_colour_manual(values = DEC_COL) + scale_x_discrete(labels = DEC_ROT) +
    coord_cartesian(ylim = c(0.3, 0.7)) +
    labs(x = NULL, y = ylab) + th + th_rot
}

log_msg("==== CellChat v2 ====")
net <- rd("n17")
er <- rd("e17")
s17 <- rd("s17")
log_msg("CellChat：", length(unique(net$sample)), " 张切片，", nrow(net), " 行（切片 × 配对）；prob = 0 的比例 ", round(mean(net$prob == 0), 3))
sg <- sig_table(net, s17, "CellChat")
edge_log(er, "CellChat")
wr <- win_table(er, s17, "CellChat")
pD <- sig_panel(sg, "CellChat v2 (spatial)")
pE <- win_panel(wr, "Fraction of decoys out-ranked by\nthe real pair (mean, 95% CI)")

log_msg("==== COMMOT ====")
n23 <- rd("n23")
e23 <- rd("e23")
s23 <- rd("s23")
m23 <- rd("m23")
ms23 <- rd("ms23")
log_msg("COMMOT：", length(unique(n23$section)), " 张切片，", nrow(n23), " 行（切片 × 配对）；得分 = 0 的比例 ", round(mean(n23$score == 0), 3))
sg23 <- sig_table(n23, s23, "COMMOT")
edge_log(e23, "COMMOT")
wr23 <- win_table(e23, s23, "COMMOT")
pF <- sig_panel(sg23, "COMMOT (optimal transport)")
pG <- win_panel(wr23, "Fraction of decoys out-ranked by\nthe real pair (mean, 95% CI)")
mh <- m23[m23$set > 0 & is.finite(m23$rho_vs_real), ]
for (tp in unique(mh$dtype)) {
  s <- ms23[ms23$metric == paste0("rho_real_vs_", tp), ]
  v <- mh$rho_vs_real[mh$dtype == tp]
  check(nrow(s) == 1 && length(v) == s$n && abs(median(v) - s$median) < 1e-9,
        paste0("COMMOT ρ(真实, ", tp, ")：中位数 ", round(s$median, 3), "（n = ", s$n, "，与 23 汇总表一致）"))
}
mh$dtype <- factor(mh$dtype, levels = names(DEC_LAB))
pH <- ggplot(mh, aes(dtype, rho_vs_real, fill = dtype)) +
  geom_violin(width = 0.75, colour = "#333333", linewidth = 0.25, scale = "width", show.legend = FALSE) +
  geom_boxplot(width = 0.14, outlier.size = 0.3, fill = "white", linewidth = 0.25, show.legend = FALSE) +
  scale_fill_manual(values = DEC_COL) + scale_x_discrete(labels = DEC_ROT) +
  labs(x = NULL, y = "Spearman ρ with real-pair\nreceived signal") + th + th_rot

fig6 <- (pA + (pB1 | pB2) + plot_layout(widths = c(1.6, 1))) / (pC + pD + pE + plot_layout(widths = c(2.2, 1.15, 1))) /
  (pF + pG + pH + plot_layout(widths = c(1.15, 1, 1.25))) +
  plot_annotation(tag_levels = list(c("a", "b", "", "c", "d", "e", "f", "g", "h")))
save_fig(fig6, "fig_generality", 225)
write.csv(mech_a, file.path(OUT_DIR, "fig_generality_a_data.csv"), row.names = FALSE)
write.csv(e1, file.path(OUT_DIR, "fig_generality_b_data.csv"), row.names = FALSE)
write.csv(cpd, file.path(OUT_DIR, "fig_generality_c_data.csv"), row.names = FALSE)
write.csv(sg, file.path(OUT_DIR, "fig_generality_d_data.csv"), row.names = FALSE)
write.csv(wr, file.path(OUT_DIR, "fig_generality_e_data.csv"), row.names = FALSE)
write.csv(sg23, file.path(OUT_DIR, "fig_generality_f_data.csv"), row.names = FALSE)
write.csv(wr23, file.path(OUT_DIR, "fig_generality_g_data.csv"), row.names = FALSE)
write.csv(mh, file.path(OUT_DIR, "fig_generality_h_data.csv"), row.names = FALSE)
log_msg("20 号脚本完成")
log_close()
