# =============================================================================
# 15_figures_audit.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: draw the results of scripts 10, 12, 13 and 14 as article figures (600 dpi PNG + PDF, 180 mm wide). Reads result files only; no models are refitted.
#   Figure A (14, mechanism): correlation of stMLnet activity with each decoy type's activity and with receptor expression itself, and the coefficient of variation of ligand supply, 1/d kernel vs diffusion kernel.
#   Figure B (10, 12, consequence): out-of-bag R² of real versus decoy sets for the same target; ΔR² per cell-type pair; importance win rates per pair.
#   Figure C (13, positive control): detection rate and ΔR² of the replacement test against the strength of an injected pair-specific effect.
#   Key numbers in the figures are also written to the log and checked one by one against the values in each script's log (any mismatch stops the script).
# Input: 10_stmlnet_audit.rds, 12_demo_audit.rds, 13_power.rds and 14_kernel.rds under DATA_DIR/derived/.
# Output: fig_mechanism, fig_consequence and fig_power (each .png and .pdf) and plotting data tables under PROJ_DIR/results/15_figures/; log.
# Environment: Windows + RStudio. Run the whole script with the Source button; about 1 minute.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "15_figures")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
IN <- c(f10 = "10_stmlnet_audit.rds", f12 = "12_demo_audit.rds", f13 = "13_power.rds", f14 = "14_kernel.rds")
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
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "15_figures_%Y%m%d_%H%M%S.log"))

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
for (p in c("ggplot2", "patchwork", "scales")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("缺少 R 包 ", p, "（06 号脚本已安装 ggplot2 与 patchwork；scales 随 ggplot2 安装）")
  log_msg("  ", p, " ", as.character(packageVersion(p)))
}
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
for (f in IN) {
  if (!file.exists(file.path(DERIVED_DIR, f))) stop("找不到 ", f, "（需先运行 10、12、13、14 号脚本）")
}
r10 <- readRDS(file.path(DERIVED_DIR, IN["f10"]))
r12 <- readRDS(file.path(DERIVED_DIR, IN["f12"]))
r13 <- readRDS(file.path(DERIVED_DIR, IN["f13"]))
r14 <- readRDS(file.path(DERIVED_DIR, IN["f14"]))

# values checked against the script logs (logs keep 3 decimals; compared at 3 decimals)
expect <- function(x, v, what) {
  check(isTRUE(round(x, 3) == round(v, 3)), paste0(what, " = ", round(x, 3), "（与脚本日志一致）"))
}

DS_LAB <- c(AD = "AD cortex", demo = "stMLnet tutorial data")   # stated in the legends: AD cortex Visium, 37 sections; stMLnet tutorial data (breast cancer Visium)
TYPE_LAB <- c(swap_ligand = "Ligand\nswapped", swap_receptor = "Receptor\nswapped", matched = "Expression-\nmatched genes",
              homophilic = "Homophilic decoy")
TYPE_COL <- c(swap_ligand = "#D55E00", swap_receptor = "#0072B2", matched = "#009E73", homophilic = "#999999")
SHORT_LAB <- c(swap_ligand = "Ligand\nswap", swap_receptor = "Receptor\nswap", matched = "Matched\ngenes")
KER_LAB <- c(`stMLnet_1/d` = "stMLnet kernel (1/d, untruncated)", diffusion_K0 = "Diffusion kernel (K0, 600 \u00b5m)")
KER_COL <- c(`stMLnet_1/d` = "#7F7F7F", diffusion_K0 = "#CC79A7")
set_type <- c("real", "swap_receptor", "swap_receptor", "swap_ligand", "swap_ligand", "matched", "matched")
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
# Figure A: mechanism (script 14)
# =============================================================================
log_msg("==== 图 A：机制 ====")
pe <- r14$per_edge
pe$dataset <- factor(DS_LAB[pe$dataset], levels = DS_LAB)
pe$kernel <- factor(KER_LAB[pe$kernel], levels = KER_LAB)
pe <- pe[pe$decoy_type %in% c("swap_ligand", "swap_receptor", "matched"), ]
pe$decoy_type <- factor(TYPE_LAB[pe$decoy_type], levels = TYPE_LAB[c("swap_ligand", "swap_receptor", "matched")])
e1 <- pe[!duplicated(paste(pe$dataset, pe$kernel, pe$cp, pe$edge)), ]
s14 <- r14$summary
g <- function(ds, kn, mt, col = "median") s14[s14$dataset == ds & s14$kernel == kn & s14$metric == mt, col]
expect(median(pe$rho_decoy[pe$dataset == DS_LAB["AD"] & pe$kernel == KER_LAB[1] & pe$decoy_type == TYPE_LAB["swap_ligand"]], na.rm = TRUE),
       g("AD", "stMLnet_1/d", "rho_real_vs_swap_ligand"), "AD：1/d 核下真实配对与换配体诱饵 ρ 中位数")
expect(median(e1$rho_receptor[e1$dataset == DS_LAB["demo"] & e1$kernel == KER_LAB[1]], na.rm = TRUE),
       g("demo", "stMLnet_1/d", "rho_activity_vs_receptor"), "示范数据：1/d 核下活性与受体表达 ρ 中位数")

pA1 <- ggplot(pe, aes(decoy_type, rho_decoy, fill = kernel)) +
  geom_violin(scale = "width", width = 0.8, linewidth = 0.2, position = position_dodge(0.85), na.rm = TRUE) +
  geom_boxplot(aes(group = interaction(decoy_type, kernel)), width = 0.12, outlier.shape = NA, linewidth = 0.25,
               position = position_dodge(0.85), fill = "white", na.rm = TRUE) +
  facet_wrap(~dataset) + scale_fill_manual(values = setNames(KER_COL, KER_LAB), name = NULL) +
  scale_y_continuous(limits = c(-0.5, 1), breaks = seq(-0.5, 1, 0.25)) +
  labs(x = NULL, y = "Spearman \u03c1 with real-pair activity") + th +
  theme(legend.position = "top", axis.text.x = element_text(size = 6.5, lineheight = 0.9))
pA2 <- ggplot(e1, aes(kernel, rho_receptor, fill = kernel)) +
  geom_violin(scale = "width", width = 0.8, linewidth = 0.2, na.rm = TRUE) +
  geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.25, fill = "white", na.rm = TRUE) +
  facet_wrap(~dataset) + scale_fill_manual(values = setNames(KER_COL, KER_LAB), guide = "none") +
  scale_x_discrete(labels = c("1/d", "Diffusion")) + scale_y_continuous(limits = c(-0.5, 1)) +
  labs(x = NULL, y = "\u03c1(activity, receptor expression)") + th
pA3 <- ggplot(e1[is.finite(e1$cv_supply) & e1$cv_supply > 0, ], aes(kernel, cv_supply, fill = kernel)) +
  geom_violin(scale = "width", width = 0.8, linewidth = 0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.25, fill = "white") +
  facet_wrap(~dataset) + scale_fill_manual(values = setNames(KER_COL, KER_LAB), guide = "none") +
  scale_x_discrete(labels = c("1/d", "Diffusion")) + scale_y_log10() +
  labs(x = NULL, y = "CV of ligand supply across receiver spots") + th
figA <- pA1 / (pA2 | pA3) + plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = "a")
save_fig(figA, "fig_mechanism", 150)
write.csv(r14$summary, file.path(OUT_DIR, "fig_mechanism_data.csv"), row.names = FALSE)

# =============================================================================
# Figure B: consequence (scripts 10 and 12)
# =============================================================================
log_msg("==== 图 B：真实配对换成诱饵后的模型表现 ====")
long_r2 <- function(w, ds) {
  out <- list()
  for (tp in c("swap_ligand", "swap_receptor", "matched")) {
    sc <- paste0("r2_oob.", which(set_type == tp) - 1)
    out[[tp]] <- data.frame(dataset = ds, cp = w$cp, Target = w$Target, type = tp, r2_real = w$r2_oob.0,
                            r2_decoy = rowMeans(w[, sc, drop = FALSE], na.rm = TRUE))
  }
  do.call(rbind, out)
}
lr <- rbind(long_r2(r10$r2_wide, "AD"), long_r2(r12$r2_wide, "demo"))
lr <- lr[is.finite(lr$r2_real) & is.finite(lr$r2_decoy), ]
lr$delta <- lr$r2_real - lr$r2_decoy
cpd <- aggregate(delta ~ dataset + cp + type, lr, median)
sg <- do.call(rbind, lapply(split(cpd, list(cpd$dataset, cpd$type)), function(d) {
  st <- binom.test(sum(d$delta > 0), sum(d$delta != 0))
  data.frame(dataset = d$dataset[1], type = d$type[1], k = sum(d$delta > 0), n = nrow(d), p = st$p.value)
}))
for (i in seq_len(nrow(sg))) {
  ref <- if (sg$dataset[i] == "AD") r10$r2_by_type else r12$r2_by_type
  check(sg$k[i] == ref$cp_real_higher[ref$type == sg$type[i]] && abs(sg$p[i] - ref$sign_p[ref$type == sg$type[i]]) < 1e-9,
        paste0(sg$dataset[i], " ", sg$type[i], "：类型对层面真实组更高 ", sg$k[i], "/", sg$n[i], "，p = ", signif(sg$p[i], 2),
               "（与脚本日志一致）"))
}
lr$dataset <- factor(DS_LAB[lr$dataset], levels = DS_LAB)
lr$type <- factor(TYPE_LAB[lr$type], levels = TYPE_LAB[c("swap_ligand", "swap_receptor", "matched")])
cpd$dataset <- factor(DS_LAB[cpd$dataset], levels = DS_LAB)
cpd$type <- factor(TYPE_LAB[cpd$type], levels = levels(lr$type))
sg$dataset <- factor(DS_LAB[sg$dataset], levels = DS_LAB)
sg$type <- factor(TYPE_LAB[sg$type], levels = levels(lr$type))
sg$lab <- paste0(sg$k, "/", sg$n, "\np = ", formatC(sg$p, format = "g", digits = 2))
lim <- range(c(lr$r2_real, lr$r2_decoy))
pB1 <- ggplot(lr, aes(r2_decoy, r2_real)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, linetype = 2, colour = "grey40") +
  geom_point(aes(colour = type), size = 0.35, alpha = 0.35, stroke = 0) +
  facet_grid(dataset ~ type) +
  scale_colour_manual(values = setNames(TYPE_COL[c("swap_ligand", "swap_receptor", "matched")], levels(lr$type)), guide = "none") +
  coord_equal(xlim = lim, ylim = lim) + scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = "Out-of-bag R\u00b2, decoy pairs (mean of 2 sets)", y = "Out-of-bag R\u00b2, real ligand\u2013receptor pairs") + th +
  theme(panel.spacing = unit(3, "mm"))
pB2 <- ggplot(cpd, aes(type, delta, colour = type)) +
  geom_hline(yintercept = 0, linewidth = 0.3, linetype = 2, colour = "grey40") +
  geom_jitter(width = 0.15, height = 0, size = 0.9, alpha = 0.8) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "black") +
  geom_text(data = sg, aes(type, Inf, label = lab), inherit.aes = FALSE, vjust = 1.1, size = 2.1, lineheight = 0.9) +
  facet_wrap(~dataset) +
  scale_colour_manual(values = setNames(TYPE_COL[c("swap_ligand", "swap_receptor", "matched")], levels(cpd$type)), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  scale_x_discrete(labels = setNames(SHORT_LAB, TYPE_LAB[names(SHORT_LAB)])) +
  labs(x = NULL, y = "Median \u0394R\u00b2 per cell-type pair\n(real \u2212 decoy)") + th +
  theme(axis.text.x = element_text(size = 6, lineheight = 0.9))
we <- rbind(data.frame(dataset = "AD", r10$rank_edge[, c("win_swap_ligand", "win_swap_receptor", "win_matched")]),
            data.frame(dataset = "demo", r12$rank_edge[, c("win_swap_ligand", "win_swap_receptor", "win_matched")]))
wl <- do.call(rbind, lapply(c("swap_ligand", "swap_receptor", "matched"), function(tp) {
  do.call(rbind, lapply(c("AD", "demo"), function(ds) {
    v <- we[we$dataset == ds, paste0("win_", tp)]
    v <- v[!is.na(v)]
    ci <- if (length(v) > 1) t.test(v)$conf.int else c(NA, NA)
    data.frame(dataset = ds, type = tp, mean = mean(v), lo = ci[1], hi = ci[2], n = length(v))
  }))
}))
expect(wl$mean[wl$dataset == "demo" & wl$type == "swap_receptor"], 0.529, "示范数据：真实配对胜过换受体诱饵的平均比例")
expect(wl$mean[wl$dataset == "AD" & wl$type == "swap_receptor"], 0.551, "AD：真实配对胜过换受体诱饵的平均比例")
wl$dataset <- factor(DS_LAB[wl$dataset], levels = DS_LAB)
wl$type <- factor(TYPE_LAB[wl$type], levels = levels(lr$type))
pB3 <- ggplot(wl, aes(type, mean, colour = type)) +
  geom_hline(yintercept = 0.5, linewidth = 0.3, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.25, linewidth = 0.4) +
  facet_wrap(~dataset) +
  scale_colour_manual(values = setNames(TYPE_COL[c("swap_ligand", "swap_receptor", "matched")], levels(wl$type)), guide = "none") +
  coord_cartesian(ylim = c(0.3, 0.7)) + scale_x_discrete(labels = setNames(SHORT_LAB, TYPE_LAB[names(SHORT_LAB)])) +
  labs(x = NULL, y = "Fraction of decoys out-ranked\nby the real pair (mean, 95% CI)") + th +
  theme(axis.text.x = element_text(size = 6, lineheight = 0.9))
figB <- pB1 / (pB2 | pB3) + plot_layout(heights = c(1.35, 1)) + plot_annotation(tag_levels = "a")
save_fig(figB, "fig_consequence", 185)
write.csv(sg[, c("dataset", "type", "k", "n", "p")], file.path(OUT_DIR, "fig_consequence_signtests.csv"), row.names = FALSE)
write.csv(wl, file.path(OUT_DIR, "fig_consequence_winrates.csv"), row.names = FALSE)

# =============================================================================
# Figure C: positive control (script 13)
# =============================================================================
log_msg("==== 图 C：阳性对照 ====")
s13 <- r13$summary
expect(s13$cp_real_higher[s13$dataset == "AD" & s13$r_inj == 0.1 & s13$decoy_type == "matched"], 23, "AD：注入 10% 时对表达匹配诱饵真实组更高的类型对数")
expect(s13$cp_real_higher[s13$dataset == "demo" & s13$r_inj == 0.05 & s13$decoy_type == "matched"], 14, "示范数据：注入 5% 时对表达匹配诱饵真实组更高的类型对数")
s13$frac_cp <- s13$cp_real_higher / s13$n_cp
crit <- do.call(rbind, lapply(split(s13, s13$dataset), function(d) {
  n <- d$n_cp[1]
  k <- min(which(vapply(0:n, function(kk) binom.test(kk, n)$p.value < 0.05 && kk > n / 2, logical(1)))) - 1
  data.frame(dataset = d$dataset[1], crit = k / n, k = k, n = n)
}))
log_msg("双侧符号检验 p < 0.05 所需的类型对比例：AD ", crit$k[crit$dataset == "AD"], "/", crit$n[crit$dataset == "AD"],
        "；示范数据 ", crit$k[crit$dataset == "demo"], "/", crit$n[crit$dataset == "demo"])
s13$x <- factor(paste0(s13$r_inj * 100, "%"), levels = paste0(sort(unique(s13$r_inj)) * 100, "%"))
s13$dataset <- factor(DS_LAB[s13$dataset], levels = DS_LAB)
crit$dataset <- factor(DS_LAB[crit$dataset], levels = DS_LAB)
s13$decoy_type <- factor(TYPE_LAB[s13$decoy_type], levels = TYPE_LAB[c("swap_ligand", "swap_receptor", "matched")])
cols3 <- setNames(TYPE_COL[c("swap_ligand", "swap_receptor", "matched")], levels(s13$decoy_type))
pC1 <- ggplot(s13, aes(x, frac_cp, colour = decoy_type, group = decoy_type)) +
  geom_hline(yintercept = 0.5, linewidth = 0.3, linetype = 2, colour = "grey40") +
  geom_hline(data = crit, aes(yintercept = crit), linewidth = 0.3, linetype = 3, colour = "black") +
  geom_text(data = crit, aes(x = levels(s13$x)[1], y = crit, label = paste0("p < 0.05 (", k, "/", n, ")")), inherit.aes = FALSE,
            hjust = 0.2, vjust = -0.4, size = 2.1) +
  geom_line(linewidth = 0.5) + geom_point(size = 1) +
  facet_wrap(~dataset) +
  scale_colour_manual(values = cols3, name = "Decoy type") + scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Injected ligand\u2013receptor-specific effect (% of target variance)",
       y = "Cell-type pairs with real R\u00b2 > decoy R\u00b2") + th + theme(legend.position = "top")
pC2 <- ggplot(s13, aes(x, delta_r2_median, colour = decoy_type, group = decoy_type)) +
  geom_hline(yintercept = 0, linewidth = 0.3, linetype = 2, colour = "grey40") +
  geom_line(linewidth = 0.5) + geom_point(size = 1) +
  facet_wrap(~dataset) +
  scale_colour_manual(values = cols3, guide = "none") +
  labs(x = "Injected ligand\u2013receptor-specific effect (% of target variance)", y = "Median \u0394R\u00b2 (real \u2212 decoy)") + th
figC <- pC1 / pC2 + plot_annotation(tag_levels = "a")
save_fig(figC, "fig_power", 130)
write.csv(r13$summary, file.path(OUT_DIR, "fig_power_data.csv"), row.names = FALSE)

log_msg("15 号脚本完成")
log_close()
