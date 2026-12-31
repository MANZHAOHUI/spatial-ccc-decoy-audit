# =============================================================================
# 18_main_figures.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: main Figs 1 and 5 (600 dpi PNG + PDF, 180 mm wide).
#   fig_design (Fig. 1): study design schematic (data -> candidate networks -> three decoy types -> five analyses).
#   fig_knockoff (Fig. 5): final results of the composition-aware decoy-calibrated inference (09c) - real-pair score against the decoy maximum in each analysis unit,
#     distribution of empirical p values (approximately uniform under the global null), late-stage AD versus DSAD p values, and scores with
#     and without the predictor genes among the responses.
#   Key numbers in the figure are checked one by one against 09c (any mismatch stops the script).
# Input: DATA_DIR/derived/09c_response_exclusion.rds.
# Output: figures and plotting data tables under PROJ_DIR/results/18_main_figures/; log.
# Environment: Windows + RStudio. Run the whole script with the Source button; about 1 minute.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "18_main_figures")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
IN <- c(f09c = "09c_response_exclusion.rds")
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
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "18_main_figures_%Y%m%d_%H%M%S.log"))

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
  library(grid)
})
for (f in IN) {
  if (!file.exists(file.path(DERIVED_DIR, f))) stop("找不到 ", f, "（需先运行 09、09b、09c 号脚本）")
}
r09c <- readRDS(file.path(DERIVED_DIR, IN["f09c"]))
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
# fig_design: study design schematic (Fig. 1)
# =============================================================================
log_msg("==== fig_design（图 1）====")
box <- function(x, y, w, h, label, fill = "#F2F2F2", col = "#333333", size = 2.4, fontface = "plain") {
  list(annotate("rect", xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2, fill = fill, colour = col, linewidth = 0.3),
       annotate("text", x = x, y = y, label = label, size = size, lineheight = 0.95, fontface = fontface))
}
arrow_ <- function(x1, y1, x2, y2) annotate("segment", x = x1, y = y1, xend = x2, yend = y2, linewidth = 0.35,
                                            arrow = arrow(length = unit(1.6, "mm"), type = "closed"), colour = "#333333")
NAVY <- "#1D2A5E"
pD <- ggplot() + coord_cartesian(xlim = c(0, 100), ylim = c(0, 62), expand = FALSE) + theme_void() +
  # row 1: data
  box(12, 55, 22, 9, "AD/DSAD cortex Visium\n37 sections, 108,322 spots\nmatched snRNA-seq, 7 types", fill = "#E8EEF7") +
  box(38, 55, 22, 9, "stMLnet tutorial data\nbreast cancer Visium\n3,419 spots, 7 cell types", fill = "#E8EEF7") +
  box(64, 55, 22, 9, "Stereo-seq cellbin\nprefrontal cortex, 12 donors\n~400k nuclei", fill = "#E8EEF7") +
  box(89, 55, 18, 9, "Other principles\nCellChat v2 (spatial)\nCOMMOT (transport)", fill = "#E8EEF7") +
  # row 2: candidate network
  box(26, 41, 50, 8, "Multilayer networks: ligand–receptor → receptor–TF → TF–target\nAD cortex: 180 edges, 30 cell-type pairs (CellChatDB v2)\nTutorial: 767 edges, 17 cell-type pairs (the method's own lists)", fill = "#FFFFFF") +
  arrow_(12, 50.5, 20, 45) + arrow_(38, 50.5, 30, 45) +
  # row 3: decoys
  box(14, 27, 24, 9, "Receptor-swapped decoy\nsame ligand, other receptor\n(pair not in the database)", fill = "#DCE9F5") +
  box(40, 27, 24, 9, "Ligand-swapped decoy\nother ligand, same receptor\n(pair not in the database)", fill = "#FBE3D5") +
  box(66, 27, 24, 9, "Expression-matched decoy\ngenes that are no ligand or\nreceptor, matched expression", fill = "#DDF1E8") +
  arrow_(25, 37, 14, 31.5) + arrow_(25, 37, 40, 31.5) + arrow_(25, 37, 66, 31.5) +
  annotate("text", x = 63, y = 41, label = "Null: a real pair is\nexchangeable with\nits decoys", size = 2.4, fontface = "italic", colour = NAVY) +
  # row 4: tests
  box(10, 10, 18, 11, "Mechanism\nactivity correlation\n1/d vs diffusion kernel\n(Fig. 2)", fill = "#FFFFFF", col = NAVY) +
  box(30, 10, 18, 11, "Consequence\nreplacement forests\nR² real vs decoy\n(Fig. 3)", fill = "#FFFFFF", col = NAVY) +
  box(50, 10, 18, 11, "Positive control\nspike-in effects\n0–20% of variance\n(Fig. 4)", fill = "#FFFFFF", col = NAVY) +
  box(70, 10, 18, 11, "Downstream specificity\n40 decoys per edge,\nselection at q = 0.1\n(Fig. 5)", fill = "#FFFFFF", col = NAVY) +
  box(90, 10, 18, 11, "Generality\ncell resolution;\nCellChat v2, COMMOT\n(Figs 6, 7)", fill = "#FFFFFF", col = NAVY) +
  annotate("segment", x = 10, xend = 70, y = 19, yend = 19, linewidth = 0.35, colour = "#333333") +
  annotate("segment", x = c(14, 40, 66), xend = c(14, 40, 66), y = 22.5, yend = 19, linewidth = 0.35, colour = "#333333") +
  arrow_(10, 19, 10, 15.5) + arrow_(30, 19, 30, 15.5) + arrow_(50, 19, 50, 15.5) + arrow_(70, 19, 70, 15.5) +
  arrow_(72, 50.5, 90, 15.5) + arrow_(89, 50.5, 90, 15.5)
save_fig(pD, "fig_design", 115)

# =============================================================================
# fig_knockoff: final inference of 09c (Fig. 5)
# =============================================================================
log_msg("==== fig_knockoff（图 5）====")
UNIT_LAB <- c(all = "All sections (n = 37)", Control = "Control (8)", earlyAD = "Early AD (9)", AD = "Late AD (10)", AD_DS = "DSAD (10)")
tb <- do.call(rbind, lapply(names(r09c$tables), function(u) cbind(r09c$tables[[u]], unit_key = u)))
tb <- tb[is.finite(tb$p_emp), ]
tb$unit <- factor(UNIT_LAB[tb$unit_key], levels = UNIT_LAB)
# check: number ranking first and number selected in each unit
for (u in names(r09c$tables)) {
  t <- r09c$tables[[u]]
  s <- r09c$summary[r09c$summary$unit == u & r09c$summary$predictor_genes_in_response == "excluded", ]
  check(sum(t$kappa == 0, na.rm = TRUE) == s$n_real_first && sum(t$selected) == s$n_selected,
        paste0(u, "：真实配对排第一 ", s$n_real_first, " 条（期望 ", round(s$expected_first, 1), "），入选 ", s$n_selected, " 条，p ≤ 0.05 共 ", s$n_p_at_most_0.05, " 条（与 09c 一致）"))
}
check(sum(tb$selected) == 0, "任何分析单元都没有入选的边")
FIRST <- c(`FALSE` = "Other", `TRUE` = "Real pair ranks first")
tb$status <- factor(FIRST[as.character(tb$kappa == 0)], levels = FIRST)
lim <- range(c(tb$real, tb$decoy_max))
pK1 <- ggplot(tb[order(tb$status), ], aes(decoy_max, real, colour = status, shape = status)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, linetype = 2, colour = "grey40") +
  geom_point(size = 0.9, alpha = 0.85) +
  facet_wrap(~unit, nrow = 1) + scale_x_log10(limits = lim) + scale_y_log10(limits = lim) +
  scale_colour_manual(values = c("grey60", "#0072B2"), name = NULL) + scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(x = "Maximum decoy score (40 decoys)", y = "Real-pair score") + th + theme(legend.position = "top")
pK2 <- ggplot(tb, aes(p_emp)) + geom_histogram(breaks = seq(0, 1, 0.1), fill = "#7F7F7F", colour = "white", linewidth = 0.2) +
  geom_hline(aes(yintercept = n_tot / 10), data = data.frame(unit = factor(names(table(tb$unit)), levels = levels(tb$unit)), n_tot = as.numeric(table(tb$unit))),
             linewidth = 0.3, linetype = 2, colour = "#D55E00") +
  facet_wrap(~unit, nrow = 1) + scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
  labs(x = "Empirical p (real pair vs 40 decoys)", y = "Edges") + th
sh <- r09c$shared
nf <- (r09c$tables$AD$kappa == 0) + (r09c$tables$AD_DS$kappa == 0)
check(identical(sh$edge, r09c$tables$AD$edge) && sum(nf == 2) == 0 && sum(sh$selected) == 0, "LOAD 与 DSAD：没有在两组都排第一的边，没有入选的边")
sh$status <- factor(ifelse(nf == 1, "First in one group", "Other"), levels = c("Other", "First in one group"))
pK3 <- ggplot(sh[order(sh$status), ], aes(p_LOAD, p_DSAD, colour = status, shape = status)) +
  geom_point(size = 1, alpha = 0.85) +
  geom_hline(yintercept = 0.05, linewidth = 0.3, linetype = 2, colour = "grey40") + geom_vline(xintercept = 0.05, linewidth = 0.3, linetype = 2, colour = "grey40") +
  scale_colour_manual(values = c("grey60", "#0072B2"), name = NULL) + scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(x = "Empirical p, late AD", y = "Empirical p, DSAD") + th + theme(legend.position = "top")
# d: what the predictor genes contributed when they were kept among the responses
ex <- r09c$tables$all
OWN <- c(`FALSE` = "Own genes not among the targets", `TRUE` = "Own ligand or receptor among the targets")
ex$own <- factor(OWN[as.character(ex$real_gene_in_targets)], levels = OWN)
labd <- ex[ex$edge %in% c("EX|CDH3|CDH3|INH", "INH|CDH3|CDH3|EX", "VASC|PECAM1|PECAM1|MG"), ]
labd$txt <- c("EX|CDH3|CDH3|INH" = "CDH3–CDH3\n(EX to INH)", "INH|CDH3|CDH3|EX" = "CDH3–CDH3\n(INH to EX)", "VASC|PECAM1|PECAM1|MG" = "PECAM1–PECAM1\n(VASC to MG)")[labd$edge]
write.csv(ex[, c("edge", "real", "incl_real", "p_emp", "incl_p_emp", "real_gene_in_targets")], file.path(OUT_DIR, "fig_knockoff_d_data.csv"), row.names = FALSE)
pK4 <- ggplot(ex[order(ex$own), ], aes(real, incl_real, colour = own, shape = own)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, linetype = 2, colour = "grey40") +
  geom_point(size = 1.1, alpha = 0.85) +
  geom_text(data = labd, aes(x = real * ifelse(edge == "INH|CDH3|CDH3|EX", 1.05, 0.95), label = txt, hjust = ifelse(edge == "INH|CDH3|CDH3|EX", 0, 1)), size = 2.3,
            lineheight = 0.9, colour = "#333333", show.legend = FALSE) +
  scale_x_log10(breaks = c(0.5, 1, 2, 5), limits = c(0.5, NA)) + scale_y_log10(breaks = c(1, 2, 5, 10), expand = expansion(mult = c(0.05, 0.08))) +
  scale_colour_manual(values = c("grey60", "#D55E00"), name = NULL) + scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(x = "Score, predictor genes removed from the responses", y = "Score, predictor genes\nkept among the responses") + th + theme(legend.position = "top")
figK <- (pK1 / pK2 / (pK3 + pK4 + plot_layout(widths = c(1, 1.7)))) + plot_layout(heights = c(1.2, 0.8, 1.15)) + plot_annotation(tag_levels = "a")
save_fig(figK, "fig_knockoff", 175)
write.csv(tb, file.path(OUT_DIR, "fig_knockoff_data.csv"), row.names = FALSE)
log_msg("18 号脚本完成")
log_close()
