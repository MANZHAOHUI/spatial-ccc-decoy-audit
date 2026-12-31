# =============================================================================
# 19_supp_figures.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: supplementary figures (600 dpi PNG + PDF, 180 mm wide), all drawn from result tables of the delivered scripts:
#   figS1_rank: distribution of the real pair's importance rank among 'itself + 6 decoys' in the replacement design (10, 12).
#   figS2_samples: sample checks - XIST and Y-linked gene expression against recorded sex (02b); median genes detected per spot (02).
#   figS3_deconvolution: agreement of RCTD with the authors' SPOTlight at sample-mean level; mean cell-type weights per layer (04).
#   figS4_niche: mean cell-type weights per niche; niche fractions per section (05).
#   figS5_detection: real-pair score in the decoy-calibrated inference (09c) against Visium detection rates of ligand/receptor (whether sparse genes score higher).
#   Also logged: (1) near-field share of the 1/d weight on the Visium hexagonal lattice (central spot of a section, within 300 µm); (2) sign tests of the 10/12 feature-level win rates
#   summarised per cell-type pair; (3) absolute level of real-pair and decoy scores in 09c (mean t² ≈ 1 under the null).
#   Key numbers in the figures are checked one by one against the script logs (any mismatch stops the script).
# Input: result tables of 02, 02b, 02d, 04, 05, 10 and 12 under PROJ_DIR/results/; 07_visium_counts.rds,
#       09c_response_exclusion.rds under DATA_DIR/derived/.
# Output: figures and plotting data tables under PROJ_DIR/results/19_supp_figures/; log.
# Environment: Windows + RStudio. Run the whole script with the Source button; about 1 minute.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "19_supp_figures")
RES_DIR  <- file.path(PROJ_DIR, "results")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
IN <- c(rank10 = "10_stmlnet_audit/10_rank_per_edge.csv", rank12 = "12_demo_audit/12_rank_per_edge.csv",
        sex = "02b_identity/02b_sample_identity.csv", qc = "02_metadata_qc/02_donor_qc.csv",
        samp = "02d_decisions/02d_sample_table.csv",
        rctd = "04_rctd/04_rctd_vs_spotlight_sample_means.csv", layer = "04_rctd/04_rctd_weights_by_layer.csv",
        niche = "05_niches/05_niche_composition.csv", nfrac = "05_niches/05_niche_fraction_per_section.csv")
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
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "19_supp_figures_%Y%m%d_%H%M%S.log"))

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
  if (!file.exists(file.path(RES_DIR, f))) stop("找不到 ", f, "（需先运行对应脚本）")
}
rd <- function(k) read.csv(file.path(RES_DIR, IN[k]), check.names = FALSE, stringsAsFactors = FALSE)

OKABE <- c(ASC = "#E69F00", EX = "#56B4E9", INH = "#009E73", MG = "#F0E442", ODC = "#0072B2", OPC = "#D55E00", VASC = "#CC79A7")
CT_LAB <- c(ASC = "Astrocyte", EX = "Excitatory neuron", INH = "Inhibitory neuron", MG = "Microglia",
            ODC = "Oligodendrocyte", OPC = "OPC", VASC = "Vascular")
DX_LAB <- c(Control = "Control", earlyAD = "Early AD", AD = "Late AD", AD_DS = "DSAD")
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
# figS1_rank: rank distribution of the real pair
# =============================================================================
log_msg("==== figS1_rank ====")
r10 <- rd("rank10")
r12 <- rd("rank12")
check(nrow(r10) == 176 && all(r10$n_decoy %in% 5:6), "AD：176 条真实配对，各 5–6 个诱饵（3 条边有一个诱饵特征为常数被 stMLnet 规则去除）")
check(nrow(r12) == 767 && all(r12$n_decoy == 6), "示范数据：767 条真实配对，各 6 个诱饵（与 12 号日志一致）")
check(sum(r10$rank == 1) == 12, "AD：排第一 12 条（与 10 号日志一致）")
check(sum(r12$rank == 1) == 54, "示范数据：排第一 54 条（与 12 号日志一致）")
rk <- rbind(data.frame(dataset = "AD cortex (176 pairs)", rank = r10$rank),
            data.frame(dataset = "stMLnet tutorial data (767 pairs)", rank = r12$rank))
rk_tab <- as.data.frame(table(dataset = rk$dataset, rank = factor(rk$rank, levels = 1:7)))
rk_tab$frac <- ave(rk_tab$Freq, rk_tab$dataset, FUN = function(x) x / sum(x))
log_msg("名次分布（比例）：")
print(reshape(rk_tab[, c("dataset", "rank", "frac")], idvar = "dataset", timevar = "rank", direction = "wide"), row.names = FALSE, digits = 3)
pS1 <- ggplot(rk_tab, aes(rank, frac)) +
  geom_col(fill = "#7F7F7F", width = 0.75) +
  geom_hline(yintercept = 1 / 7, linetype = 2, colour = "#D55E00") +
  facet_wrap(~dataset) +
  # dashed line: expected fraction 1/7 per rank under full exchangeability (in AD 3 edges have only 5 decoys, expectation 1/6, negligible effect)
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Rank of the real pair among itself and its six decoys (mean normalised importance)",
       y = "Fraction of real pairs") + th
save_fig(pS1, "figS1_rank", 70)
write.csv(rk_tab, file.path(OUT_DIR, "figS1_rank_data.csv"), row.names = FALSE)

# =============================================================================
# figS2_samples: sample checks
# =============================================================================
log_msg("==== figS2_samples ====")
sx <- rd("sex")
qc <- rd("qc")
sm <- rd("samp")
check(nrow(sx) == 39 && nrow(qc) == 39 && nrow(sm) == 39, "三张样本表均为 39 行")
sx$batch <- ifelse(grepl("^Oct_2021", sx$Sample), "Oct_2021 batch", "Other batches")
sx$Diagnosis <- factor(DX_LAB[sx$Diagnosis], levels = DX_LAB)
check(sum(!sx$Sex_match) == 9, "记录性别与表达性别不一致的切片 9 张（Oct_2021 批次 8 张 + 1 张）（与 02d 日志一致）")
check(all(!sx$Sex_match[sx$batch == "Oct_2021 batch"]), "Oct_2021 批次 8 张切片全部不一致（与 02d 日志一致）")
sx$Sex <- factor(sx$Sex, levels = c("F", "M"), labels = c("Recorded female", "Recorded male"))
pS2a <- ggplot(sx, aes(XIST_cpm + 1, chrY_cpm + 1, colour = Sex, shape = batch)) +
  geom_point(size = 1.8, alpha = 0.9) +
  geom_text(data = sx[!sx$Sex_match & sx$batch != "Oct_2021 batch", ], aes(label = Sample), size = 2, hjust = -0.12, vjust = 0.4, colour = "#333333", show.legend = FALSE) +
  scale_x_log10() + scale_y_log10() + coord_cartesian(clip = "off") +
  scale_colour_manual(values = c("#CC79A7", "#0072B2"), name = NULL) +
  scale_shape_manual(values = c(17, 16), name = NULL) +
  labs(x = "XIST (CPM + 1)", y = "Y-linked genes (CPM + 1)") + th +
  theme(legend.position = "top", legend.box = "vertical", legend.spacing.y = unit(0, "mm"))
qc$Diagnosis <- factor(DX_LAB[qc$Diagnosis], levels = DX_LAB)
qc$in_primary <- sm$in_primary[match(qc$Sample, sm$Sample)]
check(sum(!qc$in_primary) == 2, "主分析不纳入的切片 2 张（与 02d 日志一致）")
check(min(qc$median_nFeature) == 398, "每斑点检出基因中位数最低 398（与 02 号日志一致）")
qc$status <- ifelse(qc$in_primary, "Primary analysis (37)", "Excluded (2)")
set.seed(1)
pS2b <- ggplot(qc, aes(Diagnosis, median_nFeature)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, colour = "#7F7F7F") +
  geom_jitter(aes(colour = status), width = 0.15, size = 1.6) +
  scale_colour_manual(values = c("Primary analysis (37)" = "#0072B2", "Excluded (2)" = "#D55E00"), name = NULL) +
  labs(x = NULL, y = "Median detected genes per spot") + th + theme(legend.position = "top")
figS2 <- (pS2a | pS2b) + plot_annotation(tag_levels = "a")
save_fig(figS2, "figS2_samples", 85)
write.csv(sx[, c("Sample", "Diagnosis", "Sex", "batch", "XIST_cpm", "chrY_cpm", "Sex_expr", "Sex_match")], file.path(OUT_DIR, "figS2a_data.csv"), row.names = FALSE)
write.csv(qc[, c("Sample", "Diagnosis", "median_nFeature", "status")], file.path(OUT_DIR, "figS2b_data.csv"), row.names = FALSE)

# =============================================================================
# figS3_deconvolution: RCTD versus SPOTlight; mean weights per layer
# =============================================================================
log_msg("==== figS3_deconvolution ====")
rc <- rd("rctd")
check(nrow(rc) == 7 * 37, "RCTD 对 SPOTlight 的样本均值表为 7 类 x 37 个主分析样本")
rho <- sapply(split(rc, rc$cell_type), function(d) cor(d$RCTD, d$SPOTlight, method = "spearman"))
log_msg("样本均值层的 Spearman 相关：")
print(round(rho, 3))
check(abs(rho["EX"] - 0.946) < 0.0015 && abs(rho["ODC"] - 0.960) < 0.0015, "EX 0.946、ODC 0.960（与 04 号日志一致）")
CT_SHORT <- c(ASC = "Astrocyte", EX = "Exc. neuron", INH = "Inh. neuron", MG = "Microglia", ODC = "Oligo.", OPC = "OPC", VASC = "Vascular")
rc$lab <- sprintf("%s\nρ = %.2f", CT_SHORT[rc$cell_type], rho[rc$cell_type])
rc$lab <- factor(rc$lab, levels = unique(rc$lab[order(match(rc$cell_type, names(OKABE)))]))
pS3a <- ggplot(rc, aes(SPOTlight, RCTD, colour = cell_type)) +
  geom_abline(linetype = 2, colour = "grey60") +
  geom_point(size = 1.2, alpha = 0.8, show.legend = FALSE) +
  facet_wrap(~lab, scales = "free", nrow = 2) +
  scale_colour_manual(values = OKABE) +
  scale_x_continuous(breaks = scales::breaks_extended(n = 3)) + scale_y_continuous(breaks = scales::breaks_extended(n = 3)) +
  labs(x = "SPOTlight proportion (published), section mean", y = "RCTD weight, section mean") + th +
  theme(strip.text = element_text(size = 6.2), strip.clip = "off", axis.text = element_text(size = 5.8))
ly <- rd("layer")
check(abs(ly$ODC[ly$layer == "WM"] - 0.578) < 0.0015 && abs(ly$EX[ly$layer == "L3-5"] - 0.511) < 0.0015,
      "ODC 在 WM 0.578、EX 在 L3-5 0.511（与 04 号日志一致）")
lyl <- reshape(ly, direction = "long", varying = list(names(OKABE)), v.names = "weight", timevar = "cell_type", times = names(OKABE), idvar = "layer")
lyl$layer <- factor(lyl$layer, levels = c("L1", "L2-3", "L3-5", "L5-6", "WM"))
lyl$cell_type <- factor(lyl$cell_type, levels = names(OKABE))
pS3b <- ggplot(lyl, aes(layer, weight, fill = cell_type)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = OKABE, labels = CT_LAB, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Cortical layer", y = "Mean RCTD weight") + th
figS3 <- (pS3a | pS3b) + plot_layout(widths = c(2.1, 1)) + plot_annotation(tag_levels = "a")
save_fig(figS3, "figS3_deconvolution", 95)
write.csv(rc, file.path(OUT_DIR, "figS3a_data.csv"), row.names = FALSE)
write.csv(lyl, file.path(OUT_DIR, "figS3b_data.csv"), row.names = FALSE)

# =============================================================================
# figS4_niche: niche composition and fractions per section
# =============================================================================
log_msg("==== figS4_niche ====")
nc <- rd("niche")
nf <- rd("nfrac")
check(nrow(nc) == 7 && sum(nc$n_spots) == 108322, "7 个龛位，共 108,322 个斑点（与 05 号日志一致）")
check(nrow(nf) == 37, "37 张切片的龛位占比")
ncl <- reshape(nc[, c("niche", names(OKABE))], direction = "long", varying = list(names(OKABE)), v.names = "weight", timevar = "cell_type", times = names(OKABE), idvar = "niche")
ncl$niche <- factor(ncl$niche, levels = names(OKABE))
ncl$cell_type <- factor(ncl$cell_type, levels = names(OKABE))
pS4a <- ggplot(ncl, aes(niche, weight, fill = cell_type)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = OKABE, labels = CT_LAB, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Niche label", y = "Mean RCTD weight") + th
nfl <- reshape(nf, direction = "long", varying = list(names(OKABE)), v.names = "frac", timevar = "niche", times = names(OKABE), idvar = "Sample")
nfl$niche <- factor(nfl$niche, levels = names(OKABE))
check(min(nfl$frac) > 0.07 && max(nfl$frac) < 0.29, "各切片龛位占比在 0.07–0.29 之间（与 05 号日志一致）")
pS4b <- ggplot(nfl, aes(niche, frac, fill = niche)) +
  geom_boxplot(outlier.size = 0.6, width = 0.6, show.legend = FALSE) +
  geom_hline(yintercept = 1 / 7, linetype = 2, colour = "grey50") +
  scale_fill_manual(values = OKABE) +
  labs(x = "Niche label", y = "Fraction of spots per section") + th
figS4 <- (pS4a | pS4b) + plot_annotation(tag_levels = "a")
save_fig(figS4, "figS4_niche", 70)
write.csv(ncl, file.path(OUT_DIR, "figS4a_data.csv"), row.names = FALSE)
write.csv(nfl, file.path(OUT_DIR, "figS4b_data.csv"), row.names = FALSE)

# =============================================================================
# log item (1): near-field share of the 1/d weight on the Visium hexagonal lattice (pure geometry, independent of data)
# =============================================================================
log_msg("==== 1/d 核的近场权重占比（六角格几何）====")
hex_grid <- function(nc, nr) {
  g <- expand.grid(col = 0:(nc - 1), row = 0:(nr - 1))
  g <- g[(g$col + g$row) %% 2 == 0, ]
  cbind(x = g$col * 50, y = g$row * 50 * sqrt(3))   # neighbouring spot centres in a row are 100 µm apart
}
near_share <- function(G, r) {
  ctr <- which.min((G[, 1] - mean(G[, 1]))^2 + (G[, 2] - mean(G[, 2]))^2)
  d <- sqrt((G[, 1] - G[ctr, 1])^2 + (G[, 2] - G[ctr, 2])^2)
  d <- d[d > 0]
  sum(1 / d[d <= r]) / sum(1 / d)
}
G1 <- hex_grid(78, 78)      # 3,042 spots, 3.85 x 6.67 mm: comparable to the median spot count of this study's sections (108,322 / 37 ≈ 2,928)
G2 <- hex_grid(128, 78)     # 4,992 spots, 6.35 x 6.67 mm: close to the full 6.5 mm square Visium capture area
for (G in list(G1, G2)) {
  log_msg("  六角格 ", nrow(G), " 个斑点（", round(diff(range(G[, 1])) / 1000, 2), " x ", round(diff(range(G[, 2])) / 1000, 2),
          " mm）：中心斑点 1/d 总权重中来自 300 µm 以内的比例 ", round(100 * near_share(G, 300), 1), "%，1,000 µm 以内 ",
          round(100 * near_share(G, 1000), 1), "%")
}

# =============================================================================
# log item (2): 10/12 feature-level win rates summarised per cell-type pair
# =============================================================================
log_msg("==== 特征层面胜率的类型对层面符号检验 ====")
cp_sign <- function(r, cp, label) {
  for (tp in c("swap_ligand", "swap_receptor", "matched")) {
    w <- r[[paste0("win_", tp)]]
    ok <- !is.na(w)
    cpm <- tapply(w[ok] - 0.5, cp[ok], median)
    st <- binom.test(sum(cpm > 0), max(1, sum(cpm != 0)))
    log_msg("  ", label, " / ", tp, "：类型对内胜率中位数 > 0.5 的 ", sum(cpm > 0), " 对、< 0.5 的 ", sum(cpm < 0), " 对、= 0.5 的 ",
            sum(cpm == 0), " 对（共 ", length(cpm), "）；符号检验 p = ", signif(st$p.value, 2))
  }
}
cp_sign(r10, sub("^([^|]+)\\|[^|]+\\|[^|]+\\|([^|]+)$", "\\1-\\2", r10$edge), "AD")
cp_sign(r12, sub("\\|.*$", "", r12$edge), "示范数据")

# =============================================================================
# figS5_detection: 09c real-pair score against gene detection rate; absolute level of scores
# =============================================================================
log_msg("==== figS5_detection ====")
for (f in c("07_visium_counts.rds", "09c_response_exclusion.rds")) {
  if (!file.exists(file.path(DERIVED_DIR, f))) stop("找不到 ", f)
}
if (!requireNamespace("Matrix", quietly = TRUE)) stop("缺少 R 包 Matrix")
suppressPackageStartupMessages(library(Matrix))   # row names and comparison operators of sparse count matrices need the Matrix namespace
r09c <- readRDS(file.path(DERIVED_DIR, "09c_response_exclusion.rds"))
E <- r09c$edges
tb <- r09c$tables[["all"]]
check(nrow(tb) == 180 && setequal(tb$edge, E$edge), "09c 合并单元结果表含 180 条边")
log_msg("09c 合并单元：真实配对得分（下游靶基因 S×R 的 t² 均值）中位数 ", round(median(tb$real), 3), "，诱饵得分中位数的中位数 ",
        round(median(tb$decoy_median), 3), "，诱饵最大值的中位数 ", round(median(tb$decoy_max), 3), "（全部为零假设时 t² 均值约 1）")
vc <- readRDS(file.path(DERIVED_DIR, "07_visium_counts.rds"))
if (is.list(vc) && !inherits(vc, "Matrix")) vc <- vc[[1]]
sm <- rd("samp")
genes <- unique(c(E$ligand, E$receptor))
check(all(genes %in% rownames(vc)), "180 条边的配体与受体都在 Visium 计数矩阵中")
det <- Matrix::rowMeans(vc[genes, , drop = FALSE] > 0)
rm(vc)
invisible(gc())
tb$det_ligand <- det[E$ligand[match(tb$edge, E$edge)]]
tb$det_receptor <- det[E$receptor[match(tb$edge, E$edge)]]
tb$det_min <- pmin(tb$det_ligand, tb$det_receptor)
log_msg("真实配对排第一的边及其配体/受体检出率（入选 ", sum(tb$selected), " 条）：")
print(tb[tb$kappa == 0, c("edge", "real", "p_emp", "det_ligand", "det_receptor")], row.names = FALSE, digits = 3)
rho_det <- cor(tb$det_min, tb$real, method = "spearman")
log_msg("真实配对得分与配体/受体检出率较低者的 Spearman 相关：", round(rho_det, 3), "（180 条边）")
check(sum(tb$selected) == 0, "合并单元没有入选的边")
tb$status <- factor(ifelse(tb$kappa == 0, "Real pair ranks first", "Other"), levels = c("Other", "Real pair ranks first"))
tb <- tb[order(tb$status), ]
pS5 <- ggplot(tb, aes(det_min, real, colour = status, shape = status)) +
  geom_point(size = 1.2, alpha = 0.9) +
  scale_x_log10(labels = function(v) paste0(signif(100 * v, 2), "%")) + scale_y_log10() +
  scale_colour_manual(values = c("grey60", "#0072B2"), name = NULL) + scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(x = "Detection rate of the less-detected gene of the pair (fraction of spots)", y = "Real-pair score (all 37 sections)") +
  th + theme(legend.position = "top")
save_fig(pS5, "figS5_detection", 75)
write.csv(tb[, c("edge", "real", "decoy_median", "decoy_max", "p_emp", "selected", "det_ligand", "det_receptor", "det_min")],
          file.path(OUT_DIR, "figS5_detection_data.csv"), row.names = FALSE)

log_msg("19 号脚本完成")
log_close()
