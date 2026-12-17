# =============================================================================
# 05_niche_labels.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: give each Visium spot an 'enriched niche' label, used as the cell group label for stMLnet.
# Why: stMLnet requires a single label per spot. With labels from the dominant RCTD type, microglia (MG),
#   OPC and inhibitory neurons (INH) are almost never dominant (0.02%, 0.02% and 0.67% of primary-analysis spots),
#   and would disappear from the signalling network.
# Rules (no arbitrary thresholds):
#   (1) A niche is 'a spot and its 6 neighbours' (an area about 200 µm across): the RCTD weights of these 7 spots
#       are averaged first. On a single spot, the weights of minority types (microglia, OPC, INH) rest on a few counts,
#       and spot-wise labels jump almost randomly between neighbours; after neighbourhood averaging the labels form patches, which is
#       what 'niche' means. The fraction of neighbouring spots sharing a label before and after smoothing is written to the log.
#   (2) Within each section, each type's neighbourhood-averaged weight is converted to a within-section percentile, and the spot is assigned to
#       the type with the highest percentile, i.e. 'the cell type relatively most enriched in this area within this section'.
#   The label means 'X-enriched niche', not 'X cell'; cell-type attribution within a niche is determined separately by C-SIDE.
#   Why within sections rather than across the cohort: RCTD's neuronal weights rise with spot sequencing depth (in grey matter
#   the Spearman correlation between each donor's median EX weight and median count is about 0.48), and grey-matter spots of the control group
#   have clearly higher counts than the other three groups; a cohort-wide conversion would let depth differences into the labels and hence into group comparisons.
#   Conversion within sections makes each section's labels reflect only relative enrichment inside that section. Differences in cell composition between groups
#   are analysed separately after adjustment for depth, RIN and other covariates, not through niche labels.
#   dominant-type labels and spot-wise (unsmoothed) niche labels are saved as well, for sensitivity analyses.
# Input: per-spot weights from 04; 02d spot metadata; 03 spot layers.
# Output: per-spot niche and dominant-type labels (rds); niche composition and distribution statistics (csv); two supplementary figures.
# Environment: Windows + RStudio (R 4.2 or later); requires ggplot2.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "05_niches")
FIG_DIR  <- file.path(OUT_DIR, "figures")
DERIVED_DIR <- file.path(DATA_DIR, "derived")

WEIGHTS_FILE <- file.path(DERIVED_DIR, "04_rctd_spot_weights.rds")
SPOT_FILE    <- file.path(DERIVED_DIR, "02d_spot_metadata.rds")
LAYER_FILE   <- file.path(DERIVED_DIR, "03_spot_layers.rds")

CELL_TYPES <- c("ASC", "EX", "INH", "MG", "ODC", "OPC", "VASC")
COARSE_LEVELS <- c("L1", "L2-3", "L3-5", "L5-6", "WM")
DX_LEVELS <- c("Control", "earlyAD", "AD", "AD_DS")
DX_LABELS <- c(Control = "Control", earlyAD = "Early AD", AD = "Late AD", AD_DS = "DSAD")
TYPE_COLORS <- c(ASC = "#E69F00", EX = "#0072B2", INH = "#56B4E9", MG = "#D55E00",
                 ODC = "#999999", OPC = "#CC79A7", VASC = "#009E73")
MM <- 1 / 25.4
FONT <- "sans"
BASE_PT <- 7

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, OUT_DIR, FIG_DIR, DERIVED_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "05_niches_%Y%m%d_%H%M%S.log"))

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

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("未安装 ggplot2，请先运行 install.packages(\"ggplot2\")")
}
suppressPackageStartupMessages(library(ggplot2))

for (f in c(WEIGHTS_FILE, SPOT_FILE, LAYER_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f, "（需先运行 02d、03、04）")
  }
}

# =============================================================================
# Part 1: niche labels
# =============================================================================
log_msg("==== 第一部分：龛位标签 ====")

wts <- readRDS(WEIGHTS_FILE)
spot <- readRDS(SPOT_FILE)
layers <- readRDS(LAYER_FILE)
check(identical(rownames(spot), rownames(wts)) && identical(rownames(spot), rownames(layers)),
      "权重表、斑点元数据、分层表条码顺序一致")

W <- as.matrix(wts[, CELL_TYPES])
ref <- spot$in_primary & wts$deconvolved
dec <- wts$deconvolved
log_msg("主分析且已解卷积的斑点 ", format(sum(ref), big.mark = ","), " 个")

# neighbouring spots: (row, col) offsets (0, ±2) and (±1, ±1) on the Visium hexagonal array
nb_off <- rbind(c(0, 2), c(0, -2), c(1, 1), c(1, -1), c(-1, 1), c(-1, -1))
key_all <- paste(spot$Sample, spot$row_local, spot$col_local)
check(!anyDuplicated(key_all), "同一样本内斑点阵列坐标无重复")
nb_idx <- sapply(seq_len(nrow(nb_off)), function(k) {
  match(paste(spot$Sample, spot$row_local + nb_off[k, 1], spot$col_local + nb_off[k, 2]), key_all)
})
Wd <- W
Wd[!dec, ] <- NA
Wsm <- Wd
for (k in CELL_TYPES) {
  Wsm[, k] <- rowMeans(cbind(Wd[, k], sapply(seq_len(ncol(nb_idx)), function(i) Wd[nb_idx[, i], k])), na.rm = TRUE)
}
Wsm[!dec, ] <- NA

# within each section, build an empirical distribution function from that section's deconvolved spots; ties in percentile go to the larger weight
label_by_pct <- function(M) {
  out <- rep(NA_character_, nrow(M))
  for (s in unique(spot$Sample)) {
    j <- which(spot$Sample == s & dec)
    P <- sapply(CELL_TYPES, function(k) stats::ecdf(M[j, k])(M[j, k]))
    out[j] <- CELL_TYPES[max.col(P + M[j, , drop = FALSE] * 1e-9, ties.method = "first")]
  }
  factor(out, levels = CELL_TYPES)
}
niche <- label_by_pct(Wsm)
niche_raw <- label_by_pct(W)
dominant <- wts$dominant
check(all(is.na(niche) == !dec), "只有未解卷积的斑点没有龛位标签")

agree <- function(l) {
  v <- unlist(lapply(seq_len(ncol(nb_idx)), function(i) {
    j <- nb_idx[, i]
    ok <- ref & !is.na(j) & !is.na(l)
    ok[ok] <- ref[j[ok]] & !is.na(l[j[ok]])
    l[ok] == l[j[ok]]
  }))
  mean(v)
}
f0 <- prop.table(table(niche[ref]))
log_msg("相邻斑点标签一致的比例：邻域平均后 ", sprintf("%.3f", agree(niche)), "；逐斑点 ",
        sprintf("%.3f", agree(niche_raw)), "；按标签频率随机分配的期望 ", sprintf("%.3f", sum(f0^2)))

log_msg("主分析斑点的龛位标签分布（%）：")
print(round(100 * prop.table(table(niche[ref])), 2))
log_msg("主分析斑点的主导类型分布（%），作对照：")
print(round(100 * prop.table(table(dominant[ref])), 2))
log_msg("龛位（行）与主导类型（列）交叉表（主分析斑点数）：")
print(table(niche = niche[ref], dominant = dominant[ref]))

# meaning of the niches: mean weights in each niche
nb <- t(sapply(CELL_TYPES, function(k) colMeans(W[ref & niche %in% k, , drop = FALSE])))
log_msg("各龛位的平均细胞类型权重（行 = 龛位）：")
print(round(nb, 3))
diag_vs <- sapply(CELL_TYPES, function(k) nb[k, k] / mean(W[ref, k]))
log_msg("各龛位中，同名细胞类型的平均权重是全体斑点平均的倍数：")
print(round(diag_vs, 2))
check(all(diag_vs > 1), "每个龛位中，同名细胞类型的权重都高于全体平均")
write.csv(data.frame(niche = rownames(nb), round(nb, 4), n_spots = as.integer(table(niche[ref])[rownames(nb)])),
          file.path(OUT_DIR, "05_niche_composition.csv"), row.names = FALSE)

# =============================================================================
# Part 2: distribution of niches across cortical layers and diagnostic groups
# =============================================================================
log_msg("==== 第二部分：分布 ====")

lay <- layers$layer_coarse
log_msg("各粗分层中的龛位构成（%，主分析斑点）：")
print(round(100 * prop.table(table(layer = lay[ref], niche = niche[ref]), 1), 1))

frac <- as.data.frame.matrix(prop.table(table(spot$Sample[ref], niche[ref]), 1))
log_msg("每张切片的龛位占比范围（切片内换算，各切片应大致均衡）：")
print(round(apply(frac[, CELL_TYPES], 2, range), 3))
frac$Sample <- rownames(frac)
write.csv(frac, file.path(OUT_DIR, "05_niche_fraction_per_section.csv"), row.names = FALSE)

# =============================================================================
# Part 3: output
# =============================================================================
log_msg("==== 第三部分：输出 ====")

out <- data.frame(barcode = rownames(spot), Sample = spot$Sample, niche = niche, niche_raw = niche_raw,
                  dominant = dominant, row.names = rownames(spot))
for (k in CELL_TYPES) {
  out[[paste0("nbr_", k)]] <- Wsm[, k]
}
check(identical(rownames(out), rownames(spot)), "输出条码顺序与斑点元数据一致")
saveRDS(out, file.path(DERIVED_DIR, "05_spot_niches.rds"))
log_msg("每斑点龛位与主导类型标签：", file.path(DERIVED_DIR, "05_spot_niches.rds"))

pdf_dev <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
save_fig <- function(p, name, w_mm, h_mm) {
  png_f <- file.path(FIG_DIR, paste0(name, ".png"))
  pdf_f <- file.path(FIG_DIR, paste0(name, ".pdf"))
  ggsave(png_f, p, width = w_mm * MM, height = h_mm * MM, dpi = 600, units = "in")
  ggsave(pdf_f, p, width = w_mm * MM, height = h_mm * MM, units = "in", device = pdf_dev)
  check(file.exists(png_f) && file.exists(pdf_f), paste0("图已写出：", name))
}
theme_pub <- theme_classic(base_size = BASE_PT, base_family = FONT) +
  theme(strip.background = element_blank(), strip.text = element_text(size = BASE_PT),
        legend.key.size = unit(3, "mm"), plot.title = element_text(size = BASE_PT + 1, face = "bold"))

# Fig. 05a: cell-type composition of each niche (each column standardised by the overall mean, showing fold enrichment)
enr <- sweep(nb, 2, colMeans(W[ref, , drop = FALSE]), "/")
hdf <- data.frame(niche = rep(rownames(enr), ncol(enr)), type = rep(colnames(enr), each = nrow(enr)),
                  fold = as.vector(enr), w = as.vector(nb))
hdf$niche <- factor(hdf$niche, levels = rev(CELL_TYPES))
hdf$type <- factor(hdf$type, levels = CELL_TYPES)
p_a <- ggplot(hdf, aes(type, niche, fill = log2(fold))) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", w)), size = (BASE_PT - 1) / ggplot2::.pt, family = FONT) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       name = "log2 fold vs\nall spots") +
  labs(x = "RCTD cell-type weight", y = "Niche label",
       title = "Composition of enrichment niches (numbers: mean weight)") +
  theme_pub + theme(axis.line = element_blank(), axis.ticks = element_blank())
save_fig(p_a, "05a_niche_composition", w_mm = 110, h_mm = 70)

# Fig. 05b: spatial distribution of niches in all sections
short_id <- function(x) {
  x <- sub("^Nov_24_2021_VisiumHuman_", "Nov24_", x)
  x <- sub("^Dec_(13|20)_2021_Human", "Dec\\1_", x)
  sub("^Oct_2021_", "Oct_", x)
}
sdf <- data.frame(Sample = spot$Sample, Diagnosis = as.character(spot$Diagnosis), in_primary = spot$in_primary,
                  x = spot$x_um / 1000, y = spot$y_um / 1000, niche = niche)
sdf <- sdf[!is.na(sdf$niche), ]
ord <- unique(sdf[order(factor(sdf$Diagnosis, levels = DX_LEVELS), sdf$Sample), c("Sample", "Diagnosis", "in_primary")])
ord$lab <- paste0(DX_LABELS[ord$Diagnosis], "\n", short_id(ord$Sample), ifelse(ord$in_primary, "", " (excl.)"))
sdf$panel <- factor(ord$lab[match(sdf$Sample, ord$Sample)], levels = ord$lab)
p_b <- ggplot(sdf, aes(x, y, fill = niche)) +
  geom_tile(width = 0.1, height = 0.05 * sqrt(3)) +
  scale_fill_manual(values = TYPE_COLORS, name = "Enrichment niche") +
  scale_y_reverse() + coord_equal() +
  facet_wrap(~ panel, ncol = 7) +
  labs(x = "mm", y = "mm", title = "Enrichment niches in all Visium sections") +
  theme_pub + theme(strip.text = element_text(size = BASE_PT - 2), axis.text = element_text(size = BASE_PT - 2),
                    legend.position = "bottom")
save_fig(p_b, "05b_niche_maps", w_mm = 183, h_mm = 220)

log_msg("05 号脚本完成")
log_close()
