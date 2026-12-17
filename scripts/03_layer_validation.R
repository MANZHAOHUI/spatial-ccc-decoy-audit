# =============================================================================
# 03_layer_validation.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: verify and merge the authors' cortical layer annotations into the common labels used for layer-wise analyses.
#   (1) test the biological meaning of the authors' 9 layer labels with classical layer marker genes;
#   (2) merge them into 5 coarse layers (L1, L2-3, L3-5, L5-6, WM) by a correspondence fixed in advance;
#   (3) test the consistency of each sample's layer labels with the whole cohort (leave-one-out);
#   (4) tabulate each donor's layer composition and check whether it varies with diagnostic group (a potential confounder for later comparisons).
# Note: the authors obtained layer labels by joint clustering of the 39 sections (BayesSpace); in names such as L3/4 and L3/4/5
#   overlap in meaning, so they are verified and merged rather than re-clustered from scratch.
# Input: the Visium object verified in 01 (marker-gene counts only); the corrected spot metadata from 02d.
# Output: spot layer table (rds), label check and composition tables (csv), three supplementary figures (600 dpi PNG + PDF).
# Environment: Windows + RStudio (R 4.2 or later); requires SeuratObject, Matrix and ggplot2.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "03_layers")
FIG_DIR  <- file.path(OUT_DIR, "figures")
DERIVED_DIR <- file.path(DATA_DIR, "derived")

VISIUM_FILE <- file.path(DATA_DIR, "GSE233208_Human_visium_ADDS_seurat_processed.rds.gz")
SPOT_FILE   <- file.path(DERIVED_DIR, "02d_spot_metadata.rds")
ASSAY <- "Spatial"

# author labels to coarse layers: fixed in advance from the label names, without looking at the data
FINE_LEVELS   <- c("L1", "L2/3", "L3/4", "L3/4/5", "L5/6", "L6b", "WM1", "WM2", "WM3")
COARSE_MAP    <- c("L1" = "L1", "L2/3" = "L2-3", "L3/4" = "L3-5", "L3/4/5" = "L3-5",
                   "L5/6" = "L5-6", "L6b" = "L5-6", "WM1" = "WM", "WM2" = "WM", "WM3" = "WM")
COARSE_LEVELS <- c("L1", "L2-3", "L3-5", "L5-6", "WM")

# classical layer marker genes (the layer each is enriched in, in parentheses)
MARKERS <- c("AQP4", "GFAP",                 # L1 (subpial astrocytes)
             "CUX2", "LAMP5", "HPCAL1",       # L2-3
             "RORB",                          # L4
             "PCP4", "FEZF2", "BCL11B",       # L5
             "TLE4", "KRT17", "SEMA3E",       # L6
             "CCN2", "NXPH4",                 # L6b
             "SNAP25",                        # grey-matter neurons
             "MOBP", "PLP1", "MBP")           # white matter
# coarse layer in which each marker should peak (used only for checking; written to the log)
EXPECT_PEAK <- list(AQP4 = "L1", CUX2 = c("L2-3", "L3-5"), RORB = "L3-5",
                    PCP4 = c("L3-5", "L5-6"), TLE4 = "L5-6", SNAP25 = c("L2-3", "L3-5", "L5-6"),
                    MOBP = "WM")
MIN_SPOTS_LAYER <- 30   # minimum number of spots per coarse layer for the per-sample consistency test

# figure specification: journal double column 183 mm, single column 89 mm; 7 pt text; 600 dpi PNG + PDF with embedded fonts
MM <- 1 / 25.4
FONT <- "sans"          # Arial on Windows
BASE_PT <- 7
DX_LEVELS <- c("Control", "earlyAD", "AD", "AD_DS")
DX_LABELS <- c(Control = "Control", earlyAD = "Early AD", AD = "Late AD", AD_DS = "DSAD")
LAYER_COLORS <- c("L1" = "#CC79A7", "L2-3" = "#E69F00", "L3-5" = "#009E73",
                  "L5-6" = "#0072B2", "WM" = "#BBBBBB")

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
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "03_layers_%Y%m%d_%H%M%S.log"))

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

for (p in c("SeuratObject", "Matrix", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("未安装 ", p, "，请先运行 install.packages(\"", p, "\")")
  }
}
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(ggplot2)
})
log_msg("SeuratObject ", as.character(packageVersion("SeuratObject")),
        "；ggplot2 ", as.character(packageVersion("ggplot2")))

for (f in c(VISIUM_FILE, SPOT_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f, "（需先运行 01、02d）")
  }
}

# =============================================================================
# Part 1: read marker-gene counts and spot metadata
# =============================================================================
log_msg("==== 第一部分：读入 ====")

read_rds_gz <- function(path) {
  con <- gzfile(path, "rb")
  inner <- readBin(con, what = "raw", n = 2)
  close(con)
  if (identical(as.integer(inner), c(31L, 139L))) {
    log_msg("检测到双层 gzip，再解一层后读入")
    con <- gzcon(gzfile(path, "rb"))
    on.exit(close(con), add = TRUE)
    return(readRDS(con))
  }
  if (rawToChar(inner) %in% c("X\n", "A\n", "B\n")) {
    return(readRDS(path))
  }
  stop("无法识别的文件格式（解一层后前两字节为 ", paste(inner, collapse = " "), "）")
}

obj <- read_rds_gz(VISIUM_FILE)
a <- obj@assays[[ASSAY]]
if (inherits(a, "Assay5")) {
  counts <- SeuratObject::LayerData(a, layer = "counts")
} else {
  counts <- a@counts
}
spot_ids <- rownames(obj@meta.data)
rm(obj, a)
invisible(gc())
check(identical(colnames(counts), spot_ids), "计数矩阵的斑点顺序与对象元数据一致")

spot <- readRDS(SPOT_FILE)
check(identical(rownames(spot), spot_ids), "02d 斑点元数据与对象条码顺序完全一致")
check(all(MARKERS %in% rownames(counts)), paste0(length(MARKERS), " 个标志基因均在数据中"))
check(all(spot$author_layer %in% FINE_LEVELS), "作者分层标签均在 9 个预设类别内")

# normalise each spot by its total count: log1p(count / spot total x 10^4)
lib <- Matrix::colSums(counts)
mk <- as.matrix(counts[MARKERS, , drop = FALSE])
expr <- log1p(sweep(mk, 2, lib, "/") * 1e4)
rm(counts, mk)
invisible(gc())

spot$layer_fine   <- factor(spot$author_layer, levels = FINE_LEVELS)
spot$layer_coarse <- factor(unname(COARSE_MAP[spot$author_layer]), levels = COARSE_LEVELS)
spot$is_gm <- spot$layer_coarse != "WM"
check(!anyNA(spot$layer_coarse), "每个斑点都归入了一个粗分层")

# =============================================================================
# Part 2: marker-gene check of the authors' labels
# =============================================================================
log_msg("==== 第二部分：标志基因核验 ====")

# average expression per label within each sample first, then across samples, so that every section has the same weight
sample_layer_mean <- function(layer_col) {
  key <- paste(spot$Sample, spot[[layer_col]], sep = "||")
  m <- t(apply(expr, 1, function(v) tapply(v, key, mean)))
  parts <- do.call(rbind, strsplit(colnames(m), "||", fixed = TRUE))
  list(mean = m, sample = parts[, 1], layer = parts[, 2],
       n = as.integer(table(key)[colnames(m)]))
}
pooled <- function(slm, levels_) {
  sapply(levels_, function(L) {
    j <- slm$layer == L
    rowMeans(slm$mean[, j, drop = FALSE])
  })
}
use_s <- spot$Sample[spot$in_primary]
fine_slm <- sample_layer_mean("layer_fine")
keep_f <- fine_slm$sample %in% use_s
fine_slm <- lapply(fine_slm, function(x) if (is.matrix(x)) x[, keep_f, drop = FALSE] else x[keep_f])
fine_pool <- pooled(fine_slm, FINE_LEVELS)
z_rows <- function(m) {
  z <- t(scale(t(m)))
  attr(z, "scaled:center") <- NULL
  attr(z, "scaled:scale") <- NULL
  z
}
log_msg("作者 9 个标签的标志基因表达（主分析 37 个样本，样本间平均后按基因 z 分数）：")
print(round(z_rows(fine_pool), 2))

coarse_slm <- sample_layer_mean("layer_coarse")
keep_c <- coarse_slm$sample %in% use_s
coarse_slm <- lapply(coarse_slm, function(x) if (is.matrix(x)) x[, keep_c, drop = FALSE] else x[keep_c])
coarse_pool <- pooled(coarse_slm, COARSE_LEVELS)
log_msg("归并后 5 个粗分层的标志基因表达（z 分数）：")
print(round(z_rows(coarse_pool), 2))

peak_ok <- vapply(names(EXPECT_PEAK), function(g) {
  colnames(coarse_pool)[which.max(coarse_pool[g, ])] %in% EXPECT_PEAK[[g]]
}, logical(1))
for (g in names(EXPECT_PEAK)) {
  pk <- colnames(coarse_pool)[which.max(coarse_pool[g, ])]
  if (peak_ok[[g]]) {
    log_msg("核对通过：", g, " 峰值在 ", pk, "（预期 ", paste(EXPECT_PEAK[[g]], collapse = "/"), "）")
  } else {
    warning(g, " 峰值在 ", pk, "，与预期 ", paste(EXPECT_PEAK[[g]], collapse = "/"), " 不符")
  }
}
write.csv(data.frame(gene = rownames(fine_pool), round(fine_pool, 4), check.names = FALSE),
          file.path(OUT_DIR, "03_marker_by_author_label.csv"), row.names = FALSE)
write.csv(data.frame(gene = rownames(coarse_pool), round(coarse_pool, 4), check.names = FALSE),
          file.path(OUT_DIR, "03_marker_by_coarse_layer.csv"), row.names = FALSE)

# =============================================================================
# Part 3: per-sample consistency (leave-one-out)
# =============================================================================
log_msg("==== 第三部分：逐样本一致性 ====")

all_slm <- sample_layer_mean("layer_coarse")
samples_all <- unique(spot$Sample)
cons <- do.call(rbind, lapply(samples_all, function(s) {
  js <- all_slm$sample == s & all_slm$n >= MIN_SPOTS_LAYER
  layers_s <- all_slm$layer[js]
  ref_j <- all_slm$sample != s & all_slm$sample %in% use_s
  ref <- sapply(layers_s, function(L) rowMeans(all_slm$mean[, ref_j & all_slm$layer == L, drop = FALSE]))
  own <- all_slm$mean[, js, drop = FALSE]
  if (length(layers_s) < 3) {
    return(data.frame(Sample = s, n_layers = length(layers_s), rho = NA_real_))
  }
  rho <- suppressWarnings(cor(as.vector(z_rows(own)), as.vector(z_rows(ref)), method = "spearman",
                              use = "complete.obs"))
  data.frame(Sample = s, n_layers = length(layers_s), rho = rho)
}))
cons <- merge(cons, unique(spot[, c("Sample", "Diagnosis", "in_primary")]), by = "Sample")
cons <- cons[order(cons$rho), ]
log_msg("每张切片的分层标志基因模式与其余切片的一致性（Spearman rho，越接近 1 越一致）：")
print(cons, row.names = FALSE)
log_msg("rho 的分布：最小 ", round(min(cons$rho, na.rm = TRUE), 3), "，中位 ",
        round(stats::median(cons$rho, na.rm = TRUE), 3))
write.csv(cons, file.path(OUT_DIR, "03_per_sample_layer_consistency.csv"), row.names = FALSE)

# Spatial plausibility: from surface to depth the cortex runs L1, L2-3, L3-5, L5-6, WM, so neighbouring spots differ by at most
# one layer; neighbouring pairs two or more layers apart (for example L1 next to white matter) suggest a mislabel there.
# On the Visium hexagonal array the 6 neighbours of a spot are at (row, col) offsets (0, ±2) and (±1, ±1).
nb_off <- rbind(c(0, 2), c(0, -2), c(1, 1), c(1, -1), c(-1, 1), c(-1, -1))
lay_ord <- as.integer(spot$layer_coarse)
key_all <- paste(spot$Sample, spot$row_local, spot$col_local)
check(!anyDuplicated(key_all), "同一样本内斑点阵列坐标无重复")
nb_i <- integer(0); nb_j <- integer(0)
for (k in seq_len(nrow(nb_off))) {
  j <- match(paste(spot$Sample, spot$row_local + nb_off[k, 1], spot$col_local + nb_off[k, 2]), key_all)
  ok_k <- !is.na(j)
  nb_i <- c(nb_i, which(ok_k)); nb_j <- c(nb_j, j[ok_k])
}
keep_pair <- nb_i < nb_j                      # count each neighbouring pair once
nb_i <- nb_i[keep_pair]; nb_j <- nb_j[keep_pair]
skip <- abs(lay_ord[nb_i] - lay_ord[nb_j])
l1_wm <- (spot$layer_coarse[nb_i] == "L1" & spot$layer_coarse[nb_j] == "WM") |
         (spot$layer_coarse[nb_i] == "WM" & spot$layer_coarse[nb_j] == "L1")
adj <- data.frame(Sample = spot$Sample[nb_i], skip2 = skip >= 2, l1_wm = l1_wm)
adj_s <- do.call(rbind, lapply(split(adj, adj$Sample), function(d) {
  data.frame(Sample = d$Sample[1], n_pairs = nrow(d),
             pct_skip2 = 100 * mean(d$skip2), pct_L1_WM = 100 * mean(d$l1_wm))
}))
cons <- merge(cons, adj_s, by = "Sample")
cons <- cons[order(-cons$pct_skip2), ]
log_msg("相邻斑点层序相差 2 层及以上的比例（%，越低越合理；L1-WM 为 L1 紧挨白质的比例）：")
print(cons[, c("Sample", "Diagnosis", "in_primary", "rho", "pct_skip2", "pct_L1_WM")], row.names = FALSE, digits = 3)
log_msg("全部样本合计：跨 2 层及以上的相邻对占 ", sprintf("%.2f%%", 100 * mean(adj$skip2)),
        "，其中 L1 紧挨白质占 ", sprintf("%.2f%%", 100 * mean(adj$l1_wm)))
write.csv(cons, file.path(OUT_DIR, "03_per_sample_layer_consistency.csv"), row.names = FALSE)

# =============================================================================
# Part 4: layer composition per donor
# =============================================================================
log_msg("==== 第四部分：分层构成 ====")

comp <- as.data.frame.matrix(prop.table(table(spot$Sample, spot$layer_coarse), 1))
comp$Sample <- rownames(comp)
comp <- merge(comp, unique(spot[, c("Sample", "Diagnosis", "in_primary")]), by = "Sample")
comp_p <- comp[comp$in_primary, ]
log_msg("主分析 37 个样本各粗分层占比（按诊断组的中位数）：")
agg <- aggregate(comp_p[, COARSE_LEVELS], by = list(Diagnosis = comp_p$Diagnosis), FUN = stats::median)
agg[, COARSE_LEVELS] <- round(agg[, COARSE_LEVELS], 3)
print(agg, row.names = FALSE)
kw <- sapply(COARSE_LEVELS, function(L) kruskal.test(comp_p[[L]] ~ factor(comp_p$Diagnosis))$p.value)
log_msg("各粗分层占比在四组间的差异（Kruskal-Wallis P）：")
print(signif(kw, 3))
log_msg("白质占比范围：", sprintf("%.1f%%–%.1f%%", 100 * min(comp_p$WM), 100 * max(comp_p$WM)),
        "。各切片取到的皮层深度不同，后续比较一律按层分开做，或把分层构成纳入模型")
write.csv(comp, file.path(OUT_DIR, "03_layer_composition.csv"), row.names = FALSE)

# =============================================================================
# Part 5: output
# =============================================================================
log_msg("==== 第五部分：输出 ====")

layers_out <- data.frame(barcode = rownames(spot), Sample = spot$Sample,
                         layer_fine = spot$layer_fine, layer_coarse = spot$layer_coarse,
                         is_gm = spot$is_gm, row.names = rownames(spot))
check(identical(rownames(layers_out), spot_ids), "斑点分层表条码顺序与对象一致")
saveRDS(layers_out, file.path(DERIVED_DIR, "03_spot_layers.rds"))
log_msg("斑点分层表：", file.path(DERIVED_DIR, "03_spot_layers.rds"))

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

# Fig. 03a: heat map of marker genes x author labels, with the merged coarse layers annotated on top
hz <- z_rows(fine_pool)
hdf <- data.frame(gene = rep(rownames(hz), ncol(hz)), label = rep(colnames(hz), each = nrow(hz)),
                  z = as.vector(hz))
hdf$gene  <- factor(hdf$gene, levels = rev(MARKERS))
hdf$label <- factor(hdf$label, levels = FINE_LEVELS)
bar <- data.frame(label = factor(FINE_LEVELS, levels = FINE_LEVELS),
                  coarse = factor(unname(COARSE_MAP[FINE_LEVELS]), levels = COARSE_LEVELS))
p_a <- ggplot(hdf, aes(label, gene, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  geom_tile(data = bar, aes(x = label, y = length(MARKERS) + 1),
            fill = LAYER_COLORS[as.character(bar$coarse)], height = 0.8, inherit.aes = FALSE) +
  geom_text(data = bar, aes(x = label, y = length(MARKERS) + 1, label = coarse),
            size = (BASE_PT - 1) / ggplot2::.pt, family = FONT, inherit.aes = FALSE) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       name = "Row z-score") +
  scale_y_discrete(expand = expansion(add = c(0.5, 1.2))) +
  labs(x = "Author layer label", y = NULL,
       title = "Laminar markers across author layer labels (37 sections)") +
  theme_pub + theme(axis.line = element_blank(), axis.ticks = element_blank(),
                    axis.text.y = element_text(face = "italic"))
save_fig(p_a, "03a_marker_heatmap", w_mm = 120, h_mm = 95)

# Fig. 03b: spatial distribution of coarse layers in all 39 sections
sdf <- spot[, c("Sample", "Diagnosis", "x_um", "y_um", "layer_coarse", "in_primary")]
ord <- unique(sdf[order(factor(sdf$Diagnosis, levels = DX_LEVELS), sdf$Sample), c("Sample", "Diagnosis", "in_primary")])
short_id <- function(x) {
  x <- sub("^Nov_24_2021_VisiumHuman_", "Nov24_", x)
  x <- sub("^Dec_(13|20)_2021_Human", "Dec\\1_", x)
  sub("^Oct_2021_", "Oct_", x)
}
ord$lab <- paste0(DX_LABELS[ord$Diagnosis], "\n", short_id(ord$Sample), ifelse(ord$in_primary, "", " (excl.)"))
sdf$panel <- factor(ord$lab[match(sdf$Sample, ord$Sample)], levels = ord$lab)
# draw each spot as a 100 um x 86.6 um tile: neighbouring spots in a row are 100 um apart and rows 86.6 um apart, which tiles the plane exactly
p_b <- ggplot(sdf, aes(x_um / 1000, y_um / 1000, fill = layer_coarse)) +
  geom_tile(width = 0.1, height = 0.05 * sqrt(3)) +
  scale_fill_manual(values = LAYER_COLORS, name = "Layer") +
  scale_y_reverse() + coord_equal() +
  facet_wrap(~ panel, ncol = 7) +
  labs(x = "mm", y = "mm", title = "Cortical layers in all Visium sections") +
  theme_pub + theme(strip.text = element_text(size = BASE_PT - 2), axis.text = element_text(size = BASE_PT - 2),
                    legend.position = "bottom")
save_fig(p_b, "03b_layer_maps", w_mm = 183, h_mm = 220)

# Fig. 03c: layer composition of the primary-analysis samples
cl <- do.call(rbind, lapply(COARSE_LEVELS, function(L) {
  data.frame(Sample = comp_p$Sample, Diagnosis = comp_p$Diagnosis, layer = L, frac = comp_p[[L]])
}))
cl$layer <- factor(cl$layer, levels = rev(COARSE_LEVELS))
wm_ord <- comp_p$Sample[order(factor(comp_p$Diagnosis, levels = DX_LEVELS), comp_p$WM)]
cl$Sample <- factor(cl$Sample, levels = wm_ord)
cl$Diagnosis <- factor(cl$Diagnosis, levels = DX_LEVELS, labels = DX_LABELS[DX_LEVELS])
p_c <- ggplot(cl, aes(Sample, frac, fill = layer)) +
  geom_col(width = 0.85) +
  facet_grid(~ Diagnosis, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = LAYER_COLORS, name = "Layer") +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%"), expand = c(0, 0)) +
  labs(x = NULL, y = "Fraction of spots", title = "Layer composition per section (primary analysis set)") +
  theme_pub + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
save_fig(p_c, "03c_layer_composition", w_mm = 183, h_mm = 70)

log_msg("03 号脚本完成")
log_close()
