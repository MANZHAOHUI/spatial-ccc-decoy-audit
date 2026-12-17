# =============================================================================
# 04_rctd_deconvolution.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: estimate the cell-type composition of each Visium spot with RCTD (spacexr), providing stMLnet with
#       a cell-type label per spot and providing composition proportions for later cell-type-level analyses.
#   (1) Reference: frontal cortex (FCX) nuclei of the GSE233208 single-nucleus data, excluding samples with anomalous sex signals;
#       cell types are the authors' 10 classes with END, PER, SMC and FBR merged into VASC, 7 classes in all
#       (the same classes as the authors' SPOTlight deconvolution, for direct comparison).
#   (2) RCTD runs sample by sample in full mode (the mode spacexr recommends for Visium: a spot
#       may contain any number of cell types). Each sample's result is saved separately, and a rerun after interruption skips completed samples.
#   (3) Checks: type-by-type comparison with the authors' SPOTlight results; anatomical plausibility of composition by cortical layer.
# Input: Visium object; single-nucleus object; 02d spot metadata and single-nucleus sex check table; 03 spot layer table.
# Output: per-spot weights of the 7 types and dominant type (rds); check tables (csv); three supplementary figures.
# Environment: Windows + RStudio (R 4.2 or later); requires spacexr, SeuratObject, Matrix and ggplot2.
#   spacexr installation: install.packages("remotes"); remotes::install_github("dmcable/spacexr", build_vignettes = FALSE)
# Run time: about 5 minutes to build the reference; a few minutes per sample, about 1-2 hours for all 39 samples.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "04_rctd")
FIG_DIR  <- file.path(OUT_DIR, "figures")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
RCTD_DIR <- file.path(DERIVED_DIR, "04_rctd_per_sample")

VISIUM_FILE <- file.path(DATA_DIR, "GSE233208_Human_visium_ADDS_seurat_processed.rds.gz")
SNRNA_FILE  <- file.path(DATA_DIR, "GSE233208_Human_snRNA-Seq_ADDS_integrated.rds.gz")
SPOT_FILE   <- file.path(DERIVED_DIR, "02d_spot_metadata.rds")
LAYER_FILE  <- file.path(DERIVED_DIR, "03_spot_layers.rds")
SN_SEX_FILE <- file.path(PROJ_DIR, "results", "02d_decisions", "02d_snrna_sex_check.csv")

CELL_TYPES <- c("ASC", "EX", "INH", "MG", "ODC", "OPC", "VASC")
TYPE_MAP   <- c(ASC = "ASC", EX = "EX", INH = "INH", MG = "MG", ODC = "ODC", OPC = "OPC",
                END = "VASC", PER = "VASC", SMC = "VASC", FBR = "VASC")
N_MAX_CELLS <- 10000      # maximum number of nuclei sampled per cell type in the reference (spacexr default)
SEED        <- 20260914
RCTD_MODE   <- "full"
UMI_MIN     <- 100        # spacexr default: spots with a total count below 100 are not deconvolved
N_CORES     <- max(1L, min(16L, parallel::detectCores() - 2L))

# reference and run settings of this run; saved results with different settings are recomputed
SETTINGS <- paste0("types=", paste(CELL_TYPES, collapse = ","), ";nmax=", N_MAX_CELLS,
                   ";seed=", SEED, ";mode=", RCTD_MODE, ";umimin=", UMI_MIN, ";ref=FCX-sexchecked")

# figure specification
MM <- 1 / 25.4
FONT <- "sans"
BASE_PT <- 7
TYPE_COLORS <- c(ASC = "#E69F00", EX = "#0072B2", INH = "#56B4E9", MG = "#D55E00",
                 ODC = "#999999", OPC = "#CC79A7", VASC = "#009E73")
COARSE_LEVELS <- c("L1", "L2-3", "L3-5", "L5-6", "WM")
DX_LEVELS <- c("Control", "earlyAD", "AD", "AD_DS")
DX_LABELS <- c(Control = "Control", earlyAD = "Early AD", AD = "Late AD", AD_DS = "DSAD")

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, OUT_DIR, FIG_DIR, DERIVED_DIR, RCTD_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "04_rctd_%Y%m%d_%H%M%S.log"))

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

for (p in c("spacexr", "SeuratObject", "Matrix", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    if (p == "spacexr") {
      stop("未安装 spacexr，请先运行：install.packages(\"remotes\"); ",
           "remotes::install_github(\"dmcable/spacexr\", build_vignettes = FALSE)")
    }
    stop("未安装 ", p, "，请先运行 install.packages(\"", p, "\")")
  }
}
suppressPackageStartupMessages({
  library(spacexr)
  library(SeuratObject)
  library(Matrix)
  library(ggplot2)
})
log_msg("spacexr ", as.character(packageVersion("spacexr")), "；SeuratObject ",
        as.character(packageVersion("SeuratObject")), "；ggplot2 ", as.character(packageVersion("ggplot2")))
log_msg("并行核数：", N_CORES)
log_msg("设置：", SETTINGS)

for (f in c(VISIUM_FILE, SNRNA_FILE, SPOT_FILE, LAYER_FILE, SN_SEX_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f, "（需先运行 01、00b、02d、03）")
  }
}

read_rds_gz <- function(path) {
  con <- gzfile(path, "rb")
  inner <- readBin(con, what = "raw", n = 2)
  close(con)
  if (identical(as.integer(inner), c(31L, 139L))) {
    con <- gzcon(gzfile(path, "rb"))
    on.exit(close(con), add = TRUE)
    return(readRDS(con))
  }
  if (rawToChar(inner) %in% c("X\n", "A\n", "B\n")) {
    return(readRDS(path))
  }
  stop("无法识别的文件格式（解一层后前两字节为 ", paste(inner, collapse = " "), "）")
}

get_counts <- function(obj, assay) {
  a <- obj@assays[[assay]]
  if (inherits(a, "Assay5")) {
    return(SeuratObject::LayerData(a, layer = "counts"))
  }
  a@counts
}

# =============================================================================
# Part 1: single-nucleus reference
# =============================================================================
log_msg("==== 第一部分：单核参考 ====")

REF_FILE <- file.path(DERIVED_DIR, "04_rctd_reference.rds")
reference <- if (file.exists(REF_FILE)) readRDS(REF_FILE) else NULL
if (!is.null(reference) && identical(attr(reference, "settings"), SETTINGS)) {
  log_msg("参考已存在且设置一致，直接读入：", REF_FILE)
} else {
  if (!is.null(reference)) {
    log_msg("已存盘的参考设置不同，重新构建")
  }
  sn_sex <- read.csv(SN_SEX_FILE, stringsAsFactors = FALSE)
  bad_samples <- sn_sex$sample_id[!sn_sex$Sex_match | abs(sn_sex$sex_log2ratio) < 1]
  log_msg("性别信号与记录不符或不清的单核样本（不进参考）：", paste(bad_samples, collapse = ", "))

  log_msg("读入单核对象")
  sn <- read_rds_gz(SNRNA_FILE)
  md <- sn@meta.data
  sn_counts <- get_counts(sn, if ("RNA" %in% names(sn@assays)) "RNA" else names(sn@assays)[1])
  rm(sn)
  invisible(gc())
  check(identical(colnames(sn_counts), rownames(md)), "单核计数与元数据细胞顺序一致")
  check(all(md$cell_type %in% names(TYPE_MAP)), "单核细胞类型均在预设的 10 类内")

  keep <- md$Region == "FCX" & !(md$Sample %in% bad_samples)
  log_msg("额叶细胞核 ", sum(md$Region == "FCX"), " 个；排除异常样本后 ", sum(keep), " 个，来自 ",
          length(unique(md$Sample[keep])), " 个样本（对照 ",
          length(unique(md$Sample[keep & md$Diagnosis == "Control"])), "，DSAD ",
          length(unique(md$Sample[keep & md$Diagnosis == "DSAD"])), "）")
  ct <- unname(TYPE_MAP[md$cell_type[keep]])
  cells <- rownames(md)[keep]
  log_msg("参考细胞类型（抽样前）：")
  print(table(factor(ct, levels = CELL_TYPES)))

  # sample at most N_MAX_CELLS per type, with a fixed random seed
  set.seed(SEED)
  pick <- unlist(lapply(split(seq_along(cells), ct), function(ix) {
    if (length(ix) > N_MAX_CELLS) sample(ix, N_MAX_CELLS) else ix
  }), use.names = FALSE)
  pick <- sort(pick)
  ref_counts <- sn_counts[, cells[pick], drop = FALSE]
  ref_types  <- factor(ct[pick], levels = CELL_TYPES)
  names(ref_types) <- cells[pick]
  rm(sn_counts)
  invisible(gc())
  log_msg("参考细胞类型（抽样后）：")
  print(table(ref_types))

  reference <- spacexr::Reference(ref_counts, ref_types, n_max_cells = N_MAX_CELLS)
  attr(reference, "settings") <- SETTINGS
  saveRDS(reference, REF_FILE)
  log_msg("参考已存盘：", REF_FILE)
  rm(ref_counts)
  invisible(gc())
}
check(setequal(levels(reference@cell_types), CELL_TYPES), "参考包含预设的 7 类细胞")

# =============================================================================
# Part 2: run RCTD sample by sample
# =============================================================================
log_msg("==== 第二部分：逐样本 RCTD ====")

spot <- readRDS(SPOT_FILE)
layers <- readRDS(LAYER_FILE)
check(identical(rownames(spot), rownames(layers)), "02d 斑点元数据与 03 分层表条码顺序一致")

samples <- unique(spot$Sample)
todo <- samples[!vapply(samples, function(s) {
  f <- file.path(RCTD_DIR, paste0(s, ".rds"))
  file.exists(f) && identical(attr(readRDS(f), "settings"), SETTINGS)
}, logical(1))]
log_msg("共 ", length(samples), " 个样本；已完成 ", length(samples) - length(todo), "，待运行 ", length(todo))

if (length(todo) > 0) {
  log_msg("读入 Visium 对象")
  vis <- read_rds_gz(VISIUM_FILE)
  vcounts <- get_counts(vis, "Spatial")
  check(identical(colnames(vcounts), rownames(vis@meta.data)) && identical(colnames(vcounts), rownames(spot)),
        "Visium 计数、对象元数据与 02d 斑点元数据条码顺序一致")
  rm(vis)
  invisible(gc())

  for (s in todo) {
    t0 <- Sys.time()
    j <- which(spot$Sample == s)
    coords <- data.frame(x = spot$x_um[j], y = spot$y_um[j], row.names = rownames(spot)[j])
    puck <- spacexr::SpatialRNA(coords, vcounts[, j, drop = FALSE])
    myRCTD <- spacexr::create.RCTD(puck, reference, max_cores = N_CORES, UMI_min = UMI_MIN)
    myRCTD <- spacexr::run.RCTD(myRCTD, doublet_mode = RCTD_MODE)
    w <- as.matrix(spacexr::normalize_weights(myRCTD@results$weights))
    w <- w[, CELL_TYPES, drop = FALSE]
    attr(w, "settings") <- SETTINGS
    attr(w, "n_spots_input") <- length(j)
    saveRDS(w, file.path(RCTD_DIR, paste0(s, ".rds")))
    log_msg(s, "：输入 ", length(j), " 个斑点，解卷积 ", nrow(w), " 个，用时 ",
            round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
    rm(puck, myRCTD, w)
    invisible(gc())
  }
  rm(vcounts)
  invisible(gc())
}

# =============================================================================
# Part 3: summary
# =============================================================================
log_msg("==== 第三部分：汇总 ====")

wl <- lapply(samples, function(s) readRDS(file.path(RCTD_DIR, paste0(s, ".rds"))))
W <- do.call(rbind, lapply(wl, function(w) { attributes(w)[c("settings", "n_spots_input")] <- NULL; w }))
check(!anyDuplicated(rownames(W)) && all(rownames(W) %in% rownames(spot)), "RCTD 结果的斑点条码唯一且都在斑点表中")
res <- data.frame(barcode = rownames(spot), Sample = spot$Sample, row.names = rownames(spot))
wi <- match(rownames(spot), rownames(W))
for (ctp in CELL_TYPES) {
  res[[ctp]] <- W[wi, ctp]
}
res$deconvolved <- !is.na(wi)
wm <- as.matrix(res[, CELL_TYPES])
res$dominant <- NA_character_
res$dominant[res$deconvolved] <- CELL_TYPES[max.col(wm[res$deconvolved, , drop = FALSE], ties.method = "first")]
res$dominant <- factor(res$dominant, levels = CELL_TYPES)
res$max_weight <- NA_real_
res$max_weight[res$deconvolved] <- apply(wm[res$deconvolved, , drop = FALSE], 1, max)
check(all(abs(rowSums(wm[res$deconvolved, , drop = FALSE]) - 1) < 1e-6), "每个斑点的 7 类权重之和为 1")

log_msg("未做解卷积的斑点（总计数 < ", UMI_MIN, "）：", sum(!res$deconvolved), " 个（",
        sprintf("%.2f%%", 100 * mean(!res$deconvolved)), "）")
prim <- spot$in_primary & res$deconvolved
log_msg("主分析斑点中各类型为主导类型的比例：")
print(round(100 * prop.table(table(res$dominant[prim])), 2))
log_msg("主导类型权重（max_weight）的分布：")
print(round(quantile(res$max_weight[prim], c(0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)), 3))
saveRDS(res, file.path(DERIVED_DIR, "04_rctd_spot_weights.rds"))
log_msg("每斑点权重与主导类型：", file.path(DERIVED_DIR, "04_rctd_spot_weights.rds"))

# =============================================================================
# Part 4: checks
# =============================================================================
log_msg("==== 第四部分：核验 ====")

# (1) comparison with the authors' SPOTlight results
sp_cols <- paste0("author_", CELL_TYPES, "_deconv")
check(all(sp_cols %in% colnames(spot)), "02d 斑点表含原作者 SPOTlight 的 7 类比例")
cmp_spot <- sapply(CELL_TYPES, function(ctp) {
  suppressWarnings(cor(res[[ctp]][prim], spot[[paste0("author_", ctp, "_deconv")]][prim],
                       method = "spearman", use = "complete.obs"))
})
smp_mean <- function(v) tapply(v[prim], spot$Sample[prim], mean, na.rm = TRUE)
cmp_smp <- do.call(rbind, lapply(CELL_TYPES, function(ctp) {
  a <- smp_mean(res[[ctp]]); b <- smp_mean(spot[[paste0("author_", ctp, "_deconv")]])
  data.frame(cell_type = ctp, Sample = names(a), RCTD = as.numeric(a), SPOTlight = as.numeric(b[names(a)]))
}))
cmp_r <- sapply(CELL_TYPES, function(ctp) {
  d <- cmp_smp[cmp_smp$cell_type == ctp, ]
  cor(d$RCTD, d$SPOTlight, method = "spearman")
})
log_msg("RCTD 与 SPOTlight 的一致性（Spearman）：斑点层 / 样本均值层")
print(round(rbind(spot_level = cmp_spot, sample_level = cmp_r), 3))
write.csv(cmp_smp, file.path(OUT_DIR, "04_rctd_vs_spotlight_sample_means.csv"), row.names = FALSE)

# (2) mean composition by cortical layer
lay <- layers$layer_coarse
byl <- t(sapply(COARSE_LEVELS, function(L) colMeans(wm[prim & lay == L, , drop = FALSE])))
log_msg("各粗分层的平均细胞类型权重（主分析斑点）：")
print(round(byl, 3))
peak_of <- function(ctp) rownames(byl)[which.max(byl[, ctp])]
expect <- list(ODC = "WM", EX = c("L2-3", "L3-5", "L5-6"), ASC = c("L1", "WM"))
for (ctp in names(expect)) {
  if (peak_of(ctp) %in% expect[[ctp]]) {
    log_msg("核对通过：", ctp, " 权重峰值在 ", peak_of(ctp), "（预期 ", paste(expect[[ctp]], collapse = "/"), "）")
  } else {
    warning(ctp, " 权重峰值在 ", peak_of(ctp), "，与预期 ", paste(expect[[ctp]], collapse = "/"), " 不符")
  }
}
write.csv(data.frame(layer = rownames(byl), round(byl, 4)), file.path(OUT_DIR, "04_rctd_weights_by_layer.csv"),
          row.names = FALSE)

# (3) mean composition per sample (for later donor-level analyses)
comp <- do.call(rbind, lapply(split(seq_len(nrow(res)), res$Sample), function(ix) {
  ix <- ix[res$deconvolved[ix]]
  data.frame(Sample = res$Sample[ix[1]], n_spots = length(ix), t(colMeans(wm[ix, , drop = FALSE])))
}))
write.csv(comp, file.path(OUT_DIR, "04_rctd_sample_composition.csv"), row.names = FALSE)

# =============================================================================
# Part 5: figures
# =============================================================================
log_msg("==== 第五部分：图 ====")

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

# Fig. 04a: RCTD versus SPOTlight at the level of sample means
cmp_smp$cell_type <- factor(cmp_smp$cell_type, levels = CELL_TYPES)
lab_df <- data.frame(cell_type = factor(CELL_TYPES, levels = CELL_TYPES),
                     lab = sprintf("rho = %.2f", cmp_r))
p_a <- ggplot(cmp_smp, aes(SPOTlight, RCTD)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_point(aes(colour = cell_type), size = 1, show.legend = FALSE) +
  geom_text(data = lab_df, aes(x = -Inf, y = Inf, label = lab), hjust = -0.1, vjust = 1.4,
            size = BASE_PT / ggplot2::.pt, family = FONT) +
  scale_colour_manual(values = TYPE_COLORS) +
  facet_wrap(~ cell_type, scales = "free", nrow = 2) +
  labs(x = "SPOTlight (original study), mean proportion per section",
       y = "RCTD (this study), mean weight per section",
       title = "Cell-type composition: RCTD versus the original SPOTlight estimates") +
  theme_pub
save_fig(p_a, "04a_rctd_vs_spotlight", w_mm = 183, h_mm = 95)

# Fig. 04b: mean cell-type weights in each coarse layer
bl <- data.frame(layer = rep(rownames(byl), ncol(byl)), cell_type = rep(colnames(byl), each = nrow(byl)),
                 w = as.vector(byl))
bl$layer <- factor(bl$layer, levels = rev(COARSE_LEVELS))
bl$cell_type <- factor(bl$cell_type, levels = rev(CELL_TYPES))
p_b <- ggplot(bl, aes(layer, w, fill = cell_type)) +
  geom_col(width = 0.75) +
  coord_flip() +
  scale_fill_manual(values = TYPE_COLORS, name = "Cell type", breaks = CELL_TYPES) +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%"), expand = c(0, 0)) +
  labs(x = NULL, y = "Mean RCTD weight", title = "Cell-type composition by cortical layer") +
  theme_pub
save_fig(p_b, "04b_composition_by_layer", w_mm = 89, h_mm = 60)

# Fig. 04c: spatial distribution of the dominant cell type in all sections
short_id <- function(x) {
  x <- sub("^Nov_24_2021_VisiumHuman_", "Nov24_", x)
  x <- sub("^Dec_(13|20)_2021_Human", "Dec\\1_", x)
  sub("^Oct_2021_", "Oct_", x)
}
sdf <- data.frame(Sample = spot$Sample, Diagnosis = as.character(spot$Diagnosis), in_primary = spot$in_primary,
                  x = spot$x_um / 1000, y = spot$y_um / 1000, dominant = res$dominant)
sdf <- sdf[!is.na(sdf$dominant), ]
ord <- unique(sdf[order(factor(sdf$Diagnosis, levels = DX_LEVELS), sdf$Sample), c("Sample", "Diagnosis", "in_primary")])
ord$lab <- paste0(DX_LABELS[ord$Diagnosis], "\n", short_id(ord$Sample), ifelse(ord$in_primary, "", " (excl.)"))
sdf$panel <- factor(ord$lab[match(sdf$Sample, ord$Sample)], levels = ord$lab)
p_c <- ggplot(sdf, aes(x, y, fill = dominant)) +
  geom_tile(width = 0.1, height = 0.05 * sqrt(3)) +
  scale_fill_manual(values = TYPE_COLORS, name = "Dominant cell type") +
  scale_y_reverse() + coord_equal() +
  facet_wrap(~ panel, ncol = 7) +
  labs(x = "mm", y = "mm", title = "Dominant cell type per spot (RCTD)") +
  theme_pub + theme(strip.text = element_text(size = BASE_PT - 2), axis.text = element_text(size = BASE_PT - 2),
                    legend.position = "bottom")
save_fig(p_c, "04c_dominant_type_maps", w_mm = 183, h_mm = 220)

log_msg("04 号脚本完成")
log_close()

