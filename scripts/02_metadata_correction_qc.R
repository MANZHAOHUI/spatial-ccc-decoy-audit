# =============================================================================
# 02_metadata_correction_qc.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose:
#   (1) correct erroneous sample metadata in the GEO object with the paper's Supplementary Table 1, and harmonise the coding of pathology stages and similar fields;
#   (2) recover each section's original array coordinates, convert them to physical distance (µm), and verify them independently with pixel coordinates;
#   (3) summarise data quality per donor and quantify the effect of RNA integrity (RIN) on detection depth.
# Input: the Visium object verified by script 01; a verbatim export of the 39 Visium samples in Supplementary Table 1.
# Output: spot-level metadata (rds), donor-level covariates and QC table (csv), check records (csv), QC figures.
# Note: this script filters no spots. The GEO object is the authors' final post-QC version (spot counts per sample
#       match Supplementary Table 1 exactly), so no further spot-level filtering is applied.
# Environment: Windows + RStudio (R 4.2 or later); requires SeuratObject and ggplot2, not Seurat.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "02_metadata_qc")
FIG_DIR  <- file.path(OUT_DIR, "figures")
DERIVED_DIR <- file.path(DATA_DIR, "derived")

VISIUM_FILE <- file.path(DATA_DIR, "GSE233208_Human_visium_ADDS_seurat_processed.rds.gz")
SUPP1_FILE  <- file.path(DATA_DIR, "supp_tables", "SuppTable1_visium_samples_raw.csv")

DX_LEVELS   <- c("Control", "earlyAD", "AD", "AD_DS")
EXPECTED_DX <- c(Control = 10, earlyAD = 9, AD = 10, AD_DS = 10)   # corrected groups as published by the authors

# Visium array geometry: neighbouring spot centres are 100 µm apart; one array column corresponds to 50 µm horizontally,
# one array row to 50 * sqrt(3) µm vertically (hexagonal lattice).
UM_PER_COL <- 50
UM_PER_ROW <- 50 * sqrt(3)
GEOM_TOL   <- 0.02   # relative tolerance when verifying the geometry with pixel coordinates

# project colour palette (colour-blind safe)
DX_COLORS <- c(Control = "#0072B2", earlyAD = "#E69F00", AD = "#D55E00", AD_DS = "#009E73")
DX_LABELS <- c(Control = "Control", earlyAD = "Early AD", AD = "Late AD", AD_DS = "DSAD")   # display names in figures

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
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "02_metadata_qc_%Y%m%d_%H%M%S.log"))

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

# assertion: stop if the condition fails, naming the item
check <- function(cond, what) {
  if (!isTRUE(cond)) {
    stop("核对不通过：", what)
  }
  log_msg("核对通过：", what)
}

log_msg("日志文件：", LOG_FILE)
log_msg("R 版本：", R.version.string)

for (p in c("SeuratObject", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("未安装 ", p, "，请先运行 install.packages(\"", p, "\")")
  }
}
suppressPackageStartupMessages({
  library(SeuratObject)
  library(ggplot2)
})
log_msg("SeuratObject ", as.character(packageVersion("SeuratObject")),
        "；ggplot2 ", as.character(packageVersion("ggplot2")))

for (f in c(VISIUM_FILE, SUPP1_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f)
  }
}

# =============================================================================
# Part 1: Supplementary Table 1 - read, harmonise coding, check
# =============================================================================
log_msg("==== 第一部分：补充表 1 ====")

# read everything as character and handle missing values explicitly, so that read.csv does not conflate "NA" with empty strings
st <- read.csv(SUPP1_FILE, colClasses = "character", na.strings = character(0),
               check.names = FALSE, fileEncoding = "UTF-8")
need_cols <- c("Seq.ID", "Case.Year", "Case.Num", "Neuropath.Dx.1", "Neuropath.Dx.2",
               "Age", "Sex", "PMI", "APoE", "Clinical.Syndrome", "Tangle.Stage",
               "Plaque.Stage", "Diagnosis", "RIN", "Slide", "CaptureArea", "n_Visium_spots")
check(all(need_cols %in% colnames(st)),
      paste0("补充表包含所需的 ", length(need_cols), " 列"))
check(nrow(st) == sum(EXPECTED_DX), paste0("补充表行数为 ", sum(EXPECTED_DX)))
check(!anyDuplicated(st$Seq.ID), "Seq.ID 无重复")

is_missing <- function(x) is.na(x) | trimws(x) %in% c("", "NA")

# Tangle.Stage (Braak neurofibrillary tangle stage): 'Stage 0-6' and Roman 'Stage I-VI' harmonised to 0-6
parse_braak <- function(x) {
  out <- rep(NA_integer_, length(x))
  roman <- c(I = 1L, II = 2L, III = 3L, IV = 4L, V = 5L, VI = 6L)
  for (i in seq_along(x)) {
    if (is_missing(x[i])) next
    v <- trimws(sub("^Stage\\s+", "", x[i]))
    if (grepl("^[0-6]$", v)) {
      out[i] <- as.integer(v)
    } else if (v %in% names(roman)) {
      out[i] <- roman[[v]]
    } else {
      stop("无法识别的 Tangle.Stage 取值：", x[i])
    }
  }
  out
}

# Plaque.Stage (amyloid plaque stage): None and A/B/C kept; missing values coded NA separately, not merged into None
parse_plaque <- function(x) {
  out <- rep(NA_character_, length(x))
  for (i in seq_along(x)) {
    if (is_missing(x[i])) next
    v <- trimws(x[i])
    if (v == "None") {
      out[i] <- "None"
    } else if (grepl("^Stage [ABC]$", v)) {
      out[i] <- sub("^Stage ", "", v)
    } else {
      stop("无法识别的 Plaque.Stage 取值：", x[i])
    }
  }
  out
}

to_num <- function(x, what) {
  y <- suppressWarnings(as.numeric(x))
  bad <- !is_missing(x) & is.na(y)
  if (any(bad)) {
    stop(what, " 中有无法转为数值的取值：", paste(unique(x[bad]), collapse = ", "))
  }
  y[is_missing(x)] <- NA_real_
  y
}

donor <- data.frame(
  Sample        = st$Seq.ID,
  donor_id      = paste(st$Case.Year, st$Case.Num, sep = "-"),
  Diagnosis     = factor(st$Diagnosis, levels = DX_LEVELS),
  Age           = to_num(st$Age, "Age"),
  Sex           = st$Sex,
  PMI           = to_num(st$PMI, "PMI"),
  RIN           = to_num(st$RIN, "RIN"),
  Braak         = parse_braak(st$Tangle.Stage),
  Plaque        = parse_plaque(st$Plaque.Stage),
  APOE          = ifelse(is_missing(st$APoE), NA_character_, trimws(st$APoE)),
  Neuropath_Dx1 = st$Neuropath.Dx.1,
  Neuropath_Dx2 = st$Neuropath.Dx.2,
  Clinical      = ifelse(is_missing(st$Clinical.Syndrome), NA_character_, st$Clinical.Syndrome),
  Slide         = st$Slide,
  CaptureArea   = st$CaptureArea,
  n_spots_supp  = as.integer(st$n_Visium_spots),
  stringsAsFactors = FALSE
)
donor$Age_90plus <- donor$Age >= 90   # age 90 is a censored value by convention, meaning '90 or older'

# comorbid pathology: 'Unused' in the secondary diagnosis means none; trisomy 21 recorded as a secondary diagnosis in DSAD is part of the diagnosis itself, not a comorbidity
dx2 <- donor$Neuropath_Dx2
donor$copath <- ifelse(dx2 == "Unused" | grepl("^Trisomy 21", dx2), "none", dx2)
donor$copath_vascular <- grepl("Vascular", donor$copath)

check(!anyNA(donor$Diagnosis), "诊断均在四个预设类别内")
dx_n <- table(donor$Diagnosis)
check(identical(as.integer(dx_n[names(EXPECTED_DX)]), as.integer(EXPECTED_DX)),
      paste0("修正后分组为 ", paste(names(EXPECTED_DX), EXPECTED_DX, sep = " ", collapse = "、")))
check(!anyDuplicated(donor$donor_id), "每位供者只有一张切片（病例年份加编号无重复）")
check(!anyNA(donor$Age) && !anyNA(donor$PMI) && !anyNA(donor$RIN), "年龄、PMI、RIN 无缺失")
check(all(donor$Sex %in% c("F", "M")), "性别仅为 F 或 M")
check(all(table(donor$Slide, donor$Diagnosis) <= 1), "每张芯片上每个诊断至多一例（芯片批次均衡）")

log_msg("Braak 分期编码统一结果：")
print(table(Diagnosis = donor$Diagnosis, Braak = donor$Braak, useNA = "ifany"))
log_msg("斑块分期编码统一结果：")
print(table(Diagnosis = donor$Diagnosis, Plaque = donor$Plaque, useNA = "ifany"))
log_msg("合并病理：")
print(table(donor$copath, donor$Diagnosis))

# =============================================================================
# Part 2: read the object and check it sample by sample against the supplementary table
# =============================================================================
log_msg("==== 第二部分：读入对象并核对 ====")

read_visium <- function(path) {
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

log_msg("开始读入 Visium 对象")
obj <- read_visium(VISIUM_FILE)
md  <- obj@meta.data
log_msg("读入完成：", nrow(md), " 个斑点，", ncol(md), " 列元数据")

md$Sample <- as.character(md$Sample)
check(setequal(unique(md$Sample), donor$Sample), "对象样本集合与补充表 Seq.ID 完全一致")
obj_n <- table(md$Sample)
check(all(as.integer(obj_n[donor$Sample]) == donor$n_spots_supp),
      "逐样本斑点数与补充表 n_Visium_spots 完全一致")

# compare the original GEO metadata with the supplementary table sample by sample, recording exactly which fields and samples are wrong
geo_cols <- c("Diagnosis", "Age", "Sex", "Case.Year", "Case.Num", "Slide", "CaptureArea")
check(all(geo_cols %in% colnames(md)), "GEO 元数据包含待对照的字段")
geo_per_sample <- unique(md[, c("Sample", geo_cols)])
check(!anyDuplicated(geo_per_sample$Sample), "GEO 元数据中每个样本的这些字段取值唯一")
ix <- match(donor$Sample, geo_per_sample$Sample)
cmp <- data.frame(
  Sample        = donor$Sample,
  Diagnosis_geo = as.character(geo_per_sample$Diagnosis[ix]),
  Diagnosis_sup = as.character(donor$Diagnosis),
  Age_geo       = as.character(geo_per_sample$Age[ix]),
  Age_sup       = as.character(donor$Age),
  Sex_geo       = as.character(geo_per_sample$Sex[ix]),
  Sex_sup       = donor$Sex,
  Case_geo      = paste(geo_per_sample$Case.Year[ix], geo_per_sample$Case.Num[ix], sep = "-"),
  Case_sup      = donor$donor_id,
  Slide_geo     = as.character(geo_per_sample$Slide[ix]),
  Slide_sup     = donor$Slide,
  Area_geo      = as.character(geo_per_sample$CaptureArea[ix]),
  Area_sup      = donor$CaptureArea,
  stringsAsFactors = FALSE
)
same_num <- function(a, b) {
  x <- suppressWarnings(as.numeric(a)); y <- suppressWarnings(as.numeric(b))
  ifelse(is.na(x) | is.na(y), a == b, abs(x - y) < 1e-6)
}
cmp$Diagnosis_ok <- cmp$Diagnosis_geo == cmp$Diagnosis_sup
cmp$Age_ok       <- same_num(cmp$Age_geo, cmp$Age_sup)
cmp$Sex_ok       <- cmp$Sex_geo == cmp$Sex_sup
cmp$Case_ok      <- cmp$Case_geo == cmp$Case_sup
cmp$Slide_ok     <- cmp$Slide_geo == cmp$Slide_sup
cmp$Area_ok      <- cmp$Area_geo == cmp$Area_sup
ok_cols <- grep("_ok$", colnames(cmp), value = TRUE)
log_msg("GEO 原始元数据与补充表不一致的样本数（按字段）：")
print(colSums(!cmp[, ok_cols]))
log_msg("诊断标签：GEO 原始（行）对补充表（列）：")
print(table(GEO = cmp$Diagnosis_geo, Supp = factor(cmp$Diagnosis_sup, levels = DX_LEVELS)))
write.csv(cmp, file.path(OUT_DIR, "02_geo_vs_supp_table1.csv"), row.names = FALSE)
log_msg("逐样本对照表已写出：", file.path(OUT_DIR, "02_geo_vs_supp_table1.csv"))

# =============================================================================
# Part 3: original array coordinates and physical distance
# =============================================================================
log_msg("==== 第三部分：坐标还原与几何验证 ====")

# the authors added multiples of 100 to row and of 150 to col to stitch samples together (verified in script 01)
md$row_local <- md$row - (md$row %/% 100) * 100
md$col_local <- md$col - (md$col %/% 150) * 150
check(all(md$row_local >= 0 & md$row_local <= 77 & md$col_local >= 0 & md$col_local <= 127),
      "还原后的阵列坐标在 Visium 标准范围内")
md$x_um <- md$col_local * UM_PER_COL
md$y_um <- md$row_local * UM_PER_ROW

# verify the hexagonal geometry independently with pixel coordinates: within each sample, the ratio of the pixel-to-array slopes should be sqrt(3)
geom <- do.call(rbind, lapply(split(md, md$Sample), function(d) {
  b_row <- unname(coef(lm(imagerow ~ row_local, data = d))[2])
  b_col <- unname(coef(lm(imagecol ~ col_local, data = d))[2])
  r2_row <- summary(lm(imagerow ~ row_local, data = d))$r.squared
  r2_col <- summary(lm(imagecol ~ col_local, data = d))$r.squared
  data.frame(Sample = d$Sample[1], px_per_row = b_row, px_per_col = b_col,
             r2_row = r2_row, r2_col = r2_col,
             ratio = abs(b_row) / abs(b_col),
             um_per_px = UM_PER_COL / abs(b_col))
}))
geom$ratio_dev <- geom$ratio / sqrt(3) - 1
log_msg("像素斜率比（应为 sqrt(3) = ", round(sqrt(3), 4), "）：最小 ", round(min(geom$ratio), 4),
        "，最大 ", round(max(geom$ratio), 4), "；最大相对偏差 ",
        sprintf("%.2f%%", 100 * max(abs(geom$ratio_dev))))
log_msg("线性拟合 R 方：行最小 ", round(min(geom$r2_row), 5), "，列最小 ", round(min(geom$r2_col), 5))
log_msg("每像素对应微米数：", round(min(geom$um_per_px), 4), " 至 ", round(max(geom$um_per_px), 4))
write.csv(geom, file.path(OUT_DIR, "02_geometry_check.csv"), row.names = FALSE)
check(all(abs(geom$ratio_dev) <= GEOM_TOL),
      paste0("39 个样本的像素几何均与六边形阵列相符（偏差不超过 ", 100 * GEOM_TOL, "%）"))

# =============================================================================
# Part 4: spot-level metadata (corrected)
# =============================================================================
log_msg("==== 第四部分：生成修正后的斑点元数据 ====")

di <- match(md$Sample, donor$Sample)
check(!anyNA(di), "每个斑点都能对应到补充表中的样本")

author_deconv <- grep("_deconv$", colnames(md), value = TRUE)
spot <- data.frame(
  barcode       = rownames(md),
  Sample        = md$Sample,
  seqbatch      = as.character(md$seqbatch),
  nCount        = md$nCount_Spatial,
  nFeature      = md$nFeature_Spatial,
  author_layer  = as.character(md$annotation),
  row_local     = md$row_local,
  col_local     = md$col_local,
  x_um          = md$x_um,
  y_um          = md$y_um,
  imagerow      = md$imagerow,
  imagecol      = md$imagecol,
  geo_Diagnosis = as.character(md$Diagnosis),
  stringsAsFactors = FALSE,
  row.names     = rownames(md)
)
spot <- cbind(spot, donor[di, setdiff(colnames(donor), "Sample")])
for (k in author_deconv) {
  spot[[paste0("author_", k)]] <- md[[k]]
}
rownames(spot) <- rownames(md)

check(identical(rownames(spot), rownames(obj@meta.data)), "斑点条码顺序与对象完全一致")
check(nrow(spot) == nrow(md), "斑点数不变")
check(all(table(spot$Diagnosis[!duplicated(spot$Sample)])[names(EXPECTED_DX)] == EXPECTED_DX),
      "斑点表中按样本计的分组与预期一致")

spot_file  <- file.path(DERIVED_DIR, "02_spot_metadata.rds")
donor_file <- file.path(OUT_DIR, "02_donor_covariates.csv")
saveRDS(spot, spot_file)
write.csv(donor, donor_file, row.names = FALSE)
log_msg("斑点元数据：", spot_file, "（", nrow(spot), " 行 × ", ncol(spot), " 列）")
log_msg("供者协变量：", donor_file)

# =============================================================================
# Part 5: data quality and RIN per donor
# =============================================================================
log_msg("==== 第五部分：逐供者数据质量 ====")

qc <- do.call(rbind, lapply(split(spot, spot$Sample), function(d) {
  data.frame(Sample = d$Sample[1],
             n_spots = nrow(d),
             median_nCount = stats::median(d$nCount),
             median_nFeature = stats::median(d$nFeature),
             pct_nFeature_lt500 = 100 * mean(d$nFeature < 500))
}))
qc <- merge(qc, donor[, c("Sample", "Diagnosis", "Age", "Sex", "PMI", "RIN", "Braak", "Slide")],
            by = "Sample")
qc <- qc[order(qc$Diagnosis, qc$Sample), ]
write.csv(qc, file.path(OUT_DIR, "02_donor_qc.csv"), row.names = FALSE)

log_msg("每斑点检出基因数的供者中位数，按诊断：")
print(aggregate(median_nFeature ~ Diagnosis, data = qc,
                FUN = function(v) c(min = min(v), median = stats::median(v), max = max(v))))

sp <- suppressWarnings(cor.test(qc$RIN, qc$median_nFeature, method = "spearman", exact = FALSE))
kw <- kruskal.test(median_nFeature ~ Diagnosis, data = qc)
fit <- lm(log(median_nFeature) ~ Diagnosis + RIN, data = qc)
log_msg("RIN 与供者中位检出基因数：Spearman rho = ", round(unname(sp$estimate), 3),
        "，P = ", signif(sp$p.value, 3), "（n = ", nrow(qc), "）")
log_msg("检出基因数的组间差异：Kruskal-Wallis P = ", signif(kw$p.value, 3))
log_msg("对数检出基因数 ~ 诊断 + RIN（供者层线性模型）：")
print(anova(fit))
print(summary(fit)$coefficients)

# =============================================================================
# Part 6: figures
# =============================================================================
log_msg("==== 第六部分：图 ====")

save_fig <- function(p, name, w, h) {
  png_f <- file.path(FIG_DIR, paste0(name, ".png"))
  pdf_f <- file.path(FIG_DIR, paste0(name, ".pdf"))
  ggsave(png_f, p, width = w, height = h, dpi = 600, units = "in")
  ggsave(pdf_f, p, width = w, height = h, units = "in", device = grDevices::pdf)
  check(file.exists(png_f) && file.exists(pdf_f), paste0("图已写出：", name))
}

theme_proj <- theme_classic(base_size = 11) +
  theme(legend.position = "none", strip.background = element_blank(),
        strip.text = element_text(face = "bold"), axis.text.x = element_text(angle = 0))

# Fig. 02a: donor covariates by group (age, RIN, PMI)
long <- rbind(
  data.frame(Diagnosis = donor$Diagnosis, var = "Age (years)", value = donor$Age),
  data.frame(Diagnosis = donor$Diagnosis, var = "RIN",         value = donor$RIN),
  data.frame(Diagnosis = donor$Diagnosis, var = "PMI (hours)", value = donor$PMI)
)
long$var <- factor(long$var, levels = c("Age (years)", "RIN", "PMI (hours)"))
p_a <- ggplot(long, aes(Diagnosis, value, colour = Diagnosis)) +
  stat_summary(fun = stats::median, geom = "crossbar", width = 0.5, colour = "grey30", linewidth = 0.3) +
  geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1), size = 2, alpha = 0.85) +
  facet_wrap(~ var, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = DX_COLORS, labels = DX_LABELS) +
  scale_x_discrete(labels = DX_LABELS) +
  labs(x = NULL, y = NULL, title = "Donor covariates by diagnosis (n = 39)") +
  theme_proj
save_fig(p_a, "02a_donor_covariates", w = 9, h = 3.4)

# Fig. 02b: RIN versus genes detected per spot (donor median)
lab <- sprintf("Spearman rho = %.2f, P = %s", unname(sp$estimate), format(signif(sp$p.value, 2)))
p_b <- ggplot(qc, aes(RIN, median_nFeature, colour = Diagnosis)) +
  geom_point(size = 2.6, alpha = 0.9) +
  scale_colour_manual(values = DX_COLORS, labels = DX_LABELS) +
  annotate("text", x = min(qc$RIN), y = max(qc$median_nFeature), label = lab,
           hjust = 0, vjust = 1, size = 3.4) +
  labs(x = "RIN", y = "Median genes detected per spot", colour = NULL,
       title = "RNA integrity and detection depth per donor") +
  theme_classic(base_size = 11) + theme(legend.position = "right")
save_fig(p_b, "02b_RIN_vs_detection", w = 6, h = 4.2)

# ---- End -----------------------------------------------------------------------
log_msg("02 号脚本完成。修正后分组：",
        paste(names(dx_n), as.integer(dx_n), sep = " ", collapse = "、"))
log_close()
