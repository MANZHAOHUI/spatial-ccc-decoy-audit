# =============================================================================
# 02b_sample_identity_check.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: verify each sample's identity labels from the expression data alone, independently of any metadata table:
#   (1) sex: expression of XIST and Y-specific genes, against the sex in Supplementary Table 1;
#   (2) trisomy 21: overall expression dosage of chromosome 21 genes, against the DSAD diagnosis in Supplementary Table 1.
#   Background: in the GEO object, the metadata of all 7 samples of batch Dec_20_2021 belong to a single donor
#   (1993-16, female, control); script 02 corrected them from Supplementary Table 1. This script checks whether the corrected
#   labels agree with the expression data, for all 39 samples.
# Input: the Visium object verified in script 01; the spot metadata written by script 02;
#       the GENCODE v32 gene annotation (downloaded automatically and MD5-checked).
# Output: per-sample identity check table (csv), per-sample pooled count matrix (rds, reused for donor-level analyses),
#       gene-to-chromosome table (tsv), two check figures.
# Method: within each sample, counts of all spots are summed (pseudobulk) and converted to counts per million (CPM).
#   Sex: compare the summed CPM of Y-specific genes with XIST CPM and take the sign of their ratio; no arbitrary threshold.
#   Trisomy 21: for each gene, log2 ratio to its median CPM across the 39 samples; for each autosome, the
#   median log2 ratio of its genes; the chromosome 21 value minus the median over all autosomes gives the chromosome 21
#   relative dosage. Complete trisomy gives log2(3/2) = 0.585 in theory. No threshold is used; the test is only whether the
#   10 DSAD samples of the supplementary table separate completely from the other 29 on this measure. The reference median includes
#   DSAD samples and Visium spots mix several cell types, so observed values are somewhat below the theoretical value overall and non-trisomic
#   samples fall slightly below 0; this does not affect whether the groups separate completely.
# Environment: Windows + RStudio (R 4.2 or later); requires SeuratObject, Matrix and ggplot2.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "02b_identity")
FIG_DIR  <- file.path(OUT_DIR, "figures")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
REF_DIR  <- file.path(DATA_DIR, "reference")

VISIUM_FILE <- file.path(DATA_DIR, "GSE233208_Human_visium_ADDS_seurat_processed.rds.gz")
SPOT_FILE   <- file.path(DERIVED_DIR, "02_spot_metadata.rds")

# GENCODE v32 is the annotation used by the 10x human reference GRCh38-2020-A; the MD5 is taken from GENCODE's official MD5SUMS
GTF_URL  <- "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/gencode.v32.annotation.gtf.gz"
GTF_FILE <- file.path(REF_DIR, "gencode.v32.annotation.gtf.gz")
GTF_MD5  <- "6e5ca615187dfe3775a98e406fed69e4"

ASSAY <- "Spatial"
# Y-specific genes (outside the pseudoautosomal regions) that are stably expressed in brain tissue
Y_GENES <- c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY", "NLGN4Y")
MIN_MEDIAN_CPM <- 20   # genes used for the dosage: median CPM across the 39 samples not below this value
DSAD_DOSAGE_THEORY <- log2(3 / 2)

DX_LEVELS <- c("Control", "earlyAD", "AD", "AD_DS")
DX_COLORS <- c(Control = "#0072B2", earlyAD = "#E69F00", AD = "#D55E00", AD_DS = "#009E73")
DX_LABELS <- c(Control = "Control", earlyAD = "Early AD", AD = "Late AD", AD_DS = "DSAD")
SEX_COLORS <- c(F = "#CC79A7", M = "#56B4E9")

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, OUT_DIR, FIG_DIR, DERIVED_DIR, REF_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "02b_identity_%Y%m%d_%H%M%S.log"))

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
        "；Matrix ", as.character(packageVersion("Matrix")),
        "；ggplot2 ", as.character(packageVersion("ggplot2")))

for (f in c(VISIUM_FILE, SPOT_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f, "（需先运行 01、02 号脚本）")
  }
}

# =============================================================================
# Part 1: gene-to-chromosome table (GENCODE v32)
# =============================================================================
log_msg("==== 第一部分：基因注释 ====")

md5_of <- function(f) unname(tools::md5sum(f))

if (file.exists(GTF_FILE) && identical(md5_of(GTF_FILE), GTF_MD5)) {
  log_msg("注释文件已存在且 MD5 一致，不重复下载：", GTF_FILE)
} else {
  if (file.exists(GTF_FILE)) {
    log_msg("已有注释文件 MD5 不一致（", md5_of(GTF_FILE), "），重新下载")
  }
  tmp <- paste0(GTF_FILE, ".part")
  old_to <- getOption("timeout")
  options(timeout = max(1800, old_to))
  log_msg("下载 ", GTF_URL)
  rc <- tryCatch(download.file(GTF_URL, tmp, mode = "wb", quiet = TRUE),
                 error = function(e) {
                   log_msg("下载出错：", conditionMessage(e))
                   -1L
                 })
  options(timeout = old_to)
  if (!identical(as.integer(rc), 0L) || !file.exists(tmp)) {
    stop("注释文件下载失败。可用浏览器手动下载 ", GTF_URL, " 并放到 ", GTF_FILE, " 后重跑")
  }
  got <- md5_of(tmp)
  if (!identical(got, GTF_MD5)) {
    stop("下载文件 MD5 不符：得到 ", got, "，应为 ", GTF_MD5, "。文件保留在 ", tmp, " 供检查")
  }
  if (file.exists(GTF_FILE)) {
    file.remove(GTF_FILE)
  }
  check(file.rename(tmp, GTF_FILE), "注释文件就位")
}
check(identical(md5_of(GTF_FILE), GTF_MD5), paste0("注释文件 MD5 = ", GTF_MD5))

# read in chunks and keep only rows whose column 3 is gene (annotation fields are separated by '; ' and contain no tabs)
get_attr <- function(att, key) {
  ok <- grepl(paste0('(^|; )', key, ' "[^"]+"'), att)
  if (!all(ok)) {
    stop("有 ", sum(!ok), " 行缺少属性 ", key)
  }
  sub(paste0('^(.*; )?', key, ' "([^"]+)".*$'), "\\2", att)
}

read_gtf_genes <- function(path) {
  con <- gzfile(path, "r")
  on.exit(close(con), add = TRUE)
  out <- list()
  n_lines <- 0
  repeat {
    x <- readLines(con, n = 500000L, warn = FALSE)
    if (length(x) == 0) break
    n_lines <- n_lines + length(x)
    x <- x[grepl("\tgene\t", x, fixed = TRUE)]
    if (length(x) == 0) next
    f <- strsplit(x, "\t", fixed = TRUE)
    if (any(lengths(f) != 9L)) {
      stop("注释文件中有列数不为 9 的基因行")
    }
    m <- matrix(unlist(f, use.names = FALSE), ncol = 9, byrow = TRUE)
    m <- m[m[, 3] == "gene", , drop = FALSE]
    out[[length(out) + 1]] <- data.frame(
      gene_id   = get_attr(m[, 9], "gene_id"),
      gene_name = get_attr(m[, 9], "gene_name"),
      gene_type = get_attr(m[, 9], "gene_type"),
      chr       = m[, 1],
      stringsAsFactors = FALSE
    )
  }
  g <- do.call(rbind, out)
  attr(g, "n_lines") <- n_lines
  g
}

log_msg("解析注释文件（约 1 分钟）")
genes <- read_gtf_genes(GTF_FILE)
log_msg("注释文件共 ", attr(genes, "n_lines"), " 行，基因 ", nrow(genes), " 个")
check(!anyDuplicated(genes$gene_id), "gene_id 无重复")
check(all(genes$chr %in% paste0("chr", c(1:22, "X", "Y", "M"))), "染色体名均为 chr1-22、X、Y、M")

# genes whose name maps to more than one chromosome (mostly pseudoautosomal) are left out of the per-chromosome summaries
chr_by_name <- tapply(genes$chr, genes$gene_name, function(v) paste(sort(unique(v)), collapse = ","))
ambiguous <- names(chr_by_name)[grepl(",", chr_by_name, fixed = TRUE)]
log_msg("同名跨染色体的基因名 ", length(ambiguous), " 个，按染色体汇总时排除")
gene_chr <- setNames(as.character(chr_by_name), names(chr_by_name))
gene_chr <- gene_chr[!names(gene_chr) %in% ambiguous]

write.table(genes, file.path(REF_DIR, "gencode_v32_genes.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
log_msg("基因-染色体对照表：", file.path(REF_DIR, "gencode_v32_genes.tsv"))

check(all(Y_GENES %in% names(gene_chr)) && all(gene_chr[Y_GENES] == "chrY"),
      paste0("所选 ", length(Y_GENES), " 个 Y 特有基因在注释中唯一定位于 chrY"))
check(identical(unname(gene_chr["XIST"]), "chrX"), "XIST 唯一定位于 chrX")

# =============================================================================
# Part 2: pooled counts per sample
# =============================================================================
log_msg("==== 第二部分：逐样本合并计数 ====")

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
log_msg("对象包含的 assay：", paste(names(obj@assays), collapse = ", "))
check(ASSAY %in% names(obj@assays), paste0("对象包含 ", ASSAY, " assay"))
a <- obj@assays[[ASSAY]]
log_msg(ASSAY, " assay 的类：", class(a)[1])
if (inherits(a, "Assay5")) {
  counts <- SeuratObject::LayerData(a, layer = "counts")
} else if (methods::.hasSlot(a, "counts")) {
  counts <- a@counts
} else {
  stop("无法识别的 assay 结构：", class(a)[1])
}
spot_ids <- rownames(obj@meta.data)
rm(obj, a)
invisible(gc())

check(nrow(counts) > 0 && ncol(counts) > 0, "计数矩阵非空")
log_msg("计数矩阵：", nrow(counts), " 个基因 × ", ncol(counts), " 个斑点，类 ", class(counts)[1])
check(identical(colnames(counts), spot_ids), "计数矩阵的斑点顺序与元数据一致")
if (!inherits(counts, "CsparseMatrix")) {
  counts <- as(counts, "CsparseMatrix")
}
# there can be hundreds of millions of non-zero entries; check the first 5 million and a random 5 million instead of loading several GB at once
set.seed(20260914)
nx  <- length(counts@x)
idx <- unique(c(seq_len(min(5e6, nx)), sample.int(nx, min(5e6, nx))))
xv  <- counts@x[idx]
check(all(xv == floor(xv)) && all(xv >= 0),
      paste0("抽查 ", format(length(idx), big.mark = ","), " 个非零值均为非负整数（是原始计数，不是归一化值）"))
rm(xv, idx)

spot <- readRDS(SPOT_FILE)
check(identical(rownames(spot), spot_ids), "02 号斑点元数据与对象条码顺序完全一致")
check(all(abs(Matrix::colSums(counts) - spot$nCount) < 0.5), "逐斑点计数总和与元数据 nCount 一致")

donor <- spot[!duplicated(spot$Sample), c("Sample", "donor_id", "Diagnosis", "Sex", "Age", "RIN")]
donor$Diagnosis <- factor(as.character(donor$Diagnosis), levels = DX_LEVELS)
donor$batch_Dec20 <- grepl("^Dec_20_2021", donor$Sample)
rownames(donor) <- donor$Sample
check(nrow(donor) == 39, "共 39 个样本")

smp <- factor(spot$Sample, levels = donor$Sample)
S <- Matrix::sparseMatrix(i = seq_along(smp), j = as.integer(smp), x = 1,
                          dims = c(length(smp), nlevels(smp)),
                          dimnames = list(NULL, levels(smp)))
pb <- as.matrix(counts %*% S)
storage.mode(pb) <- "double"
rm(counts, S)
invisible(gc())
check(all(abs(colSums(pb) - tapply(spot$nCount, smp, sum)[colnames(pb)]) < 0.5),
      "合并计数的样本总和与斑点计数总和一致")
saveRDS(pb, file.path(DERIVED_DIR, "02b_pseudobulk_counts.rds"))
log_msg("逐样本合并计数矩阵：", file.path(DERIVED_DIR, "02b_pseudobulk_counts.rds"),
        "（", nrow(pb), " × ", ncol(pb), "）")

lib <- colSums(pb)
cpm <- sweep(pb, 2, lib, "/") * 1e6
log_msg("样本合并计数总量：最小 ", format(min(lib), big.mark = ","),
        "，最大 ", format(max(lib), big.mark = ","))

# match object gene names to the annotation
obj_chr <- unname(gene_chr[rownames(pb)])
log_msg("对象 ", nrow(pb), " 个基因中，能唯一定位到染色体的 ", sum(!is.na(obj_chr)), " 个")
check(all(Y_GENES %in% rownames(pb)) && "XIST" %in% rownames(pb), "Y 特有基因与 XIST 均在对象中")

# =============================================================================
# Part 3: sex check
# =============================================================================
log_msg("==== 第三部分：性别 ====")

donor$XIST_cpm <- cpm["XIST", donor$Sample]
donor$chrY_cpm <- colSums(cpm[Y_GENES, donor$Sample, drop = FALSE])
donor$sex_log2ratio <- log2((donor$chrY_cpm + 1) / (donor$XIST_cpm + 1))
donor$Sex_expr <- ifelse(donor$sex_log2ratio > 0, "M", "F")
donor$Sex_match <- donor$Sex_expr == donor$Sex

log_msg("XIST CPM：女性 ", paste(range(round(donor$XIST_cpm[donor$Sex == "F"], 1)), collapse = "–"),
        "；男性 ", paste(range(round(donor$XIST_cpm[donor$Sex == "M"], 1)), collapse = "–"))
log_msg("Y 特有基因合计 CPM：女性 ", paste(range(round(donor$chrY_cpm[donor$Sex == "F"], 1)), collapse = "–"),
        "；男性 ", paste(range(round(donor$chrY_cpm[donor$Sex == "M"], 1)), collapse = "–"))
print(table(donor$Sex, donor$Sex_expr, dnn = c("补充表", "表达推断")))
if (all(donor$Sex_match)) {
  log_msg("性别：39 个样本表达推断与补充表全部一致")
} else {
  warning("性别不一致的样本：", paste(donor$Sample[!donor$Sex_match], collapse = ", "))
}

# =============================================================================
# Part 4: chromosome 21 dosage
# =============================================================================
log_msg("==== 第四部分：21 号染色体剂量 ====")

autosomes <- paste0("chr", 1:22)
med_cpm <- apply(cpm, 1, stats::median)
use <- !is.na(obj_chr) & obj_chr %in% autosomes & med_cpm >= MIN_MEDIAN_CPM
log_msg("参与剂量计算的常染色体基因（中位 CPM ≥ ", MIN_MEDIAN_CPM, "）：", sum(use), " 个；其中 chr21 ",
        sum(use & obj_chr == "chr21"), " 个")
n_per_chr <- table(factor(obj_chr[use], levels = autosomes))
check(all(n_per_chr >= 20), "每条常染色体至少 20 个参与计算的基因")

lr <- log2((cpm[use, , drop = FALSE] + 1) / (med_cpm[use] + 1))
chr_use <- obj_chr[use]
chr_med <- sapply(autosomes, function(ch) apply(lr[chr_use == ch, , drop = FALSE], 2, stats::median))
# chr_med: sample x chromosome; each sample is baselined on the median over all its autosomes
rel <- chr_med - apply(chr_med, 1, stats::median)
donor$chr21_dosage <- rel[donor$Sample, "chr21"]
other_max <- apply(abs(rel[, setdiff(autosomes, "chr21"), drop = FALSE]), 1, max)
donor$other_chr_max_abs <- other_max[donor$Sample]

is_ds <- donor$Diagnosis == "AD_DS"
gap <- min(donor$chr21_dosage[is_ds]) - max(donor$chr21_dosage[!is_ds])
log_msg("21 号相对剂量（log2）：DSAD ", sprintf("%.3f–%.3f", min(donor$chr21_dosage[is_ds]), max(donor$chr21_dosage[is_ds])),
        "；其余 29 例 ", sprintf("%.3f–%.3f", min(donor$chr21_dosage[!is_ds]), max(donor$chr21_dosage[!is_ds])),
        "；理论完全三体 ", sprintf("%.3f", DSAD_DOSAGE_THEORY))
log_msg("作为背景噪声参照：其他 21 条常染色体相对剂量的绝对值，每个样本的最大值中位数为 ",
        sprintf("%.3f", stats::median(donor$other_chr_max_abs)))
if (gap > 0) {
  log_msg("21 三体：补充表的 10 例 DSAD 与其余 29 例被 21 号剂量完全分开（两组最近距离 ",
          sprintf("%.3f", gap), "）")
} else {
  # take the top 10 by dosage and compare them with the 10 DSAD cases of the supplementary table, naming any sample that does not match
  top <- donor$Sample[order(-donor$chr21_dosage)][seq_len(sum(is_ds))]
  warning("21 号剂量未能完全分开 DSAD 与其余样本。剂量排前 ", sum(is_ds), " 但补充表不是 DSAD 的：",
          paste(setdiff(top, donor$Sample[is_ds]), collapse = ", "),
          "；补充表是 DSAD 但剂量不在前 ", sum(is_ds), " 的：",
          paste(setdiff(donor$Sample[is_ds], top), collapse = ", "))
}

# =============================================================================
# Part 5: summary, Dec_20_2021 batch, figures
# =============================================================================
log_msg("==== 第五部分：汇总 ====")

donor <- donor[order(donor$Diagnosis, donor$Sample), ]
out_cols <- c("Sample", "donor_id", "Diagnosis", "Sex", "Age", "RIN", "batch_Dec20",
              "XIST_cpm", "chrY_cpm", "sex_log2ratio", "Sex_expr", "Sex_match",
              "chr21_dosage", "other_chr_max_abs")
write.csv(donor[, out_cols], file.path(OUT_DIR, "02b_sample_identity.csv"), row.names = FALSE)
write.csv(data.frame(Sample = rownames(rel), round(rel, 4)),
          file.path(OUT_DIR, "02b_chromosome_dosage.csv"), row.names = FALSE)
log_msg("逐样本核对表：", file.path(OUT_DIR, "02b_sample_identity.csv"))

log_msg("Dec_20_2021 批次（GEO 元数据有误、按补充表修正的 7 个样本）：")
d20 <- donor[donor$batch_Dec20, c("Sample", "Diagnosis", "Sex", "Sex_expr", "chr21_dosage")]
d20$chr21_dosage <- round(d20$chr21_dosage, 3)
print(d20, row.names = FALSE)

save_fig <- function(p, name, w, h) {
  png_f <- file.path(FIG_DIR, paste0(name, ".png"))
  pdf_f <- file.path(FIG_DIR, paste0(name, ".pdf"))
  ggsave(png_f, p, width = w, height = h, dpi = 600, units = "in")
  ggsave(pdf_f, p, width = w, height = h, units = "in", device = grDevices::pdf)
  check(file.exists(png_f) && file.exists(pdf_f), paste0("图已写出：", name))
}

donor$batch_lab <- ifelse(donor$batch_Dec20, "Dec_20_2021 batch", "Other batches")

p_sex <- ggplot(donor, aes(XIST_cpm + 1, chrY_cpm + 1, fill = Sex, shape = batch_lab)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(size = 2.8, colour = "black", stroke = 0.4, alpha = 0.9) +
  scale_x_log10() + scale_y_log10() +
  scale_fill_manual(values = SEX_COLORS, labels = c(F = "Female", M = "Male"),
                    name = "Sex (Supp. Table 1)") +
  scale_shape_manual(values = c("Dec_20_2021 batch" = 24, "Other batches" = 21), name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 21))) +
  labs(x = "XIST (CPM + 1, log scale)", y = "Y-specific genes, summed (CPM + 1, log scale)",
       title = "Sex check from expression") +
  theme_classic(base_size = 11)
save_fig(p_sex, "02b_fig1_sex_check", w = 6, h = 4.2)

p_21 <- ggplot(donor, aes(Diagnosis, chr21_dosage, fill = Diagnosis, shape = batch_lab)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_hline(yintercept = DSAD_DOSAGE_THEORY, linetype = "dashed", colour = "grey60") +
  annotate("text", x = 0.55, y = DSAD_DOSAGE_THEORY, label = "full trisomy, log2(3/2)",
           hjust = 0, vjust = -0.5, size = 3, colour = "grey40") +
  geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1),
             size = 2.6, colour = "black", stroke = 0.4, alpha = 0.9) +
  scale_fill_manual(values = DX_COLORS, guide = "none") +
  scale_shape_manual(values = c("Dec_20_2021 batch" = 24, "Other batches" = 21), name = NULL) +
  scale_x_discrete(labels = DX_LABELS) +
  labs(x = NULL, y = "Chromosome 21 relative dosage (log2)",
       title = "Trisomy 21 check from expression") +
  theme_classic(base_size = 11)
save_fig(p_21, "02b_fig2_chr21_dosage", w = 5.5, h = 4.2)

# ---- End -----------------------------------------------------------------------
verdict <- all(donor$Sex_match) && gap > 0
log_msg("02b 号脚本完成。性别一致 ", sum(donor$Sex_match), "/39；21 三体完全分开：",
        ifelse(gap > 0, "是", "否"), "。总判定：", ifelse(verdict, "补充表 1 的样本标签与表达数据吻合",
                                                     "存在不吻合，见上方警告"))
log_close()
