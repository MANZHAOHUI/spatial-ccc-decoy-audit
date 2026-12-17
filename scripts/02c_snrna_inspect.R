# =============================================================================
# 02c_snrna_inspect.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: read the GSE233208 integrated single-nucleus object, map its structure and export the lightweight files needed later:
#   (1) overview of the object structure and all metadata columns (written to the log);
#   (2) sample-level metadata table and its correspondence with the case information table (AD-DS_Cases);
#   (3) pooled count matrix per sample (for the cross-modality identity check against the Visium samples in the next step);
#   (4) per-cell metadata (rds), so that building the deconvolution reference later does not require reading the whole object again.
# Background: script 02b found that the expression sex of the 8 samples of batch Oct_2021 contradicts the record pairwise, and that Dec_13_2021_Human1
#   is male by expression but recorded female. The single-nucleus data include 14 donors shared with Visium and can be used to check this.
# Input: the single-nucleus object downloaded by 00b; the case information table downloaded by 01.
# Environment: Windows + RStudio (R 4.2 or later); requires SeuratObject and Matrix. 32 GB of memory or more is recommended.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "02c_snrna")
DERIVED_DIR <- file.path(DATA_DIR, "derived")

SNRNA_FILE <- file.path(DATA_DIR, "GSE233208_Human_snRNA-Seq_ADDS_integrated.rds.gz")
SNRNA_BYTES <- 3529564878   # byte count reported by the GEO server
CASES_FILE <- file.path(DATA_DIR, "GSE233208_AD-DS_Cases.csv.gz")

SAMPLE_COL_CANDIDATES <- c("Sample", "SampleID", "sample", "orig.ident")
CELLTYPE_COL_CANDIDATES <- c("cell_type", "celltype", "cell_identity", "annotation")

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, OUT_DIR, DERIVED_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "02c_snrna_inspect_%Y%m%d_%H%M%S.log"))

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

for (p in c("SeuratObject", "Matrix")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("未安装 ", p, "，请先运行 install.packages(\"", p, "\")")
  }
}
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
})
log_msg("SeuratObject ", as.character(packageVersion("SeuratObject")),
        "；Matrix ", as.character(packageVersion("Matrix")))

for (f in c(SNRNA_FILE, CASES_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f, "（单核对象由 00b 下载，病例表由 01 下载）")
  }
}
check(file.size(SNRNA_FILE) == SNRNA_BYTES,
      paste0("单核对象字节数与 GEO 一致（", format(SNRNA_BYTES, big.mark = ",", scientific = FALSE), "）"))

# =============================================================================
# Part 1: read and record the structure
# =============================================================================
log_msg("==== 第一部分：对象结构 ====")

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

log_msg("开始读入单核对象（文件 3.3 GB，可能需要数分钟）")
t0 <- Sys.time()
obj <- read_rds_gz(SNRNA_FILE)
log_msg("读入完成，用时 ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
log_msg("对象类：", class(obj)[1])
if (methods::.hasSlot(obj, "version")) {
  log_msg("对象创建时的 SeuratObject 版本：", as.character(obj@version))
}
for (nm in names(obj@assays)) {
  a <- obj@assays[[nm]]
  log_msg("assay ", nm, "：类 ", class(a)[1])
}
if (methods::.hasSlot(obj, "reductions")) {
  log_msg("降维结果：", paste(names(obj@reductions), collapse = ", "))
}

md <- obj@meta.data
log_msg("细胞数 ", nrow(md), "；元数据 ", ncol(md), " 列")
log_msg("元数据各列概况（类型、不同取值数、前几个取值）：")
for (cn in colnames(md)) {
  v <- md[[cn]]
  u <- unique(v)
  ex <- if (is.numeric(v) && length(u) > 20) {
    paste0("范围 ", signif(min(v, na.rm = TRUE), 4), " 至 ", signif(max(v, na.rm = TRUE), 4))
  } else {
    paste(utils::head(as.character(u), 6), collapse = " | ")
  }
  cat(sprintf("  %-28s %-10s %8d  %s\n", cn, class(v)[1], length(u), substr(ex, 1, 120)))
}

for (cn in intersect(c("Study", "Region", "Diagnosis", "Sex", "Batch"), colnames(md))) {
  log_msg("按 ", cn, " 计细胞数：")
  print(table(md[[cn]], useNA = "ifany"))
}

# =============================================================================
# Part 2: sample-level metadata and correspondence with the case information table
# =============================================================================
log_msg("==== 第二部分：样本层元数据 ====")

sample_col <- NA_character_
for (cn in SAMPLE_COL_CANDIDATES) {
  if (cn %in% colnames(md) && length(unique(md[[cn]])) >= 10) {
    sample_col <- cn
    break
  }
}
if (is.na(sample_col)) {
  stop("没有找到可作为样本标识的列（候选：", paste(SAMPLE_COL_CANDIDATES, collapse = ", "),
       "）。请把本日志发回，按实际列名调整")
}
log_msg("样本标识列：", sample_col, "（", length(unique(md[[sample_col]])), " 个样本）")

smp <- as.character(md[[sample_col]])
check(!anyNA(smp), "样本标识无缺失")

# columns constant within each sample are treated as sample-level information
const_cols <- colnames(md)[vapply(colnames(md), function(cn) {
  if (cn == sample_col) return(FALSE)
  v <- as.character(md[[cn]])
  all(tapply(v, smp, function(x) length(unique(x)) == 1L))
}, logical(1))]
log_msg("样本内恒定、可作样本层信息的列：", paste(const_cols, collapse = ", "))

first_idx <- match(unique(smp), smp)
samples <- data.frame(sample_id = smp[first_idx], stringsAsFactors = FALSE)
for (cn in const_cols) {
  samples[[cn]] <- as.character(md[[cn]][first_idx])
}
samples$n_nuclei <- as.integer(table(smp)[samples$sample_id])

cases <- read.csv(CASES_FILE, colClasses = "character", check.names = FALSE,
                  fileEncoding = "UTF-8-BOM", na.strings = character(0))
cases <- cases[, nzchar(colnames(cases)), drop = FALSE]
log_msg("病例信息表：", nrow(cases), " 行；列：", paste(colnames(cases), collapse = ", "))
check("SampleID" %in% colnames(cases), "病例信息表含 SampleID 列")
cases$SampleID <- trimws(cases$SampleID)

hit <- samples$sample_id %in% cases$SampleID
log_msg("单核样本中能在病例表 SampleID 里找到的：", sum(hit), " / ", nrow(samples))
log_msg("病例表 SampleID 中能在单核样本里找到的：", sum(cases$SampleID %in% samples$sample_id),
        " / ", nrow(cases))
if (sum(hit) < nrow(samples)) {
  log_msg("对不上的单核样本标识（最多列 40 个）：",
          paste(utils::head(samples$sample_id[!hit], 40), collapse = ", "))
}
if (sum(!cases$SampleID %in% samples$sample_id) > 0) {
  log_msg("病例表中对不上的 SampleID（最多列 40 个）：",
          paste(utils::head(cases$SampleID[!cases$SampleID %in% samples$sample_id], 40), collapse = ", "))
}

ci <- match(samples$sample_id, cases$SampleID)
keep_case_cols <- intersect(c("BrainBank", "CaseYear", "CaseNum", "Age", "Sex", "PMI", "DX",
                              "Region", "RIN", "TangleStage", "PlaqueStage"), colnames(cases))
for (cn in keep_case_cols) {
  samples[[paste0("case_", cn)]] <- cases[[cn]][ci]
}
samples$case_donor_id <- ifelse(is.na(ci) | samples$case_CaseYear %in% c("NA", ""),
                                NA_character_,
                                paste(samples$case_CaseYear, samples$case_CaseNum, sep = "-"))
write.csv(samples, file.path(OUT_DIR, "02c_snrna_samples.csv"), row.names = FALSE)
log_msg("样本层元数据：", file.path(OUT_DIR, "02c_snrna_samples.csv"))

# overlap with the Visium donors
donor_file <- file.path(PROJ_DIR, "results", "02_metadata_qc", "02_donor_covariates.csv")
if (file.exists(donor_file)) {
  vd <- read.csv(donor_file, colClasses = "character")
  ov <- intersect(vd$donor_id, samples$case_donor_id)
  log_msg("与 Visium 相同的供者：", length(ov), " 位：", paste(sort(ov), collapse = ", "))
}

# =============================================================================
# Part 3: pooled counts per sample and per-cell metadata
# =============================================================================
log_msg("==== 第三部分：逐样本合并计数 ====")

assay_nm <- if ("RNA" %in% names(obj@assays)) "RNA" else names(obj@assays)[1]
a <- obj@assays[[assay_nm]]
if (inherits(a, "Assay5")) {
  counts <- SeuratObject::LayerData(a, layer = "counts")
} else if (methods::.hasSlot(a, "counts")) {
  counts <- a@counts
} else {
  stop("无法识别的 assay 结构：", class(a)[1])
}
cell_ids <- rownames(md)
saveRDS(md, file.path(DERIVED_DIR, "02c_snrna_cell_metadata.rds"))
log_msg("逐细胞元数据：", file.path(DERIVED_DIR, "02c_snrna_cell_metadata.rds"))
rm(obj, a)
invisible(gc())

log_msg("使用 assay ", assay_nm, "：", nrow(counts), " 个基因 × ", ncol(counts), " 个细胞，类 ", class(counts)[1])
check(nrow(counts) > 0 && ncol(counts) > 0, "计数矩阵非空")
check(identical(colnames(counts), cell_ids), "计数矩阵的细胞顺序与元数据一致")
if (!inherits(counts, "CsparseMatrix")) {
  counts <- as(counts, "CsparseMatrix")
}
set.seed(20260914)
nx  <- length(counts@x)
idx <- unique(c(seq_len(min(5e6, nx)), sample.int(nx, min(5e6, nx))))
xv  <- counts@x[idx]
is_int <- all(xv == floor(xv)) && all(xv >= 0)
log_msg("抽查 ", format(length(idx), big.mark = ","), " 个非零值：",
        ifelse(is_int, "均为非负整数（原始计数）", "存在非整数（可能是校正后的计数，如 CellBender），下游需注意"))
rm(xv, idx)

f <- factor(smp, levels = samples$sample_id)
S <- Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1,
                          dims = c(length(f), nlevels(f)), dimnames = list(NULL, levels(f)))
pb <- as.matrix(counts %*% S)
storage.mode(pb) <- "double"
check(abs(sum(pb) - sum(counts@x)) < 1e-6 * sum(counts@x), "合并计数总和与细胞计数总和一致")
saveRDS(pb, file.path(DERIVED_DIR, "02c_snrna_pseudobulk_counts.rds"))
log_msg("逐样本合并计数矩阵：", file.path(DERIVED_DIR, "02c_snrna_pseudobulk_counts.rds"),
        "（", nrow(pb), " × ", ncol(pb), "）")

marker_genes <- c("XIST", "RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY", "NLGN4Y",
                  "GSTM1", "HLA-DRB5", "ERAP2", "APP")
log_msg("身份核对所需基因在单核对象中是否存在：")
print(setNames(marker_genes %in% rownames(counts), marker_genes))

ct_col <- intersect(CELLTYPE_COL_CANDIDATES, colnames(md))
if (length(ct_col) > 0) {
  ct_col <- ct_col[1]
  tab <- as.data.frame.matrix(table(smp, md[[ct_col]]))
  tab <- data.frame(sample_id = rownames(tab), tab, check.names = FALSE)
  write.csv(tab, file.path(OUT_DIR, "02c_snrna_celltype_by_sample.csv"), row.names = FALSE)
  log_msg("细胞类型（列 ", ct_col, "）按样本计数：", file.path(OUT_DIR, "02c_snrna_celltype_by_sample.csv"))
  print(table(md[[ct_col]]))
}

log_msg("02c 号脚本完成")
log_close()
