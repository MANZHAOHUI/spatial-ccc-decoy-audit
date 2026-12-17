# =============================================================================
# 01_download_and_verify_coords.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: download the GSE233208 human Visium main-cohort object and verify that its spatial coordinates are complete and usable.
#       If the coordinate check fails, nothing downstream in this project holds, and the script stops with an error.
# Environment: Windows + RStudio (R 4.2 or later)
# Run: source() the whole script, or select all and press Ctrl+Enter; both write a complete log.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")

# The GEO FTP directory is a plain file service and never returns a verification page; the CGI download endpoint is the fallback.
GEO_FTP <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233208/suppl/"
GEO_CGI <- "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE233208&format=file&file="

VISIUM_NAME <- "GSE233208_Human_visium_ADDS_seurat_processed.rds.gz"
CASES_NAME  <- "GSE233208_AD-DS_Cases.csv.gz"

VISIUM_FILE <- file.path(DATA_DIR, VISIUM_NAME)
CASES_FILE  <- file.path(DATA_DIR, CASES_NAME)

# Minimum size, used to detect an error page or a truncated download. GEO lists the Visium object at about 1.4 GB.
VISIUM_MIN_BYTES <- 1e9
CASES_MIN_BYTES  <- 500

EXPECTED_SAMPLES <- 39   # control 10 + early AD 9 + AD 10 + DSAD 10

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
# Console output (cat, print) is written through sink; message and warning go through global handlers;
# errors are written via options(error), and the log is closed after an error so that later activity in the session does not leak in.
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "01_verify_%Y%m%d_%H%M%S.log"))
ARIA_LOG <- sub("\\.log$", "_aria2c.log", LOG_FILE)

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

fmt_size <- function(bytes) {
  if (bytes >= 1024^3) {
    paste0(round(bytes / 1024^3, 2), " GB")
  } else if (bytes >= 1024^2) {
    paste0(round(bytes / 1024^2, 1), " MB")
  } else {
    paste0(bytes, " B")
  }
}

log_msg <- function(...) {
  cat(format(Sys.time(), "[%H:%M:%S] "), paste0(..., collapse = ""), "\n", sep = "")
}

log_msg("日志文件：", LOG_FILE)
log_msg("R 版本：", R.version.string)

# ---- Download -------------------------------------------------------------------
is_gzip <- function(path) {
  if (!file.exists(path) || file.size(path) < 2) {
    return(FALSE)
  }
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  identical(as.integer(readBin(con, what = "raw", n = 2)), c(31L, 139L))
}

# If an error page was downloaded, write its first lines to the log to tell a verification page, a 404 or something else apart
peek_text <- function(path, n = 300) {
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  raw <- readBin(con, what = "raw", n = n)
  gsub("[\r\n\t]+", " ", rawToChar(raw[raw != as.raw(0)]))
}

aria2c <- Sys.which("aria2c")

fetch_url <- function(url, dest) {
  part_marker <- paste0(dest, ".aria2")
  if (nzchar(aria2c)) {
    # Pass URLs through an input file rather than the command line: the Windows command line treats & as a command separator,
    # so a link with a query string is cut at the question mark and what arrives is an HTML page.
    url_file <- tempfile(fileext = ".txt")
    on.exit(unlink(url_file), add = TRUE)
    writeLines(c(url,
                 paste0("  dir=", dirname(dest)),
                 paste0("  out=", basename(dest))),
               url_file)
    # aria2c is an external program whose console output bypasses R; keep its own log
    log_msg("  aria2c 自身日志：", ARIA_LOG)
    rc <- system2(aria2c, args = c(
      "-c", "-x", "16", "-s", "16", "-k", "1M",
      "--retry-wait=5", "--max-tries=20", "--console-log-level=warn",
      paste0("--log=", ARIA_LOG), "--log-level=notice",
      "-i", url_file
    ))
    if (!identical(as.integer(rc), 0L)) {
      log_msg("  aria2c 返回码 ", rc)
      return(FALSE)
    }
    if (file.exists(part_marker)) {
      log_msg("  下载未完成，仍存在 ", basename(part_marker))
      return(FALSE)
    }
  } else {
    old_timeout <- getOption("timeout")
    options(timeout = 60 * 60 * 6)
    on.exit(options(timeout = old_timeout), add = TRUE)
    st <- tryCatch(
      utils::download.file(url, destfile = dest, mode = "wb", quiet = FALSE),
      error = function(e) {
        log_msg("  download.file 报错：", conditionMessage(e))
        1L
      }
    )
    if (!identical(as.integer(st), 0L)) {
      return(FALSE)
    }
  }
  TRUE
}

download_one <- function(fname, label, min_bytes) {
  dest <- file.path(DATA_DIR, fname)
  part_marker <- paste0(dest, ".aria2")

  if (file.exists(dest) && !file.exists(part_marker) &&
      file.size(dest) >= min_bytes && is_gzip(dest)) {
    log_msg(label, "：本地已存在且校验通过（", fmt_size(file.size(dest)), "），跳过下载")
    return(invisible(TRUE))
  }

  if (file.exists(dest) && !file.exists(part_marker) && !is_gzip(dest)) {
    log_msg(label, "：本地已有的文件不是 gzip，开头内容为 ", peek_text(dest, 160))
    log_msg(label, "：删除该文件后重新下载")
    file.remove(dest)
  }

  candidates <- c(paste0(GEO_FTP, fname), paste0(GEO_CGI, fname))
  for (i in seq_along(candidates)) {
    u <- candidates[i]
    log_msg(label, "：第 ", i, " 个来源 -> ", u)
    ok <- fetch_url(u, dest)
    if (ok && file.exists(dest) && is_gzip(dest) && file.size(dest) >= min_bytes) {
      log_msg(label, "：完成并校验通过，", fmt_size(file.size(dest)))
      return(invisible(TRUE))
    }
    if (file.exists(dest)) {
      if (!is_gzip(dest)) {
        log_msg(label, "：该来源返回的不是 gzip，开头内容为 ", peek_text(dest, 160))
      } else if (file.size(dest) < min_bytes) {
        log_msg(label, "：该来源返回的文件过小（", fmt_size(file.size(dest)),
                "，下限 ", fmt_size(min_bytes), "）")
      }
      file.remove(dest)
    }
    if (file.exists(part_marker)) {
      file.remove(part_marker)
    }
  }
  stop(label, " 的全部来源都没有取到有效文件。请打开上面任一链接手动下载，",
       "存为 ", dest, " 后重跑本脚本。")
}

download_one(CASES_NAME,  "病例信息表",      CASES_MIN_BYTES)
download_one(VISIUM_NAME, "Visium 主队列对象", VISIUM_MIN_BYTES)

# ---- Read ----------------------------------------------------------------------
# On GEO this file was written with saveRDS (already gzip-compressed) and then gzipped again as a whole: two layers.
# readRDS removes only one layer; what remains is still gzip bytes, hence 'unknown input format'.
# Approach: look at the first two bytes after removing one layer; if they are still gzip, read through one more gzcon.
if (!requireNamespace("SeuratObject", quietly = TRUE)) {
  stop("未安装 SeuratObject。请先安装 Seurat 后再运行本脚本。")
}
suppressPackageStartupMessages(library(SeuratObject))

read_visium <- function(path) {
  con <- gzfile(path, "rb")
  inner <- readBin(con, what = "raw", n = 2)
  close(con)
  log_msg("解一层 gzip 后的前两字节：", paste(inner, collapse = " "))

  if (identical(as.integer(inner), c(31L, 139L))) {
    log_msg("检测到双层 gzip，再解一层后读入")
    con <- gzcon(gzfile(path, "rb"))
    on.exit(close(con), add = TRUE)
    return(readRDS(con))
  }
  if (rawToChar(inner) %in% c("X\n", "A\n", "B\n")) {
    log_msg("单层压缩的标准 rds，直接读入")
    return(readRDS(path))
  }
  stop("无法识别解一层后的格式（前两字节为 ", paste(inner, collapse = " "),
       "），既不是 gzip 也不是 rds 序列化头。")
}

log_msg("开始读入 Visium 对象，约需数分钟且占用较大内存")
obj <- read_visium(VISIUM_FILE)
log_msg("读入完成。对象类：", paste(class(obj), collapse = "/"))
log_msg("对象体积：", format(object.size(obj), units = "GB"))

# ---- Coordinate check (the only purpose of this script) ------------------------
# row and col in meta.data are not the original array coordinates: for joint multi-sample clustering with BayesSpace the authors
# added multiples of 100 to each sample's row and multiples of 150 to its col, so that samples do not touch once
# stitched together (see their code spatial/clustering/clustering_human.Rmd). The original array coordinates
# (row 0-77, col 0-127) are still stored in the coordinates slot of each section's image object.
# This section separates the offsets from the original coordinates in meta.data and compares them spot by spot with the image objects.
# Reading the coordinates slot does not require the Seurat package.
fail <- character(0)
md <- obj@meta.data
md_cols <- colnames(md)
log_msg("对象斑点总数：", nrow(md))
log_msg("meta.data 共 ", length(md_cols), " 列")
log_msg("列名：", paste(md_cols, collapse = ", "))

COORD_COLS <- c("row", "col", "imagerow", "imagecol")
KEY_COL    <- "Sample"   # unique sample key; SampleID repeats across batches and cannot serve as a key

loc_row <- NULL   # set to NULL explicitly so that a rerun in the same session does not reuse the previous result
loc_col <- NULL
miss <- setdiff(c(COORD_COLS, KEY_COL), md_cols)
if (length(miss) > 0) {
  fail <- c(fail, paste0("meta.data 缺少列：", paste(miss, collapse = ", ")))
  log_msg("【不通过】meta.data 缺少列：", paste(miss, collapse = ", "))
} else {
  # (1) missing values
  na_n <- vapply(COORD_COLS, function(k) sum(is.na(md[[k]])), integer(1))
  log_msg("坐标列缺失值个数：", paste(names(na_n), na_n, sep = "=", collapse = "，"))
  if (any(na_n > 0)) {
    fail <- c(fail, "坐标列存在缺失值")
  }

  # (2) value ranges
  for (k in COORD_COLS) {
    log_msg(k, " 取值范围：", min(md[[k]], na.rm = TRUE), " 至 ", max(md[[k]], na.rm = TRUE))
  }

  # (3) number of samples and spots per sample
  per_sample <- table(md[[KEY_COL]])
  log_msg("带坐标的样本数：", length(per_sample), "（预期 ", EXPECTED_SAMPLES, "）")
  log_msg("每样本斑点数：最小 ", min(per_sample), "，中位 ", stats::median(per_sample),
          "，最大 ", max(per_sample), "，合计 ", sum(per_sample))
  if (length(per_sample) != EXPECTED_SAMPLES) {
    fail <- c(fail, paste0("样本数为 ", length(per_sample), "，与预期 ", EXPECTED_SAMPLES, " 不符"))
  }

  # (4) no two spots of one sample should occupy the same array position; if they do, coordinates were misaligned during merging
  dup_n <- sum(duplicated(md[, c(KEY_COL, "row", "col")]))
  log_msg("同一样本内阵列位置重复的斑点数：", dup_n)
  if (dup_n > 0) {
    fail <- c(fail, paste0("有 ", dup_n, " 个斑点与同样本其他斑点阵列位置重复"))
  }

  print(utils::head(md[, c(KEY_COL, COORD_COLS)], 3))

  # (5) separate the multi-sample offsets. Standard Visium array rows are 0-77 and columns 0-127,
  #     both smaller than the offset steps 100 and 150, so integer division gives the offset and the remainder the original array coordinate.
  row_off <- (md$row %/% 100) * 100
  col_off <- (md$col %/% 150) * 150
  loc_row <- md$row - row_off
  loc_col <- md$col - col_off

  off_tab <- unique(data.frame(Sample = md[[KEY_COL]], row_off = row_off, col_off = col_off))
  n_multi <- sum(table(off_tab$Sample) > 1)
  n_clash <- sum(duplicated(off_tab[, c("row_off", "col_off")]))
  log_msg("偏移拆解：行偏移 ", length(unique(row_off)), " 档（",
          paste(sort(unique(row_off)), collapse = ","), "），列偏移 ",
          length(unique(col_off)), " 档（", paste(sort(unique(col_off)), collapse = ","), "）")
  log_msg("偏移拆解：一个样本对应多组偏移的样本数 ", n_multi,
          "；两个样本共用同一组偏移的情况 ", n_clash)
  log_msg("拆解后原始阵列坐标：row ", min(loc_row), " 至 ", max(loc_row),
          "，col ", min(loc_col), " 至 ", max(loc_col), "（标准为 0-77、0-127）")
  if (n_multi > 0 || n_clash > 0) {
    fail <- c(fail, "偏移拆解不成立：样本与偏移量不是一一对应")
  }
  if (min(loc_row) < 0 || max(loc_row) > 77 || min(loc_col) < 0 || max(loc_col) > 127) {
    fail <- c(fail, "拆解后的原始阵列坐标超出 Visium 标准范围")
  }
  # Visium spots lie on a hexagonal lattice: each row occupies only odd or only even columns, so row + column is always even
  n_odd <- sum((loc_row + loc_col) %% 2 != 0)
  log_msg("行号与列号之和为奇数的斑点数：", n_odd, "（Visium 六边形排布下应为 0）")
}

# (6) compare spot by spot with the original coordinates in each section's image object
img_names <- tryCatch(names(obj@images), error = function(e) character(0))
log_msg("images 槽条目数：", length(img_names),
        if (length(img_names) > 0) paste0("，类为 ", class(obj@images[[1]])[1]) else "")

if (length(img_names) > 0 && !is.null(loc_row)) {
  n_hit <- 0L; n_unmatched <- 0L; n_rc_bad <- 0L; max_px_diff <- 0; n_img_multi <- 0L
  for (nm in img_names) {
    co <- tryCatch(obj@images[[nm]]@coordinates, error = function(e) NULL)
    if (is.null(co) || !all(c("row", "col", "imagerow", "imagecol") %in% colnames(co))) {
      log_msg("【注意】图像对象 ", nm, " 取不到 coordinates 槽，跳过对照")
      next
    }
    idx <- match(rownames(co), rownames(md))
    n_unmatched <- n_unmatched + sum(is.na(idx))
    ok <- !is.na(idx)
    n_hit <- n_hit + sum(ok)
    if (length(unique(md[[KEY_COL]][idx[ok]])) > 1) n_img_multi <- n_img_multi + 1L
    n_rc_bad <- n_rc_bad + sum(co$row[ok] != loc_row[idx[ok]] | co$col[ok] != loc_col[idx[ok]])
    max_px_diff <- max(max_px_diff,
                       abs(co$imagerow[ok] - md$imagerow[idx[ok]]),
                       abs(co$imagecol[ok] - md$imagecol[idx[ok]]))
  }
  log_msg("图像对象对照：对上的斑点 ", n_hit, " / ", nrow(md),
          "；图像中找不到对应元数据的斑点 ", n_unmatched,
          "；跨样本混杂的图像 ", n_img_multi)
  log_msg("图像对象对照：原始阵列坐标不一致的斑点 ", n_rc_bad,
          "；像素坐标最大差值 ", signif(max_px_diff, 4))
  if (n_hit != nrow(md) || n_unmatched > 0 || n_img_multi > 0 || n_rc_bad > 0) {
    fail <- c(fail, "元数据坐标与图像对象中的原始坐标对不上")
  }
}

if (!requireNamespace("Seurat", quietly = TRUE)) {
  log_msg("【注意】当前 R 库中没有 Seurat 包。本脚本的核验不需要它，",
          "但 02 号脚本起必须安装：install.packages(\"Seurat\")")
}

# ---- Metadata overview (inspect only; corrections are made in script 02) --------
for (key in c("Diagnosis", "seqbatch")) {
  if (key %in% md_cols) {
    log_msg("--- ", key, " 按斑点计数 ---")
    print(table(md[[key]], useNA = "ifany"))
  }
}
if (all(c(KEY_COL, "Diagnosis") %in% md_cols)) {
  sd_pairs <- unique(md[, c(KEY_COL, "Diagnosis")])
  log_msg("--- 样本-诊断对应（GEO 原始元数据，已知有误，02 号脚本修正）---")
  log_msg("样本-诊断组合数：", nrow(sd_pairs), "（若大于样本数，说明有样本被标了多个诊断）")
  print(table(sd_pairs$Diagnosis, useNA = "ifany"))
}

# ---- Conclusion -----------------------------------------------------------------
if (length(fail) > 0) {
  log_msg("坐标核验不通过：")
  for (f in fail) log_msg("  - ", f)
  stop("坐标核验不通过，原因见上。详见日志：", LOG_FILE)
}

log_msg("坐标核验通过。可以进入 02 号脚本（元数据修正与质控）。")
log_close()
