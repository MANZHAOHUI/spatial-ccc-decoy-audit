# =============================================================================
# 11_stmlnet_demo_download.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: obtain the tutorial data used by stMLnet's authors (breast cancer Visium, ex_inputs.rda,
#       Zenodo record 10901775) and the two source files of stMLnet commit bfffc8f that compute signal activity and random-forest importance,
#       for the next step, a decoy audit 'on the authors' own data with the authors' own code'.
#       This script only downloads, verifies and records the data structure; it performs no analysis.
# Integrity: the byte count and MD5 of ex_inputs.rda are queried live from the Zenodo API and compared; the two source files are downloaded at the pinned
#   commit and checked one by one for byte count and MD5.
# Output: ex_inputs.rda under DATA_DIR/external/stmlnet_demo/;
#       the two stMLnet source files under DATA_DIR/reference/priors/; log (including the full structure of the tutorial data).
# Environment: Windows + RStudio. Run the whole script with the Source button; about 2-5 minutes (depending on network speed).
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
PRIOR_DIR <- file.path(DATA_DIR, "reference", "priors")
DEMO_DIR <- file.path(DATA_DIR, "external", "stmlnet_demo")

STMLNET_SHA <- "bfffc8fce73459946df119923470cc9bcd167ea0"
DEMO_RECORD <- "10901775"
DEMO_FILE   <- "ex_inputs.rda"
gh_urls <- function(repo, sha, path) c(
  paste0("https://raw.githubusercontent.com/", repo, "/", sha, "/", path),
  paste0("https://cdn.jsdelivr.net/gh/", repo, "@", sha, "/", path),
  paste0("https://github.com/", repo, "/raw/", sha, "/", path))
SRC_FILES <- list(
  activity   = list(urls = gh_urls("SunXQlab/stMLnet", STMLNET_SHA, "R/calculate_signal_activity.R"),
                    dest = "stMLnet_calculate_signal_activity.R", bytes = 8166,
                    md5 = "d427514e3bab5a715d0bd41bea9c14ac"),
  importance = list(urls = gh_urls("SunXQlab/stMLnet", STMLNET_SHA, "R/calculate_signal_importance.R"),
                    dest = "stMLnet_calculate_signal_importance.R", bytes = 14357,
                    md5 = "07539fc3c7f6952d4ba740e0a172c597"))

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, PRIOR_DIR, DEMO_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "11_demo_download_%Y%m%d_%H%M%S.log"))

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
for (p in c("jsonlite", "Matrix")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("缺少 R 包 ", p, "（06 号脚本已安装过，请确认在 self_paper_PROJ 的 renv 项目中运行）")
  }
}

# =============================================================================
# Part 1: download and verify
# =============================================================================
log_msg("==== 第一部分：下载并核验 ====")
old_timeout <- getOption("timeout")
options(timeout = 1800)

file_ok <- function(path, bytes, md5) {
  file.exists(path) && file.size(path) == bytes && unname(tools::md5sum(path)) == md5
}

fetch_verified <- function(urls, dest, bytes, md5) {
  if (file_ok(dest, bytes, md5)) {
    log_msg("  本地已有，字节数与 MD5 一致：", basename(dest))
    return(invisible(TRUE))
  }
  for (u in urls) {
    log_msg("  下载：", u)
    tmp <- paste0(dest, ".part")
    st <- tryCatch(utils::download.file(u, tmp, mode = "wb", quiet = TRUE, method = "libcurl"),
                   error = function(e) {
                     log_msg("    失败：", gsub("\\s+", " ", conditionMessage(e)))
                     1L
                   })
    if (identical(as.integer(st), 0L) && file_ok(tmp, bytes, md5)) {
      if (file.exists(dest)) {
        file.remove(dest)
      }
      file.rename(tmp, dest)
      log_msg("    [通过] ", format(bytes, big.mark = ","), " 字节，MD5 ", md5)
      return(invisible(TRUE))
    }
    if (file.exists(tmp)) {
      log_msg("    下载到的文件与记录不符（", file.size(tmp), " 字节，MD5 ",
              unname(tools::md5sum(tmp)), "），换下一个地址")
      file.remove(tmp)
    }
  }
  stop("所有地址都没能取得核验一致的文件：", basename(dest))
}

for (nm in names(SRC_FILES)) {
  f <- SRC_FILES[[nm]]
  log_msg("---- ", f$dest)
  fetch_verified(f$urls, file.path(PRIOR_DIR, f$dest), f$bytes, f$md5)
}

log_msg("---- ", DEMO_FILE, "（Zenodo 记录 ", DEMO_RECORD, "）")
api <- paste0("https://zenodo.org/api/records/", DEMO_RECORD)
rec <- tryCatch(jsonlite::fromJSON(api), error = function(e) {
  stop("无法访问 Zenodo 接口 ", api, "：", conditionMessage(e), "（请把日志发回）")
})
fl <- rec$files
if (!is.data.frame(fl) && is.list(fl) && !is.null(fl$entries)) {   # handle the response format of the newer Zenodo API
  fl <- do.call(rbind, lapply(fl$entries, function(e) data.frame(
    key = e$key, size = e$size, checksum = e$checksum,
    self = if (is.null(e$links$content)) NA_character_ else e$links$content, stringsAsFactors = FALSE)))
  fl$links <- data.frame(self = fl$self, stringsAsFactors = FALSE)
}
if (!is.data.frame(fl) || !all(c("key", "size", "checksum") %in% names(fl))) {
  stop("Zenodo 接口返回的文件列表格式与预期不同（字段：", paste(names(rec$files), collapse = ", "),
       "），请把日志发回")
}
log_msg("  记录标题：", rec$metadata$title, "；发布日期 ", rec$metadata$publication_date)
log_msg("  记录中的文件：")
print(data.frame(key = fl$key, bytes = format(as.numeric(fl$size), big.mark = ","), checksum = fl$checksum),
      row.names = FALSE)
fd <- fl[fl$key == DEMO_FILE, ]
check(nrow(fd) == 1, paste0("Zenodo 记录中有且仅有一个 ", DEMO_FILE))
demo_md5 <- sub("^md5:", "", fd$checksum)
demo_bytes <- as.numeric(fd$size)
fetch_verified(c(paste0("https://zenodo.org/records/", DEMO_RECORD, "/files/", DEMO_FILE, "?download=1"),
                 fd$links$self),
               file.path(DEMO_DIR, DEMO_FILE), demo_bytes, demo_md5)
options(timeout = old_timeout)

# =============================================================================
# Part 2: record the structure of the tutorial data (the next script is written from it; nothing is modified)
# =============================================================================
log_msg("==== 第二部分：示范数据结构 ====")
env <- new.env()
nm <- load(file.path(DEMO_DIR, DEMO_FILE), envir = env)
log_msg("rda 中的对象：", paste(nm, collapse = ", "))
check("ex_inputs" %in% nm, "rda 中含 ex_inputs")
x <- env$ex_inputs
log_msg("ex_inputs 的组成：", paste(names(x), collapse = ", "))
str(x, max.level = 1)
em <- x$exprMat
log_msg("exprMat：类 ", paste(class(em), collapse = "/"), "，", nrow(em), " 个基因 x ", ncol(em), " 个斑点/细胞")
v <- if (inherits(em, "sparseMatrix")) em@x else as.numeric(em[em != 0])
log_msg("exprMat 非零值：", length(v), " 个，最小 ", signif(min(v), 4), "，中位数 ", signif(stats::median(v), 4),
        "，最大 ", signif(max(v), 4), "；非零值中整数占比 ", round(mean(abs(v - round(v)) < 1e-8), 4))
log_msg("exprMat 前 5 个基因名：", paste(head(rownames(em), 5), collapse = ", "),
        "；前 3 个斑点名：", paste(head(colnames(em), 3), collapse = ", "))
log_msg("annoMat：")
str(x$annoMat)
print(table(x$annoMat$Cluster, useNA = "ifany"))
log_msg("locaMat：")
str(x$locaMat)
print(summary(as.data.frame(x$locaMat)))
log_msg("annoMat 的 Barcode 与 exprMat 列名顺序一致：", identical(as.character(x$annoMat$Barcode), colnames(em)))
log_msg("locaMat 行数与斑点数一致：", nrow(x$locaMat) == ncol(em))
if (!is.null(rownames(x$locaMat))) {
  log_msg("locaMat 行名与 exprMat 列名一致：", identical(rownames(x$locaMat), colnames(em)))
}
nn <- as.matrix(stats::dist(as.matrix(x$locaMat)[seq_len(min(500, nrow(x$locaMat))), ]))
diag(nn) <- Inf
log_msg("前 500 个斑点的最近邻距离（坐标原始单位）：中位数 ", signif(stats::median(apply(nn, 1, min)), 4))
for (k in c("ligs_of_inter", "recs_of_inter", "tgs_of_inter")) {
  if (!is.null(x[[k]])) {
    log_msg(k, "：每类的基因数")
    print(lengths(x[[k]]))
  }
}
log_msg("11 号脚本完成")
log_close()
