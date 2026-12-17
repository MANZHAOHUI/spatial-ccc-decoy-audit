# =============================================================================
# 00b_download_data.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: download the public data files the project needs, as listed in the manifest, and verify their integrity.
#       To add data later, add one line to MANIFEST.
# Integrity: the manifest records each file's exact byte count on the server, and every download is checked byte for byte; if
#         the server's response headers are available at run time they are cross-checked as well (downloads proceed without them). gzip files also get a header check.
#         An interrupted run resumes where it stopped (aria2c) instead of starting over.
# Environment: Windows + RStudio (R 4.2 or later), base R only; aria2c is used when installed.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")

GEO_233208 <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233208/suppl/"

# Manifest: label is the name shown in the log; dest is the storage path relative to DATA_DIR;
# bytes is the file's exact size on the server (GSE233208 queried from the GEO server on 2026-10-10;
# GSE269906 taken from the series' filelist.txt on GEO).
# After download each file is checked against bytes; if the server's response headers are available at run time they are cross-checked as well.
MANIFEST <- data.frame(rbind(
  c("GSE233208 单核对象（Parse 平台，DSAD 与对照）",
    paste0(GEO_233208, "GSE233208_Human_snRNA-Seq_ADDS_integrated.rds.gz"),
    "GSE233208_Human_snRNA-Seq_ADDS_integrated.rds.gz",
    "3529564878")
), stringsAsFactors = FALSE)
colnames(MANIFEST) <- c("label", "url", "dest", "bytes")

# GSE269906 (Gong 2025, prefrontal BA10 Stereo-seq): cell-segmented data (cellbin.gef) of 12 samples,
# downloaded sample directory by sample directory; the much larger tissue.gef files and the full RAW.tar, not used here, are not downloaded
STEREO <- data.frame(
  gsm   = paste0("GSM83300", 60:71),
  chip  = c("B02009F6", "B02008D2", "C02248B5", "A02092E1", "B02008C6", "B01806B6",
            "D02175A4", "B01809C2", "B01809A4", "B01809A3", "D02175A6", "B01806B5"),
  bytes = c("260837098", "312343982", "130461374", "125318354", "87300572", "362307770",
            "311773512", "254508278", "296217370", "254865958", "452843514", "205210264"),
  stringsAsFactors = FALSE)
STEREO$file <- paste0(STEREO$gsm, "_", STEREO$chip, ".cellbin.gef")
MANIFEST <- rbind(MANIFEST, data.frame(
  label = paste0("GSE269906 Stereo-seq ", STEREO$gsm),
  url   = paste0("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8330nnn/", STEREO$gsm, "/suppl/", STEREO$file),
  dest  = file.path("stereoseq_GSE269906", STEREO$file),
  bytes = STEREO$bytes, stringsAsFactors = FALSE))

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
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "00b_download_%Y%m%d_%H%M%S.log"))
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

log_msg <- function(...) {
  cat(format(Sys.time(), "[%H:%M:%S] "), paste0(..., collapse = ""), "\n", sep = "")
}

fmt_size <- function(bytes) {
  if (is.na(bytes)) {
    "未知"
  } else if (bytes >= 1024^3) {
    paste0(round(bytes / 1024^3, 2), " GB")
  } else if (bytes >= 1024^2) {
    paste0(round(bytes / 1024^2, 1), " MB")
  } else {
    paste0(bytes, " B")
  }
}

fmt_bytes <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

log_msg("日志文件：", LOG_FILE)
log_msg("R 版本：", R.version.string)

# ---- Utility functions --------------------------------------------------------
# exact byte count reported by the server; up to 3 attempts, NA if still unavailable
remote_size <- function(url, tries = 3) {
  h <- NULL
  for (k in seq_len(tries)) {
    h <- tryCatch(curlGetHeaders(url, timeout = 120), error = function(e) {
      log_msg("  第 ", k, " 次取响应头失败：", gsub("\\s+", " ", conditionMessage(e)))
      NULL
    })
    if (!is.null(h)) break
    Sys.sleep(5)
  }
  if (is.null(h) || attr(h, "status") >= 400) {
    return(NA_real_)
  }
  cl <- grep("^content-length:", h, ignore.case = TRUE, value = TRUE)
  if (length(cl) == 0) {
    return(NA_real_)
  }
  as.numeric(trimws(sub("^[^:]+:", "", cl[length(cl)])))
}

is_gzip <- function(path) {
  if (!file.exists(path) || file.size(path) < 2) {
    return(FALSE)
  }
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  identical(as.integer(readBin(con, what = "raw", n = 2)), c(31L, 139L))
}

aria2c <- Sys.which("aria2c")
log_msg("aria2c：", ifelse(nzchar(aria2c), aria2c, "未找到，改用 download.file（不能断点续传）"))

fetch_url <- function(url, dest) {
  if (nzchar(aria2c)) {
    # pass URLs through an input file so that the Windows command line does not treat & as a command separator
    url_file <- tempfile(fileext = ".txt")
    on.exit(unlink(url_file), add = TRUE)
    writeLines(c(url, paste0("  dir=", dirname(dest)), paste0("  out=", basename(dest))), url_file)
    log_msg("  aria2c 自身日志：", ARIA_LOG)
    rc <- system2(aria2c, args = c(
      "-c", "-x", "8", "-s", "8", "-k", "1M",
      "--retry-wait=5", "--max-tries=20", "--console-log-level=warn",
      paste0("--log=", ARIA_LOG), "--log-level=notice", "-i", url_file
    ))
    if (!identical(as.integer(rc), 0L)) {
      log_msg("  aria2c 返回码 ", rc, "；已下载部分保留，重跑本脚本会续传")
      return(FALSE)
    }
    return(!file.exists(paste0(dest, ".aria2")))
  }
  old_timeout <- getOption("timeout")
  options(timeout = 60 * 60 * 6)
  on.exit(options(timeout = old_timeout), add = TRUE)
  st <- tryCatch(utils::download.file(url, destfile = dest, mode = "wb", quiet = FALSE),
                 error = function(e) {
                   log_msg("  download.file 报错：", conditionMessage(e))
                   1L
                 })
  identical(as.integer(st), 0L)
}

# ---- Download and verify each file ---------------------------------------------
res <- MANIFEST
res$remote_bytes <- NA_real_
res$local_bytes  <- NA_real_
res$status <- NA_character_

for (i in seq_len(nrow(MANIFEST))) {
  m <- MANIFEST[i, ]
  dest <- file.path(DATA_DIR, m$dest)
  if (!dir.exists(dirname(dest))) {
    dir.create(dirname(dest), recursive = TRUE)
  }
  log_msg("---- ", m$label)
  log_msg("  来源：", m$url)
  expected <- as.numeric(m$bytes)
  log_msg("  清单记录大小：", fmt_size(expected), "（", fmt_bytes(expected), " 字节）")
  rs <- remote_size(m$url)
  res$remote_bytes[i] <- rs
  if (is.na(rs)) {
    log_msg("  取不到服务器响应头，按清单记录的大小核验")
  } else if (rs != expected) {
    log_msg("  [不通过] 服务器当前大小 ", fmt_bytes(rs), " 字节，与清单不符：服务器上的文件可能已更新，请把日志发回核实")
    res$status[i] <- "服务器大小与清单不符，未下载"
    next
  } else {
    log_msg("  服务器当前大小与清单一致")
  }
  rs <- expected

  done <- file.exists(dest) && !file.exists(paste0(dest, ".aria2")) && file.size(dest) == rs
  if (done) {
    log_msg("  本地已有且字节数一致，跳过下载")
  } else {
    if (file.exists(dest)) {
      lb0 <- file.size(dest)
      if (lb0 > rs) {
        bad <- paste0(dest, ".bad_", format(Sys.time(), "%Y%m%d%H%M%S"))
        log_msg("  本地文件比服务器还大（", fmt_bytes(lb0), " 字节），改名为 ", basename(bad), " 后重下")
        file.rename(dest, bad)
      } else if (nzchar(aria2c)) {
        log_msg("  本地已有部分文件 ", fmt_bytes(lb0), " 字节，从断点续传")
      } else {
        log_msg("  本地已有部分文件 ", fmt_bytes(lb0), " 字节；download.file 不能续传，删除后重下")
        file.remove(dest)
      }
    }
    t0 <- Sys.time()
    ok <- fetch_url(m$url, dest)
    log_msg("  用时 ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
    if (!ok) {
      res$status[i] <- "下载未完成，重跑续传"
      next
    }
  }

  lb <- file.size(dest)
  res$local_bytes[i] <- lb
  if (lb != rs) {
    res$status[i] <- "字节数不符"
    log_msg("  [不通过] 本地 ", fmt_bytes(lb), " 字节，清单记录 ", fmt_bytes(rs), " 字节")
    next
  }
  if (grepl("\\.gz$", dest) && !is_gzip(dest)) {
    res$status[i] <- "不是 gzip"
    log_msg("  [不通过] 扩展名为 .gz，但文件头不是 gzip")
    next
  }
  res$status[i] <- "完成并核验通过"
  log_msg("  [通过] ", fmt_size(lb), "，与清单记录的字节数一致")
}

log_msg("==== 汇总 ====")
shown <- res[, c("label", "remote_bytes", "local_bytes", "status")]
shown$remote_bytes <- ifelse(is.na(shown$remote_bytes), "NA", fmt_bytes(shown$remote_bytes))
shown$local_bytes  <- ifelse(is.na(shown$local_bytes), "NA", fmt_bytes(shown$local_bytes))
print(shown, row.names = FALSE)
n_ok <- sum(res$status == "完成并核验通过")
log_msg("核验通过 ", n_ok, " / ", nrow(res), " 个文件")
if (n_ok < nrow(res)) {
  warning("有文件未完成，见上表；下载中断的直接重跑本脚本即可续传")
}
log_close()
