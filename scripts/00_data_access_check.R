# =============================================================================
# 00_data_access_check.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: from this machine's network, query each candidate public data source the plan relies on, to confirm
#       (1) whether it is directly accessible (no registration, login or application);
#       (2) which files the directory actually contains, and their sizes.
#       Reads directory listings and response headers only; downloads no data files.
# Environment: Windows + RStudio (R 4.2 or later), base R only.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "00_data_access")
TIMEOUT  <- 60   # timeout per request, in seconds

geo_dir <- function(gse, sub) {
  stub <- sub("\\d{3}$", "nnn", gse)
  paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/", stub, "/", gse, "/", sub, "/")
}

# Candidate data sources. kind: html = directory listing page, s3 = bucket listing, head = response headers only
SOURCES <- data.frame(rbind(
  c("主队列",       "GSE233208 补充文件",                 "html", geo_dir("GSE233208", "suppl")),
  c("衰老参照",     "GSE53890 前额叶衰老（Lu 2014）",      "html", geo_dir("GSE53890",  "matrix")),
  c("衰老参照",     "GSE11882 四脑区衰老（Berchtold 2008）", "html", geo_dir("GSE11882",  "matrix")),
  c("独立单核队列", "GSE157827 前额叶单核（Lau 2020）",    "html", geo_dir("GSE157827", "suppl")),
  c("独立单核队列", "SEA-AD 前额叶单核（AWS 开放）",        "s3",
    "https://sea-ad-single-cell-profiling.s3.us-west-2.amazonaws.com/?list-type=2&prefix=PFC/RNAseq/&delimiter=/"),
  c("单细胞分辨率空间验证", "GSE269906 前额叶 Stereo-seq（Gong 2025）系列目录", "html", geo_dir("GSE269906", "suppl")),
  c("单细胞分辨率空间验证", "GSE269906 单样本目录（GSM8330060，按样本只下 cellbin.gef）", "html",
    "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8330nnn/GSM8330060/suppl/"),
  c("DSAD 独立队列", "GSE284141 额叶单核 DSAD/EOAD/对照（Farrell 2025）", "html", geo_dir("GSE284141", "suppl")),
  c("临床关联队列", "GSE84422 多脑区（Mount Sinai）",       "html", geo_dir("GSE84422",  "matrix")),
  c("临床关联队列", "GSE33000 前额叶",                      "html", geo_dir("GSE33000",  "matrix")),
  c("临床关联队列", "GSE106241 颞下回（含 Braak）",          "html", geo_dir("GSE106241", "matrix")),
  c("真实扰动",     "GSE178317 小胶质 CRISPRi（Dräger）",   "html", geo_dir("GSE178317", "suppl")),
  c("真实扰动",     "GSE182308 星形胶质 CRISPRi（Leng）",   "html", geo_dir("GSE182308", "suppl")),
  c("遗传层",       "GWAS Catalog GCST90027158（Bellenguez 2022）", "html",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90027001-GCST90028000/GCST90027158/"),
  c("遗传层",       "GhostKnockoff（CRAN）",                 "head",
    "https://cran.r-project.org/package=GhostKnockoff"),
  c("遗传层",       "Pan-UKB 欧洲人群 LD 文件（Zenodo 10433663）", "head",
    "https://zenodo.org/records/10433663")
), stringsAsFactors = FALSE)
colnames(SOURCES) <- c("category", "name", "kind", "url")

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, LOG_DIR, OUT_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "00_data_access_%Y%m%d_%H%M%S.log"))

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

log_msg("日志文件：", LOG_FILE)
log_msg("R 版本：", R.version.string)

# ---- Access functions ---------------------------------------------------------
# Fetch response headers only and return the status code; on a network-level failure return NA and log the reason
head_status <- function(url) {
  h <- tryCatch(curlGetHeaders(url, timeout = TIMEOUT),
                error = function(e) {
                  log_msg("    网络层失败：", conditionMessage(e))
                  NULL
                })
  if (is.null(h)) {
    return(NA_integer_)
  }
  as.integer(attr(h, "status"))
}

# Read the page text (directory listings are small; they are not data files)
fetch_text <- function(url) {
  con <- url(url, open = "r")
  on.exit(close(con), add = TRUE)
  paste(readLines(con, warn = FALSE), collapse = "\n")
}

# Apache-style directory listing: take the line of each link, strip tags, keep 'file name, date, size'
parse_html_listing <- function(txt) {
  lines <- unlist(strsplit(txt, "\n"))
  lines <- lines[grepl("<a href=", lines, ignore.case = TRUE)]
  lines <- lines[!grepl("Parent Directory|\\?C=|href=\"/\"|href=\"\\.\\./\"", lines, ignore.case = TRUE)]
  out <- trimws(gsub("\\s+", " ", gsub("<[^>]+>", " ", lines)))
  out[nzchar(out)]
}

# S3 listing XML: extract file names and byte counts
parse_s3_listing <- function(txt) {
  keys  <- regmatches(txt, gregexpr("<Key>[^<]+</Key>", txt))[[1]]
  sizes <- regmatches(txt, gregexpr("<Size>[0-9]+</Size>", txt))[[1]]
  keys  <- gsub("</?Key>", "", keys)
  sizes <- as.numeric(gsub("</?Size>", "", sizes))
  if (length(keys) == 0) {
    return(character(0))
  }
  sprintf("%s  %.2f GB", keys, sizes / 1024^3)
}

# ---- Query each source ---------------------------------------------------------
res <- SOURCES
res$status  <- NA_integer_
res$n_items <- NA_integer_
res$verdict <- NA_character_

for (i in seq_len(nrow(SOURCES))) {
  s <- SOURCES[i, ]
  log_msg("---- [", s$category, "] ", s$name)
  log_msg("    ", s$url)
  st <- head_status(s$url)
  res$status[i] <- st
  log_msg("    响应状态：", ifelse(is.na(st), "无响应", st))

  if (is.na(st) || st >= 400) {
    res$verdict[i] <- "不可访问"
    next
  }
  if (s$kind == "head") {
    res$verdict[i] <- "可访问"
    next
  }

  txt <- tryCatch(fetch_text(s$url), error = function(e) {
    log_msg("    读取清单失败：", conditionMessage(e))
    NA_character_
  })
  if (is.na(txt)) {
    res$verdict[i] <- "响应正常但清单读取失败"
    next
  }
  items <- if (s$kind == "s3") parse_s3_listing(txt) else parse_html_listing(txt)
  res$n_items[i] <- length(items)
  if (length(items) == 0) {
    log_msg("    清单为空。页面开头：", substr(gsub("\\s+", " ", txt), 1, 200))
    res$verdict[i] <- "可访问但清单为空"
  } else {
    log_msg("    清单共 ", length(items), " 项：")
    for (it in items) log_msg("      ", it)
    res$verdict[i] <- "可访问"
  }
}

# ---- Summary -------------------------------------------------------------------
log_msg("==== 汇总 ====")
print(res[, c("category", "name", "status", "n_items", "verdict")], row.names = FALSE)
out_csv <- file.path(OUT_DIR, "00_data_access_summary.csv")
write.csv(res, out_csv, row.names = FALSE)
log_msg("汇总表：", out_csv)
log_msg("可访问 ", sum(res$verdict == "可访问"), " / ", nrow(res), " 项")
log_close()
