# =============================================================================
# 06_environment_priors.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: (1) install and check the R packages needed by scripts 07-09;
#       (2) download and verify three prior databases and build the multilayer signalling-network priors of this study:
#           ligand-receptor: CellChatDB v2 (human), gene-level pairs, with Secreted / ECM-Receptor /
#                      Cell-Cell Contact annotation (needed to treat distance kernels by class);
#                      Non-protein Signaling is excluded (its 'ligands' are synthase genes, not ligands themselves).
#           receptor-TF: stMLnet's own priors (pinned commit bfffc8f), top 2% by score as in its default.
#           TF-target: CollecTRI (primary analysis); stMLnet's own TF-target library as a sensitivity analysis.
#       (3) take stMLnet's network-construction module (create_multilayer_network.R at the pinned commit)
#           and run a small verifiable example locally to confirm that the module runs in this environment.
# Why the stMLnet package is not installed directly: stMLnet_0.1.2.tar.gz on GitHub contains no prior data,
#   its NAMESPACE does not import the packages it depends on, and the DESCRIPTION at the repository root is named DESCRIPTION.txt,
#   so install_github cannot install it. This study uses only its network-construction module (activity and inference are replaced by
#   distance kernels and knockoffs in scripts 08 and 09), so taking the source files at a pinned commit and verifying their MD5 is more reproducible.
# Integrity: all files are downloaded at pinned versions and checked one by one for byte count and MD5; the CollecTRI MD5 is queried live from the Zenodo
#   API and compared.
# Output: raw files under DATA_DIR/reference/priors/; DATA_DIR/derived/06_priors.rds;
#       summary tables under PROJ_DIR/results/06_priors/; log.
# Environment: Windows + RStudio (R 4.2 or later).
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "06_priors")
PRIOR_DIR <- file.path(DATA_DIR, "reference", "priors")
DERIVED_DIR <- file.path(DATA_DIR, "derived")

CRAN_PKGS <- c("Matrix", "dplyr", "tibble", "jsonlite", "data.table", "glmnet", "knockoff",
               "ggplot2", "patchwork")

STMLNET_SHA  <- "bfffc8fce73459946df119923470cc9bcd167ea0"
CELLCHAT_SHA <- "75253cd0c9e68410e6e721a6d3a0419a1d7e358f"
gh_urls <- function(repo, sha, path) c(
  paste0("https://raw.githubusercontent.com/", repo, "/", sha, "/", path),
  paste0("https://cdn.jsdelivr.net/gh/", repo, "@", sha, "/", path),
  paste0("https://github.com/", repo, "/raw/", sha, "/", path))
FILES <- list(
  stml_module = list(urls = gh_urls("SunXQlab/stMLnet", STMLNET_SHA, "R/create_multilayer_network.R"),
                     dest = "stMLnet_create_multilayer_network.R", bytes = 28391,
                     md5 = "a6d75b8c794087afc4d706b9f8618236"),
  stml_db     = list(urls = gh_urls("SunXQlab/stMLnet", STMLNET_SHA, "data/ex_databases.rda"),
                     dest = "stMLnet_ex_databases.rda", bytes = 6011539,
                     md5 = "e20d6e92951f18dea1aeedd3272a5502"),
  cellchat_db = list(urls = gh_urls("jinworks/CellChat", CELLCHAT_SHA, "data/CellChatDB.human.rda"),
                     dest = "CellChatDB.human.rda", bytes = 1519587,
                     md5 = "0f6fc169c66a9c9da14cc64c54274a23"))
COLLECTRI_RECORD <- "8192729"
COLLECTRI_FILE   <- "CollecTRI_regulons.csv"

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, OUT_DIR, PRIOR_DIR, DERIVED_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "06_priors_%Y%m%d_%H%M%S.log"))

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
log_msg("CRAN 镜像：", getOption("repos")["CRAN"])

# =============================================================================
# Part 1: R packages
# =============================================================================
log_msg("==== 第一部分：R 包 ====")
# installation must not raise y/n prompts: when running line by line (Ctrl+Enter), a prompt swallows the following script lines as its answer.
# when the R session is inside an renv project, install.packages is taken over by renv and prompts by default, so renv::install(prompt = FALSE) is used instead.
install_quietly <- function(pkgs) {
  in_renv <- nzchar(Sys.getenv("RENV_PROJECT")) && requireNamespace("renv", quietly = TRUE)
  if (in_renv) {
    log_msg("当前会话处于 renv 项目：", Sys.getenv("RENV_PROJECT"), "，用 renv::install 安装（不询问）")
    args <- list(packages = pkgs)
    if ("prompt" %in% names(formals(renv::install))) {
      args$prompt <- FALSE
    }
    do.call(renv::install, args)
  } else {
    install.packages(pkgs)
  }
}
missing <- CRAN_PKGS[!vapply(CRAN_PKGS, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  log_msg("需要安装：", paste(missing, collapse = ", "))
  install_quietly(missing)
}
still <- CRAN_PKGS[!vapply(CRAN_PKGS, requireNamespace, logical(1), quietly = TRUE)]
if (length(still)) {
  stop("以下包安装失败，请把日志发回：", paste(still, collapse = ", "))
}
for (p in CRAN_PKGS) {
  log_msg("  ", p, " ", as.character(packageVersion(p)))
}
suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(tibble)
})
check(all(c("package:Matrix", "package:dplyr", "package:tibble") %in% search()),
      "Matrix、dplyr、tibble 已载入（stMLnet 模块依赖它们）")

# =============================================================================
# Part 2: download and verify the prior files
# =============================================================================
log_msg("==== 第二部分：先验文件 ====")
old_timeout <- getOption("timeout")
options(timeout = 600)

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

for (nm in names(FILES)) {
  f <- FILES[[nm]]
  log_msg("---- ", f$dest)
  fetch_verified(f$urls, file.path(PRIOR_DIR, f$dest), f$bytes, f$md5)
}

# CollecTRI: query the file's byte count and MD5 from the Zenodo API first, then download and compare
log_msg("---- ", COLLECTRI_FILE, "（Zenodo 记录 ", COLLECTRI_RECORD, "）")
api <- paste0("https://zenodo.org/api/records/", COLLECTRI_RECORD)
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
fl <- fl[fl$key == COLLECTRI_FILE, ]
check(nrow(fl) == 1, paste0("Zenodo 记录中有且仅有一个 ", COLLECTRI_FILE))
ct_md5 <- sub("^md5:", "", fl$checksum)
ct_bytes <- as.numeric(fl$size)
log_msg("  Zenodo 记录：版本 ", ifelse(is.null(rec$metadata$version), "未标注", rec$metadata$version),
        "，发布日期 ", rec$metadata$publication_date, "，", format(ct_bytes, big.mark = ","),
        " 字节，MD5 ", ct_md5)
fetch_verified(c(paste0("https://zenodo.org/records/", COLLECTRI_RECORD, "/files/", COLLECTRI_FILE, "?download=1"),
                 fl$links$self),
               file.path(PRIOR_DIR, COLLECTRI_FILE), ct_bytes, ct_md5)
options(timeout = old_timeout)

# =============================================================================
# Part 3: build the priors
# =============================================================================
log_msg("==== 第三部分：构建先验 ====")

# ---- Ligand-receptor: CellChatDB v2 ------------------------------------------------
cc_env <- new.env()
load(file.path(PRIOR_DIR, "CellChatDB.human.rda"), envir = cc_env)
ia <- cc_env$CellChatDB.human$interaction
log_msg("CellChatDB 相互作用 ", nrow(ia), " 条；注释分布：")
print(table(ia$annotation))
ia <- ia[ia$annotation != "Non-protein Signaling", ]
split_sym <- function(x) {
  s <- trimws(unlist(strsplit(x, ",")))
  s[s != ""]
}
lr_long <- do.call(rbind, lapply(seq_len(nrow(ia)), function(i) {
  expand.grid(source = split_sym(ia$ligand.symbol[i]), target = split_sym(ia$receptor.symbol[i]),
              annotation = ia$annotation[i], pathway = ia$pathway_name[i], stringsAsFactors = FALSE)
}))
check(all(nzchar(lr_long$source)) && all(nzchar(lr_long$target)), "配体、受体基因名均非空")
n_ann <- tapply(lr_long$annotation, paste(lr_long$source, lr_long$target), function(a) length(unique(a)))
ambiguous <- names(n_ann)[n_ann > 1]
log_msg("基因级配体-受体对 ", length(n_ann), " 个；其中注释类别不唯一的 ", length(ambiguous),
        " 个（无法确定按扩散还是接触处理，不纳入）：", paste(ambiguous, collapse = "；"))
LigRec <- lr_long[!paste(lr_long$source, lr_long$target) %in% ambiguous, ]
LigRec <- LigRec[!duplicated(paste(LigRec$source, LigRec$target)), ]
LigRec$class <- c("Secreted Signaling" = "secreted", "ECM-Receptor" = "ecm",
                  "Cell-Cell Contact" = "contact")[LigRec$annotation]
check(!anyNA(LigRec$class), "每个配体-受体对都有核函数类别")
rownames(LigRec) <- NULL
log_msg("纳入的配体-受体对 ", nrow(LigRec), " 个，按类别：")
print(table(LigRec$class))

# ---- Receptor-TF and stMLnet's own TF-target: stMLnet priors -----------------------
st_env <- new.env()
load(file.path(PRIOR_DIR, "stMLnet_ex_databases.rda"), envir = st_env)
exdb <- st_env$ex_databases
check(setequal(names(exdb), c("LigRec.DB", "RecTF.DB", "TFTG.DB")), "stMLnet 先验含三张表")
rt <- as.data.frame(exdb$RecTF.DB)
rt_cut <- quantile(rt$score, 0.98)
RecTF <- dplyr::distinct(rt[rt$score > rt_cut, ], source, target)
log_msg("受体-TF：全库 ", format(nrow(rt), big.mark = ","), " 条，取得分前 2%（与 stMLnet 默认一致）后 ",
        format(nrow(RecTF), big.mark = ","), " 条；受体 ", length(unique(RecTF$source)),
        " 个，TF ", length(unique(RecTF$target)), " 个")
TFTG_stml <- dplyr::distinct(as.data.frame(exdb$TFTG.DB), source, target)
log_msg("stMLnet 自带 TF-靶基因（敏感性分析用）：", format(nrow(TFTG_stml), big.mark = ","),
        " 条，TF ", length(unique(TFTG_stml$source)), " 个")

# ---- TF-target: CollecTRI ----------------------------------------------------------
ct <- read.csv(file.path(PRIOR_DIR, COLLECTRI_FILE), stringsAsFactors = FALSE)
log_msg("CollecTRI 原始列：", paste(colnames(ct), collapse = ", "), "；", format(nrow(ct), big.mark = ","), " 行")
check(all(c("source", "target", "weight") %in% colnames(ct)), "CollecTRI 含 source、target、weight 三列")
ct <- ct[!ct$source %in% c("AP1", "NFKB"), ]        # these two are protein complex names, not genes; consistent with remove_complexes in decoupleR
TFTG <- ct[!duplicated(paste(ct$source, ct$target)), c("source", "target", "weight")]
log_msg("CollecTRI：", format(nrow(TFTG), big.mark = ","), " 条，TF ", length(unique(TFTG$source)),
        " 个，靶基因 ", length(unique(TFTG$target)), " 个；激活 ", sum(TFTG$weight > 0), "，抑制 ", sum(TFTG$weight < 0))
check(length(unique(TFTG$source)) > 800 && nrow(TFTG) > 30000, "CollecTRI 规模符合预期（TF 超过 800 个、相互作用超过 3 万条）")

# ---- Gene names must not contain underscores ---------------------------------------
# the stMLnet module joins and splits 'ligand_receptor' and 'TF_target' with '_', so gene names containing underscores would be split wrongly
# (e.g. C4B_2 in CollecTRI, the second copy of C4B). Such entries are excluded.
has_us <- function(df) grepl("_", df$source) | grepl("_", df$target)
us <- c(LigRec = sum(has_us(LigRec)), RecTF = sum(has_us(RecTF)), TFTG = sum(has_us(TFTG)),
        TFTG_stMLnet = sum(has_us(TFTG_stml)))
log_msg("基因名含下划线、不纳入的条目数：", paste(names(us), us, sep = " ", collapse = "；"))
if (any(has_us(TFTG))) {
  log_msg("  CollecTRI 中涉及的基因：", paste(unique(c(TFTG$source, TFTG$target)[grepl("_", c(TFTG$source, TFTG$target))]), collapse = ", "))
}
LigRec <- LigRec[!has_us(LigRec), ]
RecTF <- RecTF[!has_us(RecTF), ]
TFTG <- TFTG[!has_us(TFTG), ]
TFTG_stml <- TFTG_stml[!has_us(TFTG_stml), ]
check(!any(grepl("_", c(LigRec$source, LigRec$target, RecTF$source, RecTF$target, TFTG$source, TFTG$target,
                        TFTG_stml$source, TFTG_stml$target))), "所有先验的基因名均不含下划线")

# ---- Linking the three layers --------------------------------------------------------
cov <- data.frame(
  item = c("纳入的配体-受体对", "其中受体在受体-TF 先验中的配对",
           "受体-TF 中的 TF", "其中在 CollecTRI 有靶基因的 TF", "其中在 stMLnet TF-靶基因库有靶基因的 TF"),
  n = c(nrow(LigRec), sum(LigRec$target %in% RecTF$source),
        length(unique(RecTF$target)), sum(unique(RecTF$target) %in% TFTG$source),
        sum(unique(RecTF$target) %in% TFTG_stml$source)))
print(cov, row.names = FALSE)
write.csv(cov, file.path(OUT_DIR, "06_prior_coverage.csv"), row.names = FALSE)
write.csv(as.data.frame(table(class = LigRec$class)), file.path(OUT_DIR, "06_ligrec_classes.csv"), row.names = FALSE)

priors <- list(
  LigRec.DB = LigRec[, c("source", "target", "class", "annotation", "pathway")],
  RecTF.DB = RecTF,
  TFTG.DB = TFTG[, c("source", "target")],
  TFTG.sign = TFTG,
  TFTG.DB.stMLnet = TFTG_stml,
  provenance = list(
    CellChatDB = paste0("jinworks/CellChat@", CELLCHAT_SHA, " data/CellChatDB.human.rda"),
    stMLnet = paste0("SunXQlab/stMLnet@", STMLNET_SHA),
    RecTF_rule = paste0("score > quantile 0.98 = ", signif(rt_cut, 4)),
    CollecTRI = paste0("Zenodo ", COLLECTRI_RECORD, " ", COLLECTRI_FILE, " md5 ", ct_md5),
    built = format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
saveRDS(priors, file.path(DERIVED_DIR, "06_priors.rds"))
log_msg("先验已保存：", file.path(DERIVED_DIR, "06_priors.rds"))

# =============================================================================
# Part 4: local verification of stMLnet's network-construction module
# =============================================================================
log_msg("==== 第四部分：stMLnet 模块验证 ====")
stml <- new.env()
sys.source(file.path(PRIOR_DIR, "stMLnet_create_multilayer_network.R"), envir = stml)
stml$rowMeans <- Matrix::rowMeans            # the original package imports these two functions from Matrix; when the file is loaded on its own they must be specified explicitly for sparse matrices to work
stml$rowSums <- Matrix::rowSums
check(is.function(stml$runMLnet) && is.function(stml$getCellPairMLnet), "模块载入，含 runMLnet 与 getCellPairMLnet")

# Build a small example with a known answer: take a receptor connected in all three prior layers (at least 10 downstream TFs),
# use as receiver targets the genes all of whose regulators are TFs downstream of that receptor (highly specific, so not diluted by enrichment of other TFs),
# and all prior genes as the expression background; the module should recover all ligand-receptor pairs of that receptor and its downstream TFs
DB <- list(LigRec.DB = dplyr::distinct(priors$LigRec.DB, source, target), RecTF.DB = RecTF, TFTG.DB = priors$TFTG.DB)
recs <- sort(intersect(DB$LigRec.DB$target, RecTF$source))
regs <- split(TFTG$source, TFTG$target)
R0 <- NA
for (r in recs) {
  tf_r <- intersect(RecTF$target[RecTF$source == r], TFTG$source)
  if (length(tf_r) < 10) next
  tg_r <- names(regs)[vapply(regs, function(x) all(x %in% tf_r), logical(1))]
  if (length(tg_r) >= 20) {
    R0 <- r
    tf0 <- tf_r
    tg0 <- tg_r
    break
  }
}
check(!is.na(R0), "找到可用于小例子的受体（下游 TF 不少于 10 个、专一靶基因不少于 20 个）")
lig0 <- unique(DB$LigRec.DB$source[DB$LigRec.DB$target == R0])
genes <- unique(c(DB$LigRec.DB$source, DB$LigRec.DB$target, RecTF$source, RecTF$target,
                  TFTG$source, TFTG$target, TFTG_stml$target))
toy <- Matrix::Matrix(1, length(genes), 20, dimnames = list(genes, paste0("s", 1:20)), sparse = TRUE)
anno <- data.frame(Barcode = colnames(toy), Cluster = rep(c("Sender", "Receiver"), each = 10))
toy_dir <- file.path(tempdir(), "stmlnet_toy")
res <- stml$runMLnet(ExprMat = toy, AnnoMat = anno, LigClus = "Sender", RecClus = "Receiver",
                     Normalize = FALSE, OutputDir = toy_dir, Databases = DB,
                     TGList = list(Receiver = tg0), LigList = list(Sender = lig0),
                     RecList = list(Receiver = R0))
net <- res$mlnets$Receiver[["Sender-Receiver"]]
log_msg("小例子：受体 ", R0, "，下游 TF ", length(tf0), " 个，专一靶基因 ", length(tg0), " 个，配体 ", length(lig0), " 个，表达背景 ", length(genes), " 个基因")
print(res$details$Receiver)
check(setequal(net$LigRec$source, lig0) && all(net$LigRec$target == R0), "模块恢复出该受体的全部配体-受体对")
check(nrow(net$RecTF) > 0 && all(net$RecTF$source == R0) && all(net$RecTF$target %in% tf0),
      "模块恢复出该受体下游的 TF（且都在预设集合内）")
unlink(toy_dir, recursive = TRUE)

log_msg("06 号脚本完成")
log_close()
