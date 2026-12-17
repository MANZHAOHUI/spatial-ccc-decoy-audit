# =============================================================================
# 08_analysis_input.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: gather all data needed for signal-activity calculation and knockoff inference into one compact analysis input file:
#       spot counts of the network genes (ligands, receptors, TFs, targets), total counts per spot, coordinates,
#       RCTD weights, layers, niches, donor and sample information, and the expression profiles of these genes in each snRNA cell type.
#       A development subset (8 sections, 2 per diagnostic group) is saved as well, for developing and
#       validating script 09 on real data rather than writing inference code without seeing the data.
# Input: Visium count cache, candidate lists and networks from 07; 02d spot metadata; 03 layers; 04 RCTD weights; 05 niches.
# Output: DATA_DIR/derived/08_analysis_input.rds (all primary-analysis spots);
#       DATA_DIR/derived/08_dev_subset.rds (development subset); log.
# Environment: Windows + RStudio (R 4.2 or later); requires Matrix. Run the whole script with the Source button.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
DERIVED_DIR <- file.path(DATA_DIR, "derived")

VIS_FILE    <- file.path(DERIVED_DIR, "07_visium_counts.rds")
CAND_FILE   <- file.path(DERIVED_DIR, "07_candidates.rds")
MLNET_FILE  <- file.path(DERIVED_DIR, "07_mlnet.rds")
PRIOR_FILE  <- file.path(DERIVED_DIR, "06_priors.rds")
SPOT_FILE   <- file.path(DERIVED_DIR, "02d_spot_metadata.rds")
LAYER_FILE  <- file.path(DERIVED_DIR, "03_spot_layers.rds")
WEIGHT_FILE <- file.path(DERIVED_DIR, "04_rctd_spot_weights.rds")
NICHE_FILE  <- file.path(DERIVED_DIR, "05_spot_niches.rds")
OUT_FILE    <- file.path(DERIVED_DIR, "08_analysis_input.rds")
DEV_FILE    <- file.path(DERIVED_DIR, "08_dev_subset.rds")

CELL_TYPES <- c("ASC", "EX", "INH", "MG", "ODC", "OPC", "VASC")
DX_LEVELS  <- c("Control", "earlyAD", "AD", "AD_DS")
N_DEV_PER_DX <- 2

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, DERIVED_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "08_input_%Y%m%d_%H%M%S.log"))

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
if (!requireNamespace("Matrix", quietly = TRUE)) {
  stop("未安装 Matrix")
}
suppressPackageStartupMessages(library(Matrix))
for (f in c(VIS_FILE, CAND_FILE, MLNET_FILE, PRIOR_FILE, SPOT_FILE, LAYER_FILE, WEIGHT_FILE, NICHE_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f)
  }
}

# =============================================================================
# Part 1: genes in the networks
# =============================================================================
log_msg("==== 第一部分：网络基因 ====")
ml <- readRDS(MLNET_FILE)
cand <- readRDS(CAND_FILE)
priors <- readRDS(PRIOR_FILE)
check(grepl("^ligand:", cand$rule), "候选清单为 07 修正版的规则（配体/受体/靶基因分设）")

net_genes <- function(nets) {
  unique(unlist(lapply(nets, function(rc) lapply(rc, function(n) {
    c(n$LigRec$source, n$LigRec$target, n$RecTF$source, n$RecTF$target, n$TFTar$source, n$TFTar$target)
  }))))
}
g_main <- net_genes(ml$main)
g_sens <- net_genes(ml$sens)
genes <- sort(unique(c(g_main, g_sens)))
log_msg("网络涉及的基因：主分析 ", length(g_main), " 个，敏感性分析 ", length(g_sens), " 个，合计 ", length(genes), " 个")

# network edge table (long format): sender type, receiver type, ligand, receptor, ligand-receptor class
edge_tab <- function(nets) {
  do.call(rbind, lapply(names(nets), function(rc) {
    do.call(rbind, lapply(names(nets[[rc]]), function(cp) {
      lr <- nets[[rc]][[cp]]$LigRec
      if (!nrow(lr)) return(NULL)
      data.frame(sender = sub("-.*", "", cp), receiver = rc, ligand = lr$source, receptor = lr$target,
                 stringsAsFactors = FALSE)
    }))
  }))
}
lr_class <- setNames(priors$LigRec.DB$class, paste(priors$LigRec.DB$source, priors$LigRec.DB$target))
edges_main <- edge_tab(ml$main)
edges_sens <- edge_tab(ml$sens)
edges_main$class <- unname(lr_class[paste(edges_main$ligand, edges_main$receptor)])
edges_sens$class <- unname(lr_class[paste(edges_sens$ligand, edges_sens$receptor)])
check(!anyNA(edges_main$class) && !anyNA(edges_sens$class), "每条配体-受体边都有核函数类别")
log_msg("主分析配体-受体边 ", nrow(edges_main), " 条，按类别：")
print(table(edges_main$class))
log_msg("按接收类型：")
print(table(edges_main$receiver))

# =============================================================================
# Part 2: spot data
# =============================================================================
log_msg("==== 第二部分：斑点数据 ====")
vc <- readRDS(VIS_FILE)
spot <- readRDS(SPOT_FILE)
layers <- readRDS(LAYER_FILE)
wts <- readRDS(WEIGHT_FILE)
niches <- readRDS(NICHE_FILE)
check(identical(rownames(spot), rownames(layers)) && identical(rownames(spot), rownames(wts)) &&
        identical(rownames(spot), niches$barcode), "02d、03、04、05 的条码顺序一致")
idx <- match(colnames(vc), rownames(spot))
check(!anyNA(idx), "Visium 计数中的斑点都能在 02d 中找到")
check(all(spot$in_primary[idx]) && all(wts$deconvolved[idx]) && !anyNA(niches$niche[idx]),
      "缓存中的斑点均为主分析、已解卷积、有龛位标签")

nUMI <- Matrix::colSums(vc)
n_diff <- sum(abs(nUMI - spot$nCount[idx]) >= 0.5)
log_msg("每斑点总计数与 02d 记录的 nCount 不一致的斑点：", n_diff, " 个（后续一律用计数矩阵的列和）")
missing_g <- setdiff(genes, rownames(vc))
check(length(missing_g) == 0, "网络基因都在 Visium 计数中")
counts <- vc[genes, ]
rm(vc)
invisible(gc())

meta <- data.frame(
  barcode = colnames(counts),
  Sample = spot$Sample[idx], donor_id = spot$donor_id[idx], Diagnosis = droplevels(spot$Diagnosis[idx]),
  Age = spot$Age[idx], Sex = spot$Sex[idx], PMI = spot$PMI[idx], RIN = spot$RIN[idx],
  block = spot$block[idx], seqbatch = spot$seqbatch[idx],
  x_um = spot$x_um[idx], y_um = spot$y_um[idx], row_local = spot$row_local[idx], col_local = spot$col_local[idx],
  nUMI = as.numeric(nUMI), layer = layers$layer_coarse[idx], is_gm = layers$is_gm[idx],
  niche = niches$niche[idx], stringsAsFactors = FALSE)
W <- as.matrix(wts[idx, CELL_TYPES])
rownames(W) <- meta$barcode
check(all(abs(rowSums(W) - 1) < 1e-6), "每斑点 RCTD 权重之和为 1")
log_msg("斑点 ", format(nrow(meta), big.mark = ","), " 个；样本 ", length(unique(meta$Sample)), " 个")
log_msg("各诊断组的样本数：")
print(colSums(table(meta$Sample, meta$Diagnosis) > 0))
log_msg("各诊断组的斑点数：")
print(table(meta$Diagnosis))

# expression profiles (CPM) of these genes in each snRNA cell type, used to apportion spot-level ligand and receptor expression to cell types
mu <- cand$cpm[intersect(genes, rownames(cand$cpm)), CELL_TYPES]
log_msg("有 snRNA 表达谱的网络基因：", nrow(mu), " / ", length(genes))

input <- list(counts = counts, meta = meta, W = W, mu = mu,
              edges_main = edges_main, edges_sens = edges_sens,
              networks = list(main = ml$main, sens = ml$sens),
              lists = cand[c("LigList", "RecList", "TGList")], rule = cand$rule)
saveRDS(input, OUT_FILE)
log_msg("分析输入已保存：", OUT_FILE, "（", round(file.size(OUT_FILE) / 1024^2, 1), " MB）")

# =============================================================================
# Part 3: development subset
# =============================================================================
log_msg("==== 第三部分：开发用子集 ====")
smp <- unique(meta[, c("Sample", "Diagnosis")])
smp$n <- as.integer(table(meta$Sample)[smp$Sample])
dev_samples <- unlist(lapply(DX_LEVELS, function(dx) {
  s <- smp[smp$Diagnosis == dx, ]
  s <- s[order(-s$n, s$Sample), ]
  head(s$Sample, N_DEV_PER_DX)
}))
log_msg("开发用切片：", paste(dev_samples, collapse = ", "))
keep <- meta$Sample %in% dev_samples
dev <- input
dev$counts <- counts[, keep]
dev$meta <- meta[keep, ]
dev$W <- W[keep, ]
check(identical(colnames(dev$counts), dev$meta$barcode) && identical(rownames(dev$W), dev$meta$barcode),
      "开发子集的计数、元数据、权重斑点顺序一致")
saveRDS(dev, DEV_FILE)
log_msg("开发用子集：", format(sum(keep), big.mark = ","), " 个斑点；已保存 ", DEV_FILE, "（",
        round(file.size(DEV_FILE) / 1024^2, 1), " MB）")

log_msg("08 号脚本完成")
log_close()
