# =============================================================================
# 07_candidates_network.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: (1) determine candidate ligands, receptors and target genes of each cell type from snRNA;
#       (2) build, with stMLnet's network-construction module, the multilayer signalling network of each 'sender cell type -> receiver cell type' pair
#           (ligand-receptor-TF-target). The primary analysis uses stMLnet's own TF-target library; CollecTRI is used as a sensitivity analysis.
# Why the candidate lists are determined from snRNA:
#   (a) cell-type attribution: whether a ligand, receptor or target belongs to a cell type depends on whether that type expresses it at the
#       single-cell level, which spot data cannot answer.
#   (b) no double use of data: the 'ligand-receptor -> target' relations to be tested are fixed by another dataset (snRNA) before the
#       spatial covariation in Visium is examined, so the knockoff test in script 09 is free of selection bias.
# The rules correspond one to one to stMLnet's defaults, only evaluated on snRNA ('other types' is the mean CPM of the other 6 types,
#   so each cell type has equal weight regardless of its number of nuclei):
#   ligand (sender type): detected in >= 10% and CPM not below the mean of the other types (stMLnet's log2FC >= 0);
#   receptor (receiver type): detected in >= 10% (stMLnet's 'highly expressed receptors');
#   target (receiver type): detected in >= 10% and CPM at least twice the mean of the other types (stMLnet's log2FC >= 1;
#     up-regulated direction only, because spot expression of down-regulated genes comes mainly from other cells and cannot be attributed).
#   10% detection matches CellChat's default expression threshold.
# Why the primary analysis uses stMLnet's own TF-target library: CollecTRI covers neuronal programmes poorly. For excitatory neurons,
#   their targets enrich only 29 TFs in CollecTRI, of which only 5 are in the receptor-TF priors; no receptor passes
#   stMLnet's receptor-TF enrichment test and neurons would vanish from the network altogether; stMLnet's own library (integrated from several sources) enriches 129
#   TFs. CollecTRI is manually curated and precise, and is kept as a sensitivity analysis.
# Input: the snRNA reference from 04 (frontal nuclei, samples with anomalous sex signals excluded, at most 10,000 per type);
#       Visium object; 02d spot metadata; 05 niche labels; 06 priors and stMLnet module.
# Output: DATA_DIR/derived/07_candidates.rds, 07_visium_counts.rds, 07_mlnet.rds;
#       summary tables under PROJ_DIR/results/07_network/; log.
# Environment: Windows + RStudio (R 4.2 or later); requires SeuratObject, Matrix, dplyr and tibble.
#   Run the whole script with the Source button.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "07_network")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
PRIOR_DIR <- file.path(DATA_DIR, "reference", "priors")
MLNET_WORK <- file.path(DERIVED_DIR, "07_mlnet_work")

VISIUM_FILE <- file.path(DATA_DIR, "GSE233208_Human_visium_ADDS_seurat_processed.rds.gz")
REF_FILE    <- file.path(DERIVED_DIR, "04_rctd_reference.rds")
SPOT_FILE   <- file.path(DERIVED_DIR, "02d_spot_metadata.rds")
NICHE_FILE  <- file.path(DERIVED_DIR, "05_spot_niches.rds")
PRIOR_FILE  <- file.path(DERIVED_DIR, "06_priors.rds")
MODULE_FILE <- file.path(PRIOR_DIR, "stMLnet_create_multilayer_network.R")
VIS_CACHE   <- file.path(DERIVED_DIR, "07_visium_counts.rds")

CELL_TYPES <- c("ASC", "EX", "INH", "MG", "ODC", "OPC", "VASC")
MIN_PCT     <- 0.10   # minimum detection fraction within the cell type
LIG_FOLD    <- 1      # ligand: minimum CPM fold over the mean of the other types (log2FC >= 0)
TG_FOLD     <- 2      # target: minimum CPM fold over the mean of the other types (log2FC >= 1)
# positive controls (Miyoshi et al. Nat Genet 2024: ANGPTL4 astrocyte -> upper-layer neurons increased; Nectin signalling decreased)
CONTROL_GENES <- c("ANGPTL4", "CDH11", "SDC1", "SDC2", "SDC3", "SDC4", "NECTIN1", "NECTIN2", "NECTIN3")

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, OUT_DIR, DERIVED_DIR, MLNET_WORK)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "07_network_%Y%m%d_%H%M%S.log"))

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

for (p in c("Matrix", "dplyr", "tibble", "SeuratObject")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("未安装 ", p, "（06 号脚本应已装好 Matrix、dplyr、tibble；SeuratObject 在 02c 中已用过）")
  }
}
suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(tibble)
})
check(all(c("package:Matrix", "package:dplyr", "package:tibble") %in% search()),
      "Matrix、dplyr、tibble 已载入（stMLnet 模块依赖它们）")
for (f in c(REF_FILE, SPOT_FILE, NICHE_FILE, PRIOR_FILE, MODULE_FILE, VISIUM_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f)
  }
}

# =============================================================================
# Part 1: detection fraction and expression of each snRNA cell type
# =============================================================================
log_msg("==== 第一部分：snRNA 表达统计 ====")
ref <- readRDS(REF_FILE)
sn_counts <- ref@counts
sn_types <- ref@cell_types[colnames(sn_counts)]
sn_numi <- ref@nUMI[colnames(sn_counts)]
rm(ref)
invisible(gc())
check(!anyNA(sn_types) && setequal(levels(sn_types), CELL_TYPES), "snRNA 参考的细胞类型为预设的 7 类")
log_msg("snRNA 参考：", nrow(sn_counts), " 个基因 x ", ncol(sn_counts), " 个细胞核；各类细胞核数：")
print(table(sn_types))

pct <- sapply(CELL_TYPES, function(k) {
  Matrix::rowMeans(sn_counts[, sn_types == k, drop = FALSE] > 0)
})
cpm <- sapply(CELL_TYPES, function(k) {
  Matrix::rowSums(sn_counts[, sn_types == k, drop = FALSE]) / sum(sn_numi[sn_types == k]) * 1e6
})
rownames(pct) <- rownames(cpm) <- rownames(sn_counts)
rm(sn_counts)
invisible(gc())

# for each cell type: its CPM as a fold of the mean CPM of the other 6 types
fold <- sapply(CELL_TYPES, function(k) {
  cpm[, k] / pmax(rowMeans(cpm[, setdiff(CELL_TYPES, k), drop = FALSE]), 1e-12)
})
expressed <- pct >= MIN_PCT
is_lig <- expressed & fold >= LIG_FOLD
is_rec <- expressed
is_tg  <- expressed & fold >= TG_FOLD
log_msg("snRNA 中满足规则的基因数（全部基因，尚未与先验和 Visium 取交集）：")
print(rbind(检出 = colSums(expressed), 配体规则 = colSums(is_lig), 靶基因规则 = colSums(is_tg)))

ctrl <- intersect(CONTROL_GENES, rownames(cpm))
log_msg("阳性对照相关基因在各类细胞中的检出比例（%）与 CPM：")
print(round(100 * pct[ctrl, , drop = FALSE], 1))
print(round(cpm[ctrl, , drop = FALSE], 1))

# =============================================================================
# Part 2: Visium counts (read once, result cached)
# =============================================================================
log_msg("==== 第二部分：Visium 计数 ====")
spot <- readRDS(SPOT_FILE)
niches <- readRDS(NICHE_FILE)
check(identical(rownames(spot), niches$barcode), "02d 斑点元数据与 05 龛位标签条码顺序一致")
use <- spot$in_primary & !is.na(niches$niche)
log_msg("主分析且有龛位标签的斑点：", format(sum(use), big.mark = ","), " 个，来自 ",
        length(unique(spot$Sample[use])), " 个样本")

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

vis_ok <- FALSE
if (file.exists(VIS_CACHE)) {
  vc <- readRDS(VIS_CACHE)
  vis_ok <- identical(colnames(vc), rownames(spot)[use])
  if (!vis_ok) {
    log_msg("缓存的 Visium 计数与本次斑点集合不一致，重新读取")
  }
}
if (!vis_ok) {
  log_msg("读入 Visium 对象（约需数分钟）")
  vis <- read_rds_gz(VISIUM_FILE)
  vall <- get_counts(vis, "Spatial")
  rm(vis)
  invisible(gc())
  check(identical(colnames(vall), rownames(spot)), "Visium 计数与 02d 斑点元数据条码顺序一致")
  vc <- vall[, use]
  rm(vall)
  invisible(gc())
  saveRDS(vc, VIS_CACHE)
  log_msg("已缓存：", VIS_CACHE)
} else {
  log_msg("读入缓存的 Visium 计数：", VIS_CACHE)
}
check(inherits(vc, "dgCMatrix"), "Visium 计数为稀疏矩阵")
log_msg("Visium 计数：", nrow(vc), " 个基因 x ", format(ncol(vc), big.mark = ","), " 个斑点")
n_us <- sum(grepl("_", rownames(vc)))
log_msg("基因名含下划线的基因（stMLnet 模块会拆错，不进入网络）：", n_us, " 个")
detected <- rownames(vc)[Matrix::rowSums(vc) > 0 & !grepl("_", rownames(vc))]
log_msg("Visium 中检出的基因：", length(detected), " 个")

# =============================================================================
# Part 3: candidate lists
# =============================================================================
log_msg("==== 第三部分：候选清单 ====")
priors <- readRDS(PRIOR_FILE)
LR <- priors$LigRec.DB
genes_ok <- intersect(rownames(pct), detected)
pick <- function(M) {
  out <- lapply(CELL_TYPES, function(k) genes_ok[M[genes_ok, k]])
  names(out) <- CELL_TYPES
  out
}
LigList <- lapply(pick(is_lig), function(g) intersect(g, LR$source))
RecList <- lapply(pick(is_rec), function(g) intersect(g, LR$target))
TGList  <- pick(is_tg)
cand_tab <- data.frame(type = CELL_TYPES,
                       ligands = lengths(LigList),
                       receptors = lengths(RecList),
                       target_genes = lengths(TGList))
print(cand_tab, row.names = FALSE)
write.csv(cand_tab, file.path(OUT_DIR, "07_candidate_counts.csv"), row.names = FALSE)

# positive controls: ANGPTL4 and its receptors, the Nectin family
ctrl_pairs <- LR[LR$source %in% c("ANGPTL4", "NECTIN1", "NECTIN2", "NECTIN3"), c("source", "target", "class")]
ctrl_pairs$lig_type <- vapply(ctrl_pairs$source, function(g) {
  k <- CELL_TYPES[vapply(LigList, function(x) g %in% x, logical(1))]
  if (length(k)) paste(k, collapse = "/") else "无"
}, character(1))
ctrl_pairs$rec_type <- vapply(ctrl_pairs$target, function(g) {
  k <- CELL_TYPES[vapply(RecList, function(x) g %in% x, logical(1))]
  if (length(k)) paste(k, collapse = "/") else "无"
}, character(1))
log_msg("阳性对照配对中，配体、受体分别满足规则的细胞类型（\"无\" 表示没有）：")
print(ctrl_pairs, row.names = FALSE)
write.csv(ctrl_pairs, file.path(OUT_DIR, "07_positive_control_pairs.csv"), row.names = FALSE)

saveRDS(list(pct = pct, cpm = cpm, fold = fold,
             LigList = LigList, RecList = RecList, TGList = TGList,
             rule = paste0("ligand: pct>=", MIN_PCT, " & fold>=", LIG_FOLD, "; receptor: pct>=", MIN_PCT,
                           "; target: pct>=", MIN_PCT, " & fold>=", TG_FOLD, "; fold = CPM / mean CPM of other 6 types")),
        file.path(DERIVED_DIR, "07_candidates.rds"))

# =============================================================================
# Part 4: stMLnet multilayer networks
# =============================================================================
log_msg("==== 第四部分：多层网络 ====")
stml <- new.env()
sys.source(MODULE_FILE, envir = stml)
stml$rowMeans <- Matrix::rowMeans
stml$rowSums <- Matrix::rowSums

anno <- data.frame(Barcode = colnames(vc), Cluster = niches$niche[match(colnames(vc), niches$barcode)])
check(!anyNA(anno$Cluster) && setequal(unique(anno$Cluster), CELL_TYPES), "每个斑点都有 7 类之一的龛位标签")

# the candidate lists are already given by snRNA, so runMLnet performs no differential analysis: spot labels serve only as cell-type names,
# and the expression matrix is used only to define 'genes detected in Visium' (the background of the TF-target enrichment test)
expr_bg <- vc[detected, ]

run_one <- function(tftg, tag) {
  DB <- list(LigRec.DB = dplyr::distinct(LR, source, target), RecTF.DB = priors$RecTF.DB, TFTG.DB = tftg)
  out_dir <- file.path(MLNET_WORK, tag)
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  log_msg("---- 先验：", tag)
  t0 <- Sys.time()
  res <- stml$runMLnet(ExprMat = expr_bg, AnnoMat = anno, LigClus = CELL_TYPES, RecClus = CELL_TYPES,
                       Normalize = FALSE, OutputDir = out_dir, Databases = DB,
                       TGList = TGList, LigList = LigList, RecList = RecList)
  log_msg("  用时 ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
  res
}
ml_main <- run_one(priors$TFTG.DB.stMLnet, "stMLnet_TFTG")
ml_sens <- run_one(priors$TFTG.DB, "CollecTRI")

# summary: numbers of ligand-receptor pairs, TFs and targets for each sender niche -> receiver niche pair
summarise_ml <- function(ml, tag) {
  do.call(rbind, lapply(names(ml$mlnets), function(rc) {
    do.call(rbind, lapply(names(ml$mlnets[[rc]]), function(cp) {
      n <- ml$mlnets[[rc]][[cp]]
      data.frame(prior = tag, pair = cp, sender = sub("-.*", "", cp), receiver = rc,
                 LR = nrow(n$LigRec), receptors = length(unique(n$LigRec$target)),
                 TF = length(unique(n$RecTF$target)), TG = length(unique(n$TFTar$target)))
    }))
  }))
}
sm <- rbind(summarise_ml(ml_main, "stMLnet_TFTG"), summarise_ml(ml_sens, "CollecTRI"))
check(nrow(sm) == 2 * length(CELL_TYPES) * (length(CELL_TYPES) - 1), "两套先验各 42 对发送→接收细胞类型都有结果")
log_msg("各对细胞类型的网络规模（主分析：stMLnet 自带 TF-靶基因库）：")
print(sm[sm$prior == "stMLnet_TFTG", -1], row.names = FALSE)
log_msg("各对细胞类型的网络规模（敏感性分析：CollecTRI）：")
print(sm[sm$prior == "CollecTRI", -1], row.names = FALSE)
log_msg("有网络的细胞类型对：主分析 ", sum(sm$LR[sm$prior == "stMLnet_TFTG"] > 0), " 对、配体-受体边 ",
        sum(sm$LR[sm$prior == "stMLnet_TFTG"]), " 条；敏感性分析 ", sum(sm$LR[sm$prior == "CollecTRI"] > 0),
        " 对、", sum(sm$LR[sm$prior == "CollecTRI"]), " 条")
write.csv(sm, file.path(OUT_DIR, "07_network_size.csv"), row.names = FALSE)

# internal consistency of the network: ligands, receptors and targets must all come from the candidate lists of the corresponding cell types
consistent <- all(vapply(names(ml_main$mlnets), function(rc) {
  all(vapply(names(ml_main$mlnets[[rc]]), function(cp) {
    n <- ml_main$mlnets[[rc]][[cp]]
    s <- sub("-.*", "", cp)
    if (nrow(n$LigRec) == 0) return(TRUE)
    all(n$LigRec$source %in% LigList[[s]]) && all(n$LigRec$target %in% RecList[[rc]]) &&
      all(n$TFTar$target %in% TGList[[rc]])
  }, logical(1)))
}, logical(1)))
check(consistent, "主分析网络中的配体、受体、靶基因均来自对应细胞类型的候选清单")

# whether the positive controls enter the network
for (nm in c("ANGPTL4", "NECTIN1", "NECTIN2", "NECTIN3")) {
  hits <- unlist(lapply(names(ml_main$mlnets), function(rc) {
    unlist(lapply(names(ml_main$mlnets[[rc]]), function(cp) {
      lr <- ml_main$mlnets[[rc]][[cp]]$LigRec
      if (nrow(lr) && nm %in% lr$source) paste0(cp, "：", paste(lr$target[lr$source == nm], collapse = "/")) else NULL
    }))
  }))
  log_msg("阳性对照 ", nm, " 进入主分析网络的细胞类型对：", if (length(hits)) paste(hits, collapse = "；") else "无")
}

saveRDS(list(main = ml_main$mlnets, sens = ml_sens$mlnets, details_main = ml_main$details,
             details_sens = ml_sens$details, size = sm),
        file.path(DERIVED_DIR, "07_mlnet.rds"))
log_msg("网络已保存：", file.path(DERIVED_DIR, "07_mlnet.rds"))
log_msg("07 号脚本完成")
log_close()
