# =============================================================================
# 17_cellchat_decoy_audit.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: is the problem specific to stMLnet? Using CellChat v2 (jinworks/CellChat, the same commit 75253cd as script 06;
#       spatial mode, parameters as in the official tutorial), infer ligand-receptor communication between cell types in the AD Visium data, with the same decoy pairs as
#       scripts 10, 12, 13 and 14 added to its ligand-receptor database, and test whether CellChat's communication probabilities and permutation p values distinguish
#       real pairs from decoys (receptor-swapped, ligand-swapped, expression-matched gene pairs; homophilic decoys for homophilic pairs).
# Design:
#   one CellChat object per section (the tutorial approach): input log-normalised expression (log1p CP10k, as in the other scripts of this study),
#   groups = niche labels (7 types, as in the stMLnet analysis), coordinates in µm (ratio = 1), tol = 65/2 µm (tutorial: half the theoretical spot
#   size of 65 µm); computeCommunProb(type = "truncatedMean", trim = 0.1, distance.use = TRUE,
#   interaction.range = 250, scale.distance = 0.01, contact.dependent = TRUE, contact.range = 100, nboot = 100),
#   filterCommunication(min.cells = 10), as in the tutorial.
#   Database: complex / cofactor / geneInfo of CellChatDB.human kept as is; the interaction table is replaced by this study's
#   180 real pairs + 6 decoys each (1,260 in all), with single-gene ligands and receptors (real pairs use CellChatDB gene-level pairs,
#   treated the same as decoys); annotation is the real pair's class (Secreted Signaling / ECM-Receptor / Cell-Cell Contact),
#   and decoys inherit the class of their real pair.
#   So that all 1,260 pairs are tested, identifyOverExpressedInteractions uses all signalling genes as features
#   (the tutorial default first filters by differential expression between groups; that filter keeps or drops pairs by expression characteristics, which conflicts with the real-versus-decoy comparison).
# Tests: for each real pair and its decoys, compare CellChat's communication probability (prob) and p value on the same sender -> receiver type pair:
#   (1) fraction significant (p < 0.05 and prob > 0), real vs each decoy type; (2) mean prob of real pairs vs decoys with cell-type pairs as independent units
#   (sign test); (3) fraction of real pairs ranking first by prob among 'itself + 6 decoys' (expected 1/7).
# Input: Visium counts from 07, analysis input from 08 (niches, coordinates), decoys from 09/09b, CellChatDB.human.rda downloaded by 06.
# Output: DATA_DIR/derived/17_cellchat/ (per-section result caches); DATA_DIR/derived/17_cellchat.rds;
#       result tables under PROJ_DIR/results/17_cellchat/; log.
# Environment: Windows + RStudio. Requires CellChat (GitHub) and its dependencies (ComplexHeatmap and BiocNeighbors from Bioconductor,
#   presto from GitHub), installed automatically by the script; first installation about 10-30 minutes. All 37 sections take about 2-4 hours; a rerun after interruption skips
#   completed sections. Run the whole script with the Source button.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "17_cellchat")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
WORK_DIR <- file.path(DERIVED_DIR, "17_cellchat")
CCDB_FILE <- file.path(DATA_DIR, "reference", "priors", "CellChatDB.human.rda")
CCDB_MD5  <- "0f6fc169c66a9c9da14cc64c54274a23"
CELLCHAT_SHA <- "75253cd0c9e68410e6e721a6d3a0419a1d7e358f"

VIS_FILE   <- file.path(DERIVED_DIR, "07_visium_counts.rds")
INPUT_FILE <- file.path(DERIVED_DIR, "08_analysis_input.rds")
DECOY_FILE <- file.path(DERIVED_DIR, "09_decoy_scores.rds")
HOMO_FILE  <- file.path(DERIVED_DIR, "09b_homophilic.rds")
OUT_FILE   <- file.path(DERIVED_DIR, "17_cellchat.rds")

N_EACH       <- 2          # decoys per type: 2 each of receptor-swapped, ligand-swapped and expression-matched
N_DECOY_EACH <- 3 * N_EACH # decoys per real pair
SPOT_SIZE    <- 65         # CellChat tutorial: theoretical Visium spot size (µm), tol = SPOT_SIZE / 2
INTERACTION_RANGE <- 250   # tutorial default (µm)
SCALE_DISTANCE <- 0.01     # tutorial default
CONTACT_RANGE <- 100       # tutorial: Visium spot centre spacing
NBOOT        <- 100        # CellChat default number of permutations
MIN_CELLS    <- 10         # filterCommunication default
SEED         <- 20260914

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, OUT_DIR, DERIVED_DIR, WORK_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "17_cellchat_%Y%m%d_%H%M%S.log"))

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
install_quietly <- function(pkgs) {
  in_renv <- nzchar(Sys.getenv("RENV_PROJECT")) && requireNamespace("renv", quietly = TRUE)
  if (in_renv) {
    args <- list(packages = pkgs)
    if ("prompt" %in% names(formals(renv::install))) {
      args$prompt <- FALSE
    }
    do.call(renv::install, args)
  } else {
    install.packages(pkgs)
  }
}
if (!requireNamespace("Matrix", quietly = TRUE)) stop("缺少 Matrix")
if (!requireNamespace("BiocManager", quietly = TRUE)) install_quietly("BiocManager")
for (p in c("ComplexHeatmap", "BiocNeighbors")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    log_msg("安装 Bioconductor 包 ", p)
    install_quietly(paste0("bioc::", p))
  }
}
if (!requireNamespace("presto", quietly = TRUE)) {
  log_msg("安装 presto（GitHub immunogenomics/presto）")
  install_quietly("immunogenomics/presto")
}
if (!requireNamespace("CellChat", quietly = TRUE)) {
  log_msg("安装 CellChat（GitHub jinworks/CellChat@", substr(CELLCHAT_SHA, 1, 7), "）")
  install_quietly(paste0("jinworks/CellChat@", CELLCHAT_SHA))
}
for (p in c("Matrix", "ComplexHeatmap", "BiocNeighbors", "presto", "CellChat")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("未能安装 ", p, "，请把日志发回")
  log_msg("  ", p, " ", as.character(packageVersion(p)))
}
cc_desc <- utils::packageDescription("CellChat")
cc_sha <- if (!is.null(cc_desc$RemoteSha)) cc_desc$RemoteSha else NA_character_
log_msg("CellChat 安装来源提交：", ifelse(is.na(cc_sha), "（未记录）", cc_sha))
if (!is.na(cc_sha) && cc_sha != CELLCHAT_SHA) {
  stop("已安装的 CellChat 提交（", cc_sha, "）与本研究固定的提交（", CELLCHAT_SHA, "）不同；请先卸载后重跑本脚本")
}
suppressPackageStartupMessages({
  library(Matrix)
  library(CellChat)
})
for (f in c(VIS_FILE, INPUT_FILE, DECOY_FILE, HOMO_FILE, CCDB_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入：", f, "（需先运行 06、07、08、09、09b）")
  }
}
SETTINGS <- paste0("cellchat=", substr(CELLCHAT_SHA, 1, 7), ";range=", INTERACTION_RANGE, ";scale=", SCALE_DISTANCE, ";contact=", CONTACT_RANGE,
                   ";nboot=", NBOOT, ";ndecoy=", N_DECOY_EACH)

# =============================================================================
# Part 1: data and decoys
# =============================================================================
log_msg("==== 第一部分：数据与诱饵 ====")
inp <- readRDS(INPUT_FILE)
m <- inp$meta
nets <- inp$networks$main
rm(inp)
invisible(gc())
dec <- readRDS(DECOY_FILE)
homo <- readRDS(HOMO_FILE)
E <- dec$edges
check(identical(homo$edges_homophilic$edge, E$edge[E$ligand == E$receptor]), "09b 的同亲性边与 09 一致")

decoy_for <- function(i) {
  if (E$ligand[i] == E$receptor[i]) {
    d <- homo$decoys_homophilic[[match(E$edge[i], homo$edges_homophilic$edge)]]
    out <- d[seq_len(N_DECOY_EACH), c("lig", "rec")]
    out$dtype <- "homophilic"
    return(out)
  }
  d <- dec$decoys[[i]]
  nc <- d[d$type == "noncognate", ]
  rs <- head(nc[nc$lig == E$ligand[i], c("lig", "rec")], N_EACH)                                  # receptor-swapped
  ls_ <- head(nc[nc$rec == E$receptor[i] & nc$lig != E$ligand[i], c("lig", "rec")], N_EACH)     # ligand-swapped
  mt <- head(d[d$type == "matched", c("lig", "rec")], N_DECOY_EACH - nrow(rs) - nrow(ls_))       # fill in with matched pairs when short
  rbind(cbind(rs, dtype = rep("swap_receptor", nrow(rs))), cbind(ls_, dtype = rep("swap_ligand", nrow(ls_))),
        cbind(mt, dtype = rep("matched", nrow(mt))))
}
dlist <- lapply(seq_len(nrow(E)), decoy_for)
check(all(vapply(dlist, nrow, integer(1)) == N_DECOY_EACH), paste0("每条真实配对有 ", N_DECOY_EACH, " 个诱饵"))

vc <- readRDS(VIS_FILE)
check(identical(colnames(vc), m$barcode), "Visium 计数与分析输入的斑点顺序一致")
need <- unique(c(E$ligand, E$receptor, unlist(lapply(dlist, function(d) c(d$lig, d$rec)))))
check(all(need %in% rownames(vc)), "全部配体、受体与诱饵基因都在 Visium 计数矩阵中")
Xg <- vc[need, ]                                   # genes x spots (CellChat's input orientation)
rm(vc)
invisible(gc())
Xg <- Xg %*% Diagonal(x = 1e4 / m$nUMI)
Xg@x <- log1p(Xg@x)
colnames(Xg) <- m$barcode
check(all(is.finite(Xg@x)), "表达矩阵无非有限值")
log_msg("表达矩阵（log1p CP10k）：", nrow(Xg), " 个基因 x ", format(ncol(Xg), big.mark = ","), " 个斑点")
sec <- m$Sample
niche <- m$niche
secs <- unique(sec)


# =============================================================================
# Part 2: ligand-receptor database with decoys
# =============================================================================
log_msg("==== 第二部分：数据库 ====")
check(unname(tools::md5sum(CCDB_FILE)) == CCDB_MD5, "CellChatDB.human.rda 的 MD5 与 06 号脚本核验值一致")
env <- new.env()
load(CCDB_FILE, envir = env)
db0 <- env$CellChatDB.human
rm(env)
ANNOT <- c(secreted = "Secreted Signaling", ecm = "ECM-Receptor", contact = "Cell-Cell Contact")
check(all(E$class %in% names(ANNOT)), "信号边的类别都能对应到 CellChatDB 的 annotation")
ft <- do.call(rbind, lapply(seq_len(nrow(E)), function(i) {
  pr <- rbind(data.frame(lig = E$ligand[i], rec = E$receptor[i], dtype = "real"),
              data.frame(lig = dlist[[i]]$lig, rec = dlist[[i]]$rec, dtype = dlist[[i]]$dtype))
  pr$edge <- E$edge[i]
  pr$set <- seq_len(nrow(pr)) - 1L
  pr$sender <- E$sender[i]
  pr$receiver <- E$receiver[i]
  pr$annotation <- ANNOT[E$class[i]]
  pr
}))
ft$interaction_name <- paste0(ft$lig, "_", ft$rec, "__", gsub("[|]", ".", ft$edge), "__set", ft$set)
check(!anyDuplicated(ft$interaction_name), "数据库中的配对名唯一")
not_official <- setdiff(unique(c(ft$lig, ft$rec)), db0$geneInfo$Symbol)
log_msg("不在 CellChatDB geneInfo 中的基因：", length(not_official),
        if (length(not_official)) paste0("（", paste(head(not_official, 10), collapse = ", "), if (length(not_official) > 10) "…" else "", "）") else "")
# CellChat takes expression only for genes in geneInfo (subsetData -> extractGene), and pairs not in the table are silently dropped;
# so that all decoys are tested, their gene symbols are added to geneInfo (the table is only a symbol lookup and is not used in computation)
geneInfo <- as.data.frame(db0$geneInfo)
if (length(not_official)) {
  add <- geneInfo[rep(1, length(not_official)), ]
  add[] <- NA
  add$Symbol <- not_official
  geneInfo <- rbind(geneInfo, add)
}
inter <- data.frame(interaction_name = ft$interaction_name, pathway_name = paste0("AUDIT_", ft$dtype), ligand = ft$lig, receptor = ft$rec,
                    agonist = "", antagonist = "", co_A_receptor = "", co_I_receptor = "", annotation = ft$annotation,
                    interaction_name_2 = paste(ft$lig, "-", ft$rec), evidence = "this study", is_neurotransmitter = FALSE,
                    version = "audit", stringsAsFactors = FALSE)
rownames(inter) <- inter$interaction_name
DB <- list(interaction = inter, complex = db0$complex, cofactor = db0$cofactor, geneInfo = geneInfo)
log_msg("审计数据库：", nrow(inter), " 条配对（真实 ", sum(ft$dtype == "real"), "，诱饵 ", sum(ft$dtype != "real"), "）；类别：",
        paste(names(table(inter$annotation)), table(inter$annotation), sep = " ", collapse = "，"))

# =============================================================================
# Part 3: run CellChat per section (tutorial pipeline)
# =============================================================================
log_msg("==== 第三部分：逐切片运行 CellChat ====")
secs <- unique(m$Sample)
spatial.factors <- data.frame(ratio = 1, tol = SPOT_SIZE / 2)
author_out <- function(expr, tag) {
  f <- file.path(WORK_DIR, paste0("cellchat_output_", tag, ".txt"))
  zz <- file(f, open = "wt", encoding = "UTF-8")
  n0 <- sink.number()
  sink(zz)
  sink(zz, type = "message")
  on.exit({
    sink(type = "message")
    if (sink.number() > n0) sink()
    close(zz)
  })
  force(expr)
}
future::plan("sequential")
res_all <- list()
for (s in secs) {
  f <- file.path(WORK_DIR, paste0("17_", s, ".rds"))
  if (file.exists(f) && identical(readRDS(f)$settings, SETTINGS)) {
    res_all[[s]] <- readRDS(f)$net
    log_msg("  ", s, " 已完成，跳过")
    next
  }
  t0 <- Sys.time()
  js <- which(m$Sample == s)
  dat <- Xg[, js, drop = FALSE]
  meta <- data.frame(labels = as.character(m$niche[js]), samples = s, row.names = m$barcode[js])
  coords <- data.frame(x = m$x_um[js], y = m$y_um[js], row.names = m$barcode[js])
  net <- author_out({
    cc <- createCellChat(object = dat, meta = meta, group.by = "labels", datatype = "spatial", coordinates = coords,
                         spatial.factors = spatial.factors)
    cc@DB <- DB
    cc <- subsetData(cc)
    cc <- identifyOverExpressedGenes(cc)
    cc <- identifyOverExpressedInteractions(cc, features = rownames(cc@data.signaling))   # test all 1,260 pairs
    cc <- computeCommunProb(cc, type = "truncatedMean", trim = 0.1, distance.use = TRUE, interaction.range = INTERACTION_RANGE,
                            scale.distance = SCALE_DISTANCE, contact.dependent = TRUE, contact.range = CONTACT_RANGE, nboot = NBOOT)
    cc <- filterCommunication(cc, min.cells = MIN_CELLS)
    # take values directly from the probability and p-value arrays (subsetCommunication drops pairs with prob = 0, which would bias missingness)
    pr <- cc@net$prob
    pv <- cc@net$pval
    grp <- dimnames(pr)[[1]]
    keep_i <- ft$interaction_name %in% dimnames(pr)[[3]] & ft$sender %in% grp & ft$receiver %in% grp
    idx <- ft[keep_i, ]
    data.frame(sample = s, interaction_name = idx$interaction_name,
               prob = pr[cbind(match(idx$sender, grp), match(idx$receiver, grp), match(idx$interaction_name, dimnames(pr)[[3]]))],
               pval = pv[cbind(match(idx$sender, grp), match(idx$receiver, grp), match(idx$interaction_name, dimnames(pv)[[3]]))],
               n_pairs_tested = dim(pr)[3], stringsAsFactors = FALSE)
  }, s)
  check(nrow(net) > 0, paste0(s, "：CellChat 返回了通讯结果"))
  saveRDS(list(net = net, settings = SETTINGS), f)
  res_all[[s]] <- net
  log_msg("  ", s, "：", length(js), " 个斑点，", nrow(net), " 条（所属类型对 × 配对）结果，用时 ",
          round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
}
net <- do.call(rbind, res_all)
net <- merge(net, ft[, c("interaction_name", "edge", "set", "dtype", "sender", "receiver")], by = "interaction_name")
check(nrow(net) > 0, "有落在所属类型对上的结果")
log_msg("所属类型对上的结果：", nrow(net), " 行（切片 × 配对）；CellChat 实际检验的配对数每切片 ", paste(unique(net$n_pairs_tested), collapse = "/"),
        "；覆盖真实配对 ", length(unique(net$edge[net$dtype == "real"])), " / ", nrow(E), " 条；prob = 0 的比例 ", round(mean(net$prob == 0), 3))

# =============================================================================
# Part 4: summary
# =============================================================================
log_msg("==== 第四部分：汇总 ====")
lab <- c(swap_ligand = "换配体", swap_receptor = "换受体", matched = "表达匹配", homophilic = "同亲性")
net$sig <- net$pval < 0.05 & net$prob > 0
# (1) fraction significant
sg <- aggregate(sig ~ dtype, net, mean)
nn <- aggregate(sig ~ dtype, net, length)
log_msg("显著（p < 0.05 且 prob > 0）的比例（切片 × 配对）：", paste0(sg$dtype, " ", round(sg$sig, 3), "（n = ", nn$sig, "）", collapse = "；"))
# (2) mean prob of each pair across sections; real vs decoys with cell-type pairs as units (equal prob - mostly both 0 - scores 0.5)
pe <- aggregate(cbind(prob, sig) ~ edge + set + dtype + sender + receiver, net, mean)
er <- do.call(rbind, lapply(split(pe, pe$edge), function(d) {
  if (sum(d$dtype == "real") != 1) return(NULL)
  rv <- d$prob[d$dtype == "real"]
  w <- function(tp) if (any(d$dtype == tp)) mean(rv > d$prob[d$dtype == tp]) + 0.5 * mean(rv == d$prob[d$dtype == tp]) else NA_real_
  data.frame(edge = d$edge[1], cp = paste(d$sender[1], d$receiver[1], sep = "-"), real = rv, n_decoy = sum(d$dtype != "real"),
             sig_real = d$sig[d$dtype == "real"], sig_decoy = mean(d$sig[d$dtype != "real"]),
             win_swap_ligand = w("swap_ligand"), win_swap_receptor = w("swap_receptor"), win_matched = w("matched"), win_homophilic = w("homophilic"))
}))
log_msg("真实配对的显著比例（跨切片平均）中位数 ", round(median(er$sig_real), 3), "；其诱饵 ", round(median(er$sig_decoy), 3))
summ <- list()
for (tp in names(lab)) {
  w <- er[[paste0("win_", tp)]]
  ok <- !is.na(w)
  if (!any(ok)) next
  cpm <- tapply(w[ok] - 0.5, er$cp[ok], median)
  st <- binom.test(sum(cpm > 0), max(1, sum(cpm != 0)))
  summ[[tp]] <- data.frame(decoy_type = tp, n_edges = sum(ok), win_mean = mean(w[ok]), n_cp = length(cpm), cp_real_higher = sum(cpm > 0),
                           cp_decoy_higher = sum(cpm < 0), cp_tied = sum(cpm == 0), sign_p = st$p.value,
                           sig_rate_real = mean(net$sig[net$dtype == "real"]), sig_rate_decoy = mean(net$sig[net$dtype == tp]))
  log_msg("  真实配对 prob 胜过", lab[tp], "诱饵的平均比例 ", round(mean(w[ok]), 3), "（0.5 为无差别，相等记 0.5）；类型对层面真实更高 ",
          sum(cpm > 0), "、诱饵更高 ", sum(cpm < 0), "、持平 ", sum(cpm == 0), "（共 ", length(cpm), " 对），符号检验 p = ", signif(st$p.value, 3))
}
summ <- do.call(rbind, summ)
rownames(summ) <- NULL
write.csv(summ, file.path(OUT_DIR, "17_cellchat_summary.csv"), row.names = FALSE)
write.csv(er, file.path(OUT_DIR, "17_cellchat_per_edge.csv"), row.names = FALSE)
write.csv(net, file.path(OUT_DIR, "17_cellchat_per_section_pair.csv"), row.names = FALSE)
saveRDS(list(net = net, per_edge = er, summary = summ, db = inter, settings = SETTINGS), OUT_FILE)
log_msg("结果已保存：", OUT_FILE)
log_msg("17 号脚本完成")
log_close()
