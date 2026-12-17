# =============================================================================
# 24_visium_cell_matched_metrics.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: make the mechanism metrics of Visium and Stereo-seq strictly comparable, so that 'does cellular resolution reduce the loss of ligand identity' can be answered.
#   Scripts 14/22 compute the Visium metrics over all receiving spots (spots with zero receptor have zero activity under both, which inflates correlations);
#   script 16 computes the Stereo-seq metrics over 'receptor-positive cells within each sample (>= 10)', taking the median over samples first and then summarising across edges.
#   This script recomputes each metric on AD Visium with the definitions of script 16: within each section, over receiving spots with receptor expression > 0 (>= 10),
#   Spearman correlation of real-pair activity with each decoy's activity and of activity with receptor expression; correlation of ligand supply (all receiving spots) with the decoys' ligand supply;
#   coefficient of variation of ligand supply across receiving spots (per section). Each edge takes the median over sections (and the two decoys of a type) first, then edges are summarised.
#   Both kernels as in script 14: stMLnet 1/d (untruncated); diffusion-degradation kernel K0(d/100 µm), truncated at 600 µm.
#   Also: do the significant calls of CellChat v2 (17) and COMMOT (23) follow expression levels? For each 'edge x pair' in each section,
#   the product of the ligand's mean expression in sending-niche spots and the receptor's mean expression in receiving-niche spots (log1p CP10k) is
#   correlated (Spearman) with the method's significant calls (per-pair fraction significant across sections), and fractions significant are tabulated by expression quintile.
# Input: Visium counts from 07; analysis input from 08; decoys from 09/09b; per-section result tables from 17 and 23.
# Output: result tables under PROJ_DIR/results/24_visium_cell_matched/; DATA_DIR/derived/24_visium_cell_matched.rds; log.
# Environment: Windows + RStudio. Run the whole script with the Source button; about 10-20 minutes.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "24_visium_cell_matched")
DERIVED_DIR <- file.path(DATA_DIR, "derived")

VIS_FILE   <- file.path(DERIVED_DIR, "07_visium_counts.rds")
INPUT_FILE <- file.path(DERIVED_DIR, "08_analysis_input.rds")
DECOY_FILE <- file.path(DERIVED_DIR, "09_decoy_scores.rds")
HOMO_FILE  <- file.path(DERIVED_DIR, "09b_homophilic.rds")
OUT_FILE   <- file.path(DERIVED_DIR, "24_visium_cell_matched.rds")

N_EACH       <- 2          # decoys per type: 2 each of receptor-swapped, ligand-swapped and expression-matched
N_DECOY_EACH <- 3 * N_EACH # decoys per real pair
LAMBDA       <- 100        # characteristic length of the diffusion-degradation kernel (µm), as in scripts 09, 14 and 16
TRUNC        <- 600        # truncation distance (µm)
MIN_POS      <- 10         # a section's metric is NA when it has fewer receptor-positive receiving spots than this (as in script 16)
SEED         <- 20260914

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
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "24_visium_cell_matched_%Y%m%d_%H%M%S.log"))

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
for (p in c("Matrix")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    log_msg("安装 ", p)
    install_quietly(p)
  }
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("未能安装 ", p)
  }
  log_msg("  ", p, " ", as.character(packageVersion(p)))
}
suppressPackageStartupMessages(library(Matrix))
CC_FILE <- file.path(PROJ_DIR, "results", "17_cellchat", "17_cellchat_per_section_pair.csv")
CM_FILE <- file.path(PROJ_DIR, "results", "23_commot", "23_commot_per_section_pair.csv")
for (f in c(VIS_FILE, INPUT_FILE, DECOY_FILE, HOMO_FILE, CC_FILE, CM_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入：", f, "（需先运行 07、08、09、09b、17、23）")
  }
}
SETTINGS <- paste0("lambda=", LAMBDA, ";trunc=", TRUNC, ";minpos=", MIN_POS, ";ndecoy=", N_DECOY_EACH)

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
need <- unique(c(E$ligand, E$receptor, unlist(lapply(dlist, function(d) c(d$lig, d$rec))),
                 unlist(lapply(nets, function(rc) lapply(rc, function(n) n$TFTar$target)))))
need <- intersect(need, rownames(vc))
X <- t(vc[need, ])
rm(vc)
invisible(gc())
X <- Diagonal(x = 1e4 / m$nUMI) %*% X
X@x <- log1p(X@x)
colnames(X) <- need
check(all(is.finite(X@x)), "表达矩阵无非有限值")
log_msg("表达矩阵（log1p CP10k）：", format(nrow(X), big.mark = ","), " 个斑点 x ", ncol(X), " 个基因")

sec <- m$Sample
niche <- m$niche
secs <- unique(sec)

# =============================================================================
# Part 2: per type pair and section (definitions as in script 16)
# =============================================================================
log_msg("==== 第二部分：逐类型对计算 ====")
k_stml <- function(D) 1 / pmax(D, 1)
k_diff <- function(D) ifelse(D > 0 & D <= TRUNC, besselK(pmax(D, 1e-9) / LAMBDA, 0), 0)
sp_cor <- function(a, b) {
  if (length(a) < MIN_POS || sd(a) == 0 || sd(b) == 0) return(NA_real_)
  suppressWarnings(cor(a, b, method = "spearman"))
}
pairs <- unique(E[, c("sender", "receiver")])
pairs <- pairs[order(pairs$receiver, pairs$sender), ]
mech <- list()
for (p in seq_len(nrow(pairs))) {
  k <- pairs$sender[p]
  r <- pairs$receiver[p]
  ie <- which(E$sender == k & E$receiver == r)
  ft <- do.call(rbind, lapply(ie, function(i) {
    pr <- rbind(data.frame(lig = E$ligand[i], rec = E$receptor[i], dtype = "real"),
                data.frame(lig = dlist[[i]]$lig, rec = dlist[[i]]$rec, dtype = dlist[[i]]$dtype))
    pr$edge <- E$edge[i]
    pr$set <- seq_len(nrow(pr)) - 1L
    pr
  }))
  ligs <- unique(ft$lig)
  recs <- unique(ft$rec)
  for (s in secs) {
    jr <- which(niche == r & sec == s)
    js <- which(niche == k & sec == s)
    if (!length(jr) || !length(js)) next
    D <- sqrt(outer(m$x_um[js], m$x_um[jr], "-")^2 + outer(m$y_um[js], m$y_um[jr], "-")^2)
    L <- as.matrix(X[js, ligs, drop = FALSE])
    Rm <- as.matrix(X[jr, recs, drop = FALSE])
    for (kn in c("stMLnet_1/d", "diffusion_K0")) {
      LS <- crossprod(if (kn == "stMLnet_1/d") k_stml(D) else k_diff(D), L)
      A <- Rm[, ft$rec, drop = FALSE] * LS[, ft$lig, drop = FALSE]
      for (e in unique(ft$edge)) {
        ii <- which(ft$edge == e)
        i0 <- ii[ft$set[ii] == 0]
        rpos <- Rm[, ft$rec[i0]] > 0
        ls0 <- LS[, ft$lig[i0]]
        base <- data.frame(section = s, kernel = kn, cp = paste(k, r, sep = "-"), edge = e, n_recv = length(jr), n_rec_pos = sum(rpos),
                           rho_receptor = sp_cor(A[rpos, i0], Rm[rpos, ft$rec[i0]]),
                           cv_supply = if (mean(ls0) > 0) sd(ls0) / mean(ls0) else NA_real_)
        for (j in ii[ft$set[ii] != 0]) {
          mech[[length(mech) + 1]] <- cbind(base, decoy_type = ft$dtype[j], rho_activity = sp_cor(A[rpos, i0], A[rpos, j]),
                                            rho_supply = sp_cor(ls0, LS[, ft$lig[j]]))
        }
      }
    }
  }
  log_msg("  ", k, "→", r, "：真实配对 ", length(ie), " 条")
}
mech <- do.call(rbind, mech)
rownames(mech) <- NULL

# =============================================================================
# Part 3: summary (as in script 16: median over sections and same-type decoys within each edge first, then summarised across edges)
# =============================================================================
log_msg("==== 第三部分：汇总 ====")
q <- function(v) {
  v <- v[is.finite(v)]
  c(n = length(v), median = median(v), q25 = unname(quantile(v, 0.25)), q75 = unname(quantile(v, 0.75)), frac_gt_0.95 = mean(v > 0.95))
}
med_na <- function(v) if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE)
me <- aggregate(cbind(rho_activity, rho_supply, rho_receptor, cv_supply) ~ kernel + cp + edge + decoy_type, mech, med_na, na.action = na.pass)
msum <- list()
for (kn in c("stMLnet_1/d", "diffusion_K0")) {
  d <- me[me$kernel == kn, ]
  for (tp in unique(d$decoy_type)) {
    msum[[paste(kn, tp, "a")]] <- data.frame(kernel = kn, metric = paste0("rho_activity_real_vs_", tp), t(q(d$rho_activity[d$decoy_type == tp])))
    msum[[paste(kn, tp, "s")]] <- data.frame(kernel = kn, metric = paste0("rho_supply_real_vs_", tp), t(q(d$rho_supply[d$decoy_type == tp])))
  }
  e1 <- d[!duplicated(paste(d$cp, d$edge)), ]
  msum[[paste(kn, "rec")]] <- data.frame(kernel = kn, metric = "rho_activity_vs_receptor", t(q(e1$rho_receptor)))
  msum[[paste(kn, "cv")]] <- data.frame(kernel = kn, metric = "cv_ligand_supply", t(q(e1$cv_supply)))
}
msum <- do.call(rbind, msum)
rownames(msum) <- NULL
log_msg("---- AD Visium，按 Stereo-seq 口径（每张切片受体阳性接收斑点 ≥ ", MIN_POS, "；n = 有估计值的边数）")
for (mt in c("rho_activity_real_vs_swap_ligand", "rho_supply_real_vs_swap_ligand", "rho_activity_real_vs_swap_receptor",
             "rho_activity_real_vs_matched", "rho_activity_vs_receptor", "cv_ligand_supply")) {
  a <- msum[msum$metric == mt & msum$kernel == "stMLnet_1/d", ]
  b <- msum[msum$metric == mt & msum$kernel == "diffusion_K0", ]
  log_msg("  ", mt, "（n = ", a$n, " / ", b$n, "）：1/d 核中位数 ", round(a$median, 3), " [", round(a$q25, 3), ", ", round(a$q75, 3), "]；扩散核 ",
          round(b$median, 3), " [", round(b$q25, 3), ", ", round(b$q75, 3), "]",
          if (startsWith(mt, "rho")) paste0("；> 0.95 比例 ", round(a$frac_gt_0.95, 3), " vs ", round(b$frac_gt_0.95, 3)) else "")
}
pos <- mech[!duplicated(paste(mech$kernel, mech$section, mech$edge)) & mech$kernel == "stMLnet_1/d", ]
log_msg("每张切片内受体阳性接收斑点的比例：中位数 ", round(median(pos$n_rec_pos / pos$n_recv), 3), "（切片 x 边，n = ", nrow(pos), "）")
# =============================================================================
# Part 4: significant calls of CellChat v2 and COMMOT and expression level
# =============================================================================
log_msg("==== 第四部分：显著调用与表达水平 ====")
pairs_tab <- do.call(rbind, lapply(seq_len(nrow(E)), function(i) {
  data.frame(edge = E$edge[i], set = 0:N_DECOY_EACH, lig = c(E$ligand[i], dlist[[i]]$lig), rec = c(E$receptor[i], dlist[[i]]$rec),
             sender = E$sender[i], receiver = E$receiver[i], stringsAsFactors = FALSE)
}))
genes_lr <- unique(c(pairs_tab$lig, pairs_tab$rec))
check(all(genes_lr %in% colnames(X)), "全部配对基因都在表达矩阵中")
# mean expression per section and niche (log1p CP10k)
nich <- sort(unique(as.character(niche)))
mexp <- list()
for (s in secs) {
  js <- which(sec == s)
  G <- sapply(nich, function(t) {
    jt <- js[as.character(niche[js]) == t]
    if (!length(jt)) return(rep(NA_real_, length(genes_lr)))
    Matrix::colMeans(X[jt, genes_lr, drop = FALSE])
  })
  rownames(G) <- genes_lr
  mexp[[s]] <- G
}
expr_of <- function(sections, edges, sets) {
  pt <- pairs_tab[match(paste(edges, sets), paste(pairs_tab$edge, pairs_tab$set)), ]
  vapply(seq_along(sections), function(j) {
    G <- mexp[[sections[j]]]
    G[pt$lig[j], pt$sender[j]] * G[pt$rec[j], pt$receiver[j]]
  }, numeric(1))
}
cc <- read.csv(CC_FILE, stringsAsFactors = FALSE)
cm <- read.csv(CM_FILE, stringsAsFactors = FALSE)
cc$section <- cc$sample
check(all(c("section", "edge", "set", "sig") %in% names(cc)) && all(c("section", "edge", "set", "sig") %in% names(cm)), "17 与 23 的逐切片结果表含切片、边、组与显著调用")
cc$sig <- as.logical(cc$sig)
cm$sig <- as.logical(cm$sig)
expr_sum <- list()
for (nm in c("CellChat v2", "COMMOT")) {
  d <- if (nm == "CellChat v2") cc else cm
  d$expr <- expr_of(d$section, d$edge, d$set)
  check(!anyNA(d$expr), paste0(nm, "：每行都算出了配体 × 受体表达"))
  pe <- aggregate(cbind(sig, expr) ~ edge + set + dtype, d, mean)       # per pair: fraction significant across sections and mean expression
  rho <- suppressWarnings(cor(pe$sig, pe$expr, method = "spearman"))
  rho_real <- suppressWarnings(cor(pe$sig[pe$dtype == "real"], pe$expr[pe$dtype == "real"], method = "spearman"))
  qb <- cut(d$expr, unique(quantile(d$expr, seq(0, 1, 0.2))), include.lowest = TRUE, labels = FALSE)
  qr_ <- tapply(d$sig, qb, mean)
  log_msg("  ", nm, "：逐配对（", nrow(pe), " 个，跨切片）显著比例与配体 × 受体平均表达的 Spearman ρ = ", round(rho, 3),
          "（其中真实配对 ", sum(pe$dtype == "real"), " 个：ρ = ", round(rho_real, 3), "）；按表达五分位（切片 × 配对）的显著比例：",
          paste0(round(100 * qr_, 1), "%", collapse = " / "))
  expr_sum[[nm]] <- data.frame(method = nm, rho_all = rho, rho_real = rho_real, t(setNames(as.numeric(qr_), paste0("q", seq_along(qr_)))))
}
expr_sum <- do.call(rbind, expr_sum)
write.csv(expr_sum, file.path(OUT_DIR, "24_calls_vs_expression.csv"), row.names = FALSE)

write.csv(msum, file.path(OUT_DIR, "24_visium_cell_matched_summary.csv"), row.names = FALSE)
write.csv(me, file.path(OUT_DIR, "24_visium_cell_matched_per_edge.csv"), row.names = FALSE)
saveRDS(list(mech = mech, mech_edge = me, summary = msum, calls_vs_expression = expr_sum, settings = SETTINGS), OUT_FILE)
log_msg("结果已保存：", OUT_FILE)
log_msg("24 号脚本完成")
log_close()
