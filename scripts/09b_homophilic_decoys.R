# =============================================================================
# 09_decoy_knockoff.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: correct the decoys of 'homophilic pairs' in 09 (ligand and receptor are the same gene, e.g. CDH2-CDH2, PECAM1-PECAM1).
# Why: when one gene is both ligand and receptor, 'neighbourhood supply x local expression' measures that gene's own spatial clustering,
#   which is not exchangeable with heterologous decoys (two different genes). Of the 5 edges with the smallest p values in 09, 3 are homophilic contact pairs,
#   and they must be retested against decoys that are also 'one gene paired with itself'.
# Approach: for the 18 homophilic edges, build 40 homophilic decoys from expression-matched non-ligand-receptor genes g (g serves as both ligand and receptor,
#   detected in >= 10% of both sender and receiver cells, matched on Visium detection rate and specificity in both cell types); all other settings as in 09.
#   The results of these 18 edges in each analysis unit then replace those in the 09 tables, and the multiple-knockoff filter is rerun on all 180 edges.
# Input: inputs and results of 09. Output: DATA_DIR/derived/09b_homophilic.rds; 09b_ result tables under results/09_decoy_knockoff/; log.
# Environment: Windows + RStudio; requires Matrix. Run the whole script with the Source button. Run time about 30-60 minutes.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "09_decoy_knockoff")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
UNIT_DIR <- file.path(DERIVED_DIR, "09b_units")
PREV_FILE <- file.path(DERIVED_DIR, "09_decoy_scores.rds")

VIS_FILE   <- file.path(DERIVED_DIR, "07_visium_counts.rds")
CAND_FILE  <- file.path(DERIVED_DIR, "07_candidates.rds")
INPUT_FILE <- file.path(DERIVED_DIR, "08_analysis_input.rds")
PRIOR_FILE <- file.path(DERIVED_DIR, "06_priors.rds")
OUT_FILE   <- file.path(DERIVED_DIR, "09b_homophilic.rds")

CELL_TYPES <- c("ASC", "EX", "INH", "MG", "ODC", "OPC", "VASC")
UNITS <- c("all", "Control", "earlyAD", "AD", "AD_DS")   # analysis units: all sections, and the four diagnostic groups
LAMBDA     <- 100      # characteristic length of the diffusion-degradation kernel (µm)
TRUNC      <- 600      # kernel truncation distance (µm); K0(6)/K0(1) < 0.3%
CONTACT_D  <- 101      # neighbouring spots (centres 100 µm apart)
N_MATCHED  <- 20       # number of matched gene pairs per edge
N_NONCOG   <- 20       # number of non-cognate pairs per edge (matched gene pairs fill in when short)
K_DECOY    <- N_MATCHED + N_NONCOG
N_NEAREST  <- 40       # matched gene pairs are drawn at random from the 40 closest candidates
MIN_TG     <- 5        # edges with fewer downstream targets than this are not tested
Q_FDR      <- 0.1
SEED       <- 20260914

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, OUT_DIR, DERIVED_DIR, UNIT_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "09b_homophilic_%Y%m%d_%H%M%S.log"))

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
for (f in c(VIS_FILE, CAND_FILE, INPUT_FILE, PRIOR_FILE, PREV_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f)
  }
}
SETTINGS <- paste0("homophilic;lambda=", LAMBDA, ";trunc=", TRUNC, ";contact=", CONTACT_D, ";matched=", N_MATCHED,
                   ";noncog=", N_NONCOG, ";nearest=", N_NEAREST, ";mintg=", MIN_TG, ";seed=", SEED)

# =============================================================================
# Part 1: data
# =============================================================================
log_msg("==== 第一部分：数据 ====")
inp <- readRDS(INPUT_FILE)
m <- inp$meta
W <- inp$W
E <- inp$edges_main
nets <- inp$networks$main
rm(inp)
invisible(gc())
cand <- readRDS(CAND_FILE)
priors <- readRDS(PRIOR_FILE)
mu <- cand$cpm

vc <- readRDS(VIS_FILE)
check(identical(colnames(vc), m$barcode), "07 计数缓存与 08 分析输入的斑点顺序一致")
expr_any <- rownames(cand$pct)[apply(cand$pct, 1, max) >= 0.1]
keep_g <- intersect(rownames(vc), expr_any)
vc <- vc[keep_g, ]
detv <- Matrix::rowMeans(vc > 0)
vt <- t(vc)
rm(vc)
invisible(gc())
log_msg("在 snRNA 任一类细胞中检出 ≥ 10% 的基因（配体、受体、靶基因与对照基因的来源）：", length(keep_g), " 个")

n <- nrow(m)
sec <- m$Sample
secs <- unique(sec)
check(identical(unlist(lapply(secs, function(s) which(sec == s))), seq_len(n)), "斑点按切片连续排列")
check(all(E$ligand %in% keep_g) && all(E$receptor %in% keep_g), "网络中的配体、受体都在基因集合内")

# ---- Spatial kernel (sparse matrix in blocks by section) ---------------------------
kl <- list()
cl <- list()
nl <- list()
for (s in secs) {
  j <- which(sec == s)
  D <- as.matrix(dist(cbind(m$x_um[j], m$y_um[j])))
  w <- which(D <= TRUNC, arr.ind = TRUE)
  dd <- D[w]
  nj <- length(j)
  kl[[s]] <- sparseMatrix(w[, 1], w[, 2], x = ifelse(dd > 0, besselK(pmax(dd, 1e-9) / LAMBDA, 0), 0), dims = c(nj, nj))
  cl[[s]] <- sparseMatrix(w[, 1], w[, 2], x = as.numeric(dd > 0 & dd <= CONTACT_D), dims = c(nj, nj))
  nb <- sparseMatrix(w[, 1], w[, 2], x = as.numeric(dd <= CONTACT_D), dims = c(nj, nj))
  nl[[s]] <- Diagonal(x = 1 / rowSums(nb)) %*% nb
  rm(D, w, dd, nb)
}
K_sec <- drop0(bdiag(kl))   # drop0: remove explicitly stored zeros (e.g. the spot itself, positions beyond contact distance)
K_con <- drop0(bdiag(cl))
N_avg <- drop0(bdiag(nl))
rm(kl, cl, nl)
invisible(gc())
n_nb <- diff(K_con@p)
log_msg("相邻斑点数（接触核）：中位数 ", median(n_nb), "，范围 ", min(n_nb), "–", max(n_nb))
check(max(n_nb) <= 6, "每个斑点至多 6 个相邻斑点（六边形阵列）")

cp10k <- function(g) as.numeric(vt[, g]) / m$nUMI * 1e4
share <- function(g, k) {
  e <- cp10k(g)
  den <- as.vector(W %*% mu[g, CELL_TYPES])
  e * W[, k] * mu[g, k] / pmax(den, 1e-12)
}
feature <- function(lig, rec, k, r, cls) {
  S <- as.numeric((if (cls == "contact") K_con else K_sec) %*% share(lig, k))
  R <- as.numeric(N_avg %*% share(rec, r))
  cbind(S, R, S * R)
}

# =============================================================================
# Part 2: downstream targets and decoy pairs of each edge (independent of analysis unit, fixed first)
# =============================================================================
log_msg("==== 第二部分：对照配对 ====")
lr_db <- paste(priors$LigRec.DB$source, priors$LigRec.DB$target)
lr_genes <- unique(c(priors$LigRec.DB$source, priors$LigRec.DB$target))
pool_all <- setdiff(intersect(keep_g, rownames(mu)), lr_genes)
pool_all <- pool_all[!grepl("^MT-|^RP[SL][0-9]", pool_all)]
log_msg("匹配基因对的候选池（非配体-受体基因，排除线粒体与核糖体基因）：", length(pool_all), " 个")

E$tg <- lapply(seq_len(nrow(E)), function(i) {
  nt <- nets[[E$receiver[i]]][[paste(E$sender[i], E$receiver[i], sep = "-")]]
  tfs <- nt$RecTF$target[nt$RecTF$source == E$receptor[i]]
  intersect(unique(nt$TFTar$target[nt$TFTar$source %in% tfs]), keep_g)
})
E$n_tg <- lengths(E$tg)
E$edge <- paste(E$sender, E$ligand, E$receptor, E$receiver, sep = "|")
check(!anyDuplicated(E$edge), "信号边无重复")
prev <- readRDS(PREV_FILE)
check(identical(prev$edges$edge, E$edge), "与 09 的信号边完全一致")
E_all <- E
E <- E[E$ligand == E$receptor, ]
log_msg("同亲性信号边 ", nrow(E), " 条：", paste(unique(E$ligand), collapse = "、"))
log_msg("下游靶基因数：中位数 ", median(E$n_tg), "，范围 ", min(E$n_tg), "–", max(E$n_tg),
        "；少于 ", MIN_TG, " 个而不检验的边 ", sum(E$n_tg < MIN_TG), " 条")

nearest <- function(cands, g, k) {
  dist_ <- abs(log(detv[cands] + 1e-4) - log(detv[g] + 1e-4)) + abs(log(cand$fold[cands, k]) - log(cand$fold[g, k]))
  cands[order(dist_)][seq_len(min(N_NEAREST, length(cands)))]
}
set.seed(SEED)
nearest2 <- function(cands, g, k, r) {
  dist_ <- abs(log(detv[cands] + 1e-4) - log(detv[g] + 1e-4)) + abs(log(cand$fold[cands, k]) - log(cand$fold[g, k])) +
    abs(log(cand$fold[cands, r]) - log(cand$fold[g, r]))
  cands[order(dist_)][seq_len(min(2 * K_DECOY, length(cands)))]
}
decoys <- vector("list", nrow(E))
for (i in seq_len(nrow(E))) {
  k <- E$sender[i]
  r <- E$receiver[i]
  g <- E$ligand[i]
  tf_r <- unique(unlist(lapply(nets[[r]], function(nt) nt$RecTF$target)))
  pool <- setdiff(pool_all, c(E$tg[[i]], tf_r))
  cc <- nearest2(pool[cand$pct[pool, k] >= 0.1 & cand$pct[pool, r] >= 0.1], g, k, r)
  pick <- sample(cc, K_DECOY, replace = length(cc) < K_DECOY)
  decoys[[i]] <- data.frame(lig = pick, rec = pick, type = "homophilic_matched", stringsAsFactors = FALSE)
}
check(all(vapply(decoys, nrow, integer(1)) == K_DECOY), paste0("每条边恰有 ", K_DECOY, " 个对照配对"))
check(all(vapply(decoys, function(d) all(d$lig == d$rec), logical(1))), "对照均为同一基因自配")

# =============================================================================
# Part 3: scores per analysis unit
# =============================================================================
log_msg("==== 第三部分：得分 ====")
lay_all <- model.matrix(~ factor(m$layer))[, -1, drop = FALSE]

run_unit <- function(unit) {
  rows <- if (unit == "all") seq_len(n) else which(m$Diagnosis == unit)
  ns <- length(rows)
  su <- sec[rows]
  Zb <- cbind(model.matrix(~ 0 + factor(su)), W[rows, -1], lay_all[rows, , drop = FALSE], log(m$nUMI[rows]))
  qz <- qr(Zb)
  Qb <- qr.Q(qz)[, seq_len(qz$rank), drop = FALSE]
  df_res <- ns - ncol(Qb) - 3
  proj <- function(M) M - Qb %*% crossprod(Qb, M)
  out <- vector("list", nrow(E))
  for (r in unique(E$receiver)) {
    ie <- which(E$receiver == r & E$n_tg >= MIN_TG)
    if (!length(ie)) next
    tg_all <- unique(unlist(E$tg[ie]))
    Ys <- vt[rows, tg_all, drop = FALSE]
    Ys <- Diagonal(x = 1e4 / m$nUMI[rows]) %*% Ys
    Ys@x <- log1p(Ys@x)
    Ys <- Ys[, Matrix::colSums(Ys) > 0, drop = FALSE]
    Y <- matrix(0, ns, ncol(Ys), dimnames = list(NULL, colnames(Ys)))
    for (b in split(seq_len(ncol(Ys)), ceiling(seq_len(ncol(Ys)) / 100))) {
      Yb <- as.matrix(Ys[, b, drop = FALSE])
      Y[, b] <- proj(Yb)
    }
    Ysq <- colSums(Y^2)
    rm(Ys, Yb)
    invisible(gc())
    score <- function(F, idx) {
      Fp <- proj(F[rows, , drop = FALSE])
      XtX <- crossprod(Fp)
      if (rcond(XtX) < 1e-10) return(NA_real_)
      A <- solve(XtX)
      FY <- crossprod(Fp, Y)[, idx, drop = FALSE]
      B <- A %*% FY
      s2 <- (Ysq[idx] - colSums(B * FY)) / df_res
      mean(B[3, ]^2 / (A[3, 3] * s2))
    }
    for (i in ie) {
      idx <- match(intersect(E$tg[[i]], colnames(Y)), colnames(Y))
      if (length(idx) < MIN_TG) next
      k <- E$sender[i]
      cls <- E$class[i]
      s_real <- score(feature(E$ligand[i], E$receptor[i], k, r, cls), idx)
      d <- decoys[[i]]
      s_dec <- vapply(seq_len(nrow(d)), function(b) score(feature(d$lig[b], d$rec[b], k, r, cls), idx), numeric(1))
      out[[i]] <- list(real = s_real, decoy = s_dec, n_tg = length(idx))
    }
    rm(Y)
    invisible(gc())
    log_msg("  ", unit, "：接收类型 ", r, " 完成（", length(ie), " 条边）")
  }
  list(unit = unit, n_spots = ns, n_sections = length(unique(su)), scores = out, settings = SETTINGS)
}

for (u in UNITS) {
  f <- file.path(UNIT_DIR, paste0("09_unit_", u, ".rds"))
  if (file.exists(f) && identical(readRDS(f)$settings, SETTINGS)) {
    log_msg("分析单元 ", u, " 已完成且设置一致，跳过")
    next
  }
  t0 <- Sys.time()
  log_msg("分析单元 ", u, " 开始")
  res <- run_unit(u)
  saveRDS(res, f)
  log_msg("分析单元 ", u, " 完成：", format(res$n_spots, big.mark = ","), " 个斑点，", res$n_sections, " 张切片，用时 ",
          round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
}

# =============================================================================
# Part 4: multiple-knockoff filter (Gimenez & Zou 2019)
# =============================================================================
log_msg("==== 第四部分：FDR 控制 ====")
mk_filter <- function(kappa, tau, K, q) {
  # kappa = 0 means the real pair has the highest score; tau = highest score - median
  ok <- !is.na(kappa) & !is.na(tau)
  ts <- sort(unique(tau[ok & tau > 0]))
  thr <- Inf
  for (t in ts) {
    fdp_hat <- (1 / K + (1 / K) * sum(ok & kappa != 0 & tau >= t)) / max(1, sum(ok & kappa == 0 & tau >= t))
    if (fdp_hat <= q) {
      thr <- t
      break
    }
  }
  ok & kappa == 0 & tau >= thr
}
unit_table <- function(u) {
  res <- readRDS(file.path(UNIT_DIR, paste0("09_unit_", u, ".rds")))
  tab <- do.call(rbind, lapply(seq_len(nrow(E)), function(i) {
    s <- res$scores[[i]]
    if (is.null(s) || is.na(s$real)) {
      return(data.frame(edge = E$edge[i], real = NA, decoy_median = NA, decoy_max = NA, p_emp = NA, kappa = NA, tau = NA, n_tg = NA))
    }
    all_s <- c(s$real, s$decoy)
    data.frame(edge = E$edge[i], real = s$real, decoy_median = median(s$decoy, na.rm = TRUE), decoy_max = max(s$decoy, na.rm = TRUE),
               p_emp = (1 + sum(s$decoy >= s$real, na.rm = TRUE)) / (1 + sum(!is.na(s$decoy))),
               kappa = which.max(all_s) - 1, tau = max(all_s, na.rm = TRUE) - median(all_s, na.rm = TRUE), n_tg = s$n_tg)
  }))
  tab$selected <- mk_filter(tab$kappa, tab$tau, K_DECOY, Q_FDR)
  tab$unit <- u
  tab
}
tabs_h <- lapply(UNITS, unit_table)
names(tabs_h) <- UNITS
edge_info <- E_all[, c("edge", "sender", "ligand", "receptor", "receiver", "class")]
tabs <- list()
for (u in UNITS) {
  t0 <- prev$tables[[u]]
  th <- tabs_h[[u]]
  check(all(th$edge %in% t0$edge), paste0(u, "：同亲性边都在 09 结果表中"))
  t0[match(th$edge, t0$edge), c("real", "decoy_median", "decoy_max", "p_emp", "kappa", "tau", "n_tg")] <-
    th[, c("real", "decoy_median", "decoy_max", "p_emp", "kappa", "tau", "n_tg")]
  t0$decoy_type <- ifelse(t0$edge %in% th$edge, "homophilic_matched", "noncognate+matched")
  t0$selected <- mk_filter(t0$kappa, t0$tau, K_DECOY, Q_FDR)
  tabs[[u]] <- t0
  t <- merge(edge_info, t0, by = "edge", sort = FALSE)
  t <- t[order(t$p_emp, -t$tau), ]
  write.csv(t, file.path(OUT_DIR, paste0("09b_edges_", u, ".csv")), row.names = FALSE)
  hh <- merge(edge_info, th, by = "edge", sort = FALSE)
  log_msg("分析单元 ", u, "：同亲性边在同亲性对照下的经验 p 值（09 中为异源对照）：")
  print(data.frame(edge = hh$edge, p_homophilic = round(hh$p_emp, 3),
                   p_09 = round(prev$tables[[u]]$p_emp[match(hh$edge, prev$tables[[u]]$edge)], 3)), row.names = FALSE)
  log_msg("分析单元 ", u, "：全部 ", sum(!is.na(t$real)), " 条边中真实配对排第一的 ", sum(t$kappa == 0, na.rm = TRUE),
          " 条（全零假设期望 ", round(sum(!is.na(t$real)) / (K_DECOY + 1), 1), "）；FDR ", Q_FDR, " 下入选 ", sum(t$selected), " 条")
  if (sum(t$selected)) {
    print(t[t$selected, c("sender", "ligand", "receptor", "receiver", "class", "real", "decoy_median", "p_emp")], row.names = FALSE, digits = 3)
  }
  pb <- table(cut(t$p_emp, c(0, 0.05, 0.1, 0.25, 0.5, 1)))
  log_msg("  经验 p 值分布（全零假设下应近似均匀）：", paste(names(pb), pb, sep = " ", collapse = "；"))
}
a1 <- tabs[["AD"]]
a2 <- tabs[["AD_DS"]][match(a1$edge, tabs[["AD_DS"]]$edge), ]
check(identical(a1$edge, a2$edge), "LOAD 与 DSAD 结果表的边一一对应")
kap <- ifelse(is.na(a1$kappa) | is.na(a2$kappa), NA, ifelse(a1$kappa == 0 & a2$kappa == 0, 0, 1))
conv <- data.frame(edge = a1$edge, p_LOAD = a1$p_emp, p_DSAD = a2$p_emp, kappa = kap, tau = pmin(a1$tau, a2$tau))
conv$selected <- mk_filter(conv$kappa, conv$tau, K_DECOY, Q_FDR)
conv <- merge(edge_info, conv, by = "edge", sort = FALSE)
write.csv(conv[order(-conv$selected, pmax(conv$p_LOAD, conv$p_DSAD)), ], file.path(OUT_DIR, "09b_edges_LOAD_DSAD_shared.csv"), row.names = FALSE)
log_msg("LOAD 与 DSAD 共同：两组都排第一的 ", sum(conv$kappa == 0, na.rm = TRUE), " 条；FDR ", Q_FDR, " 下入选 ", sum(conv$selected), " 条")

saveRDS(list(edges_homophilic = E, decoys_homophilic = decoys, tables_homophilic = tabs_h, tables = tabs, shared = conv, settings = SETTINGS), OUT_FILE)
log_msg("结果已保存：", OUT_FILE)
log_msg("09b 号脚本完成")
log_close()
