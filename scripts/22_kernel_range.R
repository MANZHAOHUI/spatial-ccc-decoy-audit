# =============================================================================
# 22_kernel_range.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: sensitivity analysis of the kernel, answering two reviewer questions:
#   (1) was λ = 100 µm of the diffusion kernel cherry-picked - recompute the mechanism metrics of Fig. 2 at λ = 50, 100, 250 and 500 µm (truncation at 6λ throughout);
#   (2) does the loss of ligand identity come from the shape of 1/d or from its untruncated range - add a kernel with '1/d shape, truncated at 600 µm'.
#   Everything else (cell-type labels, sending/receiving spots, expression matrix, decoys, metric definitions) is exactly as in script 14; only the kernel changes.
#   internal check: per-edge results of the stMLnet 1/d kernel and of the λ = 100 µm (600 µm truncation) diffusion kernel must equal those of script 14 value for value.
# Metrics (per real pair, per kernel): Spearman correlation with the activity of its 6 decoys; Spearman correlation of activity with receptor expression itself;
#   coefficient of variation of ligand supply across receiving spots (defined as in 14). Also recorded per kernel: the fraction of receiving spots with no sending spot within the kernel's range,
#   i.e. receiving spots whose activity is always 0 under that kernel (the cost of a short-range kernel).
# Data: (1) AD cortex Visium; (2) stMLnet tutorial data (as in script 14).
# Output: DATA_DIR/derived/22_kernel_range.rds; result tables and supplementary figure figS6_kernel_range under PROJ_DIR/results/22_kernel_range/
#       (600 dpi PNG + PDF); log.
# Environment: Windows + RStudio. Run the whole script with the Source button; about 30-60 minutes (6 kernels, about 3 times script 14).
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "22_kernel_range")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
DEMO_ACT_DIR <- file.path(DERIVED_DIR, "12_demo_work", "activity")
DEMO_FILE <- file.path(DATA_DIR, "external", "stmlnet_demo", "ex_inputs.rda")
DEMO_MD5  <- "c6244cbba23407b8fd3c897fc72479ac"

VIS_FILE   <- file.path(DERIVED_DIR, "07_visium_counts.rds")
INPUT_FILE <- file.path(DERIVED_DIR, "08_analysis_input.rds")
DECOY_FILE <- file.path(DERIVED_DIR, "09_decoy_scores.rds")
HOMO_FILE  <- file.path(DERIVED_DIR, "09b_homophilic.rds")
OUT_FILE   <- file.path(DERIVED_DIR, "22_kernel_range.rds")
REF14_FILE <- file.path(DERIVED_DIR, "14_kernel.rds")   # for the internal check

N_EACH       <- 2          # decoys per type: 2 each of receptor-swapped, ligand-swapped and expression-matched
N_DECOY_EACH <- 3 * N_EACH # decoys per real pair
# list of kernels: type = "inv" (1/d shape) or "K0" (diffusion-degradation kernel K0(d/λ)); trunc = truncation distance (µm, Inf for none)
# stMLnet_1/d and K0_100 are exactly the two kernels of script 14 (diffusion_K0 in 14 = K0_100).
KERNELS <- list(
  "stMLnet_1/d" = list(type = "inv", lambda = NA,  trunc = Inf),
  "1/d_600"     = list(type = "inv", lambda = NA,  trunc = 600),
  "K0_50"       = list(type = "K0",  lambda = 50,  trunc = 300),
  "K0_100"      = list(type = "K0",  lambda = 100, trunc = 600),
  "K0_250"      = list(type = "K0",  lambda = 250, trunc = 1500),
  "K0_500"      = list(type = "K0",  lambda = 500, trunc = 3000)
)
KLAB <- c("stMLnet_1/d" = "1/d, untruncated (stMLnet)", "1/d_600" = "1/d, 600 µm", "K0_50" = "K0, λ = 50 µm",
          "K0_100" = "K0, λ = 100 µm", "K0_250" = "K0, λ = 250 µm", "K0_500" = "K0, λ = 500 µm")
FIG_W <- 180
DPI   <- 600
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
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "22_kernel_range_%Y%m%d_%H%M%S.log"))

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
for (p in c("Matrix", "ggplot2", "patchwork")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    log_msg("安装 ", p)
    install_quietly(p)
  }
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("未能安装 ", p)
  }
  log_msg("  ", p, " ", as.character(packageVersion(p)))
}
suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})
for (f in c(VIS_FILE, INPUT_FILE, DECOY_FILE, HOMO_FILE, DEMO_ACT_DIR, DEMO_FILE, REF14_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入：", f, "（需先运行 07、08、09、09b、11、12 与 14）")
  }
}
SETTINGS <- paste0(paste(names(KERNELS), vapply(KERNELS, function(k) paste(k$type, k$lambda, k$trunc, sep = "/"), ""), sep = "=", collapse = ";"),
                   ";ndecoy=", N_DECOY_EACH)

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
# Part 2: shared functions
# =============================================================================
# stMLnet: d < 1 set to 1, untruncated; the truncated 1/d takes values only for d <= trunc. K0 as in scripts 09/14 (0 at d = 0).
make_kernel <- function(kp) {
  if (kp$type == "inv") {
    if (is.infinite(kp$trunc)) return(function(D) 1 / pmax(D, 1))
    return(function(D) ifelse(D <= kp$trunc, 1 / pmax(D, 1), 0))
  }
  function(D) ifelse(D > 0 & D <= kp$trunc, besselK(pmax(D, 1e-9) / kp$lambda, 0), 0)
}
KF <- lapply(KERNELS, make_kernel)

sp_cor <- function(a, b) {
  if (sd(a) == 0 || sd(b) == 0) return(NA_real_)
  suppressWarnings(cor(a, b, method = "spearman"))
}

# given the feature table ft (lig, rec, dtype, edge, set) of a type pair and the sending/receiving spots of all its sections,
# compute activity, receptor expression and ligand supply with kernel kf; blocks is a list of sections, each with sending/receiving spot indices and a distance matrix
activity <- function(ft, blocks, n_recv, expr_send, expr_recv, kf) {
  A <- matrix(0, n_recv, nrow(ft))
  Rx <- matrix(0, n_recv, nrow(ft))
  LSr <- matrix(NA_real_, n_recv, nrow(ft))
  ligs <- unique(ft$lig)
  recs <- unique(ft$rec)
  for (b in blocks) {
    K <- kf(b$D)                                                  # senders x receivers
    L <- expr_send(b$js, ligs)
    Rm <- expr_recv(b$jr_idx, recs)
    LS <- crossprod(K, L)                                         # receivers x ligands
    A[b$jr_pos, ] <- Rm[, ft$rec, drop = FALSE] * LS[, ft$lig, drop = FALSE]
    Rx[b$jr_pos, ] <- Rm[, ft$rec, drop = FALSE]
    LSr[b$jr_pos, ] <- LS[, ft$lig, drop = FALSE]
  }
  list(A = A, Rx = Rx, LS = LSr)
}

# metrics per real pair
edge_metrics <- function(ft, act, kernel, dataset, cp) {
  out <- list()
  for (e in unique(ft$edge)) {
    ii <- which(ft$edge == e)
    i0 <- ii[ft$set[ii] == 0]
    a0 <- act$A[, i0]
    ls_all <- act$LS[, i0]
    ls0 <- ls_all[is.finite(ls_all)]
    base <- data.frame(dataset = dataset, kernel = kernel, cp = cp, edge = e,
                       rho_receptor = sp_cor(a0, act$Rx[, i0]),
                       cv_supply = if (length(ls0) > 1 && mean(ls0) > 0) sd(ls0) / mean(ls0) else NA_real_,
                       zero_supply = mean(!is.finite(ls_all) | ls_all == 0))   # fraction of receiving spots whose ligand supply is 0 under this kernel (activity always 0)
    for (j in ii[ft$set[ii] != 0]) {
      out[[length(out) + 1]] <- cbind(base, decoy_type = ft$dtype[j], rho_decoy = sp_cor(a0, act$A[, j]))
    }
  }
  do.call(rbind, out)
}

# =============================================================================
# Part 3: AD data
# =============================================================================
log_msg("==== 第三部分：AD 数据 ====")
pairs <- unique(E[, c("sender", "receiver")])
pairs <- pairs[order(pairs$receiver, pairs$sender), ]
ad_res <- list()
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
  recv_rows <- which(niche == r)
  blocks <- list()
  for (s in secs) {
    jr <- recv_rows[sec[recv_rows] == s]
    js <- which(niche == k & sec == s)
    if (!length(jr) || !length(js)) next
    D <- sqrt(outer(m$x_um[js], m$x_um[jr], "-")^2 + outer(m$y_um[js], m$y_um[jr], "-")^2)
    blocks[[s]] <- list(js = js, jr_idx = jr, jr_pos = match(jr, recv_rows), D = D)
  }
  es <- function(js, g) as.matrix(X[js, g, drop = FALSE])
  for (kn in names(KERNELS)) {
    act <- activity(ft, blocks, length(recv_rows), es, es, KF[[kn]])
    ad_res[[paste(k, r, kn)]] <- edge_metrics(ft, act, kn, "AD", paste(k, r, sep = "-"))
  }
  log_msg("  AD ", k, "→", r, "：真实配对 ", length(ie), " 条")
}
ad_res <- do.call(rbind, ad_res)

# =============================================================================
# Part 4: stMLnet authors' tutorial data
# =============================================================================
log_msg("==== 第四部分：stMLnet 示范数据 ====")
check(unname(tools::md5sum(DEMO_FILE)) == DEMO_MD5, "示范数据 ex_inputs.rda 的 MD5 与 11 号脚本核验值一致")
env <- new.env()
load(DEMO_FILE, envir = env)
ex <- env$ex_inputs
rm(env)
em <- ex$exprMat
anno <- as.data.frame(ex$annoMat)
loc <- as.matrix(as.data.frame(ex$locaMat))
check(identical(as.character(anno$Barcode), colnames(em)), "annoMat 与 exprMat 的斑点顺序一致")
xy_um <- cbind(x = loc[, 2] * 50, y = loc[, 1] * 50 * sqrt(3))
sub_ <- seq_len(min(800, nrow(xy_um)))
nn_um <- vapply(sub_, function(i) {
  d <- sqrt((xy_um[, 1] - xy_um[i, 1])^2 + (xy_um[, 2] - xy_um[i, 2])^2)
  min(d[-i])
}, numeric(1))
check(mean(abs(nn_um - 100) < 1) > 0.9, paste0("示范数据坐标换算后，相邻斑点中心距为 100 µm（", round(100 * mean(abs(nn_um - 100) < 1), 1),
                                              "% 的斑点最近邻距离在 99–101 µm）"))
ext <- apply(xy_um, 2, function(v) diff(range(v))) / 1000
check(all(ext > 4 & ext < 7), paste0("换算后组织范围 ", round(ext[1], 2), " x ", round(ext[2], 2),
                                     " mm，位于 6.5 mm 见方的 Visium 捕获区内（行列方向未颠倒）"))
af <- list.files(DEMO_ACT_DIR, pattern = "^12_act_.*_set0\\.rds$")
demo_cps <- sub("^12_act_(.*)_set0\\.rds$", "\\1", af)
check(length(demo_cps) > 0, paste0("找到 12 号脚本的配对表（", length(demo_cps), " 个类型对）"))
demo_res <- list()
first <- TRUE
for (cp in demo_cps) {
  sets <- lapply(0:N_DECOY_EACH, function(st) readRDS(file.path(DEMO_ACT_DIR, paste0("12_act_", cp, "_set", st, ".rds"))))
  tab <- do.call(rbind, lapply(sets, `[[`, "table"))
  k <- sub("-.*", "", cp)
  r <- sub(".*-", "", cp)
  ft <- data.frame(lig = sub("_.*", "", tab$LRpair), rec = sub(".*_", "", tab$LRpair), dtype = tab$type,
                   edge = tab$real, set = tab$set, stringsAsFactors = FALSE)
  ft <- ft[order(ft$edge, ft$set), ]
  ft <- ft[ft$edge %in% ft$edge[ft$set == 0], ]
  js <- which(anno$Cluster == k)
  jr <- which(anno$Cluster == r)
  es <- function(idx, g) t(as.matrix(em[g, idx, drop = FALSE]))
  dmat <- function(xy) sqrt(outer(xy[js, 1], xy[jr, 1], "-")^2 + outer(xy[js, 2], xy[jr, 2], "-")^2)
  b_stml <- list(list(js = js, jr_idx = jr, jr_pos = seq_along(jr), D = dmat(loc)))      # the authors' approach: dist(locaMat)
  b_diff <- list(list(js = js, jr_idx = jr, jr_pos = seq_along(jr), D = dmat(xy_um)))    # µm coordinates
  act_s <- activity(ft, b_stml, length(jr), es, es, KF[["stMLnet_1/d"]])
  if (first) {
    # check: stMLnet activity computed with this script's formula agrees with the authors' getCPSiganlActivity result in script 12
    g1 <- names(sets[[1]]$act$LRs_score)[1]
    M <- sets[[1]]$act$LRs_score[[g1]]
    cols <- colnames(M)
    mine <- act_s$A[, match(cols, paste(ft$lig, ft$rec, sep = "_")), drop = FALSE]
    check(isTRUE(all.equal(unname(mine), unname(M), tolerance = 1e-8)),
          paste0(cp, "：本脚本的 stMLnet 活性与作者 getCPSiganlActivity 结果一致"))
    first <- FALSE
  }
  demo_res[[paste(cp, "stMLnet_1/d")]] <- edge_metrics(ft, act_s, "stMLnet_1/d", "demo", cp)
  for (kn in setdiff(names(KERNELS), "stMLnet_1/d")) {        # truncated kernels always use µm coordinates
    act_d <- activity(ft, b_diff, length(jr), es, es, KF[[kn]])
    demo_res[[paste(cp, kn)]] <- edge_metrics(ft, act_d, kn, "demo", cp)
  }
  log_msg("  示范数据 ", cp, "：真实配对 ", sum(ft$set == 0), " 条")
}
demo_res <- do.call(rbind, demo_res)

# =============================================================================
# Part 5: internal check - value-for-value agreement with script 14
# =============================================================================
log_msg("==== 第五部分：与 14 号脚本逐值核对 ====")
allr <- rbind(ad_res, demo_res)
rownames(allr) <- NULL
ref <- readRDS(REF14_FILE)$per_edge
num_cols <- c("rho_receptor", "cv_supply", "rho_decoy")
for (pr in list(c("stMLnet_1/d", "stMLnet_1/d"), c("K0_100", "diffusion_K0"))) {
  for (ds in c("AD", "demo")) {
    a <- allr[allr$dataset == ds & allr$kernel == pr[1], ]
    b <- ref[ref$dataset == ds & ref$kernel == pr[2], ]
    same <- nrow(a) == nrow(b) && identical(a$edge, b$edge) && identical(a$decoy_type, b$decoy_type) &&
      isTRUE(all.equal(as.matrix(a[, num_cols]), as.matrix(b[, num_cols]), tolerance = 1e-10, check.attributes = FALSE))
    check(same, paste0(ds, "：", pr[1], " 的 ", nrow(a), " 行逐边结果与 14 号脚本的 ", pr[2], " 逐值一致"))
  }
}

# =============================================================================
# Part 6: summary
# =============================================================================
log_msg("==== 第六部分：汇总 ====")
q <- function(v) {
  v <- v[is.finite(v)]
  c(n = length(v), median = median(v), q25 = unname(quantile(v, 0.25)), q75 = unname(quantile(v, 0.75)))
}
summ <- list()
for (ds in c("AD", "demo")) {
  for (kn in names(KERNELS)) {
    d <- allr[allr$dataset == ds & allr$kernel == kn, ]
    for (tp in unique(d$decoy_type)) {
      summ[[paste(ds, kn, tp)]] <- data.frame(dataset = ds, kernel = kn, metric = paste0("rho_real_vs_", tp), t(q(d$rho_decoy[d$decoy_type == tp])))
    }
    e1 <- d[!duplicated(paste(d$cp, d$edge)), ]
    summ[[paste(ds, kn, "rec")]] <- data.frame(dataset = ds, kernel = kn, metric = "rho_activity_vs_receptor", t(q(e1$rho_receptor)))
    summ[[paste(ds, kn, "cv")]] <- data.frame(dataset = ds, kernel = kn, metric = "cv_ligand_supply", t(q(e1$cv_supply)))
    summ[[paste(ds, kn, "zero")]] <- data.frame(dataset = ds, kernel = kn, metric = "zero_supply_fraction", t(q(e1$zero_supply)))
  }
}
summ <- do.call(rbind, summ)
rownames(summ) <- NULL
lab <- c(rho_real_vs_swap_ligand = "与换配体诱饵的相关", rho_real_vs_swap_receptor = "与换受体诱饵的相关",
         rho_real_vs_matched = "与表达匹配诱饵的相关", rho_activity_vs_receptor = "活性与受体表达本身的相关",
         cv_ligand_supply = "配体供给变异系数", zero_supply_fraction = "配体供给为 0 的接收斑点占比")
for (ds in c("AD", "demo")) {
  log_msg("---- ", c(AD = "AD 数据", demo = "stMLnet 示范数据")[ds], "（中位数 [四分位距]）")
  for (mt in names(lab)) {
    s <- summ[summ$dataset == ds & summ$metric == mt, ]
    s <- s[match(names(KERNELS), s$kernel), ]
    log_msg("  ", lab[mt], "（n = ", s$n[1], "）：", paste0(s$kernel, " ", round(s$median, 3), " [", round(s$q25, 3), ", ", round(s$q75, 3), "]", collapse = "；"))
  }
}
write.csv(summ, file.path(OUT_DIR, "22_kernel_range_summary.csv"), row.names = FALSE)
write.csv(allr, file.path(OUT_DIR, "22_kernel_range_per_edge.csv"), row.names = FALSE)

# =============================================================================
# Part 7: supplementary figure figS6_kernel_range
# =============================================================================
log_msg("==== 第七部分：补充图 ====")
DS_LAB <- c(AD = "AD cortex", demo = "stMLnet tutorial data")
KORD <- c("K0_50", "K0_100", "1/d_600", "K0_250", "K0_500", "stMLnet_1/d")     # ordered roughly from short to long range
th <- theme_classic(base_size = 8) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 7.5),
        legend.key.size = unit(3, "mm"), legend.title = element_text(size = 7), legend.text = element_text(size = 6.5),
        plot.tag = element_text(face = "bold", size = 10), axis.text.x = element_text(angle = 35, hjust = 1, size = 6.5))
pd <- allr
pd$kernel_lab <- factor(KLAB[pd$kernel], levels = KLAB[KORD])
pd$dataset_lab <- factor(DS_LAB[pd$dataset], levels = DS_LAB)
e1 <- pd[!duplicated(paste(pd$dataset, pd$kernel, pd$cp, pd$edge)), ]
dcol <- c("AD cortex" = "#BDBDBD", "stMLnet tutorial data" = "#9ECAE1")
box <- function(dat, y, ylab) {
  ggplot(dat, aes(kernel_lab, .data[[y]], fill = dataset_lab)) +
    geom_boxplot(outlier.size = 0.2, linewidth = 0.25, width = 0.7, position = position_dodge(0.8)) +
    scale_fill_manual(values = dcol, name = NULL) + labs(x = NULL, y = ylab) + th
}
pA <- box(pd[pd$decoy_type == "swap_ligand" & is.finite(pd$rho_decoy), ], "rho_decoy", "ρ(real pair, ligand-swapped decoy)") +
  geom_hline(yintercept = 0.95, linetype = 2, colour = "#D55E00", linewidth = 0.3)
pB <- box(e1[is.finite(e1$rho_receptor), ], "rho_receptor", "ρ(activity, receptor expression)")
pC <- box(e1[is.finite(e1$zero_supply), ], "zero_supply", "Receiver spots with zero ligand supply")
pS6 <- (pA | pB | pC) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") & theme(legend.position = "top")
ggsave(file.path(OUT_DIR, "figS6_kernel_range.png"), pS6, width = FIG_W, height = 80, units = "mm", dpi = DPI, bg = "white")
ggsave(file.path(OUT_DIR, "figS6_kernel_range.pdf"), pS6, width = FIG_W, height = 80, units = "mm", device = cairo_pdf)
log_msg("已保存：figS6_kernel_range.png / .pdf（", FIG_W, " x 80 mm，", DPI, " dpi）")

saveRDS(list(summary = summ, per_edge = allr, kernels = KERNELS, settings = SETTINGS), OUT_FILE)
log_msg("结果已保存：", OUT_FILE)
log_msg("22 号脚本完成")
log_close()
