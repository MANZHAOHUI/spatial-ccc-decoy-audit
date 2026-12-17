# =============================================================================
# 21_visium_diffusion_replacement.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: answer two counterfactual questions a reviewer will ask (AD cortex Visium; same targets, decoys and random-forest settings as script 10):
#   (A) if stMLnet's 1/d kernel is replaced by the finite-range diffusion-degradation kernel K0(d/100 µm, truncated at 600 µm) with everything else unchanged, does the replacement audit change
#       - do real pairs start to beat decoys?
#   (B) what do the random forests actually explain: does a 'composition baseline' forest using only the 7 RCTD composition weights reach the out-of-bag R² of stMLnet's real-pair forests;
#       does adding real-pair activities (1/d or diffusion kernel) to the composition baseline raise R², and by more than adding decoy activities (ligand-swapped, expression-matched)?
#       a depth baseline using only log total count is reported as well:
#       on non-zero spots, normalised values of sparse targets are almost deterministically related to sequencing depth, a problem shared by all target models with normalised expression as the response.
#   (C) additional mechanism metrics (all 180 edges, both kernels): within-section coefficient of variation of the ligand-supply term (computed per section, then the median; distinct from
#       the coefficient of variation over pooled sections); correlation of the ligand-supply term with the 'pure sender density field' Σ_i k(d_ij) (containing no ligand expression); correlation of activity with receptor expression
#       computed only within receptor-positive spots (as for Stereo-seq).
# Input: Visium count cache from 07; analysis input from 08 (including RCTD weights); decoys from 09/09b; per-type-pair results from 10 (target lists and 1/d R²).
# Output: DATA_DIR/derived/21_pairs/ (per-type-pair caches, resumable); DATA_DIR/derived/21_visium_diffusion.rds;
#       result tables and supplementary figure figS7_forest_baselines (600 dpi PNG + PDF) under PROJ_DIR/results/21_visium_diffusion/; log.
# Environment: Windows + RStudio. Run the whole script with the Source button. Run time about 2 hours (about 17,000 random forests); a rerun after interruption skips completed type pairs.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "21_visium_diffusion")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
PAIR_DIR <- file.path(DERIVED_DIR, "21_pairs")
PAIR10_DIR <- file.path(DERIVED_DIR, "10_pairs")   # per-type-pair results of script 10 (target lists and R² under the 1/d kernel)

VIS_FILE   <- file.path(DERIVED_DIR, "07_visium_counts.rds")
INPUT_FILE <- file.path(DERIVED_DIR, "08_analysis_input.rds")
DECOY_FILE <- file.path(DERIVED_DIR, "09_decoy_scores.rds")
HOMO_FILE  <- file.path(DERIVED_DIR, "09b_homophilic.rds")
OUT_FILE   <- file.path(DERIVED_DIR, "21_visium_diffusion.rds")
LAMBDA     <- 100        # characteristic length of the diffusion-degradation kernel (µm), as in 09/14
TRUNC      <- 600        # kernel truncation distance (µm)

N_EACH       <- 2          # decoys per type: 2 each of receptor-swapped, ligand-swapped and expression-matched
N_DECOY_EACH <- 3 * N_EACH # decoys per real pair
MAX_TG       <- 50         # as in script 10; the actual target lists are taken directly from the results of 10, ensuring target-by-target paired comparisons
N_TREES      <- 500
MTRY_DEFAULT <- 10         # stMLnet defaults when parameters are not tuned automatically
NODE_SIZE    <- 5
SEED         <- 20260914
N_THREADS    <- max(1L, parallel::detectCores() - 2L)

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, OUT_DIR, DERIVED_DIR, PAIR_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "21_visium_diffusion_%Y%m%d_%H%M%S.log"))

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
for (p in c("Matrix", "ranger", "ggplot2", "patchwork")) {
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
for (f in c(VIS_FILE, INPUT_FILE, DECOY_FILE, HOMO_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f, "（需先运行 07、08、09、09b）")
  }
}
if (!dir.exists(PAIR10_DIR) || !length(list.files(PAIR10_DIR, pattern = "^10_.*\\.rds$"))) {
  stop("找不到 10 号脚本的逐类型对结果目录：", PAIR10_DIR, "（需先运行 10）")
}

SETTINGS <- paste0("design=replacement+composition;kernel=K0;lambda=", LAMBDA, ";trunc=", TRUNC, ";ndecoy=", N_DECOY_EACH, ";trees=", N_TREES,
                   ";mtry=", MTRY_DEFAULT, ";node=", NODE_SIZE, ";seed=", SEED)

# =============================================================================
# Part 1: data and decoys (as in script 10)
# =============================================================================
log_msg("==== 第一部分：数据与诱饵 ====")
inp <- readRDS(INPUT_FILE)
m <- inp$meta
nets <- inp$networks$main
W <- inp$W
rm(inp)
invisible(gc())
check(is.matrix(W) && nrow(W) == nrow(m) && ncol(W) == 7, "RCTD 权重矩阵为斑点 x 7 类")
check(all(abs(rowSums(W) - 1) < 1e-6), "每斑点 RCTD 权重之和为 1")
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
  rs <- head(nc[nc$lig == E$ligand[i], c("lig", "rec")], N_EACH)
  ls_ <- head(nc[nc$rec == E$receptor[i] & nc$lig != E$ligand[i], c("lig", "rec")], N_EACH)
  mt <- head(d[d$type == "matched", c("lig", "rec")], N_DECOY_EACH - nrow(rs) - nrow(ls_))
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
COMP <- W                                                   # composition baseline features: the 7 RCTD weights
colnames(COMP) <- paste0("W_", colnames(W))
DEPTH <- matrix(log(m$nUMI), ncol = 1, dimnames = list(NULL, "log_nUMI"))   # depth baseline: log total count only (normalised sparse targets are almost deterministically related to depth)

k_stml <- function(D) 1 / pmax(D, 1)
k_diff <- function(D) ifelse(D > 0 & D <= TRUNC, besselK(pmax(D, 1e-9) / LAMBDA, 0), 0)
sp_cor <- function(a, b) {
  if (length(a) < 10 || sd(a) == 0 || sd(b) == 0) return(NA_real_)
  suppressWarnings(cor(a, b, method = "spearman"))
}
feat_table <- function(ie) {
  do.call(rbind, lapply(ie, function(i) {
    pr <- rbind(data.frame(lig = E$ligand[i], rec = E$receptor[i], dtype = "real"),
                data.frame(lig = dlist[[i]]$lig, rec = dlist[[i]]$rec, dtype = dlist[[i]]$dtype))
    pr$edge <- E$edge[i]
    pr$set <- seq_len(nrow(pr)) - 1L
    pr$id <- paste0(pr$lig, "|", pr$rec, "|", E$edge[i], "|set", pr$set)
    pr
  }))
}
fit_rf <- function(dat, y) {
  dat <- dat[, apply(dat, 2, sd) > 0, drop = FALSE]
  if (ncol(dat) < 1) return(NULL)
  df <- data.frame(scale(dat), Target = as.numeric(scale(y)))
  colnames(df) <- c(paste0("F", seq_len(ncol(dat))), "Target")
  fit <- ranger::ranger(Target ~ ., data = df, num.trees = N_TREES, mtry = min(MTRY_DEFAULT, ncol(dat)),
                        min.node.size = NODE_SIZE, splitrule = "variance", importance = "permutation",
                        seed = 2021, num.threads = N_THREADS)
  list(r2 = fit$r.squared, im = setNames(as.numeric(fit$variable.importance[colnames(df)[seq_len(ncol(dat))]]), colnames(dat)), n_feat = ncol(dat))
}

pairs <- unique(E[, c("sender", "receiver")])
pairs <- pairs[order(pairs$receiver, pairs$sender), ]

# =============================================================================
# Part 2: per type pair - activities under both kernels, additional mechanism metrics, diffusion-kernel replacement forests, composition baseline forests
# =============================================================================
log_msg("==== 第二部分：逐类型对计算 ====")
run_pair <- function(k, r) {
  set.seed(SEED)
  ie <- which(E$sender == k & E$receiver == r)
  ft <- feat_table(ie)
  stopifnot(!anyDuplicated(ft$id))
  recv_rows <- which(niche == r)
  ligs <- unique(ft$lig)
  recs <- unique(ft$rec)
  A <- list()
  for (kn in c("stMLnet_1/d", "diffusion_K0")) A[[kn]] <- matrix(0, length(recv_rows), nrow(ft), dimnames = list(NULL, ft$id))
  Rx <- matrix(0, length(recv_rows), length(recs), dimnames = list(NULL, recs))
  mech <- list()
  for (s in secs) {
    jr <- recv_rows[sec[recv_rows] == s]
    js <- which(niche == k & sec == s)
    if (!length(jr) || !length(js)) next
    D <- sqrt(outer(m$x_um[js], m$x_um[jr], "-")^2 + outer(m$y_um[js], m$y_um[jr], "-")^2)
    L <- as.matrix(X[js, ligs, drop = FALSE])
    Rm <- as.matrix(X[jr, recs, drop = FALSE])
    pos <- match(jr, recv_rows)
    Rx[pos, ] <- Rm
    for (kn in c("stMLnet_1/d", "diffusion_K0")) {
      K <- if (kn == "stMLnet_1/d") k_stml(D) else k_diff(D)
      LS <- crossprod(K, L)                                   # receivers x ligands: ligand-supply term
      dens <- colSums(K)                                      # pure sender density field: Σ_i k(d_ij), no ligand expression
      A[[kn]][pos, ] <- Rm[, ft$rec, drop = FALSE] * LS[, ft$lig, drop = FALSE]
      if (length(jr) >= 10) {
        for (e in unique(ft$edge)) {
          i0 <- which(ft$edge == e & ft$set == 0)
          ls0 <- LS[, ft$lig[i0]]
          r0 <- Rm[, ft$rec[i0]]
          rp <- r0 > 0
          mech[[length(mech) + 1]] <- data.frame(
            kernel = kn, cp = paste(k, r, sep = "-"), edge = e, section = s, n_recv = length(jr), n_rec_pos = sum(rp),
            cv_supply_section = if (mean(ls0) > 0) sd(ls0) / mean(ls0) else NA_real_,
            rho_supply_density = sp_cor(ls0, dens),
            rho_activity_receptor_pos = if (sum(rp) >= 10) sp_cor(r0[rp] * ls0[rp], r0[rp]) else NA_real_)
        }
      }
    }
  }
  # target lists and out-of-bag R² of each set under the 1/d kernel: taken directly from the results of script 10, ensuring target-by-target comparability
  r10 <- readRDS(file.path(PAIR10_DIR, paste0("10_", k, "_", r, ".rds")))$res
  if (!length(r10) || !nrow(r10)) return(list(mech = do.call(rbind, mech), rf = data.frame(), n_tg = 0L))
  tgs <- sort(unique(r10$Target))
  r2_10 <- unique(r10[, c("Target", "set", "r2_oob")])
  res <- list()
  for (g in tgs) {
    y <- as.numeric(X[recv_rows, g])
    keep <- if (sum(y == 0) > 1) which(y != 0) else seq_along(y)
    if (length(keep) < 50) next
    edges_g <- unique(r10$edge[r10$Target == g])
    cols0 <- ft$id[ft$edge %in% edges_g & ft$set == 0]
    rows <- list()
    # (A) diffusion-kernel replacement forests: set 0 real, set j replaces every real pair by its j-th decoy
    for (st in 0:N_DECOY_EACH) {
      cols <- ft$id[ft$edge %in% edges_g & ft$set == st]
      fit <- fit_rf(A[["diffusion_K0"]][keep, cols, drop = FALSE], y[keep])
      if (is.null(fit)) next
      rows[[length(rows) + 1]] <- data.frame(Target = g, model = "diffusion", set = st, r2 = fit$r2, n_feat = fit$n_feat)
    }
    # (B) composition baseline, composition + real pairs (1/d), composition + real pairs (diffusion kernel)
    fitC <- fit_rf(COMP[recv_rows[keep], , drop = FALSE], y[keep])
    fitD <- fit_rf(DEPTH[recv_rows[keep], , drop = FALSE], y[keep])
    fitC1 <- fit_rf(cbind(COMP[recv_rows[keep], , drop = FALSE], A[["stMLnet_1/d"]][keep, cols0, drop = FALSE]), y[keep])
    fitC2 <- fit_rf(cbind(COMP[recv_rows[keep], , drop = FALSE], A[["diffusion_K0"]][keep, cols0, drop = FALSE]), y[keep])
    # controls: composition + decoy activities (1/d; set 3 = every real pair replaced by its first ligand-swapped decoy, set 5 = first expression-matched decoy)
    colsL <- ft$id[ft$edge %in% edges_g & ft$set == 3]
    colsM <- ft$id[ft$edge %in% edges_g & ft$set == 5]
    fitCL <- fit_rf(cbind(COMP[recv_rows[keep], , drop = FALSE], A[["stMLnet_1/d"]][keep, colsL, drop = FALSE]), y[keep])
    fitCM <- fit_rf(cbind(COMP[recv_rows[keep], , drop = FALSE], A[["stMLnet_1/d"]][keep, colsM, drop = FALSE]), y[keep])
    for (nm in c("composition", "depth", "composition+real_1/d", "composition+real_K0", "composition+swapL_1/d", "composition+matched_1/d")) {
      fit <- switch(nm, composition = fitC, depth = fitD, "composition+real_1/d" = fitC1, "composition+real_K0" = fitC2,
                    "composition+swapL_1/d" = fitCL, "composition+matched_1/d" = fitCM)
      if (is.null(fit)) next
      rows[[length(rows) + 1]] <- data.frame(Target = g, model = nm, set = NA_integer_, r2 = fit$r2, n_feat = fit$n_feat)
    }
    # R² of script 10 under the 1/d kernel (real set and each decoy set) recorded alongside
    r2g <- r2_10[r2_10$Target == g, ]
    rows[[length(rows) + 1]] <- data.frame(Target = g, model = "stMLnet_1/d", set = r2g$set, r2 = r2g$r2_oob, n_feat = NA_integer_)
    out <- do.call(rbind, rows)
    out$n_spots <- length(keep)
    res[[g]] <- out
  }
  rf <- do.call(rbind, res)
  rf$cp <- paste(k, r, sep = "-")
  list(mech = do.call(rbind, mech), rf = rf, n_tg = length(tgs))
}

for (p in seq_len(nrow(pairs))) {
  k <- pairs$sender[p]
  r <- pairs$receiver[p]
  f <- file.path(PAIR_DIR, paste0("21_", k, "_", r, ".rds"))
  if (file.exists(f) && identical(readRDS(f)$settings, SETTINGS)) {
    log_msg("  ", k, "→", r, " 已完成，跳过")
    next
  }
  t0 <- Sys.time()
  out <- run_pair(k, r)
  saveRDS(list(mech = out$mech, rf = out$rf, settings = SETTINGS), f)
  log_msg("  ", k, "→", r, "：靶基因 ", out$n_tg, " 个，森林 ", if (length(out$rf)) sum(out$rf$model != "stMLnet_1/d") else 0L,
          " 个，用时 ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
  rm(out)
  invisible(gc())
}

# =============================================================================
# Part 3: summary
# =============================================================================
log_msg("==== 第三部分：汇总 ====")
lab <- c(swap_receptor = "换受体", swap_ligand = "换配体", matched = "表达匹配")
set_type <- c("real", rep("swap_receptor", N_EACH), rep("swap_ligand", N_EACH), rep("matched", N_EACH))
mech <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(p) readRDS(file.path(PAIR_DIR, paste0("21_", pairs$sender[p], "_", pairs$receiver[p], ".rds")))$mech))
rf <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(p) readRDS(file.path(PAIR_DIR, paste0("21_", pairs$sender[p], "_", pairs$receiver[p], ".rds")))$rf))
check(nrow(mech) > 0 && nrow(rf) > 0, "有可汇总的结果")

# (C) additional mechanism metrics: median across sections within each edge first, then summarised across edges
med_na <- function(v) if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE)
me <- aggregate(cbind(cv_supply_section, rho_supply_density, rho_activity_receptor_pos) ~ kernel + cp + edge, mech, med_na, na.action = na.pass)
q <- function(v) { v <- v[is.finite(v)]; c(n = length(v), median = median(v), q25 = unname(quantile(v, 0.25)), q75 = unname(quantile(v, 0.75))) }
msum <- list()
for (kn in c("stMLnet_1/d", "diffusion_K0")) {
  d <- me[me$kernel == kn, ]
  for (mt in c("cv_supply_section", "rho_supply_density", "rho_activity_receptor_pos")) {
    msum[[paste(kn, mt)]] <- data.frame(kernel = kn, metric = mt, t(q(d[[mt]])))
  }
}
msum <- do.call(rbind, msum)
rownames(msum) <- NULL
log_msg("---- 机制补充指标（每条边先对切片取中位数；n = 有估计值的边数）")
for (mt in c("cv_supply_section", "rho_supply_density", "rho_activity_receptor_pos")) {
  a <- msum[msum$metric == mt & msum$kernel == "stMLnet_1/d", ]
  b <- msum[msum$metric == mt & msum$kernel == "diffusion_K0", ]
  log_msg("  ", mt, "：1/d 核中位数 ", round(a$median, 3), " [", round(a$q25, 3), ", ", round(a$q75, 3), "]（n = ", a$n, "）；扩散核 ",
          round(b$median, 3), " [", round(b$q25, 3), ", ", round(b$q75, 3), "]（n = ", b$n, "）")
}

# (A) diffusion-kernel replacement forests: same tests as in 10
sign_cp <- function(d, label) {
  cpm <- tapply(d$delta, d$cp, median)
  st <- binom.test(sum(cpm > 0), max(1, sum(cpm != 0)))
  log_msg("  ", label, "：ΔR² 中位数 ", signif(median(d$delta), 3), "；真实组更高的模型占 ", round(mean(d$delta > 0), 3),
          "；类型对层面真实组更高 ", sum(cpm > 0), " / ", length(cpm), "，符号检验 p = ", signif(st$p.value, 3))
  data.frame(n_models = nrow(d), delta_median = median(d$delta), frac_real_higher = mean(d$delta > 0), n_cp = length(cpm),
             cp_real_higher = sum(cpm > 0), sign_p = st$p.value)
}
rsum <- list()
for (kn in c("stMLnet_1/d", "diffusion")) {
  d <- rf[rf$model == kn & !is.na(rf$set), ]
  w <- reshape(d[, c("cp", "Target", "set", "r2")], idvar = c("cp", "Target"), timevar = "set", direction = "wide")
  w <- w[!is.na(w$r2.0), ]
  log_msg("---- 替换设计，", kn, " 核：", nrow(w), " 个靶基因模型，", length(unique(w$cp)), " 个类型对；真实组袋外 R² 中位数 ", round(median(w$r2.0), 3))
  for (tp in c("swap_receptor", "swap_ligand", "matched")) {
    sc <- intersect(paste0("r2.", which(set_type == tp) - 1), names(w))
    dlt <- w$r2.0 - rowMeans(w[, sc, drop = FALSE], na.rm = TRUE)
    ok <- is.finite(dlt)
    rsum[[paste(kn, tp)]] <- cbind(kernel = kn, decoy_type = tp, sign_cp(data.frame(cp = w$cp[ok], delta = dlt[ok]), paste0("对", lab[tp], "诱饵组")))
  }
}
rsum <- do.call(rbind, rsum)
rownames(rsum) <- NULL

# (B) composition baseline: target-by-target paired comparison
wide <- function(models) {
  d <- rf[rf$model %in% models & (is.na(rf$set) | rf$set == 0), c("cp", "Target", "model", "r2")]
  w <- reshape(d, idvar = c("cp", "Target"), timevar = "model", direction = "wide")
  names(w) <- sub("^r2\\.", "", names(w))
  w
}
wb <- wide(c("stMLnet_1/d", "diffusion", "composition", "depth", "composition+real_1/d", "composition+real_K0", "composition+swapL_1/d", "composition+matched_1/d"))
wb <- wb[complete.cases(wb), ]
log_msg("---- 构成基线（", nrow(wb), " 个靶基因，", length(unique(wb$cp)), " 个类型对）：袋外 R² 中位数——stMLnet 真实配对（1/d）",
        round(median(wb[["stMLnet_1/d"]]), 3), "；扩散核真实配对 ", round(median(wb$diffusion), 3), "；仅 7 个构成权重 ", round(median(wb$composition), 3),
        "；仅 log 总计数 ", round(median(wb$depth), 3), "；构成 + 真实配对（1/d）", round(median(wb[["composition+real_1/d"]]), 3),
        "；构成 + 真实配对（扩散核）", round(median(wb[["composition+real_K0"]]), 3))
bsum <- list()
bsum[["comp_vs_stml"]] <- cbind(comparison = "composition − stMLnet_real_1/d", sign_cp(data.frame(cp = wb$cp, delta = wb$composition - wb[["stMLnet_1/d"]]), "构成基线 − stMLnet 真实配对森林"))
bsum[["gain_1d"]] <- cbind(comparison = "composition+real_1/d − composition", sign_cp(data.frame(cp = wb$cp, delta = wb[["composition+real_1/d"]] - wb$composition), "加入真实配对活性（1/d）后的 R² 增益"))
bsum[["gain_K0"]] <- cbind(comparison = "composition+real_K0 − composition", sign_cp(data.frame(cp = wb$cp, delta = wb[["composition+real_K0"]] - wb$composition), "加入真实配对活性（扩散核）后的 R² 增益"))
bsum[["gain_swapL"]] <- cbind(comparison = "composition+swapL_1/d − composition", sign_cp(data.frame(cp = wb$cp, delta = wb[["composition+swapL_1/d"]] - wb$composition), "加入换配体诱饵活性（1/d）后的 R² 增益"))
bsum[["gain_matched"]] <- cbind(comparison = "composition+matched_1/d − composition", sign_cp(data.frame(cp = wb$cp, delta = wb[["composition+matched_1/d"]] - wb$composition), "加入表达匹配诱饵活性（1/d）后的 R² 增益"))
bsum[["real_vs_swapL"]] <- cbind(comparison = "composition+real_1/d − composition+swapL_1/d", sign_cp(data.frame(cp = wb$cp, delta = wb[["composition+real_1/d"]] - wb[["composition+swapL_1/d"]]), "构成 + 真实配对 vs 构成 + 换配体诱饵"))
bsum[["real_vs_matched"]] <- cbind(comparison = "composition+real_1/d − composition+matched_1/d", sign_cp(data.frame(cp = wb$cp, delta = wb[["composition+real_1/d"]] - wb[["composition+matched_1/d"]]), "构成 + 真实配对 vs 构成 + 表达匹配诱饵"))
bsum <- do.call(rbind, bsum)
rownames(bsum) <- NULL

write.csv(msum, file.path(OUT_DIR, "21_mechanism_summary.csv"), row.names = FALSE)
write.csv(me, file.path(OUT_DIR, "21_mechanism_per_edge.csv"), row.names = FALSE)
write.csv(rsum, file.path(OUT_DIR, "21_replacement_summary.csv"), row.names = FALSE)
write.csv(bsum, file.path(OUT_DIR, "21_composition_summary.csv"), row.names = FALSE)
write.csv(rf, file.path(OUT_DIR, "21_r2_per_model.csv"), row.names = FALSE)
# =============================================================================
# Part 4: supplementary figure figS7_forest_baselines (600 dpi PNG + PDF)
# =============================================================================
log_msg("==== 第四部分：补充图 ====")
th <- theme_classic(base_size = 8) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 7.5),
        legend.key.size = unit(3, "mm"), legend.title = element_text(size = 7), legend.text = element_text(size = 6.5),
        plot.tag = element_text(face = "bold", size = 10))
th_rot <- theme(axis.text.x = element_text(angle = 40, hjust = 1, vjust = 1))
MOD_LAB <- c("stMLnet_1/d" = "Real pairs, 1/d (stMLnet)", diffusion = "Real pairs, diffusion",
             composition = "Composition only (7 RCTD weights)", depth = "Depth only (log total UMI)",
             "composition+real_1/d" = "Composition + real, 1/d", "composition+real_K0" = "Composition + real, diffusion",
             "composition+swapL_1/d" = "Composition + ligand-swapped, 1/d", "composition+matched_1/d" = "Composition + matched genes, 1/d")
wl <- do.call(rbind, lapply(names(MOD_LAB), function(mn) data.frame(model = mn, r2 = wb[[mn]], cp = wb$cp)))
wl$model <- factor(wl$model, levels = names(MOD_LAB))
pA <- ggplot(wl, aes(model, r2)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_boxplot(fill = "#DDE3EE", outlier.size = 0.2, linewidth = 0.25, width = 0.6) +
  scale_x_discrete(labels = MOD_LAB) +
  labs(x = NULL, y = "Out-of-bag R\u00b2 per target", title = paste0("AD cortex, ", nrow(wb), " targets in ", length(unique(wb$cp)), " cell-type pairs")) +
  th + th_rot + theme(plot.title = element_text(size = 7.5, face = "bold"))
DEC_COL <- c(swap_ligand = "#D55E00", swap_receptor = "#0072B2", matched = "#009E73")
DEC_SHORT <- c(swap_ligand = "Ligand\nswap", swap_receptor = "Receptor\nswap", matched = "Matched\ngenes")
cpd <- list()
for (kn in c("stMLnet_1/d", "diffusion")) {
  d <- rf[rf$model == kn & !is.na(rf$set), ]
  w <- reshape(d[, c("cp", "Target", "set", "r2")], idvar = c("cp", "Target"), timevar = "set", direction = "wide")
  w <- w[!is.na(w$r2.0), ]
  for (tp in names(DEC_COL)) {
    sc <- intersect(paste0("r2.", which(set_type == tp) - 1), names(w))
    dlt <- w$r2.0 - rowMeans(w[, sc, drop = FALSE], na.rm = TRUE)
    ok <- is.finite(dlt)
    cpm <- tapply(dlt[ok], w$cp[ok], median)
    rr <- rsum[rsum$kernel == kn & rsum$decoy_type == tp, ]
    check(nrow(rr) == 1 && rr$cp_real_higher == sum(cpm > 0), paste0(kn, " / ", tp, "：图中类型对数与汇总一致（", sum(cpm > 0), " / ", length(cpm), "）"))
    cpd[[paste(kn, tp)]] <- data.frame(kernel = kn, decoy_type = tp, delta = as.numeric(cpm),
                                       label = sprintf("%d/%d\np=%s", rr$cp_real_higher, rr$n_cp, signif(rr$sign_p, 2)))
  }
}
cpd <- do.call(rbind, cpd)
cpd$kernel <- factor(cpd$kernel, levels = c("stMLnet_1/d", "diffusion"))
cpd$decoy_type <- factor(cpd$decoy_type, levels = names(DEC_COL))
lab_b <- unique(cpd[, c("kernel", "decoy_type", "label")])
lab_b$y <- max(cpd$delta) * 1.3
set.seed(1)
pB <- ggplot(cpd, aes(decoy_type, delta, colour = decoy_type)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_jitter(width = 0.15, size = 0.9, show.legend = FALSE) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "black", show.legend = FALSE) +
  geom_text(data = lab_b, aes(decoy_type, y, label = label), size = 1.8, colour = "#333333", inherit.aes = FALSE) +
  facet_wrap(~kernel, labeller = labeller(kernel = c("stMLnet_1/d" = "1/d kernel", diffusion = "Diffusion kernel"))) +
  scale_colour_manual(values = DEC_COL) + scale_x_discrete(labels = DEC_SHORT) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.25))) +
  labs(x = NULL, y = "Median \u0394R\u00b2 per cell-type pair\n(real \u2212 decoy)") + th
KER_COL <- c("stMLnet_1/d" = "#7F7F7F", diffusion_K0 = "#CC79A7")
ml <- do.call(rbind, lapply(c("cv_supply_section", "rho_supply_density", "rho_activity_receptor_pos"), function(mt) {
  data.frame(kernel = me$kernel, metric = mt, value = me[[mt]])
}))
ml <- ml[is.finite(ml$value), ]
ml$kernel <- factor(ml$kernel, levels = names(KER_COL))
ml$metric <- factor(ml$metric, levels = c("cv_supply_section", "rho_supply_density", "rho_activity_receptor_pos"),
                    labels = c("CV of ligand supply\nwithin section", "\u03c1(ligand supply,\nsender density)", "\u03c1(activity, receptor)\nreceptor-positive spots"))
pC <- ggplot(ml, aes(kernel, value, fill = kernel)) +
  geom_violin(width = 0.7, colour = "#333333", linewidth = 0.25, scale = "width", show.legend = FALSE) +
  geom_boxplot(width = 0.14, outlier.size = 0.3, fill = "white", linewidth = 0.25, show.legend = FALSE) +
  facet_wrap(~metric, scales = "free_y") +
  scale_fill_manual(values = KER_COL) + scale_x_discrete(labels = c("1/d", "Diffusion")) +
  labs(x = NULL, y = "Per edge (median across sections)") + th
figS7 <- (pA | pB) / pC + plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = "a")
ggsave(file.path(OUT_DIR, "figS7_forest_baselines.png"), figS7, width = 180, height = 170, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUT_DIR, "figS7_forest_baselines.pdf"), figS7, width = 180, height = 170, units = "mm", device = cairo_pdf)
log_msg("已保存：figS7_forest_baselines.png / .pdf（180 x 170 mm，600 dpi）")

saveRDS(list(mech = mech, mech_edge = me, mech_summary = msum, rf = rf, replacement_summary = rsum, composition_summary = bsum, settings = SETTINGS), OUT_FILE)
log_msg("结果已保存：", OUT_FILE)
log_msg("21 号脚本完成")
log_close()
