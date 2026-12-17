# =============================================================================
# 13_power_spikein.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: positive control and detection power. Scripts 10 and 12 found that replacing stMLnet's real ligand-receptor pairs by decoys leaves the models'
#       explanatory power for targets (out-of-bag R²) and feature importance unchanged. This script asks: 'if a pair-specific signal really existed, could this replacement test
#       detect it, and how small an effect could it detect?'
# Approach (inject a known effect into the real data structure):
#   for each target, choose one upstream real ligand-receptor pair e at random and take the standardised stMLnet activity (receptor x Σ ligand / max(d, 1))
#   z_e as the signal; only in spots where the target is non-zero, set expression to y + δ · sd(y) · z_e (leaving the samples stMLnet keeps after dropping zeros unchanged),
#   δ = sqrt(r / (1 - r)), where r is the approximate fraction of variance due to the injected effect: 0, 0.5%, 1%, 2%, 5%, 10%, 20%.
#   Then as in scripts 10 and 12: random forests for the real set and the 6 decoy sets (2 each of receptor-swapped, ligand-swapped and expression-matched),
#   comparing out-of-bag R² (sign test with cell-type pairs as independent units) and the importance of the injected pair. r = 0 is the calibration under the null.
#   Note: receptor-swapped decoys share the ligand supply with the injected pair and ligand-swapped decoys share the receptor, so they 'take' part of the injected signal;
#   power against these two decoy types is therefore inherently lower than against expression-matched decoys - exactly the difficulty a test of pair specificity should face.
# Data: (1) AD cortex Visium (same networks, activities, decoys and random-forest settings as script 10);
#       (2) stMLnet authors' tutorial data (the 7 activity sets computed by the authors' getCPSiganlActivity are read directly from script 12).
# Random forests: settings of stMLnet runRFModel with AutoPara = FALSE (500 trees, mtry = min(10, number of features), minimum node size 5,
#   variance splitting, permutation importance, seed 2021; spots where the target is 0 removed, constant features removed, standardised). Script 12 used, on the tutorial data,
#   the authors' default AutoPara = TRUE (caret tuning); the power analysis needs about 12,000 models, for which tuning is infeasible,
#   so both datasets use fixed parameters, as stated in the results.
# Input: outputs of 07, 08, 09 and 09b (AD); DATA_DIR/derived/12_demo_work/activity/ from script 12 (tutorial data).
# Output: DATA_DIR/derived/13_power.rds; DATA_DIR/derived/13_units/ (per-type-pair caches);
#       PROJ_DIR/results/13_power/13_power_summary.csv and others; log.
# Environment: Windows + RStudio. Run the whole script with the Source button; about 2-3 hours; a rerun after interruption skips completed type pairs.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "13_power")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
PAIR_DIR <- file.path(DERIVED_DIR, "13_units")
DEMO_ACT_DIR <- file.path(DERIVED_DIR, "12_demo_work", "activity")

VIS_FILE   <- file.path(DERIVED_DIR, "07_visium_counts.rds")
INPUT_FILE <- file.path(DERIVED_DIR, "08_analysis_input.rds")
DECOY_FILE <- file.path(DERIVED_DIR, "09_decoy_scores.rds")
HOMO_FILE  <- file.path(DERIVED_DIR, "09b_homophilic.rds")
OUT_FILE   <- file.path(DERIVED_DIR, "13_power.rds")

N_EACH       <- 2          # decoys per type: 2 each of receptor-swapped, ligand-swapped and expression-matched
N_DECOY_EACH <- 3 * N_EACH # decoys per real pair
MAX_TG       <- 10         # AD: targets sampled per cell-type pair (26 pairs x 10 x 7 levels x 7 sets = about 12,700 random forests)
R_INJ        <- c(0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2)   # approximate fraction of target variance due to the injected effect
MIN_SPOTS    <- 50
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
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "13_power_%Y%m%d_%H%M%S.log"))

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
for (p in c("Matrix", "ranger")) {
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
for (f in c(VIS_FILE, INPUT_FILE, DECOY_FILE, HOMO_FILE, DEMO_ACT_DIR)) {
  if (!file.exists(f)) {
    stop("找不到输入：", f, "（需先运行 07、08、09、09b 与 12）")
  }
}
SETTINGS <- paste0("rinj=", paste(R_INJ, collapse = ","), ";maxtg=", MAX_TG, ";ndecoy=", N_DECOY_EACH, ";trees=", N_TREES,
                   ";mtry=", MTRY_DEFAULT, ";node=", NODE_SIZE, ";seed=", SEED)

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
set_type <- c("real", rep("swap_receptor", N_EACH), rep("swap_ligand", N_EACH), rep("matched", N_EACH))

# same model as stMLnet runRFModel (AutoPara = FALSE); F is spots x features, y is target expression
fit_rf <- function(F, y) {
  keep <- if (sum(y == 0) > 1) which(y != 0) else seq_along(y)
  if (length(keep) < MIN_SPOTS) return(NULL)
  dat <- F[keep, , drop = FALSE]
  dat <- dat[, apply(dat, 2, sd) > 0, drop = FALSE]
  if (ncol(dat) < 2) return(NULL)
  df <- data.frame(scale(dat), Target = as.numeric(scale(y[keep])))
  colnames(df) <- c(paste0("LR", seq_len(ncol(dat))), "Target")
  fit <- ranger::ranger(Target ~ ., data = df, num.trees = N_TREES, mtry = min(MTRY_DEFAULT, ncol(dat)),
                        min.node.size = NODE_SIZE, splitrule = "variance", importance = "permutation",
                        seed = 2021, num.threads = N_THREADS)
  im <- fit$variable.importance[colnames(df)[seq_len(ncol(dat))]]
  names(im) <- colnames(dat)
  list(r2 = fit$r.squared, im_norm = if (sum(im) != 0) im / sum(im) else im * NA)
}

# inject δ · sd(y) · z into spots where the target is non-zero
inject <- function(y, a, r) {
  if (r == 0) return(y)
  nz <- which(y != 0)
  z <- a[nz]
  if (sd(z) == 0) return(NULL)
  z <- (z - mean(z)) / sd(z)
  y[nz] <- y[nz] + sqrt(r / (1 - r)) * sd(y[nz]) * z
  y
}

# one target, one injection strength: 7 sets of models
# F_list[[s + 1]]: feature matrix of set s (columns correspond one to one to the real set); inj_col: column name of the injected pair in the real set;
# col_map: vector of length 7, the column in set s at the same position as the injected pair
run_target <- function(F_list, y, inj_col, col_map, r) {
  y2 <- inject(y, F_list[[1]][, inj_col], r)
  if (is.null(y2)) return(NULL)
  do.call(rbind, lapply(seq_along(F_list), function(i) {
    f <- fit_rf(F_list[[i]], y2)
    if (is.null(f)) return(NULL)
    data.frame(set = i - 1, r2 = f$r2,
               im_inj = if (col_map[i] %in% names(f$im_norm)) unname(f$im_norm[col_map[i]]) else NA_real_)
  }))
}

# =============================================================================
# Part 3: AD data
# =============================================================================
log_msg("==== 第三部分：AD 数据 ====")
pairs <- unique(E[, c("sender", "receiver")])
pairs <- pairs[order(pairs$receiver, pairs$sender), ]

ad_pair <- function(k, r) {
  set.seed(SEED)
  nt <- nets[[r]][[paste(k, r, sep = "-")]]
  ie <- which(E$sender == k & E$receiver == r)
  lk <- merge(merge(data.frame(Ligand = nt$LigRec$source, Receptor = nt$LigRec$target),
                    data.frame(Receptor = nt$RecTF$source, TF = nt$RecTF$target), by = "Receptor"),
              data.frame(TF = nt$TFTar$source, Target = nt$TFTar$target), by = "TF")
  lk <- unique(lk[, c("Ligand", "Receptor", "Target")])
  lk <- lk[lk$Target %in% colnames(X), ]
  lk$edge <- E$edge[ie][match(paste(lk$Ligand, lk$Receptor), paste(E$ligand[ie], E$receptor[ie]))]
  lk <- lk[!is.na(lk$edge), ]
  n_up <- tapply(lk$edge, lk$Target, function(v) length(unique(v)))
  tgs <- sort(names(n_up)[n_up > 1])
  if (!length(tgs)) return(NULL)
  if (length(tgs) > MAX_TG) tgs <- sort(sample(tgs, MAX_TG))
  ft <- do.call(rbind, lapply(ie, function(i) {
    pr <- rbind(data.frame(lig = E$ligand[i], rec = E$receptor[i], dtype = "real"),
                data.frame(lig = dlist[[i]]$lig, rec = dlist[[i]]$rec, dtype = dlist[[i]]$dtype))
    pr$edge <- E$edge[i]
    pr$set <- seq_len(nrow(pr)) - 1L
    pr$id <- paste0(pr$lig, "|", pr$rec, "|", E$edge[i], "|set", pr$set)
    pr
  }))
  # activity: exactly as in script 10 (per section, receptor x Σ ligand / max(d, 1))
  recv_rows <- which(niche == r)
  A <- matrix(0, length(recv_rows), nrow(ft), dimnames = list(NULL, ft$id))
  for (s in secs) {
    jr <- recv_rows[sec[recv_rows] == s]
    js <- which(niche == k & sec == s)
    if (!length(jr) || !length(js)) next
    D <- sqrt(outer(m$x_um[js], m$x_um[jr], "-")^2 + outer(m$y_um[js], m$y_um[jr], "-")^2)
    Kinv <- 1 / pmax(D, 1)
    L <- as.matrix(X[js, unique(ft$lig), drop = FALSE])
    Rm <- as.matrix(X[jr, unique(ft$rec), drop = FALSE])
    LS <- crossprod(Kinv, L)
    A[match(jr, recv_rows), ] <- Rm[, ft$rec, drop = FALSE] * LS[, ft$lig, drop = FALSE]
  }
  res <- list()
  for (g in tgs) {
    y <- as.numeric(X[recv_rows, g])
    edges_g <- unique(lk$edge[lk$Target == g])
    F_list <- lapply(0:N_DECOY_EACH, function(st) A[, ft$id[ft$edge %in% edges_g & ft$set == st], drop = FALSE])
    # injected pair: chosen at random (fixed seed) among upstream real pairs whose activity is not constant over non-zero spots
    nz <- which(y != 0)
    ok_e <- edges_g[vapply(edges_g, function(e) sd(A[nz, ft$id[ft$edge == e & ft$set == 0]]) > 0, logical(1))]
    if (!length(ok_e) || length(nz) < MIN_SPOTS) next
    e_inj <- ok_e[sample.int(length(ok_e), 1)]
    col_map <- vapply(0:N_DECOY_EACH, function(st) ft$id[ft$edge == e_inj & ft$set == st], character(1))
    for (rr in R_INJ) {
      out <- run_target(F_list, y, col_map[1], col_map, rr)
      if (is.null(out)) next
      out$Target <- g
      out$edge_inj <- e_inj
      out$r_inj <- rr
      out$dtype_inj <- ft$dtype[match(col_map[out$set + 1], ft$id)]
      res[[paste(g, rr)]] <- out
    }
  }
  out <- do.call(rbind, res)
  if (is.null(out)) return(NULL)
  out$cp <- paste(k, r, sep = "-")
  out
}

for (p in seq_len(nrow(pairs))) {
  k <- pairs$sender[p]
  r <- pairs$receiver[p]
  f <- file.path(PAIR_DIR, paste0("13_AD_", k, "_", r, ".rds"))
  if (file.exists(f) && identical(readRDS(f)$settings, SETTINGS)) {
    log_msg("  AD ", k, "→", r, " 已完成，跳过")
    next
  }
  t0 <- Sys.time()
  out <- ad_pair(k, r)
  saveRDS(list(res = if (is.null(out)) data.frame() else out, settings = SETTINGS), f)
  log_msg("  AD ", k, "→", r, "：靶基因 ", if (is.null(out)) 0 else length(unique(out$Target)), " 个，用时 ",
          round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
}

# =============================================================================
# Part 4: stMLnet authors' tutorial data (reading the 7 activity sets computed with the authors' functions in script 12)
# =============================================================================
log_msg("==== 第四部分：stMLnet 示范数据 ====")
af <- list.files(DEMO_ACT_DIR, pattern = "^12_act_.*_set0\\.rds$")
demo_cps <- sub("^12_act_(.*)_set0\\.rds$", "\\1", af)
check(length(demo_cps) > 0, paste0("找到 12 号脚本的活性文件（", length(demo_cps), " 个类型对）"))
for (cp in demo_cps) {
  check(all(file.exists(file.path(DEMO_ACT_DIR, paste0("12_act_", cp, "_set", 0:N_DECOY_EACH, ".rds")))),
        paste0(cp, "：7 组活性文件齐全"))
}

demo_pair <- function(cp) {
  set.seed(SEED)
  sets <- lapply(0:N_DECOY_EACH, function(st) readRDS(file.path(DEMO_ACT_DIR, paste0("12_act_", cp, "_set", st, ".rds"))))
  tab <- do.call(rbind, lapply(sets, `[[`, "table"))
  tgs <- names(sets[[1]]$act$LRs_score)
  tgs <- tgs[vapply(tgs, function(g) all(vapply(sets, function(s) g %in% names(s$act$LRs_score), logical(1))), logical(1))]
  res <- list()
  for (g in tgs) {
    F_list <- lapply(sets, function(s) s$act$LRs_score[[g]])
    y <- as.numeric(sets[[1]]$act$TGs_expr[[g]])
    if (!all(vapply(F_list, nrow, integer(1)) == length(y))) next
    nz <- which(y != 0)
    if (length(nz) < MIN_SPOTS) next
    reals <- colnames(F_list[[1]])
    ok_e <- reals[apply(F_list[[1]][nz, , drop = FALSE], 2, sd) > 0]
    if (!length(ok_e)) next
    e_inj <- ok_e[sample.int(length(ok_e), 1)]
    col_map <- vapply(0:N_DECOY_EACH, function(st) tab$LRpair[tab$real == e_inj & tab$set == st][1], character(1))
    if (any(is.na(col_map))) next
    for (rr in R_INJ) {
      out <- run_target(F_list, y, col_map[1], col_map, rr)
      if (is.null(out)) next
      out$Target <- g
      out$edge_inj <- e_inj
      out$r_inj <- rr
      out$dtype_inj <- tab$type[match(col_map[out$set + 1], tab$LRpair)]
      res[[paste(g, rr)]] <- out
    }
  }
  out <- do.call(rbind, res)
  if (is.null(out)) return(NULL)
  out$cp <- cp
  out
}

for (cp in demo_cps) {
  f <- file.path(PAIR_DIR, paste0("13_demo_", cp, ".rds"))
  if (file.exists(f) && identical(readRDS(f)$settings, SETTINGS)) {
    log_msg("  示范数据 ", cp, " 已完成，跳过")
    next
  }
  t0 <- Sys.time()
  out <- demo_pair(cp)
  saveRDS(list(res = if (is.null(out)) data.frame() else out, settings = SETTINGS), f)
  log_msg("  示范数据 ", cp, "：靶基因 ", if (is.null(out)) 0 else length(unique(out$Target)), " 个，用时 ",
          round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
}

# =============================================================================
# Part 5: summary - for each dataset and injection strength, the same tests as scripts 10 and 12
# =============================================================================
log_msg("==== 第五部分：汇总 ====")
read_units <- function(prefix) {
  fs <- list.files(PAIR_DIR, pattern = paste0("^13_", prefix, "_.*\\.rds$"), full.names = TRUE)
  do.call(rbind, lapply(fs, function(f) readRDS(f)$res))
}
lab <- c(swap_receptor = "换受体", swap_ligand = "换配体", matched = "表达匹配")
summ <- list()
for (ds in c("AD", "demo")) {
  d <- read_units(ds)
  check(!is.null(d) && nrow(d) > 0, paste0(ds, "：有可汇总的结果"))
  log_msg("---- ", c(AD = "AD 数据", demo = "stMLnet 示范数据")[ds], "：", length(unique(paste(d$cp, d$Target))),
          " 个靶基因模型，", length(unique(d$cp)), " 个细胞类型对")
  for (rr in R_INJ) {
    dd <- d[d$r_inj == rr, ]
    w <- reshape(dd[, c("cp", "Target", "set", "r2")], idvar = c("cp", "Target"), timevar = "set", direction = "wide")
    wi <- reshape(dd[, c("cp", "Target", "set", "im_inj")], idvar = c("cp", "Target"), timevar = "set", direction = "wide")
    w <- w[!is.na(w$r2.0), ]
    msg <- c()
    for (tp in names(lab)) {
      sc <- intersect(paste0("r2.", which(set_type == tp) - 1), names(w))
      dlt <- w$r2.0 - rowMeans(w[, sc, drop = FALSE], na.rm = TRUE)
      ok <- is.finite(dlt)
      cpm <- tapply(dlt[ok], w$cp[ok], median)
      st <- binom.test(sum(cpm > 0), max(1, sum(cpm != 0)))
      ic <- intersect(paste0("im_inj.", which(set_type == tp) - 1), names(wi))
      win <- wi$im_inj.0 > rowMeans(wi[, ic, drop = FALSE], na.rm = TRUE)
      summ[[paste(ds, rr, tp)]] <- data.frame(dataset = ds, r_inj = rr, decoy_type = tp, n_models = sum(ok),
                                               n_cp = length(cpm), r2_real_median = median(w$r2.0[ok]),
                                               delta_r2_median = median(dlt[ok]), frac_models_real_higher = mean(dlt[ok] > 0),
                                               cp_real_higher = sum(cpm > 0), sign_p = st$p.value,
                                               frac_inj_feature_wins = mean(win, na.rm = TRUE))
      msg <- c(msg, paste0(lab[tp], " ", sum(cpm > 0), "/", length(cpm), "（p = ", signif(st$p.value, 2), "）"))
    }
    log_msg("  注入 ", rr * 100, "%：真实组 R² 中位数 ", round(median(w$r2.0), 3), "；类型对层面真实组更高：",
            paste(msg, collapse = "；"))
  }
}
summ <- do.call(rbind, summ)
rownames(summ) <- NULL
write.csv(summ, file.path(OUT_DIR, "13_power_summary.csv"), row.names = FALSE)
saveRDS(list(summary = summ, AD = read_units("AD"), demo = read_units("demo"), settings = SETTINGS), OUT_FILE)
log_msg("结果已保存：", OUT_FILE)
log_msg("13 号脚本完成")
log_close()
