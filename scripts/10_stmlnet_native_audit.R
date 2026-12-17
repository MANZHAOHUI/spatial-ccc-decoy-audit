# =============================================================================
# 10_stmlnet_native_audit.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: compute signal activity and random-forest importance as stMLnet's authors do, then replace the real ligand-receptor pairs by 'decoy' pairs and repeat
#       the same models, to test whether stMLnet's own output distinguishes real ligand-receptor pairs from decoys.
# Parts identical to stMLnet (taken from calculate_signal_activity.R and
#   calculate_signal_importance.R at the pinned commit bfffc8f):
#   receivers = spots carrying that niche label; senders = spots carrying another niche label (within the same section);
#   activity = receptor expression x Σ ligand expression / max(distance, 1) (1/d kernel, untruncated);
#   Sender-specified mode: one random forest per 'sender -> receiver' type pair and per target with more than one upstream ligand-receptor pair;
#   spots where the target is 0 and all-zero features are removed, and the forest is trained after standardisation
#   (ranger, 500 trees, permutation importance, seed 2021; parameters are stMLnet's AutoPara = FALSE defaults:
#    mtry = 10, minimum node size 5, variance splitting. caret tuning with AutoPara = TRUE is infeasible for about 9,000 models);
#   importance is normalised to the within-target sum (im_norm), as in stMLnet's mergeVarsImport.
#   expression matrix: log1p(CP10k).
# Decoys: 6 per real ligand-receptor pair, taken from the 09 decoy tables - 2 receptor-swapped (real ligand + another receptor),
#   2 ligand-swapped (another ligand + real receptor), 2 expression-matched non-ligand-receptor gene pairs; homophilic pairs take 6 of the 09b homophilic
#   decoys. Same design as script 12 (stMLnet tutorial data).
# Replacement design: 7 random forests per target - forest 0 uses the real pairs (stMLnet as is), forest j replaces
#   every real pair upstream of the target by its j-th decoy. Real pairs and decoys are never put in the same forest, because receptor/ligand-swapped decoys
#   share a ligand or receptor with the real pair and their activities are highly correlated; permutation importance would be split among correlated features (Strobl et al. 2008), biasing the comparison towards the decoys.
#   Tests: (1) model level - is the out-of-bag R² of the decoy forests lower than that of the real forest; (2) feature level - is the real pair's importance higher than
#   that of the decoy in the same position; without specificity neither differs, and the real pair ranks first among the 7 with probability 1/7.
# Compute control: at most 50 targets per 'sender -> receiver' type pair, sampled at random (fixed seed).
# Input: analysis input from 08; Visium count cache from 07; decoy tables from 09 and 09b.
# Output: DATA_DIR/derived/10_stmlnet_audit.rds; result tables under PROJ_DIR/results/10_stmlnet_audit/; log.
# Environment: Windows + RStudio; requires Matrix and ranger (a dependency of stMLnet; installed automatically if missing).
#   Run the whole script with the Source button. Run time about 1-3 hours; a rerun after interruption skips completed cell-type pairs.
#   09b_homophilic_decoys.R must be run first.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "10_stmlnet_audit")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
PAIR_DIR <- file.path(DERIVED_DIR, "10_pairs")

VIS_FILE   <- file.path(DERIVED_DIR, "07_visium_counts.rds")
INPUT_FILE <- file.path(DERIVED_DIR, "08_analysis_input.rds")
DECOY_FILE <- file.path(DERIVED_DIR, "09_decoy_scores.rds")
HOMO_FILE  <- file.path(DERIVED_DIR, "09b_homophilic.rds")
OUT_FILE   <- file.path(DERIVED_DIR, "10_stmlnet_audit.rds")

N_EACH       <- 2          # decoys per type: 2 each of receptor-swapped, ligand-swapped and expression-matched
N_DECOY_EACH <- 3 * N_EACH # decoys per real pair
MAX_TG       <- 50         # maximum targets tested per cell-type pair (about 1,300 targets x 7 sets = about 9,000 random forests)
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
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "10_stmlnet_audit_%Y%m%d_%H%M%S.log"))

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
for (f in c(VIS_FILE, INPUT_FILE, DECOY_FILE, HOMO_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f, "（需先运行 07、08、09、09b）")
  }
}
SETTINGS <- paste0("design=replacement;ndecoy=", N_DECOY_EACH, ";types=swapR,swapL,matched", ";maxtg=", MAX_TG, ";trees=", N_TREES, ";mtry=", MTRY_DEFAULT,
                   ";node=", NODE_SIZE, ";seed=", SEED)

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
# Part 2: stMLnet-style activity and random forests per cell-type pair
# corresponds to stMLnet's mode with Sender specified (getSiganlActivity -> getCPSiganlActivity -> getSiganlImport):
#   one random forest per 'sender -> receiver' cell-type pair and per target; features are the activities of the target's upstream ligand-receptor pairs.
# =============================================================================
log_msg("==== 第二部分：stMLnet 活性与随机森林 ====")
pairs <- unique(E[, c("sender", "receiver")])
pairs <- pairs[order(pairs$receiver, pairs$sender), ]
log_msg("有配体-受体边的细胞类型对：", nrow(pairs), " 对")

run_pair <- function(k, r) {
  set.seed(SEED)
  nt <- nets[[r]][[paste(k, r, sep = "-")]]
  ie <- which(E$sender == k & E$receiver == r)
  # targets and their upstream ligand-receptor pairs (receptor -> TF -> target), as in stMLnet getSiganlLinks
  lk <- merge(merge(data.frame(Ligand = nt$LigRec$source, Receptor = nt$LigRec$target),
                    data.frame(Receptor = nt$RecTF$source, TF = nt$RecTF$target), by = "Receptor"),
              data.frame(TF = nt$TFTar$source, Target = nt$TFTar$target), by = "TF")
  lk <- unique(lk[, c("Ligand", "Receptor", "Target")])
  lk <- lk[lk$Target %in% colnames(X), ]
  lk$edge <- E$edge[ie][match(paste(lk$Ligand, lk$Receptor), paste(E$ligand[ie], E$receptor[ie]))]
  lk <- lk[!is.na(lk$edge), ]
  # stMLnet keeps only targets with more than one upstream ligand-receptor pair (LRpairs[lengths(LRpairs) > 1])
  n_up <- tapply(lk$edge, lk$Target, function(v) length(unique(v)))
  tgs <- sort(names(n_up)[n_up > 1])
  n_tg_total <- length(tgs)
  if (!length(tgs)) return(NULL)
  if (length(tgs) > MAX_TG) {
    tgs <- sort(sample(tgs, MAX_TG))
  }
  ft <- do.call(rbind, lapply(ie, function(i) {
    pr <- rbind(data.frame(lig = E$ligand[i], rec = E$receptor[i], role = "real", dtype = "real"),
                data.frame(lig = dlist[[i]]$lig, rec = dlist[[i]]$rec, role = "decoy", dtype = dlist[[i]]$dtype))
    pr$edge <- E$edge[i]
    pr$set <- seq_len(nrow(pr)) - 1L                 # 0 = real pairs; j = j-th decoy
    pr$id <- paste0(pr$lig, "|", pr$rec, "|", E$edge[i], "|set", pr$set)
    pr
  }))
  stopifnot(!anyDuplicated(ft$id))
  # activity: receptor (receiving spot) x Σ ligand (sending spots) / max(d, 1), computed per section (no signal passes between sections)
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
    LS <- crossprod(Kinv, L)                        # receiving spots x ligands: Σ_i L_i / d_ij
    A[match(jr, recv_rows), ] <- Rm[, ft$rec, drop = FALSE] * LS[, ft$lig, drop = FALSE]
  }
  res <- list()
  for (g in tgs) {
    y <- as.numeric(X[recv_rows, g])
    keep <- if (sum(y == 0) > 1) which(y != 0) else seq_along(y)   # stMLnet: drop spots where the target is 0
    if (length(keep) < 50) next
    edges_g <- unique(lk$edge[lk$Target == g])
    for (st in 0:N_DECOY_EACH) {
      # replacement design: set st replaces every real pair upstream of the target by its st-th decoy (st = 0 is stMLnet as is)
      cols <- ft$id[ft$edge %in% edges_g & ft$set == st]
      dat <- A[keep, cols, drop = FALSE]
      dat <- dat[, apply(dat, 2, sd) > 0, drop = FALSE]              # drop all-zero/constant features
      if (ncol(dat) < 2) next
      df <- data.frame(scale(dat), Target = as.numeric(scale(y[keep])))
      colnames(df) <- c(paste0("LR", seq_len(ncol(dat))), "Target")
      fit <- ranger::ranger(Target ~ ., data = df, num.trees = N_TREES, mtry = min(MTRY_DEFAULT, ncol(dat)),
                            min.node.size = NODE_SIZE, splitrule = "variance", importance = "permutation",
                            seed = 2021, num.threads = N_THREADS)
      im <- as.numeric(fit$variable.importance[colnames(df)[seq_len(ncol(dat))]])
      res[[paste(g, st)]] <- data.frame(Target = g, id = colnames(dat), IM = im,
                                        im_norm = if (sum(im) != 0) im / sum(im) else NA_real_,
                                        n_spots = length(keep), n_feat = ncol(dat), r2_oob = fit$r.squared)
    }
  }
  out <- do.call(rbind, res)
  if (is.null(out)) return(NULL)
  out <- merge(out, ft, by = "id")
  out$sender <- k
  out$receiver <- r
  attr(out, "n_tg_total") <- n_tg_total
  out
}

for (p in seq_len(nrow(pairs))) {
  k <- pairs$sender[p]
  r <- pairs$receiver[p]
  f <- file.path(PAIR_DIR, paste0("10_", k, "_", r, ".rds"))
  if (file.exists(f)) {
    prev <- readRDS(f)
    if (identical(prev$settings, SETTINGS)) {
      log_msg("  ", k, "→", r, " 已完成，跳过")
      next
    }
  }
  t0 <- Sys.time()
  out <- run_pair(k, r)
  ntot <- if (is.null(out)) 0L else attr(out, "n_tg_total")
  if (is.null(out)) out <- data.frame()
  saveRDS(list(res = out, settings = SETTINGS), f)
  log_msg("  ", k, "→", r, "：靶基因模型 ", length(unique(out$Target)), " 个（符合 stMLnet 条件的靶基因共 ", ntot,
          "），真实配对 ", length(unique(out$edge)), " 条，用时 ",
          round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
  rm(out)
  invisible(gc())
}

# =============================================================================
# Part 3: summary
# =============================================================================
log_msg("==== 第三部分：汇总 ====")
all <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(p) {
  readRDS(file.path(PAIR_DIR, paste0("10_", pairs$sender[p], "_", pairs$receiver[p], ".rds")))$res
}))
check(nrow(all) > 0, "有可汇总的随机森林结果")
log_msg("靶基因模型：", length(unique(paste(all$sender, all$receiver, all$Target))), " 个（细胞类型对 × 靶基因，每个含真实组与 ", N_DECOY_EACH, " 个诱饵组的随机森林），涉及 ",
        length(unique(all$edge)), " 条真实配对")

all$cp <- paste(all$sender, all$receiver, sep = "-")
set_type <- c("real", rep("swap_receptor", N_EACH), rep("swap_ligand", N_EACH), rep("matched", N_EACH))
lab <- c(swap_receptor = "换受体", swap_ligand = "换配体", matched = "表达匹配")

# (1) model level: for the same target, out-of-bag R² of the real-pair set versus each decoy set (homophilic edges take homophilic decoys in every set)
r2 <- unique(all[, c("cp", "Target", "set", "r2_oob")])
r2w <- reshape(r2, idvar = c("cp", "Target"), timevar = "set", direction = "wide")
r2w <- r2w[!is.na(r2w$r2_oob.0), ]
log_msg("模型层面（", nrow(r2w), " 个靶基因模型）：真实配对组袋外 R² 中位数 ", round(median(r2w$r2_oob.0), 3))
r2_tab <- list()
for (tp in names(lab)) {
  sc <- paste0("r2_oob.", which(set_type == tp) - 1)
  dec <- rowMeans(r2w[, sc, drop = FALSE], na.rm = TRUE)
  d <- r2w$r2_oob.0 - dec
  ok <- is.finite(d)
  cpm <- tapply(d[ok], r2w$cp[ok], median)                           # cell-type pairs as independent units
  st <- binom.test(sum(cpm > 0), sum(cpm != 0))
  r2_tab[[tp]] <- data.frame(type = tp, n_models = sum(ok), r2_decoy_median = median(dec[ok]),
                             frac_real_higher = mean(d[ok] > 0), delta_median = median(d[ok]),
                             n_cp = length(cpm), cp_real_higher = sum(cpm > 0), sign_p = st$p.value)
  log_msg("  对", lab[tp], "诱饵组：诱饵组 R² 中位数 ", round(median(dec[ok]), 3), "；真实组更高的模型占 ",
          round(mean(d[ok] > 0), 3), "；ΔR² 中位数 ", signif(median(d[ok]), 3), "；细胞类型对层面真实组更高 ",
          sum(cpm > 0), " / ", length(cpm), "，符号检验 p = ", signif(st$p.value, 3))
}
r2_tab <- do.call(rbind, r2_tab)

# (2) feature level: each real pair's mean im_norm across targets versus the mean im_norm of the decoy in the same position
e_ <- aggregate(im_norm ~ edge + set + dtype, data = all, FUN = mean)
er <- do.call(rbind, lapply(split(e_, e_$edge), function(d) {
  if (!any(d$set == 0) || nrow(d) < 2) return(NULL)
  rv <- d$im_norm[d$set == 0]
  w <- function(tp) if (any(d$dtype == tp)) mean(rv > d$im_norm[d$dtype == tp]) else NA_real_
  data.frame(edge = d$edge[1], real = rv, n_decoy = sum(d$set != 0), rank = 1 + sum(d$im_norm[d$set != 0] >= rv),
             win_swap_receptor = w("swap_receptor"), win_swap_ligand = w("swap_ligand"),
             win_matched = w("matched"), win_homophilic = w("homophilic"))
}))
er <- er[order(er$rank, -er$real), ]
bt_e <- binom.test(sum(er$rank == 1), nrow(er), mean(1 / (er$n_decoy + 1)))
log_msg("特征层面：真实配对的平均重要性在自身与诱饵中排第一的 ", sum(er$rank == 1), " / ", nrow(er),
        " 条（无特异性时期望约 ", round(sum(1 / (er$n_decoy + 1)), 1), " 条；二项检验 p = ", signif(bt_e$p.value, 3), "）")
lab2 <- c(lab, homophilic = "同亲性")
for (tp in names(lab2)) {
  w <- er[[paste0("win_", tp)]]
  w <- w[!is.na(w)]
  if (!length(w)) next
  st <- binom.test(sum(w > 0.5), max(1, sum(w != 0.5)))
  log_msg("  真实配对胜过", lab2[tp], "诱饵的平均比例 ", round(mean(w), 3), "（0.5 为无差别）；多数胜出的配对 ",
          sum(w > 0.5), " / ", sum(w != 0.5), "，符号检验 p = ", signif(st$p.value, 3))
}
write.csv(r2_tab, file.path(OUT_DIR, "10_model_r2_by_decoy_type.csv"), row.names = FALSE)
write.csv(r2w, file.path(OUT_DIR, "10_model_r2_per_target.csv"), row.names = FALSE)
write.csv(er, file.path(OUT_DIR, "10_rank_per_edge.csv"), row.names = FALSE)
saveRDS(list(all = all, r2_wide = r2w, r2_by_type = r2_tab, rank_edge = er, binom_edge = bt_e, settings = SETTINGS), OUT_FILE)
log_msg("结果已保存：", OUT_FILE)
log_msg("10 号脚本完成")
log_close()
