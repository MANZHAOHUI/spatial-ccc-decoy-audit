# =============================================================================
# 09_decoy_knockoff.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: for each 'sender type-ligand-receptor-receiver type' signalling edge of the 07 network, test whether its spatial coupling with the
#       downstream target programme is specific to that ligand-receptor pair, with false discovery rate (FDR) control.
# Why test this way: at spot level, the 'neighbourhood supply x local expression' product of any two genes can correlate with targets,
#   because they share the same tissue microenvironment. During development we found on these data that non-ligand-receptor gene pairs
#   matched to the ligand and receptor on expression characteristics are associated as strongly as real ligand-receptor pairs. Asking only 'is the association non-zero' would therefore
#   treat a great deal of non-specific spatial covariation as signal. This script asks instead whether the real ligand-receptor pair is stronger than
#     (a) expression-matched non-ligand-receptor gene pairs (also expressed in the sender/receiver cells, with similar detection and specificity);
#     (b) non-cognate pairs (the real ligand with other receptors of the receiver cells; other ligands of the sender cells with the real receptor).
#   (b) keeps the spatial character of 'ligand-like' and 'receptor-like' genes themselves and is the stricter control.
# Method:
#   Signal features (the 'ligand supply x receptor' structure of stMLnet, made composition-aware):
#     ligand supply S: spot ligand expression apportioned to the sender type by RCTD weights and snRNA profiles, then pooled over the neighbourhood with the diffusion-degradation kernel
#       K0(d/λ) (λ = 100 µm, truncated at 600 µm, excluding the spot itself); contact pairs use neighbouring spots only.
#     receptor R: spot receptor expression apportioned to the receiver type, averaged over the spot and its 6 neighbours (mitigating Visium dropout).
#   regression: target log1p(CP10k) ~ section + RCTD composition + layer + log total count + S + R + SxR;
#     edge score = mean t² of SxR over the edge's downstream targets (linked through the receptor -> TF -> target priors).
#     the main effects of S and R are covariates; only the 'ligand-dependent' part is tested.
#   Inference: each edge gets K = 40 decoys (20 matched gene pairs + 20 non-cognate pairs; matched pairs fill in when non-cognate pairs run short),
#     with the multiple-knockoff filter (Gimenez & Zou, AISTATS 2019) controlling the FDR (q = 0.1): the decoys serve as knockoff copies;
#     the null hypothesis is 'the real pair is exchangeable with its decoys', i.e. no ligand-receptor-specific coupling.
#     the empirical p value (1 + #{decoys >= real}) / (K + 1) is reported as well.
#   Analysis units: all sections pooled, and each diagnostic group (control, early AD, late-onset AD, DSAD).
#     Signal shared by LOAD and DSAD: edges whose real pair ranks first in both groups, thresholded by the same filter rule
#     (if the null holds in either group, the probability of ranking first in both is at most 1/(K+1), so the rule is conservative and valid).
#   λ is not tuned on the data: during development, leave-one-section-out cross-validation on 9 early-AD sections could not separate the λ values (no λ gave
#     a positive predictive gain); λ = 100 µm is taken from literature estimates of cytokine diffusion-consumption ranges and matches the Visium spot spacing.
# Input: Visium count cache and candidate lists from 07; analysis input from 08; priors from 06.
# Output: DATA_DIR/derived/09_decoy_scores.rds; result tables under PROJ_DIR/results/09_decoy_knockoff/; log.
# Environment: Windows + RStudio (R 4.2 or later); requires Matrix. Run the whole script with the Source button.
# Run time: about 2-4 hours (one pass over all sections plus one per diagnostic group). A rerun after interruption skips completed analysis units.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "09_decoy_knockoff")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
UNIT_DIR <- file.path(DERIVED_DIR, "09_units")

VIS_FILE   <- file.path(DERIVED_DIR, "07_visium_counts.rds")
CAND_FILE  <- file.path(DERIVED_DIR, "07_candidates.rds")
INPUT_FILE <- file.path(DERIVED_DIR, "08_analysis_input.rds")
PRIOR_FILE <- file.path(DERIVED_DIR, "06_priors.rds")
OUT_FILE   <- file.path(DERIVED_DIR, "09_decoy_scores.rds")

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
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "09_decoy_knockoff_%Y%m%d_%H%M%S.log"))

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
for (f in c(VIS_FILE, CAND_FILE, INPUT_FILE, PRIOR_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f)
  }
}
SETTINGS <- paste0("lambda=", LAMBDA, ";trunc=", TRUNC, ";contact=", CONTACT_D, ";matched=", N_MATCHED,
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
log_msg("下游靶基因数：中位数 ", median(E$n_tg), "，范围 ", min(E$n_tg), "–", max(E$n_tg),
        "；少于 ", MIN_TG, " 个而不检验的边 ", sum(E$n_tg < MIN_TG), " 条")

nearest <- function(cands, g, k) {
  dist_ <- abs(log(detv[cands] + 1e-4) - log(detv[g] + 1e-4)) + abs(log(cand$fold[cands, k]) - log(cand$fold[g, k]))
  cands[order(dist_)][seq_len(min(N_NEAREST, length(cands)))]
}
set.seed(SEED)
decoys <- vector("list", nrow(E))
for (i in seq_len(nrow(E))) {
  k <- E$sender[i]
  r <- E$receiver[i]
  L <- E$ligand[i]
  R <- E$receptor[i]
  tf_r <- unique(unlist(lapply(nets[[r]], function(nt) nt$RecTF$target)))
  pool <- setdiff(pool_all, c(E$tg[[i]], tf_r))
  cl_ <- nearest(pool[cand$pct[pool, k] >= 0.1], L, k)
  cr_ <- nearest(pool[cand$pct[pool, r] >= 0.1], R, r)
  # non-cognate pairs
  recs_r <- intersect(cand$RecList[[r]], keep_g)
  ligs_k <- intersect(cand$LigList[[k]], keep_g)
  r_nc <- setdiff(recs_r[!paste(L, recs_r) %in% lr_db], R)
  l_nc <- setdiff(ligs_k[!paste(ligs_k, R) %in% lr_db], L)
  n_r <- min(N_NONCOG %/% 2, length(r_nc))
  n_l <- min(N_NONCOG - n_r, length(l_nc))
  n_r <- min(N_NONCOG - n_l, length(r_nc))
  nc <- rbind(if (n_r > 0) cbind(L, sample(r_nc, n_r)), if (n_l > 0) cbind(sample(l_nc, n_l), R))
  n_m <- K_DECOY - nrow(nc)
  lm_ <- sample(cl_, n_m, replace = length(cl_) < n_m)
  rm_ <- sample(setdiff(cr_, lm_), n_m, replace = length(setdiff(cr_, lm_)) < n_m)
  decoys[[i]] <- data.frame(lig = c(nc[, 1], lm_), rec = c(nc[, 2], rm_),
                            type = c(rep("noncognate", nrow(nc)), rep("matched", n_m)), stringsAsFactors = FALSE)
}
check(all(vapply(decoys, nrow, integer(1)) == K_DECOY), paste0("每条边恰有 ", K_DECOY, " 个对照配对"))
n_nc <- vapply(decoys, function(d) sum(d$type == "noncognate"), integer(1))
log_msg("每条边的非同源对照数：中位数 ", median(n_nc), "，范围 ", min(n_nc), "–", max(n_nc), "（其余为匹配基因对）")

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
tabs <- lapply(UNITS, unit_table)
names(tabs) <- UNITS
edge_info <- E[, c("edge", "sender", "ligand", "receptor", "receiver", "class")]
for (u in UNITS) {
  t <- merge(edge_info, tabs[[u]], by = "edge", sort = FALSE)
  t <- t[order(t$p_emp, -t$tau), ]
  write.csv(t, file.path(OUT_DIR, paste0("09_edges_", u, ".csv")), row.names = FALSE)
  log_msg("分析单元 ", u, "：检验 ", sum(!is.na(t$real)), " 条边；真实配对得分最高的 ", sum(t$kappa == 0, na.rm = TRUE),
          " 条（全部为零假设时期望 ", round(sum(!is.na(t$real)) / (K_DECOY + 1), 1), "）；FDR ", Q_FDR, " 下入选 ", sum(t$selected), " 条")
  if (sum(t$selected)) {
    print(t[t$selected, c("sender", "ligand", "receptor", "receiver", "class", "real", "decoy_median", "decoy_max", "p_emp")], row.names = FALSE, digits = 3)
  }
}

# signal shared by LOAD and DSAD: ranks first in both groups; tau is the smaller of the two
a1 <- tabs[["AD"]]
a2 <- tabs[["AD_DS"]][match(a1$edge, tabs[["AD_DS"]]$edge), ]
check(identical(a1$edge, a2$edge), "LOAD 与 DSAD 结果表的边一一对应")
kap <- ifelse(is.na(a1$kappa) | is.na(a2$kappa), NA, ifelse(a1$kappa == 0 & a2$kappa == 0, 0, 1))
tau <- pmin(a1$tau, a2$tau)
conv <- data.frame(edge = a1$edge, p_LOAD = a1$p_emp, p_DSAD = a2$p_emp, kappa = kap, tau = tau)
conv$selected <- mk_filter(conv$kappa, conv$tau, K_DECOY, Q_FDR)
conv <- merge(edge_info, conv, by = "edge", sort = FALSE)
conv <- conv[order(-conv$selected, pmax(conv$p_LOAD, conv$p_DSAD)), ]
write.csv(conv, file.path(OUT_DIR, "09_edges_LOAD_DSAD_shared.csv"), row.names = FALSE)
log_msg("LOAD 与 DSAD 共同的特异信号边：两组都排第一的 ", sum(conv$kappa == 0, na.rm = TRUE), " 条；FDR ", Q_FDR, " 下入选 ",
        sum(conv$selected), " 条")
if (sum(conv$selected)) {
  print(conv[conv$selected, c("sender", "ligand", "receptor", "receiver", "p_LOAD", "p_DSAD")], row.names = FALSE, digits = 3)
}

saveRDS(list(edges = E, decoys = decoys, tables = tabs, shared = conv, settings = SETTINGS), OUT_FILE)
log_msg("结果已保存：", OUT_FILE)
log_msg("09 号脚本完成")
log_close()
