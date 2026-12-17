# =============================================================================
# 25_knockoff_power.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: detection power of the decoy knockoff inference (09/09b, main Fig. 5). Inject a 'ligand supply x receptor'-specific signal of known size into a fraction of each edge's
#   downstream targets, and rerun the inference with exactly the scores, decoys and multiple-knockoff filter of 09/09b, to answer:
#   if ligand-receptor-specific coupling of this size really existed, would this test find it?
# Design (all 37 sections, i.e. the 'all' analysis unit of 09/09b):
#   for edge e, take the real pair's features (S, R, SxR), project them on section, composition, layer and log total count as in 09, then regress SxR on S and R
#   and standardise the residual to z (only the 'ligand-dependent' part). Choose at random a fraction f of the edge's downstream targets (at least 1),
#   and add a_t·z to each chosen target t (projected expression y_t), with a_t = t0 · sd(y_t) / sqrt(n_spots), so that the expected t statistic of the
#   SxR term on that target is about t0. Scores of the real pair and its 40 decoys (09b self-pair decoys for homophilic edges) are then recomputed.
#   each edge is injected and evaluated on its own (edges do not affect one another); injection strength t0 ∈ {0, 2, 3, 5}, fraction f ∈ {0.1, 0.3}.
#   with t0 = 0 the results of the pooled 09b unit must be reproduced edge by edge (internal check).
#   Reported: fraction of edges whose real pair ranks first; median empirical p value; with injected signal on all 180 edges, the number of edges selected by the multiple-knockoff filter (q = 0.1)
#   (i.e. the detection rate).
# Input: inputs of 07 and 08 (as in 09); decoys and results of 09 and 09b.
# Output: result tables and supplementary figure figS8_knockoff_power (600 dpi PNG + PDF) under PROJ_DIR/results/25_knockoff_power/;
#       DATA_DIR/derived/25_knockoff_power.rds; log.
# Environment: Windows + RStudio; requires Matrix. Run the whole script with the Source button; about 1-2 hours.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "25_knockoff_power")
DERIVED_DIR <- file.path(DATA_DIR, "derived")

VIS_FILE   <- file.path(DERIVED_DIR, "07_visium_counts.rds")
CAND_FILE  <- file.path(DERIVED_DIR, "07_candidates.rds")
INPUT_FILE <- file.path(DERIVED_DIR, "08_analysis_input.rds")
DEC_FILE   <- file.path(DERIVED_DIR, "09_decoy_scores.rds")
HOMO_FILE  <- file.path(DERIVED_DIR, "09b_homophilic.rds")
OUT_FILE   <- file.path(DERIVED_DIR, "25_knockoff_power.rds")

CELL_TYPES <- c("ASC", "EX", "INH", "MG", "ODC", "OPC", "VASC")
LAMBDA     <- 100      # characteristic length of the diffusion-degradation kernel (µm)
TRUNC      <- 600      # kernel truncation distance (µm); K0(6)/K0(1) < 0.3%
CONTACT_D  <- 101      # neighbouring spots (centres 100 µm apart)
N_MATCHED  <- 20       # number of matched gene pairs per edge
N_NONCOG   <- 20       # number of non-cognate pairs per edge (matched gene pairs fill in when short)
K_DECOY    <- N_MATCHED + N_NONCOG
MIN_TG     <- 5        # edges with fewer downstream targets than this are not tested
Q_FDR      <- 0.1
SEED       <- 20260914
T0_GRID    <- c(0, 2, 3, 5)   # expected t statistic of the SxR term on chosen targets after injection
FRAC_GRID  <- c(0.1, 0.3)     # fraction of targets receiving the injected signal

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
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "25_knockoff_power_%Y%m%d_%H%M%S.log"))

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
for (p in c("Matrix", "ggplot2", "patchwork")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("未安装 ", p)
  log_msg("  ", p, " ", as.character(packageVersion(p)))
}
suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})
for (f in c(VIS_FILE, CAND_FILE, INPUT_FILE, DEC_FILE, HOMO_FILE)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f)
  }
}
SETTINGS <- paste0("t0=", paste(T0_GRID, collapse = ","), ";frac=", paste(FRAC_GRID, collapse = ","), ";seed=", SEED)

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
# Part 2: edges, targets and decoys (from 09; decoys of homophilic edges from 09b)
# =============================================================================
log_msg("==== 第二部分：边与诱饵 ====")
dec <- readRDS(DEC_FILE)
homo <- readRDS(HOMO_FILE)
check(nrow(dec$edges) == nrow(E) && identical(dec$edges$ligand, E$ligand) && identical(dec$edges$receptor, E$receptor) &&
        identical(dec$edges$sender, E$sender) && identical(dec$edges$receiver, E$receiver), "09 的边与 08 的分析输入一致")
E <- dec$edges
decoys <- dec$decoys
hi <- match(homo$edges_homophilic$edge, E$edge)
check(!anyNA(hi), "09b 的同亲性边都在 09 中")
for (j in seq_along(hi)) decoys[[hi[j]]] <- homo$decoys_homophilic[[j]][, c("lig", "rec")]
check(all(vapply(decoys, nrow, integer(1)) == K_DECOY), paste0("每条边 ", K_DECOY, " 个诱饵"))
ref <- homo$tables[["all"]]
ref <- ref[match(E$edge, ref$edge), ]
check(identical(ref$edge, E$edge), "09b 合并单元的结果表与边一一对应")
mk_filter <- function(kappa, tau, K, q) {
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

# =============================================================================
# Part 3: injection and rescoring (all sections)
# =============================================================================
log_msg("==== 第三部分：注入与重新评分 ====")
rows <- seq_len(n)
ns <- n
lay_all <- model.matrix(~ factor(m$layer))[, -1, drop = FALSE]
Zb <- cbind(model.matrix(~ 0 + factor(sec)), W[, -1], lay_all, log(m$nUMI))
qz <- qr(Zb)
Qb <- qr.Q(qz)[, seq_len(qz$rank), drop = FALSE]
df_res <- ns - ncol(Qb) - 3
proj <- function(M) M - Qb %*% crossprod(Qb, M)
grid <- expand.grid(t0 = T0_GRID, frac = FRAC_GRID)
grid <- grid[!(grid$t0 == 0 & grid$frac != FRAC_GRID[1]), ]          # t0 = 0 does not depend on the fraction and is computed once
res <- list()
set.seed(SEED)
for (r in unique(E$receiver)) {
  ie <- which(E$receiver == r & E$n_tg >= MIN_TG)
  if (!length(ie)) next
  tg_all <- unique(unlist(E$tg[ie]))
  Ys <- vt[, tg_all, drop = FALSE]
  Ys <- Diagonal(x = 1e4 / m$nUMI) %*% Ys
  Ys@x <- log1p(Ys@x)
  Ys <- Ys[, Matrix::colSums(Ys) > 0, drop = FALSE]
  Y <- matrix(0, ns, ncol(Ys), dimnames = list(NULL, colnames(Ys)))
  for (b in split(seq_len(ncol(Ys)), ceiling(seq_len(ncol(Ys)) / 100))) {
    Y[, b] <- proj(as.matrix(Ys[, b, drop = FALSE]))
  }
  rm(Ys)
  invisible(gc())
  for (i in ie) {
    idx <- match(intersect(E$tg[[i]], colnames(Y)), colnames(Y))
    if (length(idx) < MIN_TG) next
    k <- E$sender[i]
    cls <- E$class[i]
    d <- decoys[[i]]
    Fp <- c(list(proj(feature(E$ligand[i], E$receptor[i], k, r, cls))),
            lapply(seq_len(nrow(d)), function(b) proj(feature(d$lig[b], d$rec[b], k, r, cls))))
    # z: the part of the real pair's SxR not explained by S and R (projected on covariates), standardised
    F0 <- Fp[[1]]
    z <- F0[, 3] - F0[, 1:2] %*% qr.solve(F0[, 1:2], F0[, 3])
    z <- as.numeric(z / sd(z))
    Yi <- Y[, idx, drop = FALSE]
    sdy <- apply(Yi, 2, sd)
    Yz <- crossprod(Yi, z)                  # y·z for each target
    pre <- lapply(Fp, function(F) {
      XtX <- crossprod(F)
      list(ok = rcond(XtX) >= 1e-10, A = if (rcond(XtX) >= 1e-10) solve(XtX) else NULL, FY = crossprod(F, Yi), Fz = crossprod(F, z))
    })
    zz <- sum(z^2)
    ysq <- colSums(Yi^2)
    for (gi in seq_len(nrow(grid))) {
      t0 <- grid$t0[gi]
      fr <- grid$frac[gi]
      a <- numeric(length(idx))
      if (t0 > 0) {
        sel <- sample(length(idx), max(1, round(fr * length(idx))))
        a[sel] <- t0 * sdy[sel] / sqrt(ns)
      }
      ysq_m <- ysq + 2 * a * as.numeric(Yz) + a^2 * zz
      sc <- vapply(pre, function(p) {
        if (!p$ok) return(NA_real_)
        FY <- p$FY + p$Fz %*% t(a)            # after injection F'(y + a z) = F'y + a F'z
        B <- p$A %*% FY
        s2 <- (ysq_m - colSums(B * FY)) / df_res
        mean(B[3, ]^2 / (p$A[3, 3] * s2))
      }, numeric(1))
      s_real <- sc[1]
      s_dec <- sc[-1]
      all_s <- sc
      res[[length(res) + 1]] <- data.frame(edge = E$edge[i], receiver = r, t0 = t0, frac = if (t0 == 0) NA_real_ else fr, n_tg = length(idx),
                                           n_spiked = sum(a > 0), real = s_real,
                                           p_emp = (1 + sum(s_dec >= s_real, na.rm = TRUE)) / (1 + sum(!is.na(s_dec))),
                                           kappa = which.max(all_s) - 1, tau = max(all_s, na.rm = TRUE) - median(all_s, na.rm = TRUE))
    }
  }
  rm(Y)
  invisible(gc())
  log_msg("  接收类型 ", r, " 完成（", length(ie), " 条边）")
}
res <- do.call(rbind, res)
rownames(res) <- NULL

# =============================================================================
# Part 4: checks and summary
# =============================================================================
log_msg("==== 第四部分：核对与汇总 ====")
r0 <- res[res$t0 == 0, ]
r0 <- r0[match(ref$edge[!is.na(ref$real)], r0$edge), ]
rr <- ref[!is.na(ref$real), ]
check(nrow(r0) == nrow(rr) && isTRUE(all.equal(r0$real, rr$real, tolerance = 1e-8)) && identical(as.numeric(r0$p_emp), as.numeric(rr$p_emp)),
      paste0("t0 = 0 时 ", nrow(r0), " 条边的得分与经验 p 值逐边复现 09b 合并单元结果"))
summ <- do.call(rbind, lapply(split(res, list(res$t0, res$frac), drop = TRUE), function(d) {
  sel <- mk_filter(d$kappa, d$tau, K_DECOY, Q_FDR)
  data.frame(t0 = d$t0[1], frac = d$frac[1], n_edges = nrow(d), rank_first = mean(d$kappa == 0, na.rm = TRUE),
             p_emp_median = median(d$p_emp), frac_p05 = mean(d$p_emp <= 0.05), n_selected = sum(sel), frac_selected = mean(sel))
}))
d0 <- res[res$t0 == 0, ]
sel0 <- mk_filter(d0$kappa, d0$tau, K_DECOY, Q_FDR)
summ <- rbind(data.frame(t0 = 0, frac = NA, n_edges = nrow(d0), rank_first = mean(d0$kappa == 0, na.rm = TRUE), p_emp_median = median(d0$p_emp),
                         frac_p05 = mean(d0$p_emp <= 0.05), n_selected = sum(sel0), frac_selected = mean(sel0)), summ[summ$t0 > 0, ])
summ <- summ[order(summ$t0, summ$frac), ]
rownames(summ) <- NULL
for (j in seq_len(nrow(summ))) {
  log_msg("  t0 = ", summ$t0[j], if (summ$t0[j] > 0) paste0("，注入靶基因比例 ", summ$frac[j]) else "（无注入）", "：", summ$n_edges[j],
          " 条边；真实配对排第一 ", round(100 * summ$rank_first[j], 1), "%；经验 p 中位数 ", signif(summ$p_emp_median[j], 3),
          "；p ≤ 0.05 的边 ", round(100 * summ$frac_p05[j], 1), "%；全部边都带信号时 FDR ", Q_FDR, " 下入选 ", summ$n_selected[j],
          " 条（", round(100 * summ$frac_selected[j], 1), "%）")
}
write.csv(summ, file.path(OUT_DIR, "25_knockoff_power_summary.csv"), row.names = FALSE)

# supplementary figure figS8_knockoff_power (600 dpi PNG + PDF)
th <- theme_classic(base_size = 8) +
  theme(legend.key.size = unit(3, "mm"), legend.title = element_text(size = 7), legend.text = element_text(size = 6.5),
        plot.tag = element_text(face = "bold", size = 10))
pl <- rbind(cbind(summ[summ$t0 == 0, ], fr_lab = "10% of targets"), cbind(summ[summ$t0 == 0, ], fr_lab = "30% of targets"),
            cbind(summ[summ$t0 > 0, ], fr_lab = paste0(round(100 * summ$frac[summ$t0 > 0]), "% of targets")))
pl$fr_lab <- factor(pl$fr_lab, levels = c("10% of targets", "30% of targets"))
cols <- c("10% of targets" = "#0072B2", "30% of targets" = "#D55E00")
pA <- ggplot(pl, aes(t0, rank_first, colour = fr_lab)) +
  geom_hline(yintercept = 1 / (K_DECOY + 1), linetype = 2, colour = "grey50") +
  geom_line(linewidth = 0.5) + geom_point(size = 1.3) +
  scale_colour_manual(values = cols, name = "Signal injected into") + scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(x = "Injected effect (expected t of S × R term)", y = "Edges whose real pair ranks first\namong itself and 40 decoys") + th
pB <- ggplot(pl, aes(t0, frac_selected, colour = fr_lab)) +
  geom_line(linewidth = 0.5) + geom_point(size = 1.3) +
  scale_colour_manual(values = cols, guide = "none") + scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(x = "Injected effect (expected t of S × R term)", y = paste0("Edges selected at FDR ", Q_FDR)) + th
figS8 <- (pA | pB) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") & theme(legend.position = "top")
ggsave(file.path(OUT_DIR, "figS8_knockoff_power.png"), figS8, width = 180, height = 75, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUT_DIR, "figS8_knockoff_power.pdf"), figS8, width = 180, height = 75, units = "mm", device = cairo_pdf)
log_msg("已保存：figS8_knockoff_power.png / .pdf（180 x 75 mm，600 dpi）")
write.csv(res, file.path(OUT_DIR, "25_knockoff_power_per_edge.csv"), row.names = FALSE)
saveRDS(list(per_edge = res, summary = summ, settings = SETTINGS), OUT_FILE)
log_msg("结果已保存：", OUT_FILE)
log_msg("25 号脚本完成")
log_close()
