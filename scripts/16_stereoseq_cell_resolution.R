# =============================================================================
# 16_stereoseq_cell_resolution.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: answer 'is the conclusion merely a result of Visium's 55 µm spots mixing cell types'. Using cellular-resolution Stereo-seq data
#       (GSE269906, Gong et al. 2025 Nat Commun, prefrontal BA10, 6 AD + 6 age-matched controls, all male;
#       cell segmentation cellbin), repeat two tests on the same 180 ligand-receptor edges, the same decoys and the same downstream networks:
#   (A) mechanism (as script 14): correlation of each real pair's stMLnet activity with each decoy type's activity, correlation of activity with receptor expression,
#       coefficient of variation of ligand supply - 1/d kernel vs diffusion kernel; plus the correlation of the ligand supply itself (unaffected by receptor sparsity).
#   (B) consequence (replacement design as script 10): 7 random forests per target (real set + 6 decoy sets), comparing out-of-bag R²;
#       done under both kernels, to answer 'can a different kernel plus cellular resolution restore pair specificity'.
# Data processing:
#   cellbin.gef (HDF5) read with hdf5r: cellBin/cell (cell id, coordinates, offset, geneCount), cellBin/gene,
#   cellBin/cellExp (geneID and count in cell order); each cell's total UMI is checked against the file record.
#   coordinates are in units of 500 nm (file attribute resolution = 500), converted to µm by multiplying by 0.5; the script checks the magnitude of nearest-neighbour cell distances.
#   QC as in the original paper: keep cells with >= 150 detected genes (the paper kept 398,741 nuclei, median 279 genes per nucleus).
#   Cell types: marker-gene scores. Markers = the classical markers of the original paper (Mathys 2019) (EX: SNAP25, SYT1, NRGN, SLC17A7;
#   INH: GAD1, GAD2; ASC: AQP4, GLUL, GFAP, SLC1A2; ODC: MBP, PLP1, MOBP; OPC: VCAN, PDGFRA; MG: CD74, CSF1R,
#   P2RY12, C3; VASC: CLDN5, FLT1, VWF) ∪ type-specific highly expressed genes from this study's snRNA reference (<= 40 per type).
#   score = mean log-normalised expression of the type's markers; take the highest score, provided at least 2 markers of that type are detected and the top score is at least
#   1.3 times the runner-up; otherwise the cell is unassigned (not analysed).
#   expression values: log1p(cell counts / total x 10,000), as in the Visium analysis (Spearman correlation and random forests on standardised features are
#   insensitive to the scaling factor).
# ligand-receptor edges, decoys and downstream networks: all taken from the AD Visium analysis (09, 09b, 08), not reselected, to ensure comparability.
# random forests: as in script 10 (stMLnet AutoPara = FALSE defaults; cells where the target is 0 removed); at most
#   30,000 receiving cells per type pair (random subsample with a fixed seed), to bound run time.
# Input: outputs of 07/08/09/09b (edges, decoys, networks); DATA_DIR/stereoseq_GSE269906/*.cellbin.gef (12 files).
# Output: DATA_DIR/derived/16_stereo/ (per-sample cell matrix caches and per-type-pair caches); DATA_DIR/derived/16_stereo.rds;
#       result tables under PROJ_DIR/results/16_stereoseq/; log.
# Environment: Windows + RStudio; requires hdf5r (CRAN, installed automatically). Run the whole script with the Source button; about 2-4 hours;
#   a rerun after interruption skips completed samples and type pairs.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "16_stereoseq")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
STEREO_DIR <- file.path(DATA_DIR, "stereoseq_GSE269906")
WORK_DIR <- file.path(DERIVED_DIR, "16_stereo")

INPUT_FILE <- file.path(DERIVED_DIR, "08_analysis_input.rds")
DECOY_FILE <- file.path(DERIVED_DIR, "09_decoy_scores.rds")
HOMO_FILE  <- file.path(DERIVED_DIR, "09b_homophilic.rds")
CAND_FILE  <- file.path(DERIVED_DIR, "07_candidates.rds")
OUT_FILE   <- file.path(DERIVED_DIR, "16_stereo.rds")

N_EACH       <- 2          # decoys per type: 2 each of receptor-swapped, ligand-swapped and expression-matched
N_DECOY_EACH <- 3 * N_EACH # decoys per real pair
LAMBDA       <- 100        # characteristic length of the diffusion-degradation kernel (µm), as in script 09
TRUNC        <- 600        # truncation distance (µm)
MIN_GENES    <- 150        # cell QC: minimum number of detected genes (as in Gong et al. 2025)
MARGIN       <- 1.3        # cell type: top score must be >= runner-up x MARGIN
MIN_MARKERS  <- 2          # cell type: minimum number of the type's markers detected
UM_PER_UNIT  <- 0.5        # coordinate unit 500 nm -> µm
MAX_TG       <- 10         # replacement design: targets sampled per cell-type pair
MIN_CELLS    <- 50
RF_MAX_CELLS <- 30000      # replacement design: maximum receiving cells per type pair (fixed-seed random subsample beyond this)
BLOCK        <- 2000       # block size of receiving cells (bounds distance-matrix memory)
N_TREES      <- 500
MTRY_DEFAULT <- 10
NODE_SIZE    <- 5
N_THREADS    <- max(1L, parallel::detectCores() - 2L)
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
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "16_stereoseq_%Y%m%d_%H%M%S.log"))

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
for (p in c("Matrix", "hdf5r", "ranger")) {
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
for (f in c(INPUT_FILE, DECOY_FILE, HOMO_FILE, CAND_FILE, STEREO_DIR)) {
  if (!file.exists(f)) {
    stop("找不到输入：", f, "（需先运行 00b、08、09、09b）")
  }
}
SETTINGS <- paste0("lambda=", LAMBDA, ";trunc=", TRUNC, ";mingenes=", MIN_GENES, ";margin=", MARGIN, ";maxtg=", MAX_TG,
                   ";trees=", N_TREES, ";seed=", SEED)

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

# cell-type markers: the classical markers of the original paper (Mathys 2019), plus type-specific highly expressed genes from this study's snRNA reference (script 07)
# (>= 3-fold over the highest other type, CPM >= 200, top 40 by CPM; lncRNA-style names excluded).
# with classical markers alone, most INH, MG and OPC cells in shallowly sequenced cells cannot be assigned; with the extended sets every type is identified stably.
CLASSIC <- list(EX = c("SNAP25", "SYT1", "NRGN", "SLC17A7"), INH = c("GAD1", "GAD2"),
                ASC = c("AQP4", "GLUL", "GFAP", "SLC1A2"), ODC = c("MBP", "PLP1", "MOBP"),
                OPC = c("VCAN", "PDGFRA"), MG = c("CD74", "CSF1R", "P2RY12", "C3"), VASC = c("CLDN5", "FLT1", "VWF"))
cand <- readRDS(CAND_FILE)
check(all(c("cpm", "pct") %in% names(cand)) && is.matrix(cand$cpm), "07 的候选清单含各类型 CPM 矩阵")
# type-specific fold: a gene's CPM in type t / its highest CPM among the other 6 types (computed from the CPM matrix of 07)
fold_vs_next <- sapply(colnames(cand$cpm), function(t) cand$cpm[, t] / pmax(apply(cand$cpm[, colnames(cand$cpm) != t, drop = FALSE], 1, max), 1e-9))
rownames(fold_vs_next) <- rownames(cand$cpm)
MARKERS <- lapply(names(CLASSIC), function(t) {
  fo <- fold_vs_next[, t]
  cp <- cand$cpm[, t]
  g <- names(cp)[fo >= 3 & cp >= 200 & !grepl("^LINC|^AC[0-9]|^AL[0-9]|-AS[0-9]|^MIR", names(cp))]
  g <- g[order(-cp[g])][seq_len(min(40, length(g)))]
  union(CLASSIC[[t]], g)
})
names(MARKERS) <- names(CLASSIC)
check(all(lengths(MARKERS) > lengths(CLASSIC)), "每类细胞都由 snRNA 参考补充了类型特异标志基因（扩充规则生效）")
for (t in names(MARKERS)) log_msg("  ", t, " 标志基因（", length(MARKERS[[t]]), "）：", paste(MARKERS[[t]], collapse = ", "))
log_msg("细胞类型标志基因数：", paste(names(MARKERS), lengths(MARKERS), sep = " ", collapse = "，"))
marker_sig <- paste(unlist(lapply(names(MARKERS), function(t) paste(t, paste(sort(MARKERS[[t]]), collapse = ",")))), collapse = ";")
SETTINGS <- paste0(SETTINGS, ";markers=", sum(utf8ToInt(marker_sig)), "_", nchar(marker_sig))   # fingerprint of the marker sets: changing the markers invalidates all caches
check(setequal(names(MARKERS), unique(c(E$sender, E$receiver))), "标志基因的 7 类与信号边的细胞类型一致")
need <- unique(c(E$ligand, E$receptor, unlist(lapply(dlist, function(d) c(d$lig, d$rec))),
                 unlist(lapply(nets, function(rc) lapply(rc, function(n) n$TFTar$target))), unlist(MARKERS)))


# =============================================================================
# Part 2: read the cellbin.gef of 12 samples, QC, cell types
# =============================================================================
log_msg("==== 第二部分：读取 Stereo-seq 细胞矩阵 ====")
gef_files <- sort(list.files(STEREO_DIR, pattern = "\\.cellbin\\.gef$", full.names = TRUE))
check(length(gef_files) == 12, paste0("找到 12 个 cellbin.gef 文件（实际 ", length(gef_files), " 个）"))
samples <- sub("_.*", "", basename(gef_files))

read_gef <- function(path) {
  f <- hdf5r::H5File$new(path, mode = "r")
  on.exit(f$close_all())
  res <- as.integer(hdf5r::h5attr(f, "resolution"))
  check(res == 500L, paste0(basename(path), "：坐标分辨率属性为 500 nm"))
  cell <- f[["cellBin/cell"]]$read()
  gene <- f[["cellBin/gene"]]$read()
  ce <- f[["cellBin/cellExp"]]$read()
  n <- nrow(cell)
  check(sum(cell$geneCount) == nrow(ce), paste0(basename(path), "：cellExp 行数 = Σ geneCount"))
  j <- rep(seq_len(n), cell$geneCount)
  M <- sparseMatrix(i = ce$geneID + 1L, j = j, x = as.numeric(ce$count), dims = c(nrow(gene), n),
                    dimnames = list(gene$geneName, paste0("c", cell$id)))
  check(isTRUE(all.equal(as.numeric(colSums(M)), as.numeric(cell$expCount))), paste0(basename(path), "：每个细胞的 UMI 总数与文件记录一致"))
  list(M = M, meta = data.frame(cell = colnames(M), x_um = cell$x * UM_PER_UNIT, y_um = cell$y * UM_PER_UNIT,
                                n_genes = cell$geneCount, n_umi = cell$expCount, area = cell$area, stringsAsFactors = FALSE))
}

score_types <- function(Xn) {   # Xn: cells x genes (log-normalised), including all markers
  sc <- sapply(names(MARKERS), function(t) {
    g <- intersect(MARKERS[[t]], colnames(Xn))
    rowMeans(as.matrix(Xn[, g, drop = FALSE]))
  })
  nd <- sapply(names(MARKERS), function(t) {
    g <- intersect(MARKERS[[t]], colnames(Xn))
    rowSums(as.matrix(Xn[, g, drop = FALSE]) > 0)
  })
  top <- max.col(sc, ties.method = "first")
  s1 <- sc[cbind(seq_len(nrow(sc)), top)]
  s2 <- apply(sc, 1, function(v) sort(v, decreasing = TRUE)[2])
  ok <- s1 > 0 & nd[cbind(seq_len(nrow(sc)), top)] >= MIN_MARKERS & s1 >= MARGIN * s2
  ct <- ifelse(ok, colnames(sc)[top], NA_character_)
  ct
}

cells_all <- list()
for (i in seq_along(gef_files)) {
  sid <- samples[i]
  f <- file.path(WORK_DIR, paste0("16_cells_", sid, ".rds"))
  if (file.exists(f) && identical(readRDS(f)$settings, SETTINGS)) {
    cells_all[[sid]] <- readRDS(f)
    log_msg("  ", sid, " 已读取（缓存）：", nrow(cells_all[[sid]]$meta), " 个合格细胞")
    next
  }
  t0 <- Sys.time()
  g <- read_gef(gef_files[i])
  keep <- g$meta$n_genes >= MIN_GENES
  M <- g$M[, keep, drop = FALSE]
  meta <- g$meta[keep, ]
  rm(g)
  invisible(gc())
  tot <- colSums(M)
  gkeep <- intersect(need, rownames(M))
  Xn <- t(M[gkeep, , drop = FALSE])
  Xn <- Diagonal(x = 1e4 / tot) %*% Xn
  Xn@x <- log1p(Xn@x)
  colnames(Xn) <- gkeep
  meta$type <- score_types(Xn)
  n1 <- min(2000, nrow(meta))
  d1 <- sqrt(outer(meta$x_um[1:n1], meta$x_um, "-")^2 + outer(meta$y_um[1:n1], meta$y_um, "-")^2)
  d1[cbind(1:n1, 1:n1)] <- Inf
  nn <- apply(d1, 1, min)
  rm(d1)
  cells_all[[sid]] <- list(X = Xn, meta = meta, nn_um = median(nn), settings = SETTINGS)
  saveRDS(cells_all[[sid]], f)
  log_msg("  ", sid, "：全部 ", length(keep), " 个细胞，基因 ≥ ", MIN_GENES, " 的 ", sum(keep), " 个；每细胞基因数中位数 ",
          median(meta$n_genes), "，UMI 中位数 ", median(meta$n_umi), "；最近邻距离中位数 ", round(median(nn), 1),
          " µm；细胞类型：", paste(names(table(meta$type)), table(meta$type), sep = " ", collapse = "，"),
          "，未分类 ", sum(is.na(meta$type)), "；用时 ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
}
qc <- do.call(rbind, lapply(names(cells_all), function(s) {
  mt <- cells_all[[s]]$meta
  data.frame(sample = s, n_cells = nrow(mt), median_genes = median(mt$n_genes), median_umi = median(mt$n_umi),
             nn_um = cells_all[[s]]$nn_um, t(as.matrix(table(factor(mt$type, levels = names(MARKERS))))),
             unassigned = sum(is.na(mt$type)))
}))
write.csv(qc, file.path(OUT_DIR, "16_sample_qc_celltypes.csv"), row.names = FALSE)
log_msg("合格细胞合计 ", sum(qc$n_cells), " 个（原文 398,741 个）；已分类 ", sum(qc$n_cells) - sum(qc$unassigned), " 个")
check(all(qc$nn_um > 3 & qc$nn_um < 40), "细胞最近邻距离中位数在 3–40 µm 之间（坐标单位换算正确）")
tot <- vapply(names(MARKERS), function(t) sum(qc[[t]]), numeric(1))
log_msg("各细胞类型合计细胞数：", paste0(names(tot), " ", tot, collapse = "；"))
log_msg("每个样本内少于 ", MIN_CELLS, " 个细胞的类型在该样本中不参与计算（见第四、五部分）；按此规则各类型可用的样本数：",
        paste0(names(MARKERS), " ", vapply(names(MARKERS), function(t) sum(qc[[t]] >= MIN_CELLS), integer(1)), "/", nrow(qc), collapse = "；"))
check(sum(tot >= 500) >= 5, "至少 5 类细胞合计 ≥ 500 个（标志基因在 Stereo-seq 深度下可用）")

# =============================================================================
# Part 3: shared functions (same kernels and metrics as script 14)
# =============================================================================
k_stml <- function(D) 1 / pmax(D, 1)
k_diff <- function(D) ifelse(D > 0 & D <= TRUNC, besselK(pmax(D, 1e-9) / LAMBDA, 0), 0)
sp_cor <- function(a, b) {
  if (length(a) < 10 || sd(a) == 0 || sd(b) == 0) return(NA_real_)
  suppressWarnings(cor(a, b, method = "spearman"))
}
# within one sample, kernel-weighted ligand supply from sending cells js to receiving cells jr (receivers x ligands), computed in blocks
supply <- function(X, meta, js, jr, ligs, kf) {
  LS <- matrix(0, length(jr), length(ligs), dimnames = list(NULL, ligs))
  L <- as.matrix(X[js, ligs, drop = FALSE])
  for (b in split(seq_along(jr), ceiling(seq_along(jr) / BLOCK))) {
    D <- sqrt(outer(meta$x_um[js], meta$x_um[jr[b]], "-")^2 + outer(meta$y_um[js], meta$y_um[jr[b]], "-")^2)
    LS[b, ] <- crossprod(kf(D), L)
  }
  LS
}

# feature table: real pair + 6 decoys per edge (as in 10, 13 and 14)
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

# =============================================================================
# Part 4: activity per type pair (both kernels) and mechanism metrics
# =============================================================================
log_msg("==== 第四部分：活性与机制指标 ====")
pairs <- unique(E[, c("sender", "receiver")])
pairs <- pairs[order(pairs$receiver, pairs$sender), ]
mech <- list()
for (p in seq_len(nrow(pairs))) {
  k <- pairs$sender[p]
  r <- pairs$receiver[p]
  f <- file.path(WORK_DIR, paste0("16_act_", k, "_", r, ".rds"))
  if (file.exists(f) && identical(readRDS(f)$settings, SETTINGS)) {
    log_msg("  ", k, "→", r, " 活性已完成（缓存）")
    mh <- readRDS(f)$mech
    mech[[p]] <- if (is.null(mh)) data.frame() else mh
    next
  }
  t0 <- Sys.time()
  ie <- which(E$sender == k & E$receiver == r)
  ft <- feat_table(ie)
  ligs <- unique(ft$lig)
  recs <- unique(ft$rec)
  act <- list()      # per kernel: receiving cells x features (stacked across samples)
  Rx <- NULL
  Yrows <- list()
  mm <- list()
  for (kn in c("stMLnet_1/d", "diffusion_K0")) act[[kn]] <- list()
  for (s in names(cells_all)) {
    X <- cells_all[[s]]$X
    meta <- cells_all[[s]]$meta
    js <- which(meta$type %in% k)
    jr <- which(meta$type %in% r)
    if (length(js) < MIN_CELLS || length(jr) < MIN_CELLS) next
    Rm <- as.matrix(X[jr, recs, drop = FALSE])
    for (kn in c("stMLnet_1/d", "diffusion_K0")) {
      LS <- supply(X, meta, js, jr, ligs, if (kn == "stMLnet_1/d") k_stml else k_diff)
      A <- Rm[, ft$rec, drop = FALSE] * LS[, ft$lig, drop = FALSE]
      colnames(A) <- ft$id
      act[[kn]][[s]] <- A
      for (e in unique(ft$edge)) {
        ii <- which(ft$edge == e)
        i0 <- ii[ft$set[ii] == 0]
        rpos <- Rm[, ft$rec[i0]] > 0
        ls0 <- LS[, ft$lig[i0]]
        base <- data.frame(sample = s, kernel = kn, cp = paste(k, r, sep = "-"), edge = e, n_recv = length(jr), n_rec_pos = sum(rpos),
                           rho_receptor = sp_cor(A[rpos, i0], Rm[rpos, ft$rec[i0]]),
                           cv_supply = if (mean(ls0) > 0) sd(ls0) / mean(ls0) else NA_real_)
        for (j in ii[ft$set[ii] != 0]) {
          mm[[length(mm) + 1]] <- cbind(base, decoy_type = ft$dtype[j],
                                        rho_activity = sp_cor(A[rpos, i0], A[rpos, j]),
                                        rho_supply = sp_cor(ls0, LS[, ft$lig[j]]))
        }
      }
    }
    Yrows[[s]] <- jr
  }
  mech[[p]] <- if (length(mm)) do.call(rbind, mm) else data.frame()   # store an empty table when no sample has enough cells, keeping list positions
  saveRDS(list(act = act, ft = ft, rows = Yrows, mech = mech[[p]], settings = SETTINGS), f)
  log_msg("  ", k, "→", r, "：", length(Yrows), " 个样本有足够细胞，接收细胞合计 ", sum(lengths(Yrows)), "，用时 ",
          round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
}
mech <- do.call(rbind, mech)

# =============================================================================
# Part 5: random forests of the replacement design (both kernels)
# =============================================================================
log_msg("==== 第五部分：替换设计随机森林 ====")
set_type <- c("real", rep("swap_receptor", N_EACH), rep("swap_ligand", N_EACH), rep("matched", N_EACH))
fit_rf <- function(F, y) {
  keep <- if (sum(y == 0) > 1) which(y != 0) else seq_along(y)
  if (length(keep) < MIN_CELLS) return(NULL)
  dat <- F[keep, , drop = FALSE]
  dat <- dat[, apply(dat, 2, sd) > 0, drop = FALSE]
  if (ncol(dat) < 2) return(NULL)
  df <- data.frame(scale(dat), Target = as.numeric(scale(y[keep])))
  colnames(df) <- c(paste0("LR", seq_len(ncol(dat))), "Target")
  fit <- ranger::ranger(Target ~ ., data = df, num.trees = N_TREES, mtry = min(MTRY_DEFAULT, ncol(dat)),
                        min.node.size = NODE_SIZE, splitrule = "variance", importance = "permutation",
                        seed = 2021, num.threads = N_THREADS)
  list(r2 = fit$r.squared, n = length(keep))
}
rf <- list()
for (p in seq_len(nrow(pairs))) {
  k <- pairs$sender[p]
  r <- pairs$receiver[p]
  f <- file.path(WORK_DIR, paste0("16_rf_", k, "_", r, ".rds"))
  if (file.exists(f) && identical(readRDS(f)$settings, SETTINGS)) {
    rr <- readRDS(f)$res
    rf[[p]] <- if (is.null(rr)) data.frame() else rr
    log_msg("  ", k, "→", r, " 随机森林已完成（缓存）")
    next
  }
  t0 <- Sys.time()
  set.seed(SEED)
  a <- readRDS(file.path(WORK_DIR, paste0("16_act_", k, "_", r, ".rds")))
  ft <- a$ft
  ie <- which(E$sender == k & E$receiver == r)
  nt <- nets[[r]][[paste(k, r, sep = "-")]]
  lk <- merge(merge(data.frame(Ligand = nt$LigRec$source, Receptor = nt$LigRec$target),
                    data.frame(Receptor = nt$RecTF$source, TF = nt$RecTF$target), by = "Receptor"),
              data.frame(TF = nt$TFTar$source, Target = nt$TFTar$target), by = "TF")
  lk <- unique(lk[, c("Ligand", "Receptor", "Target")])
  lk$edge <- E$edge[ie][match(paste(lk$Ligand, lk$Receptor), paste(E$ligand[ie], E$receptor[ie]))]
  lk <- lk[!is.na(lk$edge), ]
  n_up <- tapply(lk$edge, lk$Target, function(v) length(unique(v)))
  tgs <- sort(names(n_up)[n_up > 1])
  # targets must be present in every sample matrix and have enough non-zero values in receiving cells
  if (length(a$rows)) {
    y_all <- function(g) unlist(lapply(names(a$rows), function(s) {
      X <- cells_all[[s]]$X
      if (g %in% colnames(X)) as.numeric(X[a$rows[[s]], g]) else rep(NA_real_, length(a$rows[[s]]))
    }))
    tgs <- tgs[vapply(tgs, function(g) { y <- y_all(g); !anyNA(y) && sum(y != 0) >= MIN_CELLS }, logical(1))]
  } else tgs <- character(0)
  if (length(tgs) > MAX_TG) tgs <- sort(sample(tgs, MAX_TG))
  res <- list()
  n_all <- sum(lengths(a$rows))
  sub_rows <- if (n_all > RF_MAX_CELLS) sort(sample.int(n_all, RF_MAX_CELLS)) else seq_len(n_all)
  for (kn in names(a$act)) {
    if (!length(a$act[[kn]])) next
    A <- do.call(rbind, a$act[[kn]])[sub_rows, , drop = FALSE]
    for (g in tgs) {
      y <- y_all(g)[sub_rows]
      edges_g <- unique(lk$edge[lk$Target == g])
      for (st in 0:N_DECOY_EACH) {
        cols <- ft$id[ft$edge %in% edges_g & ft$set == st]
        fit <- fit_rf(A[, cols, drop = FALSE], y)
        if (is.null(fit)) next
        res[[length(res) + 1]] <- data.frame(cp = paste(k, r, sep = "-"), kernel = kn, Target = g, set = st,
                                             r2 = fit$r2, n_cells = fit$n)
      }
    }
  }
  rf[[p]] <- if (length(res)) do.call(rbind, res) else data.frame()   # store an empty table when no target can be modelled, keeping list positions
  saveRDS(list(res = rf[[p]], settings = SETTINGS), f)
  log_msg("  ", k, "→", r, "：靶基因 ", length(tgs), " 个（符合条件的共 ", length(n_up[n_up > 1]), "），接收细胞 ", length(sub_rows), " / ", n_all, "，用时 ",
          round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
}
rf <- do.call(rbind, rf)

# =============================================================================
# Part 6: summary
# =============================================================================
log_msg("==== 第六部分：汇总 ====")
lab <- c(swap_ligand = "换配体", swap_receptor = "换受体", matched = "表达匹配", homophilic = "同亲性")
q <- function(v) {
  v <- v[is.finite(v)]
  c(n = length(v), median = median(v), q25 = unname(quantile(v, 0.25)), q75 = unname(quantile(v, 0.75)), frac_gt_0.95 = mean(v > 0.95))
}
# mechanism: median across samples within each edge first, then summarised across edges
# per-edge metrics are the median across samples; samples with fewer than 10 receptor-positive cells get NA for that metric and are ignored in the median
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
log_msg("---- 机制（每条边先对样本取中位数，忽略受体阳性细胞不足 10 个的样本；n = 有估计值的边数）")
for (mt in c("rho_activity_real_vs_swap_ligand", "rho_supply_real_vs_swap_ligand", "rho_activity_real_vs_swap_receptor",
             "rho_activity_real_vs_matched", "rho_activity_vs_receptor", "cv_ligand_supply")) {
  a <- msum[msum$metric == mt & msum$kernel == "stMLnet_1/d", ]
  b <- msum[msum$metric == mt & msum$kernel == "diffusion_K0", ]
  if (!nrow(a)) next
  log_msg("  ", mt, "（n = ", a$n, "）：1/d 核中位数 ", round(a$median, 3), " [", round(a$q25, 3), ", ", round(a$q75, 3), "]；扩散核 ",
          round(b$median, 3), " [", round(b$q25, 3), ", ", round(b$q75, 3), "]",
          if (startsWith(mt, "rho")) paste0("；> 0.95 比例 ", round(a$frac_gt_0.95, 3), " vs ", round(b$frac_gt_0.95, 3)) else "")
}
# consequence
csum <- list()
for (kn in c("stMLnet_1/d", "diffusion_K0")) {
  d <- rf[rf$kernel == kn, ]
  if (!nrow(d)) next
  w <- reshape(d[, c("cp", "Target", "set", "r2")], idvar = c("cp", "Target"), timevar = "set", direction = "wide")
  w <- w[!is.na(w$r2.0), ]
  log_msg("---- 替换设计，", kn, "：", nrow(w), " 个靶基因模型，", length(unique(w$cp)), " 个类型对；真实组袋外 R² 中位数 ", round(median(w$r2.0), 3))
  for (tp in c("swap_ligand", "swap_receptor", "matched")) {
    sc <- intersect(paste0("r2.", which(set_type == tp) - 1), names(w))
    dlt <- w$r2.0 - rowMeans(w[, sc, drop = FALSE], na.rm = TRUE)
    ok <- is.finite(dlt)
    cpm <- tapply(dlt[ok], w$cp[ok], median)
    st <- binom.test(sum(cpm > 0), max(1, sum(cpm != 0)))
    csum[[paste(kn, tp)]] <- data.frame(kernel = kn, decoy_type = tp, n_models = sum(ok), delta_r2_median = median(dlt[ok]),
                                        frac_models_real_higher = mean(dlt[ok] > 0), n_cp = length(cpm), cp_real_higher = sum(cpm > 0), sign_p = st$p.value)
    log_msg("  对", lab[tp], "诱饵组：ΔR² 中位数 ", signif(median(dlt[ok]), 3), "；真实组更高的模型占 ", round(mean(dlt[ok] > 0), 3),
            "；类型对层面真实组更高 ", sum(cpm > 0), " / ", length(cpm), "，符号检验 p = ", signif(st$p.value, 3))
  }
}
csum <- do.call(rbind, csum)
rownames(csum) <- NULL
# receptor detection diagnostic: detection rate of the real receptor and of the receptor-swapped decoys' receptors in receiving cells (all usable samples pooled). If the real receptor were systematically better detected,
# 'real set better than receptor-swapped set' could reflect detection (depth) rather than receptor identity.
det_rows <- list()
for (p in seq_len(nrow(pairs))) {
  k <- pairs$sender[p]
  r <- pairs$receiver[p]
  ft <- feat_table(which(E$sender == k & E$receiver == r))
  genes <- unique(ft$rec)
  n_tot <- 0
  n_det <- setNames(numeric(length(genes)), genes)
  for (s in names(cells_all)) {
    meta <- cells_all[[s]]$meta
    js <- which(meta$type %in% k)
    jr <- which(meta$type %in% r)
    if (length(js) < MIN_CELLS || length(jr) < MIN_CELLS) next
    X <- cells_all[[s]]$X
    g2 <- intersect(genes, colnames(X))
    n_det[g2] <- n_det[g2] + Matrix::colSums(X[jr, g2, drop = FALSE] > 0)
    n_tot <- n_tot + length(jr)
  }
  if (n_tot == 0) next
  for (e in unique(ft$edge)) {
    r0 <- ft$rec[ft$edge == e & ft$set == 0]
    rs <- ft$rec[ft$edge == e & ft$dtype == "swap_receptor"]
    if (!length(rs)) next
    det_rows[[length(det_rows) + 1]] <- data.frame(cp = paste(k, r, sep = "-"), edge = e, receptor = r0, det_real = n_det[r0] / n_tot,
                                                   det_swap = mean(n_det[rs] / n_tot), n_recv = n_tot)
  }
}
det <- do.call(rbind, det_rows)
rownames(det) <- NULL
log_msg("---- 受体检出率诊断（接收细胞中，", nrow(det), " 条有换受体诱饵的边）：真实受体检出率中位数 ", signif(median(det$det_real), 3),
        "，换受体诱饵受体 ", signif(median(det$det_swap), 3), "；真实 > 诱饵的边 ", sum(det$det_real > det$det_swap), " 条（符号检验 p = ",
        signif(binom.test(sum(det$det_real > det$det_swap), sum(det$det_real != det$det_swap))$p.value, 2), "）")
cpd <- tapply(det$det_real - det$det_swap, det$cp, median)
for (kn in unique(csum$kernel)) {
  d <- rf[rf$kernel == kn, ]
  w <- reshape(d[, c("cp", "Target", "set", "r2")], idvar = c("cp", "Target"), timevar = "set", direction = "wide")
  w <- w[!is.na(w$r2.0), ]
  sc <- intersect(paste0("r2.", which(set_type == "swap_receptor") - 1), names(w))
  dlt <- w$r2.0 - rowMeans(w[, sc, drop = FALSE], na.rm = TRUE)
  cpm <- tapply(dlt[is.finite(dlt)], w$cp[is.finite(dlt)], median)
  common <- intersect(names(cpm), names(cpd))
  log_msg("  ", kn, "：类型对层面 ΔR²(真实 − 换受体) 与受体检出率差（真实 − 诱饵）的 Spearman 相关 ",
          round(cor(cpm[common], cpd[common], method = "spearman"), 3), "（", length(common), " 对）")
}
write.csv(det, file.path(OUT_DIR, "16_receptor_detection.csv"), row.names = FALSE)
write.csv(msum, file.path(OUT_DIR, "16_mechanism_summary.csv"), row.names = FALSE)
write.csv(me, file.path(OUT_DIR, "16_mechanism_per_edge.csv"), row.names = FALSE)
write.csv(csum, file.path(OUT_DIR, "16_replacement_summary.csv"), row.names = FALSE)
write.csv(rf, file.path(OUT_DIR, "16_replacement_per_model.csv"), row.names = FALSE)
saveRDS(list(qc = qc, mech = mech, mech_edge = me, mech_summary = msum, rf = rf, rf_summary = csum, receptor_detection = det, settings = SETTINGS), OUT_FILE)
log_msg("结果已保存：", OUT_FILE)
log_msg("16 号脚本完成")
log_close()
