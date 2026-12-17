# =============================================================================
# 23_commot_decoy_audit.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: a third inference principle. Besides stMLnet (distance-weighted sum + random forest) and CellChat v2 (mass-action probability + label permutation),
#       run the same audit with COMMOT, based on collective optimal transport (Cang et al. Nat Methods 2023), on the same AD Visium sections, real pairs and
#       decoys: can COMMOT's communication scores and permutation tests distinguish real pairs from decoys, and does its received signal keep ligand identity?
# Design:
#   (1) Inputs as in script 17: the 37 primary-analysis sections, groups = niche labels (7 types), coordinates in µm; 180 real pairs with 6 decoys each
#       (2 each of receptor-swapped, ligand-swapped, expression-matched; homophilic decoys for homophilic pairs), 1,090 distinct gene pairs in all.
#   (2) COMMOT is run once per gene pair (the database holds that pair alone). COMMOT's 'collective' transport makes pairs sharing a ligand or receptor compete;
#       if decoys and real pairs were in one database, receptor-swapped decoys would compete with the real receptor for the same ligand, which is unfair to the real pair; if runs were grouped
#       by the replacement design, the real set would have only 65 distinct gene pairs against 169-180 in each decoy set, so the competition would still differ. Single-pair runs treat real pairs and decoys
#       exactly alike. On one section, single-pair runs were compared with a joint run of the 65 real pairs (see Methods).
#   (3) Parameters follow the COMMOT tutorial: expression normalize_total + log1p; other spatial_communication parameters at their defaults; distance limit
#       dis_thr = 250 µm, the same as CellChat's interaction.range in script 17, so that both methods are compared over the same signalling range
#       (the tutorial's dis_thr = 500 is in full-resolution image pixels and cannot be converted directly to the µm coordinates of this study).
#       Type-pair summaries and permutation tests follow COMMOT's cluster_communication (block means, 100 label permutations, random_seed = 1);
#       reproduced with matrix operations on the Python side and checked value for value against COMMOT's own function on the first 2 pairs of every section.
#   (4) Tests exactly as in script 17: fraction significant (p < 0.05 and score > 0); per-edge win rates of mean scores across sections and type-pair-level sign tests;
#       plus mechanism metrics: Spearman correlation between the real pair and each decoy of the signal that receiving-niche spots take up from the sending niche (the ligand-identity test of Fig. 2),
#       and the correlation of received signal with receptor expression.
# Input: Visium counts from 07, analysis input from 08 (niches, coordinates, total counts), decoys from 09/09b.
# Output: DATA_DIR/derived/23_commot/input/ (per-section exports), DATA_DIR/derived/23_commot/sections/ (per-section results, resumable);
#       DATA_DIR/derived/23_commot.rds; result tables under PROJ_DIR/results/23_commot/; log (one each for R and Python).
# Environment: Windows + RStudio. The script creates an isolated Python environment in DATA_DIR/py_commot (a venv from Anaconda's Python 3.10-3.12, otherwise conda Python 3.11) and installs pinned dependencies (first time about 10-20 minutes,
#   network required); later runs reuse it. The COMMOT computation takes several hours (about 9.5 hours with 8 worker processes in our run); a rerun after interruption skips completed sections.
#   Run the whole script with the Source button; 23_commot_worker.py must be in the same scripts directory as this script.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "23_commot")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
WORK_DIR <- file.path(DERIVED_DIR, "23_commot")
IN_DIR   <- file.path(WORK_DIR, "input")
SEC_DIR  <- file.path(WORK_DIR, "sections")
WORKER   <- file.path(PROJ_DIR, "scripts", "23_commot_worker.py")

ANACONDA <- Sys.getenv("ADSTML_CONDA_ROOT", unset = file.path(Sys.getenv("USERPROFILE"), "anaconda3"))           # local Anaconda installation; used only to create an isolated environment, base is not modified
PY_ENV   <- file.path(DATA_DIR, "py_commot")      # isolated Python environment
PY_PKGS  <- c("numpy==1.26.4", "pandas==2.1.4", "scipy==1.11.4", "anndata==0.10.9", "scanpy==1.10.4", "pot==0.9.4",
              "scikit-learn==1.4.2", "networkx==3.2.1", "plotly==5.24.1", "python-igraph==0.11.8", "leidenalg==0.10.2",
              "libpysal==4.10", "matplotlib==3.8.4", "h5py==3.11.0")
COMMOT_VERSION <- "0.0.3"                         # latest version on PyPI; its declared dependency karateclub is not installed (see the worker notes)

VIS_FILE   <- file.path(DERIVED_DIR, "07_visium_counts.rds")
INPUT_FILE <- file.path(DERIVED_DIR, "08_analysis_input.rds")
DECOY_FILE <- file.path(DERIVED_DIR, "09_decoy_scores.rds")
HOMO_FILE  <- file.path(DERIVED_DIR, "09b_homophilic.rds")
OUT_FILE   <- file.path(DERIVED_DIR, "23_commot.rds")

N_EACH       <- 2          # decoys per type: 2 each of receptor-swapped, ligand-swapped and expression-matched (as in 10, 14 and 17)
N_DECOY_EACH <- 3 * N_EACH
DIS_THR      <- 250        # µm, the same as CellChat's interaction.range in script 17
N_PERM       <- 100        # number of permutations in the COMMOT tutorial
PERM_SEED    <- 1          # default random_seed of COMMOT cluster_communication
N_WORKERS    <- max(1L, min(8L, parallel::detectCores() - 2L))

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, OUT_DIR, DERIVED_DIR, WORK_DIR, IN_DIR, SEC_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
STAMP    <- format(Sys.time(), "%Y%m%d_%H%M%S")
LOG_FILE <- file.path(LOG_DIR, paste0("23_commot_", STAMP, ".log"))
PY_LOG   <- file.path(LOG_DIR, paste0("23_commot_python_", STAMP, ".log"))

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
log_msg("Python 端日志：", PY_LOG)
log_msg("R 版本：", R.version.string)
for (p in c("Matrix", "ggplot2", "patchwork")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("缺少 R 包 ", p, "（前面的脚本已安装过；若在新环境运行，请先安装）")
  }
  log_msg("  ", p, " ", as.character(packageVersion(p)))
}
suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})
for (f in c(VIS_FILE, INPUT_FILE, DECOY_FILE, HOMO_FILE, WORKER)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f, "（需先运行 07、08、09、09b；23_commot_worker.py 须在 scripts 目录）")
  }
}
SETTINGS <- paste0("commot=", COMMOT_VERSION, ";mode=single_pair;dis_thr=", DIS_THR, ";nperm=", N_PERM, ";seed=", PERM_SEED,
                   ";norm=normalize_total_median+log1p;ndecoy=", N_DECOY_EACH)

# =============================================================================
# Part 1: data and decoys, exported per section
# =============================================================================
log_msg("==== 第一部分：数据与诱饵 ====")
inp <- readRDS(INPUT_FILE)
m <- inp$meta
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
es <- do.call(rbind, lapply(seq_len(nrow(E)), function(i) {
  data.frame(edge = E$edge[i], sender = E$sender[i], receiver = E$receiver[i], set = 0:N_DECOY_EACH,
             dtype = c("real", dlist[[i]]$dtype), lig = c(E$ligand[i], dlist[[i]]$lig), rec = c(E$receptor[i], dlist[[i]]$rec),
             stringsAsFactors = FALSE)
}))
es$pair_id <- paste(es$lig, es$rec, sep = "|")
pu <- unique(es[, c("pair_id", "lig", "rec")])
check(!anyDuplicated(pu$pair_id), "基因对编号唯一")
log_msg("信号边 ", nrow(E), " 条 x 7 组 = ", nrow(es), " 行；不同的基因对 ", nrow(pu), " 个（真实配对 ",
        length(unique(es$pair_id[es$set == 0])), " 个）")
check(!any(es$pair_id[es$set > 0] %in% es$pair_id[es$set == 0]), "没有诱饵恰好是另一条边的真实配对")

vc <- readRDS(VIS_FILE)
check(identical(colnames(vc), m$barcode), "Visium 计数与分析输入的斑点顺序一致")
genes <- unique(c(pu$lig, pu$rec))
check(all(genes %in% rownames(vc)), paste0("全部 ", length(genes), " 个信号基因都在 Visium 计数矩阵中"))
secs <- unique(m$Sample)
check(length(secs) == 37, paste0("主分析切片 37 张（实际 ", length(secs), " 张）"))
export_tag <- file.path(IN_DIR, "export_settings.txt")
export_sig <- paste0("n_spots=", nrow(m), ";genes=", length(genes), ";pairs=", nrow(pu), ";rows=", nrow(es))
if (file.exists(export_tag) && identical(readLines(export_tag, warn = FALSE), export_sig) &&
    all(file.exists(file.path(IN_DIR, secs, "counts.mtx")))) {
  log_msg("逐切片导出已存在且与当前输入一致，跳过导出")
} else {
  for (s in secs) {
    j <- which(m$Sample == s)
    d <- file.path(IN_DIR, s)
    if (!dir.exists(d)) dir.create(d, recursive = TRUE)
    if (!dir.exists(d)) stop("目录创建失败：", d)
    Matrix::writeMM(vc[genes, j], file.path(d, "counts.mtx"))
    writeLines(genes, file.path(d, "genes.txt"))
    write.csv(data.frame(barcode = m$barcode[j], x_um = m$x_um[j], y_um = m$y_um[j], niche = as.character(m$niche[j]), nUMI = m$nUMI[j]),
              file.path(d, "spots.csv"), row.names = FALSE)
  }
  write.csv(pu, file.path(IN_DIR, "pairs_unique.csv"), row.names = FALSE)
  write.csv(es, file.path(IN_DIR, "edge_sets.csv"), row.names = FALSE)
  write.csv(data.frame(section = secs), file.path(IN_DIR, "sections.csv"), row.names = FALSE)
  writeLines(export_sig, export_tag)
  log_msg("已导出 ", length(secs), " 张切片（", length(genes), " 个基因的原始计数、µm 坐标、龛位、全基因总计数）")
}
rm(vc)
invisible(gc())

# =============================================================================
# Part 2: Python environment (isolated, pinned versions)
# =============================================================================
log_msg("==== 第二部分：Python 环境 ====")
Sys.setenv(PYTHONUTF8 = "1")   # Python file and console I/O use UTF-8 throughout (the Windows default GBK fails on Chinese text and 'µ')
py_in_env <- function() {
  cand <- c(file.path(PY_ENV, "python.exe"), file.path(PY_ENV, "Scripts", "python.exe"))   # conda environment / venv
  cand[file.exists(cand)][1]
}
run_cmd <- function(exe, args, what) {
  log_msg("运行：", what)
  st <- system2(exe, args)
  if (!identical(st, 0L)) stop(what, " 失败（退出码 ", st, "）。请把 RStudio 控制台中这一步的报错发给我。")
}
PY <- py_in_env()
if (is.na(PY)) {
  base_py <- file.path(ANACONDA, "python.exe")
  if (!file.exists(base_py)) stop("找不到 Anaconda 的 python.exe：", base_py)
  v <- system2(base_py, "--version", stdout = TRUE, stderr = TRUE)
  log_msg("Anaconda base：", v)
  minor <- suppressWarnings(as.integer(sub("^Python 3\\.([0-9]+).*$", "\\1", v[1])))
  if (!is.na(minor) && minor >= 10 && minor <= 12) {
    run_cmd(base_py, c("-m", "venv", shQuote(PY_ENV)), "用 Anaconda 的 Python 建立独立 venv")
  } else {
    conda <- file.path(ANACONDA, "Scripts", "conda.exe")
    if (!file.exists(conda)) stop("找不到 conda.exe：", conda)
    # the libmamba solver plugin of the local conda is broken, so the classic solver is used
    run_cmd(conda, c("create", "-y", "-p", shQuote(PY_ENV), "python=3.11", "pip", "--solver=classic"), "用 conda 建立 Python 3.11 环境")
  }
  PY <- py_in_env()
  if (is.na(PY)) stop("Python 环境建立后仍找不到 python.exe：", PY_ENV)
  run_cmd(PY, c("-m", "pip", "install", "--upgrade", "pip"), "升级 pip")
  run_cmd(PY, c("-m", "pip", "install", PY_PKGS), "安装固定版本的依赖")
  run_cmd(PY, c("-m", "pip", "install", "--no-deps", paste0("commot==", COMMOT_VERSION)), "安装 COMMOT")
}
log_msg("Python：", PY)
chk <- system2(PY, c("-c", shQuote(paste0(
  "import sys,types; sys.modules['karateclub']=types.ModuleType('karateclub'); ",
  "import importlib.metadata as md, commot, ot, scanpy, anndata, numpy, pandas; ",
  "print(sys.version.split()[0], md.version('commot'), ot.__version__, scanpy.__version__, anndata.__version__, numpy.__version__, pandas.__version__)"))),
  stdout = TRUE, stderr = TRUE)
log_msg("Python / commot / POT / scanpy / anndata / numpy / pandas：", paste(chk, collapse = " "))
vv <- strsplit(tail(chk, 1), " ")[[1]]
check(length(vv) == 7 && vv[2] == COMMOT_VERSION && vv[6] == "1.26.4" && vv[7] == "2.1.4" && vv[3] == "0.9.4",
      "Python 环境中 COMMOT 0.0.3、POT 0.9.4、numpy 1.26.4、pandas 2.1.4 可导入")

# =============================================================================
# Part 3: COMMOT (per section, per gene pair)
# =============================================================================
log_msg("==== 第三部分：COMMOT ====")
log_msg("并行进程 ", N_WORKERS, "；进度见 RStudio 控制台与 Python 端日志")
t0 <- Sys.time()
st <- system2(PY, c(shQuote(WORKER), "--in_dir", shQuote(IN_DIR), "--out_dir", shQuote(SEC_DIR), "--log", shQuote(PY_LOG),
                    "--workers", N_WORKERS, "--dis_thr", DIS_THR, "--nperm", N_PERM, "--seed", PERM_SEED, "--n_check", 2,
                    "--settings", shQuote(SETTINGS)))
if (file.exists(PY_LOG)) {
  log_msg("---- Python 端日志 ----")
  cat(readLines(PY_LOG, encoding = "UTF-8", warn = FALSE), sep = "\n")
  cat("\n")
}
if (!identical(st, 0L)) stop("COMMOT 计算未全部完成（退出码 ", st, "），见上方 Python 端日志；重跑会跳过已完成的切片")
log_msg("COMMOT 计算用时 ", round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 2), " 小时")
done_ok <- vapply(secs, function(s) {
  f <- file.path(SEC_DIR, paste0(s, ".done"))
  file.exists(f) && identical(readLines(f, warn = FALSE)[1], SETTINGS)
}, logical(1))
check(all(done_ok), paste0(length(secs), " 张切片均已按当前设置完成"))
# design check: single-pair runs versus a joint run of all real pairs (COMMOT's collective transport) on one section
CC_FILE <- file.path(SEC_DIR, "collective_check.csv")
if (!file.exists(CC_FILE)) {
  st <- system2(PY, c(shQuote(WORKER), "--in_dir", shQuote(IN_DIR), "--out_dir", shQuote(SEC_DIR), "--log", shQuote(PY_LOG),
                      "--dis_thr", DIS_THR, "--settings", shQuote(SETTINGS), "--collective_check", shQuote(secs[1])))
  if (!identical(st, 0L)) stop("单配对 vs 集体运行的核对失败（退出码 ", st, "），见 Python 端日志")
}
cc <- read.csv(CC_FILE, stringsAsFactors = FALSE)
okc <- is.finite(cc$rho_received)
log_msg("单配对 vs 集体运行（切片 ", cc$section[1], "，", nrow(cc), " 个真实配对中 ", sum(okc), " 个有信号）：每个斑点收到的信号 Spearman ρ 最小 ",
        round(min(cc$rho_received[okc]), 4), "、中位数 ", round(median(cc$rho_received[okc]), 4), "；总量之比（集体 / 单配对）中位数 ",
        round(median(cc$total_joint[okc] / cc$total_single[okc]), 3))

# =============================================================================
# Part 4: summary (definitions as in script 17)
# =============================================================================
log_msg("==== 第四部分：汇总 ====")
net <- do.call(rbind, lapply(secs, function(s) read.csv(file.path(SEC_DIR, paste0(s, ".csv")), stringsAsFactors = FALSE)))
check(all(c("score", "pval", "rho_vs_real", "rho_receptor") %in% names(net)), "逐切片结果含得分、p 值与机制指标")
check(all(net$pval >= 0 & net$pval <= 1), "p 值在 [0, 1]")
log_msg("结果 ", nrow(net), " 行（切片 x 边 x 组）；覆盖真实配对 ", length(unique(net$edge[net$set == 0])), " / ", nrow(E),
        " 条；得分 = 0 的比例 ", round(mean(net$score == 0), 3))
lab <- c(swap_ligand = "换配体", swap_receptor = "换受体", matched = "表达匹配", homophilic = "同亲性")
net$sig <- net$pval < 0.05 & net$score > 0
sg <- aggregate(sig ~ dtype, net, mean)
nn <- aggregate(sig ~ dtype, net, length)
log_msg("显著（p < 0.05 且得分 > 0）的比例（切片 x 配对）：", paste0(sg$dtype, " ", round(sg$sig, 4), "（n = ", nn$sig, "）", collapse = "；"))
pe <- aggregate(cbind(score, sig) ~ edge + set + dtype + sender + receiver, net, mean)
er <- do.call(rbind, lapply(split(pe, pe$edge), function(d) {
  if (sum(d$dtype == "real") != 1) return(NULL)
  rv <- d$score[d$dtype == "real"]
  w <- function(tp) if (any(d$dtype == tp)) mean(rv > d$score[d$dtype == tp]) + 0.5 * mean(rv == d$score[d$dtype == tp]) else NA_real_
  data.frame(edge = d$edge[1], cp = paste(d$sender[1], d$receiver[1], sep = "-"), real = rv, n_decoy = sum(d$dtype != "real"),
             sig_real = d$sig[d$dtype == "real"], sig_decoy = mean(d$sig[d$dtype != "real"]),
             win_swap_ligand = w("swap_ligand"), win_swap_receptor = w("swap_receptor"), win_matched = w("matched"), win_homophilic = w("homophilic"))
}))
bt <- binom.test(sum(er$sig_real > er$sig_decoy), sum(er$sig_real != er$sig_decoy))
log_msg("逐边：真实配对显著比例 > 诱饵均值的边 ", sum(er$sig_real > er$sig_decoy), " 条，< 的 ", sum(er$sig_real < er$sig_decoy),
        " 条，相等 ", sum(er$sig_real == er$sig_decoy), " 条（共 ", nrow(er), "；符号检验 p = ", signif(bt$p.value, 2), "）")
summ <- list()
for (tp in names(lab)) {
  w <- er[[paste0("win_", tp)]]
  ok <- !is.na(w)
  if (!any(ok)) next
  cpm <- tapply(w[ok] - 0.5, er$cp[ok], median)
  stt <- binom.test(sum(cpm > 0), max(1, sum(cpm != 0)))
  summ[[tp]] <- data.frame(decoy_type = tp, n_edges = sum(ok), win_mean = mean(w[ok]), n_cp = length(cpm), cp_real_higher = sum(cpm > 0),
                           cp_decoy_higher = sum(cpm < 0), cp_tied = sum(cpm == 0), sign_p = stt$p.value,
                           sig_rate_real = mean(net$sig[net$dtype == "real"]), sig_rate_decoy = mean(net$sig[net$dtype == tp]))
  log_msg("  真实配对得分胜过", lab[tp], "诱饵的平均比例 ", round(mean(w[ok]), 3), "（相等记 0.5）；类型对层面真实更高 ",
          sum(cpm > 0), "、诱饵更高 ", sum(cpm < 0), "、持平 ", sum(cpm == 0), "（共 ", length(cpm), " 对），符号检验 p = ", signif(stt$p.value, 3))
}
summ <- do.call(rbind, summ)
rownames(summ) <- NULL

# mechanism: median across sections within each edge first, then summarised across edges
med_na <- function(v) if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE)
mech <- aggregate(cbind(rho_vs_real, rho_receptor) ~ edge + set + dtype, net, med_na, na.action = na.pass)
q <- function(v) { v <- v[is.finite(v)]; c(n = length(v), median = median(v), q25 = unname(quantile(v, 0.25)), q75 = unname(quantile(v, 0.75)),
                                           frac_gt_0.95 = mean(v > 0.95)) }
msum <- list()
for (tp in names(lab)) {
  d <- mech[mech$dtype == tp, ]
  if (!nrow(d)) next
  msum[[tp]] <- data.frame(metric = paste0("rho_real_vs_", tp), t(q(d$rho_vs_real)))
}
msum[["rec"]] <- data.frame(metric = "rho_received_vs_receptor", t(q(mech$rho_receptor[mech$set == 0])))
msum <- do.call(rbind, msum)
rownames(msum) <- NULL
log_msg("---- 机制（接收龛位斑点从发送龛位收到的信号；每条边先对切片取中位数）")
for (i in seq_len(nrow(msum))) {
  log_msg("  ", msum$metric[i], "：中位数 ", round(msum$median[i], 3), " [", round(msum$q25[i], 3), ", ", round(msum$q75[i], 3), "]，> 0.95 的比例 ",
          round(msum$frac_gt_0.95[i], 3), "（n = ", msum$n[i], "）")
}

write.csv(summ, file.path(OUT_DIR, "23_commot_summary.csv"), row.names = FALSE)
write.csv(msum, file.path(OUT_DIR, "23_commot_mechanism_summary.csv"), row.names = FALSE)
write.csv(er, file.path(OUT_DIR, "23_commot_per_edge.csv"), row.names = FALSE)
write.csv(mech, file.path(OUT_DIR, "23_commot_mechanism_per_edge.csv"), row.names = FALSE)
write.csv(net, file.path(OUT_DIR, "23_commot_per_section_pair.csv"), row.names = FALSE)
saveRDS(list(net = net, per_edge = er, summary = summ, mech = mech, mech_summary = msum, settings = SETTINGS), OUT_FILE)
log_msg("结果已保存：", OUT_FILE)
log_msg("23 号脚本完成")
log_close()
