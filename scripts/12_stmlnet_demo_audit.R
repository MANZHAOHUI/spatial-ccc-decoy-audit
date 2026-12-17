# =============================================================================
# 12_stmlnet_demo_audit.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: on the tutorial data of stMLnet's official tutorial (breast cancer Visium, ex_inputs.rda), run stMLnet with the authors' own source code
#       and tutorial parameters, then replace the real ligand-receptor pairs by 'decoy' pairs and repeat the same models, to test whether stMLnet's output
#       distinguishes real pairs from decoys. Same design as script 10 (AD data).
# Parts identical to the authors (pinned commit bfffc8f; three source files MD5-verified and loaded into one environment):
#   runMLnet (Normalize = FALSE, the authors' curated LigList / RecList / TGList, database ex_databases, with
#     receptor-TF scores filtered to the top 2% as when Databases = NULL) -> multilayer network for each 'sender -> receiver' type pair;
#   distance matrix = dist(locaMat); activity computed by getCPSiganlActivity (receptor x Σ ligand / max(d, 1));
#   random forests line-for-line identical to the serial branch of getSiganlImport (runRFModel + mergeVarsImport; AutoPara = TRUE,
#     NTrees 500, NTrys 10, TreeMethod variance, NodeSize 5, NPert 10, as in the tutorial).
# Replacement design: 7 sets per type pair - set 0 is the authors' original pipeline; set j replaces every real pair by its j-th decoy,
#   with decoy activities likewise computed by the authors' getCPSiganlActivity. Tests: (1) model level - is the out-of-bag R² of the decoy sets lower than
#   that of the real set; (2) feature level - is the real pair's importance higher than that of the decoy in the same position.
# Decoys: 6 per real pair - 2 receptor-swapped (real ligand + a receptor expressed in the receiver type and not paired with that ligand in the database),
#   2 ligand-swapped (a ligand expressed in the sender type and not paired with that receptor in the database + real receptor), 2 expression-matched
#   non-ligand-receptor gene pairs (ligand side matched on detection rate and mean expression in sending spots, receptor side in receiving spots,
#   drawn at random from the 40 closest candidates; candidates exclude database ligands/receptors, TFs and targets of that receiver type's network,
#   and mitochondrial and ribosomal genes). Decoys are not repeated within a type pair. Without specificity the real pair ranks first among
#   'itself + 6 decoys' with probability 1/7.
# Receiver types: all 7 (the tutorial text demonstrates Macrophage; the authors note that all types take about 2 hours).
# Input: DATA_DIR/external/stmlnet_demo/ex_inputs.rda; the three stMLnet source files under DATA_DIR/reference/priors/
#   and ex_databases (all downloaded and verified by scripts 06 and 11).
# Output: DATA_DIR/derived/12_demo_audit.rds; DATA_DIR/derived/12_demo_work/ (intermediate files of the authors' functions and
#   per-type-pair caches); result tables under PROJ_DIR/results/12_demo_audit/; log.
# Environment: Windows + RStudio. Run the whole script with the Source button. Run time about 4-6 hours (6 worker processes; longer with fewer cores);
#   a rerun after interruption skips completed 'type pair x set' combinations.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "12_demo_audit")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
PRIOR_DIR <- file.path(DATA_DIR, "reference", "priors")
WORK_DIR <- file.path(DERIVED_DIR, "12_demo_work")
PAIR_DIR <- file.path(WORK_DIR, "pairs")

FILES <- list(
  demo       = list(path = file.path(DATA_DIR, "external", "stmlnet_demo", "ex_inputs.rda"),
                    md5 = "c6244cbba23407b8fd3c897fc72479ac"),
  databases  = list(path = file.path(PRIOR_DIR, "stMLnet_ex_databases.rda"),
                    md5 = "e20d6e92951f18dea1aeedd3272a5502"),
  network    = list(path = file.path(PRIOR_DIR, "stMLnet_create_multilayer_network.R"),
                    md5 = "a6d75b8c794087afc4d706b9f8618236"),
  activity   = list(path = file.path(PRIOR_DIR, "stMLnet_calculate_signal_activity.R"),
                    md5 = "d427514e3bab5a715d0bd41bea9c14ac"),
  importance = list(path = file.path(PRIOR_DIR, "stMLnet_calculate_signal_importance.R"),
                    md5 = "07539fc3c7f6952d4ba740e0a172c597"))

N_EACH     <- 2           # decoys per type (2 each of receptor-swapped, ligand-swapped and expression-matched)
N_NEAREST  <- 40
SEED       <- 20260914
QUAN_CUT   <- 0.98        # same as runMLnet with Databases = NULL
RF_ARGS    <- list(AutoPara = TRUE, NTrees = 500, NTrys = 10, TreeMethod = "variance", NodeSize = 5, NPert = 10)
N_CORES    <- max(1L, min(6L, parallel::detectCores() - 2L))   # number of type pairs run concurrently (the tutorial uses 6 cores)

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, OUT_DIR, DERIVED_DIR, WORK_DIR, PAIR_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "12_demo_audit_%Y%m%d_%H%M%S.log"))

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

# the authors' functions print a great deal of progress information line by line; it goes to a separate file so the main log stays readable
quiet_author <- function(expr, tag) {
  f <- file.path(WORK_DIR, paste0("author_output_", tag, ".txt"))
  zz <- file(f, open = "wt", encoding = "UTF-8")
  n0 <- sink.number()
  sink(zz)
  on.exit({
    if (sink.number() > n0) sink()
    close(zz)
  })
  force(expr)
}

log_msg("日志文件：", LOG_FILE)
log_msg("R 版本：", R.version.string)
log_msg("随机森林并行核数：", N_CORES)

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
PKGS <- c("Matrix", "dplyr", "tibble", "stringr", "ranger", "caret", "e1071", "foreach", "snow", "doSNOW", "doParallel")
miss <- PKGS[!vapply(PKGS, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) {
  log_msg("安装：", paste(miss, collapse = ", "))
  install_quietly(miss)
}
still <- PKGS[!vapply(PKGS, requireNamespace, logical(1), quietly = TRUE)]
if (length(still)) {
  stop("以下包安装失败，请把日志发回：", paste(still, collapse = ", "))
}
for (p in PKGS) {
  log_msg("  ", p, " ", as.character(packageVersion(p)))
}
suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(caret)
  library(parallel)   # same as the tutorial; stopCluster in the authors' parallel code comes from here
  library(foreach)    # %dopar% in the authors' parallel code comes from here (provided by stMLnet's dependencies when installed as an R package)
})

# =============================================================================
# Part 1: verify files, load the authors' code and data
# =============================================================================
log_msg("==== 第一部分：文件与作者代码 ====")
for (nm in names(FILES)) {
  f <- FILES[[nm]]
  if (!file.exists(f$path)) {
    stop("找不到 ", f$path, "（需先运行 06 与 11 号脚本）")
  }
  check(unname(tools::md5sum(f$path)) == f$md5, paste0(basename(f$path), " 的 MD5 为 ", f$md5))
}
# the three source files are loaded into one environment: in parallel runs the random-forest function is sent to workers together with its helpers
stml <- new.env(parent = globalenv())
for (nm in c("network", "activity", "importance")) {
  sys.source(FILES[[nm]]$path, envir = stml)
}
need_fun <- c("runMLnet", "getSiganlLinks", "getCPSiganlActivity", "getSiganlActivity", "getSiganlImport",
              "runRFModel", "mergeVarsImport", "getPartImport")
check(all(vapply(need_fun, function(f) is.function(stml[[f]]), logical(1))), "作者函数全部载入")

env <- new.env()
load(FILES$demo$path, envir = env)
x <- env$ex_inputs
load(FILES$databases$path, envir = env)
db0 <- env$ex_databases
exprMat <- x$exprMat
annoMat <- as.data.frame(x$annoMat)
annoMat$Cluster <- as.character(annoMat$Cluster)
check(identical(annoMat$Barcode, colnames(exprMat)), "annoMat 与 exprMat 的斑点顺序一致")
check(nrow(x$locaMat) == ncol(exprMat), "locaMat 与 exprMat 的斑点数一致")
clusters <- unique(annoMat$Cluster)
log_msg("示范数据：", nrow(exprMat), " 个基因 x ", ncol(exprMat), " 个斑点，", length(clusters), " 类：",
        paste(names(table(annoMat$Cluster)), table(annoMat$Cluster), sep = " ", collapse = "，"))

# database: processed exactly as in runMLnet with Databases = NULL
DB <- db0
DB$RecTF.DB <- DB$RecTF.DB %>% .[.$score > quantile(.$score, QUAN_CUT), ] %>% dplyr::distinct(source, target)
DB$LigRec.DB <- DB$LigRec.DB %>% dplyr::distinct(source, target) %>% dplyr::filter(target %in% DB$RecTF.DB$source)
DB$TFTG.DB <- DB$TFTG.DB %>% dplyr::distinct(source, target) %>% dplyr::filter(source %in% DB$RecTF.DB$target)
log_msg("数据库（按作者默认处理后）：配体-受体 ", nrow(DB$LigRec.DB), "，受体-TF ", nrow(DB$RecTF.DB),
        "，TF-靶基因 ", nrow(DB$TFTG.DB))

DistMat <- as.matrix(dist(x$locaMat))
colnames(DistMat) <- colnames(exprMat)
rownames(DistMat) <- colnames(exprMat)

# =============================================================================
# Part 2: build multilayer networks with the authors' pipeline
# =============================================================================
log_msg("==== 第二部分：多层网络（runMLnet） ====")
res_ml <- quiet_author(stml$runMLnet(ExprMat = exprMat, AnnoMat = annoMat, LigClus = NULL, RecClus = clusters,
                                     Normalize = FALSE, OutputDir = WORK_DIR, Databases = DB,
                                     TGList = x$tgs_of_inter, LigList = x$ligs_of_inter, RecList = x$recs_of_inter),
                       "runMLnet")
mulnet <- list()
for (rc in names(res_ml$mlnets)) {
  for (cp in names(res_ml$mlnets[[rc]])) {
    if (nrow(res_ml$mlnets[[rc]][[cp]]$LigRec) != 0) mulnet[[cp]] <- res_ml$mlnets[[rc]][[cp]]
  }
}
log_msg("有配体-受体边的类型对：", length(mulnet), " 对")

# =============================================================================
# Part 3: decoys
# =============================================================================
log_msg("==== 第三部分：诱饵 ====")
lr_db_full <- paste(db0$LigRec.DB$source, db0$LigRec.DB$target)
lr_genes <- unique(c(db0$LigRec.DB$source, db0$LigRec.DB$target))
genes <- rownames(exprMat)
pool_all <- setdiff(genes, lr_genes)
pool_all <- pool_all[!grepl("^MT-|^RP[SL][0-9]|_", pool_all)]
log_msg("表达匹配诱饵的基因池（非配体-受体基因，排除线粒体、核糖体与名称含下划线的基因）：", length(pool_all), " 个")

bars <- split(annoMat$Barcode, annoMat$Cluster)
det <- sapply(bars, function(b) rowMeans(exprMat[, b, drop = FALSE] > 0))
avg <- sapply(bars, function(b) rowMeans(exprMat[, b, drop = FALSE]))
nearest <- function(cands, g, k) {
  d_ <- abs(log(det[cands, k] + 1e-4) - log(det[g, k] + 1e-4)) + abs(log(avg[cands, k] + 1e-4) - log(avg[g, k] + 1e-4))
  cands[order(d_)][seq_len(min(N_NEAREST, length(cands)))]
}
set.seed(SEED)
links_of <- function(cp) {
  lp <- stml$getSiganlLinks(mulnet[[cp]])
  lp[lengths(lp) > 1]                       # same filtering as getSiganlActivity
}
plan <- list()
for (cp in names(mulnet)) {
  k <- sub("-.*", "", cp)
  r <- sub(".*-", "", cp)
  lp <- links_of(cp)
  if (!length(lp)) next
  real <- unique(unlist(lp))
  rc_nets <- mulnet[grep(paste0("-", r, "$"), names(mulnet))]
  tf_r <- unique(unlist(lapply(rc_nets, function(n) n$RecTF$target)))
  tg_r <- unique(unlist(lapply(rc_nets, function(n) n$TFTar$target)))
  pool <- setdiff(pool_all, c(tf_r, tg_r))
  recs_r <- intersect(x$recs_of_inter[[r]], genes)
  ligs_k <- intersect(x$ligs_of_inter[[k]], genes)
  used <- real
  rows <- list()
  for (lr in real) {
    L <- sub("_.*", "", lr)
    R <- sub(".*_", "", lr)
    pick <- function(cand_pairs, n) {
      cand_pairs <- setdiff(cand_pairs, used)
      if (length(cand_pairs) <= n) cand_pairs else sample(cand_pairs, n)
    }
    rs <- recs_r[!paste(L, recs_r) %in% lr_db_full & recs_r != R]
    d_r <- pick(paste(L, rs, sep = "_"), N_EACH)
    used <- c(used, d_r)
    ls_ <- ligs_k[!paste(ligs_k, R) %in% lr_db_full & ligs_k != L]
    d_l <- pick(paste(ls_, R, sep = "_"), N_EACH)
    used <- c(used, d_l)
    n_m <- 3 * N_EACH - length(d_r) - length(d_l)  # fill in with matched gene pairs when receptor/ligand-swapped decoys run short
    cl_ <- nearest(pool, L, k)
    cr_ <- nearest(pool, R, r)
    d_m <- c()
    tries <- 0
    while (length(d_m) < n_m && tries < 1000) {
      tries <- tries + 1
      cand <- paste(sample(cl_, 1), sample(cr_, 1), sep = "_")
      if (!cand %in% c(used, d_m) && sub("_.*", "", cand) != sub(".*_", "", cand)) d_m <- c(d_m, cand)
    }
    used <- c(used, d_m)
    rows[[lr]] <- data.frame(LRpair = c(lr, d_r, d_l, d_m), real = lr,
                             type = c("real", rep("swap_receptor", length(d_r)), rep("swap_ligand", length(d_l)),
                                      rep("matched", length(d_m))), set = 0:(length(c(d_r, d_l, d_m))),
                             stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, rows)
  tab$sender <- k
  tab$receiver <- r
  plan[[cp]] <- list(links = lp, table = tab)
}
dtab <- do.call(rbind, lapply(plan, `[[`, "table"))
rownames(dtab) <- NULL
dd_ <- dtab[dtab$type != "real", ]
n_dec <- table(paste(dd_$sender, dd_$receiver, dd_$real), factor(dd_$type, levels = c("swap_receptor", "swap_ligand", "matched")))
log_msg("真实配对 ", sum(dtab$type == "real"), " 条（", length(plan), " 个类型对）；诱饵 ", sum(dtab$type != "real"), " 个")
log_msg("  每条真实配对的诱饵数：换受体 中位数 ", median(n_dec[, "swap_receptor"]), "，换配体 中位数 ",
        median(n_dec[, "swap_ligand"]), "，匹配 中位数 ", median(n_dec[, "matched"]))
check(all(rowSums(n_dec) == 3 * N_EACH), paste0("每条真实配对恰有 ", 3 * N_EACH, " 个诱饵"))
check(!any(duplicated(paste(dtab$sender, dtab$receiver, dtab$LRpair))), "同一类型对内特征名不重复")
check(!any(paste(sub("_.*", "", dtab$LRpair[dtab$type != "real"]), sub(".*_", "", dtab$LRpair[dtab$type != "real"])) %in%
             lr_db_full), "诱饵均不是数据库中的配体-受体对")
check(all(c(sub("_.*", "", dtab$LRpair), sub(".*_", "", dtab$LRpair)) %in% genes), "诱饵基因都在表达矩阵中")

# =============================================================================
# Part 4: the authors' activity calculation and random forests (replacement design)
# 7 sets per type pair: set 0 is the authors' original pipeline (real pairs); set j replaces every real pair by its j-th decoy.
# Real pairs and decoys are never put in the same forest: receptor/ligand-swapped decoys share a ligand or receptor with the real pair and their activities are highly correlated;
# permutation importance would be split among correlated features (Strobl et al. 2008), biasing the comparison towards the decoys.
# =============================================================================
log_msg("==== 第四部分：活性与随机森林（作者函数，替换设计）====")
N_SET <- 3 * N_EACH
SETTINGS <- paste0("design=replacement;each=", N_EACH, ";nearest=", N_NEAREST, ";seed=", SEED, ";",
                   paste(names(RF_ARGS), unlist(RF_ARGS), sep = "=", collapse = ";"))
ACT_DIR <- file.path(WORK_DIR, "activity")
if (!dir.exists(ACT_DIR)) dir.create(ACT_DIR, recursive = TRUE)
if (!dir.exists(ACT_DIR)) stop("目录创建失败：", ACT_DIR)
unit_file <- function(cp, st) file.path(PAIR_DIR, paste0("12_", cp, "_set", st, ".rds"))
act_file <- function(cp, st) file.path(ACT_DIR, paste0("12_act_", cp, "_set", st, ".rds"))

# (a) activity: computed in the main process with the authors' getCPSiganlActivity. Set 0 is the authors' original pipeline;
#     the pair table of set j corresponds one to one to set 0 (same target, same position), with only the ligand-receptor names replaced by decoys.
for (cp in names(plan)) {
  k <- sub("-.*", "", cp)
  r <- sub(".*-", "", cp)
  lp <- plan[[cp]]$links
  tab <- plan[[cp]]$table
  for (st in 0:N_SET) {
    lp_s <- lapply(lp, function(v) {
      sub_ <- tab[tab$set == st, ]
      out <- sub_$LRpair[match(v, sub_$real)]
      out[!is.na(out)]
    })
    lp_s <- lp_s[lengths(lp_s) > 1]
    act <- quiet_author(stml$getCPSiganlActivity(exprMat, DistMat, annoMat, lp_s, names(lp_s), r, k),
                        paste0("act_", cp, "_set", st))
    saveRDS(list(act = act, table = tab[tab$set == st, ], cp = cp, set = st), act_file(cp, st))
  }
}
log_msg("活性计算完成：", length(plan), " 个类型对 × ", N_SET + 1, " 组")

# (b) random forests: line-for-line identical to the serial branch (NCores = 1) of the authors' getSiganlImport - runRFModel for each target,
#     then mergeVarsImport; the out-of-bag R² of each model (computed but not returned by the authors' function) is saved as well.
#     the parallel branch of the authors' code requires stMLnet to be installed as an R package and cannot be used when the source files are loaded,
#     so parallelism is at the 'type pair x set' level; the authors fix set.seed(2021) inside each model, so results do not depend on how runs are parallelised.
units <- expand.grid(cp = names(plan), set = 0:N_SET, stringsAsFactors = FALSE)
done <- vapply(seq_len(nrow(units)), function(i) {
  f <- unit_file(units$cp[i], units$set[i])
  file.exists(f) && identical(readRDS(f)$settings, SETTINGS)
}, logical(1))
pending <- units[!done, ]
log_msg("运算单元（类型对 × 组）共 ", nrow(units), " 个，已完成 ", sum(done), " 个，待运行 ", nrow(pending), " 个")
size <- vapply(seq_len(nrow(pending)), function(i) sum(lengths(plan[[pending$cp[i]]]$links)), numeric(1))
pending <- pending[order(-size), ]

run_unit <- function(cp, st) {
  t0 <- Sys.time()
  warn <- character(0)
  res <- tryCatch(withCallingHandlers({
    inp <- readRDS(act_file(cp, st))
    LRTG_allscore <- inp$act
    n.TG <- length(LRTG_allscore$LRs_score)
    zz <- file(file.path(WORK_DIR, paste0("author_output_rf_", cp, "_set", st, ".txt")), open = "wt", encoding = "UTF-8")
    sink(zz)
    fail <- character(0)
    rfModelList <- lapply(1:n.TG, function(i) {
      trainx <- LRTG_allscore$LRs_score[[i]]
      trainy <- LRTG_allscore$TGs_expr[[i]]
      tryCatch(stml_w$runRFModel(trainx = trainx, trainy = trainy, auto_para = RF_ARGS$AutoPara,
                                 n.trees = RF_ARGS$NTrees, n.trys = RF_ARGS$NTrys, tree.method = RF_ARGS$TreeMethod,
                                 node.size = RF_ARGS$NodeSize, nPert = RF_ARGS$NPert),
               error = function(e) {
                 fail <<- c(fail, paste0(names(LRTG_allscore$LRs_score)[i], "：", conditionMessage(e)))
                 NULL
               })
    })
    names(rfModelList) <- names(LRTG_allscore$LRs_score)
    rfModelList <- rfModelList[!vapply(rfModelList, is.null, logical(1))]
    imp <- tryCatch(stml_w$mergeVarsImport(rfModelList = rfModelList, label = paste0(cp, "_set", st), OutputDir = WORK_DIR),
                    finally = {
                      sink()
                      close(zz)
                    })
    r2 <- data.frame(Target = names(rfModelList),
                     r2_oob = vapply(rfModelList, function(m) m$model$r.squared, numeric(1)),
                     n_feat = vapply(rfModelList, function(m) nrow(m$df_IM), numeric(1)))
    im <- imp$df_im
    if (is.null(im) || !nrow(im)) {
      out <- data.frame()
    } else {
      out <- merge(im, inp$table, by = "LRpair")
      if (nrow(out) != nrow(im)) stop("重要性表中有 ", nrow(im) - nrow(out), " 个特征无法对应到诱饵表")
      out <- merge(out, r2, by = "Target")
    }
    saveRDS(list(res = out, r2 = r2, fail = fail, settings = SETTINGS), unit_file(cp, st))
    paste0(nrow(r2), " 个靶基因模型", if (length(fail)) paste0("；", length(fail), " 个靶基因的作者函数报错已跳过") else "")
  }, warning = function(w) {
    warn <<- c(warn, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) paste0("[错误] ", conditionMessage(e)))
  list(cp = cp, set = st, msg = res, warn = unique(warn),
       min = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))
}

if (nrow(pending)) {
  n_w <- min(N_CORES, nrow(pending))
  log_msg("启动 ", n_w, " 个子进程；每个子进程独立载入作者的随机森林源文件（MD5 已核验）")
  cl <- parallel::makeCluster(n_w)
  parallel::clusterExport(cl, c("WORK_DIR", "PAIR_DIR", "ACT_DIR", "SETTINGS", "RF_ARGS", "FILES", "act_file", "unit_file"),
                          envir = environment())
  parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages({
      library(dplyr)
      library(caret)
      library(foreach)
    })
    stml_w <- new.env(parent = globalenv())
    sys.source(FILES$importance$path, envir = stml_w)
    NULL
  })
  t_all <- Sys.time()
  out_l <- parallel::clusterMap(cl, run_unit, pending$cp, pending$set, .scheduling = "dynamic", SIMPLIFY = FALSE)
  try(parallel::stopCluster(cl), silent = TRUE)
  for (o in out_l) {
    log_msg("  ", o$cp, " 第 ", o$set, " 组：", o$msg, "，用时 ", o$min, " 分钟")
    for (w in o$warn) log_msg("    [子进程警告] ", w)
  }
  log_msg("随机森林部分总用时 ", round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), " 分钟")
  bad <- vapply(out_l, function(o) startsWith(o$msg, "[错误]"), logical(1))
  if (any(bad)) stop(sum(bad), " 个运算单元出错，见上方记录")
}

# =============================================================================
# Part 5: summary (read the same way as script 10)
# =============================================================================
log_msg("==== 第五部分：汇总 ====")
rl <- lapply(seq_len(nrow(units)), function(i) {
  u <- readRDS(unit_file(units$cp[i], units$set[i]))
  list(res = if (nrow(u$res)) cbind(u$res, cp = units$cp[i]) else NULL,
       r2 = if (nrow(u$r2)) cbind(u$r2, cp = units$cp[i], set = units$set[i]) else NULL, fail = u$fail)
})
all <- do.call(rbind, lapply(rl, `[[`, "res"))
r2 <- do.call(rbind, lapply(rl, `[[`, "r2"))
n_fail <- sum(lengths(lapply(rl, `[[`, "fail")))
check(nrow(all) > 0, "有可汇总的随机森林结果")
log_msg("靶基因模型：", length(unique(paste(r2$cp, r2$Target[r2$set == 0]))), " 个（真实组）；作者函数报错而跳过的模型 ", n_fail, " 个")
all$edge <- paste(all$cp, all$real, sep = "|")
set_type <- c("real", rep("swap_receptor", N_EACH), rep("swap_ligand", N_EACH), rep("matched", N_EACH))
nominal <- mean(all$type[all$set > 0] == set_type[all$set[all$set > 0] + 1])
log_msg("诱饵组中诱饵类型与该组名义类型一致的比例 ", round(nominal, 3), "（换受体/换配体候选不足时以匹配基因对补足）")
lab <- c(swap_receptor = "换受体", swap_ligand = "换配体", matched = "表达匹配")

# (1) model level: for the same target, out-of-bag R² of the real set and each decoy set
r2w <- reshape(r2[, c("cp", "Target", "set", "r2_oob")], idvar = c("cp", "Target"), timevar = "set", direction = "wide")
r2w <- r2w[!is.na(r2w$r2_oob.0), ]
log_msg("模型层面（", nrow(r2w), " 个靶基因模型）：真实组袋外 R² 中位数 ", round(median(r2w$r2_oob.0), 3))
r2_tab <- list()
for (tp in names(lab)) {
  sc <- intersect(paste0("r2_oob.", which(set_type == tp) - 1), names(r2w))
  dec <- rowMeans(r2w[, sc, drop = FALSE], na.rm = TRUE)
  d <- r2w$r2_oob.0 - dec
  ok <- is.finite(d)
  cpm <- tapply(d[ok], r2w$cp[ok], median)
  st <- binom.test(sum(cpm > 0), max(1, sum(cpm != 0)))
  r2_tab[[tp]] <- data.frame(type = tp, n_models = sum(ok), r2_decoy_median = median(dec[ok]),
                             frac_real_higher = mean(d[ok] > 0), delta_median = median(d[ok]),
                             n_cp = length(cpm), cp_real_higher = sum(cpm > 0), sign_p = st$p.value)
  log_msg("  对", lab[tp], "诱饵组：诱饵组 R² 中位数 ", round(median(dec[ok]), 3), "；真实组更高的模型占 ",
          round(mean(d[ok] > 0), 3), "；ΔR² 中位数 ", signif(median(d[ok]), 3), "；类型对层面真实组更高 ",
          sum(cpm > 0), " / ", length(cpm), "，符号检验 p = ", signif(st$p.value, 3))
}
r2_tab <- do.call(rbind, r2_tab)

# (2) feature level: each real pair's mean im_norm across targets versus the mean im_norm of the decoy in the same position
e_ <- aggregate(im_norm ~ edge + set + type, data = all, FUN = mean)
er <- do.call(rbind, lapply(split(e_, e_$edge), function(d) {
  if (!any(d$set == 0) || nrow(d) < 2) return(NULL)
  rv <- d$im_norm[d$set == 0]
  w <- function(tp) if (any(d$type == tp)) mean(rv > d$im_norm[d$type == tp]) else NA_real_
  data.frame(edge = d$edge[1], real = rv, n_decoy = sum(d$set != 0), rank = 1 + sum(d$im_norm[d$set != 0] >= rv),
             win_swap_receptor = w("swap_receptor"), win_swap_ligand = w("swap_ligand"), win_matched = w("matched"))
}))
er <- er[order(er$rank, -er$real), ]
bt_e <- binom.test(sum(er$rank == 1), nrow(er), mean(1 / (er$n_decoy + 1)))
log_msg("特征层面：真实配对的平均重要性在自身与诱饵中排第一的 ", sum(er$rank == 1), " / ", nrow(er),
        " 条（无特异性时期望约 ", round(sum(1 / (er$n_decoy + 1)), 1), " 条；二项检验 p = ", signif(bt_e$p.value, 3), "）")
for (tp in names(lab)) {
  w <- er[[paste0("win_", tp)]]
  w <- w[!is.na(w)]
  if (!length(w)) next
  st <- binom.test(sum(w > 0.5), max(1, sum(w != 0.5)))
  log_msg("  真实配对胜过", lab[tp], "诱饵的平均比例 ", round(mean(w), 3), "（0.5 为无差别）；多数胜出的配对 ",
          sum(w > 0.5), " / ", sum(w != 0.5), "，符号检验 p = ", signif(st$p.value, 3))
}
write.csv(r2_tab, file.path(OUT_DIR, "12_model_r2_by_decoy_type.csv"), row.names = FALSE)
write.csv(r2w, file.path(OUT_DIR, "12_model_r2_per_target.csv"), row.names = FALSE)
write.csv(er, file.path(OUT_DIR, "12_rank_per_edge.csv"), row.names = FALSE)
write.csv(dtab, file.path(OUT_DIR, "12_decoy_table.csv"), row.names = FALSE)
saveRDS(list(all = all, r2 = r2, r2_wide = r2w, r2_by_type = r2_tab, rank_edge = er, decoys = dtab, binom_edge = bt_e,
             settings = SETTINGS), file.path(DERIVED_DIR, "12_demo_audit.rds"))
log_msg("结果已保存：", file.path(DERIVED_DIR, "12_demo_audit.rds"))
log_msg("12 号脚本完成")
log_close()
