# =============================================================================
# 29b_forest_sensitivity.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: two sensitivity checks of the replacement audit (scripts 10 and 12, Fig. 3), computed from their saved forests. No forest is refitted.
#   (1) Number of features: constant features are dropped forest by forest, so a replacement forest can have fewer features than the real one.
#       The comparison is repeated on the targets whose seven forests were all fitted and have the same number of features.
#   (2) Response used as predictor: in a few forests the target gene is itself the ligand or receptor of one of the features. The comparison is
#       repeated without these targets.
#   (3) Tutorial decoys against CellChatDB v2: script 12 required decoys to be absent from the ligand-receptor list distributed with stMLnet;
#       pairs of the tutorial table (real or decoy) that are listed in CellChatDB v2 are written out for Table S5.
# Unit: median R2 difference per cell-type pair, two-sided sign test, as in scripts 10 and 12.
# Input: DATA_DIR/derived/10_stmlnet_audit.rds, 12_demo_audit.rds, 06_priors.rds; results/12_demo_audit/12_decoy_table.csv.
# Output: results/29_call_level/29b_forest_sensitivity.csv, 29b_forest_inventory.csv; results/12_demo_audit/12_pairs_in_CellChatDB.csv; log.
# Environment: base R (R 4.2 or later). Run the whole script with the Source button; a few seconds.
# =============================================================================
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
OUT_DIR  <- file.path(PROJ_DIR, "results", "29_call_level")
LOG_DIR  <- file.path(PROJ_DIR, "logs")
for (d in c(OUT_DIR, LOG_DIR)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "29b_forest_sensitivity_%Y%m%d_%H%M%S.log"))
LOG_CON <- file(LOG_FILE, open = "a", encoding = "UTF-8")
log_msg <- function(...) {
  txt <- paste0(format(Sys.time(), "[%H:%M:%S] "), paste0(..., collapse = ""), "\n")
  cat(txt)
  cat(txt, file = LOG_CON)
  flush(LOG_CON)
}
check <- function(cond, what) {
  if (!isTRUE(cond)) {
    log_msg("Check FAILED: ", what)
    close(LOG_CON)
    stop("Check failed: ", what)
  }
  log_msg("Check passed: ", what)
}
log_msg("Log file: ", LOG_FILE)
log_msg("R version: ", R.version.string)
SETS <- list(swap_receptor = 1:2, swap_ligand = 3:4, matched = 5:6)
one <- function(file, dataset, n_expected) {
  a <- readRDS(file.path(DATA_DIR, "derived", file))
  al <- a$all
  if ("Ligand" %in% names(al)) { al$lig <- al$Ligand; al$rec <- al$Receptor }
  w <- a$r2_wide
  key <- paste(w$cp, w$Target)
  r2 <- as.matrix(w[, paste0("r2_oob.", 0:6)])
  nf <- unique(al[, c("cp", "Target", "set", "n_feat")])
  cnt <- tapply(nf$n_feat, list(paste(nf$cp, nf$Target), nf$set), function(v) v[1])[key, ]
  complete <- rowSums(is.na(cnt)) == 0
  equal <- complete & apply(cnt, 1, function(v) length(unique(v)) == 1)
  own <- unique(paste(al$cp, al$Target)[al$lig == al$Target | al$rec == al$Target])
  free <- !key %in% own
  check(nrow(w) == n_expected, paste0(dataset, ": ", n_expected, " targets"))
  inv <- data.frame(dataset = dataset, n_targets = nrow(w), n_distinct_target_genes = length(unique(w$Target)), n_forests_planned = 7 * nrow(w), n_forests_fitted = sum(!is.na(r2)),
                    n_targets_all_seven = sum(complete), n_targets_equal_features = sum(equal), n_forests_fewer_than_10_features = sum(cnt < 10, na.rm = TRUE),
                    n_targets_that_are_also_predictors = sum(!free))
  log_msg(paste(names(inv), unlist(inv), sep = " = ", collapse = "; "))
  if (any(!complete)) log_msg("  incomplete: ", paste(key[!complete], collapse = "; "))
  res <- do.call(rbind, lapply(list(`all targets` = rep(TRUE, nrow(w)), `equal number of features in all seven forests` = equal, `target not among the predictors` = free), function(k) {
    do.call(rbind, lapply(names(SETS), function(tp) {
      d <- r2[, 1] - rowMeans(r2[, SETS[[tp]] + 1], na.rm = TRUE)
      ok <- k & is.finite(d)
      m <- tapply(d[ok], w$cp[ok], median)
      data.frame(dataset = dataset, decoy_type = tp, n_targets = sum(ok), delta_r2_median = median(d[ok]), frac_targets_real_higher = mean(d[ok] > 0),
                 n_cell_type_pairs = length(m), pairs_real_higher = sum(m > 0), sign_test_p = binom.test(sum(m > 0), sum(m != 0))$p.value)
    }))
  }))
  res$targets <- sub("\\.[0-9]+$", "", rownames(res))
  rownames(res) <- NULL
  for (i in seq_len(nrow(res))) log_msg("  ", dataset, ", ", res$targets[i], ", ", res$decoy_type[i], ": real forest better in ", res$pairs_real_higher[i], " of ",
                                        res$n_cell_type_pairs[i], " cell-type pairs (p = ", signif(res$sign_test_p[i], 3), "; ", res$n_targets[i], " targets)")
  list(res = res, inv = inv)
}
ad <- one("10_stmlnet_audit.rds", "AD cortex (Visium)", 1288L)
tu <- one("12_demo_audit.rds", "stMLnet tutorial data (Visium)", 282L)
check(identical(as.integer(ad$res$pairs_real_higher[1:3]), c(14L, 18L, 10L)) && identical(as.integer(tu$res$pairs_real_higher[1:3]), c(7L, 7L, 11L)), "all targets: counts of scripts 10 and 12 reproduced")
write.csv(rbind(ad$res, tu$res), file.path(OUT_DIR, "29b_forest_sensitivity.csv"), row.names = FALSE)
write.csv(rbind(ad$inv, tu$inv), file.path(OUT_DIR, "29b_forest_inventory.csv"), row.names = FALSE)
lr <- readRDS(file.path(DATA_DIR, "derived", "06_priors.rds"))$LigRec.DB
dm <- read.csv(file.path(PROJ_DIR, "results", "12_demo_audit", "12_decoy_table.csv"), stringsAsFactors = FALSE)
pcol <- names(dm)[1]
hit <- dm[dm[[pcol]] %in% paste(lr$source, lr$target, sep = "_"), ]
log_msg("Tutorial pairs listed in CellChatDB v2: real ", sum(hit$type == "real"), " of ", sum(dm$type == "real"), "; decoys: ", paste(hit[[pcol]][hit$type != "real"], collapse = ", "))
write.csv(data.frame(pair = unique(hit[[pcol]])), file.path(PROJ_DIR, "results", "12_demo_audit", "12_pairs_in_CellChatDB.csv"), row.names = FALSE)
log_msg("Done.")
close(LOG_CON)
