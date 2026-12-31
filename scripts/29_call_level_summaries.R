# =============================================================================
# 29_call_level_summaries.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: summaries of the decoy audits at the level at which users read the output, computed from the result tables of scripts 09c, 17, 19,
#   23, 26 and 28. No method is rerun.
#   (1) Significance calls of CellChat v2 and COMMOT, real pair against all its decoys and against each decoy type, with edges and with
#       cell-type pairs as units. Edges share genes and sections, so the cell-type pair is the unit of inference, as in the stMLnet replacement
#       audit; edge counts are descriptive. Rates of real pairs are given for the edges that have decoys of the stated type (matched rates), so
#       that real pairs and decoys are compared on the same edges. The difference in call rate is given with 95% bootstrap intervals that
#       resample edges or whole cell-type pairs, and by donor (one section per donor): the donors share one fixed panel of pairs, so donor
#       counts show consistency across donors and not replication across pairs.
#   (2) The top of each method's ranking: within each section, the share of documented (real) pairs among the k highest-scoring tests
#       (k = 10, 20, 50), against the share of real pairs among all tests of that section (1 in 7), and which pair types fill the top.
#       Reference distribution: label exchange within edges. For every edge one of its seven candidates is designated 'real' at random, the
#       same one in every section, with the ranking held fixed; the exact distribution of the number of 'real' entries in the top k follows by
#       convolution over edges. It respects the reuse of the same pairs in every section, which a test over sections does not.
#   (3) Decoy-calibrated inference with a floor on Visium detection: the filter of script 09c applied to the edges whose
#       ligand and receptor are both detected in at least 1%, 2% or 5% of spots.
#   (4) Gene diversity of the feature sets compared with the composition baseline (real pairs, first ligand-swapped decoys, first matched decoys).
# Input: PROJ_DIR/results/ (09_decoy_knockoff, 17_cellchat, 19_supp_figures, 23_commot, 28_tutorial_ccc).
# Output: result tables under PROJ_DIR/results/29_call_level/; log.
# Environment: base R (R 4.2 or later). Run the whole script with the Source button; a few seconds.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
RES_DIR  <- file.path(PROJ_DIR, "results")
OUT_DIR  <- file.path(RES_DIR, "29_call_level")
LOG_DIR  <- file.path(PROJ_DIR, "logs")
TOP_K    <- c(10, 20, 50)
FLOORS   <- c(0.01, 0.02, 0.05)
K_DECOY  <- 40      # decoys per edge in the decoy-calibrated inference (script 09)
Q_FDR    <- 0.1     # target FDR (script 09)
N_BOOT   <- 10000   # bootstrap resamples
SEED     <- 20260914
UNITS    <- c(all = "All 37 sections", Control = "Control", earlyAD = "Early AD", AD = "Late-stage AD", AD_DS = "DSAD")

for (d in c(OUT_DIR, LOG_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("Could not create directory; check that the path is writable: ", d)
  }
}
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "29_call_level_summaries_%Y%m%d_%H%M%S.log"))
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
rd <- function(...) {
  f <- file.path(RES_DIR, ...)
  if (!file.exists(f)) {
    close(LOG_CON)
    stop("Input not found: ", f, " (run the script that writes it first)")
  }
  read.csv(f, stringsAsFactors = FALSE)
}
log_msg("Log file: ", LOG_FILE)
log_msg("R version: ", R.version.string)

# ---- Inputs: one table per method and dataset, with columns section, edge, sender, receiver, dtype, score, sig --
std <- function(d, sec_col, score_col, method, dataset) {
  data.frame(method = method, dataset = dataset, section = d[[sec_col]], edge = d$edge, sender = d$sender, receiver = d$receiver,
             set = d$set, dtype = d$dtype, score = d[[score_col]], sig = as.logical(d$sig), stringsAsFactors = FALSE)
}
NET <- list(
  std(rd("17_cellchat", "17_cellchat_per_section_pair.csv"), "sample", "prob", "CellChat v2", "AD cortex"),
  std(rd("23_commot", "23_commot_per_section_pair.csv"), "section", "score", "COMMOT", "AD cortex"),
  std(rd("28_tutorial_ccc", "28_cellchat_per_section_pair.csv"), "sample", "prob", "CellChat v2", "Breast cancer tutorial"),
  std(rd("28_tutorial_ccc", "28_commot_per_section_pair.csv"), "section", "score", "COMMOT", "Breast cancer tutorial"))
for (x in NET) {
  check(all(table(x$section, x$edge) == 7), paste0(x$method[1], ", ", x$dataset[1], ": every edge has its real pair and six decoys in every section (",
                                                  length(unique(x$section)), " sections, ", length(unique(x$edge)), " edges)"))
}

# =============================================================================
# (1) Significance calls, edges and cell-type pairs as units
# =============================================================================
log_msg("==== (1) Significance calls ====")
DEC_SETS <- c("all decoys", "swap_receptor", "swap_ligand", "matched", "homophilic")
# Call rates are fractions with small denominators, so a difference that is exactly zero can come out as about 1e-18 in floating point and be
# counted as a sign. Such differences are set to zero before signs are counted; real non-zero differences are far above the tolerance.
ZERO_TOL <- 1e-9
snap0 <- function(v) {
  v[abs(v) < ZERO_TOL] <- 0
  v
}
edge_diff <- function(x, decoys) {
  y <- if (decoys == "all decoys") x else x[x$dtype %in% c("real", decoys) & x$edge %in% x$edge[x$dtype == decoys], ]
  if (nrow(y) == 0) return(NULL)
  pe <- aggregate(sig ~ edge + sender + receiver + I(dtype == "real"), y, mean)
  names(pe)[4] <- "is_real"
  w <- reshape(pe, idvar = c("edge", "sender", "receiver"), timevar = "is_real", direction = "wide")
  w$diff <- snap0(w$sig.TRUE - w$sig.FALSE)
  w$cp <- paste(w$sender, w$receiver, sep = "-")
  w
}
call_tests <- do.call(rbind, lapply(NET, function(x) {
  rates <- tapply(x$sig, x$dtype, mean)
  do.call(rbind, lapply(DEC_SETS, function(ds) {
    w <- edge_diff(x, ds)
    if (is.null(w)) return(NULL)
    e_pos <- sum(w$diff > 0); e_neg <- sum(w$diff < 0)
    # matched comparison on the edges that have decoys of this type
    y <- x[x$edge %in% w$edge & (x$dtype == "real" | (if (ds == "all decoys") x$dtype != "real" else x$dtype == ds)), ]
    rs_ <- tapply(y$sig[y$dtype == "real"], y$section[y$dtype == "real"], mean)
    ds_ <- tapply(y$sig[y$dtype != "real"], y$section[y$dtype != "real"], mean)
    dn <- snap0(rs_ - ds_[names(rs_)])
    set.seed(SEED)
    b_edge <- replicate(N_BOOT, mean(sample(w$diff, replace = TRUE)))
    cs <- tapply(w$diff, w$cp, sum); cn <- tapply(w$diff, w$cp, length)
    b_cp <- replicate(N_BOOT, { i <- sample(length(cs), replace = TRUE); sum(cs[i]) / sum(cn[i]) })
    one <- length(rs_) == 1
    cpd <- snap0(tapply(w$diff, w$cp, mean))
    c_pos <- sum(cpd > 0); c_neg <- sum(cpd < 0)
    out <- data.frame(method = x$method[1], dataset = x$dataset[1], decoys = ds, n_sections = length(unique(x$section)), n_edges = nrow(w),
                      call_rate_real = unname(rates["real"]), call_rate_swap_ligand = unname(rates["swap_ligand"]),
                      call_rate_swap_receptor = unname(rates["swap_receptor"]), call_rate_matched = unname(rates["matched"]),
                      call_rate_homophilic = if ("homophilic" %in% names(rates)) unname(rates["homophilic"]) else NA_real_,
                      edges_real_more = e_pos, edges_real_fewer = e_neg, edges_tied = sum(w$diff == 0),
                      edge_sign_p = binom.test(e_pos, max(1, e_pos + e_neg))$p.value,
                      n_cell_type_pairs = length(cpd), cp_real_more = c_pos, cp_real_fewer = c_neg, cp_tied = sum(cpd == 0),
                      cp_sign_p = binom.test(c_pos, max(1, c_pos + c_neg))$p.value,
                      matched_rate_real = mean(y$sig[y$dtype == "real"]), matched_rate_decoy = mean(y$sig[y$dtype != "real"]), rate_difference = mean(w$diff),
                      diff_ci_edges_low = unname(quantile(b_edge, 0.025)), diff_ci_edges_high = unname(quantile(b_edge, 0.975)),
                      diff_ci_pairs_low = unname(quantile(b_cp, 0.025)), diff_ci_pairs_high = unname(quantile(b_cp, 0.975)),
                      donors_real_more = if (one) NA_integer_ else sum(dn > 0), donors_real_fewer = if (one) NA_integer_ else sum(dn < 0),
                      donors_tied = if (one) NA_integer_ else sum(dn == 0), stringsAsFactors = FALSE)
    log_msg(x$method[1], ", ", x$dataset[1], ", real against ", ds, ": edges real called more often ", e_pos, ", less often ", e_neg,
            " (p = ", signif(out$edge_sign_p, 3), "); cell-type pairs ", c_pos, " vs ", c_neg, ", tied ", out$cp_tied, " of ", length(cpd),
            " (p = ", signif(out$cp_sign_p, 3), "); matched rates ", round(100 * out$matched_rate_real, 2), "% vs ", round(100 * out$matched_rate_decoy, 2), "%, difference ",
            round(100 * out$rate_difference, 2), " points (95% interval over edges ", round(100 * out$diff_ci_edges_low, 2), " to ", round(100 * out$diff_ci_edges_high, 2),
            ", over cell-type pairs ", round(100 * out$diff_ci_pairs_low, 2), " to ", round(100 * out$diff_ci_pairs_high, 2), ")",
            if (!one) paste0("; donors ", out$donors_real_more, " vs ", out$donors_real_fewer, ", tied ", out$donors_tied) else "")
    out
  }))
}))
cp_diff <- do.call(rbind, lapply(NET, function(x) {
  do.call(rbind, lapply(DEC_SETS, function(ds) {
    w <- edge_diff(x, ds)
    if (is.null(w)) return(NULL)
    cpd <- snap0(tapply(w$diff, w$cp, mean))
    data.frame(method = x$method[1], dataset = x$dataset[1], decoys = ds, cell_type_pair = names(cpd), n_edges = as.integer(table(w$cp)[names(cpd)]),
               real_minus_decoy_call_rate = unname(cpd), stringsAsFactors = FALSE)
  }))
}))
ad <- call_tests[call_tests$dataset == "AD cortex" & call_tests$decoys == "all decoys", ]
check(identical(as.integer(ad$edges_real_more), c(61L, 65L)) && identical(as.integer(ad$edges_real_fewer), c(91L, 95L)),
      "AD cortex edge counts reproduce the published 61/91 (CellChat v2) and 65/95 (COMMOT)")
check(isTRUE(all.equal(round(ad$call_rate_real, 3), c(0.144, 0.050))), "AD cortex call rates of real pairs reproduce 14.4% and 5.0%")

# =============================================================================
# (2) Top of the ranking
# =============================================================================
log_msg("==== (2) Top-ranked tests ====")
topk_sec <- do.call(rbind, lapply(NET, function(x) {
  do.call(rbind, lapply(c("all tests", "significant tests"), function(scope) {
    y <- if (scope == "all tests") x else x[x$sig, ]
    y <- y[y$score > 0, ]
    do.call(rbind, lapply(split(y, y$section), function(s) {
      exp_share <- mean(x$dtype[x$section == s$section[1]] == "real")
      do.call(rbind, lapply(TOP_K, function(k) {
        if (nrow(s) < k) return(NULL)
        thr <- sort(s$score, decreasing = TRUE)[k]
        top <- s[s$score >= thr, ]                  # ties at the k-th score are all included
        data.frame(method = x$method[1], dataset = x$dataset[1], scope = scope, section = s$section[1], k = k, n_top = nrow(top),
                   n_real = sum(top$dtype == "real"), share_real = mean(top$dtype == "real"), expected_share = exp_share,
                   n_cell_type_pairs_top = length(unique(paste(top$sender, top$receiver))), stringsAsFactors = FALSE)
      }))
    }))
  }))
}))
topk <- aggregate(cbind(share_real, expected_share, n_top, n_real, n_cell_type_pairs_top) ~ method + dataset + scope + k, topk_sec, mean)
nsec <- aggregate(section ~ method + dataset + scope + k, topk_sec, length)
names(nsec)[5] <- "n_sections"
topk <- merge(topk, nsec)
topk$sections_below_expected <- NA_integer_
topk$sections_above_expected <- NA_integer_
topk$n_real_total <- NA_integer_
topk$n_real_expected <- NA_real_
topk$p_label_exchange <- NA_real_
label_exchange <- function(x, scope, k) {
  y <- if (scope == "all tests") x else x[x$sig, ]
  y <- y[y$score > 0, ]
  top <- do.call(rbind, lapply(split(y, y$section), function(s) if (nrow(s) < k) NULL else s[s$score >= sort(s$score, decreasing = TRUE)[k], ]))
  tab <- table(factor(top$edge), factor(top$set, levels = 0:6))
  obs <- sum(tab[, 1]); pr <- 1
  for (i in seq_len(nrow(tab))) {
    out <- numeric(length(pr) + max(tab[i, ]))
    for (j in tab[i, ]) out[seq_along(pr) + j] <- out[seq_along(pr) + j] + pr / 7
    pr <- out
  }
  lo <- sum(pr[seq_len(obs + 1)]); hi <- sum(pr[(obs + 1):length(pr)])
  list(obs = obs, exp = sum(tab) / 7, p = min(1, 2 * min(lo, hi)), n_edges = nrow(tab), n_tests = sum(tab > 0))
}
topk$n_distinct_tests <- NA_integer_
for (i in seq_len(nrow(topk))) {
  s <- topk_sec[topk_sec$method == topk$method[i] & topk_sec$dataset == topk$dataset[i] & topk_sec$scope == topk$scope[i] & topk_sec$k == topk$k[i], ]
  b <- sum(s$share_real < s$expected_share); a <- sum(s$share_real > s$expected_share)
  topk$sections_below_expected[i] <- b
  topk$sections_above_expected[i] <- a
  x <- NET[[which(vapply(NET, function(z) z$method[1] == topk$method[i] && z$dataset[1] == topk$dataset[i], logical(1)))]]
  le <- label_exchange(x, topk$scope[i], topk$k[i])
  topk$n_real_total[i] <- le$obs; topk$n_real_expected[i] <- le$exp; topk$p_label_exchange[i] <- le$p; topk$n_distinct_tests[i] <- le$n_tests
}
topk <- topk[order(topk$dataset, topk$method, topk$scope, topk$k), ]
for (i in seq_len(nrow(topk))) {
  log_msg(topk$method[i], ", ", topk$dataset[i], ", ", topk$scope[i], ", top ", topk$k[i], ": real share ", round(topk$share_real[i], 3),
          " (expected ", round(topk$expected_share[i], 3), "; cell-type pairs in the top ", round(topk$n_cell_type_pairs_top[i], 1), "; ",
          topk$n_sections[i], " sections; below/above expected ",
          topk$sections_below_expected[i], "/", topk$sections_above_expected[i], "; ", topk$n_real_total[i], " real entries against ",
          round(topk$n_real_expected[i], 1), " expected, ", topk$n_distinct_tests[i], " distinct tests, label exchange within edges p = ", signif(topk$p_label_exchange[i], 3), ")")
}
# AD cortex without homophilic edges and decoys (the self-pair decoys score high in both methods)
topk_nohomo <- do.call(rbind, lapply(NET[1:2], function(x) {
  homo <- unique(x$edge[x$dtype == "homophilic"])
  y <- x[!x$edge %in% homo & x$score > 0, ]
  do.call(rbind, lapply(split(y, y$section), function(s) {
    exp_share <- mean(x$dtype[x$section == s$section[1] & !x$edge %in% homo] == "real")
    do.call(rbind, lapply(TOP_K, function(k) {
      if (nrow(s) < k) return(NULL)
      thr <- sort(s$score, decreasing = TRUE)[k]
      top <- s[s$score >= thr, ]
      data.frame(method = x$method[1], k = k, share_real = mean(top$dtype == "real"), expected_share = exp_share)
    }))
  }))
}))
tn <- aggregate(cbind(share_real, expected_share) ~ method + k, topk_nohomo, mean)
for (i in seq_len(nrow(tn))) log_msg("  AD cortex without homophilic edges, ", tn$method[i], ", top ", tn$k[i], ": real share ", round(tn$share_real[i], 3),
                                     " (expected ", round(tn$expected_share[i], 3), ")")
tn$dataset <- "AD cortex"; tn$scope <- "all tests, homophilic edges excluded"
# Which pair types fill the top of the ranking (all tests pooled over sections), against their share among all tests
topk_types <- do.call(rbind, lapply(NET, function(x) {
  y <- x[x$score > 0, ]
  do.call(rbind, lapply(TOP_K, function(k) {
    top <- do.call(rbind, lapply(split(y, y$section), function(s) {
      if (nrow(s) < k) return(NULL)
      s[s$score >= sort(s$score, decreasing = TRUE)[k], ]
    }))
    tp <- sort(unique(x$dtype))
    data.frame(method = x$method[1], dataset = x$dataset[1], k = k, dtype = tp,
               share_of_top = as.numeric(table(factor(top$dtype, levels = tp))) / nrow(top),
               share_of_all_tests = as.numeric(table(factor(x$dtype, levels = tp))) / nrow(x), stringsAsFactors = FALSE)
  }))
}))
for (i in which(topk_types$k == 10)) log_msg("  top 10, ", topk_types$method[i], ", ", topk_types$dataset[i], ", ", topk_types$dtype[i], ": ",
                                             round(topk_types$share_of_top[i], 3), " of top-ranked tests (", round(topk_types$share_of_all_tests[i], 3), " of all tests)")

# =============================================================================
# (3) Decoy-calibrated inference with a detection floor
# =============================================================================
log_msg("==== (3) Detection floor ====")
mk_filter <- function(kappa, tau, K, q) {   # identical to script 09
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
det <- rd("19_supp_figures", "figS5_detection_data.csv")[, c("edge", "det_ligand", "det_receptor", "det_min")]
floor_edges <- list()
floor_tab <- do.call(rbind, lapply(names(UNITS), function(u) {
  e <- rd("09_decoy_knockoff", paste0("09c_edges_", u, ".csv"))
  e <- e[!is.na(e$real), ]
  e <- merge(e, det, by = "edge", all.x = TRUE)
  check(!anyNA(e$det_min), paste0(UNITS[u], ": every edge has its Visium detection rate"))
  check(identical(mk_filter(e$kappa, e$tau, K_DECOY, Q_FDR), as.logical(e$selected)), paste0(UNITS[u], ": filter reproduces the selections of script 09c"))
  out <- do.call(rbind, lapply(c(0, FLOORS), function(f) {
    s <- e[e$det_min >= f, ]
    sel <- mk_filter(s$kappa, s$tau, K_DECOY, Q_FDR)
    floor_edges[[length(floor_edges) + 1]] <<- data.frame(unit = u, edge = s$edge, detection_floor = f, selected = sel, stringsAsFactors = FALSE)
    data.frame(unit = UNITS[u], detection_floor = f, n_edges = nrow(s), n_real_first = sum(s$kappa == 0),
               n_selected = sum(sel), stringsAsFactors = FALSE)
  }))
  out
}))
floor_edges <- do.call(rbind, floor_edges)
for (i in seq_len(nrow(floor_tab))) log_msg("  ", floor_tab$unit[i], ", floor ", floor_tab$detection_floor[i], ": ", floor_tab$n_edges[i], " edges, ",
                                            floor_tab$n_real_first[i], " real first, ", floor_tab$n_selected[i], " selected")
check(all(floor_tab$n_selected == 0), "no edge is selected in any unit without a detection floor")
check(all(floor_tab$n_selected[floor_tab$detection_floor > 0] == 0), "no edge is selected in any unit with a detection floor of 1%, 2% or 5%")

# =============================================================================
# (4) Gene diversity of the feature sets in the composition comparison
# =============================================================================
log_msg("==== (4) Gene diversity ====")
au <- rd("09_decoy_knockoff", "26_decoys_audit_AD.csv")
nh <- au[au$ligand != au$receptor, ]
first_of <- function(tp) {
  d <- nh[nh$decoy_type == tp, ]
  d[!duplicated(d$edge), ]
}
real_genes <- unique(c(nh$ligand, nh$receptor))
ls1 <- first_of("swap_ligand"); em1 <- first_of("matched")
div <- data.frame(feature_set = c("real pairs", "first ligand-swapped decoys", "first expression-matched decoys"),
                  n_edges = c(length(unique(nh$edge)), nrow(ls1), nrow(em1)),
                  n_distinct_genes = c(length(real_genes), length(unique(c(ls1$decoy_ligand, ls1$decoy_receptor))),
                                       length(unique(c(em1$decoy_ligand, em1$decoy_receptor)))),
                  n_distinct_ligand_side = c(length(unique(nh$ligand)), length(unique(ls1$decoy_ligand)), length(unique(em1$decoy_ligand))),
                  n_distinct_receptor_side = c(length(unique(nh$receptor)), length(unique(ls1$decoy_receptor)), length(unique(em1$decoy_receptor))))
for (i in seq_len(nrow(div))) log_msg("  ", div$feature_set[i], ": ", div$n_edges[i], " edges, ", div$n_distinct_genes[i], " distinct genes (",
                                      div$n_distinct_ligand_side[i], " ligand side, ", div$n_distinct_receptor_side[i], " receptor side)")

# ---- Write ----------------------------------------------------------------------
write.csv(call_tests, file.path(OUT_DIR, "29_call_tests.csv"), row.names = FALSE)
write.csv(cp_diff, file.path(OUT_DIR, "29_call_cell_type_pairs.csv"), row.names = FALSE)
write.csv(topk, file.path(OUT_DIR, "29_topk_summary.csv"), row.names = FALSE)
write.csv(topk_sec, file.path(OUT_DIR, "29_topk_per_section.csv"), row.names = FALSE)
write.csv(tn, file.path(OUT_DIR, "29_topk_ad_without_homophilic.csv"), row.names = FALSE)
write.csv(topk_types, file.path(OUT_DIR, "29_topk_pair_types.csv"), row.names = FALSE)
write.csv(floor_tab, file.path(OUT_DIR, "29_knockoff_detection_floor.csv"), row.names = FALSE)
write.csv(floor_edges, file.path(OUT_DIR, "29_knockoff_detection_floor_edges.csv"), row.names = FALSE)
write.csv(div, file.path(OUT_DIR, "29_gene_diversity.csv"), row.names = FALSE)
log_msg("Result tables written to ", OUT_DIR)
log_msg("Done.")
close(LOG_CON)
