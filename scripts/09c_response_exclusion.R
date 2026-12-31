# =============================================================================
# 09c_response_exclusion.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: final decoy-calibrated inference (Fig. 5, Table S14). Same edges, decoys, features, covariates, scores and filter as scripts 09 and
#   09b, with one change: genes that serve as a predictor are removed from the edge's response set.
# Why: the ligand and receptor of an edge can themselves be downstream targets of that edge in the prior network (40 of 180 edges), and swapped
#   decoys can bring further such genes (155 of 180 edges have at least one among the 41 candidates). A gene regressed on its own neighbourhood
#   average measures its spatial autocorrelation, not signalling. For EX|CDH3|CDH3|INH, the only edge selected by 09b, 90% of the score came
#   from CDH3 as a response. Expression-matched decoy genes were already kept out of the response set in script 09; this script applies the same
#   rule to every predictor gene.
# Rule: for each edge, one response set is used for the real pair and its 40 decoys: the downstream targets of the edge minus every gene that is
#   a ligand or receptor in any of the 41 candidate pairs. Edges with fewer than MIN_TG remaining targets are not tested.
# Outputs of 09 and 09b are not changed. The scores without the exclusion are recomputed here and must reproduce 09/09b (check), and are
#   written next to the final scores.
# Filter statistic: kappa = index of the highest score; tau = highest score minus the median of the 41 scores, as in 09 (a median-based variant
#   of the statistic of Gimenez & Zou 2019, whose tau is the highest minus the second highest score; compare He et al. 2021). Selections under
#   the highest-minus-second-highest statistic are reported as well.
# Missing scores: a decoy whose features are collinear has no score; the empirical p value uses the scored decoys only (column n_decoy_scored).
# Input: 07 Visium counts and candidates; 08 analysis input; 09 and 09b decoys and scores.
# Output: results/09_decoy_knockoff/09c_edges_<unit>.csv, 09c_edges_LOAD_DSAD_shared.csv, 09c_summary.csv;
#   DATA_DIR/derived/09c_response_exclusion.rds; log.
# Environment: R 4.2 or later with Matrix; about 8 GB of memory. Run the whole script with the Source button; about 10 minutes.
#   Targets are kept sparse: with P the projection off the covariates, F'PY = (PF)'Y, so projected targets need not be stored.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "09_decoy_knockoff")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
OUT_FILE <- file.path(DERIVED_DIR, "09c_response_exclusion.rds")
UNITS     <- c("all", "Control", "earlyAD", "AD", "AD_DS")
LAMBDA    <- 100      # as in 09
TRUNC     <- 600
CONTACT_D <- 101
K_DECOY   <- 40
MIN_TG    <- 5
Q_FDR     <- 0.1

for (d in c(OUT_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  if (!dir.exists(d)) stop("Could not create directory; check that the path is writable: ", d)
}
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "09c_response_exclusion_%Y%m%d_%H%M%S.log"))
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
suppressPackageStartupMessages(library(Matrix))
log_msg("Log file: ", LOG_FILE)
log_msg("R version: ", R.version.string, "; Matrix ", as.character(packageVersion("Matrix")))
rr <- function(...) {
  f <- file.path(DERIVED_DIR, ...)
  if (!file.exists(f)) stop("Input not found: ", f, " (run scripts 07, 08, 09 and 09b first)")
  readRDS(f)
}

# =============================================================================
# Part 1: data, edges and decoys
# =============================================================================
log_msg("==== Part 1: data ====")
dec  <- rr("09_decoy_scores.rds")
homo <- rr("09b_homophilic.rds")
E <- dec$edges
decoys <- dec$decoys
hi <- match(homo$edges_homophilic$edge, E$edge)
check(!anyNA(hi) && identical(hi, which(E$ligand == E$receptor)), "the 18 homophilic edges take the self-pair decoys of 09b")
for (j in seq_along(hi)) decoys[[hi[j]]] <- homo$decoys_homophilic[[j]]
check(nrow(E) == 180 && all(vapply(decoys, nrow, integer(1)) == K_DECOY), "180 edges with 40 decoys each")
excl <- lapply(seq_len(nrow(E)), function(i) unique(c(E$ligand[i], E$receptor[i], decoys[[i]]$lig, decoys[[i]]$rec)))
real_in  <- mapply(function(l, r, tg) l %in% tg || r %in% tg, E$ligand, E$receptor, E$tg)
any_in   <- mapply(function(x, tg) any(x %in% tg), excl, E$tg)
n_excl   <- mapply(function(x, tg) sum(tg %in% x), excl, E$tg)
log_msg("Edges whose ligand or receptor is one of their own targets: ", sum(real_in), "; with any of the 41 candidate pairs: ", sum(any_in),
        "; targets removed per edge: median ", median(n_excl), ", range ", min(n_excl), "-", max(n_excl))

m <- rr("08_analysis_input.rds")
W <- as.matrix(m$W)
m <- m$meta
mu <- as.matrix(rr("07_candidates.rds")$cpm)
CT <- colnames(W)
vc <- rr("07_visium_counts.rds")
check(identical(colnames(vc), m$barcode), "Visium counts and analysis input have the same spot order")
g <- intersect(rownames(vc), unique(c(unlist(excl), unlist(E$tg))))
X <- t(vc[g, ])
rm(vc)
invisible(gc())
n <- nrow(m)
X <- Diagonal(x = 1e4 / m$nUMI) %*% X                 # counts per 10,000 (predictors)
Y <- X
Y@x <- log1p(Y@x)                                     # log1p counts per 10,000 (responses)
colnames(X) <- colnames(Y) <- g

# ---- Kernels, blocks by section (as in 09) ----------------------------------------
ks <- list(); kc <- list()
for (s in unique(m$Sample)) {
  j <- which(m$Sample == s)
  D <- as.matrix(dist(cbind(m$x_um[j], m$y_um[j])))
  w <- which(D > 0 & D <= TRUNC, arr.ind = TRUE)
  dd <- D[w]
  ks[[s]] <- cbind(j[w[, 1]], j[w[, 2]], besselK(dd / LAMBDA, 0))
  kc[[s]] <- ks[[s]][dd <= CONTACT_D, 1:2]
  rm(D, w, dd)
}
ks <- do.call(rbind, ks); kc <- do.call(rbind, kc)
K_sec <- sparseMatrix(ks[, 1], ks[, 2], x = ks[, 3], dims = c(n, n))
K_con <- sparseMatrix(kc[, 1], kc[, 2], x = 1, dims = c(n, n))
rm(ks, kc)
check(max(rowSums(K_con)) == 6, "at most six adjacent spots")
N_avg <- K_con + Diagonal(n)
N_avg <- Diagonal(x = 1 / rowSums(N_avg)) %*% N_avg
invisible(gc())
share <- function(gs, k) {                            # expression attributed to cell type k by RCTD weight and snRNA profile
  den <- pmax(W %*% t(mu[gs, CT, drop = FALSE]), 1e-12)
  as.matrix(X[, gs, drop = FALSE]) * W[, k] * rep(mu[gs, k], each = n) / den
}

# ---- Covariates per analysis unit ---------------------------------------------------
lay <- model.matrix(~ factor(m$layer))[, -1, drop = FALSE]
QU <- lapply(setNames(UNITS, UNITS), function(u) {
  r <- if (u == "all") seq_len(n) else which(m$Diagnosis == u)
  qz <- qr(cbind(model.matrix(~ 0 + factor(m$Sample[r])), W[r, -1], lay[r, , drop = FALSE], log(m$nUMI[r])))
  list(rows = r, Q = qr.Q(qz)[, seq_len(qz$rank), drop = FALSE], df = length(r) - qz$rank - 3)
})

# =============================================================================
# Part 2: scores with and without the exclusion
# =============================================================================
log_msg("==== Part 2: scores ====")
score_edge <- function(i) {
  L <- c(E$ligand[i], decoys[[i]]$lig)
  R <- c(E$receptor[i], decoys[[i]]$rec)
  uL <- unique(L); uR <- unique(R)
  S  <- as.matrix((if (E$class[i] == "contact") K_con else K_sec) %*% share(uL, E$sender[i]))[, match(L, uL)]
  Rr <- as.matrix(N_avg %*% share(uR, E$receiver[i]))[, match(R, uR)]
  Fa <- cbind(S, Rr, S * Rr)
  rm(S, Rr)
  np <- length(L)
  lapply(QU, function(q) {
    y <- Y[q$rows, E$tg[[i]], drop = FALSE]
    y <- y[, colSums(y) > 0, drop = FALSE]
    if (ncol(y) < MIN_TG) return(NULL)
    f <- Fa[q$rows, , drop = FALSE]
    f <- f - q$Q %*% crossprod(q$Q, f)
    fy <- as.matrix(crossprod(f, y))
    yy <- colSums(y^2) - colSums(as.matrix(crossprod(q$Q, y))^2)
    keep <- !colnames(y) %in% excl[[i]]
    s <- matrix(NA_real_, np, 2)
    for (b in seq_len(np)) {
      jj <- b + np * (0:2)
      XtX <- crossprod(f[, jj])
      if (rcond(XtX) < 1e-10) next
      A <- solve(XtX)
      B <- A %*% fy[jj, , drop = FALSE]
      t2 <- B[3, ]^2 / (A[3, 3] * (yy - colSums(B * fy[jj, , drop = FALSE])) / q$df)
      s[b, ] <- c(mean(t2), if (sum(keep) >= MIN_TG) mean(t2[keep]) else NA_real_)
    }
    list(s = s, n_all = ncol(y), n_kept = sum(keep))
  })
}
SC <- vector("list", nrow(E))
for (i in seq_len(nrow(E))) {
  SC[[i]] <- score_edge(i)
  if (i %% 30 == 0) {
    log_msg("  ", i, " of ", nrow(E), " edges")
    invisible(gc())
  }
}

# =============================================================================
# Part 3: tables and filter
# =============================================================================
log_msg("==== Part 3: tables and filter ====")
mk_filter <- function(kappa, tau, K, q) {             # identical to script 09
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
summ_one <- function(s) {
  if (is.null(s) || is.na(s[1])) return(data.frame(real = NA, decoy_median = NA, decoy_max = NA, p_emp = NA, kappa = NA, tau = NA, tau_second = NA, n_decoy_scored = NA))
  d <- s[-1]
  o <- sort(s, decreasing = TRUE)
  data.frame(real = s[1], decoy_median = median(d, na.rm = TRUE), decoy_max = max(d, na.rm = TRUE),
             p_emp = (1 + sum(d >= s[1], na.rm = TRUE)) / (1 + sum(!is.na(d))), kappa = which.max(s) - 1,
             tau = o[1] - median(s, na.rm = TRUE), tau_second = o[1] - o[2], n_decoy_scored = sum(!is.na(d)))
}
info <- E[, c("edge", "sender", "ligand", "receptor", "receiver", "class")]
tabs <- list(); summary_rows <- list()
for (u in UNITS) {
  sv <- rr("09_units", paste0("09_unit_", u, ".rds"))$scores
  sv[hi] <- rr("09b_units", paste0("09_unit_", u, ".rds"))$scores
  err <- 0; na_ok <- TRUE
  for (i in seq_len(nrow(E))) {
    z <- SC[[i]][[u]]
    if (is.null(sv[[i]]) != is.null(z)) na_ok <- FALSE
    if (is.null(z) || is.null(sv[[i]])) next
    ref <- c(sv[[i]]$real, sv[[i]]$decoy)
    na_ok <- na_ok && identical(is.na(ref), is.na(z$s[, 1]))
    err <- max(err, abs(ref - z$s[, 1]), na.rm = TRUE)
  }
  check(na_ok && err < 1e-8, paste0(u, ": scores without the exclusion reproduce scripts 09/09b (largest difference ", signif(err, 2), ")"))
  a <- do.call(rbind, lapply(SC, function(z) summ_one(if (is.null(z[[u]])) NULL else z[[u]]$s[, 2])))
  b <- do.call(rbind, lapply(SC, function(z) summ_one(if (is.null(z[[u]])) NULL else z[[u]]$s[, 1])))
  a$n_tg <- vapply(SC, function(z) if (is.null(z[[u]])) NA_integer_ else z[[u]]$n_kept, integer(1))
  a$selected <- mk_filter(a$kappa, a$tau, K_DECOY, Q_FDR)
  a$selected_second <- mk_filter(a$kappa, a$tau_second, K_DECOY, Q_FDR)
  b$n_tg <- vapply(SC, function(z) if (is.null(z[[u]])) NA_integer_ else z[[u]]$n_all, integer(1))
  b$selected <- mk_filter(b$kappa, b$tau, K_DECOY, Q_FDR)
  b$selected_second <- mk_filter(b$kappa, b$tau_second, K_DECOY, Q_FDR)
  p9 <- homo$tables[[u]][match(E$edge, homo$tables[[u]]$edge), ]
  check(identical(as.logical(p9$selected), b$selected) && isTRUE(all.equal(p9$p_emp, b$p_emp)), paste0(u, ": p values and selections without the exclusion equal 09b"))
  names(b) <- paste0("incl_", names(b))
  t <- cbind(info, a, real_gene_in_targets = real_in, b[, c("incl_real", "incl_decoy_max", "incl_p_emp", "incl_kappa", "incl_tau", "incl_n_tg", "incl_selected", "incl_selected_second")])
  rownames(t) <- NULL
  tabs[[u]] <- t
  write.csv(t[order(t$p_emp, -t$tau), ], file.path(OUT_DIR, paste0("09c_edges_", u, ".csv")), row.names = FALSE)
  for (v in c("excluded", "included")) {
    pre <- if (v == "excluded") "" else "incl_"
    k <- t[[paste0(pre, "kappa")]]; p <- t[[paste0(pre, "p_emp")]]
    ne <- sum(!is.na(p)); nf <- sum(k == 0, na.rm = TRUE)
    summary_rows[[paste(u, v)]] <- data.frame(unit = u, predictor_genes_in_response = v, n_edges = ne, n_real_first = nf, expected_first = ne / (K_DECOY + 1),
      p_binom_first_greater = binom.test(nf, ne, 1 / (K_DECOY + 1), alternative = "greater")$p.value,
      n_p_below_0.05 = sum(p < 0.05, na.rm = TRUE), n_p_at_most_0.05 = sum(p <= 0.05, na.rm = TRUE),
      n_selected = sum(t[[paste0(pre, "selected")]]), n_selected_second = sum(t[[paste0(pre, "selected_second")]]))
    log_msg("  ", u, ", predictor genes ", v, ": ", ne, " edges, real first ", nf, " (expected ", round(ne / 41, 1), "), p <= 0.05 for ", sum(p <= 0.05, na.rm = TRUE),
            ", selected ", sum(t[[paste0(pre, "selected")]]), " (highest minus second: ", sum(t[[paste0(pre, "selected_second")]]), ")")
  }
}
a1 <- tabs$AD; a2 <- tabs$AD_DS
kap <- ifelse(is.na(a1$kappa) | is.na(a2$kappa), NA, ifelse(a1$kappa == 0 & a2$kappa == 0, 0, 1))
shared <- cbind(info, p_LOAD = a1$p_emp, p_DSAD = a2$p_emp, kappa = kap, tau = pmin(a1$tau, a2$tau))
shared$selected <- mk_filter(shared$kappa, shared$tau, K_DECOY, Q_FDR)
write.csv(shared[order(pmax(shared$p_LOAD, shared$p_DSAD)), ], file.path(OUT_DIR, "09c_edges_LOAD_DSAD_shared.csv"), row.names = FALSE)
log_msg("Real pair first in both late-stage AD and DSAD: ", sum(kap == 0, na.rm = TRUE), "; selected ", sum(shared$selected))
sm <- do.call(rbind, summary_rows)
write.csv(sm, file.path(OUT_DIR, "09c_summary.csv"), row.names = FALSE)
log_msg("Scores of the pooled sections with and without the exclusion: Spearman ", round(cor(tabs$all$real, tabs$all$incl_real, method = "spearman", use = "complete.obs"), 3))
saveRDS(list(edges = E, decoys = decoys, excluded_genes = excl, tables = tabs, shared = shared, summary = sm), OUT_FILE)
log_msg("Result saved: ", OUT_FILE)
log_msg("Done.")
close(LOG_CON)
