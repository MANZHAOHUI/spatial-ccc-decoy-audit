# =============================================================================
# 25_knockoff_power.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: what the decoy-calibrated inference of script 09c (main Fig. 5) can detect, and how often it selects edges without signal (Fig. S8, Table S15).
# Design (all 37 sections, edges, decoys, response sets, scores and filter of 09c):
#   for edge e, take the real pair's features (S, R, S x R), project them on section, composition, layer and log total count, regress S x R on S and R
#   and standardise the residual to z (only the part that depends on both). Choose at random a fraction f of the edge's targets (at least 1) and add
#   a_t*z to each chosen target t, with a_t = t0 * sd(y_t) / sqrt(n_spots), so that the expected t statistic of S x R on that target is about t0.
#   The real pair and its 40 decoys are then scored again. t0 = 2, 3, 5; f = 0.1, 0.3; N_REP random draws of the targets for each setting.
#   With t0 = 0 the pooled results of 09c must be reproduced edge by edge (check).
# (1) Every edge carries signal: fraction of edges whose real pair ranks first, fraction selected by the filter (q = 0.1); mean and range over draws.
# (2) Only a fraction of the edges carries signal (0.1, 0.25, 0.5): in each of N_MIX draws the carriers are chosen at random and the other edges keep
#   their observed scores. Reported: fraction of carriers selected and the false discovery proportion, counting every selected edge without injected
#   signal as false. This is an empirical check under one scenario, not a proof of error control.
# Input: inputs of 07 and 08; 09c_response_exclusion.rds.
# Output: results/25_knockoff_power/ (25_knockoff_power_per_edge.csv, 25_knockoff_power_summary.csv, 25_knockoff_power_mixture.csv, figS8_knockoff_power png and pdf);
#   DATA_DIR/derived/25_knockoff_power_09c.rds; log.
# Environment: R 4.2 or later with Matrix, ggplot2 and patchwork; about 8 GB of memory; about 15 minutes. Run the whole script with the Source button.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "25_knockoff_power")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
OUT_FILE <- file.path(DERIVED_DIR, "25_knockoff_power_09c.rds")
LAMBDA    <- 100      # as in 09
TRUNC     <- 600
CONTACT_D <- 101
K_DECOY   <- 40
MIN_TG    <- 5
Q_FDR     <- 0.1
SEED      <- 20260914
T0_GRID   <- c(2, 3, 5)      # expected t statistic of S x R on the chosen targets
FRAC_GRID <- c(0.1, 0.3)     # fraction of targets receiving the injected signal
N_REP     <- 20              # random draws of the targets per setting
MIX_GRID  <- c(0.1, 0.25, 0.5)   # fraction of edges carrying signal
N_MIX     <- 500             # random draws of the carriers per setting

for (d in c(OUT_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  if (!dir.exists(d)) stop("Could not create directory; check that the path is writable: ", d)
}
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "25_knockoff_power_%Y%m%d_%H%M%S.log"))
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
suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})
log_msg("Log file: ", LOG_FILE)
log_msg("R version: ", R.version.string, "; Matrix ", as.character(packageVersion("Matrix")))
rr <- function(...) {
  f <- file.path(DERIVED_DIR, ...)
  if (!file.exists(f)) stop("Input not found: ", f, " (run scripts 07, 08, 09, 09b and 09c first)")
  readRDS(f)
}

# =============================================================================
# Part 1: data
# =============================================================================
log_msg("==== Part 1: data ====")
fin <- rr("09c_response_exclusion.rds")
E <- fin$edges; decoys <- fin$decoys; excl <- fin$excluded_genes
ref <- fin$tables$all
check(identical(ref$edge, E$edge), "09c table matches the edges one to one")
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


lay <- model.matrix(~ factor(m$layer))[, -1, drop = FALSE]
qz <- qr(cbind(model.matrix(~ 0 + factor(m$Sample)), W[, -1], lay, log(m$nUMI)))
Q <- qr.Q(qz)[, seq_len(qz$rank), drop = FALSE]
df_res <- n - qz$rank - 3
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

# =============================================================================
# Part 2: injection and rescoring
# =============================================================================
log_msg("==== Part 2: injection and rescoring ====")
grid <- rbind(data.frame(t0 = 0, frac = NA, rep = 1), expand.grid(t0 = T0_GRID, frac = FRAC_GRID, rep = seq_len(N_REP)))
set.seed(SEED)
res <- vector("list", nrow(E))
for (i in seq_len(nrow(E))) {
  tg <- setdiff(E$tg[[i]], excl[[i]])
  y <- Y[, tg, drop = FALSE]
  y <- y[, colSums(y) > 0, drop = FALSE]
  nt <- ncol(y)
  if (nt < MIN_TG) next
  L <- c(E$ligand[i], decoys[[i]]$lig); R <- c(E$receptor[i], decoys[[i]]$rec)
  uL <- unique(L); uR <- unique(R); np <- length(L)
  S  <- as.matrix((if (E$class[i] == "contact") K_con else K_sec) %*% share(uL, E$sender[i]))[, match(L, uL)]
  Rr <- as.matrix(N_avg %*% share(uR, E$receiver[i]))[, match(R, uR)]
  f <- cbind(S, Rr, S * Rr)
  rm(S, Rr)
  f <- f - Q %*% crossprod(Q, f)
  # z: the part of the real pair's S x R not explained by S and R (after projection on the covariates), standardised
  j0 <- 1 + np * (0:2)
  z <- f[, j0[3]] - f[, j0[1:2]] %*% qr.solve(f[, j0[1:2]], f[, j0[3]])
  z <- as.numeric(z / sd(z))
  zz <- sum(z^2)
  fy <- as.matrix(crossprod(f, y))
  fz <- as.numeric(crossprod(f, z))
  yz <- as.numeric(crossprod(y, z))
  ysq <- colSums(y^2) - colSums(as.matrix(crossprod(Q, y))^2)
  sdy <- sqrt(ysq / (n - 1))                          # projected targets have mean zero (section intercepts are in Q)
  A <- lapply(seq_len(np), function(b) {
    XtX <- crossprod(f[, b + np * (0:2)])
    if (rcond(XtX) < 1e-10) NULL else solve(XtX)
  })
  res[[i]] <- do.call(rbind, lapply(seq_len(nrow(grid)), function(h) {
    a <- numeric(nt)
    if (grid$t0[h] > 0) {
      sel <- sample(nt, max(1, round(grid$frac[h] * nt)))
      a[sel] <- grid$t0[h] * sdy[sel] / sqrt(n)
    }
    ysq_m <- ysq + 2 * a * yz + a^2 * zz
    sc <- vapply(seq_len(np), function(b) {
      if (is.null(A[[b]])) return(NA_real_)
      jj <- b + np * (0:2)
      FY <- fy[jj, , drop = FALSE] + outer(fz[jj], a)   # F'(y + a z) = F'y + a F'z
      B <- A[[b]] %*% FY
      mean(B[3, ]^2 / (A[[b]][3, 3] * (ysq_m - colSums(B * FY)) / df_res))
    }, numeric(1))
    d <- sc[-1]
    data.frame(edge = E$edge[i], t0 = grid$t0[h], frac = grid$frac[h], rep = grid$rep[h], n_tg = nt, n_spiked = sum(a > 0), real = sc[1],
               p_emp = (1 + sum(d >= sc[1], na.rm = TRUE)) / (1 + sum(!is.na(d))), kappa = which.max(sc) - 1,
               tau = max(sc, na.rm = TRUE) - median(sc, na.rm = TRUE))
  }))
  if (i %% 30 == 0) {
    log_msg("  ", i, " of ", nrow(E), " edges")
    invisible(gc())
  }
}
res <- do.call(rbind, res)

# =============================================================================
# Part 3: checks and summaries
# =============================================================================
log_msg("==== Part 3: checks and summaries ====")
r0 <- res[res$t0 == 0, ]
rk <- ref[!is.na(ref$real), ]
r0 <- r0[match(rk$edge, r0$edge), ]
check(isTRUE(all.equal(r0$real, rk$real, tolerance = 1e-8)) && isTRUE(all.equal(r0$p_emp, rk$p_emp)),
      paste0("without injection, scores and p values of all ", nrow(r0), " edges equal 09c"))
one <- function(d) {
  s <- mk_filter(d$kappa, d$tau, K_DECOY, Q_FDR)
  c(rank_first = mean(d$kappa == 0), p_med = median(d$p_emp), p05 = mean(d$p_emp <= 0.05), n_sel = sum(s), n_first = sum(d$kappa == 0))
}
summ <- do.call(rbind, lapply(split(res, list(res$t0, ifelse(is.na(res$frac), 0, res$frac)), drop = TRUE), function(d) {
  v <- vapply(split(d, d$rep), one, numeric(5))
  data.frame(t0 = d$t0[1], frac = d$frac[1], n_draws = ncol(v), n_edges = nrow(d) / ncol(v), rank_first = mean(v["rank_first", ]),
             rank_first_min = min(v["rank_first", ]), rank_first_max = max(v["rank_first", ]), p_emp_median = median(v["p_med", ]),
             frac_p_at_most_0.05 = mean(v["p05", ]), n_selected = mean(v["n_sel", ]), n_selected_min = min(v["n_sel", ]), n_selected_max = max(v["n_sel", ]),
             frac_selected = mean(v["n_sel", ]) / (nrow(d) / ncol(v)), draws_selected_equal_first = sum(v["n_sel", ] == v["n_first", ]))
}))
summ <- summ[order(summ$t0, summ$frac), ]
rownames(summ) <- NULL
for (j in seq_len(nrow(summ))) log_msg("  t0 = ", summ$t0[j], if (summ$t0[j] > 0) paste0(" on ", 100 * summ$frac[j], "% of targets") else " (no injection)", ": real pair first ",
  round(100 * summ$rank_first[j], 1), "% of edges (", round(100 * summ$rank_first_min[j], 1), "-", round(100 * summ$rank_first_max[j], 1), " over ", summ$n_draws[j],
  " draws); selected ", round(summ$n_selected[j], 1), " (", summ$n_selected_min[j], "-", summ$n_selected_max[j], ")")

set.seed(SEED + 1)
mix <- list()
ed <- unique(res$edge)
base <- r0[match(ed, r0$edge), c("kappa", "tau")]
for (t0 in T0_GRID) for (fr in FRAC_GRID) {
  d <- res[res$t0 == t0 & !is.na(res$frac) & res$frac == fr, ]
  Kp <- matrix(d$kappa[order(match(d$edge, ed), d$rep)], nrow = N_REP)
  Ta <- matrix(d$tau[order(match(d$edge, ed), d$rep)], nrow = N_REP)
  for (mx in MIX_GRID) {
    v <- replicate(N_MIX, {
      cr <- sample(length(ed), round(mx * length(ed)))
      rp <- sample(N_REP, 1)
      k <- base$kappa; ta <- base$tau
      k[cr] <- Kp[rp, cr]; ta[cr] <- Ta[rp, cr]
      s <- which(mk_filter(k, ta, K_DECOY, Q_FDR))
      c(length(s), sum(s %in% cr) / length(cr), if (length(s)) mean(!s %in% cr) else 0)
    })
    mix[[length(mix) + 1]] <- data.frame(t0 = t0, frac = fr, frac_edges_with_signal = mx, n_carriers = round(mx * length(ed)), n_draws = N_MIX,
      n_selected_mean = mean(v[1, ]), frac_carriers_selected = mean(v[2, ]), fdp_mean = mean(v[3, ]), fdp_se = sd(v[3, ]) / sqrt(N_MIX))
  }
}
mix <- do.call(rbind, mix)
for (j in seq_len(nrow(mix))) log_msg("  t0 = ", mix$t0[j], " on ", 100 * mix$frac[j], "% of targets, ", 100 * mix$frac_edges_with_signal[j], "% of edges with signal: carriers selected ",
  round(100 * mix$frac_carriers_selected[j], 1), "%, mean false discovery proportion ", round(mix$fdp_mean[j], 3))
write.csv(res, file.path(OUT_DIR, "25_knockoff_power_per_edge.csv"), row.names = FALSE)
write.csv(summ, file.path(OUT_DIR, "25_knockoff_power_summary.csv"), row.names = FALSE)
write.csv(mix, file.path(OUT_DIR, "25_knockoff_power_mixture.csv"), row.names = FALSE)
saveRDS(list(per_edge = res, summary = summ, mixture = mix), OUT_FILE)

# =============================================================================
# Part 4: Fig. S8 (600 dpi png and pdf)
# =============================================================================
th <- theme_classic(base_size = 8) +
  theme(legend.key.size = unit(3.5, "mm"), legend.key.width = unit(7, "mm"), legend.title = element_text(size = 7), legend.text = element_text(size = 7),
        axis.text = element_text(size = 7), plot.tag = element_text(face = "bold", size = 10))
fl <- function(x) factor(paste0(100 * x, "% of targets"), levels = c("10% of targets", "30% of targets"))
COL <- c("10% of targets" = "#0072B2", "30% of targets" = "#D55E00")
pct <- function(v) paste0(round(100 * v), "%")
p0 <- rbind(transform(summ[summ$t0 == 0, ], lab = fl(0.1)), transform(summ[summ$t0 == 0, ], lab = fl(0.3)), transform(summ[summ$t0 > 0, ], lab = fl(frac)))
pA <- ggplot(p0, aes(t0, rank_first, colour = lab, shape = lab)) +
  geom_hline(yintercept = 1 / (K_DECOY + 1), linetype = 2, linewidth = 0.3, colour = "grey50") +
  geom_line(linewidth = 0.5) + geom_linerange(aes(ymin = rank_first_min, ymax = rank_first_max), linewidth = 0.4) + geom_point(size = 1.6) +
  scale_colour_manual(values = COL, name = "Signal on") + scale_shape_manual(values = c(16, 17), name = "Signal on") +
  scale_x_continuous(breaks = c(0, 2, 3, 5)) + scale_y_continuous(labels = pct, limits = c(0, 1)) +
  labs(x = "Injected effect (expected t)", y = "Edges whose real pair ranks first") + th
mp <- rbind(mix[, c("t0", "frac", "frac_edges_with_signal", "frac_carriers_selected")],
            data.frame(t0 = summ$t0, frac = summ$frac, frac_edges_with_signal = 1, frac_carriers_selected = summ$frac_selected)[summ$t0 > 0, ])
mp$lab <- fl(mp$frac); mix$lab <- fl(mix$frac)
lt <- function(x) factor(paste("t =", x), levels = paste("t =", T0_GRID))
LT <- c("t = 2" = "dotted", "t = 3" = "dashed", "t = 5" = "solid")
pB <- ggplot(mp, aes(frac_edges_with_signal, frac_carriers_selected, colour = lab, shape = lab, linetype = lt(t0))) +
  geom_line(linewidth = 0.45) + geom_point(size = 1.4) +
  scale_colour_manual(values = COL, guide = "none") + scale_shape_manual(values = c(16, 17), guide = "none") + scale_linetype_manual(values = LT, name = "Effect") +
  scale_x_continuous(breaks = c(0.1, 0.25, 0.5, 1), labels = pct) + scale_y_continuous(labels = pct, limits = c(0, 1)) +
  labs(x = "Edges carrying signal", y = "Carriers selected (q = 0.1)") + th
pC <- ggplot(mix, aes(frac_edges_with_signal, fdp_mean, colour = lab, shape = lab, linetype = lt(t0))) +
  geom_hline(yintercept = Q_FDR, linetype = 2, linewidth = 0.3, colour = "grey50") +
  geom_line(linewidth = 0.45) + geom_point(size = 1.4) +
  scale_colour_manual(values = COL, guide = "none") + scale_shape_manual(values = c(16, 17), guide = "none") + scale_linetype_manual(values = LT, guide = "none") +
  scale_x_continuous(breaks = c(0.1, 0.25, 0.5), labels = pct) + scale_y_continuous(breaks = seq(0, 0.12, 0.02), labels = pct, limits = c(0, max(0.12, max(mix$fdp_mean) * 1.1))) +
  labs(x = "Edges carrying signal", y = "False discovery proportion (mean)") + th
fig <- (pA | pB | pC) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") & theme(legend.position = "top")
ggsave(file.path(OUT_DIR, "figS8_knockoff_power.png"), fig, width = 180, height = 78, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUT_DIR, "figS8_knockoff_power.pdf"), fig, width = 180, height = 78, units = "mm", device = cairo_pdf)
log_msg("Saved figS8_knockoff_power.png / .pdf (180 x 78 mm, 600 dpi)")
log_msg("Done.")
close(LOG_CON)
