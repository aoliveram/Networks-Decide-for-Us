# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# WHICH DENOMINATOR? 06m_exposure_denominator.R  (Prompt 8.0-N, 2026-11-25)
#
# The main model divides the exposure by ALL contacts:  E_i = a_i / d_i, with a_i = adopting contacts
# behind an OPEN tie (the similarity gate decides who can push) and d_i = every contact. netdiffuseR's
# normalized exposure on the graph of open ties (equivalently, its valued exposure with the frozen coins
# as tie weights) divides by the OPEN ties instead:  E_i = a_i / d_i^open. This script runs the second
# denominator in the same paired design as 05 and reports what changes.
#
# Variant: run_exposure_grid(..., denom_open = TRUE) (05_unified_engine.cpp; the default is unchanged).
# d_i^open = ties of i that the frozen coin of that simulation opened; a node with no open tie is never
# reached (E_i = 0). Base exposure only (theta = kappa = 0); the engine also accepts theta / kappa with
# open-tie denominators (checked in [a2] below) but they are not swept.
#
# Design (paired, as 05): same networks, DP twins (rewired from x2, set.seed(500000 + k)), seed clusters
# (0.40 x maximum degree), simulation seeds (gate coins) and plane h x Gamma = (0, 1/24, ..., 1) x
# (0, 0.025, ..., 1). Both denominators ("all" = the main model, recomputed here; "open") are run on the
# same coins, so every difference open - all is paired cell by cell.
#
# Checks (before the sweep; the script stops if one fails):
#   [a]  the engine with denom_open = TRUE vs an independent R cascade on the open ties with
#        E = a / d_open (cascade_open_R): adopters cell by cell, random cells, 2 networks per survey,
#        both topologies, random lambda of the grid
#   [a2] theta and kappa conditions with open-tie denominators vs exposure_cascade_R(denom_open = TRUE)
#   [b]  netdiffuseR: rdiffnet() on the graph of open ties with its STANDARD normalized exposure
#        (exposure.args = list(normalized = TRUE, valued = FALSE)) and the default threshold mechanism
#        plus the condition of one adopting contact (expo > 0): adopters cell by cell
#   [b2] the same WITHOUT a custom adoption mechanism (CRAN 1.25.1 has no adoption_mechanism argument):
#        rdiffnet's default rule expo >= threshold, with the thresholds floored at 1e-9. A positive
#        normalized exposure is >= 1 / d_open >= 0.001, so the floor is exactly the condition expo > 0
#   [c1] every tie open (W = 1): the two denominators give the same adopters over the whole plane
#   After the sweep:
#   [c2] cells of the real sweep at h = 1 whose frozen coins opened every tie: open = all = 05
#   [d]  the "all" variant recomputed here = the sweep of 05, every cell (main CSV; lambda_wide CSV for the
#        lambdas outside the grid)
#   [e]  lambda = 0 (if run): the two denominators are identical (only q <= Gamma adopts)
#
# Outputs (output/06m_exposure_denominator/; a run adds or replaces its own rows):
#   cells/<S>_<L>_<seeding>.rds   every simulation (not tracked); qperm_<S>.rds (row h = 1, q permuted)
#   premium.csv        premium (pp, plane mean of NET - DP) with each denominator, the paired difference
#                      open - all, and the adoption of NET and DP with each, by survey x level x seeding x
#                      lambda and lambda-means (0.5-1.5 headline, 0.5-1.0); 95% run bootstrap, B = 1000
#   band.csv           share of the plane with gap > 10 pp, mean gap in that band, MSP_c of NET and DP
#                      (first h with Phi >= 0.5, per Gamma, mean over the Gamma where both tip), with CI
#   corner.csv         cells where the twin wins (DP - NET > 2 pp and z > 3.5 across runs), whole plane,
#                      upper half (h >= 0.6) and the box h >= 0.6, Gamma 0.275-0.45, by lambda
#   premium_by_h.csv   premium and adoption by h (mean over Gamma), each denominator
#   closure.csv        x1 - x2 with each denominator (if x1 was run), paired by run
#   gate_open_qperm.csv  row h = 1: real q, permuted q (as 06e: set.seed(7000 + run)), real - permuted
#   consolidation_plane.csv, corner_qperm.csv  (--qperm-plane) the whole plane with q permuted, both
#                      denominators: premium real - permuted (consolidation) and the corner with permuted q
#   open_ties.csv      share of open ties, mean d_open, P(d_open = 0), P(d_open <= 2), mean 1 / d_open of
#                      NET and DP by h (realized coins, no simulation)
#   checks.csv         every check with its counts
#   plots/06m_exposure_denominator/premium_by_lambda.pdf, premium_by_h.pdf, gap_maps.pdf
#
# Usage (repo root):
#   Rscript scripts/06m_exposure_denominator.R [--surveys=GSS,ATP,GSS14,ELSOC] [--levels=x2] [--seedings=random]
#     [--lambdas=0.5,...,1.5] [--qperm] [--qperm-plane] [--skip-checks | --no-pre-checks | --checks-only]
#     [--no-analysis | --analysis-only] [--test]
#     2>&1 | tee -a logs/06m_exposure_denominator.log
#   --test: 2 networks, lambda 1.0, sandbox output/06m_exposure_denominator/_test.
#   Minimum (Prompt 8.0-N): --levels=x2 --seedings=random --qperm (the lambda grid of 05). Then, with the
#   same output folder: --lambdas=0,0.25,1.75,2,2.5 (as lambda_wide), --levels=x1, the five seedings.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
suppressWarnings(suppressMessages({ library(data.table); library(igraph); library(parallel); library(ggplot2) }))
Sys.setenv(OMP_NUM_THREADS = "1")
source("scripts/05_unified_engine.R")
options(width = 220)
ARGS <- commandArgs(trailingOnly = TRUE)
arg_list <- function(k, d) { a <- grep(paste0("^--", k, "="), ARGS, value = TRUE); if (length(a)) strsplit(sub(".*=", "", a), ",")[[1]] else d }
TEST <- "--test" %in% ARGS
SURVEYS  <- arg_list("surveys", c("GSS", "ATP", "GSS14", "ELSOC"))
LEVELS   <- arg_list("levels", "x2")
SEEDINGS <- arg_list("seedings", "random")
LAMS <- as.numeric(sprintf("%.2f", as.numeric(arg_list("lambdas", if (TEST) "1.0" else LAMBDA_GRID))))
QPERM <- "--qperm" %in% ARGS
SKIP_CHECKS <- "--skip-checks" %in% ARGS
ANALYSIS_ONLY <- "--analysis-only" %in% ARGS
PRE_CHECKS <- !SKIP_CHECKS && !ANALYSIS_ONLY && !("--no-pre-checks" %in% ARGS)   # [a] [a2] [c1] [b]
RUN_ANALYSIS <- !("--no-analysis" %in% ARGS)
CHECKS_ONLY <- "--checks-only" %in% ARGS                    # run [a] [a2] [c1] [b] [b2] and stop
QPLANE <- "--qperm-plane" %in% ARGS                         # q permuted over the whole plane, x2 random
NCORE <- 8L; B <- 1000L
OUT <- if (TEST) "output/06m_exposure_denominator/_test" else "output/06m_exposure_denominator"
FIG <- if (TEST) file.path(OUT, "plots") else "plots/06m_exposure_denominator"
for (p in c(OUT, file.path(OUT, "cells"), FIG)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
HS <- seq(0, 1, by = 1/24); GS <- seq(0, 1, by = 0.025)
MAIN_GRID <- LAMBDA_GRID                                   # lambda-means are taken over 0.5-1.5 only
SL <- c(GSS = "GSS 2004", ATP = "ATP 2014", GSS14 = "GSS 2014", ELSOC = "ELSOC 2018")
t0 <- Sys.time()
stamp <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)
net_cache <- new.env()
NETS <- function(S, L) { key <- paste(S, L); if (is.null(net_cache[[key]])) net_cache[[key]] <- readRDS(sprintf("data/02_calibrated_networks/%s_%s.rds", S, L)); net_cache[[key]] }
RUNS <- function(S) if (TEST) 1:2 else seq_along(NETS(S, "x2"))
CHECKS <- list()
add_check <- function(id, what, same, total) {
  CHECKS[[length(CHECKS) + 1L]] <<- data.table(check = id, what = what, same = same, total = total, passed = same == total)
  message(sprintf("CHECK [%s] %s: %d of %d %s", id, what, same, total, if (same == total) "-- PASSED" else "-- FAILED"))
  same == total
}
save_checks <- function() if (length(CHECKS)) {
  d <- rbindlist(CHECKS); d[, date := format(Sys.time(), "%Y-%m-%d %H:%M")]
  f <- file.path(OUT, "checks.csv"); if (file.exists(f)) d <- rbind(fread(f)[!check %in% d$check], d, fill = TRUE)
  fwrite(d, f)
}
base_cd <- EXPOSURE_CONDITIONS["base"]

# ---- independent reference: synchronous cascade over the open ties, E = a / d_open --------------------------
cascade_open_R <- function(top, q, n, seeds, h, Gamma, lambda, sim_seed) {
  tau <- pmax(0, (q - Gamma) / lambda)
  w <- sigmoid_gate(top$edge_d, h); set.seed(sim_seed)
  E <- length(w) %/% 2L; coin <- runif(E) <= w[seq_len(E)]; open <- c(coin, coin)
  d_open <- tabulate(top$dst[open], nbins = n)
  a <- rep(FALSE, n); a[seeds] <- TRUE
  repeat {
    cnt <- tabulate(top$dst[a[top$src] & open], nbins = n)
    new <- !a & cnt > 0L & cnt / d_open >= tau
    if (!any(new)) break
    a[new] <- TRUE
  }
  sum(a)
}
open_coins <- function(top, h, sim_seed) {               # the frozen coins of a cell (TRUE = open), E ties
  E <- length(top$src) %/% 2L; set.seed(sim_seed); runif(E) <= sigmoid_gate(top$edge_d[seq_len(E)], h)
}

# =========================================== CHECKS (before the sweep) ======================================
if (PRE_CHECKS) {
  stamp("checks before the sweep")
  ok <- TRUE
  # [a] engine vs the independent R cascade
  set.seed(31)
  A <- rbindlist(lapply(SURVEYS, function(S) rbindlist(lapply(head(RUNS(S), 2), function(k) {
    nt <- make_pair(NETS(S, "x2")[[k]], k, "random")
    rbindlist(lapply(c("NET", "DP"), function(topo) {
      top <- nt[[topo]]; seeds <- draw_seeds(top, k, topo, "random"); W <- gate_matrix(top, HS)
      ctx <- build_exposure_ctx(top, k, as.integer(topo == "DP"), base_cd)
      lams <- sample(LAMBDA_GRID, 2)
      rbindlist(lapply(lams, function(l) {
        r <- run_condition(top, W, ctx, base_cd$base, nt$q, seeds, k, l, topo, HS, GS, denom_open = TRUE)
        cl <- cbind(sample(which(HS >= 0.1), 10, TRUE), sample(which(GS <= 0.7), 10, TRUE))
        data.table(survey = S, run = k, topo = topo, lambda = l, h = HS[cl[, 1]], G = GS[cl[, 2]],
                   engine = r[(cl[, 1] - 1L) * length(GS) + cl[, 2], "num_adopters"],
                   ref = mapply(function(hi, gi) cascade_open_R(top, nt$q, nt$n, seeds, HS[hi], GS[gi], l, sim_seed_of(k, HS[hi], GS[gi], l, topo)),
                                cl[, 1], cl[, 2]))
      }))
    }))
  }))))
  ok <- add_check("a", sprintf("denom_open engine = independent R cascade (E = a/d_open), cells (adopters %d-%d)", min(A$ref), max(A$ref)),
                  sum(A$engine == A$ref), nrow(A)) && ok
  # [a2] theta / kappa with open-tie denominators vs the general R reference (GSS network 1)
  nt <- make_pair(NETS(SURVEYS[1], "x2")[[1]], 1L, "random"); set.seed(32)
  cl <- cbind(sample(which(HS >= 0.15), 8, TRUE), sample(which(GS <= 0.6), 8, TRUE)); n_a2 <- 0L; s_a2 <- 0L
  for (topo in c("NET", "DP")) {
    top <- nt[[topo]]; seeds <- draw_seeds(top, 1L, topo); W <- gate_matrix(top, HS)
    ctx <- build_exposure_ctx(top, 1L, as.integer(topo == "DP")); ssm <- sim_seed_matrix(1L, 1.0, topo, HS, GS)
    E <- length(top$src) %/% 2L
    for (cn in names(EXPOSURE_CONDITIONS)) {
      cd <- EXPOSURE_CONDITIONS[[cn]]
      r <- run_condition(top, W, ctx, cd, nt$q, seeds, 1L, 1.0, topo, HS, GS, denom_open = TRUE)
      for (j in seq_len(nrow(cl))) {
        hi <- cl[j, 1]; gi <- cl[j, 2]; set.seed(ssm[hi, gi]); o <- as.numeric(runif(E) <= W[, hi])
        ref <- exposure_cascade_R(top, ctx[[cd$circles]], ctx[[paste0("pairs_", cd$pairs)]], cd$theta, cd$kappa_c, cd$kappa_p,
                                  nt$q, GS[gi], 1.0, seeds, c(o, o), denom_open = TRUE)
        n_a2 <- n_a2 + 1L; s_a2 <- s_a2 + (ref == r[(hi - 1L) * length(GS) + gi, "num_adopters"])
      }
    }
  }
  ok <- add_check("a2", sprintf("theta/kappa conditions with open-tie denominators = R reference (%d conditions x 2 topologies x %d cells)",
                                length(EXPOSURE_CONDITIONS), nrow(cl)), s_a2, n_a2) && ok
  # [c1] every tie open: both denominators give the same adopters over the whole plane
  n_c1 <- 0L; s_c1 <- 0L
  for (S in SURVEYS) {
    nt <- make_pair(NETS(S, "x2")[[1]], 1L, "random")
    for (topo in c("NET", "DP")) {
      top <- nt[[topo]]; seeds <- draw_seeds(top, 1L, topo); ctx <- build_exposure_ctx(top, 1L, as.integer(topo == "DP"), base_cd)
      W1 <- matrix(1, length(top$src) %/% 2L, length(HS))
      for (l in c(0.5, 1.0, 1.5)) {
        r0 <- run_condition(top, W1, ctx, base_cd$base, nt$q, seeds, 1L, l, topo, HS, GS, denom_open = FALSE)
        r1 <- run_condition(top, W1, ctx, base_cd$base, nt$q, seeds, 1L, l, topo, HS, GS, denom_open = TRUE)
        n_c1 <- n_c1 + nrow(r0); s_c1 <- s_c1 + sum(rowSums(r0 == r1) == ncol(r0))
      }
    }
  }
  ok <- add_check("c1", "every tie open (W = 1): open = all in every output, cells", s_c1, n_c1) && ok
  # [b] netdiffuseR with its standard normalized exposure on the graph of open ties
  suppressWarnings(suppressMessages({ library(netdiffuseR); library(Matrix) }))
  T_MAX <- 400L
  mech_open <- function(expo, thresholds, not_adopted, time, pars) which(not_adopted & expo > 0 & expo >= thresholds)
  ndr_open <- function(top, n, q, seeds, h, Gamma, lam, sim_seed) {
    E <- length(top$src) %/% 2L; open <- open_coins(top, h, sim_seed)
    A <- sparseMatrix(i = c(top$src[seq_len(E)][open], top$dst[seq_len(E)][open]),
                      j = c(top$dst[seq_len(E)][open], top$src[seq_len(E)][open]), x = 1, dims = c(n, n))
    d <- suppressWarnings(suppressMessages(rdiffnet(
      seed.graph = A, t = T_MAX, seed.nodes = seeds, rewire = FALSE, threshold.dist = pmax(0, (q - Gamma) / lam),
      exposure.args = list(normalized = TRUE, valued = FALSE), stop.no.diff = FALSE, adoption_mechanism = mech_open)))
    c(adopters = sum(!is.na(d$toa)), last = max(d$toa, na.rm = TRUE))
  }
  set.seed(33); tb <- 0
  NB <- rbindlist(lapply(intersect(c("GSS", "ELSOC"), SURVEYS), function(S) rbindlist(lapply(head(RUNS(S), if (S == "GSS") 2 else 1), function(k) {
    nt <- make_pair(NETS(S, "x2")[[k]], k, "random")
    rbindlist(lapply(c("NET", "DP"), function(topo) {
      top <- nt[[topo]]; seeds <- draw_seeds(top, k, topo); W <- gate_matrix(top, HS)
      ctx <- build_exposure_ctx(top, k, as.integer(topo == "DP"), base_cd)
      rbindlist(lapply(c(0.5, 1.0, 1.5), function(l) {
        r <- run_condition(top, W, ctx, base_cd$base, nt$q, seeds, k, l, topo, HS, GS, denom_open = TRUE)
        cl <- cbind(sample(length(HS), 15, TRUE), sample(length(GS), 15, TRUE))
        x <- t(mapply(function(hi, gi) { t1 <- proc.time()[[3]]
          z <- ndr_open(top, nt$n, nt$q, seeds, HS[hi], GS[gi], l, sim_seed_of(k, HS[hi], GS[gi], l, topo)); tb <<- tb + proc.time()[[3]] - t1; z },
          cl[, 1], cl[, 2]))
        data.table(survey = S, run = k, topo = topo, lambda = l, h = HS[cl[, 1]], G = GS[cl[, 2]],
                   engine = r[(cl[, 1] - 1L) * length(GS) + cl[, 2], "num_adopters"], netdiffuseR = x[, "adopters"], last = x[, "last"])
      }))
    }))
  }))))
  ok <- add_check("b", sprintf("netdiffuseR %s rdiffnet, normalized exposure on the open-tie graph + expo > 0 = denom_open engine, cells (adopters %d-%d; %d still running at period %d; %.0f ms per rdiffnet)",
                               as.character(packageVersion("netdiffuseR")), min(NB$netdiffuseR), max(NB$netdiffuseR), sum(NB$last >= T_MAX), T_MAX, 1000 * tb / nrow(NB)),
                  sum(NB$engine == NB$netdiffuseR), nrow(NB)) && ok
  # [b2] rdiffnet's default mechanism (no adoption_mechanism argument), thresholds floored at 1e-9
  ndr_default <- function(top, n, q, seeds, h, Gamma, lam, sim_seed) {
    E <- length(top$src) %/% 2L; open <- open_coins(top, h, sim_seed)
    A <- sparseMatrix(i = c(top$src[seq_len(E)][open], top$dst[seq_len(E)][open]),
                      j = c(top$dst[seq_len(E)][open], top$src[seq_len(E)][open]), x = 1, dims = c(n, n))
    d <- suppressWarnings(suppressMessages(rdiffnet(
      seed.graph = A, t = T_MAX, seed.nodes = seeds, rewire = FALSE, threshold.dist = pmax(1e-9, (q - Gamma) / lam),
      exposure.args = list(normalized = TRUE, valued = FALSE), stop.no.diff = FALSE)))
    sum(!is.na(d$toa))
  }
  set.seed(34)
  NB2 <- rbindlist(lapply(intersect(c("GSS", "ATP", "GSS14", "ELSOC"), SURVEYS), function(S) {
    k <- 1L; nt <- make_pair(NETS(S, "x2")[[k]], k, "random")
    rbindlist(lapply(c("NET", "DP"), function(topo) {
      top <- nt[[topo]]; seeds <- draw_seeds(top, k, topo); W <- gate_matrix(top, HS)
      ctx <- build_exposure_ctx(top, k, as.integer(topo == "DP"), base_cd)
      rbindlist(lapply(c(0.7, 1.5), function(l) {
        r <- run_condition(top, W, ctx, base_cd$base, nt$q, seeds, k, l, topo, HS, GS, denom_open = TRUE)
        cl <- cbind(sample(which(HS >= 0.1 & HS <= 0.6), 8, TRUE), sample(which(GS <= 0.6), 8, TRUE))
        data.table(survey = S, topo = topo, lambda = l, h = HS[cl[, 1]], G = GS[cl[, 2]],
                   engine = r[(cl[, 1] - 1L) * length(GS) + cl[, 2], "num_adopters"],
                   ndr = mapply(function(hi, gi) ndr_default(top, nt$n, nt$q, seeds, HS[hi], GS[gi], l, sim_seed_of(k, HS[hi], GS[gi], l, topo)), cl[, 1], cl[, 2]))
      }))
    }))
  }))
  ok <- add_check("b2", sprintf("netdiffuseR rdiffnet with its DEFAULT mechanism (no adoption_mechanism), normalized exposure on the open-tie graph, thresholds floored at 1e-9 = denom_open engine, cells (adopters %d-%d)",
                                min(NB2$ndr), max(NB2$ndr)), sum(NB2$engine == NB2$ndr), nrow(NB2)) && ok
  save_checks()
  if (!ok) { print(head(A[engine != ref])); print(head(NB[engine != netdiffuseR])); print(head(NB2[engine != ndr])); stop("a check of the denom_open variant failed: no sweep") }
  if (CHECKS_ONLY) { stamp("checks only: done"); quit(save = "no") }
}

# =============================================== THE SWEEP ==================================================
cells_file <- function(S, L, sd) file.path(OUT, "cells", sprintf("%s_%s_%s.rds", S, L, sd))
sim <- function(S, L, sd, k) {
  nt <- make_pair(NETS(S, L)[[k]], k, sd, dp_from = NETS(S, "x2")[[k]])
  rbindlist(lapply(c("NET", "DP"), function(topo) {
    top <- nt[[topo]]; seeds <- draw_seeds(top, k, topo, sd); W <- gate_matrix(top, HS)
    ctx <- build_exposure_ctx(top, k, as.integer(topo == "DP"), base_cd)
    rbindlist(lapply(LAMS, function(l) rbindlist(lapply(c(FALSE, TRUE), function(dopen) {
      r <- run_condition(top, W, ctx, base_cd$base, nt$q, seeds, k, l, topo, HS, GS, denom_open = dopen)
      data.table(survey = S, level = L, seeding = sd, run = k, topo = topo, lambda = l, denom = if (dopen) "open" else "all",
                 h = rep(HS, each = length(GS)), G = rep(GS, length(HS)), n_adopt = r[, "num_adopters"], n_rat = r[, "num_adopted_rational"])
    }))))
  }))
}
if (!ANALYSIS_ONLY) {
  for (S in SURVEYS) for (L in LEVELS) for (sd in SEEDINGS) {
    stamp(sprintf("%s_%s %s: %d networks x 2 topologies x %d lambda x 2 denominators x %d cells", S, L, sd, length(RUNS(S)), length(LAMS), length(HS) * length(GS)))
    NETS(S, L); NETS(S, "x2")
    r <- mclapply(RUNS(S), function(k) tryCatch(sim(S, L, sd, k), error = function(e) paste("ERROR", conditionMessage(e))), mc.cores = NCORE)
    bad <- Filter(is.character, r); if (length(bad)) stop("worker failure: ", bad[[1]])
    r <- rbindlist(r); f <- cells_file(S, L, sd)
    if (file.exists(f)) { old <- readRDS(f); r <- rbind(old[!round(lambda, 6) %in% round(LAMS, 6)], r) }
    saveRDS(r, f)
  }
  # q permuted, row h = 1 (gate fully open), x2 random (as 06e: set.seed(7000 + run))
  if (QPERM) for (S in SURVEYS) {
    stamp(S, ": row h = 1 with real and permuted q, both denominators")
    simq <- function(k) {
      nt <- make_pair(NETS(S, "x2")[[k]], k, "random"); set.seed(7000 + k); perm <- sample(nt$q)
      rbindlist(lapply(c("NET", "DP"), function(topo) {
        top <- nt[[topo]]; seeds <- draw_seeds(top, k, topo, "random"); W1 <- gate_matrix(top, 1)
        ctx <- build_exposure_ctx(top, k, as.integer(topo == "DP"), base_cd)
        rbindlist(lapply(LAMS, function(l) rbindlist(lapply(c("real", "perm"), function(qc) rbindlist(lapply(c(FALSE, TRUE), function(dopen)
          data.table(survey = S, run = k, topo = topo, lambda = l, q = qc, denom = if (dopen) "open" else "all", h = 1, G = GS,
                     n_adopt = run_condition(top, W1, ctx, base_cd$base, if (qc == "real") nt$q else perm, seeds, k, l, topo, 1, GS,
                                             denom_open = dopen)[, "num_adopters"])))))))
      }))
    }
    r <- rbindlist(mclapply(RUNS(S), simq, mc.cores = NCORE)); f <- file.path(OUT, "cells", sprintf("qperm_%s.rds", S))
    if (file.exists(f)) { old <- readRDS(f); r <- rbind(old[!round(lambda, 6) %in% round(LAMS, 6)], r) }
    saveRDS(r, f)
  }
  if (QPLANE) for (S in SURVEYS) {
    stamp(S, ": whole plane with permuted q, both denominators")
    simp <- function(k) {
      nt <- make_pair(NETS(S, "x2")[[k]], k, "random"); set.seed(7000 + k); perm <- sample(nt$q)
      rbindlist(lapply(c("NET", "DP"), function(topo) {
        top <- nt[[topo]]; seeds <- draw_seeds(top, k, topo, "random"); W <- gate_matrix(top, HS)
        ctx <- build_exposure_ctx(top, k, as.integer(topo == "DP"), base_cd)
        rbindlist(lapply(LAMS, function(l) rbindlist(lapply(c(FALSE, TRUE), function(dopen)
          data.table(survey = S, run = k, topo = topo, lambda = l, denom = if (dopen) "open" else "all",
                     h = rep(HS, each = length(GS)), G = rep(GS, length(HS)),
                     n_adopt = run_condition(top, W, ctx, base_cd$base, perm, seeds, k, l, topo, HS, GS, denom_open = dopen)[, "num_adopters"])))))
      }))
    }
    r <- rbindlist(mclapply(RUNS(S), simp, mc.cores = NCORE)); f <- file.path(OUT, "cells", sprintf("qpermplane_%s.rds", S))
    if (file.exists(f)) { old <- readRDS(f); r <- rbind(old[!round(lambda, 6) %in% round(LAMS, 6)], r) }
    saveRDS(r, f)
  }
  stamp("sweep done")
}

# ============================================ LOAD EVERYTHING ===============================================
cf <- list.files(file.path(OUT, "cells"), pattern = "^(GSS|ATP|GSS14|ELSOC)_x[0-9]+_[a-z]+\\.rds$", full.names = TRUE)
CELLS <- rbindlist(lapply(cf, readRDS))
CELLS[, `:=`(lambda = round(lambda, 6), h = round(h, 6), G = round(G, 6))]
N_NODES <- 1000
stopifnot(all(vapply(SURVEYS, function(S) vcount(NETS(S, "x2")[[1]]) == N_NODES, TRUE)))
stamp(sprintf("loaded %s simulations from %d cell files", format(nrow(CELLS), big.mark = ","), length(cf)))

# =========================================== CHECKS (after the sweep) =======================================
if (!SKIP_CHECKS) {
  # [d] "all" = the sweep of 05, every cell
  n_d <- 0L; s_d <- 0L
  for (key in unique(CELLS[, paste(survey, level, seeding)])) {
    kk <- strsplit(key, " ")[[1]]; S <- kk[1]; L <- kk[2]; sd <- kk[3]
    mine <- CELLS[survey == S & level == L & seeding == sd & denom == "all"]
    for (src in c("main", "lambda_wide")) {
      f <- sprintf("output/05_unified_diffusion/%s_%s/%sunified_premium_results_%s.csv", S, L, if (src == "main") "" else "lambda_wide/", sd)
      if (!file.exists(f)) next
      sw <- fread(f, select = c("topology", "lambda", "run_id", "social_distance_h", "innovation_iul_Gamma", "num_adopters"))
      sw[, `:=`(lambda = round(lambda, 6), h = round(social_distance_h, 6), G = round(innovation_iul_Gamma, 6))]
      m <- merge(mine, sw, by.x = c("topo", "lambda", "run", "h", "G"), by.y = c("topology", "lambda", "run_id", "h", "G"))
      if (!nrow(m)) next
      n_d <- n_d + nrow(m); s_d <- s_d + sum(m$n_adopt == m$num_adopters)
    }
  }
  n_mine <- CELLS[denom == "all", .N]
  okd <- add_check("d", sprintf("denominator 'all' recomputed = the sweep of 05, cells (%d of the %d simulations have a 05 counterpart)", n_d, n_mine), s_d, n_d)
  # [e] lambda = 0: identical denominators
  if (any(CELLS$lambda == 0)) {
    w0 <- dcast(CELLS[lambda == 0], survey + level + seeding + run + topo + h + G ~ denom, value.var = "n_adopt")
    add_check("e", "lambda = 0: open = all, cells", sum(w0$open == w0$all), nrow(w0))
  }
  # [c2] cells at h = 1 whose coins opened every tie: open = all (= 05 by [d])
  n_c2 <- 0L; s_c2 <- 0L; n_try <- 0L
  for (S in intersect(SURVEYS, unique(CELLS$survey))) {
    sub <- CELLS[survey == S & level == "x2" & seeding == "random" & h == 1 & run %in% head(RUNS(S), 3)]
    if (!nrow(sub)) next
    w1 <- dcast(sub, run + topo + lambda + G ~ denom, value.var = "n_adopt")
    for (k in unique(w1$run)) {
      nt <- make_pair(NETS(S, "x2")[[k]], k, "random")
      for (tp in c("NET", "DP")) {
        x <- w1[run == k & topo == tp]
        allopen <- mapply(function(l, G) all(open_coins(nt[[tp]], 1, sim_seed_of(k, 1, G, l, tp))), x$lambda, x$G)
        n_try <- n_try + nrow(x); n_c2 <- n_c2 + sum(allopen); s_c2 <- s_c2 + sum(allopen & x$open == x$all)
      }
    }
  }
  add_check("c2", sprintf("real sweep, row h = 1, cells whose coins opened every tie (%d of %d tried): open = all", n_c2, n_try), s_c2, n_c2)
  save_checks()
  if (!okd) stop("the 'all' denominator does not reproduce 05: no analysis")
}

# =============================================== ANALYSIS ===================================================
if (!RUN_ANALYSIS) { stamp("sweep and checks saved; analysis skipped (--no-analysis)"); quit(save = "no") }
mk_idx <- function(n) { set.seed(1); matrix(sample.int(n, n * B, replace = TRUE), nrow = B) }
IDX <- mk_idx(length(unique(CELLS$run)))
bsq <- function(x) { m <- rowMeans(matrix(x[IDX], nrow = B)); c(lo = unname(quantile(m, .025)), hi = unname(quantile(m, .975))) }
lam_lab <- function(l) sprintf("%.2f", l)
# per run: plane means of NET and DP and the gap, each denominator
PR_RUN <- dcast(CELLS[, .(phi = mean(n_adopt) / N_NODES), by = .(survey, level, seeding, denom, lambda, run, topo)],
                survey + level + seeding + denom + lambda + run ~ topo, value.var = "phi")
PR_RUN[, gap := 100 * (NET - DP)]
setorder(PR_RUN, survey, level, seeding, denom, lambda, run)
lambda_means <- function(d, cols, by) {
  out <- list()
  for (rng in list(c(0.5, 1.5), c(0.5, 1.0))) {
    lams <- MAIN_GRID[MAIN_GRID >= rng[1] - 1e-9 & MAIN_GRID <= rng[2] + 1e-9]
    x <- d[round(lambda, 6) %in% round(lams, 6)]
    full <- x[, .(nl = uniqueN(lambda)), by = by][nl == length(lams)]
    if (!nrow(full)) next
    x <- merge(x, full[, ..by], by = by)
    out[[length(out) + 1]] <- x[, lapply(.SD, mean), by = c(by, "run"), .SDcols = cols][, lambda_set := sprintf("mean %.1f-%.1f", rng[1], rng[2])]
  }
  rbindlist(out)
}
# premium: wide over the two denominators, paired difference open - all
PW <- dcast(PR_RUN, survey + level + seeding + lambda + run ~ denom, value.var = c("gap", "NET", "DP"))
PW[, `:=`(d_gap = gap_open - gap_all, d_NET = 100 * (NET_open - NET_all), d_DP = 100 * (DP_open - DP_all))]
PW[, lambda_set := lam_lab(lambda)]
COLS <- c("gap_all", "gap_open", "d_gap", "NET_all", "DP_all", "NET_open", "DP_open", "d_NET", "d_DP")
PWM <- lambda_means(PW, COLS, c("survey", "level", "seeding"))
KEEP <- c("survey", "level", "seeding", "lambda_set", "run", COLS)
PALL <- rbind(PW[, ..KEEP], if (nrow(PWM)) PWM[, ..KEEP])
setorder(PALL, survey, level, seeding, lambda_set, run)
PREM <- PALL[, { a <- bsq(gap_all); b <- bsq(gap_open); d <- bsq(d_gap); dn <- bsq(d_NET); dd <- bsq(d_DP)
  .(premium_all = mean(gap_all), all_lo = a[["lo"]], all_hi = a[["hi"]],
    premium_open = mean(gap_open), open_lo = b[["lo"]], open_hi = b[["hi"]],
    delta_open_minus_all = mean(d_gap), delta_lo = d[["lo"]], delta_hi = d[["hi"]],
    delta_rel_pct = 100 * mean(d_gap) / mean(gap_all),
    phi_NET_all = 100 * mean(NET_all), phi_DP_all = 100 * mean(DP_all), phi_NET_open = 100 * mean(NET_open), phi_DP_open = 100 * mean(DP_open),
    d_phi_NET = mean(d_NET), d_phi_NET_lo = dn[["lo"]], d_phi_NET_hi = dn[["hi"]], d_phi_DP = mean(d_DP), d_phi_DP_lo = dd[["lo"]], d_phi_DP_hi = dd[["hi"]],
    runs = .N) }, by = .(survey, level, seeding, lambda = lambda_set)]
fwrite(PREM, file.path(OUT, "premium.csv"))
cat("\nPREMIUM (pp, plane mean of NET - DP; 95% run bootstrap, B = 1000) WITH EACH DENOMINATOR, AND THE PAIRED DIFFERENCE open - all:\n")
print(PREM[level == "x2" & seeding == "random", .(survey, lambda, all = sprintf("%.2f [%.2f, %.2f]", premium_all, all_lo, all_hi),
  open = sprintf("%.2f [%.2f, %.2f]", premium_open, open_lo, open_hi), delta = sprintf("%+.2f [%+.2f, %+.2f]", delta_open_minus_all, delta_lo, delta_hi),
  rel = sprintf("%+.0f%%", delta_rel_pct), NET = sprintf("%.1f -> %.1f", phi_NET_all, phi_NET_open), DP = sprintf("%.1f -> %.1f", phi_DP_all, phi_DP_open))])
if (PREM[!(level == "x2" & seeding == "random"), .N]) {
  cat("\nOther levels / seedings, lambda-mean 0.5-1.5:\n")
  print(PREM[!(level == "x2" & seeding == "random") & lambda == "mean 0.5-1.5", .(survey, level, seeding, all = sprintf("%.2f", premium_all),
    open = sprintf("%.2f [%.2f, %.2f]", premium_open, open_lo, open_hi), delta = sprintf("%+.2f [%+.2f, %+.2f]", delta_open_minus_all, delta_lo, delta_hi))])
}

# band and inflection point: statistics of the cell means; bootstrap = the same statistic on resampled runs
NR <- ncol(IDX); WB <- rbind(rep(1, NR), t(apply(IDX, 1, tabulate, nbins = NR)))     # (B + 1) x runs, row 1 = sample
first_tip <- function(P, NH, NG, HSv) {                     # P: cells (G-major: h fastest) x reps
  a <- array(P >= 0.5, c(NH, NG, ncol(P))); lead <- !a[1, , , drop = FALSE][1, , ]; n_lead <- lead + 0
  for (r in 2:NH) { lead <- lead & !a[r, , ]; n_lead <- n_lead + lead }
  hc <- HSv[pmin(n_lead + 1, NH)]; hc[n_lead >= NH] <- NA; matrix(hc, NG)
}
ci2 <- function(x) c(unname(quantile(x, .025, na.rm = TRUE)), unname(quantile(x, .975, na.rm = TRUE)))
band_rows <- list()
for (key in unique(CELLS[, paste(survey, level, seeding)])) {
  kk <- strsplit(key, " ")[[1]]
  sub <- CELLS[survey == kk[1] & level == kk[2] & seeding == kk[3]]
  per <- list()
  for (dn in c("all", "open")) for (l in sort(unique(sub$lambda))) {
    x <- sub[denom == dn & lambda == l]; setorder(x, topo, G, h, run)
    mats <- lapply(c("NET", "DP"), function(tp) matrix(x[topo == tp]$n_adopt, ncol = NR, byrow = TRUE))   # cells (G, h) x runs
    P <- lapply(mats, function(M) sweep(M %*% t(WB), 2, N_NODES * rowSums(WB), "/"))
    gap <- P[[1]] - P[[2]]; big <- gap > 0.10
    tg <- first_tip(P[[1]], length(HS), length(GS), HS); td <- first_tip(P[[2]], length(HS), length(GS), HS)
    both <- !is.na(tg) & !is.na(td); tg[!both] <- NA; td[!both] <- NA
    per[[paste(dn, l)]] <- list(dn = dn, l = l, m = rbind(band_pct = 100 * colMeans(big), band_gap_pp = 100 * colSums(gap * big) / pmax(colSums(big), 1),
      mspc_net = colMeans(tg, na.rm = TRUE), mspc_dp = colMeans(td, na.rm = TRUE), mspc_shift = colMeans(td - tg, na.rm = TRUE)))
  }
  for (dn in c("all", "open")) {
    lst <- Filter(function(z) z$dn == dn, per)
    for (z in lst) for (st in rownames(z$m)) band_rows[[length(band_rows) + 1]] <- data.table(survey = kk[1], level = kk[2], seeding = kk[3], denom = dn,
      lambda = lam_lab(z$l), stat = st, est = z$m[st, 1], lo = ci2(z$m[st, -1])[1], hi = ci2(z$m[st, -1])[2])
    lm <- Filter(function(z) round(z$l, 6) %in% round(MAIN_GRID, 6), lst)
    if (length(lm) == length(MAIN_GRID)) { mm <- Reduce(`+`, lapply(lm, `[[`, "m")) / length(lm)
      for (st in rownames(mm)) band_rows[[length(band_rows) + 1]] <- data.table(survey = kk[1], level = kk[2], seeding = kk[3], denom = dn,
        lambda = "mean 0.5-1.5", stat = st, est = mm[st, 1], lo = ci2(mm[st, -1])[1], hi = ci2(mm[st, -1])[2]) }
  }
}
BAND <- rbindlist(band_rows); fwrite(BAND, file.path(OUT, "band.csv"))
cat("\nBAND (gap > 10 pp: % of plane, mean gap) AND MSP_c (NET, DP, shift DP - NET), x2 random:\n")
print(dcast(BAND[level == "x2" & seeding == "random" & lambda %in% c("0.70", "1.00", "1.50", "mean 0.5-1.5")][, v := sprintf("%.3g", est)],
            survey + lambda ~ stat + denom, value.var = "v"))

# the reverse corner: the twin wins by > 2 pp with z > 3.5 across runs (as 06e/06i/06k)
wr <- dcast(CELLS, survey + level + seeding + denom + lambda + run + h + G ~ topo, value.var = "n_adopt")[, lead := 100 * (DP - NET) / N_NODES]
cell <- wr[, .(lead = mean(lead), z = mean(lead) / (sd(lead) / sqrt(.N))), by = .(survey, level, seeding, denom, lambda, h, G)][is.nan(z), z := 0]
cell[, robust := lead > 2 & z > 3.5]
CORNER <- cell[, .(plane_cells = sum(robust), plane_max_dp_lead = max(lead),
                   plane_h_range = if (any(robust)) sprintf("%.3f-%.3f", min(h[robust]), max(h[robust])) else "",
                   plane_G_range = if (any(robust)) sprintf("%.3f-%.3f", min(G[robust]), max(G[robust])) else "",
                   upper_cells = sum(robust & h >= 0.6 - 1e-9), upper_max_dp_lead = max(lead[h >= 0.6 - 1e-9]),
                   lower_cells = sum(robust & h < 0.6 - 1e-9), lower_max_dp_lead = max(lead[h < 0.6 - 1e-9]),
                   box_cells = sum(robust & h >= 0.6 - 1e-9 & G >= 0.275 - 1e-9 & G <= 0.45 + 1e-9)),
               by = .(survey, level, seeding, denom, lambda)][, lambda := lam_lab(lambda)]
fwrite(CORNER, file.path(OUT, "corner.csv"))
cat("\nREVERSE CORNER: robust cells where the twin wins (whole plane; in parentheses the largest DP lead, pp), x2 random:\n")
print(dcast(CORNER[level == "x2" & seeding == "random"][, v := sprintf("%d (%.1f)", plane_cells, plane_max_dp_lead)], survey + denom ~ lambda, value.var = "v"))
cat("where (h range; Gamma range) with the open denominator:\n")
print(CORNER[level == "x2" & seeding == "random" & denom == "open" & plane_cells > 0, .(survey, lambda, plane_cells, upper_cells, lower_cells, plane_h_range, plane_G_range)])

# premium and adoption by h (mean over Gamma and runs)
PH <- dcast(CELLS[, .(phi = mean(n_adopt) / N_NODES), by = .(survey, level, seeding, denom, lambda, h, topo)],
            survey + level + seeding + denom + lambda + h ~ topo, value.var = "phi")[, gap_pp := 100 * (NET - DP)]
fwrite(PH, file.path(OUT, "premium_by_h.csv"))

# closure: x1 - x2 with each denominator (paired by run: same twin)
if (all(c("x1", "x2") %in% CELLS$level)) {
  cw <- dcast(PALL[seeding == "random"], survey + lambda_set + run ~ level, value.var = c("gap_all", "gap_open"))
  cw <- cw[!is.na(gap_all_x1) & !is.na(gap_all_x2)]
  cw[, `:=`(c_all = gap_all_x1 - gap_all_x2, c_open = gap_open_x1 - gap_open_x2)]
  CLO <- cw[, { a <- bsq(c_all); b <- bsq(c_open); d <- bsq(c_open - c_all)
    .(x2_all = mean(gap_all_x2), x1_minus_x2_all = mean(c_all), all_lo = a[["lo"]], all_hi = a[["hi"]],
      x2_open = mean(gap_open_x2), x1_minus_x2_open = mean(c_open), open_lo = b[["lo"]], open_hi = b[["hi"]],
      diff = mean(c_open - c_all), diff_lo = d[["lo"]], diff_hi = d[["hi"]], runs = .N) }, by = .(survey, lambda = lambda_set)]
  fwrite(CLO, file.path(OUT, "closure.csv"))
  cat("\nCLOSURE: premium x1 - x2 (pp) with each denominator (positive = the extra triangles subtract):\n")
  print(CLO[lambda %in% c("0.70", "1.00", "1.50", "mean 0.5-1.5"), .(survey, lambda, all = sprintf("%+.2f [%+.2f, %+.2f]", x1_minus_x2_all, all_lo, all_hi),
    open = sprintf("%+.2f [%+.2f, %+.2f]", x1_minus_x2_open, open_lo, open_hi), rel_open = sprintf("%.0f%%", 100 * x1_minus_x2_open / (x2_open + x1_minus_x2_open)))])
}

# seedings
if (uniqueN(CELLS[level == "x2"]$seeding) > 1) {
  cat("\nSEEDINGS, x2, lambda-mean 0.5-1.5 (pp):\n")
  print(dcast(PREM[level == "x2" & lambda == "mean 0.5-1.5"][, v := sprintf("%.2f / %.2f (%+.2f)", premium_all, premium_open, delta_open_minus_all)],
              survey ~ seeding, value.var = "v"))
}

# row h = 1 with permuted q: the three channels with each denominator
qf <- list.files(file.path(OUT, "cells"), pattern = "^qperm_.*\\.rds$", full.names = TRUE)
if (length(qf)) {
  Q <- rbindlist(lapply(qf, readRDS))[, `:=`(lambda = round(lambda, 6), G = round(G, 6))]
  chk <- merge(Q[q == "real"], CELLS[level == "x2" & seeding == "random" & h == 1], by = c("survey", "run", "topo", "lambda", "denom", "G"))
  add_check("q1", "row h = 1, real q of the permutation run = the sweep", sum(chk$n_adopt.x == chk$n_adopt.y), nrow(chk))
  qr <- dcast(Q[, .(phi = mean(n_adopt) / N_NODES), by = .(survey, run, topo, lambda, q, denom)], survey + run + lambda + q + denom ~ topo, value.var = "phi")[, gap := 100 * (NET - DP)]
  qw <- dcast(qr, survey + lambda + run ~ q + denom, value.var = "gap"); setorder(qw, survey, lambda, run)
  GQ <- qw[, { r1 <- bsq(real_all); r2 <- bsq(real_open); p1 <- bsq(perm_all); p2 <- bsq(perm_open); c1 <- bsq(real_all - perm_all); c2 <- bsq(real_open - perm_open)
    .(real_all = mean(real_all), real_all_lo = r1[["lo"]], real_all_hi = r1[["hi"]], real_open = mean(real_open), real_open_lo = r2[["lo"]], real_open_hi = r2[["hi"]],
      perm_all = mean(perm_all), perm_all_lo = p1[["lo"]], perm_all_hi = p1[["hi"]], perm_open = mean(perm_open), perm_open_lo = p2[["lo"]], perm_open_hi = p2[["hi"]],
      cons_all = mean(real_all - perm_all), cons_all_lo = c1[["lo"]], cons_all_hi = c1[["hi"]], cons_open = mean(real_open - perm_open), cons_open_lo = c2[["lo"]], cons_open_hi = c2[["hi"]],
      max_abs_open_minus_all = max(abs(c(real_open - real_all, perm_open - perm_all)))) }, by = .(survey, lambda)][, lambda := lam_lab(lambda)]
  fwrite(GQ, file.path(OUT, "gate_open_qperm.csv"))
  cat("\nROW h = 1 (gate fully open): premium with real q / permuted q / real - permuted (consolidation), each denominator (pp):\n")
  print(GQ[lambda %in% c("0.70", "1.00", "1.50"), .(survey, lambda, all = sprintf("%.2f / %.2f / %.2f", real_all, perm_all, cons_all),
    open = sprintf("%.2f / %.2f / %.2f", real_open, perm_open, cons_open), max_abs_open_minus_all = round(max_abs_open_minus_all, 3))])
  save_checks()
}

# whole plane with permuted q: consolidation with each denominator, and is the corner consolidation?
qpf <- list.files(file.path(OUT, "cells"), pattern = "^qpermplane_.*\\.rds$", full.names = TRUE)
if (length(qpf)) {
  QP <- rbindlist(lapply(qpf, readRDS))[, `:=`(lambda = round(lambda, 6), h = round(h, 6), G = round(G, 6), q = "perm")]
  RP <- CELLS[level == "x2" & seeding == "random" & lambda %in% unique(QP$lambda), .(survey, run, topo, lambda, denom, h, G, n_adopt, q = "real")]
  RP <- RP[paste(survey, lambda) %in% unique(QP[, paste(survey, lambda)])]
  AQ <- rbind(RP, QP[, .(survey, run, topo, lambda, denom, h, G, n_adopt, q)])
  gq <- dcast(AQ[, .(phi = mean(n_adopt) / N_NODES), by = .(survey, run, topo, lambda, denom, q)], survey + run + lambda + denom + q ~ topo, value.var = "phi")[, gap := 100 * (NET - DP)]
  wq <- dcast(gq, survey + lambda + run ~ q + denom, value.var = "gap"); setorder(wq, survey, lambda, run)
  wq[, lambda_set := lam_lab(lambda)]
  QCOLS <- c("real_all", "perm_all", "real_open", "perm_open")
  wqm <- lambda_means(wq, QCOLS, "survey")
  wqa <- rbind(wq[, c("survey", "lambda_set", "run", QCOLS), with = FALSE], if (nrow(wqm)) wqm[, c("survey", "lambda_set", "run", QCOLS), with = FALSE])
  setorder(wqa, survey, lambda_set, run)
  CONS <- wqa[, { a <- bsq(real_all - perm_all); b <- bsq(real_open - perm_open); c <- bsq(perm_open - perm_all); d <- bsq((real_open - perm_open) - (real_all - perm_all))
    .(real_all = mean(real_all), perm_all = mean(perm_all), cons_all = mean(real_all - perm_all), cons_all_lo = a[["lo"]], cons_all_hi = a[["hi"]],
      real_open = mean(real_open), perm_open = mean(perm_open), cons_open = mean(real_open - perm_open), cons_open_lo = b[["lo"]], cons_open_hi = b[["hi"]],
      delta_perm = mean(perm_open - perm_all), delta_perm_lo = c[["lo"]], delta_perm_hi = c[["hi"]],
      delta_cons = mean((real_open - perm_open) - (real_all - perm_all)), delta_cons_lo = d[["lo"]], delta_cons_hi = d[["hi"]], runs = .N) },
    by = .(survey, lambda = lambda_set)]
  fwrite(CONS, file.path(OUT, "consolidation_plane.csv"))
  # cross-check with 06e (same permutation and seeds): premium with permuted q, main denominator
  f6e <- "output/06e_consolidation/premium_qperm.csv"
  if (file.exists(f6e)) {
    e6 <- fread(f6e)[cond == "perm", .(survey, lambda = lam_lab(lambda), premium_pp)]
    mm <- merge(CONS[, .(survey, lambda, perm_all)], e6, by = c("survey", "lambda"))
    add_check("q2", sprintf("whole plane, permuted q, denominator 'all' = 06e premium_qperm.csv (max |diff| %.2g pp)", if (nrow(mm)) max(abs(mm$perm_all - mm$premium_pp)) else NA),
              sum(abs(mm$perm_all - mm$premium_pp) < 1e-9), nrow(mm))
  }
  cat("\nWHOLE PLANE, q real vs permuted: premium real / permuted / real - permuted (consolidation), each denominator (pp):\n")
  print(CONS[lambda %in% c("0.70", "1.00", "1.50", "mean 0.5-1.5"), .(survey, lambda, all = sprintf("%.2f / %.2f / %+.2f", real_all, perm_all, cons_all),
    open = sprintf("%.2f / %.2f / %+.2f [%+.2f, %+.2f]", real_open, perm_open, cons_open, cons_open_lo, cons_open_hi),
    d_perm = sprintf("%+.2f [%+.2f, %+.2f]", delta_perm, delta_perm_lo, delta_perm_hi))])
  wcq <- dcast(AQ, survey + lambda + denom + q + run + h + G ~ topo, value.var = "n_adopt")[, lead := 100 * (DP - NET) / N_NODES]
  cq <- wcq[, .(lead = mean(lead), z = mean(lead) / (sd(lead) / sqrt(.N))), by = .(survey, lambda, denom, q, h, G)][is.nan(z), z := 0][, robust := lead > 2 & z > 3.5]
  CQ <- cq[, .(plane_cells = sum(robust), lower_cells = sum(robust & h < 0.6 - 1e-9), upper_cells = sum(robust & h >= 0.6 - 1e-9),
               max_dp_lead = max(lead), lower_max_dp_lead = max(lead[h < 0.6 - 1e-9])), by = .(survey, lambda, denom, q)][, lambda := lam_lab(lambda)]
  fwrite(CQ, file.path(OUT, "corner_qperm.csv"))
  cat("\nCORNER with real vs permuted q (robust cells where the twin wins: whole plane / h < 0.6; largest DP lead):\n")
  print(dcast(CQ[, v := sprintf("%d / %d (%.1f)", plane_cells, lower_cells, max_dp_lead)], survey + denom + q ~ lambda, value.var = "v"))
  save_checks()
}

# open ties without simulating: realized coins of the cells (Gamma = 0.5, lambda = 1.0), every network and h
OT_FILE <- file.path(OUT, "open_ties.csv")
if (!file.exists(OT_FILE) || TEST) {
  stamp("open ties (realized coins)")
  OT <- rbindlist(lapply(SURVEYS, function(S) rbindlist(mclapply(RUNS(S), function(k) {
    nt <- make_pair(NETS(S, "x2")[[k]], k, "random")
    rbindlist(lapply(c("NET", "DP"), function(topo) { top <- nt[[topo]]; E <- length(top$src) %/% 2L
      rbindlist(lapply(HS, function(h) { o <- open_coins(top, h, sim_seed_of(k, h, 0.5, 1.0, topo))
        dop <- tabulate(c(top$src[seq_len(E)][o], top$dst[seq_len(E)][o]), nbins = nt$n)
        data.table(survey = S, run = k, topo = topo, h = h, share_open = mean(o), expected_share = mean(sigmoid_gate(top$edge_d[seq_len(E)], h)),
                   mean_d = mean(top$deg_raw), mean_dopen = mean(dop), p_dopen0 = mean(dop == 0), p_dopen_le2 = mean(dop <= 2),
                   mean_inv_dopen = mean(1 / dop[dop > 0]), mean_inv_d = mean(1 / top$deg_raw[top$deg_raw > 0])) })) }))
  }, mc.cores = NCORE))))
  OT <- OT[, lapply(.SD, mean), by = .(survey, topo, h), .SDcols = setdiff(names(OT), c("survey", "run", "topo", "h"))]
  fwrite(OT, OT_FILE)
}
OT <- fread(OT_FILE)
cat("\nOPEN TIES (realized coins, mean of the networks): share open and mean d_open, NET vs DP:\n")
print(dcast(OT[round(h, 3) %in% round(c(0.125, 0.25, 0.375, 0.5, 0.75), 3)][, v := sprintf("%.2f / %.1f / P0 %.2f", share_open, mean_dopen, p_dopen0)],
            survey + h ~ topo, value.var = "v"))

# ================================================ FIGURES ===================================================
if (!TEST) {
  pf <- PREM[level == "x2" & seeding == "random" & !grepl("mean", lambda)]
  pf <- rbind(pf[, .(survey, lambda = as.numeric(lambda), denom = "all contacts (main)", est = premium_all, lo = all_lo, hi = all_hi)],
              pf[, .(survey, lambda = as.numeric(lambda), denom = "open ties only (netdiffuseR normalized)", est = premium_open, lo = open_lo, hi = open_hi)])
  pf[, srv := factor(SL[survey], levels = SL[intersect(names(SL), unique(survey))])]
  p <- ggplot(pf, aes(lambda, est, colour = denom, fill = denom, shape = denom)) +
    annotate("rect", xmin = 0.7, xmax = 1.5, ymin = -Inf, ymax = Inf, alpha = 0.08) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) + geom_line(linewidth = 0.55) + geom_point(size = 1.4) +
    scale_colour_manual(values = c("#2a78d6", "#eb6834"), name = "Exposure denominator") +
    scale_fill_manual(values = c("#2a78d6", "#eb6834"), name = "Exposure denominator") + scale_shape_manual(values = c(16, 17), name = "Exposure denominator") +
    facet_wrap(~ srv, nrow = 1) +
    labs(x = "λ (weight of social exposure; shaded: 0.7–1.5, the ELSOC range)", y = "premium, network − DP twin (pp)",
         title = "The structural premium with the two exposure denominators",
         subtitle = "x2 networks, base exposure, random seeding; mean over the (Γ, h) plane; 95% run bootstrap (B = 1000), 24 networks") +
    theme_bw(base_size = 8.5) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
  ggsave(file.path(FIG, "premium_by_lambda.pdf"), p, width = 8, height = 3.3, device = cairo_pdf)

  ph <- PH[level == "x2" & seeding == "random" & round(lambda, 2) %in% c(0.7, 1.0, 1.5)]
  ph <- melt(ph, id.vars = c("survey", "denom", "lambda", "h"), measure.vars = c("NET", "DP", "gap_pp"))
  ph[, srv := factor(SL[survey], levels = SL[intersect(names(SL), unique(survey))])]
  ph[, panel := factor(fifelse(variable == "gap_pp", "premium (pp)", "adoption (%)"), levels = c("adoption (%)", "premium (pp)"))]
  ph[variable != "gap_pp", value := 100 * value]
  ph[, series := factor(fifelse(variable == "gap_pp", "NET − DP", as.character(variable)), levels = c("NET", "DP", "NET − DP"))]
  ph[, den := factor(fifelse(denom == "all", "all contacts", "open ties"), levels = c("all contacts", "open ties"))]
  p2 <- ggplot(ph[lambda == 1.0], aes(h, value, colour = series, linetype = den)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_line(linewidth = 0.55) +
    scale_colour_manual(values = c(NET = "#2a78d6", DP = "#7a7a7a", "NET − DP" = "#c2185b"), name = NULL) +
    scale_linetype_manual(values = c("solid", "22"), name = "denominator") +
    facet_grid(panel ~ srv, scales = "free_y") +
    labs(x = "openness h (MSP)", y = NULL, title = "Where the denominator matters: adoption and premium by openness h (λ = 1.0)",
         subtitle = "Mean over Γ and the 24 networks, x2, random seeding") +
    theme_bw(base_size = 8.5) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
  ggsave(file.path(FIG, "premium_by_h.pdf"), p2, width = 8, height = 4.2, device = cairo_pdf)

  mp <- cell[level == "x2" & seeding == "random" & round(lambda, 2) %in% c(0.7, 1.0, 1.5)]
  mp[, `:=`(srv = factor(SL[survey], levels = SL[intersect(names(SL), unique(survey))]),
            row = factor(sprintf("%s, λ = %.1f", fifelse(denom == "all", "all", "open"), lambda)))]
  p3 <- ggplot(mp, aes(G, h, fill = -lead)) + geom_tile() +
    geom_point(data = mp[robust == TRUE], shape = 4, size = 0.5, colour = "black") +
    scale_fill_gradient2(low = "#b2182b", mid = "white", high = "#2166ac", midpoint = 0, name = "NET − DP (pp)") +
    facet_grid(row ~ srv) + labs(x = "Γ (IUL)", y = "h (MSP)", title = "NET − DP twin by cell, both denominators (x: twin ahead by > 2 pp, z > 3.5)") +
    theme_minimal(base_size = 7.5) + theme(panel.grid = element_blank())
  ggsave(file.path(FIG, "gap_maps.pdf"), p3, width = 8, height = 9, device = cairo_pdf)
}
save_checks()
stamp("saved ", OUT, if (!TEST) paste0(" and ", FIG), "; total ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
