# R13. ANCHORED denominator (user's proposal, 2026-12-03; playground/P8-manuscrito/maestro.md, X9).
# With "open" the exposure is E_i = a_i / d_i^open, and d_i^open changes between the network and its twin (the twin has far fewer
# ties that pass the gate, so one similar adopter weighs more). ANCHORED keeps, in BOTH topologies, the denominator that person has in
# the OBSERVED network in the same simulation cell: E_i = a_i / D_i, D_i = ties of i that pass the gate in the network (same frozen
# coins as 05: set.seed(sim_seed_of(run, h, Gamma, lambda, "NET"))). In the network it IS "open"; in the twin only the numerator moves.
# Any fixed denominator turns the rule into a count requirement, a_i >= tau_i D_i ("all" is the case D_i = degree).
# Conventions: D_i = 0 (no eligible tie in the network) -> D_i = 1 (needs one adopter if tau_i <= 1); E may exceed 1 in the twin.
# Implementation: run_exposure_grid(..., denom_fix = D) (05_unified_engine.cpp; empty by default, so nothing else changes), one call
# per cell (as 06k part b). A first version rescaled q instead and differed from "open" in 0.7-1.8% of the network's cells (exact
# ties a_i = tau_i D_i resolved by rounding): hence the engine option. CHECK: the network side equals the 05 sweep with --denom=open cell by cell (k = 30) and
# R9's open cells (k = 50 + leak).
# Configurations: k30 (main networks) and <k> 50 with gate leak 0, 0.05, 0.10 (R9 networks); x2, random seeding, 24 runs, grid of 05.
# Outputs: output/R13_anchored_denominator/{premium, paired, second_region, diagnostics, checks}.csv; cells (not tracked) in
# playground/P8-manuscrito/corridas/cells/R13_<S>_<config>.rds. Rscript scripts/R13_anchored_denominator.R [--test] [--configs=k30,...]
source("scripts/R_common.R"); OUT <- out_dir("R13_anchored_denominator")
a <- grep("^--configs=", ARGS, value = TRUE)
CONFIGS <- if (length(a)) strsplit(sub(".*=", "", a), ",")[[1]] else c("k30", "k50_leak0.00", "k50_leak0.05", "k50_leak0.10")
gate_leak <- function(e) function(top, H) e + (1 - e) * gate_matrix(top, H)
cfg <- function(S, cf) {
  if (cf == "k30") return(list(nets = nets_of(S), gate = gate_matrix, ref = sprintf("R5_%s_k30_rule.rds", S)))
  e <- as.numeric(sub("k50_leak", "", cf))
  list(nets = readRDS(file.path(CORR, "nets", "R5_k50", paste0(S, "_x2.rds"))), gate = if (e == 0) gate_matrix else gate_leak(e),
       ref = sprintf("R9_%s_k50_leak%.2f.rds", S, e))
}
DIAG_G <- 0.125; DIAG_L <- 1.0                                  # cell for the denominator diagnostics (as R9)

anchored_run <- function(g, k, gate) {
  nt <- make_pair(g, k, "random"); q <- nt$q; n <- nt$n
  tops <- list(NET = nt$NET, DP = nt$DP); E <- length(nt$NET$src) %/% 2L
  W <- lapply(tops, gate, H = HS)
  seeds <- lapply(c(NET = "NET", DP = "DP"), function(tp) draw_seeds(tops[[tp]], k, tp, "random"))
  ctx <- lapply(c(NET = "NET", DP = "DP"), function(tp) build_exposure_ctx(tops[[tp]], k, as.integer(tp == "DP"), base_cd))
  kdeg <- lapply(tops, function(t) tabulate(t$dst, n))
  stopifnot(identical(kdeg$NET, kdeg$DP))
  open_deg <- function(tp, hi, G, l) { set.seed(sim_seed_of(k, HS[hi], G, l, tp)); o <- runif(E) <= W[[tp]][, hi]
    tabulate(c(tops[[tp]]$src[seq_len(E)][o], tops[[tp]]$dst[seq_len(E)][o]), n) }
  arr <- array(0L, c(length(CELL_H), 2L, length(LAMS), 1L), list(NULL, c("NET", "DP"), sprintf("%.2f", LAMS), "anchored"))
  diag <- list()
  for (li in seq_along(LAMS)) { l <- LAMS[li]
    for (hi in seq_along(HS)) for (gi in seq_along(GS)) { G <- GS[gi]; D <- open_deg("NET", hi, G, l); Df <- pmax(D, 1L)
      for (tp in c("NET", "DP")) { top <- tops[[tp]]; S <- ctx[[tp]][[base_cd$base$circles]]; P <- ctx[[tp]][[paste0("pairs_", base_cd$base$pairs)]]
        r <- run_exposure_grid(top$src, top$dst, W[[tp]][, hi, drop = FALSE], S$slot, S$slot_n, S$slot_ego, 0, 0, P$tri_ptr, P$tri_f, 0, P$eN,
                               q, G, l, as.integer(seeds[[tp]]), matrix(as.integer(sim_seed_of(k, HS[hi], G, l, tp)), 1, 1), 5000L, FALSE,
                               as.numeric(Df))
        arr[(hi - 1L) * length(GS) + gi, tp, li, 1L] <- r[1, "num_adopters"] }
      if (abs(l - DIAG_L) < 1e-9 && abs(G - DIAG_G) < 1e-9) { Dd <- open_deg("DP", hi, G, l)
        diag[[length(diag) + 1L]] <- data.table(run = k, h = HS[hi], D_net = mean(D), d_dp = mean(Dd), D0 = mean(D == 0),
                                                 dp_gt_net = mean(Dd > D), dp_le2 = mean(Dd <= 2), net_le2 = mean(D <= 2)) } } }
  list(arr = arr, n = n, diag = rbindlist(diag))
}

CHK <- list(); PR <- list(); DG <- list(); RG <- list()
robust_cells <- function(A3, lab) {                               # A3: cells x topo x lambda x run (shares); as R9 part 2
  lead <- 100 * (A3[, "DP", , , drop = FALSE] - A3[, "NET", , , drop = FALSE])
  m <- apply(lead, c(1, 3), mean); s <- apply(lead, c(1, 3), sd); z <- m / (s / sqrt(dim(A3)[4])); z[!is.finite(z)] <- 0
  rbindlist(lapply(seq_len(dim(m)[2]), function(li) { rb <- m[, li] > 2 & z[, li] > 3.5
    data.table(denom = lab, lambda = as.numeric(dimnames(A3)[[3]][li]), second = sum(rb & CELL_H < 0.6 - 1e-9), classic = sum(rb & CELL_H >= 0.6 - 1e-9),
               max_lead = max(m[, li])) }))
}
for (S in SURVEYS) for (cf in CONFIGS) {
  C <- cfg(S, cf); lab <- sprintf("R13 %s %s", S, cf)
  L <- mclapply(RUNS, function(k) tryCatch(anchored_run(C$nets[[k]], k, C$gate), error = function(e) paste("ERROR", conditionMessage(e))),
                mc.cores = NCORE, mc.preschedule = FALSE)
  bad <- Filter(function(x) !is.list(x), L); if (length(bad)) stop(lab, ": ", bad[[1]])
  if (!TEST) saveRDS(L, file.path(CORR, "cells", sprintf("R13_%s_%s.rds", S, cf)))
  ref <- readRDS(file.path(CORR, "cells", C$ref))
  # check: network side = open, cell by cell
  same <- 0L; tot <- 0L
  for (j in seq_along(RUNS)) for (l in sprintf("%.2f", LAMS)) { x <- L[[j]]$arr[, "NET", l, "anchored"]; y <- ref[[RUNS[j]]]$arr[, "NET", l, "open"]
    same <- same + sum(x == y); tot <- tot + length(x) }
  CHK[[lab]] <- data.table(survey = S, config = cf, same = same, total = tot)
  message(sprintf("CHECK %s: network anchored = open in %d of %d cells %s", lab, same, tot, if (same == tot) "-- PASSED" else "-- MISMATCH"))
  # three denominators in one table, per run and region
  rows <- list()
  for (j in seq_along(RUNS)) { a <- ref[[RUNS[j]]]$arr / ref[[RUNS[j]]]$n; b <- L[[j]]$arr / L[[j]]$n
    for (dn in c("all", "open", "anchored")) { x <- if (dn == "anchored") b[, , , "anchored"] else a[, , sprintf("%.2f", LAMS), dn]
      for (li in seq_along(LAMS)) for (r in names(REG)) { m <- REG[[r]]
        rows[[length(rows) + 1L]] <- data.table(survey = S, config = cf, run = RUNS[j], denom = dn, lambda = LAMS[li], region = r,
                                                NET = 100 * mean(x[m, "NET", li]), DP = 100 * mean(x[m, "DP", li])) } } }
  d <- rbindlist(rows)[, gap := NET - DP]
  PR[[lab]] <- d
  DG[[lab]] <- rbindlist(lapply(L, `[[`, "diag"))[, .(D_net = mean(D_net), d_dp = mean(d_dp), D0 = mean(D0), dp_gt_net = mean(dp_gt_net),
                                                      dp_le2 = mean(dp_le2), net_le2 = mean(net_le2)), by = h][, `:=`(survey = S, config = cf)]
  for (dn in c("all", "open", "anchored")) {
    A3 <- simplify2array(lapply(seq_along(RUNS), function(j) if (dn == "anchored") L[[j]]$arr[, , , 1] / L[[j]]$n else ref[[RUNS[j]]]$arr[, , sprintf("%.2f", LAMS), dn] / ref[[RUNS[j]]]$n))
    RG[[paste(lab, dn)]] <- robust_cells(A3, dn)[, `:=`(survey = S, config = cf)] }
  stamp(lab, " done")
}
CH <- rbindlist(CHK); fwrite(CH, file.path(OUT, "checks.csv"))
d <- with_means(rbindlist(PR)); SU <- summarise_gap(d); fwrite(SU, file.path(OUT, "premium.csv"))
PA <- rbindlist(lapply(c("all", "open"), function(ref) {
  x <- d[denom %in% c(ref, "anchored")][, config2 := config][, config := denom]
  paired(x, ref, by = c("survey", "config2", "region", "lam"))[, ref := ref] }))
fwrite(PA, file.path(OUT, "paired.csv"))
RGt <- rbindlist(RG); fwrite(RGt, file.path(OUT, "second_region.csv"))
DGt <- rbindlist(DG); fwrite(DGt, file.path(OUT, "diagnostics.csv"))
cat("\nCHECKS (network side = open):\n"); print(CH)
cat("\nPREMIUM, plane (pp; 95% run bootstrap): all / open / anchored\n")
print(dcast(SU[region == "plane" & lam %in% c("mean", "0.5", "1.0", "1.5")][, v := fp(premium, lo, hi)], survey + config + lam ~ denom, value.var = "v"))
cat("\nADOPTION (plane, lambda mean): NET and DP by denominator\n")
print(dcast(SU[region == "plane" & lam == "mean"], survey + config ~ denom, value.var = c("NET", "DP"), fun.aggregate = function(x) round(x, 2)))
cat("\nPAIRED anchored - ref (plane, lambda mean)\n"); print(PA[region == "plane" & lam == "mean", .(survey, config2, ref, d_gap = fp(d_gap, lo, hi), d_DP = fp(d_DP, DP_lo, DP_hi))])
cat("\nROBUST TWIN-ADVANTAGE CELLS, summed over lambda (second h < 0.6 / classic h >= 0.6; lambda >= 1 in brackets)\n")
print(dcast(RGt[, .(v = sprintf("%d / %d [%d / %d]", sum(second), sum(classic), sum(second[lambda >= 1 - 1e-9]), sum(classic[lambda >= 1 - 1e-9]))), by = .(survey, config, denom)],
            survey + config ~ denom, value.var = "v"))
cat("\nDIAGNOSTICS (cell Gamma 0.125, lambda 1.0), selected h\n")
print(DGt[round(h * 24) %in% c(2, 4, 6, 12, 18)], digits = 3)
stamp("R13 done")
