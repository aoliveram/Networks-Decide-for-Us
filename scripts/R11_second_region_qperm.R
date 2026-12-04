# R11. Is the SECOND twin-advantage region consolidation? (Prompt 9.1-C2, 2026-12-02; decision_X1.md section 4, run 6)
# With the open-ties denominator the twin also wins in a region of low h and low Gamma (dossier_X1 3.2), and with
# <k> 50 + gate leak the plane premium turns negative at low lambda (R9). 06m showed that shuffling q (as 06e:
# set.seed(7000 + run), same distribution, no tie to the attributes) erases most of the region, but only with random
# seeding. Here q is shuffled
#   (a) on the main networks (x2, <k> 30, no leak) with the four other seedings (central, marginal, closeness, eigen);
#   (b) on the combination of R9: <k> 50 (networks of R5) x leak 0.05 and 0.10, random seeding.
# Both denominators. Real q is read, not rerun: (a) from the sweeps of 05 (all: <SET>/, open: <SET>/denom_open/),
# (b) from the saved cells of R9. Same networks, twins, seeds and coins: real vs shuffled is paired by run.
# Robust cell: the twin ahead by > 2 pp with z > 3.5 across the 24 runs (06e, 06m, R9). Second region = h < 0.6;
# classical corner = h >= 0.6.
# Outputs: output/R11_second_region_qperm/{corner.csv, premium.csv, premium_diff.csv, checks.csv}
# Rscript scripts/R11_second_region_qperm.R [--parts=a,b] [--surveys=GSS,...] [--cores=4] [--test]
#   a subset of parts or surveys writes <file>_<parts>_<surveys>.csv; the shuffled cells are kept in playground and reused,
#   so the final run with every part and survey only reads them.
source("scripts/R_common.R"); OUT <- out_dir("R11_second_region_qperm")
a <- grep("^--cores=", ARGS, value = TRUE); if (length(a)) NCORE <- as.integer(sub(".*=", "", a))
a <- grep("^--parts=", ARGS, value = TRUE); PARTS <- if (length(a)) strsplit(sub(".*=", "", a), ",")[[1]] else c("a", "b")
a <- grep("^--surveys=", ARGS, value = TRUE); if (length(a)) SURVEYS <- strsplit(sub(".*=", "", a), ",")[[1]]
OUTF <- function(f) file.path(OUT, if (length(PARTS) == 1 || length(SURVEYS) < 4) sub("\\.csv$", sprintf("_%s_%s.csv", paste(PARTS, collapse = ""), paste(SURVEYS, collapse = "-")), f) else f)
SEEDS4 <- c("central", "marginal", "closeness", "eigen"); EPS <- c(0.05, 0.10)
CELL_G <- rep(GS, times = length(HS))
perm_q <- function(g, k) { set.seed(7000 + k); sample(V(g)$mur_score) }
gate_leak <- function(e) function(top, H) e + (1 - e) * gate_matrix(top, H)
k50 <- function(S) readRDS(file.path(CORR, "nets", "R5_k50", paste0(S, "_x2.rds")))
lab_file <- function(label) file.path(CORR, "cells", paste0(gsub("[^A-Za-z0-9_.-]", "_", label), ".rds"))
CHK <- list()
# the shuffled-q runs of one configuration (cells kept in playground, reused if present)
perm_runs <- function(label, f) {
  if (!TEST && file.exists(lab_file(label))) return(readRDS(lab_file(label)))
  L <- mclapply(RUNS, function(k) tryCatch(f(k), error = function(e) paste("ERROR", conditionMessage(e))), mc.cores = NCORE, mc.preschedule = FALSE)
  bad <- Filter(function(x) !is.list(x), L); if (length(bad)) stop(label, ": ", bad[[1]])
  if (!TEST) saveRDS(L, lab_file(label)); L
}
# real q of a 05 sweep as arrays like sim_net: cells x topo x lambda x denom, one per run
real_05 <- function(S, sd) {
  rd <- function(dn) { f <- file.path("output/05_unified_diffusion", paste0(S, "_x2"), if (dn == "open") "denom_open" else "",
                                      paste0("unified_premium_results_", sd, ".csv"))
    if (!file.exists(f)) stop("missing ", f)
    fread(f, select = c("topology", "lambda", "run_id", "social_distance_h", "innovation_iul_Gamma", "num_adopters"))[order(run_id, topology, lambda, social_distance_h, innovation_iul_Gamma)] }
  D <- list(all = rd("all"), open = rd("open"))
  lapply(RUNS, function(k) { arr <- array(0L, c(length(CELL_H), 2L, length(LAMS), 2L), list(NULL, c("NET", "DP"), sprintf("%.2f", LAMS), c("all", "open")))
    for (dn in c("all", "open")) for (tp in c("NET", "DP")) for (l in LAMS) {
      x <- D[[dn]][run_id == k & topology == tp & abs(lambda - l) < 1e-9]$num_adopters; stopifnot(length(x) == length(CELL_H))
      arr[, tp, sprintf("%.2f", l), dn] <- x }
    list(arr = arr, n = 1000) })
}
# robust twin-advantage cells and plane premium from a list of runs (real or shuffled)
corner_of <- function(L, tag) {
  A <- simplify2array(lapply(L, function(x) x$arr / x$n)); dn <- dimnames(A)
  lead <- 100 * (A[, "DP", , , , drop = FALSE] - A[, "NET", , , , drop = FALSE])
  m <- apply(lead, 1:4, mean); s <- apply(lead, 1:4, stats::sd); z <- m / (s / sqrt(dim(A)[5])); z[!is.finite(z)] <- 0
  rbindlist(lapply(seq_along(dn[[3]]), function(li) rbindlist(lapply(seq_along(dn[[4]]), function(di) {
    rb <- m[, 1, li, di] > 2 & z[, 1, li, di] > 3.5; lo <- CELL_H < 0.6 - 1e-9
    data.table(tag, lambda = as.numeric(dn[[3]][li]), denom = dn[[4]][di], cells_low = sum(rb & lo), cells_upper = sum(rb & !lo),
               max_lead_low = max(m[lo, 1, li, di]), max_lead_upper = max(m[!lo, 1, li, di]),
               h_low = if (any(rb & lo)) sprintf("%.3f-%.3f", min(CELL_H[rb & lo]), max(CELL_H[rb & lo])) else "",
               G_low = if (any(rb & lo)) sprintf("%.3f-%.3f", min(CELL_G[rb & lo]), max(CELL_G[rb & lo])) else "") }))))
}
gap_runs <- function(L, tag) rbindlist(lapply(seq_along(L), function(j) { a <- L[[j]]$arr / L[[j]]$n; dn <- dimnames(a)
  rbindlist(lapply(dn[[4]], function(d) rbindlist(lapply(dn[[3]], function(l) rbindlist(lapply(names(REG), function(r) { mm <- REG[[r]]
    data.table(tag, run = j, denom = d, lambda = as.numeric(l), region = r, NET = 100 * mean(a[mm, "NET", l, d]), DP = 100 * mean(a[mm, "DP", l, d])) }))))))
}))[, gap := NET - DP][]
COR <- list(); GAP <- list()
add <- function(L_real, L_perm, ...) {
  tg <- data.table(...)
  COR[[length(COR) + 1]] <<- rbind(corner_of(L_real, cbind(tg, q = "real")), corner_of(L_perm, cbind(tg, q = "perm")))
  GAP[[length(GAP) + 1]] <<- rbind(gap_runs(L_real, cbind(tg, q = "real")), gap_runs(L_perm, cbind(tg, q = "perm")))
}

# ---- (a) main networks, four seedings ---------------------------------------------------------------------------
if ("a" %in% PARTS) for (S in SURVEYS) { L0 <- nets_of(S)
  for (sd in SEEDS4) {
    real <- real_05(S, sd)
    # check: sim_net with this seeding and real q reproduces the sweep of 05 (both denominators), networks 1-2
    ck <- lapply(1:2, function(k) sim_net(L0[[k]], k, seeding = sd))
    same <- sum(mapply(function(x, y) sum(x$arr == y$arr), ck, real[1:2])); tot <- sum(sapply(ck, function(x) length(x$arr)))
    CHK[[length(CHK) + 1]] <- data.table(check = sprintf("sim_net(seeding = %s) = 05 sweeps, %s, runs 1-2, both denominators", sd, S), same = same, total = tot)
    message(sprintf("CHECK %s %s: sim_net = 05 (all and open) in %d of %d cells %s", S, sd, same, tot, if (same == tot) "-- PASSED" else "-- FAILED")); stopifnot(same == tot)
    lab <- sprintf("R11 %s x2 %s qperm", S, sd)
    perm <- perm_runs(lab, function(k) sim_net(L0[[k]], k, seeding = sd, q = perm_q(L0[[k]], k)))
    add(real, perm, survey = S, config = "k30_leak0", seeding = sd); stamp("(a) ", S, " ", sd, " done")
  }
}
# ---- (b) <k> 50 x leak, random seeding ---------------------------------------------------------------------------
if ("b" %in% PARTS) for (S in SURVEYS) { L50 <- k50(S)
  for (e in EPS) {
    real <- readRDS(file.path(CORR, "cells", sprintf("R9_%s_k50_leak%.2f.rds", S, e)))
    lab <- sprintf("R11 %s k50 leak%.2f qperm", S, e)
    if (TEST) real <- lapply(real[RUNS], function(x) { x$arr <- x$arr[, , sprintf("%.2f", LAMS), , drop = FALSE]; x })
    perm <- perm_runs(lab, function(k) sim_net(L50[[k]], k, gate = gate_leak(e), q = perm_q(L50[[k]], k)))
    add(real, perm, survey = S, config = sprintf("k50_leak%.2f", e), seeding = "random"); stamp("(b) ", S, " leak ", e, " done")
  }
}
if (length(CHK)) fwrite(rbindlist(CHK)[, passed := same == total], OUTF("checks.csv"))
CO <- rbindlist(COR); fwrite(CO, OUTF("corner.csv"))
d <- with_means(rbindlist(GAP)); SU <- summarise_gap(d, c("survey", "config", "seeding", "q", "denom", "region", "lam")); fwrite(SU, OUTF("premium.csv"))
w <- dcast(d, survey + config + seeding + denom + region + lam + run ~ q, value.var = "gap"); setorder(w, run)
DF <- w[, { b <- bci(real - perm); .(real = mean(real), perm = mean(perm), consolidation = b[1], lo = b[2], hi = b[3], runs = .N) }, by = .(survey, config, seeding, denom, region, lam)]
fwrite(DF, OUTF("premium_diff.csv"))

cat("\nROBUST TWIN-ADVANTAGE CELLS, open ties, summed over lambda 0.5-1.5: second region h < 0.6 (all lambda / lambda >= 1) | corner h >= 0.6\n")
S1 <- CO[denom == "open", .(low_all = sum(cells_low), low_ge1 = sum(cells_low[lambda >= 1 - 1e-9]), upper = sum(cells_upper),
                            max_low = max(max_lead_low)), by = .(survey, config, seeding, q)]
print(dcast(S1[, v := sprintf("%d / %d | %d (max %.1f)", low_all, low_ge1, upper, max_low)], survey + config + seeding ~ q, value.var = "v"))
cat("\nSAME, all contacts\n")
S2 <- CO[denom == "all", .(low_all = sum(cells_low), upper = sum(cells_upper)), by = .(survey, config, seeding, q)]
print(dcast(S2[, v := sprintf("%d | %d", low_all, upper)], survey + config + seeding ~ q, value.var = "v"))
cat("\nPLANE PREMIUM (pp), real / shuffled q, open ties: lambda 0.5, 0.7, 1.0 and mean 0.5-1.5\n")
print(dcast(DF[denom == "open" & region == "plane" & lam %in% c("0.5", "0.7", "1.0", "mean")][, v := sprintf("%.2f / %.2f", real, perm)],
            survey + config + seeding ~ lam, value.var = "v"))
cat("\nMINIMUM PLANE PREMIUM OVER LAMBDA (pp, open ties), real vs shuffled q, with the CI of the minimum lambda\n")
MN <- SU[denom == "open" & region == "plane" & !grepl("mean", lam), .SD[which.min(premium)], by = .(survey, config, seeding, q)]
print(dcast(MN[, v := sprintf("%.2f [%.2f, %.2f] at %s", premium, lo, hi, lam)], survey + config + seeding ~ q, value.var = "v"))
stamp("R11 done")
