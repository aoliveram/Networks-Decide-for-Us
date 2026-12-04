# R9. The three checks that decision X1 asks for before relaunching with the open-ties denominator (2026-12-01;
# playground/P8-manuscrito/decision_X1.md, section 4, runs 1-3). Read-only on data/ and on other outputs.
#   (1) COMBINATION: mean degree 50 (networks of R5) x gate leak 0, 0.01, 0.05, 0.10 (as R8), both denominators.
#       Fable's criterion to keep "open" as main: with <k> 50 + leak 0.05 no survey's plane CI touches 0, and with
#       leak 0.10 at most one does (any lambda of the grid 0.5-1.5, random seeding).
#   (2) THE SECOND TWIN-ADVANTAGE REGION, without simulating: robust cells (twin ahead by > 2 pp, z > 3.5 across runs,
#       as 06e/06m) in the saved cells of R8 (leaks), R5 (<k> 12, 30, 50) and (1), split into the classical corner
#       (h >= 0.6) and the low-h region (h < 0.6), lambda >= 1 and all lambda.
#   (3) COMPONENTS of the graph of ties that pass the gate, network vs twin, by h, with the frozen coins of the engine
#       (cell Gamma = 0.125, lambda = 1.0: the coins of a cell depend only on its simulation seed): giant component,
#       nodes with no eligible tie, number of components. Main networks (k = 30) and <k> 12 and 50.
# Rscript scripts/R9_open_ties_checks.R [--test]
source("scripts/R_common.R"); OUT <- out_dir("R9_open_ties_checks")
EPS <- c(0, 0.01, 0.05, 0.10)
gate_leak <- function(e) function(top, H) e + (1 - e) * gate_matrix(top, H)
k50 <- function(S) readRDS(file.path(CORR, "nets", "R5_k50", paste0(S, "_x2.rds")))
k12 <- function(S) readRDS(file.path(CORR, "nets", "R5_k12", paste0(S, "_x2.rds")))

# ---- (1) combination ---------------------------------------------------------------------------------------
R <- list()
for (S in SURVEYS) { L <- k50(S)
  for (e in EPS) { lab <- sprintf("R9 %s k50 leak%.2f", S, e)
    R[[lab]] <- run_config(lab, function(k) sim_net(L[[k]], k, gate = if (e == 0) gate_matrix else gate_leak(e)))[, `:=`(survey = S, config = sprintf("k50_leak_%.2f", e))]
    stamp(lab, " done") } }
if (!TEST) for (S in SURVEYS) {          # k50 without leak = the k50 rule run of R5, cell by cell
  a <- readRDS(file.path(CORR, "cells", sprintf("R9_%s_k50_leak0.00.rds", S))); b <- readRDS(file.path(CORR, "cells", sprintf("R5_%s_k50_rule.rds", S)))
  same <- sum(mapply(function(x, y) sum(x$arr == y$arr), a, b)); tot <- sum(sapply(a, function(x) length(x$arr)))
  message(sprintf("CHECK R9 %s k50 leak 0 = R5 k50 rule: %d of %d %s", S, same, tot, if (same == tot) "-- PASSED" else "-- FAILED")); stopifnot(same == tot) }
d <- with_means(rbindlist(R)); SU <- summarise_gap(d); fwrite(SU, file.path(OUT, "combination_premium.csv"))
PA <- paired(d, "k50_leak_0.00"); fwrite(PA, file.path(OUT, "combination_vs_no_leak.csv"))
cat("\n(1) PREMIUM, <k> = 50, plane (pp; 95% run bootstrap)\n")
for (dn in c("open", "all")) { cat("denominator:", dn, "\n")
  print(dcast(SU[denom == dn & region == "plane" & lam %in% c("mean", "0.5", "0.7", "1.0", "1.5")][, v := fp(premium, lo, hi)], survey + config ~ lam, value.var = "v")) }
G <- SU[region == "plane" & !grepl("mean", lam), .(touch0 = any(lo <= 0), min_lo = min(lo), min_premium = min(premium)), by = .(denom, config, survey)]
fwrite(G, file.path(OUT, "combination_criterion.csv"))
crit <- G[denom == "open", .(n_touch = sum(touch0)), by = config]
pass <- crit[config == "k50_leak_0.05"]$n_touch == 0 && crit[config == "k50_leak_0.10"]$n_touch <= 1
cat("\nSurveys whose plane CI touches 0 at some lambda (open):\n"); print(crit)
cat(sprintf("FABLE'S CRITERION (keep 'open' as main): %s\n", if (pass) "PASSED" else "FAILED"))
writeLines(if (pass) "PASSED" else "FAILED", file.path(OUT, "criterion.txt"))

# ---- (2) second region ---------------------------------------------------------------------------------------
CELL_G <- rep(GS, times = length(HS))
robust <- function(file) {
  L <- readRDS(file.path(CORR, "cells", file))
  A <- simplify2array(lapply(L, function(x) x$arr / x$n))          # cells x topo x lambda x denom x run
  lead <- 100 * (A[, "DP", , , , drop = FALSE] - A[, "NET", , , , drop = FALSE])
  m <- apply(lead, 1:4, mean); s <- apply(lead, 1:4, sd); z <- m / (s / sqrt(dim(A)[5])); z[!is.finite(z)] <- 0
  dn <- dimnames(A); out <- list()
  for (li in seq_along(dn[[3]])) for (di in seq_along(dn[[4]])) {
    rb <- m[, 1, li, di] > 2 & z[, 1, li, di] > 3.5
    out[[length(out) + 1]] <- data.table(file = sub("\\.rds$", "", file), lambda = as.numeric(dn[[3]][li]), denom = dn[[4]][di],
      cells_low = sum(rb & CELL_H < 0.6 - 1e-9), cells_upper = sum(rb & CELL_H >= 0.6 - 1e-9), max_lead_low = max(m[CELL_H < 0.6 - 1e-9, 1, li, di]),
      h_range_low = if (any(rb & CELL_H < 0.6)) sprintf("%.3f-%.3f", min(CELL_H[rb & CELL_H < 0.6]), max(CELL_H[rb & CELL_H < 0.6])) else "",
      G_range_low = if (any(rb & CELL_H < 0.6)) sprintf("%.3f-%.3f", min(CELL_G[rb & CELL_H < 0.6]), max(CELL_G[rb & CELL_H < 0.6])) else "")
  }
  rbindlist(out)
}
files <- grep("^(R8_|R5_.*_(k12|k30|k50)_rule|R9_)", list.files(file.path(CORR, "cells")), value = TRUE)
if (TEST) files <- head(files, 2)
RG <- rbindlist(lapply(files, robust)); fwrite(RG, file.path(OUT, "second_region_cells.csv"))
RS <- RG[, .(low_lam_ge1 = sum(cells_low[lambda >= 1 - 1e-9]), low_all = sum(cells_low), upper_lam_ge1 = sum(cells_upper[lambda >= 1 - 1e-9]),
             upper_all = sum(cells_upper), max_lead_low_lam_ge1 = max(max_lead_low[lambda >= 1 - 1e-9])), by = .(file, denom)]
fwrite(RS, file.path(OUT, "second_region_summary.csv"))
cat("\n(2) ROBUST TWIN-ADVANTAGE CELLS (summed over lambda): low = h < 0.6 (second region), upper = h >= 0.6 (classical corner)\n")
print(dcast(RS, file ~ denom, value.var = c("low_lam_ge1", "upper_lam_ge1", "low_all")))

# ---- (3) components of the eligible-tie graph ------------------------------------------------------------------
comp_one <- function(g, k, dp_from) {
  nt <- make_pair(g, k, "random", dp_from = dp_from)
  rbindlist(lapply(c("NET", "DP"), function(topo) { top <- nt[[topo]]; E <- length(top$src) %/% 2L; W <- gate_matrix(top, HS)
    rbindlist(lapply(seq_along(HS), function(hi) {
      set.seed(sim_seed_of(k, HS[hi], 0.125, 1.0, topo)); open <- runif(E) <= W[, hi]
      gg <- make_empty_graph(nt$n, directed = FALSE) + edges(rbind(top$src[seq_len(E)][open], top$dst[seq_len(E)][open]))
      cs <- components(gg)$csize; deg <- degree(gg)
      data.table(run = k, topo = topo, h = HS[hi], giant = max(cs) / nt$n, n_comp_ge2 = sum(cs >= 2), isolated = mean(deg == 0),
                 le2 = mean(deg <= 2), mean_eligible = mean(deg))
    })) }))
}
CP <- list()
for (S in SURVEYS) for (kk in c("12", "30", "50")) {
  L <- switch(kk, `12` = k12(S), `30` = nets_of(S), `50` = k50(S))
  CP[[paste(S, kk)]] <- rbindlist(mclapply(RUNS, function(k) comp_one(L[[k]], k, L[[k]]), mc.cores = NCORE))[, `:=`(survey = S, k = kk)]
  stamp("(3) ", S, " k = ", kk, " done") }
CP <- rbindlist(CP)
# check: the share of eligible ties equals 06m's open_ties.csv for k = 30 (same coins, same networks)
ot <- fread("output/06m_exposure_denominator/open_ties.csv")
mine <- CP[k == "30", .(le2 = mean(le2), iso = mean(isolated)), by = .(survey, topo, h = round(h, 6))]
chk <- merge(mine, ot[, .(survey, topo, h = round(h, 6), p_dopen_le2, p_dopen0)], by = c("survey", "topo", "h"))
cat(sprintf("\n(3) check against 06m open_ties.csv (k = 30): max |share with <= 2 eligible ties - 06m| = %.4f; isolated %.4f\n",
            max(abs(chk$le2 - chk$p_dopen_le2)), max(abs(chk$iso - chk$p_dopen0))))
CS <- CP[, .(giant = mean(giant), isolated = mean(isolated), le2 = mean(le2), n_comp_ge2 = mean(n_comp_ge2), mean_eligible = mean(mean_eligible)), by = .(survey, k, topo, h)]
fwrite(CS, file.path(OUT, "components.csv"))
cat("(3) GIANT COMPONENT OF THE ELIGIBLE-TIE GRAPH (share of nodes), network / twin, k = 30\n")
print(dcast(CS[k == "30" & round(h * 24) %in% c(2, 4, 6, 8, 12, 18)][, v := sprintf("%.2f / %.2f", giant[topo == "NET"], giant[topo == "DP"]), by = .(survey, h)][topo == "NET"],
            survey ~ round(h, 3), value.var = "v"))
stamp("R9 done")
