# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# HOW MANY TIES DOES THE GATE LEAVE OPEN? 06l_open_ties.R  (Prompt 7c, 2026-11-17; from the two checks of
# the 7a in playground/P7-paper/checks/, now with the 24 networks of each survey). No simulation.
#
# (1) open_ties.csv: the expected share of ties that the similarity gate opens, sigmoid((h - d)/0.02)
#     averaged over the ties (= the mean of the frozen coin), in each x2 network (NET) and in ITS DP
#     twin, the same twin the sweep uses (make_pair() of 05_unified_engine.R: set.seed(500000 + k),
#     20 m degree-preserving swaps from the x2 network). Mean over the 24 networks and 2.5-97.5% of the
#     networks, at every h of the engine grid plus the tipping points of 06b (open_ties_at_tipping.csv).
# (2) gate_open.csv: the premium (NET - DP, pp) in the row h = 1 of the plane (gate fully open: every
#     contact counts), random seeding, base exposure, x2, from the main sweep of 05; bootstrap of runs
#     (B = 1000) as in 06b. With q = "c09_perm" (ELSOC only) the same row with the permuted aversion of
#     06i (output/06i_q_format/cells.rds, the only saved cells with permuted q): if the open-gate premium
#     vanishes there, it is consolidation, not topology.
#
# Run from the repo root: Rscript scripts/06l_open_ties.R   (~2 min)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
source("scripts/05_unified_engine.R")
suppressMessages(library(data.table))
OUT <- "output/06l_open_ties"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SURVEYS <- c("GSS", "ATP", "GSS14", "ELSOC")
TIP <- rbindlist(lapply(SURVEYS, function(s) fread(sprintf("output/06b_premium_bootstrap/%s_x2/premium_bootstrap_band.csv", s))[
  variant == "random" & lambda == "mean" & stat %in% c("mspc_net", "mspc_dp"), .(survey = s, stat, h = est)]))
H <- sort(unique(round(c(seq(0, 1, 1 / 24), 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.75, TIP$h), 6)))

# ---- (1) open ties ------------------------------------------------------------------------------
res <- list()
for (s in SURVEYS) {
  nets <- readRDS(sprintf("data/02_calibrated_networks/%s_x2.rds", s))
  for (k in seq_along(nets)) {
    g <- nets[[k]]; pr <- make_pair(g, k)
    dn <- pr$NET$edge_d[seq_len(ecount(g))]; dd <- pr$DP$edge_d[seq_len(ecount(g))]
    res[[length(res) + 1]] <- data.table(survey = s, k = k, h = H,
      open_NET = vapply(H, function(h) mean(sigmoid_gate(dn, h)), 0),
      open_DP  = vapply(H, function(h) mean(sigmoid_gate(dd, h)), 0))
  }
  cat(s, length(nets), "networks\n")
}
r <- rbindlist(res)[, ratio := open_NET / open_DP]
ot <- r[, .(open_NET = mean(open_NET), open_NET_lo = quantile(open_NET, .025), open_NET_hi = quantile(open_NET, .975),
            open_DP = mean(open_DP), open_DP_lo = quantile(open_DP, .025), open_DP_hi = quantile(open_DP, .975),
            ratio = mean(open_NET) / mean(open_DP), ratio_lo = quantile(ratio, .025), ratio_hi = quantile(ratio, .975),
            networks = .N), by = .(survey, h)]
fwrite(ot, file.path(OUT, "open_ties.csv"))
cat("\nShare of ties open, NET vs DP, and ratio (mean of 24 networks):\n")
print(dcast(ot[h %in% c(0.1, 0.15, 0.2, 0.25, 0.4, 0.6)], h ~ survey, value.var = "ratio"), digits = 3)
print(ot[h %in% c(0.15, 0.25), .(survey, h, open_NET = round(open_NET, 3), open_DP = round(open_DP, 3))])
# at each survey's own tipping openness (06b, lambda-mean, random): NET's and the twin's
tip <- merge(TIP[, h := round(h, 6)], ot[, h := round(h, 6)], by = c("survey", "h"))
fwrite(tip, file.path(OUT, "open_ties_at_tipping.csv"))
cat("\nAt each survey's tipping openness (06b):\n"); print(tip[, .(survey, stat, h = round(h, 3), open_NET = round(open_NET, 3),
  open_DP = round(open_DP, 3), ratio = round(ratio, 2))])

# ---- (2) the premium with the gate fully open --------------------------------------------------
boot_runs <- function(x, B = 1000) { set.seed(77); bs <- replicate(B, mean(sample(x, replace = TRUE)))
  list(gap_pp = mean(x), lo = unname(quantile(bs, .025)), hi = unname(quantile(bs, .975)), runs = length(x)) }
go <- list()
for (s in SURVEYS) {
  x <- fread(sprintf("output/05_unified_diffusion/%s_x2/unified_premium_results_random.csv", s),
             select = c("topology", "lambda", "run_id", "social_distance_h", "innovation_iul_Gamma",
                        "num_adopters", "N_nodes"))[social_distance_h > 0.999]
  x[, phi := num_adopters / N_nodes]
  w <- dcast(x, lambda + run_id + innovation_iul_Gamma ~ topology, value.var = "phi")
  run <- w[, .(gap = 100 * mean(NET - DP)), by = .(lambda, run_id)]
  go[[s]] <- run[, boot_runs(gap), by = lambda][, `:=`(survey = s, q = "real")]
}
cl <- readRDS("output/06i_q_format/cells.rds")[h > 0.999 & q %in% c("c09", "c09_perm")]
w <- dcast(cl, q + lambda + run + G ~ topo, value.var = "phi")
run <- w[, .(gap = 100 * mean(NET - DP)), by = .(q, lambda, run)]
go$perm <- run[q == "c09_perm", boot_runs(gap), by = lambda][, `:=`(survey = "ELSOC", q = "permuted")]
pd <- dcast(run, lambda + run ~ q, value.var = "gap")[, d := c09 - c09_perm]
go$diff <- pd[, boot_runs(d), by = lambda][, `:=`(survey = "ELSOC", q = "real - permuted")]
gate <- rbindlist(go, use.names = TRUE)
setcolorder(gate, c("survey", "q", "lambda")); fwrite(gate, file.path(OUT, "gate_open.csv"))
# check: the ELSOC real row from 06i equals the one from 05 (same simulations)
chk <- merge(gate[survey == "ELSOC" & q == "real"], run[q == "c09", .(gap = mean(gap)), by = lambda], by = "lambda")
cat("\nELSOC h = 1, 05 vs 06i cells, max |diff|:", signif(max(abs(chk$gap_pp - chk$gap)), 3), "\n")
cat("\nPremium with the gate fully open (h = 1), pp:\n")
print(dcast(gate[lambda %in% c(0.5, 0.7, 1, 1.5)], survey + q ~ lambda, value.var = "gap_pp"), digits = 2)
