# R12. Mean degree 35, the median network size reported by Boase (Prompt 9.1-C3, 2026-12-02). As R5 (02_network_calibrated.R
# with K_MEAN replaced, run in memory on a patched copy; same nodes; networks in playground), x2, random seeding (seed rule
# 0.40 x maximum degree), both denominators. Compared, paired by run, with <k> 30 (the cells of R5 k30, = the sweeps of 05).
# Outputs: output/R12_k35/{structure.csv, premium.csv, paired_vs_k30.csv}
# Rscript scripts/R12_k35.R [--cores=8] [--test]
source("scripts/R_common.R"); OUT <- out_dir("R12_k35")
a <- grep("^--cores=", ARGS, value = TRUE); if (length(a)) NCORE <- as.integer(sub(".*=", "", a))
R <- list(); ST <- list()
summ_cells <- function(L, label) rbindlist(lapply(seq_along(L), function(j) { x <- L[[j]]; a <- x$arr / x$n
  rbindlist(lapply(dimnames(a)[[4]], function(dn) rbindlist(lapply(dimnames(a)[[3]], function(l) rbindlist(lapply(names(REG), function(r) {
    m <- REG[[r]]; data.table(config = label, run = RUNS[j], denom = dn, lambda = as.numeric(l), region = r,
                              NET = 100 * mean(a[m, "NET", l, dn]), DP = 100 * mean(a[m, "DP", l, dn])) })))))) }))[, gap := NET - DP][]
for (S in SURVEYS) {
  N30 <- nets_of(S); L <- gen_nets(S, "R12_k35", list(c("K_MEAN <- 30", "K_MEAN <- 35"))); stamp(S, " k = 35 networks ready")
  stopifnot(all(mapply(function(a, b) identical(V(a)$mur_score, V(b)$mur_score), L, N30)))
  ST[[S]] <- data.table(survey = S, k = 35, mean_degree = mean(sapply(L, function(g) mean(degree(g)))), max_degree = mean(sapply(L, function(g) max(degree(g)))),
                        transitivity = mean(sapply(L, transitivity)), seeds_rule = mean(sapply(L, function(g) seed_budget(list(deg_raw = degree(g))))))
  R[[paste(S, 35)]] <- run_config(sprintf("R12 %s k35", S), function(r) sim_net(L[[r]], r))[, `:=`(survey = S, config = "k35")]
  ref <- file.path(CORR, "cells", sprintf("R5_%s_k30_rule.rds", S))
  if (file.exists(ref) && !TEST) R[[paste(S, 30)]] <- summ_cells(readRDS(ref), "k30")[, survey := S]
  stamp(S, " done")
}
ST <- rbindlist(ST); fwrite(ST, file.path(OUT, "structure.csv")); print(ST, digits = 3)
d <- with_means(rbindlist(R, use.names = TRUE)); SU <- summarise_gap(d); fwrite(SU, file.path(OUT, "premium.csv"))
if ("k30" %in% d$config) { PA <- paired(d, "k30"); fwrite(PA, file.path(OUT, "paired_vs_k30.csv"))
  cat("\nDIFFERENCE k35 - k30 (pp, plane, lambda mean)\n"); print(dcast(PA[region == "plane" & lam == "mean"][, v := fp(d_gap, lo, hi)], denom + config ~ survey, value.var = "v")) }
for (dn in c("open", "all")) { cat("\nPREMIUM (pp, plane), denominator:", dn, "\n")
  print(dcast(SU[denom == dn & region == "plane" & lam %in% c("mean", "0.5", "0.7", "1.0", "1.5")][, v := fp(premium, lo, hi)], survey + config ~ lam, value.var = "v")) }
stamp("R12 done")
