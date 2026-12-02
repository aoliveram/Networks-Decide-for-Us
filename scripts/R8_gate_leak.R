# R8. A leak in the gate: every tie, however dissimilar, is open with probability at least eps (Mas and Flache 2013 set
# 0.01 for dyads outside the bounded-confidence range): w' = eps + (1 - eps) w, same coins as the main model (a leak can
# only OPEN ties: paired). Frozen gate: a leaked tie stays open for the whole cascade. eps 0.01 (the one asked), 0.05
# and 0.10 (dose). Checked against an independent R cascade (both denominators). Rscript scripts/R8_gate_leak.R [--test]
source("scripts/R_common.R"); OUT <- out_dir("R8_gate_leak"); EPS <- c(0, 0.01, 0.05, 0.10)
gate_leak <- function(e) function(top, H) e + (1 - e) * gate_matrix(top, H)
casc <- function(top, q, n, seeds, h, G, l, seed, e, open_den) { w <- e + (1 - e) * sigmoid_gate(top$edge_d, h); set.seed(seed); E <- length(w) %/% 2L
  coin <- runif(E) <= w[seq_len(E)]; op <- c(coin, coin); den <- if (open_den) tabulate(top$dst[op], n) else top$deg; tau <- pmax(0, (q - G) / l); a <- rep(FALSE, n); a[seeds] <- TRUE
  repeat { cnt <- tabulate(top$dst[a[top$src] & op], n); new <- !a & cnt > 0L & cnt / den >= tau; if (!any(new)) break; a[new] <- TRUE }; sum(a) }
same <- 0; tot <- 0; set.seed(8)
for (S in SURVEYS) for (k in 1:2) { g <- nets_of(S)[[k]]; nt <- make_pair(g, k, "random")
  for (e in EPS[-1]) { x <- sim_net(g, k, gate = gate_leak(e), lams = c(0.7, 1.0, 1.5)); for (topo in c("NET", "DP")) { top <- nt[[topo]]; sd <- draw_seeds(top, k, topo, "random")
    for (r in 1:8) { hi <- sample.int(13, 1); gi <- sample.int(25, 1); l <- sample(c(0.7, 1.0, 1.5), 1); dn <- c("all", "open")[1 + r %% 2]
      ref <- casc(top, nt$q, nt$n, sd, HS[hi], GS[gi], l, sim_seed_of(k, HS[hi], GS[gi], l, topo), e, dn == "open")
      same <- same + (ref == x$arr[(hi - 1) * length(GS) + gi, topo, sprintf("%.2f", l), dn]); tot <- tot + 1 } } } }
message(sprintf("CHECK engine with leak = independent R cascade: %d of %d %s", same, tot, if (same == tot) "-- PASSED" else "-- FAILED")); stopifnot(same == tot)
R <- list()
for (S in SURVEYS) { L <- nets_of(S); for (e in EPS) { lab <- sprintf("R8 %s leak%.2f", S, e)
    R[[lab]] <- run_config(lab, function(k) sim_net(L[[k]], k, gate = if (e == 0) gate_matrix else gate_leak(e)))[, `:=`(survey = S, config = sprintf("leak_%.2f", e))]; stamp(lab, " done") }
  check_05(sprintf("R8 %s leak0.00", S), S) }
d <- with_means(rbindlist(R)); SU <- summarise_gap(d); fwrite(SU, file.path(OUT, "premium.csv")); PA <- paired(d, "leak_0.00"); fwrite(PA, file.path(OUT, "paired_vs_no_leak.csv"))
for (dn in c("all", "open")) { cat("\nPREMIUM (pp, plane), denominator:", dn, "\n"); print(dcast(SU[denom == dn & region == "plane" & lam %in% c("mean", "0.5", "0.7", "1.0", "1.5")][, v := fp(premium, lo, hi)], survey + config ~ lam, value.var = "v")) }
cat("\nBY REGION, lambda mean (pp)\n"); print(dcast(SU[lam == "mean"][, v := fp(premium, lo, hi)], denom + region + config ~ survey, value.var = "v"))
cat("\nDIFFERENCE WITH NO LEAK (pp, plane, lambda mean)\n"); print(dcast(PA[region == "plane" & lam == "mean"][, v := fp(d_gap, lo, hi)], denom + config ~ survey, value.var = "v"))
stamp("R8 done")
