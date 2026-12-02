# R4. 06k_noisy_rule.R on x1: does the noise (a: noise, b: noise + spontaneous adoption) shrink x2 - x1?
# Same eps, seeds and coins as 06k; x2 is recomputed and must equal 06k cell by cell (denominator all). Both denominators.
# With the open denominator the equivalence of variant (b) with extra seeds also holds: tau = 0 adopts at once, and the
# rest need E > 0. Rscript scripts/R4_noise_x1.R [--test]
source("scripts/R_common.R"); OUT <- out_dir("R4_noise_x1"); SIG <- c(0, 0.1, 0.25, 0.5); if (TEST) SIG <- c(0, 0.25)
EPS_SEED <- c(GSS = 660000L, ATP = 661000L, GSS14 = 662000L, ELSOC = 663000L)
eps_L <- function(S, k, n) { set.seed(EPS_SEED[[S]] + k); qlogis(runif(n)) }
gcall <- function(top, W, ctx, q, Gs, lam, seeds, SM, open) run_exposure_grid(top$src, top$dst, W, ctx$none$slot, ctx$none$slot_n, ctx$none$slot_ego, 0, 0,
  ctx$pairs_none$tri_ptr, ctx$pairs_none$tri_f, 0, ctx$pairs_none$eN, q, Gs, lam, as.integer(seeds), SM, 5000L, open)[, "num_adopters"]
sim <- function(S, k, g, dp, lv, ref) {
  nt <- make_pair(g, k, "random", dp_from = dp); Le <- eps_L(S, k, nt$n); same <- 0; tot <- 0
  r <- rbindlist(lapply(c("NET", "DP"), function(topo) { tp0 <- topo; top <- nt[[topo]]; sd <- draw_seeds(top, k, topo, "random"); W <- gate_matrix(top, HS)
    ctx <- build_exposure_ctx(top, k, as.integer(topo == "DP"), base_cd)
    rbindlist(lapply(LAMS, function(l) { SM <- sim_seed_matrix(k, l, topo, HS, GS)
      rbindlist(lapply(SIG, function(s) { qp <- nt$q - s * Le
        rbindlist(lapply(c("all", "open"), function(dn) { op <- dn == "open"
          a <- gcall(top, W, ctx, qp, GS, l, sd, SM, op)
          b <- as.vector(t(vapply(seq_along(GS), function(gi) gcall(top, W, ctx, qp, GS[gi], l, union(sd, which(qp <= GS[gi])), SM[, gi, drop = FALSE], op), numeric(length(HS)))))
          if (!is.null(ref) && !op) for (v in c("noise", "noise_spont")) { x <- ref[ref$topo == tp0 & ref$variant == v & abs(sigma - s) < 1e-9 & abs(lambda - l) < 1e-9]$phi
            y <- (if (v == "noise") a else b) / nt$n; same <<- same + sum(abs(x - y) < 1e-9); tot <<- tot + length(y) }
          rbindlist(lapply(names(REG), function(rg) data.table(survey = S, level = lv, run = k, topo = topo, denom = dn, sigma = s, lambda = l, region = rg,
            variant = c("noise", "noise_spont"), phi = 100 * c(mean(a[REG[[rg]]]), mean(b[REG[[rg]]])) / nt$n))) })) })) })) }))
  list(r = r, same = same, tot = tot)
}
R <- list()
for (S in SURVEYS) { x2 <- nets_of(S); x1 <- nets_of(S, "x1"); cel <- readRDS(sprintf("output/06k_noisy_rule/cells_%s.rds", S)); setkey(cel, run)
  for (lv in c("x2", "x1")) {
    L <- mclapply(RUNS, function(k) tryCatch(sim(S, k, (if (lv == "x2") x2 else x1)[[k]], x2[[k]], lv, if (lv == "x2") cel[.(k)] else NULL), error = function(e) paste("ERROR", conditionMessage(e))),
                  mc.cores = NCORE, mc.preschedule = FALSE)
    bad <- Filter(is.character, L); if (length(bad)) stop(bad[[1]])
    if (lv == "x2") { sm <- sum(sapply(L, `[[`, "same")); tt <- sum(sapply(L, `[[`, "tot")); message(sprintf("CHECK %s x2 = 06k: %d of %d cells %s", S, sm, tt, if (sm == tt) "-- PASSED" else "-- FAILED")); stopifnot(sm == tt) }
    R[[paste(S, lv)]] <- rbindlist(lapply(L, `[[`, "r")); stamp(S, " ", lv, " done") }
  rm(cel); gc() }
d <- dcast(rbindlist(R), survey + level + run + denom + sigma + lambda + region + variant ~ topo, value.var = "phi")[, gap := NET - DP]
setnames(d, "level", "config"); d <- with_means(d); by <- c("survey", "denom", "variant", "sigma", "region", "lam")
SU <- summarise_gap(d, c("config", by)); fwrite(SU, file.path(OUT, "premium.csv")); PA <- paired(d, "x1", by); fwrite(PA, file.path(OUT, "x2_minus_x1.csv"))
# does noise change x2 - x1? (paired with sigma = 0 of variant a)
w <- dcast(d, survey + denom + variant + sigma + region + lam + run ~ config, value.var = "gap")[, dx := x2 - x1]
w <- merge(w, w[variant == "noise" & sigma == 0, .(survey, denom, region, lam, run, dx0 = dx)], by = c("survey", "denom", "region", "lam", "run")); setorder(w, run)
DD <- w[, { b <- bci(dx - dx0); .(change = b[1], lo = b[2], hi = b[3]) }, by = by]; fwrite(DD, file.path(OUT, "change_vs_no_noise.csv"))
cat("\nx2 - x1 (pp, plane, lambda mean 0.5-1.5)\n"); print(dcast(PA[region == "plane" & lam == "mean"][, v := fp(d_gap, lo, hi)], denom + variant + sigma ~ survey, value.var = "v"))
cat("\nPREMIUM x1 (pp, plane, lambda mean)\n"); print(dcast(SU[config == "x1" & region == "plane" & lam == "mean"][, v := fp(premium, lo, hi)], denom + variant + sigma ~ survey, value.var = "v"))
cat("\nCHANGE OF x2 - x1 vs no noise (pp, plane, lambda mean)\n"); print(dcast(DD[region == "plane" & lam == "mean"][, v := fp(change, lo, hi)], denom + variant + sigma ~ survey, value.var = "v"))
stamp("R4 done")
