# R3. x1 and x2 with lambda = 0 (no peer utility: one adopting contact behind an open tie and q <= Gamma): does the extra clustering subtract when a
# single contact is enough? x2 - x1 paired (same twin, seeds and coins). Rscript scripts/R3_lambda0_x1.R [--test]
# With lambda = 0 the denominator does not matter (checked); it runs lambda = 0.25 too, for reference.
source("scripts/R_common.R"); OUT <- out_dir("R3_lambda0_x1"); LM <- c(0, 0.25)
R <- list()
for (S in SURVEYS) { x2 <- nets_of(S); x1 <- nets_of(S, "x1")
  for (lv in c("x2", "x1")) { lab <- paste("R3", S, lv); L <- if (lv == "x2") x2 else x1
    R[[lab]] <- run_config(lab, function(k) sim_net(L[[k]], k, dp_from = x2[[k]], lams = LM))[, `:=`(survey = S, config = lv)] }
  check_05(paste("R3", S, "x2"), S, "x2", "lambda_wide", LM); stamp(S, " done") }
d <- rbindlist(R)[, lam := sprintf("%.2f", lambda)]
z <- dcast(d[lambda == 0], survey + config + run + region ~ denom, value.var = "gap"); cat("lambda = 0, two denominators identical:", all(abs(z$all - z$open) < 1e-12), "\n")
SU <- summarise_gap(d); fwrite(SU, file.path(OUT, "premium.csv")); PA <- paired(d, "x1"); fwrite(PA, file.path(OUT, "x2_minus_x1.csv"))
cat("\nPREMIUM (pp)\n"); print(dcast(SU[region %in% c("plane", "h_selective", "h_1")][, v := fp(premium, lo, hi)], denom + lam + region + survey ~ config, value.var = "v"))
cat("\nx2 - x1 (pp, paired)\n"); print(dcast(PA[, v := fp(d_gap, lo, hi)], denom + lam + region ~ survey, value.var = "v"))
stamp("R3 done")
