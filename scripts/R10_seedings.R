# R10. The robustness runs R5, R8 and R9 with the other four seedings (Prompt 9.1-C1, 2026-12-02).
# R5 (<k> 12 and 50, seed rule 0.40 x maximum degree), R8 (gate leak 0.01, 0.05, 0.10) and R9 (<k> 50 x leak 0.01, 0.05,
# 0.10) were run with random seeding only. Here: central, marginal, closeness and eigen (05's strategies, via
# sim_net(seeding = )), both denominators, x2, 24 networks, lambda 0.5-1.5. The cells of <k> 30 without leak are the sweeps
# of 05 (all: <SET>/, open: <SET>/denom_open/) and are read, not rerun; random seeding is read from the cells of R5, R8, R9.
# Order (the most decision-relevant first): R9, R8, R5. Every configuration keeps its cells in
# playground/P8-manuscrito/corridas/cells/R10_*.rds and is skipped if present (resumable; --analysis-only reads only).
# Outputs: output/R10_seedings/{premium.csv, paired_vs_base.csv, criterion.csv, corner.csv, checks.csv}
#   premium         plane and regions, by survey x config x seeding x denominator x lambda (+ lambda means), 95% run bootstrap
#   paired_vs_base  config - (<k> 30, no leak) of the same seeding, paired by run
#   criterion       Fable's criterion of R9 per seeding: does the plane CI touch 0 at some lambda?
#   corner          robust twin-advantage cells (twin ahead > 2 pp, z > 3.5), h < 0.6 and h >= 0.6, by lambda
# Rscript scripts/R10_seedings.R [--blocks=R9,R8,R5] [--surveys=...] [--seedings=...] [--cores=8] [--analysis-only] [--test]
source("scripts/R_common.R"); OUT <- out_dir("R10_seedings")
opt <- function(k, d) { a <- grep(paste0("^--", k, "="), ARGS, value = TRUE); if (length(a)) strsplit(sub(".*=", "", a), ",")[[1]] else d }
NCORE <- as.integer(opt("cores", NCORE)); BLOCKS <- opt("blocks", c("R9", "R8", "R5")); SURVEYS <- opt("surveys", SURVEYS)
SEEDS4 <- opt("seedings", c("central", "marginal", "closeness", "eigen")); ANALYSIS_ONLY <- "--analysis-only" %in% ARGS
CELL_G <- rep(GS, times = length(HS))
gate_leak <- function(e) function(top, H) e + (1 - e) * gate_matrix(top, H)
netk <- function(S, k) if (k == "30") nets_of(S) else readRDS(file.path(CORR, "nets", paste0("R5_k", k), paste0(S, "_x2.rds")))
lab_file <- function(label) file.path(CORR, "cells", paste0(gsub("[^A-Za-z0-9_.-]", "_", label), ".rds"))
CONFIGS <- rbind(
  if ("R9" %in% BLOCKS) data.table(block = "R9", k = "50", eps = c(0.01, 0.05, 0.10)),
  if ("R8" %in% BLOCKS) data.table(block = "R8", k = "30", eps = c(0.01, 0.05, 0.10)),
  if ("R5" %in% BLOCKS) data.table(block = "R5", k = c("12", "50"), eps = 0))
CONFIGS[, config := sprintf("k%s_leak%.2f", k, eps)]
cfg_runs <- function(S, k, eps, sd) {          # cells of one configuration and seeding (simulated or read)
  if (k == "30" && eps == 0) return(NULL)
  lab <- sprintf("R10 %s k%s leak%.2f %s", S, k, eps, sd)
  if (file.exists(lab_file(lab))) return(readRDS(lab_file(lab)))
  if (ANALYSIS_ONLY) return(NULL)
  L0 <- netk(S, k); t0 <- Sys.time()
  L <- mclapply(RUNS, function(r) tryCatch(sim_net(L0[[r]], r, seeding = sd, gate = if (eps == 0) gate_matrix else gate_leak(eps)),
                                           error = function(e) paste("ERROR", conditionMessage(e))), mc.cores = NCORE, mc.preschedule = FALSE)
  bad <- Filter(function(x) !is.list(x), L); if (length(bad)) stop(lab, ": ", bad[[1]])
  if (!TEST) saveRDS(L, lab_file(lab))
  stamp(lab, " simulated (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)"); L
}
# base (<k> 30, no leak) of a seeding: the sweeps of 05, as sim_net arrays
base_05 <- function(S, sd) {
  rd <- function(dn) fread(file.path("output/05_unified_diffusion", paste0(S, "_x2"), if (dn == "open") "denom_open" else "", paste0("unified_premium_results_", sd, ".csv")),
                           select = c("topology", "lambda", "run_id", "num_adopters"))
  D <- list(all = rd("all"), open = rd("open"))
  lapply(RUNS, function(r) { arr <- array(0L, c(length(CELL_H), 2L, length(LAMS), 2L), list(NULL, c("NET", "DP"), sprintf("%.2f", LAMS), c("all", "open")))
    for (dn in c("all", "open")) for (tp in c("NET", "DP")) for (l in LAMS) arr[, tp, sprintf("%.2f", l), dn] <- D[[dn]][run_id == r & topology == tp & abs(lambda - l) < 1e-9]$num_adopters
    list(arr = arr, n = 1000) })
}
random_cells <- function(S, k, eps) {          # the random-seeding cells of R5, R8, R9
  f <- if (k == "30" && eps == 0) NULL else if (eps == 0) sprintf("R5_%s_k%s_rule.rds", S, k) else if (k == "30") sprintf("R8_%s_leak%.2f.rds", S, eps) else sprintf("R9_%s_k50_leak%.2f.rds", S, eps)
  if (is.null(f)) return(NULL); readRDS(file.path(CORR, "cells", f))
}
gap_runs <- function(L) rbindlist(lapply(seq_along(L), function(j) { a <- L[[j]]$arr / L[[j]]$n; dn <- dimnames(a)
  rbindlist(lapply(dn[[4]], function(d) rbindlist(lapply(dn[[3]], function(l) rbindlist(lapply(names(REG), function(rg) { mm <- REG[[rg]]
    data.table(run = j, denom = d, lambda = as.numeric(l), region = rg, NET = 100 * mean(a[mm, "NET", l, d]), DP = 100 * mean(a[mm, "DP", l, d])) }))))))
}))[, gap := NET - DP][]
corner_of <- function(L) {
  A <- simplify2array(lapply(L, function(x) x$arr / x$n)); dn <- dimnames(A)
  lead <- 100 * (A[, "DP", , , , drop = FALSE] - A[, "NET", , , , drop = FALSE])
  m <- apply(lead, 1:4, mean); s <- apply(lead, 1:4, stats::sd); z <- m / (s / sqrt(dim(A)[5])); z[!is.finite(z)] <- 0; lo <- CELL_H < 0.6 - 1e-9
  rbindlist(lapply(seq_along(dn[[3]]), function(li) rbindlist(lapply(seq_along(dn[[4]]), function(di) { rb <- m[, 1, li, di] > 2 & z[, 1, li, di] > 3.5
    data.table(lambda = as.numeric(dn[[3]][li]), denom = dn[[4]][di], cells_low = sum(rb & lo), cells_upper = sum(rb & !lo),
               max_lead_low = max(m[lo, 1, li, di]), max_lead_upper = max(m[!lo, 1, li, di])) }))))
}

# ---- check: sim_net with a seeding reproduces the sweep of 05 (k 30, no leak), runs 1-2, both denominators -----------
CHK <- list()
if (!ANALYSIS_ONLY && !TEST) for (sd in SEEDS4) { S <- SURVEYS[1]; L0 <- nets_of(S); b <- base_05(S, sd)[1:2]
  ck <- lapply(1:2, function(r) sim_net(L0[[r]], r, seeding = sd))
  same <- sum(mapply(function(x, y) sum(x$arr == y$arr), ck, b)); tot <- sum(sapply(ck, function(x) length(x$arr)))
  CHK[[sd]] <- data.table(check = sprintf("sim_net(seeding = %s) = 05, %s x2, runs 1-2, both denominators", sd, S), same = same, total = tot, passed = same == tot)
  message(sprintf("CHECK %s: %d of %d %s", sd, same, tot, if (same == tot) "-- PASSED" else "-- FAILED")); stopifnot(same == tot) }
if (length(CHK)) fwrite(rbindlist(CHK), file.path(OUT, "checks.csv"))

# ---- simulate (in block order) and collect ------------------------------------------------------------------------
G <- list(); CO <- list()
for (i in seq_len(nrow(CONFIGS))) for (S in SURVEYS) for (sd in SEEDS4) {
  L <- cfg_runs(S, CONFIGS$k[i], CONFIGS$eps[i], sd); if (is.null(L)) next
  tg <- data.table(survey = S, block = CONFIGS$block[i], config = CONFIGS$config[i], seeding = sd)
  G[[length(G) + 1]] <- cbind(tg, gap_runs(L)); CO[[length(CO) + 1]] <- cbind(tg, corner_of(L))
}
if (!length(G)) { message("nothing simulated yet"); quit(save = "no") }
# bases (k 30 no leak, each seeding) and the random-seeding cells of the same configurations, for comparison
for (S in SURVEYS) {
  for (sd in SEEDS4) { L <- base_05(S, sd); tg <- data.table(survey = S, block = "base", config = "k30_leak0.00", seeding = sd)
    G[[length(G) + 1]] <- cbind(tg, gap_runs(L)); CO[[length(CO) + 1]] <- cbind(tg, corner_of(L)) }
  for (i in seq_len(nrow(CONFIGS))) { L <- random_cells(S, CONFIGS$k[i], CONFIGS$eps[i]); if (is.null(L)) next
    tg <- data.table(survey = S, block = CONFIGS$block[i], config = CONFIGS$config[i], seeding = "random")
    G[[length(G) + 1]] <- cbind(tg, gap_runs(L)); CO[[length(CO) + 1]] <- cbind(tg, corner_of(L)) }
}
d <- with_means(rbindlist(G)); SU <- summarise_gap(d, c("survey", "block", "config", "seeding", "denom", "region", "lam")); fwrite(SU, file.path(OUT, "premium.csv"))
bs <- d[config == "k30_leak0.00", .(survey, seeding, denom, region, lam, run, gap_ref = gap)]
m <- merge(d[config != "k30_leak0.00"], bs, by = c("survey", "seeding", "denom", "region", "lam", "run")); setorder(m, run)
PA <- m[, { b <- bci(gap - gap_ref); .(d_gap = b[1], lo = b[2], hi = b[3], runs = .N) }, by = .(survey, block, config, seeding, denom, region, lam)]
fwrite(PA, file.path(OUT, "paired_vs_base.csv"))
CR <- SU[region == "plane" & !grepl("mean", lam), .(touch0 = any(lo <= 0), min_lo = min(lo), min_premium = min(premium), lam_min = lam[which.min(premium)]),
         by = .(survey, block, config, seeding, denom)]
fwrite(CR, file.path(OUT, "criterion.csv"))
COR <- rbindlist(CO); fwrite(COR, file.path(OUT, "corner.csv"))
cat("\nPLANE PREMIUM, lambda mean 0.5-1.5 (pp; 95% run bootstrap), open ties\n")
print(dcast(SU[denom == "open" & region == "plane" & lam == "mean"][, v := fp(premium, lo, hi)], survey + config ~ seeding, value.var = "v"))
cat("\nSAME, all contacts\n")
print(dcast(SU[denom == "all" & region == "plane" & lam == "mean"][, v := fp(premium, lo, hi)], survey + config ~ seeding, value.var = "v"))
cat("\nMINIMUM OVER LAMBDA OF THE PLANE PREMIUM (open ties; * = CI touches 0)\n")
print(dcast(CR[denom == "open"][, v := sprintf("%.2f%s", min_premium, ifelse(touch0, "*", ""))], survey + config ~ seeding, value.var = "v"))
cat("\nROBUST TWIN-ADVANTAGE CELLS, open ties, summed over lambda: h < 0.6 | h >= 0.6\n")
print(dcast(COR[denom == "open", .(v = sprintf("%d | %d", sum(cells_low), sum(cells_upper))), by = .(survey, config, seeding)], survey + config ~ seeding, value.var = "v"))
stamp("R10 done")
