# R14. The ANCHORED rule (R13) extended to what decision X9 asks before writing (2026-12-03; playground/P8-manuscrito/decision_X9.md §8):
#   (1) seeds: x2 with the five seeding strategies, and x1 with the five (the twin of x1 is rewired from x2, as in 05), so that the extra
#       closure x2 - x1 can be read with the anchored rule;
#   (2) qperm: shuffled q (set.seed(7000 + run), as R11), x2, random seeding, the three rules (all, open, anchored);
#   (3) wide: lambda 0, 0.25, 1.75, 2, 2.5, x2, random seeding (the lambda_wide runs of 05).
# Anchored = in both topologies, the denominator of each person is her number of ties that pass the gate in the OBSERVED network of the same
# cell (same frozen coins); run_exposure_grid(..., denom_fix = D) (R13). CHECK in every configuration: the network side equals the 05 sweep
# with --denom=open cell by cell; for qperm, the open rule with shuffled q equals 06e's (denom_open/premium_qperm.csv, plane means).
# Outputs: output/R14_anchored_extensions/{premium, paired, closure, qperm, wide, checks}.csv; cells (not tracked) in
# playground/P8-manuscrito/corridas/cells/R14_<S>_<config>.rds.  Rscript scripts/R14_anchored_extensions.R [--test] [--parts=seeds,qperm,wide]
source("scripts/R_common.R"); OUT <- out_dir("R14_anchored_extensions")
a <- grep("^--parts=", ARGS, value = TRUE); PARTS <- if (length(a)) strsplit(sub(".*=", "", a), ",")[[1]] else c("seeds", "qperm", "wide")
SEEDS5 <- c("random", "central", "marginal", "closeness", "eigen"); if (TEST) SEEDS5 <- c("random", "central")
LAM_WIDE <- c(0, 0.25, 1.75, 2, 2.5)
lab_file <- function(label) file.path(CORR, "cells", paste0(gsub("[^A-Za-z0-9_.-]", "_", label), ".rds"))
perm_q <- function(g, k) { set.seed(7000 + k); sample(V(g)$mur_score) }

# anchored adopters of one run: cells x topo x lambda
anchored_run <- function(g, k, dp_from, seeding, lams, q = NULL) {
  nt <- make_pair(g, k, seeding, dp_from = dp_from); if (is.null(q)) q <- nt$q; n <- nt$n
  tops <- list(NET = nt$NET, DP = nt$DP); E <- length(nt$NET$src) %/% 2L
  W <- lapply(tops, gate_matrix, H = HS)
  seeds <- lapply(c(NET = "NET", DP = "DP"), function(tp) draw_seeds(tops[[tp]], k, tp, seeding))
  ctx <- lapply(c(NET = "NET", DP = "DP"), function(tp) build_exposure_ctx(tops[[tp]], k, as.integer(tp == "DP"), base_cd))
  arr <- array(0L, c(length(CELL_H), 2L, length(lams)), list(NULL, c("NET", "DP"), sprintf("%.2f", lams)))
  for (li in seq_along(lams)) { l <- lams[li]
    for (hi in seq_along(HS)) for (gi in seq_along(GS)) { G <- GS[gi]
      set.seed(sim_seed_of(k, HS[hi], G, l, "NET")); o <- runif(E) <= W$NET[, hi]
      Df <- as.numeric(pmax(tabulate(c(tops$NET$src[seq_len(E)][o], tops$NET$dst[seq_len(E)][o]), n), 1L))
      for (tp in c("NET", "DP")) { top <- tops[[tp]]; S <- ctx[[tp]][[base_cd$base$circles]]; P <- ctx[[tp]][[paste0("pairs_", base_cd$base$pairs)]]
        r <- run_exposure_grid(top$src, top$dst, W[[tp]][, hi, drop = FALSE], S$slot, S$slot_n, S$slot_ego, 0, 0, P$tri_ptr, P$tri_f, 0, P$eN,
                               q, G, l, as.integer(seeds[[tp]]), matrix(as.integer(sim_seed_of(k, HS[hi], G, l, tp)), 1, 1), 5000L, FALSE, Df)
        arr[(hi - 1L) * length(GS) + gi, tp, li] <- r[1, "num_adopters"] } } }
  list(arr = arr, n = n)
}
runs_of <- function(label, f) {
  if (!TEST && file.exists(lab_file(label))) return(readRDS(lab_file(label)))
  L <- mclapply(RUNS, function(k) tryCatch(f(k), error = function(e) paste("ERROR", conditionMessage(e))), mc.cores = NCORE, mc.preschedule = FALSE)
  bad <- Filter(function(x) !is.list(x), L); if (length(bad)) stop(label, ": ", bad[[1]])
  if (!TEST) saveRDS(L, lab_file(label)); L
}
# a 05 sweep as one array per run: cells x topo x lambda
sweep_arr <- function(S, level, seeding, dn, lams, tag = "") {
  f <- file.path("output/05_unified_diffusion", paste0(S, "_", level), if (dn == "open") "denom_open" else "", tag, paste0("unified_premium_results_", seeding, ".csv"))
  d <- fread(f, select = c("topology", "lambda", "run_id", "social_distance_h", "innovation_iul_Gamma", "num_adopters"))
  lapply(RUNS, function(k) { x <- d[run_id == k]
    a <- array(0L, c(length(CELL_H), 2L, length(lams)), list(NULL, c("NET", "DP"), sprintf("%.2f", lams)))
    for (l in lams) for (tp in c("NET", "DP")) { y <- x[topology == tp & abs(lambda - l) < 1e-9][order(social_distance_h, innovation_iul_Gamma)]$num_adopters
      stopifnot(length(y) == length(CELL_H)); a[, tp, sprintf("%.2f", l)] <- y }
    a })
}
# per-run region means for a list of rules (name -> list of arrays, one per run)
region_rows <- function(rules, n, keys, lams) rbindlist(lapply(names(rules), function(dn) rbindlist(lapply(seq_along(RUNS), function(j) {
  x <- rules[[dn]][[j]] / n
  rbindlist(lapply(seq_along(lams), function(li) rbindlist(lapply(names(REG), function(r) { m <- REG[[r]]
    data.table(run = RUNS[j], denom = dn, lambda = lams[li], region = r, NET = 100 * mean(x[m, "NET", li]), DP = 100 * mean(x[m, "DP", li])) })))) }))))[, (names(keys)) := keys][, gap := NET - DP][]
same_net <- function(A, B) c(sum(mapply(function(x, y) sum(x[, "NET", ] == y[, "NET", ]), A, B)), sum(sapply(A, function(x) length(x[, "NET", ]))))
CHK <- list(); ROWS <- list()

# ---- (1) seeds: x2 and x1, five strategies ----------------------------------------------------------------------------------------------
if ("seeds" %in% PARTS) for (S in SURVEYS) { N2 <- nets_of(S, "x2"); N1 <- nets_of(S, "x1")
  for (lev in c("x2", "x1")) for (sd in SEEDS5) {
    lab <- sprintf("R14 %s %s %s", S, lev, sd)
    L <- runs_of(lab, function(k) anchored_run(if (lev == "x2") N2[[k]] else N1[[k]], k, N2[[k]], sd, LAMS))
    A <- lapply(L, `[[`, "arr"); n <- L[[1]]$n
    O <- sweep_arr(S, lev, sd, "open", LAMS); Al <- sweep_arr(S, lev, sd, "all", LAMS)
    cs <- same_net(A, O); CHK[[lab]] <- data.table(part = "seeds", survey = S, config = paste(lev, sd), same = cs[1], total = cs[2])
    message(sprintf("CHECK %s: network anchored = 05 open in %d of %d cells %s", lab, cs[1], cs[2], if (cs[1] == cs[2]) "-- PASSED" else "-- FAILED"))
    ROWS[[lab]] <- region_rows(list(all = Al, open = O, anchored = A), n, list(survey = S, level = lev, seeding = sd, part = "seeds"), LAMS)
    stamp(lab, " done") } }

# ---- (2) qperm: shuffled q, x2, random -----------------------------------------------------------------------------------------------------
if ("qperm" %in% PARTS) for (S in SURVEYS) { N2 <- nets_of(S, "x2")
  lab <- sprintf("R14 %s qperm", S)
  L <- runs_of(lab, function(k) { q <- perm_q(N2[[k]], k)
    s <- sim_net(N2[[k]], k, q = q); an <- anchored_run(N2[[k]], k, N2[[k]], "random", LAMS, q = q)
    list(all = s$arr[, , , "all"], open = s$arr[, , , "open"], anchored = an$arr, n = s$n) })
  cs <- same_net(lapply(L, `[[`, "anchored"), lapply(L, `[[`, "open"))
  CHK[[lab]] <- data.table(part = "qperm", survey = S, config = "x2 random qperm", same = cs[1], total = cs[2])
  message(sprintf("CHECK %s: network anchored = open (shuffled q) in %d of %d cells %s", lab, cs[1], cs[2], if (cs[1] == cs[2]) "-- PASSED" else "-- FAILED"))
  ROWS[[lab]] <- region_rows(list(all = lapply(L, `[[`, "all"), open = lapply(L, `[[`, "open"), anchored = lapply(L, `[[`, "anchored")), L[[1]]$n,
                             list(survey = S, level = "x2", seeding = "random", part = "qperm"), LAMS)
  stamp(lab, " done") }

# ---- (3) wide: lambda outside the grid, x2, random -----------------------------------------------------------------------------------------
if ("wide" %in% PARTS) for (S in SURVEYS) { N2 <- nets_of(S, "x2"); lw <- if (TEST) c(0, 2) else LAM_WIDE
  lab <- sprintf("R14 %s wide", S)
  L <- runs_of(lab, function(k) anchored_run(N2[[k]], k, N2[[k]], "random", lw))
  A <- lapply(L, `[[`, "arr"); O <- sweep_arr(S, "x2", "random", "open", lw, "lambda_wide"); Al <- sweep_arr(S, "x2", "random", "all", lw, "lambda_wide")
  cs <- same_net(A, O); CHK[[lab]] <- data.table(part = "wide", survey = S, config = "x2 random lambda_wide", same = cs[1], total = cs[2])
  message(sprintf("CHECK %s: network anchored = 05 open (lambda_wide) in %d of %d cells %s", lab, cs[1], cs[2], if (cs[1] == cs[2]) "-- PASSED" else "-- FAILED"))
  ROWS[[lab]] <- region_rows(list(all = Al, open = O, anchored = A), L[[1]]$n, list(survey = S, level = "x2", seeding = "random", part = "wide"), lw)
  stamp(lab, " done") }

# ---- summaries ---------------------------------------------------------------------------------------------------------------------------
CH <- rbindlist(CHK); fwrite(CH, file.path(OUT, "checks.csv"))
D <- rbindlist(ROWS, fill = TRUE)
by0 <- c("part", "survey", "level", "seeding", "denom", "region", "lam")
Dm <- copy(D)[, config := paste(part, level, seeding)]
Dm <- rbind(with_means(Dm[part != "wide"]), copy(Dm[part == "wide"])[, lam := sprintf("%.2f", lambda)], fill = TRUE)
SU <- summarise_gap(Dm, by = by0); fwrite(SU, file.path(OUT, "premium.csv"))
PA <- rbindlist(lapply(c("open", "all"), function(ref) { x <- Dm[denom %in% c(ref, "anchored")][, config := denom]
  paired(x, ref, by = c("part", "survey", "level", "seeding", "region", "lam"))[, ref := ref] }))
fwrite(PA, file.path(OUT, "paired.csv"))
if ("seeds" %in% PARTS) {                       # extra closure x2 - x1, paired by run, per rule
  w <- dcast(Dm[part == "seeds"], survey + seeding + denom + region + lam + run ~ level, value.var = "gap")
  setorder(w, run); CL <- w[, { b <- bci(x2 - x1); .(d = b[1], lo = b[2], hi = b[3], x2 = mean(x2), x1 = mean(x1)) }, by = .(survey, seeding, denom, region, lam)]
  fwrite(CL, file.path(OUT, "closure.csv"))
  cat("\nEXTRA CLOSURE x2 - x1 (plane, lambda mean 0.5-1.5; pp)\n")
  print(dcast(CL[region == "plane" & lam == "mean"][, v := fp(d, lo, hi)], survey + seeding ~ denom, value.var = "v")) }
if ("qperm" %in% PARTS) {
  q6 <- fread("output/06e_consolidation/denom_open/premium_qperm.csv")[cond == "perm"]
  mine <- SU[part == "qperm" & denom == "open" & region == "plane" & !grepl("mean", lam), .(survey, lambda = as.numeric(lam), mine = premium)]
  m <- merge(mine, q6[, .(survey, lambda, ref = premium_pp)], by = c("survey", "lambda"))
  cat(sprintf("\nCHECK qperm open = 06e denom_open perm (plane, %d survey x lambda): max |diff| = %.2e %s\n", nrow(m), max(abs(m$mine - m$ref)),
              if (max(abs(m$mine - m$ref)) < 1e-9) "-- PASSED" else "-- FAILED"))
  QP <- merge(SU[part == "qperm" & region == "plane", .(survey, denom, lam, perm = premium, perm_lo = lo, perm_hi = hi)],
              rbind(fread(file.path("output/R13_anchored_denominator", "premium.csv"))[config == "k30" & region == "plane", .(survey, denom, lam, real = premium)]),
              by = c("survey", "denom", "lam"))
  fwrite(QP, file.path(OUT, "qperm.csv"))
  cat("\nSHUFFLED q (plane; pp): real / shuffled, lambda mean 0.5-1.5\n")
  print(dcast(QP[lam == "mean"][, v := sprintf("%.2f / %.2f", real, perm)], survey ~ denom, value.var = "v")) }
if ("wide" %in% PARTS) { WD <- SU[part == "wide" & region == "plane"]; fwrite(WD, file.path(OUT, "wide.csv"))
  cat("\nLAMBDA OUTSIDE THE GRID (plane; pp)\n"); print(dcast(WD[, v := sprintf("%.2f", premium)], survey + lam ~ denom, value.var = "v")) }
cat("\nCHECKS\n"); print(CH)
cat("\nPREMIUM (plane, lambda mean 0.5-1.5), seeds part\n")
if ("seeds" %in% PARTS) print(dcast(SU[part == "seeds" & region == "plane" & lam == "mean"][, v := fp(premium, lo, hi)], survey + level + seeding ~ denom, value.var = "v"))
stamp("R14 done")
