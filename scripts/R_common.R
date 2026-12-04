# Common helpers of the runs R1, R3, R4, R5 and R8 (December 2026; decisions in playground/P8-manuscrito/maestro.md).
# Design of 05 (frozen gate, base exposure, random seeding, same seeds and coins, 24 networks, 25 x 41 plane) with
# the two denominators of the exposure: all contacts ("all", main model) and open ties only ("open", 06m).
# Read-only on data/ and on the output of other scripts. Writes output/R<k>_*/ (summaries) and, not tracked,
# playground/P8-manuscrito/corridas/{nets,cells}.
suppressWarnings(suppressMessages({ library(data.table); library(igraph); library(parallel); library(Rcpp) }))
Sys.setenv(OMP_NUM_THREADS = "1"); options(width = 220)
source("scripts/05_unified_engine.R")
ARGS <- commandArgs(trailingOnly = TRUE); TEST <- "--test" %in% ARGS
NCORE <- 8L; B <- 2000L
HS <- seq(0, 1, by = 1/24); GS <- seq(0, 1, by = 0.025); LAMS <- if (TEST) c(0.7, 1.0) else LAMBDA_GRID
SURVEYS <- c("GSS", "ATP", "GSS14", "ELSOC"); if (TEST) SURVEYS <- c("GSS", "ELSOC")
RUNS <- if (TEST) 1:4 else 1:24
CORR <- "playground/P8-manuscrito/corridas"
stamp <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)
out_dir <- function(name) { p <- file.path("output", name, if (TEST) "_test" else ""); dir.create(p, recursive = TRUE, showWarnings = FALSE); p }
nets_of <- function(S, level = "x2") readRDS(sprintf("data/02_calibrated_networks/%s_%s.rds", S, level))
base_cd <- EXPOSURE_CONDITIONS["base"]
CELL_H <- rep(HS, each = length(GS))
REG <- list(plane = rep(TRUE, length(CELL_H)), h_selective = CELL_H <= 0.5 + 1e-9, h_lt_0.25 = CELL_H < 0.25 - 1e-9, h_1 = CELL_H > 1 - 1e-9)

# one network of one configuration. gate: function(top, H) -> W (pass probability of each tie, a column per h);
# seeds_fun(top, k, topo) -> seed nodes; q: vector or NULL (V(g)$mur_score)
# seeding (Prompt 9.1-C, 2026-12-02): one of the five strategies of 05 (default "random": the runs R1-R9 are unchanged);
# it sets the primary node of the default seeds_fun and the centralities make_pair() computes
sim_net <- function(g, k, dp_from = g, d_mat = gower_of(g), gate = gate_matrix, seeding = "random",
                    seeds_fun = function(top, k, topo) draw_seeds(top, k, topo, seeding),
                    q = NULL, lams = LAMS, denoms = c("all", "open")) {
  nt <- make_pair(g, k, seeding, d_mat = d_mat, dp_from = dp_from); if (is.null(q)) q <- nt$q
  arr <- array(0L, c(length(CELL_H), 2L, length(lams), length(denoms)), list(NULL, c("NET", "DP"), sprintf("%.2f", lams), denoms))
  for (topo in c("NET", "DP")) {
    top <- nt[[topo]]; seeds <- seeds_fun(top, k, topo); W <- gate(top, HS)
    ctx <- build_exposure_ctx(top, k, as.integer(topo == "DP"), base_cd)
    for (li in seq_along(lams)) for (dn in denoms)
      arr[, topo, li, dn] <- run_condition(top, W, ctx, base_cd$base, q, seeds, k, lams[li], topo, HS, GS, denom_open = dn == "open")[, "num_adopters"]
  }
  list(arr = arr, n = nt$n, mean_d = c(NET = mean(nt$NET$edge_d), DP = mean(nt$DP$edge_d)), seeds = length(seeds_fun(nt$NET, k, "NET")))
}
# a whole configuration -> per-run region means (data.table) and the cell arrays saved to playground
run_config <- function(label, f, runs = RUNS) {
  L <- mclapply(runs, function(k) tryCatch(f(k), error = function(e) paste("ERROR", conditionMessage(e))), mc.cores = NCORE, mc.preschedule = FALSE)
  bad <- Filter(function(x) !is.list(x), L); if (length(bad)) stop(label, ": ", bad[[1]])
  if (!TEST) saveRDS(L, file.path(CORR, "cells", paste0(gsub("[^A-Za-z0-9_.-]", "_", label), ".rds")))
  rbindlist(lapply(seq_along(L), function(j) { x <- L[[j]]; a <- x$arr / x$n
    rbindlist(lapply(dimnames(a)[[4]], function(dn) rbindlist(lapply(dimnames(a)[[3]], function(l) rbindlist(lapply(names(REG), function(r) {
      m <- REG[[r]]; data.table(config = label, run = runs[j], denom = dn, lambda = as.numeric(l), region = r,
                                NET = 100 * mean(a[m, "NET", l, dn]), DP = 100 * mean(a[m, "DP", l, dn])) })))))) }))[, gap := NET - DP][]
}
with_means <- function(d) {                    # adds the lambda means 0.5-1.5 (headline) and 0.5-1.0
  d <- copy(d)[, lam := sprintf("%.1f", lambda)]; k <- setdiff(names(d), c("lambda", "lam", "NET", "DP", "gap"))
  mk <- function(x, lab) x[, .(lambda = NA_real_, NET = mean(NET), DP = mean(DP), gap = mean(gap), lam = lab), by = k]
  if (uniqueN(d$lambda) < 2) return(d)
  rbind(d, mk(d, "mean"), mk(d[lambda <= 1 + 1e-9], "mean0.5-1.0"), use.names = TRUE)
}
WT <- NULL
bci <- function(x) {                           # run bootstrap, the same draws for every statistic
  n <- length(x); if (is.null(WT) || ncol(WT) != n) { set.seed(20261201); WT <<- t(replicate(B, tabulate(sample.int(n, n, TRUE), n))) / n }
  b <- drop(WT %*% x); c(mean(x), quantile(b, c(.025, .975), names = FALSE)) }
summarise_gap <- function(d, by = c("survey", "config", "denom", "region", "lam")) {
  setorder(d, run); d[, { b <- bci(gap); .(premium = b[1], lo = b[2], hi = b[3], NET = mean(NET), DP = mean(DP), runs = .N) }, by = by] }
paired <- function(d, ref, by = c("survey", "denom", "region", "lam")) {   # config - ref, paired by run
  m <- merge(d[config != ref], d[config == ref, c(by, "run", "gap", "NET", "DP"), with = FALSE], by = c(by, "run"), suffixes = c("", "_ref"))
  setorder(m, run)
  m[, { b <- bci(gap - gap_ref); a <- bci(NET - NET_ref); c0 <- bci(DP - DP_ref)
        .(d_gap = b[1], lo = b[2], hi = b[3], d_NET = a[1], NET_lo = a[2], NET_hi = a[3], d_DP = c0[1], DP_lo = c0[2], DP_hi = c0[3], runs = .N) }, by = c("config", by)] }
# identity of a run_config label with the sweep of 05, cell by cell (default: all-contacts denominator, random seeding;
# for denom = "open" pass sub = "denom_open")
check_05 <- function(label, S, level = "x2", sub = "", lams = LAMS, seeding = "random", denom = "all") {
  if (TEST) return(invisible())
  f <- file.path("output/05_unified_diffusion", paste0(S, "_", level), sub, paste0("unified_premium_results_", seeding, ".csv"))
  L <- readRDS(file.path(CORR, "cells", paste0(gsub("[^A-Za-z0-9_.-]", "_", label), ".rds")))
  d <- fread(f, select = c("topology", "lambda", "run_id", "social_distance_h", "innovation_iul_Gamma", "num_adopters"))
  same <- 0L; tot <- 0L
  for (j in seq_along(L)) for (l in lams) for (tp in c("NET", "DP")) {
    x <- d[run_id == j & topology == tp & abs(lambda - l) < 1e-9][order(social_distance_h, innovation_iul_Gamma)]$num_adopters
    y <- L[[j]]$arr[, tp, sprintf("%.2f", l), denom]; stopifnot(length(x) == length(y)); same <- same + sum(x == y); tot <- tot + length(y) }
  message(sprintf("CHECK %s = sweep of 05 (%s_%s %s %s, denominator %s): %d of %d cells %s", label, S, level, sub, seeding, denom, same, tot,
                  if (same == tot) "-- PASSED" else "-- FAILED"))
  stopifnot(same == tot)
}
fp <- function(x, lo, hi) sprintf("%.2f [%.2f, %.2f]", x, lo, hi)
# 02_network_calibrated.R with text patches (the script on disk is not touched); networks go to playground
gen_nets <- function(S, tag, patches, args = character(0)) {
  dest <- file.path(CORR, "nets", tag); f <- file.path(dest, paste0(S, "_x2.rds"))
  if (file.exists(f)) return(readRDS(f))
  txt <- paste(readLines("scripts/02_network_calibrated.R"), collapse = "\n")
  patches <- c(list(c('NET_OUT <- sub_dir(if (TEST) "data/02_calibrated_networks/_test" else "data/02_calibrated_networks")', sprintf('NET_OUT <- "%s"', dest)),
                    c('OUT     <- sub_dir(if (TEST) "output/02_calibrated_networks/_test" else "output/02_calibrated_networks")', sprintf('OUT <- "%s"', file.path(dest, "tables")))), patches)
  for (p in patches) { n <- lengths(regmatches(txt, gregexpr(p[1], txt, fixed = TRUE))); if (n != 1) stop("patch found ", n, " times: ", p[1]); txt <- sub(p[1], p[2], txt, fixed = TRUE) }
  dir.create(dest, recursive = TRUE, showWarnings = FALSE); sc <- file.path(dest, paste0("02_patched_", S, ".R")); writeLines(txt, sc)
  lg <- file.path(dest, paste0("log_", S, ".txt"))
  st <- system2("Rscript", c(shQuote(sc), paste0("--survey=", S), args), stdout = lg, stderr = lg)
  lines <- readLines(lg); cat("\n--", tag, S, "(generator, exit", st, ")\n"); cat(grep("NEWTON|REWIRING|CHECKS|capped|total", lines, value = TRUE), sep = "\n")
  if (!file.exists(f)) { cat(tail(lines, 15), sep = "\n"); stop("no networks for ", tag, " ", S) }
  readRDS(f)
}
