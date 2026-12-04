# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# CONSOLIDATION: is aversion q tied to the homophily attributes, and what does
# that do to the premium? 06e_consolidation.R  (x2 networks, base exposure,
# random seeding, the seeds of 05; ~1 min per survey)
#
# 1. Association: R2 of q on the Blau attributes over the nodes (GSS, ATP, GSS14: age,
#    sex, education, race, religion; ELSOC: age, sex, education, religion, ideology), and
#    q assortativity over the ties of the network.
# 2. Reverse corner (h >= 0.6, Gamma 0.275-0.45: the GSS 2004 corner; every lambda of the grid,
#    0.5-1.5, since Prompt 6.3), 2 x 2:
#      real       q as it is (reproduces the sweep cell by cell; checked)
#      perm       q permuted across nodes: same distribution, no association
#      swap       q mapped by rank onto ANOTHER survey's distribution (--swap-with; default
#                 GSS <-> ATP, GSS14 -> ATP, ELSOC -> GSS 2004)
#      swap_perm  both
#    The same counts are also reported over the whole upper half of the plane (h >= 0.6,
#    every Gamma; columns upper_*), because the corner of a survey with another q
#    distribution need not sit where the GSS corner sits. Cell results do not depend on the
#    grid (one simulation seed per cell), so the GSS region is unchanged by the wider grid.
# 3. Premium over the whole plane with real vs permuted q (lambda 0.5/0.7/1.0/1.5).
# Outputs: output/06e_consolidation/{association,corner,premium_qperm}.csv (one block of rows
#          per survey; a run replaces the rows of its surveys and keeps the others)
# Usage (repo root): Rscript scripts/06e_consolidation.R [--surveys=GSS,ATP] [--swap-with=ELSOC:GSS,GSS14:ATP]
#   --lambdas= sets the corner's lambdas (default: the grid of 05, 0.5-1.5), --lambdas-premium= those
#   of part 3 (default 0.5, 0.7, 1.0, 1.5); --tag= reads the 05 sweep of that tag and writes to
#   output/06e_consolidation/<tag>/.
#   --skip-corner skips part 2 (the corner, already in corner.csv). --save-cells (Prompt 7c, 2026-11-22) keeps the
#   per-run cells of part 3 (cells_<S>.rds, NOT tracked) and writes, per survey and lambda, the PAIRED difference
#   real - permuted with a run bootstrap (premium_qperm_diff.csv) and the premium in the row h = 1 (gate fully
#   open) with real and permuted q and their paired difference (gate_open_qperm.csv). Run it with
#   --lambdas-premium= the full grid to get every lambda.
#   --denom=open: exposure over open ties (run_condition(..., denom_open = TRUE)); reads the denom_open/ sweep of 05 and
#   writes to output/06e_consolidation/denom_open/ (then <tag>/).
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
suppressWarnings(suppressMessages({ library(data.table); library(parallel) }))
source("scripts/05_unified_engine.R")
source("scripts/01_survey_data.R")
ARGS <- commandArgs(trailingOnly = TRUE)
SURVEYS <- { a <- grep("^--surveys=", ARGS, value = TRUE); if (length(a)) strsplit(sub(".*=", "", a), ",")[[1]] else c("GSS", "ATP") }
SWAP <- c(GSS = "ATP", ATP = "GSS", GSS14 = "ATP", ELSOC = "GSS")
a <- grep("^--swap-with=", ARGS, value = TRUE)
if (length(a)) for (kv in strsplit(strsplit(sub(".*=", "", a), ",")[[1]], ":")) SWAP[kv[1]] <- kv[2]
num_list <- function(k, d) { a <- grep(paste0("^--", k, "="), ARGS, value = TRUE); if (length(a)) as.numeric(strsplit(sub(".*=", "", a), ",")[[1]]) else d }
LAM_CORNER <- num_list("lambdas", LAMBDA_GRID); LAM_PREM <- num_list("lambdas-premium", c(0.5, 0.7, 1.0, 1.5))
TAG <- { a <- grep("^--tag=", ARGS, value = TRUE); if (length(a)) sub(".*=", "", a) else "" }
SKIP_CORNER <- "--skip-corner" %in% ARGS; SAVE_CELLS <- "--save-cells" %in% ARGS
DENOM <- { a <- grep("^--denom=", ARGS, value = TRUE); if (length(a)) tolower(sub(".*=", "", a[1])) else "all" }
stopifnot(DENOM %in% c("all", "open"))   # --denom=open: exposure over open ties, read and written in denom_open/
dsub <- function(p) if (DENOM == "open") file.path(p, "denom_open") else p
OUT <- if (nzchar(TAG)) file.path(dsub("output/06e_consolidation"), TAG) else dsub("output/06e_consolidation")
sweep_dir <- function(S) { d <- dsub(sprintf("output/05_unified_diffusion/%s_x2", S)); if (nzchar(TAG)) file.path(d, TAG) else d }
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
NEED <- unique(c(SURVEYS, SWAP[SURVEYS]))
NETS <- lapply(setNames(NEED, NEED), function(S) readRDS(sprintf("data/02_calibrated_networks/%s_x2.rds", S)))
POOL <- lapply(NETS, function(L) unlist(lapply(L, function(g) V(g)$mur_score)))
upsert <- function(d, file) {                         # replace the rows of these surveys, keep the others
  f <- file.path(OUT, file)
  if (file.exists(f)) d <- rbind(fread(f)[!survey %in% unique(d$survey)], d, fill = TRUE)
  setorderv(d, intersect(c("survey", "cond", "lambda"), names(d))); fwrite(d, f); d
}

# 1. association
assoc <- rbindlist(lapply(SURVEYS, function(S) {
  cf <- survey_config(S); X <- cf$blau
  va <- rbindlist(lapply(NETS[[S]], function(g) as.data.table(vertex_attr(g)[c(X, "mur_score")])))
  data.table(survey = S, blau = paste(X, collapse = " + "),
             r2_q_attributes = summary(lm(reformulate(X, "mur_score"), data = va))$r.squared,
             q_assortativity = mean(sapply(NETS[[S]], function(g) assortativity(g, V(g)$mur_score, directed = FALSE))),
             q_distinct_values = uniqueN(va$mur_score), share_q1 = mean(va$mur_score == 1), mean_q = mean(va$mur_score),
             swap_with = SWAP[[S]])
}))
assoc <- upsert(assoc, "association.csv"); print(assoc[survey %in% SURVEYS], digits = 3)

# simulations
to_marginal <- function(q, target, seed) { set.seed(seed); r <- rank(q + runif(length(q), 0, 1e-9), ties.method = "first")
  as.numeric(quantile(target, (r - 0.5) / length(q), type = 1)) }
sim <- function(S, k, conds, HS, GS, LAMS) {
  nt <- make_pair(NETS[[S]][[k]], k, "random"); set.seed(7000 + k); perm <- sample(nt$q)
  other <- POOL[[SWAP[[S]]]]
  Q <- list(real = nt$q, perm = perm, swap = to_marginal(nt$q, other, 8000 + k), swap_perm = to_marginal(perm, other, 8000 + k))[conds]
  rbindlist(lapply(c("NET", "DP"), function(topo) {
    top <- nt[[topo]]; seeds <- draw_seeds(top, k, topo, "random"); W <- gate_matrix(top, HS)
    ctx <- build_exposure_ctx(top, k, as.integer(topo == "DP"), EXPOSURE_CONDITIONS["base"])
    rbindlist(lapply(names(Q), function(cn) rbindlist(lapply(LAMS, function(l) {
      r <- run_condition(top, W, ctx, EXPOSURE_CONDITIONS$base, Q[[cn]], seeds, k, l, topo, HS, GS, denom_open = DENOM == "open")
      data.table(survey = S, run = k, topo = topo, cond = cn, lambda = l, h = rep(HS, each = length(GS)), G = rep(GS, length(HS)),
                 phi = r[, "num_adopters"] / nt$n)
    }))))
  }))
}
run_all <- function(...) rbindlist(lapply(SURVEYS, function(S) rbindlist(mclapply(seq_along(NETS[[S]]), function(k) sim(S, k, ...), mc.cores = 8))))

# 2. corner
if (!SKIP_CORNER) {
H2 <- seq(0, 1, by = 1/24); H2 <- H2[H2 >= 0.5 - 1e-9]
res <- run_all(c("real", "perm", "swap", "swap_perm"), H2, seq(0, 1, by = 0.025), LAM_CORNER)
w <- dcast(res, survey + run + cond + lambda + h + G ~ topo, value.var = "phi")[, lead := 100 * (DP - NET)]
cell <- w[, .(lead = mean(lead), z = mean(lead) / (sd(lead) / sqrt(.N))), by = .(survey, cond, lambda, h, G)]
corner <- merge(
  cell[h >= 0.6 & G >= 0.275 - 1e-9 & G <= 0.45 + 1e-9,
       .(mean_gap_pp = -mean(lead), max_dp_lead_pp = max(lead), cells_dp_gt2 = sum(lead > 2), cells_dp_gt2_z3.5 = sum(lead > 2 & z > 3.5)),
       by = .(survey, cond, lambda)],
  cell[h >= 0.6, .(upper_max_dp_lead_pp = max(lead), upper_cells_dp_gt2_z3.5 = sum(lead > 2 & z > 3.5),
                   upper_G_of_max = G[which.max(lead)], upper_h_of_max = h[which.max(lead)]), by = .(survey, cond, lambda)],
  by = c("survey", "cond", "lambda"))
corner[, swap_with := SWAP[survey]]
corner <- upsert(corner, "corner.csv"); print(corner[survey %in% SURVEYS], digits = 3)
for (S in SURVEYS) {                                  # the real condition must reproduce the sweep
  f <- file.path(sweep_dir(S), "unified_premium_results_random.csv"); if (!file.exists(f)) next
  sw <- dcast(fread(f)[lambda %in% LAM_CORNER], lambda + run_id + social_distance_h + innovation_iul_Gamma ~ topology, value.var = "num_adopters")
  m <- merge(w[survey == S & cond == "real"], sw, by.x = c("lambda", "run", "h", "G"), by.y = c("lambda", "run_id", "social_distance_h", "innovation_iul_Gamma"))
  message(S, ": real condition identical to the sweep in ", sum(abs(m$NET.x * 1000 - m$NET.y) < 1e-6 & abs(m$DP.x * 1000 - m$DP.y) < 1e-6), " of ", nrow(m), " cells")
}
}

# 3. premium with permuted q
res3 <- run_all(c("real", "perm"), seq(0, 1, by = 1/24), seq(0, 1, by = 0.025), LAM_PREM)
g <- dcast(res3[, .(phi = mean(phi)), by = .(survey, run, topo, cond, lambda)], survey + run + cond + lambda ~ topo, value.var = "phi")[, gap := 100 * (NET - DP)]
set.seed(1)
prem <- g[, .(premium_pp = mean(gap), lo = quantile(replicate(2000, mean(sample(gap, replace = TRUE))), .025),
              hi = quantile(replicate(2000, mean(sample(gap, replace = TRUE))), .975)), by = .(survey, lambda, cond)]
prem <- upsert(prem, "premium_qperm.csv"); print(prem[survey %in% SURVEYS], digits = 3)

if (SAVE_CELLS) {
  for (S in SURVEYS) saveRDS(res3[survey == S], file.path(OUT, sprintf("cells_%s.rds", S)))
  boot <- function(x, B = 2000) { set.seed(1); b <- replicate(B, mean(sample(x, replace = TRUE)))
    list(est = mean(x), lo = unname(quantile(b, .025)), hi = unname(quantile(b, .975)), runs = length(x)) }
  pd <- dcast(g, survey + run + lambda ~ cond, value.var = "gap")[, d := real - perm]
  diff <- pd[, boot(d), by = .(survey, lambda)]
  diff <- upsert(diff, "premium_qperm_diff.csv"); print(diff[survey %in% SURVEYS], digits = 3)
  # the row h = 1 (gate fully open): is what is left there consolidation?
  h1 <- dcast(res3[h > 1 - 1e-9, .(phi = mean(phi)), by = .(survey, run, topo, cond, lambda)],
              survey + run + cond + lambda ~ topo, value.var = "phi")[, gap := 100 * (NET - DP)]
  h1w <- dcast(h1, survey + run + lambda ~ cond, value.var = "gap")[, d := real - perm]
  gate <- rbind(h1w[, c(boot(real), cond = "real"), by = .(survey, lambda)],
                h1w[, c(boot(perm), cond = "perm"), by = .(survey, lambda)],
                h1w[, c(boot(d), cond = "real - perm"), by = .(survey, lambda)])
  gate <- upsert(gate, "gate_open_qperm.csv"); print(gate[survey %in% SURVEYS], digits = 3)
  for (S in SURVEYS) {                                # the real condition must reproduce the sweep (part 3 cells)
    f <- file.path(sweep_dir(S), "unified_premium_results_random.csv"); if (!file.exists(f)) next
    sw <- dcast(fread(f)[round(lambda, 6) %in% round(LAM_PREM, 6)], lambda + run_id + social_distance_h + innovation_iul_Gamma ~ topology, value.var = "num_adopters")
    w3 <- dcast(res3[survey == S & cond == "real"], run + lambda + h + G ~ topo, value.var = "phi")
    sw[, `:=`(lk = round(lambda * 10), hk = round(social_distance_h * 24), Gk = round(innovation_iul_Gamma * 40))]
    w3[, `:=`(lk = round(lambda * 10), hk = round(h * 24), Gk = round(G * 40))]
    m <- merge(w3, sw, by.x = c("lk", "run", "hk", "Gk"), by.y = c("lk", "run_id", "hk", "Gk"))
    message(S, ": part 3 real identical to the sweep in ", sum(abs(m$NET.x * 1000 - m$NET.y) < 1e-6 & abs(m$DP.x * 1000 - m$DP.y) < 1e-6),
            " of ", nrow(m), " cells (", nrow(w3), " simulated)")
  }
}
