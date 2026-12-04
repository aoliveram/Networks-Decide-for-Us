# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# How certain is the structural premium? Joint BAM + RUN-LEVEL bootstrap
# 06b_premium_bootstrap.R
#
# The BAM standard errors of 05/06 (~5e-4) treat each of the 1025 (IUL, MSP)
# cells of a run as an independent observation. They are not: the cells of run
# k share the network k, its DP twin and the primary seed. The unit of
# replication is the RUN (24 per set since 2026-11; 96 before), and run k uses the same network,
# twin and primary draw in every seeding strategy, so contrasts between
# strategies are PAIRED by run. This script resamples run_id with
# replacement — one set of weights shared by NET, DP and every strategy — and
# refits.
#
# Model (decided 2026-10-10, see docs/MAKING-IT-BOTTOM-UP.tex §premium), per lambda:
#
#   cbind(adopters, fail) ~ strategy + strategy:topology
#                           + te(IUL, MSP, by = strategy, k = c(12, 12))
#
#   - the baseline surface varies by STRATEGY: with one shared surface, each
#     strategy's misfit leaks into the strategy x topology terms and flattens
#     the contrasts (at lambda = 1, central - random falls from -0.21 to -0.08)
#   - it does NOT vary by topology: beta_DP is defined as the constant logit
#     shift between NET and DP; a topology-specific surface would absorb the
#     premium itself. Its shape (a shift of the tipping frontier) is what the
#     link-free gap and the MSP_c shift of 06 describe
#   - te(12, 12) is where beta_DP converges; the s(k = 10) surface of 05/06
#     understates |beta| by up to ~13% at lambda = 1 and is kept as a
#     continuity column ("s10")
#   - pooled beta_DP = the unweighted mean of the per-lambda betas over the whole
#     grid ("mean", eleven lambdas 0.5-1.5 since Prompt 6.3, the headline) and over
#     0.5-1.0 ("mean_0.5-1.0", continuity with what was reported before); the
#     pooled fit of 05 has one intercept per lambda but one surface under all
#     of them, and is attenuated
#
# Two exact shortcuts make B = 1000 cheap:
#   1. The model has no run term, so the binomial likelihood of the stacked
#      cells equals that of the run-aggregated counts: a bootstrap replicate
#      with run multiplicities w is a fit on sum_r w_r * adopters_r per cell
#      (2050 rows per strategy and lambda instead of 196,800).
#   2. The joint likelihood factorizes by strategy (own intercept, surface and
#      DP shift), so the joint fit equals separate per-strategy fits; the joint
#      model is fitted once on the full sample (and checked against the
#      separate fits), the replicates refit strategy by strategy.
#
# Variants: the five seeding strategies, all with the same seed budget
# (0.40 x the network's maximum degree, ~28 seeds; the rule of 05 since
# 2026-10-10), so they differ only in where they seed. Runs under the former
# rule (0.40 x degree of the primary) are archived in _superseded/; not used.
#
# Also reported:
#   - the link-free premium: mean over the plane of Phi_NET - Phi_DP, per run,
#     with its bootstrap (and t) interval
#   - the reverse-premium corner: per cell, the paired z over the runs, and
#     a one-sided simultaneous (max-T) threshold per strategy x lambda panel
#     from the same bootstrap; a cell is a ROBUST DP win only if it clears it
#   - the statistics of 06, with intervals from the same bootstrap: the band
#     (% of the plane where NET leads by > 10 pp, and the mean gap there), the
#     channel split (beta_DP and gap of rational and social adopters, k = 10
#     surface as in 06) and the tipping shift (per IUL, the first MSP where
#     Phi >= 0.5; averaged over the IUL levels where both topologies tip).
#     MSP_c moves on the 1/24 grid, so its intervals are coarse
#
# One network set per call (--set=, default GSS_x2; GSS_x1, ATP_x2, ATP_x1).
# NET is the network with empirical homophily (whatever the survey) and DP its
# degree-preserving twin (results written before 2026-11 call NET "GSS": read as NET).
#
# Reads  output/05_unified_diffusion/<set>/unified_premium_results_<s>.csv
# Writes output/06b_premium_bootstrap/<set>/premium_bootstrap_{beta,gap,contrasts}.csv
#        output/06b_premium_bootstrap/<set>/premium_reverse_corner{,_cells}.csv
#        output/06b_premium_bootstrap/<set>/premium_bootstrap_band.csv
#        output/06b_premium_bootstrap/<set>/premium_bootstrap_replicates.csv
#        plots/06b_premium_bootstrap/<set>/premium_bootstrap.pdf
#
# Usage (from the repo root):
#   Rscript scripts/06b_premium_bootstrap.R               # GSS_x2, B = 1000, 8 cores
#   Rscript scripts/06b_premium_bootstrap.R --set=ATP_x2
#   Rscript scripts/06b_premium_bootstrap.R --B=10        # timing run (sandbox)
#   Rscript scripts/06b_premium_bootstrap.R --B=500 --cores=4
#   Rscript scripts/06b_premium_bootstrap.R --plots-only  # redraw from the CSVs
# With B < 200 everything goes to output/06b_premium_bootstrap/_test/<set>.
# --denom=open reads <set>/denom_open/ of 05 and writes to <set>/denom_open/.
# Runtime: ~1 min of loading + joint fits, then ~6.5 s per replicate and core
# (B = 1000 on 8 cores: ~14 min).
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

suppressWarnings(suppressMessages({
  library(data.table); library(mgcv); library(parallel)
  library(ggplot2); library(patchwork)
}))
Sys.setenv(OMP_NUM_THREADS = "1")

ARGS <- commandArgs(trailingOnly = TRUE)
arg_num <- function(name, default) {
  a <- sub(paste0("^--", name, "="), "", grep(paste0("^--", name, "="), ARGS, value = TRUE))
  if (length(a)) as.numeric(a) else default
}
B         <- arg_num("B", 1000)
N_CORES   <- arg_num("cores", 8)
TEST_MODE <- B < 200
PLOTS_ONLY <- "--plots-only" %in% ARGS
BOOT_SEED <- 20261010

SET <- sub("^--set=", "", grep("^--set=", ARGS, value = TRUE))
if (length(SET) == 0) SET <- "GSS_x2"
DENOM <- { a <- grep("^--denom=", ARGS, value = TRUE); if (length(a)) tolower(sub(".*=", "", a[1])) else "all" }
stopifnot(DENOM %in% c("all", "open"))   # --denom=open: the sweep of 05 --denom=open, read and written in denom_open/
dsub <- function(p) if (DENOM == "open") file.path(p, "denom_open") else p
RES_DIR   <- dsub(file.path("output/05_unified_diffusion", SET))
DATA_OUT  <- dsub(file.path(if (TEST_MODE) "output/06b_premium_bootstrap/_test" else "output/06b_premium_bootstrap", SET))
PLOTS_OUT <- dsub(file.path(if (TEST_MODE) "output/06b_premium_bootstrap/_test" else "plots/06b_premium_bootstrap", SET))
dir.create(DATA_OUT,  showWarnings = FALSE, recursive = TRUE)
dir.create(PLOTS_OUT, showWarnings = FALSE, recursive = TRUE)

MAIN <- c("central", "closeness", "eigen", "random", "marginal")
VARIANTS <- data.table(variant = MAIN,
                       path    = file.path(RES_DIR, paste0("unified_premium_results_", MAIN, ".csv")))
stopifnot(all(file.exists(VARIANTS$path)))
V <- VARIANTS$variant

# contrasts A - B (paired by run). On beta: negative = A has the LARGER premium;
# on the gap: positive = A has the larger premium.
CONTRASTS <- data.table(
  A = c("central", "random",   "central",   "central", "closeness",
        "closeness", "eigen"),
  B = c("random",  "marginal", "closeness", "eigen",   "eigen",
        "random",    "random"),
  label = c("central - random", "random - marginal", "central - closeness",
            "central - eigen", "closeness - eigen",
            "closeness - random", "eigen - random"))

# reverse-premium regions (the corner box is the one described in the design note)
REGIONS <- list(
  corner = function(G, h) h >= 0.6 & G >= 0.275 - 1e-9 & G <= 0.45 + 1e-9,
  lowG   = function(G, h) G <= 0.1 + 1e-9,
  other  = function(G, h) !(h >= 0.6 & G >= 0.275 - 1e-9 & G <= 0.45 + 1e-9) & G > 0.1 + 1e-9,
  plane  = function(G, h) rep(TRUE, length(G)))
BAND_PP <- 2      # the corner is counted as cells where DP wins by more than this

line <- function(x) message(paste(rep(x, 78), collapse = ""))
t_all <- Sys.time()

# --------------------------------- plots --------------------------------------
# Defined first so that --plots-only can redraw from the saved CSVs.
# Categorical slots in fixed order, one hue per strategy.
COLS   <- c(central = "#2a78d6", closeness = "#eb6834", eigen = "#1baf7a",
            random = "#eda100", marginal = "#e87ba4")
SHAPES <- c(central = 16, closeness = 17, eigen = 15, random = 18, marginal = 25)

draw_plots <- function(beta_tab, gap_tab, con_tab, cell_tab) {
  num_l <- function(x) as.numeric(as.character(x))
  lams  <- sort(unique(num_l(cell_tab$lambda)))
  base_theme <- theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom",
          plot.title = element_text(size = 10, face = "bold"))
  dodge <- position_dodge(width = 0.06)

  bm <- beta_tab[spec == "te12" & !grepl("^mean", lambda) & variant %in% MAIN]
  gm <- gap_tab[!grepl("^mean", lambda) & variant %in% MAIN]
  bm[, `:=`(lam = num_l(lambda), strategy = factor(variant, MAIN))]
  gm[, `:=`(lam = num_l(lambda), strategy = factor(variant, MAIN))]
  strat_plot <- function(df, y, title, ylab) {
    ggplot(df, aes(lam, .data[[y]], color = strategy, shape = strategy)) +
      geom_line(linewidth = 0.5, position = dodge) +
      geom_pointrange(aes(ymin = ci_lo, ymax = ci_hi), size = 0.45, linewidth = 0.5,
                      fill = "white", position = dodge) +
      scale_color_manual(values = COLS, name = NULL) +
      scale_shape_manual(values = SHAPES, name = NULL) +
      scale_x_continuous(breaks = lams) +
      labs(title = title, x = "λ", y = ylab) + base_theme
  }
  p_beta <- strat_plot(bm, "beta", "Premium on the odds scale (te12), run-bootstrap 95% CI",
                       expression(beta[DP]))
  p_gap  <- strat_plot(gm, "gap_pp", "Premium on the probability scale, run-bootstrap 95% CI",
                       expression(bar(Phi)[network] - bar(Phi)[DP] ~ "(pp)"))

  shown <- c("central - random", "random - marginal", "central - closeness",
             "central - eigen", "closeness - eigen")
  cm <- con_tab[!grepl("^mean", lambda) & scale %in% c("beta_te12", "gap_pp") & contrast %in% shown]
  cm[, `:=`(lam = num_l(lambda),
            scale = factor(scale, c("beta_te12", "gap_pp"), c("Δβ (te12)", "Δ gap (pp)")),
            contrast = factor(contrast, shown))]
  p_con <- ggplot(cm, aes(lam, est)) +
    geom_hline(yintercept = 0, color = "grey55", linewidth = 0.4) +
    geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), fill = "#2a78d6", alpha = 0.18) +
    geom_line(color = "#2a78d6", linewidth = 0.6) + geom_point(color = "#2a78d6", size = 2) +
    facet_grid(scale ~ contrast, scales = "free_y", switch = "y") +
    scale_x_continuous(breaks = c(0.5, 1, 1.5)) +
    labs(title = "Paired contrasts between strategies (95% CI; Δβ < 0 and Δ gap > 0: the first has the larger premium)",
         x = "λ", y = NULL) +
    base_theme + theme(strip.placement = "outside", strip.text = element_text(size = 8))

  # where DP robustly beats the network
  cc <- cell_tab[gap_pp < 0]
  cc[, `:=`(dp_pp = -gap_pp, row = factor(variant, intersect(V, unique(variant))),
            col = paste0("λ = ", num_l(lambda)))]
  p_map <- ggplot(cc, aes(G, h)) +
    geom_tile(aes(fill = dp_pp), width = 0.025, height = 1 / 24) +
    geom_point(data = cc[robust_dp == TRUE], size = 0.3, color = "grey10") +
    facet_grid(row ~ col) +
    scale_fill_gradient(low = "#C7E9C0", high = "#00441B", trans = "sqrt",
                        breaks = c(0.05, 0.5, 2, 5, 10), labels = c("0.05", "0.5", "2", "5", "10"),
                        name = "Φ(DP) − Φ(network), pp") +
    scale_x_continuous(limits = c(-0.0125, 1.0125), breaks = c(0, 0.5, 1),
                       labels = c("0", ".5", "1"), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-1 / 48, 1 + 1 / 48), breaks = c(0, 0.5, 1),
                       labels = c("0", ".5", "1"), expand = c(0, 0)) +
    labs(title = paste0("Cells where DP beats the network (", sub("_", " ", SET), "; fill); dot = robust DP win (one-sided max-T, familywise 5%, run bootstrap)"),
         x = "IUL (Γ)", y = "MSP (h)") +
    theme_minimal(base_size = 8) +
    theme(panel.grid = element_blank(), panel.background = element_rect(fill = "grey96", color = NA),
          panel.spacing = unit(0.6, "lines"), legend.position = "bottom",
          legend.key.width = unit(1.6, "cm"), plot.title = element_text(size = 9, face = "bold"),
          strip.text = element_text(size = 7))

  cairo_pdf(file.path(PLOTS_OUT, "premium_bootstrap.pdf"), width = 15, height = 7.5, onefile = TRUE)
  print((p_beta | p_gap) / p_con + plot_layout(heights = c(1, 1.1)))
  print(p_map)
  invisible(dev.off())
}

if (PLOTS_ONLY) {
  rd <- function(f) fread(file.path(DATA_OUT, f), colClasses = list(character = "lambda"))
  draw_plots(rd("premium_bootstrap_beta.csv"), rd("premium_bootstrap_gap.csv"),
             rd("premium_bootstrap_contrasts.csv"), rd("premium_reverse_corner_cells.csv"))
  message("Redrew ", file.path(PLOTS_OUT, "premium_bootstrap.pdf"), " from the CSVs in ", DATA_OUT, ".")
  quit(save = "no")
}

# ----------------- load: one (2 x 1025) x runs count matrix per panel ---------
message(format(Sys.time(), "%H:%M:%S"), "  Loading ", length(V), " variants: ",
        paste(V, collapse = ", "))
N_NODES <- NULL; LAMBDAS <- NULL; RUNS <- NULL
Y <- list()      # Y[[v]][[l]]: adopters, rows = cells (NET then DP), cols = runs
YR <- list(); YS <- list()   # the same for rational and social adopters
CELLS <- NULL    # the (G, h) of the 1025 NET rows (identical order in DP rows)
for (i in seq_len(nrow(VARIANTS))) {
  v <- VARIANTS$variant[i]
  d <- fread(VARIANTS$path[i], select = c("topology", "lambda", "run_id", "social_distance_h",
                                          "innovation_iul_Gamma", "num_adopters",
                                          "num_adopted_rational", "num_adopted_social", "N_nodes"))
  setnames(d, c("social_distance_h", "innovation_iul_Gamma"), c("h", "G"))
  d[topology == "GSS", topology := "NET"]                 # label used until 2026-11
  stopifnot(uniqueN(d$N_nodes) == 1,
            d[, .N, by = .(topology, lambda, run_id, G, h)][, all(N == 1)])
  if (is.null(N_NODES)) {
    N_NODES <- d$N_nodes[1]; LAMBDAS <- sort(unique(d$lambda)); RUNS <- sort(unique(d$run_id))
  }
  stopifnot(d$N_nodes[1] == N_NODES, identical(sort(unique(d$lambda)), LAMBDAS),
            identical(sort(unique(d$run_id)), RUNS))
  Y[[v]] <- list(); YR[[v]] <- list(); YS[[v]] <- list()
  for (l in LAMBDAS) {
    to_mat <- function(col) {
      wd <- dcast(d[lambda == l], topology + G + h ~ run_id, value.var = col)
      wd[, topology := factor(topology, c("NET", "DP"))]
      setorder(wd, topology, G, h)
      m <- as.matrix(wd[, as.character(RUNS), with = FALSE])
      stopifnot(!anyNA(m), nrow(m) %% 2 == 0)
      cg <- wd[topology == "NET", .(G, h)]
      stopifnot(isTRUE(all.equal(cg, wd[topology == "DP", .(G, h)], check.attributes = FALSE)))
      if (is.null(CELLS)) CELLS <<- cg else stopifnot(isTRUE(all.equal(CELLS, cg)))
      m
    }
    Y[[v]][[as.character(l)]]  <- to_mat("num_adopters")
    YR[[v]][[as.character(l)]] <- to_mat("num_adopted_rational")
    YS[[v]][[as.character(l)]] <- to_mat("num_adopted_social")
  }
  rm(d); invisible(gc())
}
N_RUNS  <- length(RUNS)
N_CELLS <- nrow(CELLS)
L <- as.character(LAMBDAS)
FRAME <- data.frame(topology = factor(rep(c("NET", "DP"), each = N_CELLS), c("NET", "DP")),
                    G = rep(CELLS$G, 2), h = rep(CELLS$h, 2))
message(sprintf("  %d runs x %d cells x 2 topologies x %d lambdas per variant; N = %d.",
                N_RUNS, N_CELLS, length(L), N_NODES))

# -------------------------------- the fits ------------------------------------
# y: which adopters are counted. The channel fits (rational, social) use the
# k = 10 surface of 06 and get no joint fit and no strategy contrasts.
SPECS <- list(
  te12 = list(y = "total",
              sep   = cbind(A, F) ~ topology + te(G, h, k = c(12, 12)),
              joint = cbind(A, F) ~ variant + variant:topology + te(G, h, by = variant, k = c(12, 12))),
  s10  = list(y = "total",
              sep   = cbind(A, F) ~ topology + s(G, h, k = 10),
              joint = cbind(A, F) ~ variant + variant:topology + s(G, h, by = variant, k = 10)),
  s10_rational = list(y = "rational", sep = cbind(A, F) ~ topology + s(G, h, k = 10)),
  s10_social   = list(y = "social",   sep = cbind(A, F) ~ topology + s(G, h, k = 10)))
YM <- list(total = Y, rational = YR, social = YS)
JOINT_SPECS <- names(SPECS)[!vapply(SPECS, function(s) is.null(s$joint), logical(1))]

agg_frame <- function(m, w) {
  fr <- FRAME
  fr$A <- as.vector(m %*% w)
  fr$F <- N_NODES * sum(w) - fr$A
  fr
}
fit_beta <- function(fr, form) {
  f <- tryCatch(bam(form, family = binomial(), data = fr, discrete = TRUE),
                error = function(e) NULL)
  if (is.null(f)) NA_real_ else unname(coef(f)["topologyDP"])
}
# one replicate: beta[variant, lambda, spec] for run multiplicities w
betas_for <- function(w) {
  out <- array(NA_real_, c(length(V), length(L), length(SPECS)),
               dimnames = list(V, L, names(SPECS)))
  for (v in V) for (l in L) for (s in names(SPECS)) {
    out[v, l, s] <- fit_beta(agg_frame(YM[[SPECS[[s]]$y]][[v]][[l]], w), SPECS[[s]]$sep)
  }
  out
}

# ---- point estimates: the joint BAM, checked against the separate fits -------
message(format(Sys.time(), "%H:%M:%S"), "  Joint BAMs on the full sample (", length(V),
        " variants per lambda)...")
w1 <- rep(1, N_RUNS)
joint <- list()
for (l in L) {
  jd <- do.call(rbind, lapply(V, function(v) cbind(agg_frame(Y[[v]][[l]], w1),
                                                     variant = factor(v, V))))
  for (s in JOINT_SPECS) {
    f  <- bam(SPECS[[s]]$joint, family = binomial(), data = jd, discrete = TRUE)
    pt <- summary(f)$p.table
    rn <- paste0("variant", V, ":topologyDP")
    joint[[length(joint) + 1]] <- data.table(variant = V, lambda = l, spec = s,
      beta = pt[rn, 1], bam_se = pt[rn, 2], dev_expl = summary(f)$dev.expl)
  }
}
joint <- rbindlist(joint)
t_rep <- Sys.time()
beta_hat <- betas_for(w1)
t_rep <- as.numeric(difftime(Sys.time(), t_rep, units = "secs"))
joint[, beta_sep := beta_hat[cbind(variant, lambda, spec)]]
dev_js <- joint[, max(abs(beta - beta_sep))]
message(sprintf("  Joint vs. separate fits: max |diff| in beta_DP = %.1e (%s).", dev_js,
                if (dev_js < 5e-3) "same model, as expected" else "CHECK"))
message(sprintf("  One replicate takes %.1f s; B = %d on %d cores -> ~%.0f min.",
                t_rep, B, N_CORES, B * t_rep / N_CORES / 60))

# ------------------------------ the bootstrap ---------------------------------
set.seed(BOOT_SEED)
W <- t(replicate(B, tabulate(sample.int(N_RUNS, N_RUNS, replace = TRUE), N_RUNS)))
message(format(Sys.time(), "%H:%M:%S"), "  Bootstrap: B = ", B, " run resamples (shared by ",
        "NET, DP and every variant), ", N_CORES, " cores...")
t_b <- Sys.time()
reps <- mclapply(seq_len(B), function(b) betas_for(W[b, ]), mc.cores = N_CORES)
bad <- vapply(reps, function(x) inherits(x, "try-error") || is.null(x), logical(1))
if (any(bad)) stop("Bootstrap worker failure in ", sum(bad), " replicates")
BETA <- simplify2array(reps)                 # [variant, lambda, spec, b]
dimnames(BETA)[[4]] <- seq_len(B)
el_b <- as.numeric(difftime(Sys.time(), t_b, units = "mins"))
message(sprintf("  Done in %.1f min (%.2f s per replicate per core); failed fits: %d of %d.",
                el_b, 60 * el_b * N_CORES / B, sum(is.na(BETA)), length(BETA)))

ci_lo <- function(x) unname(quantile(x, 0.025, na.rm = TRUE))
ci_hi <- function(x) unname(quantile(x, 0.975, na.rm = TRUE))
p_boot <- function(x) {
  x <- x[!is.na(x)]
  max(1 / length(x), min(1, 2 * min(mean(x <= 0), mean(x >= 0))))
}
MEAN_SETS <- list(mean = L, `mean_0.5-1.0` = L[as.numeric(L) <= 1 + 1e-9])   # headline: the whole grid
lam_label <- c(L, names(MEAN_SETS))
is_mean <- function(l) l %in% names(MEAN_SETS)

# ---- beta_DP: per lambda and lambda-mean ------------------------------------
beta_tab <- rbindlist(lapply(V, function(v) rbindlist(lapply(names(SPECS), function(s) {
  rbindlist(lapply(lam_label, function(l) {
    if (is_mean(l)) { m <- MEAN_SETS[[l]]; est <- mean(beta_hat[v, m, s]); bs <- colMeans(BETA[v, m, s, ]) }
    else             { est <- beta_hat[v, l, s];      bs <- BETA[v, l, s, ] }
    data.table(variant = v, lambda = l, spec = s, beta = est,
               ci_lo = ci_lo(bs), ci_hi = ci_hi(bs), boot_se = sd(bs, na.rm = TRUE),
               n_fail = sum(is.na(bs)))
  }))
}))))
beta_tab <- merge(beta_tab, joint[, .(variant, lambda, spec, bam_se, dev_expl)],
                  by = c("variant", "lambda", "spec"), all.x = TRUE, sort = FALSE)
beta_tab[, se_inflation := boot_se / bam_se]

# ---- link-free premium: mean plane gap per run ------------------------------
# D[[v]][[l]]: cells x runs paired differences Phi_NET - Phi_DP
D <- lapply(Y, function(yv) lapply(yv, function(m)
  (m[seq_len(N_CELLS), , drop = FALSE] - m[N_CELLS + seq_len(N_CELLS), , drop = FALSE]) / N_NODES))
GAPR <- sapply(V, function(v) sapply(L, function(l) colMeans(D[[v]][[l]])), simplify = "array")
dimnames(GAPR) <- list(RUNS, L, V)           # [run, lambda, variant]
gap_boot <- function(x) as.vector(W %*% x) / N_RUNS      # x: one value per run
t_ci <- function(x) mean(x) + c(-1, 1) * qt(0.975, length(x) - 1) * sd(x) / sqrt(length(x))
run_series <- function(v, l) if (is_mean(l)) rowMeans(GAPR[, MEAN_SETS[[l]], v]) else GAPR[, l, v]

gap_tab <- rbindlist(lapply(V, function(v) rbindlist(lapply(lam_label, function(l) {
  x <- run_series(v, l); bs <- gap_boot(x); tc <- t_ci(x)
  data.table(variant = v, lambda = l, gap_pp = 100 * mean(x),
             ci_lo = 100 * ci_lo(bs), ci_hi = 100 * ci_hi(bs),
             t_lo = 100 * tc[1], t_hi = 100 * tc[2])
}))))

# ---- contrasts (paired by run) ----------------------------------------------
con_tab <- rbindlist(lapply(seq_len(nrow(CONTRASTS)), function(i) {
  a <- CONTRASTS$A[i]; b <- CONTRASTS$B[i]
  rbindlist(lapply(lam_label, function(l) {
    rows <- lapply(JOINT_SPECS, function(s) {
      if (is_mean(l)) {
        m <- MEAN_SETS[[l]]
        est <- mean(beta_hat[a, m, s]) - mean(beta_hat[b, m, s])
        bs  <- colMeans(BETA[a, m, s, ]) - colMeans(BETA[b, m, s, ])
      } else {
        est <- beta_hat[a, l, s] - beta_hat[b, l, s]
        bs  <- BETA[a, l, s, ] - BETA[b, l, s, ]
      }
      data.table(scale = paste0("beta_", s), est = est, ci_lo = ci_lo(bs), ci_hi = ci_hi(bs),
                 p_boot = p_boot(bs), t_lo = NA_real_, t_hi = NA_real_)
    })
    x <- run_series(a, l) - run_series(b, l); bs <- gap_boot(x); tc <- t_ci(x)
    rows[[length(rows) + 1]] <- data.table(scale = "gap_pp", est = 100 * mean(x),
      ci_lo = 100 * ci_lo(bs), ci_hi = 100 * ci_hi(bs), p_boot = p_boot(bs),
      t_lo = 100 * tc[1], t_hi = 100 * tc[2])
    cbind(data.table(contrast = CONTRASTS$label[i], A = a, B = b, lambda = l), rbindlist(rows))
  }))
}))

# ---- the statistics of 06: band, channel gaps, tipping shift ---------------
# Each is a function of the cell means over runs, so a replicate is the same
# statistic on the weighted cell means. Column 1 = the full sample.
message(format(Sys.time(), "%H:%M:%S"), "  Band, channel and tipping-shift statistics...")
WA <- rbind(rep(1, N_RUNS), W)                       # (B + 1) x runs
HS <- sort(unique(CELLS$h)); NH <- length(HS); NG <- N_CELLS / NH
stopifnot(NG == uniqueN(CELLS$G), all(CELLS$h == rep(HS, NG)))   # sorted by G, then h
cell_means <- function(m) {                          # -> list(NET, DP), cells x (B + 1)
  p <- sweep(m %*% t(WA), 2, N_NODES * rowSums(WA), "/")
  list(NET = p[seq_len(N_CELLS), , drop = FALSE], DP = p[N_CELLS + seq_len(N_CELLS), , drop = FALSE])
}
# per IUL level, the first MSP where Phi >= 0.5 (NA if it never tips): NG x (B + 1)
first_tip <- function(p) {
  a <- array(p >= 0.5, c(NH, NG, ncol(p)))
  lead <- !a[1, , ]; n_lead <- lead + 0
  for (r in 2:NH) { lead <- lead & !a[r, , ]; n_lead <- n_lead + lead }
  hc <- HS[pmin(n_lead + 1, NH)]
  hc[n_lead >= NH] <- NA
  matrix(hc, NG)
}
band_tab <- list()
for (v in V) {
  per_l <- list()
  for (l in L) {
    pt <- cell_means(Y[[v]][[l]]); pr <- cell_means(YR[[v]][[l]]); ps <- cell_means(YS[[v]][[l]])
    gap <- pt$NET - pt$DP
    big <- gap > 0.10
    tg <- first_tip(pt$NET); td <- first_tip(pt$DP)
    both <- !is.na(tg) & !is.na(td)
    tg[!both] <- NA; td[!both] <- NA
    per_l[[l]] <- rbind(
      band_pct        = 100 * colMeans(big),
      band_gap_pp     = 100 * colSums(gap * big) / colSums(big),
      gap_rational_pp = 100 * colMeans(pr$NET - pr$DP),
      gap_social_pp   = 100 * colMeans(ps$NET - ps$DP),
      mspc_net        = colMeans(tg, na.rm = TRUE),
      mspc_dp         = colMeans(td, na.rm = TRUE),
      mspc_shift      = colMeans(td - tg, na.rm = TRUE),
      mspc_ratio      = colMeans(td, na.rm = TRUE) / colMeans(tg, na.rm = TRUE))
  }
  for (mn in names(MEAN_SETS)) per_l[[mn]] <- Reduce(`+`, per_l[MEAN_SETS[[mn]]]) / length(MEAN_SETS[[mn]])
  for (l in lam_label) for (st in rownames(per_l[[l]])) {
    x <- per_l[[l]][st, ]
    band_tab[[length(band_tab) + 1]] <- data.table(variant = v, lambda = l, stat = st,
      est = x[1], ci_lo = ci_lo(x[-1]), ci_hi = ci_hi(x[-1]), n_na = sum(is.na(x[-1])))
  }
}
band_tab <- rbindlist(band_tab)

# ---- the reverse-premium corner: cell-level paired z + simultaneous max-T ----
message(format(Sys.time(), "%H:%M:%S"), "  Reverse-premium corner: cell z and max-T thresholds...")
cell_tab <- list(); corner_tab <- list()
for (v in V) for (l in L) {
  dm  <- D[[v]][[l]]
  gap <- rowMeans(dm)
  se  <- apply(dm, 1, sd) / sqrt(N_RUNS)
  ok  <- se > 0                               # cells that vary across runs at all
  z   <- ifelse(ok, gap / se, 0)
  gst <- dm %*% t(W) / N_RUNS                 # cells x B bootstrap gaps
  # one-sided familywise 5%: how negative can the most negative centred cell
  # statistic get by chance alone?
  min_t <- apply((gst[ok, , drop = FALSE] - gap[ok]) / se[ok], 2, min)
  q_sim <- -unname(quantile(min_t, 0.05))
  robust <- ok & z < -q_sim
  cell_tab[[length(cell_tab) + 1]] <- data.table(variant = v, lambda = l, G = CELLS$G, h = CELLS$h,
    gap_pp = 100 * gap, se_pp = 100 * se, z = z, q_sim = q_sim, robust_dp = robust)
  for (r in names(REGIONS)) {
    in_r <- REGIONS[[r]](CELLS$G, CELLS$h)
    dp   <- in_r & gap < 0
    mbs  <- colMeans(gst[in_r, , drop = FALSE])
    corner_tab[[length(corner_tab) + 1]] <- data.table(
      variant = v, lambda = l, region = r, n_cells = sum(in_r),
      n_dp = sum(dp), n_dp_band = sum(in_r & gap < -BAND_PP / 100),
      n_pointwise = sum(dp & z < -2), n_robust = sum(in_r & robust), q_sim = q_sim,
      max_dp_pp = if (any(dp)) -100 * min(gap[dp]) else 0,
      max_dp_pp_robust = if (any(in_r & robust)) -100 * min(gap[in_r & robust]) else 0,
      mean_gap_pp = 100 * mean(gap[in_r]),
      mean_ci_lo = 100 * ci_lo(mbs), mean_ci_hi = 100 * ci_hi(mbs))
  }
}
cell_tab   <- rbindlist(cell_tab)
corner_tab <- rbindlist(corner_tab)
corner_tab[, verdict := fifelse(n_robust == 0, "noise",
                        fifelse(max_dp_pp_robust >= BAND_PP, "robust (> 2 pp)",
                        fifelse(max_dp_pp_robust >= 0.2, "robust, small (0.2-2 pp)",
                                "detectable, negligible (< 0.2 pp)")))]

# --------------------------------- save ---------------------------------------
fwrite(beta_tab,   file.path(DATA_OUT, "premium_bootstrap_beta.csv"))
fwrite(gap_tab,    file.path(DATA_OUT, "premium_bootstrap_gap.csv"))
fwrite(con_tab,    file.path(DATA_OUT, "premium_bootstrap_contrasts.csv"))
fwrite(corner_tab, file.path(DATA_OUT, "premium_reverse_corner.csv"))
fwrite(cell_tab,   file.path(DATA_OUT, "premium_reverse_corner_cells.csv"))
fwrite(band_tab,   file.path(DATA_OUT, "premium_bootstrap_band.csv"))
fwrite(as.data.table(as.table(BETA))[, .(variant = V1, lambda = V2, spec = V3,
                                          b = as.integer(V4), beta = N)],
       file.path(DATA_OUT, "premium_bootstrap_replicates.csv"))

# -------------------------------- report --------------------------------------
fmt_ci <- function(e, lo, hi, d = 3) sprintf(paste0("%.", d, "f [%.", d, "f, %.", d, "f]"), e, lo, hi)
line("="); message("beta_DP (te12) WITH RUN-BOOTSTRAP 95% CI   (B = ", B, ")"); line("=")
print(dcast(beta_tab[spec == "te12", .(variant, lambda, ci = fmt_ci(beta, ci_lo, ci_hi))],
            variant ~ factor(lambda, lam_label), value.var = "ci"))
line("-"); message("Same, continuity spec s(k = 10) of 05/06"); line("-")
print(dcast(beta_tab[spec == "s10", .(variant, lambda, ci = fmt_ci(beta, ci_lo, ci_hi))],
            variant ~ factor(lambda, lam_label), value.var = "ci"))
line("-"); message("Bootstrap SE / naive BAM SE (te12)"); line("-")
print(dcast(beta_tab[spec == "te12" & !grepl("^mean", lambda)], variant ~ lambda,
            value.var = "se_inflation"), digits = 3)
line("-"); message("LINK-FREE PREMIUM: mean plane gap (pp), bootstrap CI"); line("-")
print(dcast(gap_tab[, .(variant, lambda, ci = fmt_ci(gap_pp, ci_lo, ci_hi, 2))],
            variant ~ factor(lambda, lam_label), value.var = "ci"))
line("-"); message("CONTRASTS (paired by run), lambda-mean over the whole grid   [beta: < 0 = A larger premium]"); line("-")
print(con_tab[lambda == "mean", .(contrast, scale, est = round(est, 3),
                                  ci = sprintf("[%.3f, %.3f]", ci_lo, ci_hi), p_boot = signif(p_boot, 2))])
line("-"); message("CONTRASTS per lambda: beta (te12) and gap (pp)"); line("-")
print(dcast(con_tab[scale %in% c("beta_te12", "gap_pp"),
                    .(contrast, scale, lambda, ci = fmt_ci(est, ci_lo, ci_hi, 2))],
            contrast + scale ~ factor(lambda, lam_label), value.var = "ci"))
line("-"); message("CHANNEL SPLIT: beta_DP of rational and social adopters (k = 10)"); line("-")
print(dcast(beta_tab[spec %in% c("s10_rational", "s10_social"),
                     .(variant, spec, lambda, ci = fmt_ci(beta, ci_lo, ci_hi))],
            variant + spec ~ factor(lambda, lam_label), value.var = "ci"))
line("-"); message("BAND AND TIPPING SHIFT (statistics of 06)"); line("-")
print(dcast(band_tab[, .(variant, stat, lambda, ci = fmt_ci(est, ci_lo, ci_hi))],
            stat + variant ~ factor(lambda, lam_label), value.var = "ci"), nrows = 100)
line("-"); message("REVERSE-PREMIUM CORNER (robust = clears the max-T threshold)"); line("-")
print(corner_tab[region != "plane", .(variant, lambda, region, n_dp, n_dp_band, n_pointwise,
                                      n_robust, max_dp_pp = round(max_dp_pp, 3),
                                      max_robust = round(max_dp_pp_robust, 3),
                                      mean_gap = fmt_ci(mean_gap_pp, mean_ci_lo, mean_ci_hi, 2),
                                      verdict)], nrows = 500)

draw_plots(beta_tab, gap_tab, con_tab, cell_tab)

message("\n", format(Sys.time(), "%H:%M:%S"), "  Saved CSVs in ", DATA_OUT, " and ",
        file.path(PLOTS_OUT, "premium_bootstrap.pdf"), " (total ",
        round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), " min).")
