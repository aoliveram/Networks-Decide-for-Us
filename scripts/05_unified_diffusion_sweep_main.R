# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Runner: the whole relaunch, from networks to diagnostics
# 05_unified_diffusion_sweep_main.R
#
# Each step runs in its own R session; every step is resumable or cheap:
#   1. 02_network_calibrated.R  per survey (skipped if the networks exist)
#   2. 05_engine_check.R        once (exactness of the engine; ~1 min) and
#      05_netdiffuser_reference.R once (same adopters as netdiffuseR; ~1 min)
#   3. 05 sweep                 per survey x level x seeding, all exposure conditions
#                               (checkpoints per condition and network: an interrupted
#                               run resumes where it stopped)
#   4. 06                       per set and seeding (lambda sensitivity)
#   5. 06b                      per set (joint BAM + run bootstrap, B = 1000)
#   6. 06c                      per set (exposure axis)
#   7. 06d                      per survey, with both levels (x2 - x1 against the same DP twin)
#   8. 06e                      consolidation: q vs Blau attributes, corner 2 x 2, premium with permuted q
#   9. 06f                      rule robustness: complements in shares (lambda(Gamma) paths) and
#                               Tur's gamma form (new base-exposure sweep, ~2.5 min for 4 sets x 5 seedings);
#                               GSS and ATP sets only
#  10. 07                       per survey (structural diagnosis: x2, x1, DP)
#  11. 06j                      the reverse corner by survey x seeding x lambda (x2, all five seedings)
#  12. 06i                      q in the GSS format vs c09 (ELSOC only; ~1 min)
# Sets: <SURVEY>_<LEVEL>, SURVEY in GSS, ATP, GSS14, ELSOC (PR #5); LEVEL in x2 (main), x1.
# ELSOC and GSS14 sweep 13 exposure conditions (+ the ideology theta arm), ~1.7 min per
# survey x level x seeding.
#
# lambda grid: 0.5-1.5 every 0.1 (11 values; LAMBDA_GRID of 05_unified_engine.R) since Prompt 6.3
# (2026-11-16); it was 0.5-1.0 (6 values). The checkpoints' fingerprints include the grid.
# Cost on 8 performance cores with the 0.5-1.0 grid (2026-11-05: 99 min in all; the four surveys
# ~3.6 h on 2026-11-12): ~1.2 min per survey x level x seeding with all 9 conditions; 06b ~17 min
# per set (B = 1000); the rest a few minutes. The 11-value grid costs ~1.8 times as much.
#
# Usage (repo root; log with 2>&1 | tee logs/05_main.log):
#   Rscript scripts/05_unified_diffusion_sweep_main.R
#   Rscript scripts/05_unified_diffusion_sweep_main.R --surveys=GSS --levels=x2 --seedings=random,central
#   Rscript scripts/05_unified_diffusion_sweep_main.R --skip-analysis      # only steps 1-3
#   Rscript scripts/05_unified_diffusion_sweep_main.R --skip-sweep         # only steps 4-10
#   Rscript scripts/05_unified_diffusion_sweep_main.R --surveys=ELSOC,GSS14
#   Rscript scripts/05_unified_diffusion_sweep_main.R --surveys=GSS,ATP,GSS14,ELSOC --denom=open
#     --denom=open (X1, 2026-12-01: exposure over the ties that pass the gate) is passed to every step
#     (05, 06, 06b, 06c, 06d, 06e, 06f, 07, 06j, 06i), which read and write in denom_open/ subfolders;
#     the two engine checks run as always. --denom=all (default) = the calls of before, unchanged.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
ARGS <- commandArgs(trailingOnly = TRUE)
arg_list <- function(k, d) { a <- grep(paste0("^--", k, "="), ARGS, value = TRUE)
  if (length(a)) strsplit(sub(".*=", "", a[1]), ",")[[1]] else d }
SURVEYS  <- toupper(arg_list("surveys", c("GSS", "ATP")))
LEVELS   <- tolower(arg_list("levels", c("x2", "x1")))
SEEDINGS <- arg_list("seedings", c("random", "central", "marginal", "closeness", "eigen"))
stopifnot(all(SURVEYS %in% c("GSS", "ATP", "GSS14", "ELSOC")), all(LEVELS %in% c("x1", "x2")),
          all(SEEDINGS %in% c("random", "central", "marginal", "closeness", "eigen")))
SKIP_ANALYSIS <- "--skip-analysis" %in% ARGS; SKIP_SWEEP <- "--skip-sweep" %in% ARGS
DENOM <- tolower(arg_list("denom", "all")[1]); stopifnot(DENOM %in% c("all", "open"))
DA <- if (DENOM == "open") "--denom=open" else character(0)   # passed to every step; with all, the calls of before
ALL_FIVE <- setequal(SEEDINGS, c("random", "central", "marginal", "closeness", "eigen"))

rscript <- file.path(R.home("bin"), "Rscript")
banner  <- function(...) {
  message("\n", paste(rep("=", 78), collapse = ""))
  message(format(Sys.time(), "%H:%M:%S"), "  ", ...)
  message(paste(rep("=", 78), collapse = ""))
}
run <- function(script, args = character(0), fatal = TRUE) {
  st <- system2(rscript, c(file.path("scripts", script), args))
  if (st != 0) { msg <- paste0(script, " ", paste(args, collapse = " "), " failed (exit ", st, ")")
                 if (fatal) stop(msg) else warning(msg) }
  invisible(st)
}
t_all <- Sys.time()

if (!SKIP_SWEEP) {
for (s in SURVEYS) {
  if (!all(file.exists(file.path("data/02_calibrated_networks", paste0(s, c("_x1.rds", "_x2.rds")))))) {
    banner("NETWORKS: ", s); run("02_network_calibrated.R", paste0("--survey=", s))
  }
}
banner("ENGINE CHECK"); run("05_engine_check.R")
banner("netdiffuseR REFERENCE"); run("05_netdiffuser_reference.R")

for (s in SURVEYS) for (l in LEVELS) for (sd in SEEDINGS) {
  banner("SWEEP ", s, "_", l, " | seeding ", toupper(sd))
  run("05_unified_diffusion_sweep.R", c(paste0("--survey=", s), paste0("--level=", l), paste0("--seeding=", sd), DA))
}
}

if (!SKIP_ANALYSIS) {
  for (s in SURVEYS) for (l in LEVELS) {
    set <- paste0(s, "_", l)
    for (sd in SEEDINGS) { banner("06 ", set, " | ", sd); run("06_premium_sensitivity.R", c(paste0("--set=", set), paste0("--seeding=", sd), DA), fatal = FALSE) }
    if (ALL_FIVE) { banner("06b ", set); run("06b_premium_bootstrap.R", c(paste0("--set=", set), DA), fatal = FALSE) }
    banner("06c ", set); run("06c_exposure_axis.R", c(paste0("--set=", set), DA), fatal = FALSE)
  }
  if (all(c("x1", "x2") %in% LEVELS))
    for (s in SURVEYS) { banner("06d ", s); run("06d_closure_contrast.R", c(paste0("--survey=", s), DA), fatal = FALSE) }
  if ("x2" %in% LEVELS) { banner("06e consolidation"); run("06e_consolidation.R", c(paste0("--surveys=", paste(SURVEYS, collapse = ",")), DA), fatal = FALSE) }
  S6F <- intersect(SURVEYS, c("GSS", "ATP"))            # 06f is about the rule: GSS and ATP sets
  if (length(S6F)) {
    banner("06f rule robustness")
    run("06f_rule_robustness.R", c(paste0("--sets=", paste(outer(S6F, LEVELS, paste, sep = "_"), collapse = ",")),
                                   paste0("--seedings=", paste(SEEDINGS, collapse = ",")), DA), fatal = FALSE)
  }
  for (s in SURVEYS) { banner("07 ", s); run("07_structural_diagnosis.R", c(paste0("--survey=", s), DA), fatal = FALSE) }
  if ("x2" %in% LEVELS) { banner("06j corner by seeding"); run("06j_corner_by_seeding.R", DA, fatal = FALSE) }
  if ("ELSOC" %in% SURVEYS && "x2" %in% LEVELS) { banner("06i q format (ELSOC)"); run("06i_q_format.R", DA, fatal = FALSE) }
}

banner("ALL DONE (denominator ", DENOM, ") in ", round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), " min")
message("Sweep:    output/05_unified_diffusion/<set>/  (unified_premium_results_<seeding>.csv, exposure_axis_<seeding>.rds)")
message("Premium:  output/06_premium_sensitivity/<set>/, output/06b_premium_bootstrap/<set>/, output/06c_exposure_axis/<set>/,")
message("          output/06d_closure_contrast/, output/06e_consolidation/, output/06f_rule_robustness/, output/06i_q_format/")
message("          output/06j_corner_by_seeding/")
message("Figures:  plots/05_unified_diffusion/<set>/, plots/06*/<set>/, plots/07_structural_diagnosis/<survey>/")
