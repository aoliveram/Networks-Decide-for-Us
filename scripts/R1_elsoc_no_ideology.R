# R1. How much of the ELSOC premium depends on ideology in the ties and in the gate? (2 x 2: ties with / without
# ideology homophily x gate distance with / without ideology; plus q permuted across nodes, seed 7000 + run, as 06e.)
# "Ties without": 02 recalibrated with education, religion and sex only: no ideology target, no common ideology term,
# and the x2 rewiring does not hold the ideology mixing. Measured: no ideology homophily is left (same
# ideology 0.510 against 0.511 by chance), and the networks have less clustering (0.110 against 0.121). Note: dropping ideology from the Gower distance changes the meaning of a given h (4 attributes, not 5).
# Rscript scripts/R1_elsoc_no_ideology.R [--test]
source("scripts/R_common.R"); OUT <- out_dir("R1_elsoc_no_ideology")
with_t <- nets_of("ELSOC")
no_t <- gen_nets("ELSOC", "R1_no_ideology", list(
  c('CFG <- survey_config(SURVEY)\n', 'CFG <- survey_config(SURVEY); CFG$dims <- Filter(function(d) d$attr != "ideol", CFG$dims); CFG$cats <- setdiff(CFG$cats, "ideol")\n'),
  c('HOM_ATTRS <- if (SURVEY == "ELSOC") c("sex", "relig", "ideol")', 'HOM_ATTRS <- if (SURVEY == "ELSOC") c("sex", "relig")')))
stopifnot(all(mapply(function(a, b) identical(V(a)$mur_score, V(b)$mur_score) && identical(V(a)$ideol, V(b)$ideol), with_t, no_t)))
cat("Same nodes in both sets of networks, node by node (q and ideology): yes\n")
BL <- c("age", "educ_num", "sex", "relig", "ideol"); gower_cols <- function(g, cols) { g$blau <- cols; gower_of(g) }
same_id <- function(g) { e <- as_edgelist(g, names = FALSE); mean(V(g)$ideol[e[, 1]] == V(g)$ideol[e[, 2]]) }
assort_q <- function(g) assortativity(g, V(g)$mur_score)
r2 <- function(g, cols) summary(lm(reformulate(cols, "mur_score"), as_data_frame(g, "vertices")))$r.squared
exp_id <- mean(vapply(with_t, function(g) { p <- table(V(g)$ideol) / vcount(g); sum(p^2) }, 0))
ST <- rbindlist(lapply(list(with_ideology = with_t, without_ideology = no_t), function(L) data.table(
  same_ideology = mean(sapply(L, same_id)), chance = exp_id, assort_q = mean(sapply(L, assort_q)), mean_degree = mean(sapply(L, function(g) mean(degree(g)))),
  transitivity = mean(sapply(L, transitivity)))), idcol = "ties")
ST[, `:=`(r2_q_with_ideol = mean(sapply(with_t, r2, BL)), r2_q_without = mean(sapply(with_t, r2, setdiff(BL, "ideol"))))]
fwrite(ST, file.path(OUT, "structure.csv")); cat("\nSTRUCTURE\n"); print(ST, digits = 3)
R <- list()
for (ti in c("with", "without")) for (ga in c("with", "without")) for (qc in c("real", "perm")) {
  lab <- sprintf("R1 ties_%s gate_%s q_%s", ti, ga, qc); L <- if (ti == "with") with_t else no_t; cols <- if (ga == "with") BL else setdiff(BL, "ideol")
  R[[lab]] <- run_config(lab, function(k) { g <- L[[k]]; q <- V(g)$mur_score; if (qc == "perm") { set.seed(7000 + k); q <- sample(q) }
    sim_net(g, k, d_mat = gower_cols(g, cols), q = q) })[, `:=`(ties = ti, gate = ga, qc = qc)]
  stamp(lab, " done") }
check_05("R1 ties_with gate_with q_real", "ELSOC")
d <- with_means(rbindlist(R)[, survey := "ELSOC"])
SU <- summarise_gap(d, c("survey", "config", "ties", "gate", "qc", "denom", "region", "lam")); fwrite(SU, file.path(OUT, "premium.csv"))
real <- d[qc == "real"]; PA <- paired(real, "R1 ties_with gate_with q_real"); fwrite(PA, file.path(OUT, "paired_vs_main.csv"))
cs <- merge(real[, .(ties, gate, denom, region, lam, run, real = gap)], d[qc == "perm", .(ties, gate, denom, region, lam, run, perm = gap)], by = c("ties", "gate", "denom", "region", "lam", "run"))
setorder(cs, run); CS <- cs[, { b <- bci(real - perm); .(consolidation = b[1], lo = b[2], hi = b[3]) }, by = .(ties, gate, denom, region, lam)]; fwrite(CS, file.path(OUT, "consolidation.csv"))
show <- c("mean", "0.7", "1.0", "1.5")
cat("\nPREMIUM, whole plane (pp)\n"); print(SU[region == "plane" & lam %in% show & qc == "real", .(denom, ties, gate, lam, premium = fp(premium, lo, hi))][order(denom, lam)])
cat("\nDIFFERENCE WITH THE MAIN NETWORKS (paired)\n"); print(PA[region == "plane" & lam %in% show, .(denom, config, lam, d = fp(d_gap, lo, hi))][order(denom, lam)])
cat("\nCONSOLIDATION (real q - permuted q)\n"); print(CS[region %in% c("plane", "h_1") & lam %in% show, .(denom, region, ties, gate, lam, c = fp(consolidation, lo, hi))][order(denom, region, lam)])
stamp("R1 done")
