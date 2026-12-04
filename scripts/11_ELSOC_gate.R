# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# THE GATE IN THE DATA (X4, exploratory): do dissimilar confidants count? 11_ELSOC_gate.R  (Prompt 9.1-B, 2026-12-02)
#
# The engine lets only SIMILAR adopting contacts push (Gower distance d_ij < h: the gate) and divides by all contacts
# ("all") or by the similar ones only ("open", the main denominator since X1, 2026-12-01). Two questions the model
# assumes and ELSOC can look at, with the structural exposure of S7 (10_ELSOC_rule.R):
#   Q1 (denominator)  do DISSIMILAR confidants who do not take part hold participation back? ("all": yes, as much as
#                     similar ones; "open": not at all)
#   Q2 (gate)         do SIMILAR confidants who take part push more than DISSIMILAR ones who take part? (gate: only
#                     similar ones push; no gate: the same)
# Data, exactly as S7 of 10_ELSOC_rule.R: egos of 2017 who name a movement (c22: y = c22 >= 2; efficacy G = c21_05;
# q = q_c09 of 2016) and their 2017 confidants (r13, up to five). The participation of a confidant is not observed:
# p_j = probability that a person with its attributes takes part (weighted logit on the 2017 cross-section, the first
# stage of S7). Gower distance ego-confidant with the attributes and coding of the ELSOC gate (g$blau: age, educ_num,
# sex, relig, ideol; numeric ranges of the 2018 node pool; confidant ideology as perceived by the ego).
# For each threshold h (similar: d_ij < h), per ego i with n_i confidants, S_i similar and D_i dissimilar:
#   E_all  = sum_{S} p_j / n_i        the engine with the main gate and the "all" denominator
#   E_open = sum_{S} p_j / |S_i|      the "open" denominator (0 if no similar confidant)
#   E_dis  = sum_{D} p_j / n_i        exposure from dissimilar confidants (0 under the gate)
#   E_struct = E_all + E_dis          no gate (h = 1): S7
# Models (weighted logit, controls G, q and the ego's own attributes as S7 P3; lambda = b_E / -b_q, units of q):
#   M0       E_struct                                    S7 P3, reproduced
#   M_all    E_all                                       gate + "all"
#   M_open   E_open                                      gate + "open"
#   M_split  E_all + E_dis                               Q2: b_dis = b_all (no gate) vs b_dis = 0 (gate)
#   M_count  a_S, n_S - a_S, a_D, n_D - a_D (expected counts)   Q1: coefficient of n_D - a_D (dissimilar non-takers):
#            negative under a fractional rule with all contacts in the denominator, 0 under "open"
#   M_enc    E_all + E_open                              encompassing: which one carries the signal
# Fit: AIC by h for M_all and M_open against M0; differences with bootstrap intervals.
# Inference: bootstrap of respondents of 2017 with BOTH stages re-estimated in every draw (as S7 in 10; B draws).
# NOT causal: E is a projection of the confidants' attributes, the confidants are the ego's own report, homophily and
# shared context are not removed (only the ego's own attributes are controlled). n ~ 1 240 egos and at most five
# confidants each: little power to tell the denominators apart (see the intervals).
#
# Outputs: output/11_ELSOC_gate/{describe,estimates,aic}.csv (not microdata) ; plots/11_ELSOC_gate/gate_by_h.pdf
# Usage (repo root): Rscript scripts/11_ELSOC_gate.R [--B=1000] [--cores=3] [--no-kin] 2>&1 | tee logs/11_ELSOC_gate.log
#   --no-kin: friends and acquaintances only (sensitivity; outputs with suffix _nokin)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
suppressWarnings(suppressMessages({ library(data.table); library(parallel); library(ggplot2) }))
source("scripts/01_survey_data.R")
ARGS <- commandArgs(trailingOnly = TRUE)
arg <- function(k, d) { a <- grep(paste0("^--", k, "="), ARGS, value = TRUE); if (length(a)) sub(".*=", "", a[1]) else d }
B <- as.integer(arg("B", 1000)); NC <- as.integer(arg("cores", 3)); NOKIN <- "--no-kin" %in% ARGS
SFX <- if (NOKIN) "_nokin" else ""
OUT <- "output/11_ELSOC_gate"; FIG <- "plots/11_ELSOC_gate"
for (p in c(OUT, FIG)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
options(width = 200)
HS <- c(0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60)
t0 <- Sys.time()
wlogit <- function(f, dat) suppressWarnings(glm(f, family = binomial, data = dat, weights = w))

# ---- data: the S7 frame of 10_ELSOC_rule.R ---------------------------------------------------------------
d <- elsoc_panel()
ATTR <- c("sex", "agegrp", "educ", "relig", "ideol")
p17 <- d[year == 2017][complete.cases(d[year == 2017, ..ATTR])][, ypop := as.integer(named & !is.na(own) & own >= 2)]
F1 <- ypop ~ sex + agegrp + educ + relig + ideol
al <- elsoc_alters(2)[ola == 2][, agegrp := age_group(age)]
al <- al[complete.cases(al[, ..ATTR])]
r7 <- d[year == 2017 & named == TRUE & !is.na(own), .(id, w, y = as.integer(own >= 2), E = ((fam - 1) / 4 + (fri - 1) / 4) / 2,
                                                        G = (eff - 1) / 4, sex, agegrp, educ, relig, ideol, age, educ_num)]
r7 <- merge(r7, al[, .N, by = .(id = idencuesta)][, .(id)], by = "id")
r7 <- merge(r7, d[year == 2016 & !is.na(q_c09), .(id, q = q_c09)], by = "id")
r7 <- r7[complete.cases(r7[, c("y", "E", "G", "q", ATTR), with = FALSE])]
# check: the S7 sample and its P3 estimate (10_ELSOC_rule.R) are reproduced
m1 <- wlogit(F1, p17); al[, p := predict(m1, al, type = "response")]
r7s7 <- merge(r7, al[, .(E_struct = mean(p)), by = .(id = idencuesta)], by = "id")
b3 <- coef(wlogit(y ~ E_struct + G + q + sex + agegrp + educ + relig + ideol, r7s7))
ref <- if (file.exists("output/10_ELSOC_rule/rule_struct_exposure.csv")) fread("output/10_ELSOC_rule/rule_struct_exposure.csv") else NULL
cat(sprintf("S7 frame: %d egos (10_ELSOC_rule.R: %s); P3 lambda %.4f (10: %s)\n", nrow(r7s7), if (is.null(ref)) "?" else ref$n[1],
            b3[["E_struct"]] / -b3[["q"]], if (is.null(ref)) "?" else sprintf("%.4f", ref[stat == "P3_lambda_struct"]$est)))
if (NOKIN) { al <- al[kin == FALSE]; r7 <- merge(r7, al[, .N, by = .(id = idencuesta)][, .(id)], by = "id"); cat("--no-kin:", nrow(r7), "egos with non-kin confidants\n") }

# ---- Gower distance ego - confidant, coded as the ELSOC gate ------------------------------------------------
pool <- elsoc_nodes(3)
R_AGE <- diff(range(pool$age)); R_EDU <- diff(range(pool$educ_num))
alg <- merge(al[, .(id = idencuesta, k, kin, a_sex = sex, a_age = age, a_educ = educ_num, a_relig = relig, a_ideol = ideol,
                    sex, agegrp, educ, relig, ideol)],
             r7[, .(id, e_sex = sex, e_age = age, e_educ = educ_num, e_relig = relig, e_ideol = ideol)], by = "id")
alg[, dage := pmin(1, abs(a_age - e_age) / R_AGE)]
alg[is.na(dage), dage := mean(alg$dage, na.rm = TRUE)]           # confidant or ego age missing: mean distance (counted)
alg[, dist := (dage + abs(a_educ - e_educ) / R_EDU + (a_sex != e_sex) + (a_relig != e_relig) + (a_ideol != e_ideol)) / 5]
cat(sprintf("Gower ego-confidant: %d confidants of %d egos; age ranges %0.f years, education %0.f; age imputed for %d; mean d %.3f, quartiles %s\n",
            nrow(alg), uniqueN(alg$id), R_AGE, R_EDU, sum(is.na(alg$a_age) | is.na(alg$e_age)), mean(alg$dist),
            paste(sprintf("%.2f", quantile(alg$dist, c(.25, .5, .75))), collapse = " / ")))
AL0 <- alg[, .(id, dist, sex, agegrp, educ, relig, ideol)]

# ---- exposures for one first stage --------------------------------------------------------------------------
build <- function(pd, rd, ald) {
  m <- wlogit(F1, pd); a <- copy(ald)[, p := predict(m, ald, type = "response")]
  ex <- rbindlist(lapply(HS, function(h) a[, .(h = h, n = .N, nS = sum(dist < h), aS = sum(p[dist < h]), aD = sum(p[dist >= h]),
                                                Es = mean(p)), by = id]))
  ex[, `:=`(nD = n - nS, E_all = aS / n, E_open = fifelse(nS > 0, aS / pmax(nS, 1), 0), E_dis = aD / n)]
  ex[, `:=`(naS = nS - aS, naD = (n - nS) - aD)]
  merge(rd, ex, by = "id", allow.cartesian = TRUE)
}
CTRL <- "G + q + sex + agegrp + educ + relig + ideol"
FORMS <- list(M0 = paste("y ~ Es +", CTRL), M_all = paste("y ~ E_all +", CTRL), M_open = paste("y ~ E_open +", CTRL),
              M_split = paste("y ~ E_all + E_dis +", CTRL), M_count = paste("y ~ aS + naS + aD + naD +", CTRL),
              M_enc = paste("y ~ E_all + E_open +", CTRL))
stat_h <- function(X) {                        # X: one h; returns a named vector
  out <- c()
  for (nm in names(FORMS)) {
    m <- wlogit(as.formula(FORMS[[nm]]), X); b <- coef(m); bq <- b[["q"]]
    aic <- AIC(m); out[paste0(nm, "_aic")] <- aic
    for (v in setdiff(intersect(names(b), c("Es", "E_all", "E_open", "E_dis", "aS", "naS", "aD", "naD")), character(0))) {
      out[paste0(nm, "_b_", v)] <- b[[v]]; out[paste0(nm, "_lambda_", v)] <- b[[v]] / -bq }
  }
  out["split_dis_minus_all"] <- out[["M_split_b_E_dis"]] - out[["M_split_b_E_all"]]
  out["count_naD_minus_naS"] <- out[["M_count_b_naD"]] - out[["M_count_b_naS"]]
  out["count_aD_minus_aS"] <- out[["M_count_b_aD"]] - out[["M_count_b_aS"]]
  out["aic_open_minus_all"] <- out[["M_open_aic"]] - out[["M_all_aic"]]
  out["aic_all_minus_M0"] <- out[["M_all_aic"]] - out[["M0_aic"]]
  out["aic_open_minus_M0"] <- out[["M_open_aic"]] - out[["M0_aic"]]
  out
}
stats_all <- function(X) unlist(lapply(HS, function(hh) { s <- stat_h(X[abs(h - hh) < 1e-9]); setNames(s, paste0("h", sprintf("%.2f", hh), ":", names(s))) }))

X <- build(p17, r7, AL0)
DESC <- X[, .(egos = .N, mean_confidants = mean(n), mean_similar = mean(nS), share_similar = sum(nS) / sum(n), share_no_similar = mean(nS == 0),
              mean_E_struct = mean(Es), mean_E_all = mean(E_all), mean_E_open = mean(E_open), mean_E_dis = mean(E_dis),
              sd_E_all = sd(E_all), sd_E_open = sd(E_open), cor_Eall_Eopen = cor(E_all, E_open), cor_Eall_Edis = cor(E_all, E_dis),
              y = weighted.mean(y, w)), by = h]
fwrite(DESC, file.path(OUT, paste0("describe", SFX, ".csv"))); cat("\nDESCRIPTION BY h\n"); print(DESC, digits = 3)
est <- stats_all(X)

# ---- bootstrap, both stages (as S7 in 10_ELSOC_rule.R) -------------------------------------------------------
p17b <- p17[, c("id", "w", "ypop", ATTR), with = FALSE]; setkey(p17b, id)
r7b <- copy(r7); setkey(r7b, id)
ids17 <- unique(p17b$id)
bs <- do.call(rbind, Filter(Negate(is.null), mclapply(seq_len(B), function(b) { set.seed(110000 + b); s <- sample(ids17, replace = TRUE)
  rs <- r7b[.(s), nomatch = NULL, allow.cartesian = TRUE][, bid := .I]
  # a respondent drawn twice is two egos with the same confidants
  ald <- merge(rs[, .(id, bid)], AL0, by = "id", allow.cartesian = TRUE)[, id := bid][, bid := NULL]
  rs[, id := bid][, bid := NULL]
  tryCatch(stats_all(build(p17b[.(s), allow.cartesian = TRUE], rs, ald)), error = function(e) NULL) }, mc.cores = NC)))
cat("\nbootstrap:", nrow(bs), "of", B, "draws usable\n")
EST <- data.table(name = names(est), est = unname(est), lo = apply(bs, 2, quantile, .025, na.rm = TRUE)[names(est)],
                  hi = apply(bs, 2, quantile, .975, na.rm = TRUE)[names(est)],
                  p_pos = apply(bs, 2, function(x) mean(x > 0, na.rm = TRUE))[names(est)])
EST[, `:=`(h = as.numeric(sub("^h([0-9.]+):.*", "\\1", name)), stat = sub("^h[0-9.]+:", "", name))][, name := NULL]
setcolorder(EST, c("h", "stat")); EST[, n_egos := nrow(r7)]
fwrite(EST, file.path(OUT, paste0("estimates", SFX, ".csv")))
AIC_T <- dcast(EST[grepl("_aic$", stat), .(h, stat, est)], h ~ stat, value.var = "est")
fwrite(AIC_T, file.path(OUT, paste0("aic", SFX, ".csv")))

# ---- report ---------------------------------------------------------------------------------------------------
fmt <- function(s) EST[stat == s, .(h, v = sprintf("%.2f [%.2f, %.2f]", est, lo, hi))]
show <- function(title, s) { cat("\n", title, "\n", sep = ""); x <- fmt(s); print(setNames(x, c("h", s))) }
cat("\n==== THE GATE IN ELSOC (n =", nrow(r7), "egos; 95% bootstrap of both stages, B =", nrow(bs), ") ====\n")
show("lambda, no gate (S7 P3; the same at every h):", "M0_lambda_Es")
show("lambda, gate + all contacts (M_all):", "M_all_lambda_E_all")
show("lambda, gate + open ties (M_open):", "M_open_lambda_E_open")
show("Q2  M_split: lambda of similar exposure (over all contacts):", "M_split_lambda_E_all")
show("Q2  M_split: lambda of DISSIMILAR exposure (gate: 0; no gate: = similar):", "M_split_lambda_E_dis")
show("Q2  M_split: b_dis - b_similar (no gate: 0; gate: negative):", "split_dis_minus_all")
show("Q1  M_count: b of expected DISSIMILAR non-takers (all: negative; open: 0):", "M_count_b_naD")
show("Q1  M_count: b of expected similar non-takers:", "M_count_b_naS")
show("    M_count: b of expected similar takers:", "M_count_b_aS")
show("    M_count: b of expected dissimilar takers:", "M_count_b_aD")
show("M_enc: lambda of E_all next to E_open:", "M_enc_lambda_E_all")
show("M_enc: lambda of E_open next to E_all:", "M_enc_lambda_E_open")
show("AIC open - all (negative: open fits better):", "aic_open_minus_all")
show("AIC all - no gate:", "aic_all_minus_M0")
show("AIC open - no gate:", "aic_open_minus_M0")

pd <- EST[stat %in% c("M_all_lambda_E_all", "M_open_lambda_E_open", "M_split_lambda_E_dis", "M0_lambda_Es")]
pd[, model := factor(stat, c("M0_lambda_Es", "M_all_lambda_E_all", "M_open_lambda_E_open", "M_split_lambda_E_dis"),
                     c("no gate (S7)", "gate, all contacts", "gate, open ties", "dissimilar exposure (split)"))]
p <- ggplot(pd, aes(h, est, colour = model)) + geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.02), size = 0.25) +
  labs(x = "h (similar: Gower distance < h)", y = expression(lambda ~ "(units of q)"), colour = NULL,
       title = sprintf("ELSOC 2017: structural exposure through the gate (n = %d egos; 95%% two-stage bootstrap)%s", nrow(r7), if (NOKIN) ", non-kin" else "")) +
  theme_minimal(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(FIG, paste0("gate_by_h", SFX, ".pdf")), p, width = 7.5, height = 4, device = cairo_pdf)
cat(sprintf("\nDone in %.1f min: %s, %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), OUT, FIG))
