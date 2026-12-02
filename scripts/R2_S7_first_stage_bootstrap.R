# R2. S7 of 10_ELSOC_rule.R with a bootstrap that RE-ESTIMATES the first stage (Manski 1993, note 7): the population
# SUPERSEDED 2026-12-01: the two-stage bootstrap of S7 now lives in scripts/10_ELSOC_rule.R (same seeds, identical intervals).
# model of participation (2017) and the structural exposure of the confidants are rebuilt in every draw.
# Two schemes: "second_stage" = the bootstrap of 10 (first stage fixed; must reproduce its CSV) and "both_stages"
# (respondents of 2017 redrawn; first and second stage on the same draw). Rscript scripts/R2_S7_first_stage_bootstrap.R
suppressWarnings(suppressMessages({ library(data.table); library(parallel) })); source("scripts/01_survey_data.R"); options(width = 200)
OUT <- "output/R2_S7_first_stage"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
ARGS <- commandArgs(trailingOnly = TRUE); B <- if ("--test" %in% ARGS) 40L else 2000L; NC <- 8L; B10 <- min(B, 500L)
d <- elsoc_panel(); ATTR <- c("sex", "agegrp", "educ", "relig", "ideol")
wlogit <- function(f, dat) suppressWarnings(glm(f, family = binomial, data = dat, weights = w))
F1 <- ypop ~ sex + agegrp + educ + relig + ideol
p17 <- d[year == 2017][complete.cases(d[year == 2017, ..ATTR])][, ypop := as.integer(named & !is.na(own) & own >= 2)][, c("id", "w", "ypop", ATTR), with = FALSE]
al <- elsoc_alters(2)[ola == 2][, agegrp := age_group(age)]; al <- al[complete.cases(al[, ..ATTR])][, c("idencuesta", ATTR), with = FALSE]; setnames(al, "idencuesta", "id")
base7 <- d[year == 2017 & named == TRUE & !is.na(own), .(id, w, y = as.integer(own >= 2), E = ((fam - 1) / 4 + (fri - 1) / 4) / 2, G = (eff - 1) / 4, sex, agegrp, educ, relig, ideol)]
base7 <- merge(base7, d[year == 2016 & !is.na(q_c09), .(id, q = q_c09)], by = "id")
base7 <- base7[complete.cases(base7)][id %in% al$id]
FORM <- list(P2 = y ~ E_struct + G + q, P3 = y ~ E_struct + G + q + sex + agegrp + educ + relig + ideol, P4 = y ~ E_struct + p_own + G + q)
second <- function(r7) { out <- c(); for (nm in names(FORM)) { b <- coef(wlogit(FORM[[nm]], r7)); out[paste0(nm, "_bEs")] <- b[["E_struct"]]; out[paste0(nm, "_bq")] <- b[["q"]]
  out[paste0(nm, "_lambda_struct")] <- b[["E_struct"]] / -b[["q"]] }; out }
first <- function(pd, rd) { mp <- wlogit(F1, pd); a <- copy(al)[, p := predict(mp, al, type = "response")]
  r <- merge(rd, a[, .(E_struct = mean(p)), by = id], by = "id"); r[, p_own := predict(mp, r, type = "response")][] }
r7 <- first(p17, base7); est <- second(r7)
ref <- fread("output/10_ELSOC_rule/rule_struct_exposure.csv"); m <- match(names(est), ref$stat)
cat("n second stage:", nrow(r7), "(10:", ref$n[1], "); n first stage:", nrow(p17), "\nmax |estimate - rule_struct_exposure.csv| =", signif(max(abs(est - ref$est[m])), 3), "\n")
stopifnot(nrow(r7) == ref$n[1], max(abs(est - ref$est[m])) < 1e-8)
ids7 <- unique(r7$id); setkey(r7, id)
A <- do.call(rbind, mclapply(seq_len(B10), function(b) { set.seed(5000 + b); s <- sample(ids7, replace = TRUE); tryCatch(second(r7[.(s), allow.cartesian = TRUE]), error = function(e) NULL) }, mc.cores = NC))
ids <- unique(p17$id); setkey(p17, id); setkey(base7, id)
L <- mclapply(seq_len(B), function(b) { set.seed(90000 + b); s <- sample(ids, replace = TRUE)
  tryCatch({ pd <- p17[.(s), allow.cartesian = TRUE]; rd <- base7[.(s), nomatch = NULL, allow.cartesian = TRUE]; second(first(pd, rd)) }, error = function(e) NULL) }, mc.cores = NC)
ok <- Filter(Negate(is.null), L); C <- do.call(rbind, ok); cat("both stages: ", length(ok), "of", B, "draws usable\n")
q <- function(M, p) apply(M, 2, quantile, p)[names(est)]
R <- data.table(stat = names(est), est = est, old_lo = ref$lo[m], old_hi = ref$hi[m], second_lo = q(A, .025), second_hi = q(A, .975), both_lo = q(C, .025), both_hi = q(C, .975),
                share_below_0 = colMeans(C < 0)[names(est)])
R[, width_ratio := (both_hi - both_lo) / (old_hi - old_lo)]; fwrite(R, file.path(OUT, "S7_bootstrap.csv"))
cat("max |second-stage interval - 10's interval| =", signif(max(abs(R$second_lo - R$old_lo), abs(R$second_hi - R$old_hi)), 3), "(0 = same bootstrap as 10)\n\n"); print(R, digits = 3)
