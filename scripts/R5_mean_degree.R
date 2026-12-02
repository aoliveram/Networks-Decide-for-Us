# R5. Mean degree 12 and 50 (30 is the main set) with the current recipe (02 with K_MEAN replaced; same nodes).
# Two seed budgets: "rule" = 0.40 x maximum degree of each network (grows with k: about 11 / 23 / 36 seeds) and
# "fixed" = the budget of the k = 30 network of the same run. Rscript scripts/R5_mean_degree.R [--test]
source("scripts/R_common.R"); OUT <- out_dir("R5_mean_degree")
R <- list(); ST <- list()
for (S in SURVEYS) {
  N30 <- nets_of(S); NK <- list(`30` = N30)
  for (k in c("12", "50")) { NK[[k]] <- gen_nets(S, paste0("R5_k", k), list(c("K_MEAN <- 30", paste("K_MEAN <-", k)))); stamp(S, " k = ", k, " networks ready") }
  bud <- sapply(N30, function(g) seed_budget(list(deg_raw = degree(g))))
  for (k in c("12", "30", "50")) {
    L <- NK[[k]]; stopifnot(all(mapply(function(a, b) identical(V(a)$mur_score, V(b)$mur_score), L, N30)))
    ST[[paste(S, k)]] <- data.table(survey = S, k = k, mean_degree = mean(sapply(L, function(g) mean(degree(g)))), max_degree = mean(sapply(L, function(g) max(degree(g)))),
      min_degree = mean(sapply(L, function(g) min(degree(g)))), transitivity = mean(sapply(L, transitivity)), giant = mean(sapply(L, function(g) max(components(g)$csize) / vcount(g))),
      tie_distance = mean(sapply(L, function(g) { e <- as_edgelist(g, names = FALSE); mean(gower_of(g)[e]) })), seeds_rule = mean(sapply(L, function(g) seed_budget(list(deg_raw = degree(g))))), seeds_fixed = mean(bud))
    for (bt in if (k == "30") "rule" else c("rule", "fixed")) {
      sf <- if (bt == "rule") function(top, r, topo) draw_seeds(top, r, topo, "random") else function(top, r, topo) {     # draw_seeds() of 05 with the k = 30 budget
        set.seed(r * 2000L); pr <- sample.int(length(top$deg_raw), 1); set.seed(r * 2000L + 1L + ifelse(topo == "DP", 777L, 0L)); as.integer(grow_cluster(top$g, pr, bud[r])) }
      lab <- sprintf("R5 %s k%s %s", S, k, bt); R[[lab]] <- run_config(lab, function(r) sim_net(L[[r]], r, seeds_fun = sf))[, `:=`(survey = S, config = paste0("k", k, "_", bt))]; stamp(lab, " done") }
  }
  check_05(sprintf("R5 %s k30 rule", S), S)
}
ST <- rbindlist(ST); fwrite(ST, file.path(OUT, "structure.csv")); cat("\nSTRUCTURE (x2, means over networks)\n"); print(ST, digits = 3)
d <- with_means(rbindlist(R)); SU <- summarise_gap(d); fwrite(SU, file.path(OUT, "premium.csv")); PA <- paired(d, "k30_rule"); fwrite(PA, file.path(OUT, "paired_vs_k30.csv"))
for (dn in c("all", "open")) { cat("\nPREMIUM (pp, plane), denominator:", dn, "\n"); print(dcast(SU[denom == dn & region == "plane" & lam %in% c("mean", "0.5", "0.7", "1.0", "1.5")][, v := fp(premium, lo, hi)], survey + config ~ lam, value.var = "v")) }
cat("\nDIFFERENCE WITH k = 30 (pp, plane, lambda mean)\n"); print(dcast(PA[region == "plane" & lam == "mean"][, v := fp(d_gap, lo, hi)], denom + config ~ survey, value.var = "v"))
stamp("R5 done")
