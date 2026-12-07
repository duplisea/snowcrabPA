suppressMessages({library(data.table); library(snowcrabPA)})
SRC <- "path/to/nGSL_snowcrab_PA"   # folder holding crab_data/ and snow_crab_PA/
chk <- function(lbl, ok) cat(sprintf("%-62s %s\n", lbl, if (isTRUE(ok)) "IDENTICAL" else paste("DIFF:", paste(ok, collapse=" "))))

old <- new.env(); load(file.path(SRC, "snow_crab_PA/CSAS_11-2026/data_2026-11-09.rda"), envir = old)
v4 <- new.env(); sys.source(file.path(SRC, "snow_crab_PA/CSAS_11-2026/function_crab_PA-v4.0.R"), envir = v4)
v4$thermal_index <- old$thermal_index
v4$calc_zgc_icMMPUE95 <- v4$calc_zgc

## 1. inputs
inp <- suppressWarnings(build_inputs(file.path(SRC, "crab_data")))
chk("raw table vs data.R raw_data$raw_data", all.equal(inp$raw, old$raw_data$raw_data, check.attributes = FALSE))
chk("crab_data (CPUE/PUE95, gaps filled)", all.equal(inp$crab_data, old$crab_data, check.attributes = FALSE))
chk("thermal_index (incl. 16 = 16E + 16W)", all.equal(inp$thermal_index, old$thermal_index, check.attributes = FALSE))
chk("recruit", all.equal(inp$recruit, old$recruit, check.attributes = FALSE))
chk("adult_size_ratio values", all.equal(inp$adult_size_ratio$value, old$adult_size_ratio$value))
chk("lc_95plus", all.equal(inp$lc_95plus, old$LC_95plus, check.attributes = FALSE))
m <- inp$management
cat("management from xlsx: zones =", paste(sort(unique(m$zone)), collapse=","), " numeric tac rows =", sum(!is.na(m$tac)), "\n")
arch <- read_management(file.path(SRC, "crab_data/archives/TAC_Landings_Sciences.csv"))
mm <- merge(m[c("zone","year","tac","tac_prop_sciences")], arch[c("zone","year","tac","tac_prop_sciences")], by=c("zone","year"))
cat("xlsx vs archived CSV: common zone-years", nrow(mm), "| TAC differs in", sum(abs(mm$tac.x-mm$tac.y)>1e-6, na.rm=TRUE),
    "| advice differs in", sum(abs(mm$tac_prop_sciences.x-mm$tac_prop_sciences.y)>1e-6, na.rm=TRUE), "\n")
print(head(mm[which(abs(mm$tac.x-mm$tac.y)>1e-6 | abs(mm$tac_prop_sciences.x-mm$tac_prop_sciences.y)>1e-6),], 8))

cd <- old$crab_data; ti <- old$thermal_index; rp <- 2001:2020
## 2. stock status (same seed, same RNG order)
eval_zone <- list(West = c("12A","12B","16","17"), East = c("12C","13N","14","15","16A"))
set.seed(42); ss_old <- list()
for (stock in names(eval_zone)) {
  x_dat <- cd[cd$zone %in% eval_zone[[stock]],]
  ss_old[[stock]] <- data.frame(index = v4$calc_stock_index(x_dat, ref_period = rp))
  boot_mat <- matrix(NA, nrow=200, ncol=nrow(ss_old[[stock]]))
  for (i in 1:200) { x_sim <- x_dat; x_sim$value <- suppressWarnings(rnorm(nrow(x_dat), x_dat$value, x_dat$se)); boot_mat[i,] <- as.vector(v4$calc_stock_index(x_sim, ref_period = rp)) }
  ss_old[[stock]]$IC_low <- apply(boot_mat, 2, quantile, probs = 0.025, na.rm = TRUE)
  ss_old[[stock]]$IC_high <- apply(boot_mat, 2, quantile, probs = 0.975, na.rm = TRUE)
  ss_old[[stock]]$prob_crit <- apply(boot_mat, 2, function(x) length(which(x<=0.4))/length(x))
}
set.seed(42); ss_new <- calc_stock_status(cd, ti, eval_zone, rp, n_boot = 200)
for (s in names(eval_zone)) chk(paste("stock status", s), all.equal(ss_new[[s]][,-1], ss_old[[s]], check.attributes = FALSE))

## 3. zone index bootstrap
sub <- cd[!cd$zone %in% c("13","13N","13S"),]
set.seed(7); b_old <- suppressWarnings(v4$calc_boot_ic(sub, rp, N_boot = 200))
set.seed(7); b_new <- calc_boot_ic(sub, rp, n_boot = 200)
chk("calc_boot_ic (zones excl. 13)", all.equal(b_new, b_old, check.attributes = FALSE))
set.seed(8); b13o <- suppressWarnings(v4$calc_boot_ic(cd[cd$zone=="13N",], 2008:2024, N_boot = 200))
set.seed(8); b13n <- calc_boot_ic(cd[cd$zone=="13N",], 2008:2024, n_boot = 200)
chk("calc_boot_ic (13N, ref 2008:2024)", all.equal(b13n, b13o, check.attributes = FALSE))
b13o$zone <- "13"; b13n$zone <- "13"; izo <- rbind(b_old, b13o); izn <- rbind(b_new, b13n)

## 4. synchrony
syz <- c("12A","12B","12C","13N","14","15","16","16A","17")
pdf(NULL); so <- v4$summarize_pairwise_synchrony(cd[cd$zone %in% syz,]); dev.off()
sn <- calc_synchrony(cd[cd$zone %in% syz,])
chk("pairwise synchrony phi", all.equal(sn, so, check.attributes = FALSE))

## 5. secondary indicators
thi <- old$thermal_index; thi$var <- "thi"; thi$se <- NA; colnames(thi)[colnames(thi)=="thi"] <- "value"
sd_ <- izo[,c(1,2)]; sd_$var <- "stock_direction"
sd_$value <- unsplit(sapply(split(izo$ind_zgc, list(izo$zone)), v4$two_over_three), list(izo$zone)); sd_$se <- NA
sec_old <- rbind(old$recruit, old$adult_size_ratio, thi, sd_)
sm <- v4$calc_anomal(sec_old, rp); sm$value <- sm$value*0.2/2; sm$value[sm$value>0.2] <- 0.2; sm$value[sm$value< -0.2] <- -0.2
msm <- Reduce(function(x, y) merge(x, y, by = c("year", "zone"), all = TRUE), split(sm[,c(1,2,4)], sm$var))
secmod_old <- msm[,1:2]; secmod_old$second_index_modifier <- msm[,3]   # what ifelse() actually did
sec_new <- build_secondary_index(old$recruit, old$adult_size_ratio, old$thermal_index, izn)
mod_new <- calc_secondary_modifier(sec_new, rp)
key <- function(d) paste(d$year, d$zone)
mo <- msm[match(key(mod_new), key(msm)),]
chk("per-indicator multipliers (4 columns)", all.equal(unname(as.matrix(mod_new[,3:6])), unname(as.matrix(mo[,3:6]))))
chk("new modifier == rowMeans of v4 multipliers (intended)", all.equal(mod_new$second_index_modifier, { r <- rowMeans(mo[,3:6], na.rm=TRUE); r[is.nan(r)] <- NA; r }))
d <- mod_new$second_index_modifier - mo[,3]
cat("new modifier vs v4 modifier (adult_size_ratio only): differs in", sum(abs(d) > 1e-9, na.rm=TRUE), "of", nrow(mod_new), "zone-years\n")

## 6. HCR + TAC
zones <- c("12A","12B","12C","13","14","15","16","16A","17")
stock_of <- c("12A"="West","12B"="West","16"="West","17"="West","12C"="East","13"="East","14"="East","15"="East","16A"="East")
secmod_new_firstonly <- mod_new; secmod_new_firstonly$second_index_modifier <- mod_new$adult_size_ratio
for (z in zones) {
  ho <- v4$calc_HCR(izo, m, z, 0.4); hn <- calc_HCR(izn, m, z, 0.4)
  same_fit <- isTRUE(all.equal(unname(coef(ho$fit)), unname(coef(hn$fit))))
  to <- v4$calc_TAC(ho, 2025, secmod_old, list(ss_old[[stock_of[z]]]), 0.4, 0.10)
  tn <- calc_TAC(hn, 2025, secmod_new_firstonly, ss_new[[stock_of[z]]], 0.4, 0.10)
  same_tac <- isTRUE(all.equal(c(to$corr_tac, to$corr_tac_bracket), c(tn$corr_tac, tn$corr_tac_bracket), check.attributes=FALSE))
  cat(sprintf("zone %-4s HCR slope %s | TAC 2026 (same inputs) %s  -> %.1f t [%.1f, %.1f]\n", z,
      if (same_fit) "IDENTICAL" else "DIFF", if (same_tac) "IDENTICAL" else "DIFF", tn$corr_tac, tn$corr_tac_bracket[1], tn$corr_tac_bracket[2]))
}

## 7. TAC table with the fixes, vs with the November 2026 behaviour
fixed <- run_hcr(izn, m, zones, 2025, ss_new, stock_of, secondary_modifier = mod_new)$tac
nov <- run_hcr(izn, m, zones, 2025, ss_new, stock_of, secondary_modifier = secmod_new_firstonly)$tac
cmp <- data.frame(zone = fixed$zone, index_2025 = round(fixed$index_eval,3), base_tac = round(fixed$base_tac,1),
  sec_mod_v4 = round(nov$sec_mod,3), sec_mod_fixed = round(fixed$sec_mod,3), ss_mod = round(fixed$ss_mod,3),
  tac_v4_secmod = round(nov$tac,1), tac_fixed = round(fixed$tac,1), low_fixed = round(fixed$tac_low,1), high_fixed = round(fixed$tac_high,1))
print(cmp, row.names = FALSE)
write.csv(cmp, "tac_2026_comparison.csv", row.names = FALSE)

## 8. retro equivalence (with stock mapping, v4 secmod) vs v4 loop
ro <- NULL
for (a in 2002:2024) for (z in setdiff(zones,"12B")) {
  t <- v4$calc_TAC(v4$calc_HCR(izo, m, z, 0.4), a, secmod_old, list(ss_old[[stock_of[z]]]), 0.4, 0.10)
  ro <- rbind(ro, data.frame(zone=z, year=a+1, HCR_tac=round(t$corr_tac,2), HCR_low=round(t$corr_tac_bracket[1],2), HCR_high=round(t$corr_tac_bracket[2],2)))
}
rn <- run_retro(izn, m, setdiff(zones,"12B"), 2002:2024, ss_new, stock_of, secondary_modifier = secmod_new_firstonly)
ro2 <- merge(ro, rn[c("year","zone")], by=c("year","zone"))
chk("retrospective HCR ranges", all.equal(rn[,c("year","zone","HCR_tac","HCR_low","HCR_high")], ro2[,c("year","zone","HCR_tac","HCR_low","HCR_high")], check.attributes=FALSE))
rf <- run_retro(izn, m, setdiff(zones,"12B"), 2002:2024, ss_new, stock_of, secondary_modifier = mod_new)
cat("retro (fixed): TAC inside HCR range", sum(rf$TAC_in, na.rm=TRUE), "/", sum(!is.na(rf$TAC_in)),
    "| advice inside", sum(rf$adv_in, na.rm=TRUE), "/", sum(!is.na(rf$adv_in)), "\n")
