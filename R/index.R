# Zone and stock indices ------------------------------------------------------
#
# Replaces: calc_zgc(), calc_boot_ic(), calc_stock_index() in
# function_crab_PA-v4.0.R, calc_zgc_icMMPUE95() in
# function_crab_PA-v3_SLmod_calc_zgc_icMMPUE95.R (identical body to v4
# calc_zgc), and the stock-status bootstrap loop in script.R (lines 37-59).

#' Combined management-zone index (indice zone de gestion du crabe, ZGC)
#'
#' Each zone x variable series is divided by its mean over `ref_period`.
#' Variables listed in `ma_vars` (default the post-season PUE95) are first
#' replaced by a 2-year moving average (current + previous year). The
#' combined index is the mean of the standardised variables available in
#' each year; years with no variable are dropped.
#'
#' Series must be annual and contiguous (as produced by [build_inputs()]); the
#' moving average pairs consecutive rows after sorting by year.
#'
#' @param x Long table (`year`, `zone`, `var`, `value`).
#' @param ref_period Years used as the standardisation reference.
#' @param ma_vars Variables smoothed with the 2-year moving average.
#' @return data.frame with `year`, `zone`, `ind_zgc`, sorted by year then zone.
#' @export
calc_zgc <- function(x, ref_period, ma_vars = "PUE95") {
  x$ind_std <- NA_real_
  groups <- split(seq_len(nrow(x)), list(x$zone, x$var), drop = TRUE)
  for (idx in groups) {
    o <- idx[order(x$year[idx])]
    val <- x$value[o]
    if (x$var[o[1]] %in% ma_vars) val <- c(NA, (val[-length(val)] + val[-1]) / 2)
    x$ind_std[o] <- val / mean(val[x$year[o] %in% ref_period], na.rm = TRUE)
  }
  wide <- Reduce(function(a, b) merge(a, b, by = c("year", "zone"), all = TRUE),
                 split(x[c("year", "zone", "ind_std")], x$var))
  wide$ind_zgc <- rowMeans(wide[, -c(1, 2), drop = FALSE], na.rm = TRUE)
  wide <- wide[!is.na(wide$ind_zgc), c("year", "zone", "ind_zgc")]
  rownames(wide) <- NULL
  wide
}

#' Zone index with parametric-bootstrap intervals
#'
#' Each bootstrap replicate redraws every observation from
#' `Normal(value, se)` and recomputes [calc_zgc()].
#'
#' @inheritParams calc_zgc
#' @param prob Quantiles reported (columns `ic_<prob>`).
#' @param n_boot Number of replicates.
#' @param lrp Limit reference point; `prob_crit` = P(index <= lrp).
#' @param usr Upper stock reference; `prob_saine` = P(index >= usr).
#' @return [calc_zgc()] output plus `ic_*`, `prob_crit`, `prob_saine`.
#' @export
calc_boot_ic <- function(x, ref_period, prob = c(0.05, 0.95), n_boot = 1000,
                         lrp = 0.4, usr = 0.8, ma_vars = "PUE95") {
  zgc <- calc_zgc(x, ref_period = ref_period, ma_vars = ma_vars)
  key <- paste(zgc$year, zgc$zone)
  boot <- matrix(NA_real_, nrow = nrow(zgc), ncol = n_boot)
  for (i in seq_len(n_boot)) {
    xs <- x
    xs$value <- suppressWarnings(stats::rnorm(nrow(x), x$value, x$se))
    s <- calc_zgc(xs, ref_period = ref_period, ma_vars = ma_vars)
    boot[, i] <- s$ind_zgc[match(key, paste(s$year, s$zone))]
  }
  q <- t(apply(boot, 1, stats::quantile, probs = prob, na.rm = TRUE))
  if (length(prob) == 1) q <- t(q)
  q <- as.data.frame(q)
  colnames(q) <- paste0("ic_", prob)
  out <- cbind(zgc, q)
  out$prob_crit <- apply(boot, 1, function(b) mean(b <= lrp, na.rm = TRUE))
  out$prob_saine <- apply(boot, 1, function(b) mean(b >= usr, na.rm = TRUE))
  out
}

#' Habitat-weighted stock index
#'
#' Zone indices ([calc_zgc()]) are weighted by each zone's share of the
#' thermal habitat of the zones present that year, then summed.
#'
#' @inheritParams calc_zgc
#' @param thermal_index Thermal habitat index ([read_thermal()]). Was read
#'   from the global environment in v4; now an explicit argument.
#' @return Named numeric vector (names = years).
#' @export
calc_stock_index <- function(x, thermal_index, ref_period, ma_vars = "PUE95") {
  m <- merge(calc_zgc(x, ref_period = ref_period, ma_vars = ma_vars),
             thermal_index[c("year", "zone", "thi")], by = c("year", "zone"))
  tot <- tapply(m$thi, m$year, sum, na.rm = TRUE)
  m$w <- m$ind_zgc * m$thi / tot[as.character(m$year)]
  sapply(split(m$w, m$year), sum, na.rm = TRUE)
}

#' Stock status with bootstrap intervals for groups of zones
#'
#' For each stock (group of zones) computes [calc_stock_index()] and a
#' parametric bootstrap of it.
#'
#' @param crab_data Long CPUE/PUE95 table.
#' @param thermal_index Thermal habitat index.
#' @param groups Named list: stock name -> zones.
#' @param ref_period Standardisation reference years.
#' @param lrp Limit reference point.
#' @param n_boot Number of bootstrap replicates.
#' @param prob Lower and upper quantiles.
#' @return Named list (one per stock) of data.frames with `year`, `index`,
#'   `IC_low`, `IC_high`, `prob_crit` (row names are years).
#' @export
calc_stock_status <- function(crab_data, thermal_index, groups, ref_period,
                              lrp = 0.4, n_boot = 1000, prob = c(0.025, 0.975)) {
  out <- list()
  for (stock in names(groups)) {
    x <- crab_data[crab_data$zone %in% groups[[stock]], ]
    idx <- calc_stock_index(x, thermal_index, ref_period)
    boot <- matrix(NA_real_, nrow = n_boot, ncol = length(idx))
    for (i in seq_len(n_boot)) {
      xs <- x
      xs$value <- suppressWarnings(stats::rnorm(nrow(x), x$value, x$se))
      b <- calc_stock_index(xs, thermal_index, ref_period)
      boot[i, ] <- b[names(idx)]
    }
    out[[stock]] <- data.frame(
      year = as.numeric(names(idx)),
      index = unname(idx),
      IC_low = apply(boot, 2, stats::quantile, probs = prob[1], na.rm = TRUE),
      IC_high = apply(boot, 2, stats::quantile, probs = prob[2], na.rm = TRUE),
      prob_crit = apply(boot, 2, function(b) mean(b <= lrp, na.rm = TRUE)),
      row.names = names(idx))
  }
  out
}
