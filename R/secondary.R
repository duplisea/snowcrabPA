# Secondary (complementary) indicators ----------------------------------------
#
# Replaces: two_over_three() and calc_anomal() in function_crab_PA-v4.0.R and
# the inline secondary-indicator block of script.R (lines 149-193).

#' "Two over three" trend ratio
#'
#' Mean of the last 2 values divided by the mean of the last 3.
#' The first two values are NA.
#' @param x Numeric series in time order.
#' @return Numeric vector, same length as `x`.
#' @export
two_over_three <- function(x) {
  n <- length(x)
  out <- rep(NA_real_, n)
  if (n < 3) return(out)
  i <- 3:n
  out[i] <- ((x[i] + x[i - 1]) / 2) / ((x[i] + x[i - 1] + x[i - 2]) / 3)
  out
}

#' Standardised anomalies (z-scores) by zone and variable
#' @param x Long table (`year`, `zone`, `var`, `value`).
#' @param ref_period Years defining the mean and SD.
#' @return `x[, c("year", "zone", "var", "value")]` with `value` replaced by
#'   its z-score.
#' @export
calc_anomaly <- function(x, ref_period) {
  for (idx in split(seq_len(nrow(x)), list(x$zone, x$var), drop = TRUE)) {
    v <- x$value[idx]; r <- x$year[idx] %in% ref_period
    x$value[idx] <- (v - mean(v[r], na.rm = TRUE)) / stats::sd(v[r], na.rm = TRUE)
  }
  x[, c("year", "zone", "var", "value")]
}

#' Stack the four secondary indicators
#'
#' 1. `recruitment`: post-season adolescents >= 78 mm;
#' 2. `adult_size_ratio`: legal / sub-legal adults;
#' 3. `thi`: thermal habitat index;
#' 4. `stock_direction`: [two_over_three()] of the zone index.
#'
#' @param recruit,adult_size_ratio Long tables from [build_inputs()].
#' @param thermal_index Thermal habitat index.
#' @param index_zgc Zone index ([calc_zgc()] / [calc_boot_ic()]).
#' @return Long table (`year`, `zone`, `var`, `value`, `se`).
#' @export
build_secondary_index <- function(recruit, adult_size_ratio, thermal_index, index_zgc) {
  thi <- data.frame(year = thermal_index$year, zone = thermal_index$zone, var = "thi",
                    value = thermal_index$thi, se = NA_real_)
  d <- index_zgc[order(index_zgc$zone, index_zgc$year), c("year", "zone", "ind_zgc")]
  dir <- do.call(rbind, lapply(split(d, d$zone), function(z)
    data.frame(year = z$year, zone = z$zone, var = "stock_direction",
               value = two_over_three(z$ind_zgc), se = NA_real_)))
  keep <- c("year", "zone", "var", "value", "se")
  out <- rbind(recruit[keep], adult_size_ratio[keep], thi, dir)
  rownames(out) <- NULL
  out
}

#' Combined secondary-indicator TAC modifier
#'
#' Each indicator is converted to a z-score over `ref_period`, mapped linearly
#' to a multiplier (`z * weight / max_anom`) and capped at +/- `weight`, so
#' |z| >= `max_anom` gives the full +/- `weight`. The modifier is the
#' unweighted mean of the multipliers available for the zone and year.
#'
#' In `script.R` the line
#' `ifelse(ncol(merge_sec_mod<=3), <first column>, <rowMeans>)` always took
#' the first branch, so the modifier used in November 2026 was the
#' adult-size-ratio multiplier alone, not this mean.
#'
#' @param secondary_index Output of [build_secondary_index()].
#' @param ref_period Reference years for the z-scores.
#' @param weight Maximum absolute adjustment (0.20 = +/-20%).
#' @param max_anom z-score at which the adjustment saturates.
#' @return data.frame `year`, `zone`, one column per indicator (its
#'   multiplier) and `second_index_modifier`.
#' @export
calc_secondary_modifier <- function(secondary_index, ref_period, weight = 0.20,
                                    max_anom = 2) {
  a <- calc_anomaly(secondary_index, ref_period)
  a$value <- pmax(pmin(a$value * weight / max_anom, weight), -weight)
  parts <- lapply(split(a, a$var), function(d) {
    out <- d[c("year", "zone", "value")]
    names(out)[3] <- d$var[1]
    out
  })
  wide <- Reduce(function(x, y) merge(x, y, by = c("year", "zone"), all = TRUE), parts)
  wide$second_index_modifier <- rowMeans(wide[, names(parts), drop = FALSE], na.rm = TRUE)
  wide$second_index_modifier[is.nan(wide$second_index_modifier)] <- NA
  wide
}
