# Pairwise synchrony between zones -----------------------------------------
#
# Replaces: summarize_pairwise_synchrony() in function_crab_PA-v4.0.R, which
# called calc_zgc_icMMPUE95() (only defined in the unsourced v3-SLmod file)
# and mixed calculation with plotting.

#' Pairwise synchrony of zone indices
#'
#' For every pair of zones, the synchrony index
#' \eqn{\phi = var(X_1 + X_2) / (var(X_1) + var(X_2))} is computed on the
#' years where both zone indices ([calc_zgc()]) exist.
#'
#' @param df Long CPUE/PUE95 table.
#' @param ref_period Standardisation reference (v4 hard-coded 2000:2019).
#' @param detrend Remove a linear trend from each series first.
#' @param min_years Pairs with fewer common years are skipped.
#' @return data.frame `zone1`, `zone2`, `phi`, sorted by decreasing `phi`.
#' @export
calc_synchrony <- function(df, ref_period = 2000:2019, detrend = FALSE, min_years = 6) {
  zones <- unique(df$zone)
  idx <- lapply(stats::setNames(zones, zones),
                function(z) calc_zgc(df[df$zone == z, ], ref_period = ref_period))
  res <- data.frame(zone1 = character(), zone2 = character(), phi = numeric())
  for (a in seq_along(zones)[-length(zones)]) for (b in (a + 1):length(zones)) {
    p <- pair_series(idx[[a]], idx[[b]], detrend, min_years)
    if (is.null(p)) next
    phi <- stats::var(p$x1 + p$x2) / (stats::var(p$x1) + stats::var(p$x2))
    res <- rbind(res, data.frame(zone1 = zones[a], zone2 = zones[b], phi = phi))
  }
  res[order(-res$phi), ]
}

pair_series <- function(i1, i2, detrend, min_years) {
  m <- merge(i1[c("year", "ind_zgc")], i2[c("year", "ind_zgc")], by = "year")
  m <- m[!is.na(m$ind_zgc.x) & !is.na(m$ind_zgc.y), ]
  if (nrow(m) < min_years) return(NULL)
  x1 <- m$ind_zgc.x; x2 <- m$ind_zgc.y; t <- m$year
  if (detrend) {
    x1 <- stats::residuals(stats::lm(x1 ~ t))
    x2 <- stats::residuals(stats::lm(x2 ~ t))
  }
  list(year = t, x1 = x1, x2 = x2)
}

#' Plot pairwise synchrony
#'
#' Dot chart of all pairs plus the time series of the `n_top` most
#' synchronous pairs.
#'
#' @inheritParams calc_synchrony
#' @param res Output of [calc_synchrony()]; computed if `NULL`.
#' @param n_top Number of pairs whose series are drawn.
#' @return `res`, invisibly.
#' @export
plot_synchrony <- function(df, res = NULL, ref_period = 2000:2019, detrend = FALSE,
                           n_top = 3) {
  if (is.null(res)) res <- calc_synchrony(df, ref_period, detrend)
  top <- utils::head(res, n_top)
  op <- graphics::par(no.readonly = TRUE)
  on.exit({graphics::layout(1); graphics::par(op)})
  graphics::layout(cbind(1, seq_len(n_top) + 1))
  graphics::par(mar = c(4, 6, 4, 1))
  graphics::dotchart(res$phi, labels = paste(res$zone1, res$zone2, sep = " vs "),
                     main = paste0("Pairwise synchrony index (phi)",
                                   if (detrend) "\n(detrended)" else ""),
                     xlab = "Synchrony (phi)", pch = 20, cex = 0.8)
  graphics::par(mar = c(4, 4, 3, 1))
  for (k in seq_len(nrow(top))) {
    p <- pair_series(calc_zgc(df[df$zone == top$zone1[k], ], ref_period),
                     calc_zgc(df[df$zone == top$zone2[k], ], ref_period), detrend, 0)
    graphics::plot(p$year, p$x1, type = "l", lwd = 2, ylab = "Index", xlab = "Year",
                   ylim = range(c(p$x1, p$x2)),
                   main = paste(top$zone1[k], "vs", top$zone2[k]))
    graphics::lines(p$year, p$x2, col = "red", lwd = 2)
    graphics::legend("topright", legend = c(top$zone1[k], top$zone2[k]),
                     col = c("black", "red"), lty = 1, bty = "n", cex = 0.8)
  }
  invisible(res)
}
