# Harvest control rule ------------------------------------------------------
#
# Replaces: calc_HCR() and calc_TAC() in function_crab_PA-v4.0.R (calc_TAC
# masked the different snowcrAP 0.1.0 calc_TAC), the nine copy-pasted
# per-zone chunks and the retrospective loop in script.R (lines 301-484).

#' Fit the zone harvest control rule
#'
#' Regresses the TAC of year t+`lag` on the zone index of year t through the
#' origin (`lm(tac ~ index - 1)`). The rule has two parts:
#' * index >= `brk_pt`: the fitted line;
#' * index < `brk_pt`: a quadratic from the origin, `a * index^2`, meeting
#'   the line at `brk_pt` (`a = tac(brk_pt) / brk_pt^2`). Earlier slide text
#'   calls this segment "exponential"; the code has always used a quadratic.
#'
#' @param index Zone index with `year`, `zone`, `ind_zgc`.
#' @param tac Management data with `year`, `zone` and `tac_col`.
#' @param zone Zone to fit.
#' @param brk_pt Break point (the LRP on the index scale).
#' @param x_max Upper end of the fitted curve returned for plotting.
#' @param tac_col TAC column.
#' @param lag Years between index and TAC.
#' @return An object of class `snowcrab_hcr` (a list) used by [calc_TAC()] and
#'   [plot_HCR()].
#' @export
calc_HCR <- function(index, tac, zone, brk_pt = 0.4, x_max = 2.5, tac_col = "tac",
                     lag = 1) {
  tac <- tac[c("year", "zone", tac_col)]
  names(tac)[3] <- "tac"
  tac$year <- tac$year - lag
  d <- merge(index[c("zone", "year", "ind_zgc")], tac, by = c("zone", "year"))
  d <- d[!is.na(d$tac) & d$zone == zone, ]
  if (nrow(d) < 2) stop("Not enough index/TAC pairs to fit the HCR for zone ", zone)
  x <- d$ind_zgc; y <- d$tac
  fit <- stats::lm(y ~ x - 1)
  cf <- summary(fit)$coefficients
  pval <- cf[1, 4]
  y_brk <- unname(stats::predict(fit, newdata = data.frame(x = brk_pt)))
  x_seq <- seq(brk_pt, x_max, length.out = 100)
  y_seq <- unname(stats::predict(fit, newdata = data.frame(x = x_seq)))
  structure(list(
    regression_list = list(
      segment1 = list(x1 = 0, y1 = 0, x2 = brk_pt, y2 = y_brk,
                      slope = y_brk / brk_pt^2, intercept = 0),
      segment2 = list(slope = unname(stats::coef(fit)[1]), intercept = 0,
                      r_squared = summary(fit)$r.squared, p_value = pval,
                      sig = signif_stars(pval), x_min = brk_pt)),
    x = x, y = y, yr = d$year, x_seq = x_seq, y_seq = y_seq,
    y_at_max = y_seq[length(y_seq)], brk_pt = brk_pt, y_at_brk_pt = y_brk,
    fit = fit, zone = zone, index = index[index$zone == zone, ]),
    class = "snowcrab_hcr")
}

signif_stars <- function(p) {
  if (is.na(p)) "" else if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else ""
}

#' Apply the harvest control rule for one zone and year
#'
#' 1. Base TAC from the rule at the zone index of `eval_year` (index capped at
#'    `x_cap` before prediction).
#' 2. Secondary adjustment: `tac * (1 + modifier)`. A positive modifier is set
#'    to 0 when the index is below the break point.
#' 3. Stock-status adjustment: multiply by `min(stock index / lrp, 1)`, using
#'    the status of the stock the zone belongs to.
#' 4. Range: adjusted TAC +/- `cv_tac` x base TAC.
#'
#' @param hcr Output of [calc_HCR()].
#' @param eval_year Year of the index; the TAC applies to the following year.
#' @param secondary_modifier Output of [calc_secondary_modifier()], or `NULL`
#'   for no secondary adjustment.
#' @param stock_status Status table for the zone's stock (one element of
#'   [calc_stock_status()]), or `NULL` for no stock-status adjustment. A list
#'   of several tables is averaged (what `calc_TAC(ss = stock_status)` did in
#'   script.R for zone 17, mixing West and East).
#' @param lrp Limit reference point of the stock index.
#' @param cv_tac Half-width of the TAC range, as a fraction of the base TAC.
#' @param x_cap Index above which the TAC no longer increases (segment 3 of the
#'   rule described in the slides, at 2). `Inf` (the default) reproduces the
#'   v4 code, which never applied a cap.
#' @return List: `zone`, `corr_tac`, `corr_tac_bracket` (low, high),
#'   `index_eval`, plus the components `base_tac`, `sec_mod`, `ss_mod`.
#' @export
calc_TAC <- function(hcr, eval_year = max(hcr$yr) + 1, secondary_modifier = NULL,
                     stock_status = NULL, lrp = 0.4, cv_tac = 0.10, x_cap = Inf) {
  na_out <- list(zone = hcr$zone, corr_tac = NA_real_, corr_tac_bracket = c(NA_real_, NA_real_),
                 index_eval = NA_real_, base_tac = NA_real_, sec_mod = NA_real_, ss_mod = NA_real_)
  index_eval <- hcr$index$ind_zgc[hcr$index$year == eval_year]
  if (length(index_eval) != 1 || is.na(index_eval)) {
    warning("No index for zone ", hcr$zone, " in ", eval_year)
    return(na_out)
  }

  sec_mod <- 0
  if (!is.null(secondary_modifier)) {
    s <- secondary_modifier$second_index_modifier[secondary_modifier$zone == hcr$zone &
                                                    secondary_modifier$year == eval_year]
    sec_mod <- if (length(s) == 1 && !is.na(s)) s else 0
    if (index_eval < hcr$brk_pt && sec_mod > 0) sec_mod <- 0
  }

  ss_mod <- 1
  if (!is.null(stock_status)) {
    if (is.data.frame(stock_status)) stock_status <- list(stock_status)
    ss_eval <- vapply(stock_status, function(s) {
      yr <- if (!is.null(s$year)) s$year else as.numeric(rownames(s))
      v <- s$index[yr == eval_year]
      if (length(v) == 1) v else NA_real_
    }, numeric(1))
    if (anyNA(ss_eval)) warning("Stock status missing for ", eval_year)
    ss_mod <- mean(pmin(ss_eval / lrp, 1))
  }

  x <- min(index_eval, x_cap)
  base <- if (x >= hcr$brk_pt) {
    unname(stats::predict(hcr$fit, newdata = data.frame(x = x)))
  } else {
    hcr$regression_list$segment1$slope * x^2
  }
  corr <- base * (1 + sec_mod) * ss_mod
  list(zone = hcr$zone, corr_tac = corr,
       corr_tac_bracket = c(corr - base * cv_tac, corr + base * cv_tac),
       index_eval = index_eval, base_tac = base, sec_mod = sec_mod, ss_mod = ss_mod)
}

#' Fit and apply the HCR for several zones
#'
#' @param index_zgc Zone index.
#' @param management Management data.
#' @param zones Zones to process.
#' @param eval_year Index year.
#' @param stock_status Output of [calc_stock_status()], or `NULL`.
#' @param stock_of Named character vector mapping each zone to a stock name
#'   in `stock_status`, e.g. `c("17" = "West", "14" = "East")`.
#' @param ... Passed to [calc_TAC()] (`secondary_modifier`, `lrp`, `cv_tac`,
#'   `x_cap`).
#' @param brk_pt Break point for [calc_HCR()].
#' @return List with `hcr` (named list of [calc_HCR()] fits) and `tac`
#'   (data.frame: `zone`, `eval_year`, `index_eval`, `base_tac`, `sec_mod`,
#'   `ss_mod`, `tac`, `tac_low`, `tac_high`).
#' @export
run_hcr <- function(index_zgc, management, zones, eval_year, stock_status = NULL,
                    stock_of = NULL, ..., brk_pt = 0.4) {
  hcr <- lapply(stats::setNames(zones, zones), function(z)
    calc_HCR(index_zgc, management, zone = z, brk_pt = brk_pt))
  tac <- do.call(rbind, lapply(zones, function(z)
    tac_row(hcr[[z]], eval_year, stock_status, stock_of, ...)))
  list(hcr = hcr, tac = tac)
}

tac_row <- function(h, eval_year, stock_status, stock_of, ...) {
  ss <- NULL
  if (!is.null(stock_status)) {
    st <- stock_of[h$zone]
    if (is.na(st) || is.null(stock_status[[st]]))
      stop("Zone ", h$zone, " has no stock in 'stock_of' / 'stock_status'")
    ss <- stock_status[[st]]
  }
  t <- calc_TAC(h, eval_year = eval_year, stock_status = ss, ...)
  data.frame(zone = h$zone, eval_year = eval_year, index_eval = t$index_eval,
             base_tac = t$base_tac, sec_mod = t$sec_mod, ss_mod = t$ss_mod,
             tac = t$corr_tac, tac_low = t$corr_tac_bracket[1],
             tac_high = t$corr_tac_bracket[2])
}

#' Retrospective application of the HCR
#'
#' Applies the rule for every zone and index year in `years` and compares the
#' resulting range (for year + 1) with the TAC set and the science advice.
#' The HCR is fitted once per zone on all years, so this is an in-sample
#' comparison, not a forecast test.
#'
#' @inheritParams run_hcr
#' @param years Index years.
#' @param advice_col Column of `management` holding the science advice.
#' @return data.frame with `year` (TAC year), `zone`, `HCR_tac`, `HCR_low`,
#'   `HCR_high`, `tac`, `advice`, `TAC_in`, `adv_in`.
#' @export
run_retro <- function(index_zgc, management, zones, years, stock_status = NULL,
                      stock_of = NULL, ..., brk_pt = 0.4, advice_col = "tac_prop_sciences") {
  hcr <- lapply(stats::setNames(zones, zones), function(z)
    calc_HCR(index_zgc, management, zone = z, brk_pt = brk_pt))
  r <- do.call(rbind, lapply(years, function(a) do.call(rbind, lapply(zones, function(z) {
    t <- suppressWarnings(tac_row(hcr[[z]], a, stock_status, stock_of, ...))
    data.frame(zone = z, year = a + 1, HCR_tac = round(t$tac, 2),
               HCR_low = round(t$tac_low, 2), HCR_high = round(t$tac_high, 2))
  }))))
  m <- management[c("year", "zone", "tac", advice_col)]
  names(m)[4] <- "advice"
  r <- merge(r, m, by = c("year", "zone"))
  r$TAC_in <- r$tac >= r$HCR_low & r$tac <= r$HCR_high
  r$adv_in <- r$advice >= r$HCR_low & r$advice <= r$HCR_high
  r
}
