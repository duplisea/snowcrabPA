# Plots ---------------------------------------------------------------------
#
# Replaces: plot_HCR(), plot_stock_status(), plot_retro() in
# function_crab_PA-v4.0.R (plot_HCR masked the different snowcrAP 0.1.0
# plot_HCR; plot_stock_status read the global `stock_status`).

#' Plot a zone harvest control rule
#' @param hcr Output of [calc_HCR()].
#' @param tac Optional output of [calc_TAC()], drawn as a point with its range.
#' @export
plot_HCR <- function(hcr, tac = NULL) {
  tv <- if (is.null(tac)) 0 else tac$corr_tac_bracket
  xlim <- range(c(0, hcr$x, hcr$x_seq, hcr$brk_pt, 3), na.rm = TRUE)
  ylim <- range(c(0, hcr$y, hcr$y_seq, hcr$y_at_max, tv), na.rm = TRUE)
  xlim <- xlim + c(-1, 1) * diff(xlim) * 0.04
  ylim <- ylim + c(-1, 1) * diff(ylim) * 0.08
  graphics::plot(NA, xlim = xlim, ylim = ylim, xlab = "Index t-1", ylab = "",
                 bty = "l", yaxs = "i")
  graphics::grid(col = "lightgrey", lty = 1, lwd = 0.2)
  x1 <- seq(0, hcr$brk_pt, length.out = 100)
  y1 <- x1^2 * hcr$regression_list$segment1$slope
  graphics::lines(x1, y1, col = "yellow", lwd = 4)
  graphics::lines(x1, y1, col = "red", lwd = 2)
  graphics::lines(hcr$x_seq, hcr$y_seq, col = "chartreuse4", lwd = 2)
  graphics::points(hcr$x, hcr$y, cex = 0.8, pch = 19)
  if (!is.null(tac) && !is.na(tac$corr_tac)) {
    graphics::points(tac$index_eval, tac$corr_tac, pch = 21, bg = "red")
    graphics::arrows(tac$index_eval, tac$corr_tac, tac$index_eval, tac$corr_tac_bracket,
                     angle = 90, col = "red", length = 0.1)
  }
  s2 <- hcr$regression_list$segment2
  graphics::legend("bottomright", bty = "n", text.col = "blue",
                   legend = c(paste0("zone = ", hcr$zone),
                              paste0("slope = ", round(s2$slope, 1), s2$sig),
                              paste0("R\u00b2 = ", round(s2$r_squared, 2))))
}

#' Plot a stock-status index with its bootstrap interval
#' @param status One element of [calc_stock_status()].
#' @param lrp Limit reference point line.
#' @param main Title.
#' @export
plot_stock_status <- function(status, lrp = 0.4, main = "") {
  yr <- if (!is.null(status$year)) status$year else as.numeric(rownames(status))
  graphics::plot(yr, status$index, type = "n", xlab = "Year", ylab = "Standardised index",
                 main = main,
                 ylim = c(0, ceiling(max(c(status$index, status$IC_high), na.rm = TRUE))))
  graphics::grid()
  graphics::polygon(c(yr, rev(yr)), c(status$IC_high, rev(status$IC_low)),
                    col = "grey85", border = "grey85")
  graphics::lines(yr, status$index, type = "b", pch = 19)
  graphics::abline(h = lrp, col = "red", lty = 4)
}

#' Plot the retrospective HCR range against TAC and advice for one zone
#' @param x Rows of [run_retro()] for a single zone.
#' @export
plot_retro <- function(x) {
  ally <- c(x$HCR_tac, x$HCR_low, x$HCR_high, x$tac, x$advice)
  xlim <- range(x$year, na.rm = TRUE); ylim <- range(ally, na.rm = TRUE)
  xlim <- xlim + c(-1, 1) * diff(xlim) * 0.04
  ylim <- ylim + c(-1, 1) * diff(ylim) * 0.08
  graphics::plot(NA, xlim = xlim, ylim = ylim, xlab = "Year", ylab = "TAC (t)",
                 main = unique(x$zone), bty = "l", yaxs = "i")
  graphics::grid(col = "lightgrey", lty = 1, lwd = 0.2)
  ok <- !is.na(x$HCR_low) & !is.na(x$HCR_high)
  graphics::polygon(c(x$year[ok], rev(x$year[ok])), c(x$HCR_low[ok], rev(x$HCR_high[ok])),
                    col = "grey85", border = "grey85")
  graphics::arrows(x$year, x$advice, x$year, x$tac, length = 0, col = "red")
  graphics::points(x$year, x$tac, col = "red", pch = 21, bg = "orange")
  graphics::points(x$year, x$advice, col = "red", pch = 21, bg = "orange")
}
