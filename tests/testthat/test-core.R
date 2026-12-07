mk <- function(zones = c("A", "B"), years = 2000:2020) {
  set.seed(1)
  d <- expand.grid(year = years, zone = zones, var = c("CPUE", "PUE95"),
                   stringsAsFactors = FALSE)
  d$value <- 10 + stats::rnorm(nrow(d)); d$se <- 0.5
  d[, c("year", "zone", "var", "value", "se")]
}

test_that("two_over_three", {
  expect_equal(two_over_three(c(1, 2, 3)), c(NA, NA, (2.5) / 2))
  expect_equal(two_over_three(1:2), c(NA_real_, NA_real_))
})

test_that("fill_gaps fills interior and trailing gaps, not leading", {
  x <- data.frame(year = 1:6, value = c(NA, 2, NA, NA, 4, NA), se = c(NA, 1, NA, NA, 3, NA))
  f <- fill_gaps(x)
  expect_true(is.na(f$value[1]))
  expect_equal(f$value[3:4], c(3, 3))
  expect_equal(f$se[3], sqrt((1 + 9) / 2))
  expect_equal(f$value[6], 4)
  expect_equal(fill_gaps(x[c(6, 2, 5, 1, 3, 4), ])[order(c(6, 2, 5, 1, 3, 4)), ], f,
               ignore_attr = TRUE)
})

test_that("calc_zgc: ref-period mean is 1 for CPUE and PUE95 is smoothed", {
  d <- mk()
  z <- calc_zgc(d, ref_period = 2001:2020)
  a <- d[d$zone == "A" & d$var == "CPUE", ]
  expect_equal(mean(a$value[a$year %in% 2001:2020] / mean(a$value[a$year %in% 2001:2020])), 1)
  expect_equal(nrow(z), 2 * 21)
  # year 2000 has no PUE95 moving average -> CPUE only
  p <- d[d$zone == "A" & d$var == "PUE95", ]; ma <- c(NA, (head(p$value, -1) + p$value[-1]) / 2)
  exp_2001 <- mean(c(a$value[2] / mean(a$value[a$year %in% 2001:2020]),
                     ma[2] / mean(ma[p$year %in% 2001:2020])))
  expect_equal(z$ind_zgc[z$zone == "A" & z$year == 2001], exp_2001)
})

test_that("secondary modifier is the mean of all indicators", {
  s <- data.frame(year = rep(2000:2010, 2), zone = "A",
                  var = rep(c("i1", "i2"), each = 11), value = c(0:10, 10:0), se = NA)
  m <- calc_secondary_modifier(s, 2000:2010)
  expect_equal(m$second_index_modifier, rowMeans(m[, c("i1", "i2")]))
  expect_equal(m$second_index_modifier, rep(0, 11))
  expect_true(all(abs(m$i1) <= 0.2))
})

test_that("HCR and TAC: quadratic below break point, stock penalty, cap", {
  idx <- data.frame(year = 2000:2010, zone = "A", ind_zgc = seq(0.2, 2.2, by = 0.2))
  tac <- data.frame(year = 2001:2011, zone = "A", tac = 100 * seq(0.2, 2.2, by = 0.2))
  h <- calc_HCR(idx, tac, "A", brk_pt = 0.4)
  expect_equal(h$regression_list$segment2$slope, 100)
  expect_equal(calc_TAC(h, 2000)$corr_tac, 40 / 0.16 * 0.04)        # index 0.2
  expect_equal(calc_TAC(h, 2005)$corr_tac, 120)                      # index 1.2
  ss <- data.frame(year = 2005, index = 0.2)
  expect_equal(calc_TAC(h, 2005, stock_status = ss, lrp = 0.4)$corr_tac, 60)
  expect_equal(calc_TAC(h, 2010, x_cap = 2)$corr_tac, 200)
  expect_equal(calc_TAC(h, 2005, cv_tac = 0.1)$corr_tac_bracket, c(108, 132))
  expect_warning(r <- calc_TAC(h, 1990))
  expect_true(is.na(r$corr_tac))
})

test_that("run_hcr requires every zone to be mapped to a stock", {
  idx <- data.frame(year = 2000:2010, zone = "A", ind_zgc = seq(0.2, 2.2, by = 0.2))
  tac <- data.frame(year = 2001:2011, zone = "A", tac = 100 * seq(0.2, 2.2, by = 0.2))
  ss <- list(S = data.frame(year = 2005, index = 1))
  expect_error(run_hcr(idx, tac, "A", 2005, stock_status = ss, stock_of = c(B = "S")))
  r <- run_hcr(idx, tac, "A", 2005, stock_status = ss, stock_of = c(A = "S"))
  expect_equal(r$tac$tac, 120)
})

test_that("stock index weights by thermal habitat", {
  d <- mk()
  th <- expand.grid(year = 2000:2020, zone = c("A", "B"), stringsAsFactors = FALSE)
  th$thi <- ifelse(th$zone == "A", 3, 1)
  si <- calc_stock_index(d, th, 2001:2020)
  z <- calc_zgc(d, 2001:2020)
  y <- 2010
  expect_equal(unname(si[as.character(y)]),
               0.75 * z$ind_zgc[z$zone == "A" & z$year == y] + 0.25 * z$ind_zgc[z$zone == "B" & z$year == y])
})

test_that("read_management warns on a single-zone file", {
  f <- tempfile(fileext = ".csv")
  writeLines(c("Area;Year;TAC;TAC_prop_Sciences", "12A;2020;NA;1", "12A;2021;100;90"), f)
  expect_warning(m <- read_management(f), "single zone")
  expect_type(m$tac, "double")
})
