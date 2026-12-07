# CSAS 11-2026 analysis, rebuilt on snowcrabPA.
# Replaces snow_crab_PA/CSAS_11-2026/data.R + script.R + function_crab_PA-v4.0.R.
# Every setting that was hard-coded or scattered through script.R is here.

library(snowcrabPA)

## ---- settings -------------------------------------------------------------
path        <- "~/crab_data"                         # raw data directory
out_dir     <- "output"                              # tables + figures
mgmt_file   <- "TAC_Landings_Science_Gestion.xlsx"   # all zones, one sheet each
ref_period  <- 2001:2020                             # standardisation reference
ref_13      <- 2008:2024                             # zone 13: post-moratorium
eval_year   <- 2025                                  # index year -> TAC for 2026
lrp         <- 0.4                                   # limit reference point
cv_tac      <- 0.10                                  # half-width of TAC range
sec_weight  <- 0.20                                  # max secondary adjustment
sec_max_z   <- 2                                     # z-score where it saturates
x_cap       <- Inf                                   # slides say 2; v4 code: none
n_boot      <- 1000
seed        <- 20261109

stocks <- list(West = c("12A", "12B", "16", "17"),
               East = c("12C", "13N", "14", "15", "16A"))
hcr_zones <- c("12A", "12B", "12C", "13", "14", "15", "16", "16A", "17")
stock_of  <- c("12A" = "West", "12B" = "West", "16" = "West", "17" = "West",
               "12C" = "East", "13" = "East", "14" = "East", "15" = "East",
               "16A" = "East")
retro_zones <- setdiff(hcr_zones, "12B")
retro_years <- 2002:2024

dir.create(out_dir, showWarnings = FALSE)
set.seed(seed)

## ---- 1. inputs (was data.R) ----------------------------------------------
inp <- build_inputs(path, management_file = mgmt_file)
crab_data <- inp$crab_data

## ---- 2. stock status ------------------------------------------------------
stock_status <- calc_stock_status(crab_data, inp$thermal_index, stocks, ref_period,
                                  lrp = lrp, n_boot = n_boot)

pdf(file.path(out_dir, "figures.pdf"), width = 10, height = 7)
for (s in names(stock_status)) plot_stock_status(stock_status[[s]], lrp, main = paste(s, "stock"))
plot_synchrony(crab_data[crab_data$zone %in% c("12A", "12B", "12C", "13N", "14", "15",
                                               "16", "16A", "17"), ])

## ---- 3. zone indices ------------------------------------------------------
index_zgc <- calc_boot_ic(crab_data[!crab_data$zone %in% c("13", "13N", "13S"), ],
                          ref_period, n_boot = n_boot, lrp = lrp)
index_13 <- calc_boot_ic(crab_data[crab_data$zone == "13N", ], ref_13,
                         n_boot = n_boot, lrp = lrp)
index_13$zone <- "13"            # 13N survey stands in for zone 13
index_zgc <- rbind(index_zgc, index_13)

## ---- 4. secondary indicators ---------------------------------------------
secondary_index <- build_secondary_index(inp$recruit, inp$adult_size_ratio,
                                         inp$thermal_index, index_zgc)
sec_modifier <- calc_secondary_modifier(secondary_index, ref_period,
                                        weight = sec_weight, max_anom = sec_max_z)

## ---- 5. HCR and TAC -------------------------------------------------------
res <- run_hcr(index_zgc, inp$management, hcr_zones, eval_year,
               stock_status = stock_status, stock_of = stock_of,
               secondary_modifier = sec_modifier, lrp = lrp, cv_tac = cv_tac,
               x_cap = x_cap, brk_pt = lrp)
layout(matrix(1:9, 3, byrow = TRUE)); par(mar = c(2, 2, 1, 1), oma = c(4, 4, 1, 1))
for (z in hcr_zones) plot_HCR(res$hcr[[z]], calc_TAC(res$hcr[[z]], eval_year, sec_modifier,
                                                    stock_status[[stock_of[z]]], lrp, cv_tac, x_cap))

## ---- 6. retrospective -----------------------------------------------------
retro <- run_retro(index_zgc, inp$management, retro_zones, retro_years,
                   stock_status = stock_status, stock_of = stock_of,
                   secondary_modifier = sec_modifier, lrp = lrp, cv_tac = cv_tac,
                   x_cap = x_cap, brk_pt = lrp)
layout(matrix(1:9, 3, byrow = TRUE))
for (z in unique(retro$zone)) plot_retro(retro[retro$zone == z, ])
layout(1)
dev.off()

## ---- outputs --------------------------------------------------------------
write.csv(res$tac, file.path(out_dir, paste0("tac_", eval_year + 1, ".csv")), row.names = FALSE)
write.csv(index_zgc, file.path(out_dir, "zone_index.csv"), row.names = FALSE)
write.csv(sec_modifier, file.path(out_dir, "secondary_modifier.csv"), row.names = FALSE)
write.csv(retro, file.path(out_dir, "retrospective.csv"), row.names = FALSE)
for (s in names(stock_status))
  write.csv(stock_status[[s]], file.path(out_dir, paste0("stock_status_", s, ".csv")),
            row.names = FALSE)
res$tac
