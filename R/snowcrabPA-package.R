#' snowcrabPA: precautionary approach for northern Gulf snow crab
#'
#' Pipeline (see `system.file("scripts", "run_csas_2026.R", package = "snowcrabPA")`):
#'
#' 1. [build_inputs()]: read raw files -> long tables.
#' 2. [calc_stock_status()]: habitat-weighted stock index + bootstrap, per stock.
#' 3. [calc_boot_ic()]: zone index (ZGC) + bootstrap, per management zone.
#' 4. [build_secondary_index()] -> [calc_secondary_modifier()].
#' 5. [run_hcr()] / [calc_HCR()] + [calc_TAC()]: TAC range per zone.
#' 6. [run_retro()]: retrospective comparison.
#'
#' @keywords internal
"_PACKAGE"
