# Trace of `CSAS_11-2026/script.R` and how it maps to `snowcrabPA`

All findings below were confirmed by running the code (R 4.x, the shipped `crab_data/` files and `data_2026-11-09.rda`), not only by reading it.

## 1. What actually runs

```
crab_data/ (raw files)
  └─ data.R                      [not called by script.R; run separately]
       ├─ library(snowcrAP)      0.1.0 — only select_var(), create_thermal_data() → calc_lm_fill() are used
       ├─ source(function_crab_PA-v4.0.R) — create_crab_data() MASKS the snowcrAP version
       ├─ fill_NAs()             defined inline in data.R
       └─ save → CSAS_11-2026/data_<Sys.Date()>.rda
                  (rerunning today reproduces data_2026-11-09.rda exactly)

script.R
  ├─ setwd("c:/users/berminghamt/...")    hard-coded
  ├─ library(snowcrAP)                    no snowcrAP function is used by script.R;
  │                                       it only attaches data.table (Depends)
  ├─ source("function_crab_PA-v4.0.R")    defines 12 functions; masks calc_TAC, plot_HCR,
  │                                       create_crab_data from snowcrAP
  ├─ load("data_2026-11-09.rda")          raw_data, crab_data, recruit, legal, sub_legal,
  │                                       adult_size_ratio, thermal_index, LC_95plus
  ├─ L8–13   calc_stock_index() → calc_zgc() + GLOBAL thermal_index
  ├─ L16     summarize_pairwise_synchrony() → calc_zgc_icMMPUE95()   ✗ not defined
  ├─ L37–59  stock-status bootstrap loop (calc_stock_index) → stock_status$West/$East
  ├─ L62     plot_stock_status() reads GLOBAL stock_status
  ├─ L91–98  calc_boot_ic() → calc_zgc(); zone 13 = 13N with ref 2008:2024
  ├─ L104    calc_HCR() + plot_HCR() per zone
  ├─ L149–193 secondary indicators: two_over_three(), calc_anomal() → sec_modifier
  ├─ L196–227 size-indicator comparison (exploratory; uses LC_95plus)
  ├─ L232–443 zone 17 demo + 9 copy-pasted zone chunks: calc_HCR → calc_TAC → plot_HCR
  ├─ L449–484 retrospective loop → plot_retro()
  └─ L488–544 cross_corr_crab() defined inline → normalize(), PUE, NUE   ✗ none defined
```

`script.R` is not a valid R file: lines 72–88 and the slide text between chunks are R Markdown (`## ...`, `<div>`, ```` ```{R} ````). It is a `.Rmd` pasted into an `.R`.

## 2. Function masking (which definition wins)

| Function | snowcrAP 0.1.0 | function_crab_PA-v4.0.R | Used by | Winner |
|---|---|---|---|---|
| `create_crab_data` | yes | yes (pads to 2025, keeps all survey vars) | data.R | **v4** |
| `calc_TAC` | yes (different signature: `HCR, zone, index`) | yes | script.R | **v4** |
| `plot_HCR` | yes (fits the HCR itself, `lm(y ~ x)`) | yes (plots a `calc_HCR` object) | script.R | **v4** |
| `select_var`, `create_thermal_data`, `calc_lm_fill` | yes | — | data.R | snowcrAP |
| `calc_zgc`, `calc_boot_ic`, `calc_stock_index`, `calc_anomal`, `two_over_three`, `calc_HCR`, `plot_stock_status`, `plot_retro`, `summarize_pairwise_synchrony` | — | yes | script.R | v4 |
| `calc_zgc_icMMPUE95` | — | — (only in `function_crab_PA-v3_SLmod_...R`, never sourced) | v4 synchrony | **missing**; its body is identical to v4 `calc_zgc` |

Not used anywhere on this path: the other 11 snowcrAP functions (`calc_Blim`, `detect_low_regime`, `calc_group_index`, `calc_stock_status`, `calc_zone_index`, `calc_combine_index`, `calc_status_penalty`, `calc_recovery_based_threshold`, `plot_index`, `normalise`, …), `Fonctions_mod_SLoboda_AP.R` (a separate tidyverse re-implementation; it needs `data_PUE`/`data_NUE`, which nothing creates), `function_crab_PA-v3_SLmod_...R`, everything in `Meeting_science_05-2026/`, `snow_crab_PA/*.R` (v2.x), `snowcrAP/archives/`.

## 3. Object overwrites in script.R

| Object | Overwritten at | Effect |
|---|---|---|
| `stock_status` | L37 → L42 per stock | Only `West` and `East` exist (`NGSL` commented out at L27) |
| `index_zgc` | L91 → L98 | All zones except 13, then 13 (from 13N) appended |
| `HCR`, `TAC` | L104, L305–442 (×9), L451 loop | Only the last zone survives; `HCR17`/`TAC17` are separate |
| `sec_modifier` | L191 → L192 | See bug B below |
| `size` | L196 → L202 | Stacked table replaced by merged anomalies |
| `retro` | L449 → L473–480 | rbind accumulation, then merge with management |
| `zone`, `i`, `a` | loop variables | `zone` reused by retro, plot and cross-corr loops |
| graphics state | `layout()`/`par()` L102, L482, L538, inside synchrony | never fully restored |

## 4. Problems found (all confirmed by execution)

**A. TAC input file contains only zone 12A, as text.** `crab_data/TAC_Landings_Sciences.csv` is an export of the "Zone 12A" sheet of `TAC_Landings_Science_Gestion.xlsx`. `data_2026-11-09.rda` therefore has 43 rows of 12A with character columns. With it, every `calc_HCR`/`calc_TAC`/`plot_HCR` call from L104 on fails (*"variable 1 has no levels"* / *"non-numeric argument"*). The archived CSV (`crab_data/archives/`) has all 9 zones; the workbook agrees with it on every TAC and on all advice values but one (zone 13, 2021: 280.6 in the workbook vs 246.1 in the archive).

**B. Secondary modifier uses one indicator, not the mean of four.** L192 `ifelse(ncol(merge_sec_mod<=3), <col 3>, <rowMeans>)` always takes the first branch. Column 3 is the first indicator alphabetically, `adult_size_ratio`. The slides describe an unweighted mean of four indicators; the code used one. This affects 309 of 580 zone-years.

**C. Stock-status adjustment returns NaN for every zone.** The 9 zone chunks and the retrospective pass `ss = list(stock_status$NGSL)`, but `NGSL` is never computed, so `mean(numeric(0))` gives `NaN` for every TAC. The zone 17 demo instead passes both stocks and averages West and East. The slide text says the adjustment uses the stock the zone belongs to.

**D. Missing functions/objects.** `calc_zgc_icMMPUE95` (synchrony), `normalize`, `PUE`, `NUE` (cross-correlation) are undefined.

**E. Hidden globals and no seed.** `calc_stock_index` reads the global `thermal_index` and `plot_stock_status` reads the global `stock_status`. No `set.seed()`, so bootstrap intervals change on each run.

**F. Rule vs slides.** The slides describe segment 1 as "exponential" and a plateau above index = 2 (segment 3). The code uses a quadratic `a·x²` for segment 1 and never caps the TAC.

**G. Smaller issues.** The reference periods differ: 2001:2020 in the analysis, a hard-coded 2000:2019 in synchrony, and "2000-2019" in the slide text. `adult_size_ratio` is legal/sub-legal, while the slide text says sub-legal/legal. Its `se` is the legal-size SE. `LC_95plus` has duplicated zone-years. Zone 13 has no thermal indicator because thermal data exist only for 13N and 13S. The retrospective fits the HCR on all years (in-sample). Both `data.R` and `create_crab_data` hard-code 2025 as the last year.

## 5. Old → new

| Was | Now (`snowcrabPA`) | Change |
|---|---|---|
| data.R + v4 `create_crab_data` + `select_var` + `create_thermal_data` + `calc_lm_fill` + `fill_NAs` + zone-16 thermal "twist" + LC load | `build_inputs()` (uses `read_cpue`, `read_postseason`, `read_management`, `read_thermal`, `read_lc`, `select_var`, `fill_gaps`) | No positional column renaming; last year detected, not hard-coded; reads the TAC workbook (all sheets) and warns on a single-zone file |
| `calc_zgc` / `calc_zgc_icMMPUE95` | `calc_zgc()` | One function; moving-average variable is an argument |
| `calc_boot_ic` | `calc_boot_ic()` | `lrp`/`usr` are arguments; bootstrap aligned by year × zone |
| `calc_stock_index` | `calc_stock_index(x, thermal_index, ...)` | Thermal index passed in, not read from global |
| script.R L37–59 loop | `calc_stock_status()` | Function; returns a `year` column |
| `summarize_pairwise_synchrony` | `calc_synchrony()` + `plot_synchrony()` | Calculation separated from plotting; works without the missing helper |
| `two_over_three`, `calc_anomal` | `two_over_three()`, `calc_anomaly()` | Safe for short series / equal-length groups |
| script.R L149–193 | `build_secondary_index()` + `calc_secondary_modifier()` | **Bug B fixed**: true mean of the indicators |
| `calc_HCR` | `calc_HCR()` | Same fit; columns by name, not position |
| `calc_TAC` | `calc_TAC()` | **Bug C fixed**: takes the zone's own stock status; optional `x_cap` (plateau); returns its components; NA plus warning instead of an error or silent NaN |
| 9 copy-pasted zone chunks | `run_hcr()` | One call; zone → stock mapping explicit |
| retrospective loop | `run_retro()` | Same output columns |
| `plot_HCR`, `plot_stock_status`, `plot_retro` | same names | No globals |
| `cross_corr_crab`, size comparison, 16W/16E demo | dropped | Exploratory or unrunnable |
| settings scattered in script.R | top of `inst/scripts/run_csas_2026.R` | — |

## 6. Verification

Comparison of the package with the v4 code on the shipped data, using the same random seeds:

* `build_inputs()` reproduces every object in `data_2026-11-09.rda` exactly (raw table, crab_data, thermal index, recruit, adult size ratio, LC). The one exception is `management`, which now comes from the workbook.
* Stock status (West, East), `calc_boot_ic` (all zones and 13N), synchrony φ, the 4 secondary multipliers, HCR slopes for all 9 zones, the 2026 TACs and the full retrospective are identical when given the same inputs. For that comparison the v4 code was given the zone's own stock and the single-indicator modifier.
* With bugs B and C fixed, the secondary modifier changes for every zone. The 2026 TACs move by −15% (12B) to +10% (16) against the single-indicator version (`tac_2026_comparison.csv`). The stock-status multiplier is 1 everywhere in 2025, because both stocks are above the LRP.

## 7. Decisions for the team

1. Confirm that the workbook is the TAC source of record, and which advice value is right for zone 13 in 2021.
2. Confirm that the secondary modifier should be the mean of all four indicators (current fix). The previously presented numbers used `adult_size_ratio` only.
3. Decide on the plateau: set `x_cap <- 2` in the run script to match the slides, or keep `Inf` to match the code.
4. Choose one reference period (2001:2020 vs 2000:2019).
5. `adult_size_ratio` direction: legal/sub-legal (code) or sub-legal/legal (slides)?
