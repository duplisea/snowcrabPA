# Readers for the raw input files ------------------------------------------
#
# Replaces: create_crab_data() in function_crab_PA-v4.0.R (which masked the
# snowcrAP 0.1.0 version), create_thermal_data() + calc_lm_fill() from
# snowcrAP 0.1.0, the zone-16 thermal "twist" in data.R and the LC load in
# data.R.

# Zone codes used in file names / files -> codes used in the analysis
.zone_recode <- c("16EST" = "16E", "16est" = "16E",
                  "16OUEST" = "16W", "16ouest" = "16W",
                  "13Q" = "13N", "13TN" = "13S", "13T" = "13S")

recode_zone <- function(z) {
  hit <- z %in% names(.zone_recode)
  z[hit] <- .zone_recode[z[hit]]
  z
}

# pad a data frame to every year from its first year to last_year
pad_years <- function(d, last_year, year_col = "annee") {
  if (is.null(last_year)) return(d)
  last_year <- max(last_year, d[[year_col]], na.rm = TRUE)
  yrs <- data.frame(seq(min(d[[year_col]], na.rm = TRUE), last_year, 1))
  names(yrs) <- year_col
  merge(yrs, d, by = year_col, all = TRUE)
}

#' Read commercial standardised CPUE files
#'
#' Reads every Excel file in `path` whose name contains `pattern`
#' (e.g. `PUESTD No_bat & Quadril Zone16EST.xlsx`). The zone is taken from
#' the text after `"Zone"` in the file name. Columns are expected in the order
#' year, mean, lower CI, upper CI (`ANNEE`, `moy_std`, `inf`, `sup`).
#'
#' @param path Directory holding the files.
#' @param last_year Each zone is padded with empty rows up to this year
#'   (`NULL`: no padding).
#' @param pattern File-name pattern.
#' @return data.frame with `annee`, `cpue`, `se_cpue`, `ci_low`, `ci_high`,
#'   `zone`. `se_cpue` is derived from the 95% CI: (sup - inf) / (2 * 1.96).
#' @export
read_cpue <- function(path, last_year, pattern = "PUESTD") {
  files <- list.files(path = path, pattern = pattern)
  if (length(files) == 0) stop("No commercial CPUE files matching '", pattern, "' in ", path)
  out <- NULL
  for (f in files) {
    d <- as.data.frame(readxl::read_excel(path = file.path(path, f)))
    colnames(d)[1] <- "annee"
    d <- pad_years(d, last_year)
    zone <- strsplit(f, split = "Zone")[[1]][2]
    d$zone <- strsplit(zone, split = "[.]")[[1]][1]
    out <- rbind(out, d)
  }
  out$se_cpue <- (out$sup - out$inf) / (2 * 1.96)
  out <- out[, c(1, 2, 6, 3:5)]
  colnames(out) <- c("annee", "cpue", "se_cpue", "ci_low", "ci_high", "zone")
  out$zone <- recode_zone(out$zone)
  out
}

#' Read post-season survey summary files
#'
#' Reads every CSV in `path` matching `pattern`
#' (`SOMMAIRE_PUE_STANDARDISE_ZONE_*.csv`). Column names are lower-cased;
#' `mean_*` columns are renamed to their bare variable name and
#' `mean_nue95`/`se_nue95` to `pue95`/`se_pue95`. CI columns are dropped.
#'
#' @inheritParams read_cpue
#' @return data.frame with `annee`, `zone` and, for each survey variable `v`,
#'   columns `v` and `se_v` (e.g. `pue95`, `se_pue95`, `ado78plus`, ...).
#' @export
read_postseason <- function(path, last_year, pattern = "SOMMAIRE_PUE_STANDARDISE_ZONE") {
  files <- list.files(path = path, pattern = pattern)
  if (length(files) == 0) stop("No post-season files matching '", pattern, "' in ", path)
  out <- NULL
  for (f in files) {
    d <- data.table::fread(input = file.path(path, f), header = TRUE, data.table = FALSE)
    colnames(d) <- tolower(names(d))
    zone <- unique(d$zone)
    d <- pad_years(d, last_year)
    d$zone <- zone
    out <- rbind(out, d)
  }
  out$zone <- recode_zone(out$zone)
  # keep annee, zone, mean_* and se_* ; rename mean_x -> x, nue95 -> pue95
  keep <- names(out) %in% c("annee", "zone") | grepl("^(mean|se)_", names(out))
  out <- out[, keep]
  names(out) <- sub("^mean_", "", names(out))
  names(out) <- sub("nue95$", "pue95", names(out))
  out
}

#' Read management data (landings, TAC, science advice)
#'
#' Accepts either the multi-sheet workbook (`TAC_Landings_Science_Gestion.xlsx`,
#' one sheet per zone; all sheets are stacked) or a semicolon-separated CSV with
#' comma decimals (`TAC_Landings_Sciences.csv`). Names are lower-cased and the
#' first column is renamed `zone`. Numeric columns stored as text are converted.
#'
#' A warning is raised if only one zone is present or `tac` has no numeric
#' values: the CSV that `data.R` read for the November 2026 run contained only
#' the zone 12A sheet, stored as text, which broke every HCR call.
#'
#' @param file Path to the `.xlsx` or `.csv` file.
#' @return data.frame with at least `zone`, `year`, `tac`, `tac_prop_sciences`.
#' @export
read_management <- function(file) {
  if (!file.exists(file)) stop("Management file not found: ", file)
  if (grepl("\\.xlsx?$", file, ignore.case = TRUE)) {
    sheets <- readxl::excel_sheets(file)
    d <- do.call(rbind, lapply(sheets, function(s) {
      x <- as.data.frame(readxl::read_excel(file, sheet = s, col_types = "text"))
      names(x) <- tolower(names(x))
      x
    }))
  } else {
    d <- data.table::fread(input = file, header = TRUE, dec = ",",
                           data.table = FALSE, colClasses = "character")
    names(d) <- tolower(names(d))
  }
  names(d)[1] <- "zone"
  num_cols <- c("year", "landings", "tac", "gestion", "recommandation", "min", "max",
                "tac_gestion", "tac_prop", "tac_min", "tac_max", "tac_prop_sciences")
  for (v in intersect(num_cols, names(d))) {
    d[[v]] <- suppressWarnings(as.numeric(gsub(",", ".", d[[v]])))
  }
  d$zone <- as.character(d$zone)
  if (length(unique(d$zone)) < 2)
    warning("Management data contains a single zone (", unique(d$zone), "). ",
            "Was a single sheet exported to CSV?")
  if (!"tac" %in% names(d) || all(is.na(d$tac)))
    warning("Management data has no numeric 'tac' values.")
  d
}

#' Read and extend the thermal habitat index
#'
#' Reads `IndicesHabitatCrabeDesNeiges.txt`, keeps year, zone, total area and
#' the habitat column `ncol_data` (default 6: bottom area bathed by water
#' between -1 and 3 C). Zones listed in `merge_before_fill` are summed into a
#' new zone and their components dropped (17 = 17N + 17S). Each zone is then
#' extended back to `start_year` by a linear trend on year (observed values
#' kept; fitted values capped at the zone's total area; zones with fewer than
#' `min_points` observations are left NA). Finally zones in `sum_after_fill`
#' are added as sums while keeping the components (16 = 16E + 16W).
#'
#' @param path Directory holding the file.
#' @param file File name.
#' @param ncol_data Column of the raw file used as the habitat index.
#' @param start_year First year of the extended series.
#' @param min_points Minimum observations required for the linear fill.
#' @param merge_before_fill,sum_after_fill Named lists of zone combinations.
#' @return data.frame with `year`, `zone`, `thi`.
#' @export
read_thermal <- function(path, file = "IndicesHabitatCrabeDesNeiges.txt",
                         ncol_data = 6, start_year = 1985, min_points = 5,
                         merge_before_fill = list("17" = c("17N", "17S")),
                         sum_after_fill = list("16" = c("16E", "16W"))) {
  d <- data.table::fread(input = file.path(path, file), header = FALSE, skip = 9,
                         data.table = FALSE)
  d <- d[, c(1:3, ncol_data)]
  colnames(d) <- c("year", "zone", "area_tot", "thi")
  d$zone <- as.character(d$zone)

  for (new in names(merge_before_fill)) {
    parts <- merge_before_fill[[new]]
    m <- merge(d[d$zone == parts[1], -2], d[d$zone == parts[2], -2],
               by = "year", all = TRUE)
    d <- rbind(d[!d$zone %in% parts, ],
               data.frame(year = m$year, zone = new,
                          area_tot = m$area_tot.x + m$area_tot.y,
                          thi = m$thi.x + m$thi.y))
  }

  years <- start_year:max(d$year, na.rm = TRUE)
  out <- NULL
  for (z in unique(d$zone)) {
    x <- d[d$zone == z, ]
    thi <- lm_fill(x$year, x$thi, years, min_points)
    max_area <- max(x$area_tot, na.rm = TRUE)
    thi[!is.na(thi) & thi > max_area] <- max_area
    out <- rbind(out, data.frame(year = years, zone = z, thi = thi))
  }

  for (new in names(sum_after_fill)) {
    parts <- sum_after_fill[[new]]
    m <- merge(out[out$zone == parts[1], -2], out[out$zone == parts[2], -2], by = "year")
    out <- rbind(out, data.frame(year = m$year, zone = new, thi = m$thi.x + m$thi.y))
  }
  out
}

# linear trend fill: observed values kept, gaps / extensions from lm(value ~ year)
lm_fill <- function(years, values, target_years, min_points) {
  ok <- !is.na(values)
  if (sum(ok) < min_points) return(rep(NA_real_, length(target_years)))
  fit <- stats::lm(values[ok] ~ years[ok])
  res <- unname(stats::coef(fit)[1] + stats::coef(fit)[2] * target_years)
  obs <- match(target_years, years[ok])
  res[!is.na(obs)] <- values[ok][obs[!is.na(obs)]]
  res
}

#' Read mean commercial carapace length of legal-size males
#'
#' @param file `.rda` containing `donnees_LC_Taille_legale`.
#' @return Long-format data.frame (`year`, `zone`, `var` = "LC_95plus",
#'   `value`, `se`).
#' @export
read_lc <- function(file) {
  e <- new.env()
  load(file, envir = e)
  lc <- e$donnees_LC_Taille_legale
  if (is.null(lc)) stop("'donnees_LC_Taille_legale' not found in ", file)
  data.frame(year = lc$AN, zone = lc$SS_ZONE, var = "LC_95plus",
             value = lc$mean_LC, se = lc$se.LC)
}
