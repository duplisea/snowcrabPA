# Assembling analysis inputs ------------------------------------------------
#
# Replaces: data.R (CSAS_11-2026), select_var() from snowcrAP 0.1.0 and the
# fill_NAs() helper defined inline in data.R.

#' Extract variables from the wide raw table into long format
#'
#' @param x Wide table with year, zone, `v` and `se_v` columns.
#' @param v Variable names (case-insensitive).
#' @param v.names Labels to use in the `var` column.
#' @param yr.col,z.col Year and zone column names in `x`.
#' @return data.frame with `year`, `zone`, `var`, `value`, `se`.
#' @export
select_var <- function(x, v, v.names = as.character(v), yr.col = "annee", z.col = "zone") {
  v <- tolower(v)
  out <- NULL
  for (i in seq_along(v)) {
    d <- x[, c(yr.col, z.col)]
    colnames(d) <- c("year", "zone")
    d$var <- v.names[i]
    d$value <- x[, v[i]]
    d$se <- x[, paste0("se_", v[i])]
    out <- rbind(out, d)
  }
  out
}

#' Fill missing values in one annual series
#'
#' Interior gaps take the mean of the nearest observed values on either side
#' (the same value for every year of a multi-year gap); the SE becomes
#' `sqrt((se_before^2 + se_after^2) / 2)`. Trailing gaps repeat the last
#' observation and its SE. Leading gaps are left NA.
#'
#' @param x data.frame for a single zone and variable with `year`, `value`, `se`.
#' @return `x` with gaps filled (original row order kept).
#' @export
fill_gaps <- function(x) {
  o <- order(x$year)
  v <- x$value[o]; s <- x$se[o]
  obs <- which(!is.na(v))
  if (length(obs) == 0) return(x)
  for (i in which(is.na(v))) {
    if (i > min(obs) && i < max(obs)) {
      a <- obs[max(which(obs < i))]; b <- obs[min(which(obs > i))]
      v[i] <- (v[a] + v[b]) / 2
      s[i] <- sqrt((s[a]^2 + s[b]^2) / 2)
    } else if (i > max(obs)) {
      v[i] <- v[max(obs)]
      s[i] <- s[max(obs)]
    }
  }
  x$value[o] <- v; x$se[o] <- s
  x
}

#' Fill gaps for every zone x variable series of a long table
#' @param x Long table (`year`, `zone`, `var`, `value`, `se`).
#' @return `x` with gaps filled by [fill_gaps()].
#' @export
fill_gaps_all <- function(x) {
  for (z in unique(x$zone)) for (v in unique(x$var)) {
    i <- x$zone == z & x$var == v
    if (any(i)) x[i, ] <- fill_gaps(x[i, ])
  }
  x
}

#' Build every input the analysis needs from the raw data directory
#'
#' One call replaces `data.R`. Reads all raw files, builds the zone-level
#' commercial and survey indices (CPUE and PUE95, gaps filled), the thermal
#' habitat index and the raw secondary indicators.
#'
#' @param path Directory with the raw files (`crab_data`).
#' @param management_file Management data file, relative to `path` or absolute.
#'   Defaults to the multi-sheet workbook.
#' @param lc_file Commercial length `.rda` (relative to `path`), or `NULL`.
#' @param last_year Final year; series are padded to it. Default: the latest
#'   year found in the CPUE and survey files.
#' @param drop_secondary_zones Zones excluded from the secondary indicators.
#' @return A list:
#'   * `raw`: wide zone x year table (survey + commercial)
#'   * `management`: landings / TAC / advice ([read_management()])
#'   * `crab_data`: long CPUE + PUE95 table, gaps filled ([fill_gaps()])
#'   * `thermal_index`: [read_thermal()]
#'   * `recruit`: post-season adolescents >= 78 mm (`ado78plus`)
#'   * `sub_legal`, `legal`: adults < 95 mm and >= 95 mm
#'   * `adult_size_ratio`: legal / sub-legal adults (`se` set to NA)
#'   * `lc_95plus`: [read_lc()] output, or `NULL`
#' @export
build_inputs <- function(path,
                         management_file = "TAC_Landings_Science_Gestion.xlsx",
                         lc_file = "Table_LC_crabes_commerciaux_parzone_parannee_2025.rda",
                         last_year = NULL,
                         drop_secondary_zones = c("17N", "17S")) {
  if (is.null(last_year)) last_year <- detect_last_year(path)
  cpue <- read_cpue(path, last_year)
  ps <- read_postseason(path, last_year)

  raw <- NULL
  for (z in unique(c(cpue$zone, ps$zone))) {
    raw <- rbind(raw, merge(ps[ps$zone == z, ], cpue[cpue$zone == z, ],
                            by = c("annee", "zone"), all = TRUE))
  }
  raw <- raw[, !names(raw) %in% c("ci_low", "ci_high")]

  crab_data <- select_var(raw, v = c("cpue", "pue95"), v.names = c("CPUE", "PUE95"))
  crab_data <- fill_gaps_all(crab_data)

  sec <- function(v, lab) {
    d <- select_var(raw, v = v, v.names = lab)
    d[!d$zone %in% drop_secondary_zones, ]
  }
  recruit <- sec("ado78plus", "recruitment")
  sub_legal <- sec("adu95moins", "sublegal")
  legal <- sec("adu95plus", "legal")
  asr <- merge(legal, sub_legal, by = c("year", "zone"))
  adult_size_ratio <- data.frame(year = asr$year, zone = asr$zone, var = "adult_size_ratio",
                                 value = asr$value.x / asr$value.y, se = NA_real_)

  mf <- if (file.exists(management_file)) management_file else file.path(path, management_file)
  lc <- NULL
  if (!is.null(lc_file)) {
    lf <- if (file.exists(lc_file)) lc_file else file.path(path, lc_file)
    if (file.exists(lf)) lc <- read_lc(lf) else warning("LC file not found: ", lf)
  }

  list(raw = raw,
       management = read_management(mf),
       crab_data = crab_data,
       thermal_index = read_thermal(path),
       recruit = recruit,
       sub_legal = sub_legal,
       legal = legal,
       adult_size_ratio = adult_size_ratio,
       lc_95plus = lc)
}

detect_last_year <- function(path) {
  yrs <- c(read_cpue(path, last_year = NULL)$annee,
           read_postseason(path, last_year = NULL)$annee)
  max(yrs, na.rm = TRUE)
}
