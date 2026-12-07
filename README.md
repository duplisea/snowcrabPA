# snowcrabPA

Essential functions of the northern Gulf snow crab precautionary-approach
analysis (CSAS 11-2026), consolidated from `function_crab_PA-v4.0.R`,
`data.R`, `script.R` and the parts of `snowcrAP` 0.1.0 those used.

```r
install.packages("snowcrabPA_1.0.0.tar.gz", repos = NULL, type = "source")
file.edit(system.file("scripts", "run_csas_2026.R", package = "snowcrabPA"))
```

Run the script after setting `path` to the `crab_data` folder. It writes the
TAC table, indices, the secondary modifier, the retrospective and the
figures to `output/`.

* `TRACE.md`: what the old script called and overwrote, the bugs found and
  the old -> new function map.
* `inst/verification/`: the script that checks the package against the v4
  code, and the 2026 TAC comparison.

The package is named `snowcrabPA` so that it can be installed alongside
`snowcrAP` 0.1.0, which the 2025 intrant and May 2026 documents still use.
