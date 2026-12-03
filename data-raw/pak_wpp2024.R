# Builds the example data sets pak_pf, pak_pm, pak_ff, pak_fm, pak_nf, pak_nm:
# Pakistan, 1950-2023, single ages 0-100, from the UN World Population Prospects 2024
# (medium variant; complete life tables, fertility by single age, population on 1 January).
# Input: data-raw/pak_wpp2024.rds (not distributed), an extract for Pakistan of the WPP 2024
# CSV files (https://population.un.org/wpp/) with the life tables, fertility and population.
# Male fertility: WPP gives no male rates; the female schedule is shifted six years towards
# older ages (the approximate difference between the mean ages of fathers and mothers in
# Pakistan), so that the male TFR equals the female TFR. Illustrative only.
# Run from the package root: source("data-raw/pak_wpp2024.R")

w <- readRDS("data-raw/pak_wpp2024.rds")
yrs <- 1950:2023; A <- 101
mk <- function(dt, v) {
  m <- matrix(0, A, length(yrs), dimnames = list(0:100, yrs))
  m[cbind(dt$age + 1, match(dt$year, yrs))] <- dt[[v]]
  m
}
pak_pf <- mk(w$lt[w$lt$sex == "Female", ], "px")
pak_pm <- mk(w$lt[w$lt$sex == "Male", ], "px")
pak_ff <- mk(w$fert, "asfr")
pak_fm <- rbind(matrix(0, 6, length(yrs)), pak_ff[1:(A - 6), ])
dimnames(pak_fm) <- dimnames(pak_ff)
pak_nf <- mk(w$pop, "nf")
pak_nm <- mk(w$pop, "nm")
stopifnot(!anyNA(pak_pf), !anyNA(pak_pm), all(colSums(pak_ff) > 0), all(pak_nf >= 0), all(colSums(pak_nf) > 0))
usethis::use_data(pak_pf, pak_pm, pak_ff, pak_fm, pak_nf, pak_nm, overwrite = TRUE)
