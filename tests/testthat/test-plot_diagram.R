# plot_diagram() must draw without error on a kin_summary filtered to one age,
# return a complete layout (32 codes x 2 sexes + Focal, no NA coordinates),
# place every pair under the relative it descends from, and refuse incomplete
# or grouped input as DemoKin::plot_diagram() does.

yrs <- as.character(1995:2000)
k <- suppressMessages(kin2sex_lineage(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs],
                                      nf = pak_nf[, yrs], nm = pak_nm[, yrs], output_period = 2000))
k30 <- k$kin_summary |>
  dplyr::filter(age_focal == 30) |>
  dplyr::select(kin, sex_kin, count = count_living)
lineage_codes <- demokin_lineage_codes$kin[demokin_lineage_codes$level == "lineage"]

draw <- function(x, ...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  plot_diagram(x, ...)
}

test_that("plot_diagram() draws and returns the layout invisibly", {
  expect_invisible(draw(k30))
  lay <- draw(k30, title = "Pakistan 2000, age 30", rounding = 1, cex = 0.9)
  expect_s3_class(lay, "data.frame")
  expect_named(lay, c("kin", "sex_kin", "x", "y", "count"))
  kin_rows <- lay[lay$kin != "Focal", ]
  expect_equal(nrow(kin_rows), 64)
  expect_setequal(kin_rows$kin, lineage_codes)
  expect_equal(as.integer(table(kin_rows$kin)), rep(2L, 32))
  expect_true(all(kin_rows$sex_kin %in% c("f", "m")))
  expect_false(anyNA(lay$x))
  expect_false(anyNA(lay$y))
  expect_equal(sum(lay$kin == "Focal"), 1)
  expect_equal(lay$x[lay$kin == "Focal"], 0)
  expect_equal(lay$y[lay$kin == "Focal"], 0)
  expect_true(is.na(lay$count[lay$kin == "Focal"]))
  # counts carried over from the input
  m <- merge(kin_rows, k30, by = c("kin", "sex_kin"), suffixes = c("_lay", "_in"))
  expect_equal(nrow(m), 64)
  expect_equal(m$count_lay, m$count_in)
  # generations: ancestors above, descendants below
  expect_equal(unique(lay$y[lay$kin %in% c("ggm-mm", "ggm-pp")]), 3)
  expect_equal(unique(lay$y[lay$kin %in% c("gm-m", "gm-p")]), 2)
  expect_equal(unique(lay$y[lay$kin %in% c("m", "oa-m", "ya-p")]), 1)
  expect_equal(unique(lay$y[lay$kin %in% c("os", "ys", "coa-mm", "cya-pp")]), 0)
  expect_equal(unique(lay$y[lay$kin %in% c("d", "nos-m", "nys-p")]), -1)
  expect_equal(unique(lay$y[lay$kin %in% c("gd-m", "gd-p")]), -2)
  expect_equal(unique(lay$y[lay$kin %in% c("ggd-mm", "ggd-pp")]), -3)
  # mother's side left of Focal, father's side right
  expect_true(all(lay$x[lay$kin %in% c("gm-m", "oa-m", "ya-m", "coa-mm", "cya-mp")] < 0))
  expect_true(all(lay$x[lay$kin %in% c("gm-p", "oa-p", "ya-p", "coa-pm", "cya-pp")] > 0))
  # no two symbols at the same place
  expect_false(anyDuplicated(lay[, c("x", "y")]) > 0)
})

test_that("every pair hangs under the relative its lineage letter points to", {
  lay <- draw(k30)
  at <- function(kin, sex) lay$x[lay$kin == kin & lay$sex_kin == sex]
  centre <- function(kin) mean(lay$x[lay$kin == kin])
  # parent symbol -> pair of children (lineage letter = sex of the intermediate relative)
  under <- list(
    c("oa-m", "f", "coa-mm"), c("oa-m", "m", "coa-mp"), c("ya-m", "f", "cya-mm"), c("ya-m", "m", "cya-mp"),
    c("oa-p", "f", "coa-pm"), c("oa-p", "m", "coa-pp"), c("ya-p", "f", "cya-pm"), c("ya-p", "m", "cya-pp"),
    c("os", "f", "nos-m"), c("os", "m", "nos-p"), c("ys", "f", "nys-m"), c("ys", "m", "nys-p"),
    c("Focal", "f", "d"), c("d", "f", "gd-m"), c("d", "m", "gd-p"),
    c("gd-m", "f", "ggd-mm"), c("gd-m", "m", "ggd-mp"), c("gd-p", "f", "ggd-pm"), c("gd-p", "m", "ggd-pp"))
  for (u in under) expect_equal(centre(u[3]), at(u[1], u[2]), info = paste(u, collapse = " "))
  # ancestor couples sit above the grandparent they are the parents of
  expect_equal(centre("ggm-mm"), at("gm-m", "f"))
  expect_equal(centre("ggm-mp"), at("gm-m", "m"))
  expect_equal(centre("ggm-pm"), at("gm-p", "f"))
  expect_equal(centre("ggm-pp"), at("gm-p", "m"))
  # within every pair the female symbol is left of the male one
  for (kin in lineage_codes) expect_lt(at(kin, "f"), at(kin, "m"))
})

test_that("plot_diagram() works on a png device, with a male Focal and tibble/data.table input", {
  f <- tempfile(fileext = ".png")
  grDevices::png(f, width = 10, height = 8, units = "in", res = 72)
  lay <- plot_diagram(k30, sex_focal = "m", family = "serif")
  grDevices::dev.off()
  expect_true(file.exists(f))
  expect_gt(file.size(f), 0)
  expect_equal(lay$sex_kin[lay$kin == "Focal"], "m")
  expect_equal(nrow(draw(data.table::as.data.table(k30))), 65)
  expect_equal(nrow(draw(as.data.frame(k30))), 65)
  unlink(f)
})

test_that("plot_diagram() errors clearly on incomplete, grouped or duplicated input", {
  expect_error(draw(k30[k30$kin != "gm-m", ]), "missing the lineage codes: gm-m")
  expect_error(draw(k30[!k30$kin %in% c("coa-mm", "cya-pp"), ]), "coa-mm, cya-pp")
  expect_error(draw(k30[!(k30$kin == "d" & k30$sex_kin == "m"), ]), "d m")
  expect_error(draw(rbind(k30, data.frame(kin = "gm", sex_kin = "f", count = 1))), "not lineage codes: gm")
  expect_error(draw(rbind(k30, data.frame(kin = "c", sex_kin = "m", count = 1))), "not lineage codes: c")
  expect_error(draw(rbind(k30, k30[1, ])), "more than one row")
  expect_error(draw(k30[, c("kin", "count")]), "sex_kin")
  expect_error(draw(dplyr::rename(k30, count_living = count)), "count")
  bad <- k30; bad$sex_kin[1] <- "female"
  expect_error(draw(bad), "sex_kin must be 'f' or 'm'")
  expect_error(draw(as.list(k30)), "data frame")
  # two ages at once: every code twice
  k2 <- k$kin_summary |>
    dplyr::filter(age_focal %in% c(30, 31)) |>
    dplyr::select(kin, sex_kin, count = count_living)
  expect_error(draw(k2), "more than one row")
})
