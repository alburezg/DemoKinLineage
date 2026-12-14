# The lineage model must (1) use the same projection as DemoKin's dense matrices,
# (2) add up to DemoKin's 14 two-sex kin types for a female Focal, (3) expand
# output_kin requests correctly and (4) keep DemoKin's output conventions.

yrs <- as.character(1990:2000)
agg_lineage <- function(df) {
  df <- data.table::as.data.table(df)
  df[, base := DemoKinLineage:::lineage_base[kin]]
  df <- df[, list(living = sum(living), dead = sum(dead)),
           by = c(intersect(c("year", "cohort"), names(df)), "age_focal", "sex_kin", "base", "age_kin")]
  data.table::setnames(df, "base", "kin")
  df
}
same_as <- function(a, b, keys, tol = 1e-10) {
  m <- merge(data.table::as.data.table(a), data.table::as.data.table(b), by = keys, suffixes = c("_a", "_b"))
  expect_equal(nrow(m), nrow(a))
  expect_equal(nrow(m), nrow(b))
  expect_lt(max(abs(m$living_a - m$living_b)), tol)
  expect_lt(max(abs(m$dead_a - m$dead_b), na.rm = TRUE), tol)
  expect_identical(is.na(m$dead_a), is.na(m$dead_b))
}

test_that("U_times() and F_times() are the products with DemoKin's dense matrices", {
  r <- DemoKinLineage:::lineage_rates(pak_pf[, "2000"], pak_pm[, "2000"], pak_ff[, "2000"], pak_fm[, "2000"], 0.49)
  M <- build_matrices_2sex(pak_pf[, "2000"], pak_pm[, "2000"], pak_ff[, "2000"], pak_fm[, "2000"], 0.49)
  set.seed(1)
  X <- matrix(stats::runif(404 * 5), 404, 5)
  Pf <- function(X) { X[102:404, ] <- 0; X }
  Pm <- function(X) { X[c(1:101, 203:404), ] <- 0; X }
  expect_equal(DemoKinLineage:::U_times(r, X), M$Ut %*% X, tolerance = 1e-12)
  expect_equal(DemoKinLineage:::F_times(r, X), M$Ft %*% X, tolerance = 1e-12)
  expect_equal(DemoKinLineage:::F_times(r, X, "f"), M$Ft_star %*% X, tolerance = 1e-12)
  expect_equal(DemoKinLineage:::F_times(r, X, "f"), M$Ft %*% Pf(X), tolerance = 1e-12)
  expect_equal(DemoKinLineage:::F_times(r, X, "m"), M$Ft %*% Pm(X), tolerance = 1e-12)
})

test_that("stable model: lineage types add up to DemoKin's two-sex types (female Focal)", {
  skip_if_not_installed("DemoKin", "1.2.0")
  L <- kin_time_invariant_2sex_lineage(pak_pf[, "2000"], pak_pm[, "2000"], pak_ff[, "2000"], pak_fm[, "2000"], birth_female = 0.49)
  D <- DemoKin::kin_time_invariant_2sex(pak_pf[, "2000"], pak_pm[, "2000"], pak_ff[, "2000"], pak_fm[, "2000"], birth_female = 0.49)
  same_as(agg_lineage(L), D, c("age_focal", "sex_kin", "kin", "age_kin"))
})

test_that("time-varying model: period and cohort outputs add up to DemoKin (female Focal)", {
  skip_if_not_installed("DemoKin", "1.2.0")
  L <- suppressMessages(kin2sex_lineage(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs],
                                        nf = pak_nf[, yrs], nm = pak_nm[, yrs], output_period = c(1995, 2000), summary_kin = FALSE))
  D <- suppressMessages(DemoKin::kin2sex(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs],
                                         nf = pak_nf[, yrs], nm = pak_nm[, yrs], time_invariant = FALSE,
                                         output_period = c(1995, 2000), summary_kin = FALSE))
  same_as(agg_lineage(L), D, c("year", "cohort", "age_focal", "sex_kin", "kin", "age_kin"))
  Lc <- suppressMessages(kin2sex_lineage(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs],
                                         output_cohort = 1992, birth_female = c(0.48, 0.49), summary_kin = FALSE))
  Dc <- suppressMessages(DemoKin::kin2sex(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs],
                                          time_invariant = FALSE, output_cohort = 1992, birth_female = c(0.48, 0.49), summary_kin = FALSE))
  same_as(agg_lineage(Lc), Dc, c("year", "cohort", "age_focal", "sex_kin", "kin", "age_kin"))
})

test_that("male Focal: all types except those derived from older siblings equal DemoKin", {
  skip_if_not_installed("DemoKin", "1.2.0")
  L <- suppressMessages(kin2sex_lineage(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs], sex_focal = "m",
                                        nf = pak_nf[, yrs], nm = pak_nm[, yrs], output_period = 2000, summary_kin = FALSE))
  D <- suppressMessages(DemoKin::kin2sex(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs], sex_focal = "m",
                                         nf = pak_nf[, yrs], nm = pak_nm[, yrs], time_invariant = FALSE,
                                         output_period = 2000, summary_kin = FALSE))
  keys <- c("year", "cohort", "age_focal", "sex_kin", "kin", "age_kin")
  m <- merge(agg_lineage(L), data.table::as.data.table(D), by = keys, suffixes = c("_a", "_b"))
  d <- m[, list(maxdiff = max(abs(living_a - living_b))), by = kin]
  expect_lt(max(d$maxdiff[!d$kin %in% c("os", "nos", "oa", "coa")]), 1e-10)
  expect_gt(max(d$maxdiff[d$kin %in% c("os", "nos", "oa", "coa")]), 1e-6)
  # siblings of a male Focal are the children of a woman: same as for a female Focal
  Lf <- suppressMessages(kin2sex_lineage(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs], sex_focal = "f",
                                         nf = pak_nf[, yrs], nm = pak_nm[, yrs], output_period = 2000, summary_kin = FALSE))
  sib <- c("os", "ys", "nos-m", "nos-p", "oa-m", "oa-p", "coa-mm", "coa-mp", "coa-pm", "coa-pp")
  same_as(L[L$kin %in% sib, ], Lf[Lf$kin %in% sib, ], keys)
})

test_that("output_kin expands lineage codes, DemoKin codes, prefixes and groups", {
  e <- DemoKinLineage:::expand_lineage_kin(c("gm", "ggm-m", "c-m", "c", "coa-mm", "s", "a-p", "nos", "a-m"))
  expect_setequal(e$kin[e$label == "gm"], c("gm-m", "gm-p"))
  expect_setequal(e$kin[e$label == "ggm-m"], c("ggm-mm", "ggm-mp"))
  expect_setequal(e$kin[e$label == "c-m"], c("coa-mm", "coa-mp", "cya-mm", "cya-mp"))
  expect_length(e$kin[e$label == "c"], 8)
  expect_identical(e$kin[e$label == "coa-mm"], "coa-mm")
  expect_setequal(e$kin[e$label == "s"], c("os", "ys"))
  expect_setequal(e$kin[e$label == "a-p"], c("oa-p", "ya-p"))
  expect_setequal(e$kin[e$label == "a-m"], c("oa-m", "ya-m"))
  expect_setequal(e$kin[e$label == "nos"], c("nos-m", "nos-p"))
  expect_error(DemoKinLineage:::expand_lineage_kin("xyz"), "Unknown kin code")
  expect_error(DemoKinLineage:::expand_lineage_kin("ms"), "Unknown kin code")
  k <- suppressMessages(kin2sex_lineage(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs],
                                        output_period = 2000, output_kin = c("gm", "gm-m", "gm-p"), output_age_focal = c(0, 30)))
  s <- k$kin_summary
  expect_setequal(unique(s$kin), c("gm", "gm-m", "gm-p"))
  tot <- tapply(s$count_living, list(s$kin, s$age_focal, s$sex_kin), sum)
  expect_equal(tot["gm", , ], tot["gm-m", , ] + tot["gm-p", , ], tolerance = 1e-12)
})

test_that("output conventions follow DemoKin: columns, last year, deaths, time-invariant", {
  k <- suppressMessages(kin2sex_lineage(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs], output_kin = "m", summary_kin = FALSE))
  expect_named(k, c("year", "cohort", "age_focal", "sex_kin", "kin", "age_kin", "living", "dead"))
  expect_equal(max(k$year), 2000)
  k2 <- suppressMessages(kin2sex_lineage(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs], output_kin = "m",
                                         output_year_last = TRUE, summary_kin = FALSE))
  expect_equal(max(k2$year), 2001)
  expect_true(all(is.na(k2$dead[k2$year == 2001])))
  ti <- suppressMessages(kin2sex_lineage(pak_pf[, "2000"], pak_pm[, "2000"], pak_ff[, "2000"], pak_fm[, "2000"],
                                         time_invariant = TRUE, output_kin = c("gm-m", "gm-p")))
  expect_true(all(is.na(ti$kin_full$year)))
  expect_named(ti, c("kin_full", "kin_summary"))
  expect_true(all(is.na(ti$kin_full$dead[ti$kin_full$age_focal == 100])))
  expect_error(suppressMessages(kin2sex_lineage(pak_pf[, "2000"], pak_pm[, "2000"], pak_ff[, "2000"], pak_fm[, "2000"])), "matrices")
})

test_that("rename_kin() labels lineage and aggregated codes", {
  df <- data.frame(kin = c("gm-m", "gm-p", "gm", "c-m", "zzz"), sex_kin = c("f", "m", "f", "m", "f"))
  expect_equal(rename_kin(df, "2sex")$kin_label, c("Maternal grandparents", "Paternal grandparents", "Grandparents", "Maternal cousins", NA))
  expect_equal(rename_kin(df, "auto")$kin_label[1:2], c("Maternal grandmother", "Paternal grandfather"))
  expect_error(rename_kin(data.frame(x = 1)), "column named kin")
})

test_that("output_kin_anthro expands kinship paths", {
  ex <- function(...) DemoKinLineage:::expand_lineage_kin(output_kin_anthro = c(...))
  e <- ex("MP", "FeBC", "FG", "PP", "MM", "FBD", "G", "eZ", "C", "M")
  expect_identical(e$kin[e$label == "MP"], "gm-m")
  expect_identical(e$kin[e$label == "FeBC"], "coa-pp")
  expect_setequal(e$kin[e$label == "FG"], c("oa-p", "ya-p"))
  expect_setequal(e$kin[e$label == "PP"], c("gm-m", "gm-p"))
  expect_identical(e$kin[e$label == "MM"], "gm-m")
  expect_setequal(e$kin[e$label == "FBD"], c("coa-pp", "cya-pp"))
  expect_setequal(e$kin[e$label == "G"], c("os", "ys"))
  expect_identical(e$kin[e$label == "eZ"], "os")
  expect_identical(e$kin[e$label == "C"], "d")
  expect_identical(e$kin[e$label == "M"], "m")
  sex <- c(tapply(e$sex, e$label, unique))
  expect_equal(unname(sex[c("MM", "FBD", "eZ", "M")]), c("f", "f", "f", "f"))
  expect_true(all(is.na(sex[c("MP", "FeBC", "FG", "PP", "G", "C")])))
  # every path in the codes table selects the same lineage types as its code
  codes <- demokin_lineage_codes
  for (i in seq_len(nrow(codes))) {
    expect_setequal(ex(codes$anthro[i])$kin, DemoKinLineage:::expand_lineage_kin(codes$kin[i])$kin)
  }
  for (bad in c("MX", "eM", "MeP", "Mp", "GM", "MPPPP", "eyG", "gm-m"))
    expect_error(ex(bad), "Unknown kinship path")
  # output_kin is unchanged: case-insensitive DemoKin-style codes, paths rejected with a hint
  expect_setequal(DemoKinLineage:::expand_lineage_kin("GM")$kin, c("gm-m", "gm-p"))
  expect_error(DemoKinLineage:::expand_lineage_kin("MBC"), "output_kin_anthro")
  expect_error(DemoKinLineage:::expand_lineage_kin("gm", "MM"), "not both")
  expect_error(ex("gm-m"), "go in output_kin")
  for (bad in c("gm-", "-m", "gm--m", "gm-mp", "c-mm-p", "os-m", "mp"))
    expect_error(DemoKinLineage:::expand_lineage_kin(bad), "Unknown kin code")
  expect_identical(DemoKinLineage:::expand_lineage_kin("gm-m\u00a0")$kin, "gm-m")
  expect_identical(ex(" MP ")$kin, "gm-m")
  for (empty in list(NA, NA_character_, character(0), "", c("gm", NA)))
    expect_error(DemoKinLineage:::expand_lineage_kin(empty), "missing or empty")
  expect_error(ex(NA), "missing or empty")
  expect_error(DemoKinLineage:::expand_lineage_kin(1:3), "character vector")
  expect_error(ex(list("MP")), "character vector")
  expect_identical(ex(factor("MP"))$kin, "gm-m")
})

test_that("paths give the same numbers as codes and filter the sex of the kin", {
  k <- suppressMessages(kin2sex_lineage(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs],
                                        output_period = 2000, output_age_focal = c(0, 30),
                                        output_kin = c("gm-m", "c-p")))
  ka <- suppressMessages(kin2sex_lineage(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs],
                                         output_period = 2000, output_age_focal = c(0, 30),
                                         output_kin_anthro = c("MP", "MM", "MF", "FGC", "FBD")))
  s <- data.table::rbindlist(list(k$kin_summary, ka$kin_summary))
  key <- function(lab) s[kin == lab][order(age_focal, sex_kin)]
  expect_equal(key("MP")$count_living, key("gm-m")$count_living, tolerance = 1e-12)
  expect_equal(key("FGC")$count_living, key("c-p")$count_living, tolerance = 1e-12)
  expect_identical(unique(key("MM")$sex_kin), "f")
  expect_identical(unique(key("MF")$sex_kin), "m")
  expect_identical(unique(key("FBD")$sex_kin), "f")
  expect_equal(key("MM")$count_living, key("gm-m")[sex_kin == "f"]$count_living, tolerance = 1e-12)
})

test_that("kin2sex_lineage() refuses output_kin and output_kin_anthro together", {
  expect_error(kin2sex_lineage(pak_pf[, "2000"], pak_pm[, "2000"], pak_ff[, "2000"], pak_fm[, "2000"],
                               time_invariant = TRUE, output_kin = "gm", output_kin_anthro = "MM"),
               "not both")
})

test_that("rename_kin() labels kinship paths", {
  df <- data.frame(kin = c("MP", "MM", "FBD", "PGC", "m", "M", "MX"), sex_kin = "m")
  expect_equal(rename_kin(df, "2sex")$kin_label,
               c("Maternal grandparents", "Maternal grandmother", "Father's brothers' daughters",
                 "Cousins", "Parents", "Mother", NA))
  expect_equal(rename_kin(df, "auto")$kin_label[1], "Maternal grandfather")
})

test_that("count_cum_dead follows Focal's cohort whatever the output", {
  run <- function(...) suppressMessages(kin2sex_lineage(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs],
                                                        nf = pak_nf[, yrs], nm = pak_nm[, yrs], ...)$kin_summary)
  pick <- function(s, age) {
    s <- data.table::as.data.table(s)[age_focal == age]
    data.table::setorder(s, kin, sex_kin)
    s[, list(kin, sex_kin, count_dead, count_cum_dead, mean_age_lost)]
  }
  for (req in list(list(output_kin = c("gm-m", "a")), list(output_kin_anthro = c("MM", "FBC")))) {
    co <- do.call(run, c(list(output_cohort = 1992), req))
    # cohort output for all ages: the running sum over Focal ages
    cs <- data.table::as.data.table(co)[order(kin, sex_kin, age_focal)]
    expect_equal(cs$count_cum_dead, cs[, cumsum(count_dead), by = c("kin", "sex_kin")]$V1, tolerance = 1e-12)
    ref <- pick(co, 7)
    expect_equal(pick(do.call(run, c(list(output_period = 1999), req)), 7), ref, tolerance = 1e-12)
    expect_equal(pick(do.call(run, c(list(output_period = 1999, output_age_focal = 5:8), req)), 7), ref, tolerance = 1e-12)
    expect_equal(pick(do.call(run, c(list(output_cohort = 1992, output_age_focal = 7), req)), 7), ref, tolerance = 1e-12)
    expect_equal(pick(subset(do.call(run, req), year == 1999), 7), ref, tolerance = 1e-12)
  }
  # Focals born before the first year of the rates
  p <- run(output_period = 1995, output_kin = "gm-m")
  expect_true(all(is.na(p$count_cum_dead[p$age_focal > 5])))
  expect_false(anyNA(p$count_cum_dead[p$age_focal <= 5]))
  expect_message(kin2sex_lineage(pak_pf[, yrs], pak_pm[, yrs], pak_ff[, yrs], pak_fm[, yrs],
                                 output_period = 1995, output_kin = "m"), "born before 1990")
})

test_that("stable model: count_cum_dead does not depend on output_age_focal", {
  s <- function(...) kin2sex_lineage(pak_pf[, "2000"], pak_pm[, "2000"], pak_ff[, "2000"], pak_fm[, "2000"],
                                     time_invariant = TRUE, output_kin = c("gm-m", "a"), ...)$kin_summary
  all <- s()
  sub <- s(output_age_focal = c(20, 40))
  expect_equal(sub, all[all$age_focal %in% c(20, 40), ], ignore_attr = TRUE)
})
