#' Estimate kin counts by lineage in a two-sex framework
#'
#' @description Two-sex matrix kinship model (Caswell, 2022) in which every
#'   kin type is split by the sex of each intermediate relative between Focal
#'   and the kin: maternal and paternal grandparents, the mother's and the
#'   father's older and younger siblings, cousins through each of them, and so
#'   on. The function has the arguments and the output of
#'   `DemoKin::kin2sex()`; the only difference for the user is that the `kin`
#'   column holds the 32 lineage codes of [demokin_lineage_codes] instead of
#'   the 14 DemoKin codes. The sex of the kin themselves is given by
#'   `sex_kin`, as in DemoKin.
#'
#'   Lineage codes are the DemoKin code followed by a hyphen and one letter
#'   per intermediate relative, read from Focal outwards: `m` when the link
#'   passes through a female relative, `p` when it passes through a male
#'   relative. Types with no intermediate relative keep the plain DemoKin code
#'   (`d`, `m`, `os`, `ys`).
#'   For example `gm-p` are the paternal grandparents (`gm-p` with
#'   `sex_kin = "m"`, the paternal grandfather), `ya-m` are the mother's younger
#'   siblings (`sex_kin = "f"`, her younger sisters: the maternal younger
#'   aunts) and `coa-mp` are the children of the mother's older brothers.
#'   See [demokin_lineage_codes] for the full list.
#'
#'   The model is time-varying by default (`time_invariant = FALSE`): rates are
#'   matrices with years in columns and the population is assumed stable before
#'   the first year. With `time_invariant = TRUE` the stable model (the boundary
#'   condition of the time-varying one) is returned for the rates of a single
#'   year.
#' @details Every DemoKin two-sex kin count is the sum of its lineage
#'   components, e.g. `gm = gm-m + gm-p` and `coa = coa-mm + coa-mp + coa-pm + coa-pp`.
#'   `output_kin` accepts lineage codes, DemoKin codes (summed over their
#'   components and returned under the DemoKin label), partial lineage codes
#'   (`"ggm-m"` = great-grandparents through the mother, `"c-m"` = all maternal
#'   cousins: every type of the base whose lineage letters start with the
#'   requested ones) and DemoKin's grouped aliases `"s"`, `"n"`, `"a"`, `"c"`,
#'   also with lineage letters (`"a-p"` = the father's siblings).
#'
#'   **Kinship paths.** `output_kin_anthro` takes kin types written as the
#'   paths used by anthropologists, read from Focal outwards: `M` mother, `F`
#'   father, `D` daughter, `S` son, `Z` sister, `B` brother, `P` parent, `C`
#'   child, `G` sibling, with `e` or `y` before a sibling for older or younger.
#'   `"MP"` gives the same kin as `"gm-m"` and `"FeBC"` the same as `"coa-pp"`.
#'   `P`, `C` and `G` leave the sex open and a missing `e`/`y` the birth order,
#'   so `"FG"` returns the father's older and younger siblings together and
#'   `"PP"` all grandparents. A sex-specific last letter keeps only kin of that
#'   sex: `"MM"` is the mother's mother and `"FBD"` the daughters of the
#'   father's brothers. The column `anthro` of [demokin_lineage_codes] lists
#'   the path of every code. Give either `output_kin` or `output_kin_anthro`,
#'   not both.
#'
#'   **Siblings.** All siblings are the children of Focal's mother, for a
#'   Focal of either sex (younger siblings are recruited through the mother's
#'   fertility, as in DemoKin; older siblings are the children a woman had
#'   before Focal's birth). DemoKin initialises older siblings of a male Focal
#'   from the children of a man, computed with male fertility, which is
#'   inconsistent with its younger siblings and with the aunts/uncles and
#'   cousins derived from them. For a female Focal the two packages agree; for
#'   a male Focal `os`, `nos`, `oa` and `coa` (and their lineage parts) differ.
#' @param pf,pm numeric. Female and male survival probabilities: matrices with
#'   ages in rows and years in columns (column names = years), or vectors for
#'   `time_invariant = TRUE`.
#' @param ff,fm numeric. Female and male age-specific fertility rates (births of
#'   both sexes per person), same layout as `pf`.
#' @param time_invariant logical. `FALSE` (default) for the time-varying model;
#'   `TRUE` for the stable model (if matrices are given, their first year is
#'   used, with a message).
#' @param sex_focal character. `"f"` for a female Focal (default), `"m"` for a
#'   male Focal.
#' @param birth_female numeric. Proportion of births that are female; a single
#'   value or one value per year.
#' @param pif,pim numeric. Age distributions of mothers and fathers at birth
#'   (vectors, or matrices with years in columns). Optional.
#' @param nf,nm numeric. Female and male population by age and year (counts or
#'   proportions), used to compute `pif`/`pim` in the time-varying model.
#'   Optional.
#' @param output_cohort integer. Birth cohorts to return (time-varying model).
#' @param output_period integer. Calendar years to return (time-varying model).
#' @param output_kin character. Kin types to return, as lineage codes or
#'   DemoKin codes. If both `output_kin` and `output_kin_anthro` are `NULL`
#'   (default), all 32 lineage types are returned. See Details.
#' @param output_kin_anthro character. Kin types to return, as kinship paths
#'   (`"MP"`, `"FeBC"`, `"MM"`), instead of `output_kin`. Default `NULL`. See
#'   Details.
#' @param output_age_focal integer. Focal ages to keep in the output.
#' @param output_year_last logical. Keep the year after the last input year
#'   (living kin only; its deaths are unknown). Default `FALSE`, as in DemoKin.
#' @param summary_kin logical. Return `kin_summary` together with `kin_full`.
#'   Default `TRUE`.
#' @return A list with:
#' \describe{
#'  \item{kin_full}{a data frame with `year`, `cohort`, `age_focal`, `sex_kin`,
#'   `kin`, `age_kin`, `living` (expected number of kin alive at the start of
#'   the year, or at Focal's exact age in the stable model) and `dead` (expected
#'   number dying during the following year).}
#'  \item{kin_summary}{indicators by `age_focal`, `kin`, `sex_kin` and
#'   `year`/`cohort`: `count_living`, `mean_age`, `sd_age`, `count_dead`,
#'   `count_cum_dead`, `mean_age_lost`, as in DemoKin. `count_dead` is the
#'   number of kin dying during the year. `count_cum_dead` is the number of kin
#'   deaths experienced by Focal from birth to the end of that year, and
#'   `mean_age_lost` the mean age of Focal at those deaths; both follow Focal's
#'   own cohort, also for period output and when `output_age_focal` selects
#'   some ages. Kin deaths before the start of the year are
#'   `count_cum_dead - count_dead`. In the time-varying model both are `NA`
#'   for Focals born before the first year of the rates.}
#' }
#' With `summary_kin = FALSE`, only `kin_full`.
#' @references
#' Caswell, H. (2022). The formal demography of kinship IV: Two-sex models and
#' their approximations. Demographic Research, 47, 359-396.
#'
#' Caswell, H. and Song, X. (2021). The formal demography of kinship III:
#' Kinship dynamics with time-varying demographic rates. Demographic Research,
#' 45, 517-546.
#' @seealso [rename_kin()], [demokin_lineage_codes], [kin_time_variant_2sex_lineage()]
#' @examples
#' # Maternal and paternal grandparents of women in Pakistan, 2000
#' # (time-varying model, rates of 1950-2023)
#' k <- kin2sex_lineage(pak_pf, pak_pm, pak_ff, pak_fm,
#'                      nf = pak_nf, nm = pak_nm,
#'                      output_period = 2000, output_kin = c("gm-m", "gm-p"))
#' head(k$kin_summary)
#' # Kinship paths, with the sex of the kin in the code (mother's mother,
#' # mother's father, father's mother, father's father), stable model for 2000
#' kp <- kin2sex_lineage(pak_pf[, "2000"], pak_pm[, "2000"], pak_ff[, "2000"], pak_fm[, "2000"],
#'                       time_invariant = TRUE, output_kin_anthro = c("MM", "MF", "FM", "FF"))
#' head(kp$kin_summary)
#' # All 32 lineage kin types for the 1980 birth cohort
#' \donttest{
#' k80 <- kin2sex_lineage(pak_pf, pak_pm, pak_ff, pak_fm,
#'                        nf = pak_nf, nm = pak_nm, output_cohort = 1980)
#' subset(k80$kin_summary, age_focal == 20)
#' }
#' @export
kin2sex_lineage <- function(pf = NULL, pm = NULL, ff = NULL, fm = NULL,
                            time_invariant = FALSE,
                            sex_focal = "f",
                            birth_female = 1 / 2.04,
                            pif = NULL, pim = NULL,
                            nf = NULL, nm = NULL,
                            output_cohort = NULL, output_period = NULL, output_kin = NULL,
                            output_age_focal = NULL, output_year_last = FALSE,
                            summary_kin = TRUE, output_kin_anthro = NULL) {
  year <- cohort <- age_focal <- sex_kin <- kin <- age_kin <- living <- dead <- NULL
  if (is.null(pf) || is.null(pm) || is.null(ff) || is.null(fm)) stop("pf, pm, ff and fm are required.")
  sex_focal <- match.arg(sex_focal, c("f", "m"))
  map <- expand_lineage_kin(output_kin, output_kin_anthro)
  kin_needed <- unique(map$kin)
  cum <- NULL

  if (time_invariant) {
    if (is.matrix(pf)) {
      y1 <- colnames(pf)[1]
      message("time_invariant = TRUE, but pf is not a vector. Assuming stable population with ", y1, ".")
      pf <- pf[, 1]; pm <- pm[, 1]; ff <- ff[, 1]; fm <- fm[, 1]
      if (is.matrix(pif)) pif <- pif[, 1]
      if (is.matrix(pim)) pim <- pim[, 1]
      if (is.matrix(nf) && is.null(pif)) pif <- nf[, 1] * ff / sum(nf[, 1] * ff)
      if (is.matrix(nm) && is.null(pim)) pim <- nm[, 1] * fm / sum(nm[, 1] * fm)
    }
    kin_full <- kin_time_invariant_2sex_lineage(pf, pm, ff, fm, sex_focal = sex_focal,
                                                birth_female = birth_female[1], pif = pif, pim = pim,
                                                output_kin = kin_needed)
    kin_full <- data.table::as.data.table(kin_full)
    kin_full[, `:=`(year = NA_integer_, cohort = NA_integer_)]
  } else {
    if (!is.matrix(pf))
      stop("The time-varying model needs matrices with years in columns; use time_invariant = TRUE for vectors.")
    years_data <- as.integer(colnames(pf))
    kin_full <- kin_time_variant_2sex_lineage(pf, pm, ff, fm, sex_focal = sex_focal,
                                              birth_female = birth_female, pif = pif, pim = pim,
                                              nf = nf, nm = nm,
                                              output_cohort = output_cohort, output_period = output_period,
                                              output_kin = kin_needed)
    # kin deaths before each year along Focal's cohort, for count_cum_dead
    cum <- attr(kin_full, "cum_dead")
    data.table::setattr(kin_full, "cum_dead", NULL)
    if (!output_year_last) kin_full <- kin_full[year <= max(years_data)]
    message("Assuming stable population before ", min(years_data), ".")
  }

  # sum lineage components under the requested labels; paths such as "MM" also fix the sex of the kin
  if (!identical(map$label, map$kin) || any(!is.na(map$sex))) {
    kin_full <- regroup_lineage(kin_full, map)
    if (!time_invariant && !is.null(cum))
      cum <- regroup_lineage(cum, map, keys = c("year", "age_focal", "sex_kin", "kin"),
                             vals = c("cum_dead", "cum_dead_age"))
  }
  data.table::setcolorder(kin_full, c("year", "cohort", "age_focal", "sex_kin", "kin", "age_kin", "living", "dead"))
  kin_all_ages <- kin_full
  if (!is.null(output_age_focal)) kin_full <- kin_full[age_focal %in% output_age_focal]
  data.table::setorder(kin_full, year, kin, sex_kin, age_kin, age_focal, na.last = TRUE)

  if (!summary_kin) return(as.data.frame(kin_full))
  group_vars <- if (!is.null(output_cohort)) "cohort" else if (!is.null(output_period)) "year" else c("year", "cohort")
  if (time_invariant) {
    # stable model: Focal ages form one life course; sum over all ages, then select
    kin_summary <- kin_summary_lineage(kin_all_ages, c("year", "cohort"))
    if (!is.null(output_age_focal)) kin_summary <- kin_summary[kin_summary$age_focal %in% output_age_focal, ]
  } else {
    if (is.null(cum)) {
      message("count_cum_dead and mean_age_lost need yearly steps; returned as NA.")
      cum <- data.table::data.table(year = integer(0), age_focal = integer(0), sex_kin = character(0),
                                    kin = character(0), cum_dead = numeric(0), cum_dead_age = numeric(0))
    }
    kin_summary <- kin_summary_lineage(kin_full, group_vars, cum)
    if (anyNA(kin_summary$count_cum_dead[!is.na(kin_summary$count_dead)]))
      message("count_cum_dead and mean_age_lost are NA for Focals born before ", min(years_data),
              ": their kin deaths before that year are not projected.")
  }
  list(kin_full = as.data.frame(kin_full), kin_summary = kin_summary)
}
