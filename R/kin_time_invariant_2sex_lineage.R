#' Kin counts by lineage in a time-invariant two-sex framework
#'
#' @description Stable-population version of the lineage kinship model: the
#'   two-sex matrix model of Caswell (2022), as implemented in
#'   `DemoKin::kin_time_invariant_2sex()`, with every kin type split by the
#'   sex of each intermediate relative between Focal and the kin (32 lineage
#'   kin types, see [demokin_lineage_codes]). It is the boundary condition of
#'   the time-varying model ([kin_time_variant_2sex_lineage()]) and can be
#'   used on its own through [kin2sex_lineage()] with `time_invariant = TRUE`.
#' @details The kin matrices are built in the same order as in DemoKin: Focal's
#'   descendants, parents and younger siblings first, then the types whose
#'   initial condition averages those matrices over the age of the linking
#'   parent (`pif` for a mother, `pim` for a father). Recruitment of new kin
#'   born to a kin type is split between its female and male members. Siblings
#'   (and hence nieces/nephews, the parents' siblings and cousins) are the
#'   children of Focal's mother for a Focal of either sex; see
#'   [kin2sex_lineage()] for how this differs from DemoKin for a male Focal.
#' @param pf,pm numeric. Vectors of female and male survival probabilities by
#'   age (same length).
#' @param ff,fm numeric. Vectors of female and male age-specific fertility rates
#'   (births of both sexes per person).
#' @param sex_focal character. `"f"` for a female Focal, `"m"` for a male Focal.
#' @param birth_female numeric. Proportion of births that are female.
#' @param pif,pim numeric. Age distributions of mothers and fathers at Focal's
#'   birth (sum to 1). Both are computed from the stable population when either
#'   is `NULL`.
#' @param output_kin character. Lineage kin codes to return (`NULL` = all 32).
#'   Only exact lineage codes are accepted here; [kin2sex_lineage()] also
#'   accepts DemoKin codes and partial lineage codes.
#' @param list_output logical. Return the list of kin matrices (`4A x A`, Focal's
#'   age in columns) instead of a data frame. Default `FALSE`.
#' @return A data frame with columns `age_focal`, `sex_kin`, `kin`, `age_kin`,
#'   `living` and `dead` (deaths during the following age interval, `NA` at the
#'   last age), or a named list of matrices if `list_output = TRUE`.
#' @references Caswell, H. (2022). The formal demography of kinship IV: Two-sex
#'   models and their approximations. Demographic Research, 47, 359-396.
#' @examples
#' k <- kin_time_invariant_2sex_lineage(pak_pf[, "2000"], pak_pm[, "2000"],
#'                                      pak_ff[, "2000"], pak_fm[, "2000"],
#'                                      output_kin = c("gm-m", "gm-p"))
#' head(k)
#' @export
kin_time_invariant_2sex_lineage <- function(pf, pm, ff, fm,
                                            sex_focal = "f",
                                            birth_female = 1 / 2.04,
                                            pif = NULL, pim = NULL,
                                            output_kin = NULL,
                                            list_output = FALSE) {
  sex_focal <- match.arg(sex_focal, c("f", "m"))
  r <- lineage_rates(pf, pm, ff, fm, birth_female)
  A <- r$A
  age <- 0:(A - 1)
  if (is.null(pif) || is.null(pim)) {
    st <- stable_pi_2sex(r)
    pif <- st$pif
    pim <- st$pim
  }
  kin <- kin_stable_lineage(r, sex_focal, pif, pim)
  if (!is.null(output_kin)) kin <- kin[internal_kin_names(output_kin)]
  if (list_output) return(stats::setNames(kin, to_public_code(names(kin))))
  dead_list <- lapply(kin, function(x) cbind(x[, -1, drop = FALSE], NA_real_))
  out <- kin_mats_to_df(kin, dead_list, age, age, year = NA_integer_)
  out[, c("year", "cohort") := NULL]
  data.table::setcolorder(out, c("age_focal", "sex_kin", "kin", "age_kin", "living", "dead"))
  as.data.frame(out)
}

# The stable model proper: returns the list of the 32 lineage kin matrices
# plus, for a male Focal, the auxiliary descendants of a female person (`d_f`,
# `mgd_f`, `pgd_f`) that initialise siblings and nieces/nephews.
kin_stable_lineage <- function(r, sex_focal, pif, pim) {
  A <- r$A
  Z <- function() matrix(0, 4 * A, A)
  nm <- c(lineage_kin_names, if (sex_focal == "m") c("d_f", "mgd_f", "pgd_f"))
  K <- stats::setNames(lapply(nm, function(i) Z()), nm)
  om <- A - 1

  # 1. descendants, parents, younger siblings and their children
  Fphi <- F_focal(r, sex_focal, om)                       # Focal's own births at ages 0..om-1
  Fphi_f <- if (sex_focal == "m") F_focal(r, "f", om) else Fphi
  K$m[1:(2 * A), 1] <- c(pif, pim)
  for (i in 1:om) {
    K$d[, i + 1] <- U_times(r, K$d[, i]) + Fphi[, i]
    K$mgd[, i + 1] <- U_times(r, K$mgd[, i]) + F_times(r, K$d[, i], "f")
    K$pgd[, i + 1] <- U_times(r, K$pgd[, i]) + F_times(r, K$d[, i], "m")
    K$mmggd[, i + 1] <- U_times(r, K$mmggd[, i]) + F_times(r, K$mgd[, i], "f")
    K$mpggd[, i + 1] <- U_times(r, K$mpggd[, i]) + F_times(r, K$mgd[, i], "m")
    K$pmggd[, i + 1] <- U_times(r, K$pmggd[, i]) + F_times(r, K$pgd[, i], "f")
    K$ppggd[, i + 1] <- U_times(r, K$ppggd[, i]) + F_times(r, K$pgd[, i], "m")
    K$m[, i + 1] <- U_times(r, K$m[, i])
    K$ys[, i + 1] <- U_times(r, K$ys[, i]) + F_times(r, K$m[, i], "f")
    K$mnys[, i + 1] <- U_times(r, K$mnys[, i]) + F_times(r, K$ys[, i], "f")
    K$pnys[, i + 1] <- U_times(r, K$pnys[, i]) + F_times(r, K$ys[, i], "m")
    if (sex_focal == "m") {
      K$d_f[, i + 1] <- U_times(r, K$d_f[, i]) + Fphi_f[, i]
      K$mgd_f[, i + 1] <- U_times(r, K$mgd_f[, i]) + F_times(r, K$d_f[, i], "f")
      K$pgd_f[, i + 1] <- U_times(r, K$pgd_f[, i]) + F_times(r, K$d_f[, i], "m")
    }
  }
  d_f <- if (sex_focal == "m") K$d_f else K$d
  mgd_f <- if (sex_focal == "m") K$mgd_f else K$mgd
  pgd_f <- if (sex_focal == "m") K$pgd_f else K$pgd

  # 2. grandparents and great-grandparents
  K$mgm[, 1] <- init_kin(K$m, pif, A)
  K$pgm[, 1] <- init_kin(K$m, pim, A)
  for (i in 1:om) {
    K$mgm[, i + 1] <- U_times(r, K$mgm[, i])
    K$pgm[, i + 1] <- U_times(r, K$pgm[, i])
  }
  K$mmggm[, 1] <- init_kin(K$mgm, pif, A)
  K$mpggm[, 1] <- init_kin(K$pgm, pif, A)
  K$pmggm[, 1] <- init_kin(K$mgm, pim, A)
  K$ppggm[, 1] <- init_kin(K$pgm, pim, A)
  for (i in 1:om) for (k in c("mmggm", "mpggm", "pmggm", "ppggm")) K[[k]][, i + 1] <- U_times(r, K[[k]][, i])

  # 3. older siblings and nieces/nephews via older siblings (children of Focal's mother born before Focal)
  K$os[, 1] <- init_kin(d_f, pif, A)
  K$mnos[, 1] <- init_kin(mgd_f, pif, A)
  K$pnos[, 1] <- init_kin(pgd_f, pif, A)
  for (i in 1:om) {
    K$os[, i + 1] <- U_times(r, K$os[, i])
    K$mnos[, i + 1] <- U_times(r, K$mnos[, i]) + F_times(r, K$os[, i], "f")
    K$pnos[, i + 1] <- U_times(r, K$pnos[, i]) + F_times(r, K$os[, i], "m")
  }

  # 4. parents' siblings
  K$moa[, 1] <- init_kin(K$os, pif, A)
  K$poa[, 1] <- init_kin(K$os, pim, A)
  K$mya[, 1] <- init_kin(K$ys, pif, A)
  K$pya[, 1] <- init_kin(K$ys, pim, A)
  for (i in 1:om) {
    K$moa[, i + 1] <- U_times(r, K$moa[, i])
    K$poa[, i + 1] <- U_times(r, K$poa[, i])
    K$mya[, i + 1] <- U_times(r, K$mya[, i]) + F_times(r, K$mgm[, i], "f")
    K$pya[, i + 1] <- U_times(r, K$pya[, i]) + F_times(r, K$pgm[, i], "f")
  }

  # 5. cousins
  K$mmcoa[, 1] <- init_kin(K$mnos, pif, A)
  K$mpcoa[, 1] <- init_kin(K$pnos, pif, A)
  K$pmcoa[, 1] <- init_kin(K$mnos, pim, A)
  K$ppcoa[, 1] <- init_kin(K$pnos, pim, A)
  K$mmcya[, 1] <- init_kin(K$mnys, pif, A)
  K$mpcya[, 1] <- init_kin(K$pnys, pif, A)
  K$pmcya[, 1] <- init_kin(K$mnys, pim, A)
  K$ppcya[, 1] <- init_kin(K$pnys, pim, A)
  for (i in 1:om) {
    K$mmcoa[, i + 1] <- U_times(r, K$mmcoa[, i]) + F_times(r, K$moa[, i], "f")
    K$mpcoa[, i + 1] <- U_times(r, K$mpcoa[, i]) + F_times(r, K$moa[, i], "m")
    K$pmcoa[, i + 1] <- U_times(r, K$pmcoa[, i]) + F_times(r, K$poa[, i], "f")
    K$ppcoa[, i + 1] <- U_times(r, K$ppcoa[, i]) + F_times(r, K$poa[, i], "m")
    K$mmcya[, i + 1] <- U_times(r, K$mmcya[, i]) + F_times(r, K$mya[, i], "f")
    K$mpcya[, i + 1] <- U_times(r, K$mpcya[, i]) + F_times(r, K$mya[, i], "m")
    K$pmcya[, i + 1] <- U_times(r, K$pmcya[, i]) + F_times(r, K$pya[, i], "f")
    K$ppcya[, i + 1] <- U_times(r, K$ppcya[, i]) + F_times(r, K$pya[, i], "m")
  }
  K
}
