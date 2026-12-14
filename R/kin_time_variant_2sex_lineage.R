#' Kin counts by lineage in a time-varying two-sex framework
#'
#' @description Time-varying version of the lineage kinship model: Caswell's
#'   (2022) two-sex model projected with yearly rates (Caswell and Song, 2021),
#'   as implemented in `DemoKin::kin_time_variant_2sex()`, with every kin type
#'   split by the sex of each intermediate relative (32 lineage kin types, see
#'   [demokin_lineage_codes]). The population is assumed stable before the
#'   first year of the input.
#' @param pf,pm numeric. Matrices of female and male survival probabilities,
#'   ages in rows and years in columns; column names are the years (equally
#'   spaced).
#' @param ff,fm numeric. Matrices of female and male age-specific fertility
#'   rates, same layout.
#' @param sex_focal character. `"f"` for a female Focal, `"m"` for a male Focal.
#' @param birth_female numeric. Proportion of births that are female: a single
#'   value or a vector with one value per year (a shorter vector is completed
#'   with its last value).
#' @param pif,pim numeric. Matrices (ages x years) with the age distributions
#'   of mothers and fathers at birth. Computed from `nf`/`nm` when `NULL`, or
#'   projected from the stable population of the first year when those are
#'   `NULL` too.
#' @param nf,nm numeric. Matrices (ages x years) of the female and male
#'   population (counts or proportions), used to weight the fertility rates
#'   into `pif`/`pim`. Optional.
#' @param output_cohort,output_period integer. Birth cohorts or calendar years
#'   to return (one of the two). With neither, all years are returned.
#' @param output_kin character. Lineage kin codes to return (`NULL` = all 32).
#' @param list_output logical. Return, for each output year, the list of kin
#'   matrices (restricted to the selected Focal ages in columns) instead of a
#'   data frame. Default `FALSE`.
#' @return A `data.table` with columns `year`, `cohort`, `age_focal`,
#'   `sex_kin`, `kin`, `age_kin`, `living` (kin alive at the start of the year)
#'   and `dead` (kin dying during the year, `NA` where the following year was
#'   not projected). The year after the last input year is included because
#'   the deaths of the last year are read from it; [kin2sex_lineage()] drops
#'   it unless `output_year_last = TRUE`.
#'   With yearly steps, the attribute `cum_dead` holds, by year, Focal age,
#'   kin and sex of kin, the kin deaths experienced by Focal before the start
#'   of the year along her cohort (`NA` for Focals born before the first
#'   year); [kin2sex_lineage()] uses it for `count_cum_dead`.
#' @references Caswell, H. and Song, X. (2021). The formal demography of
#'   kinship III: Kinship dynamics with time-varying demographic rates.
#'   Demographic Research, 45, 517-546.
#' @examples
#' yrs <- as.character(1990:2000)
#' k <- kin_time_variant_2sex_lineage(pak_pf[, yrs], pak_pm[, yrs],
#'                                    pak_ff[, yrs], pak_fm[, yrs],
#'                                    nf = pak_nf[, yrs], nm = pak_nm[, yrs],
#'                                    output_period = 2000,
#'                                    output_kin = c("gm-m", "gm-p"))
#' head(k)
#' @export
kin_time_variant_2sex_lineage <- function(pf, pm, ff, fm,
                                          sex_focal = "f",
                                          birth_female = 1 / 2.04,
                                          pif = NULL, pim = NULL,
                                          nf = NULL, nm = NULL,
                                          output_cohort = NULL, output_period = NULL,
                                          output_kin = NULL,
                                          list_output = FALSE) {
  sex_focal <- match.arg(sex_focal, c("f", "m"))
  if (!is.matrix(pf) || !is.matrix(pm) || !is.matrix(ff) || !is.matrix(fm))
    stop("pf, pm, ff and fm must be matrices (ages in rows, years in columns) in the time-varying model.")
  if (!all(dim(pf) == dim(pm), dim(pf) == dim(ff), dim(pf) == dim(fm)))
    stop("Dimensions of pf, pm, ff and fm must be the same.")
  years_data <- as.integer(colnames(pf))
  if (anyNA(years_data)) stop("Column names of pf must be the years.")
  if (length(years_data) > 1 && stats::var(diff(years_data)) != 0)
    stop("Years must be equally spaced. Fill the gaps and run again.")
  if (!is.null(output_cohort) && !is.null(output_period))
    stop("Choose output_cohort or output_period, not both.")

  A <- nrow(pf)
  age <- 0:(A - 1)
  n_years <- length(years_data)
  year_step <- if (n_years > 1) diff(years_data)[1] else 1L
  om <- A - 1

  # birth_female by year
  if (length(birth_female) < n_years) {
    if (length(birth_female) > 1) message("Length of birth_female lower than years of risk. Completed with last value...")
    birth_female <- c(birth_female, rep(utils::tail(birth_female, 1), n_years - length(birth_female)))
  }

  # age distributions of parents at birth
  no_pif <- is.null(pif)
  no_pim <- is.null(pim)
  if (no_pif) pif <- if (!is.null(nf)) t(t(nf * ff) / colSums(nf * ff)) else matrix(0, A, n_years)
  if (no_pim) pim <- if (!is.null(nm)) t(t(nm * fm) / colSums(nm * fm)) else matrix(0, A, n_years)
  project_w <- (no_pif && is.null(nf)) || (no_pim && is.null(nm))

  # kin and (year, age) cells to keep
  keep_kin <- to_public_code(if (!is.null(output_kin)) internal_kin_names(output_kin) else lineage_kin_names)
  out_sel <- output_period_cohort_combination(output_cohort, output_period, age = age, years_data = years_data)
  ages_by_year <- lapply(split(out_sel$age, out_sel$year), function(a) sort(unique(a)))
  store <- list()
  # Kin deaths experienced by Focal since birth, before the start of the year,
  # summed over the ages of the kin: one 2 x A matrix per kin type (rows: kin
  # sex f, m; columns: Focal age), with the same sum weighted by Focal's age
  # (for mean_age_lost). Followed along each cohort, whatever the output, so
  # that kin2sex_lineage() can give cumulative deaths for period output and for
  # a subset of Focal ages. NA for Focals born before the first year, whose
  # earlier kin deaths are not projected. Needs one column of Focal age per
  # time step (year_step = 1).
  track_cum <- year_step == 1
  if (track_cum) {
    cum0 <- matrix(NA_real_, 2, A)
    cum0[, 1] <- 0
    cumd <- stats::setNames(rep(list(cum0), length(keep_kin)), keep_kin)
    cuma <- cumd
  }
  update_cum <- function(K) {
    for (k in keep_kin) {
      D <- K[[k]][(2 * A + 1):(4 * A), , drop = FALSE]
      d <- rbind(colSums(D[1:A, , drop = FALSE]), colSums(D[(A + 1):(2 * A), , drop = FALSE]))
      # column x + 1 of K holds the deaths during the year of Focal aged x at its start
      nd <- na <- cum0
      nd[, 2:A] <- cumd[[k]][, 1:(A - 1)] + d[, 2:A]
      na[, 2:A] <- cuma[[k]][, 1:(A - 1)] + d[, 2:A] * rep(0:(A - 2), each = 2)
      cumd[[k]] <<- nd
      cuma[[k]] <<- na
    }
  }
  keep_year <- function(K, Y) {
    Y <- as.character(Y)
    if (!Y %in% names(ages_by_year)) return(invisible(NULL))
    a <- ages_by_year[[Y]]
    store[[Y]] <<- list(ages = a, kin = lapply(K[keep_kin], function(x) x[, a + 1, drop = FALSE]))
    if (track_cum) {
      store[[Y]]$cumd <<- lapply(cumd, function(x) x[, a + 1, drop = FALSE])
      store[[Y]]$cuma <<- lapply(cuma, function(x) x[, a + 1, drop = FALSE])
    }
  }

  message("Running kinship model...")
  pkin <- NULL
  w <- NULL
  for (t in seq_len(n_years)) {
    r <- lineage_rates(pf[, t], pm[, t], ff[, t], fm[, t], birth_female[t])
    if (t == 1) {
      st <- stable_pi_2sex(r)
      w <- st$w
      pkin <- kin_stable_lineage(r, sex_focal, st$pif, st$pim)
      names(pkin) <- to_public_code(names(pkin))
      keep_year(pkin, years_data[1])
    }
    if (project_w) {
      AA <- stable_pi_2sex_matrix(r)
      w <- as.vector(AA %*% w)
      pw <- pi_from_w(w, r)
      if (no_pif && is.null(nf)) pif[, t] <- pw$pif
      if (no_pim && is.null(nm)) pim[, t] <- pw$pim
    }
    pkin <- timevarying_kin_2sex_lineage(pf[, t], pm[, t], ff[, t], fm[, t], birth_female[t],
                                         pit = c(pif[, t], pim[, t]), sex_focal = sex_focal, pkin = pkin)
    if (track_cum) update_cum(pkin)
    keep_year(pkin, years_data[t] + year_step)
  }

  message(" Preparing output...")
  if (list_output) {
    for (i in seq_along(store)) {
      names(store[[i]]$kin) <- to_public_code(names(store[[i]]$kin))
      store[[i]]$cumd <- store[[i]]$cuma <- NULL
    }
    return(store)
  }
  years_stored <- as.integer(names(store))
  out <- lapply(seq_along(store), function(i) {
    Y <- years_stored[i]
    nxt <- match(Y + year_step, years_stored)
    a <- store[[i]]$ages
    dead_list <- NULL
    if (!is.na(nxt)) {
      cols <- match(a + year_step, store[[nxt]]$ages)
      dead_list <- lapply(store[[nxt]]$kin, function(x) {
        d <- matrix(NA_real_, 4 * A, length(a))
        ok <- !is.na(cols)
        if (any(ok)) d[, ok] <- x[, cols[ok], drop = FALSE]
        d
      })
    }
    kin_mats_to_df(store[[i]]$kin, dead_list, age, a, year = Y)
  })
  out <- data.table::rbindlist(out)
  if (!is.null(output_period)) out <- out[out$year %in% output_period, ]
  data.table::setcolorder(out, c("year", "cohort", "age_focal", "sex_kin", "kin", "age_kin", "living", "dead"))
  out <- out[]
  if (track_cum) {
    cum <- data.table::rbindlist(lapply(seq_along(store), function(i) {
      a <- store[[i]]$ages
      data.table::rbindlist(lapply(names(store[[i]]$cumd), function(k) data.table::data.table(
        year = years_stored[i], age_focal = rep(as.integer(a), each = 2),
        sex_kin = rep(c("f", "m"), times = length(a)), kin = to_public_code(k),
        cum_dead = as.vector(store[[i]]$cumd[[k]]), cum_dead_age = as.vector(store[[i]]$cuma[[k]]))))
    }))
    if (!is.null(output_period)) cum <- cum[cum$year %in% output_period, ]
    data.table::setattr(out, "cum_dead", cum)
  }
  out
}

#' One-year projection of the lineage kin matrices
#'
#' @description Internal engine of [kin_time_variant_2sex_lineage()]: projects
#'   the kin matrices of all Focal ages one time step forward with the rates
#'   of that year and initialises the kin of the newborn Focal cohort, as
#'   `DemoKin::timevarying_kin_2sex()` does for the 14 DemoKin kin types.
#'   Column `x + 1` of the result (Focal aged `x + 1` next year) is computed
#'   from column `x` of `pkin` (Focal aged `x` this year).
#' @param pf,pm,ff,fm numeric. Rate vectors of the current year.
#' @param birth_female numeric. Proportion of births that are female this year.
#' @param pit numeric. `c(pif, pim)`: age distributions of mothers and fathers
#'   at birth in the current year.
#' @param sex_focal character. `"f"` or `"m"`.
#' @param pkin list. Kin matrices of the current year, named by the lineage
#'   codes (as returned by this function or by
#'   `kin_time_invariant_2sex_lineage(..., list_output = TRUE)`).
#' @return A named list of `4A x A` matrices for the next year, one per
#'   lineage code (for a male Focal also the auxiliary `d_f`, `mgd_f` and
#'   `pgd_f`: the descendants of a woman, used to initialise the siblings).
#' @export
timevarying_kin_2sex_lineage <- function(pf, pm, ff, fm, birth_female, pit, sex_focal, pkin) {
  names(pkin) <- to_internal_code(names(pkin))   # matrices are indexed by the internal names
  r <- lineage_rates(pf, pm, ff, fm, birth_female)
  A <- r$A
  om <- A - 1
  pif <- pit[1:A]
  pim <- pit[(A + 1):(2 * A)]
  prev <- function(k) pkin[[k]][, 1:om, drop = FALSE]
  U <- function(k) U_times(r, prev(k))
  Ff <- function(k) F_times(r, prev(k), "f")
  Fm <- function(k) F_times(r, prev(k), "m")
  new <- function(col1, rest) cbind(col1, rest, deparse.level = 0)
  z <- numeric(4 * A)
  aux <- sex_focal == "m"
  d_f <- if (aux) "d_f" else "d"
  mgd_f <- if (aux) "mgd_f" else "mgd"
  pgd_f <- if (aux) "pgd_f" else "pgd"

  K <- list()
  # descendants
  K$d <- new(z, U("d") + F_focal(r, sex_focal, om))
  K$mgd <- new(z, U("mgd") + Ff("d"))
  K$pgd <- new(z, U("pgd") + Fm("d"))
  K$mmggd <- new(z, U("mmggd") + Ff("mgd"))
  K$mpggd <- new(z, U("mpggd") + Fm("mgd"))
  K$pmggd <- new(z, U("pmggd") + Ff("pgd"))
  K$ppggd <- new(z, U("ppggd") + Fm("pgd"))
  # parents and ancestors
  K$m <- new(c(pif, pim, numeric(2 * A)), U("m"))
  K$mgm <- new(init_kin(pkin$m, pif, A), U("mgm"))
  K$pgm <- new(init_kin(pkin$m, pim, A), U("pgm"))
  K$mmggm <- new(init_kin(pkin$mgm, pif, A), U("mmggm"))
  K$mpggm <- new(init_kin(pkin$pgm, pif, A), U("mpggm"))
  K$pmggm <- new(init_kin(pkin$mgm, pim, A), U("pmggm"))
  K$ppggm <- new(init_kin(pkin$pgm, pim, A), U("ppggm"))
  # siblings and nieces/nephews (through Focal's mother)
  K$os <- new(init_kin(pkin[[d_f]], pif, A), U("os"))
  K$ys <- new(z, U("ys") + Ff("m"))
  K$mnos <- new(init_kin(pkin[[mgd_f]], pif, A), U("mnos") + Ff("os"))
  K$pnos <- new(init_kin(pkin[[pgd_f]], pif, A), U("pnos") + Fm("os"))
  K$mnys <- new(z, U("mnys") + Ff("ys"))
  K$pnys <- new(z, U("pnys") + Fm("ys"))
  # parents' siblings
  K$moa <- new(init_kin(pkin$os, pif, A), U("moa"))
  K$poa <- new(init_kin(pkin$os, pim, A), U("poa"))
  K$mya <- new(init_kin(pkin$ys, pif, A), U("mya") + Ff("mgm"))
  K$pya <- new(init_kin(pkin$ys, pim, A), U("pya") + Ff("pgm"))
  # cousins
  K$mmcoa <- new(init_kin(pkin$mnos, pif, A), U("mmcoa") + Ff("moa"))
  K$mpcoa <- new(init_kin(pkin$pnos, pif, A), U("mpcoa") + Fm("moa"))
  K$pmcoa <- new(init_kin(pkin$mnos, pim, A), U("pmcoa") + Ff("poa"))
  K$ppcoa <- new(init_kin(pkin$pnos, pim, A), U("ppcoa") + Fm("poa"))
  K$mmcya <- new(init_kin(pkin$mnys, pif, A), U("mmcya") + Ff("mya"))
  K$mpcya <- new(init_kin(pkin$pnys, pif, A), U("mpcya") + Fm("mya"))
  K$pmcya <- new(init_kin(pkin$mnys, pim, A), U("pmcya") + Ff("pya"))
  K$ppcya <- new(init_kin(pkin$pnys, pim, A), U("ppcya") + Fm("pya"))
  # auxiliary descendants of a female person (male Focal only)
  if (aux) {
    K$d_f <- new(z, U("d_f") + F_focal(r, "f", om))
    K$mgd_f <- new(z, U("mgd_f") + Ff("d_f"))
    K$pgd_f <- new(z, U("pgd_f") + Fm("d_f"))
  }
  K <- K[c(lineage_kin_names, if (aux) c("d_f", "mgd_f", "pgd_f"))]
  names(K) <- to_public_code(names(K))
  K
}
