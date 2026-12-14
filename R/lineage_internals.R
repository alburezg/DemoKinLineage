# Internal building blocks shared by the lineage kinship engines.
#
# The model is Caswell's (2022) two-sex age-structured kinship model, in the form
# implemented by DemoKin::kin_time_invariant_2sex() / kin_time_variant_2sex().
# Every kin matrix K has 4 * A rows and A columns (A = number of age classes):
#   rows 1:A          living female kin, by age
#   rows (A+1):(2A)   living male kin, by age
#   rows (2A+1):(3A)  dead female kin, by age at death
#   rows (3A+1):(4A)  dead male kin, by age at death
# and column x + 1 refers to a Focal aged x.
#
# The projection matrices Ut (survival and death), Ft (fertility of female and
# male kin) and Ft_star (fertility of female kin only) are the same as in
# DemoKin (see build_matrices_2sex() below). Because Ut has at most two non-zero
# entries per column and Ft / Ft_star have non-zero entries in only two rows,
# the products Ut %*% K, Ft %*% K and Ft_star %*% K are computed from the rate
# vectors directly (U_times(), F_times()). The tests check that they equal the
# dense products.

# Kin codes

# The 32 lineage kin types in the package's canonical order, with the DemoKin
# base code and the lineage prefix (one letter per intermediate relative,
# m = through a female relative, p = through a male relative).
lineage_kin_names <- c(
  "d", "mgd", "pgd", "mmggd", "mpggd", "pmggd", "ppggd",
  "m", "mgm", "pgm", "mmggm", "mpggm", "pmggm", "ppggm",
  "os", "ys", "mnos", "pnos", "mnys", "pnys",
  "moa", "poa", "mya", "pya",
  "mmcoa", "mpcoa", "pmcoa", "ppcoa", "mmcya", "mpcya", "pmcya", "ppcya")

demokin_base_names <- c("d", "gd", "ggd", "m", "gm", "ggm", "os", "ys",
                        "nos", "nys", "oa", "ya", "coa", "cya")

# base code of each lineage code (the DemoKin two-sex code it is a part of)
lineage_base <- c(
  d = "d", mgd = "gd", pgd = "gd", mmggd = "ggd", mpggd = "ggd", pmggd = "ggd", ppggd = "ggd",
  m = "m", mgm = "gm", pgm = "gm", mmggm = "ggm", mpggm = "ggm", pmggm = "ggm", ppggm = "ggm",
  os = "os", ys = "ys", mnos = "nos", pnos = "nos", mnys = "nys", pnys = "nys",
  moa = "oa", poa = "oa", mya = "ya", pya = "ya",
  mmcoa = "coa", mpcoa = "coa", pmcoa = "coa", ppcoa = "coa",
  mmcya = "cya", mpcya = "cya", pmcya = "cya", ppcya = "cya")

lineage_prefix <- substr(lineage_kin_names, 1, nchar(lineage_kin_names) - nchar(lineage_base))
names(lineage_prefix) <- lineage_kin_names

# User-facing lineage codes: the DemoKin base code, then a hyphen and the
# lineage letters ("gm-m", "coa-mp"); types without an intermediate relative
# keep the plain DemoKin code ("d", "m", "os", "ys"). The kin matrices inside
# the engines are indexed by the internal prefix form ("mgm", "mpcoa").
lineage_codes <- ifelse(lineage_prefix == "", lineage_base, paste0(lineage_base, "-", lineage_prefix))
names(lineage_codes) <- lineage_kin_names                 # internal -> public
lineage_internal <- stats::setNames(lineage_kin_names, lineage_codes)  # public -> internal
# lineage_base is keyed by both forms so that lineage_base[kin] works on output tables too
lineage_base <- c(lineage_base, stats::setNames(unname(lineage_base), lineage_codes))

to_public_code <- function(x) ifelse(x %in% names(lineage_codes), lineage_codes[x], x)
to_internal_code <- function(x) ifelse(x %in% names(lineage_internal), lineage_internal[x], x)

# DemoKin's grouped aliases
demokin_groups <- list(s = c("os", "ys"), n = c("nos", "nys"), a = c("oa", "ya"), c = c("coa", "cya"))

# Kinship paths

# The 32 lineage types as kinship paths in the notation of anthropologists, read
# from Focal outwards: M mother, F father, D daughter, S son, Z sister, B brother,
# and P parent, C child, G sibling when the sex is left open; e and y mark an
# older and a younger sibling. The last letter is always sex-neutral, because the
# sex of the kin is the column sex_kin.
lineage_paths <- c(
  "d" = "C", "gd-m" = "DC", "gd-p" = "SC",
  "ggd-mm" = "DDC", "ggd-mp" = "DSC", "ggd-pm" = "SDC", "ggd-pp" = "SSC",
  "m" = "P", "gm-m" = "MP", "gm-p" = "FP",
  "ggm-mm" = "MMP", "ggm-mp" = "MFP", "ggm-pm" = "FMP", "ggm-pp" = "FFP",
  "os" = "eG", "ys" = "yG",
  "nos-m" = "eZC", "nos-p" = "eBC", "nys-m" = "yZC", "nys-p" = "yBC",
  "oa-m" = "MeG", "oa-p" = "FeG", "ya-m" = "MyG", "ya-p" = "FyG",
  "coa-mm" = "MeZC", "coa-mp" = "MeBC", "coa-pm" = "FeZC", "coa-pp" = "FeBC",
  "cya-mm" = "MyZC", "cya-mp" = "MyBC", "cya-pm" = "FyZC", "cya-pp" = "FyBC")

# sex-neutral letter for each letter, and the sex of the sex-specific ones
path_neutral <- c(M = "P", F = "P", P = "P", D = "C", S = "C", C = "C", Z = "G", B = "G", G = "G")
path_sex <- c(M = "f", F = "m", D = "f", S = "m", Z = "f", B = "m")

# "MeBC" -> c("M", "eB", "C"); NULL if x is not a well-formed path
path_steps <- function(x) {
  steps <- regmatches(x, gregexpr("[ey]?[MFPDSCZBG]", x))[[1]]
  if (length(steps) == 0 || paste(steps, collapse = "") != x) return(NULL)
  steps
}

# Find the lineage types that a requested path refers to.
# P, C and G stand for either sex and a missing e/y for either birth order, so
# "FG" is the father's older and younger siblings and "PP" all four grandparents.
# A sex-specific last letter picks the sex of the kin: "MM" is the mother's
# mother, i.e. the female kin of "gm-m".
# Returns list(kin = lineage codes, sex = "f", "m" or NA), or NULL if nothing matches.
match_path <- function(x) {
  want <- path_steps(x)
  if (is.null(want)) return(NULL)
  n <- length(want)
  letter <- function(s) substring(s, nchar(s))
  birth_order <- function(s) substring(s, 1, nchar(s) - 1)
  want_letter <- letter(want)
  want_letter[n] <- path_neutral[[want_letter[n]]]
  hit <- vapply(lineage_paths, function(p) {
    have <- path_steps(p)
    if (length(have) != n) return(FALSE)
    have_letter <- letter(have)
    letter_ok <- want_letter == have_letter |
      (want_letter %in% c("P", "C", "G") & unname(path_neutral[have_letter]) == want_letter)
    order_ok <- birth_order(want) == "" | birth_order(want) == birth_order(have)
    all(letter_ok & order_ok)
  }, logical(1))
  if (!any(hit)) return(NULL)
  last <- letter(want[n])
  list(kin = names(lineage_paths)[hit],
       sex = if (last %in% names(path_sex)) path_sex[[last]] else NA_character_)
}

# DemoKin-style code ("gm", "coa-mp", "c-m", "a-p") -> list(kin, sex = NA), or NULL
match_demokin_code <- function(x) {
  if (startsWith(x, "-") || endsWith(x, "-")) return(NULL)
  parts <- strsplit(x, "-", fixed = TRUE)[[1]]
  if (length(parts) == 0 || length(parts) > 2) return(NULL)
  b <- parts[1]
  lineage <- if (length(parts) == 2) parts[2] else ""
  if (!b %in% c(demokin_base_names, names(demokin_groups)) || !grepl("^[mp]*$", lineage)) return(NULL)
  base_set <- if (b %in% names(demokin_groups)) demokin_groups[[b]] else b
  k <- lineage_kin_names[lineage_base[lineage_kin_names] %in% base_set &
                           startsWith(lineage_prefix[lineage_kin_names], lineage)]
  if (length(k) == 0) return(NULL)
  list(kin = unname(lineage_codes[k]), sex = NA_character_)
}

#' Expand the kin requested in `output_kin` and `output_kin_anthro`
#'
#' @description Internal. A code in `output_kin` is split at the hyphen into
#'   a base and a lineage string (letters `m`/`p`). The base is a DemoKin
#'   two-sex code (`d`, `gd`, `ggd`, `m`, `gm`, `ggm`, `os`, `ys`, `nos`,
#'   `nys`, `oa`, `ya`, `coa`, `cya`) or a DemoKin group (`s`, `n`, `a`, `c`),
#'   and the lineage codes of that base whose lineage letters start with the
#'   requested letters are returned. A code in `output_kin_anthro` is a
#'   kinship path, matched by `match_path()`. Only one of the two may be given.
#' @param output_kin,output_kin_anthro character vectors, or `NULL`. Both
#'   `NULL` means all 32 lineage types.
#' @return A data frame with columns `label` (as requested), `kin` (lineage
#'   code) and `sex` (`"f"` or `"m"` when a path fixes the sex of the kin,
#'   otherwise `NA`), one row per lineage code and label.
#' @keywords internal
#' @noRd
expand_lineage_kin <- function(output_kin = NULL, output_kin_anthro = NULL) {
  if (!is.null(output_kin) && !is.null(output_kin_anthro))
    stop("Use either output_kin or output_kin_anthro, not both.", call. = FALSE)
  if (is.null(output_kin) && is.null(output_kin_anthro)) {
    return(data.frame(label = unname(lineage_codes), kin = unname(lineage_codes),
                      sex = NA_character_, stringsAsFactors = FALSE))
  }
  anthro <- !is.null(output_kin_anthro)
  arg <- if (anthro) "output_kin_anthro" else "output_kin"
  x <- if (anthro) output_kin_anthro else output_kin
  if (length(x) == 0 || all(is.na(x))) stop(arg, " contains missing or empty codes.", call. = FALSE)
  if (!is.character(x) && !is.factor(x)) stop(arg, " must be a character vector.", call. = FALSE)
  x <- trimws(as.character(x), whitespace = "[\\h\\v]")
  if (anyNA(x) || any(x == "")) stop(arg, " contains missing or empty codes.", call. = FALSE)
  if (!anthro) x <- tolower(x)

  out <- lapply(unique(x), function(code) {
    hit <- if (anthro) match_path(code) else match_demokin_code(code)
    if (!is.null(hit)) return(data.frame(label = code, kin = hit$kin, sex = hit$sex, stringsAsFactors = FALSE))
    if (anthro) {
      hint <- if (!grepl("[A-Z]", code)) " Lower-case codes such as 'gm-m' go in output_kin." else ""
      stop("Unknown kinship path in output_kin_anthro: '", code, "'. Paths are written in capitals, ",
           "with e/y for older/younger siblings ('MP', 'FeBC', 'MM'); see the column anthro of ",
           "demokin_lineage_codes.", hint, call. = FALSE)
    }
    hint <- if (any(grepl("[A-Z]", output_kin))) " Kinship paths such as 'MBC' go in output_kin_anthro." else ""
    stop("Unknown kin code in output_kin: '", code, "'. See demokin_lineage_codes.", hint, call. = FALSE)
  })
  do.call(rbind, out)
}

# Check a vector of user-facing lineage codes and return the internal names.
internal_kin_names <- function(output_kin) {
  output_kin <- tolower(trimws(as.character(output_kin)))
  bad <- setdiff(output_kin, lineage_codes)
  if (length(bad)) stop("Unknown lineage kin code(s): ", paste(bad, collapse = ", "),
                        ". See demokin_lineage_codes.", call. = FALSE)
  unname(lineage_internal[output_kin])
}

# Rates and projection operators

# Rates of one year packed with the derived quantities the operators need.
lineage_rates <- function(pf, pm, ff, fm, birth_female) {
  A <- length(pf)
  if (!all(length(pm) == A, length(ff) == A, length(fm) == A))
    stop("pf, pm, ff and fm must have the same length (number of age classes).")
  list(A = A, pf = as.numeric(pf), pm = as.numeric(pm), ff = as.numeric(ff), fm = as.numeric(fm),
       bf = as.numeric(birth_female))
}

# Ut %*% X: survivors age by one year (last age class is open), deaths go to the dead rows.
U_times <- function(r, X) {
  A <- r$A
  X <- as.matrix(X)
  Y <- matrix(0, 4 * A, ncol(X))
  Xf <- X[1:A, , drop = FALSE]
  Xm <- X[(A + 1):(2 * A), , drop = FALSE]
  Y[2:A, ] <- r$pf[-A] * Xf[-A, , drop = FALSE]
  Y[A, ] <- Y[A, ] + r$pf[A] * Xf[A, ]
  Y[A + 2:A, ] <- r$pm[-A] * Xm[-A, , drop = FALSE]
  Y[2 * A, ] <- Y[2 * A, ] + r$pm[A] * Xm[A, ]
  Y[2 * A + 1:A, ] <- (1 - r$pf) * Xf
  Y[3 * A + 1:A, ] <- (1 - r$pm) * Xm
  Y
}

# Ft %*% X (sex = "both"): births to the living kin in X, of both sexes, by
# their age-specific fertility; newborn girls in row 1, boys in row A + 1.
# sex = "f": Ft %*% Pf(X) = Ft_star %*% X, births to the female kin only.
# sex = "m": Ft %*% Pm(X), births to the male kin only.
F_times <- function(r, X, sex = c("both", "f", "m")) {
  sex <- match.arg(sex)
  A <- r$A
  X <- as.matrix(X)
  b <- numeric(ncol(X))
  if (sex != "m") b <- b + drop(crossprod(r$ff, X[1:A, , drop = FALSE]))
  if (sex != "f") b <- b + drop(crossprod(r$fm, X[(A + 1):(2 * A), , drop = FALSE]))
  Y <- matrix(0, 4 * A, ncol(X))
  Y[1, ] <- r$bf * b
  Y[A + 1, ] <- (1 - r$bf) * b
  Y
}

# Ft %*% phi[, x] for Focal aged x = 0, ..., n - 1: Focal's own births.
F_focal <- function(r, sex_focal, n) {
  A <- r$A
  f <- if (sex_focal == "f") r$ff[seq_len(n)] else r$fm[seq_len(n)]
  Y <- matrix(0, 4 * A, n)
  Y[1, ] <- r$bf * f
  Y[A + 1, ] <- (1 - r$bf) * f
  Y
}

# Initial condition at Focal's birth: average the columns of K (kin of a person
# aged x) over the age x of the linking parent at Focal's birth, distributed as pi.
# Only living kin are carried over (the dead rows start at zero).
init_kin <- function(K, pi_, A) {
  c(as.vector(K[1:(2 * A), , drop = FALSE] %*% pi_), numeric(2 * A))
}

# Stable age distributions of mothers (pif) and fathers (pim) at birth, from the
# dominant eigenvector of A = bdiag(Uf, Um) + Ft_star[1:2A, 1:2A] (as DemoKin).
stable_pi_2sex <- function(r) {
  dec <- eigen(stable_pi_2sex_matrix(r))
  w <- as.double(dec$vectors[, 1]) / sum(as.double(dec$vectors[, 1]))
  pi_from_w(w, r)
}

# Projection matrix A = bdiag(Uf, Um) + Ft_star[1:2A, 1:2A] of one year (dense).
stable_pi_2sex_matrix <- function(r) {
  A <- r$A
  AA <- matrix(0, 2 * A, 2 * A)
  AA[cbind(2:A, 1:(A - 1))] <- r$pf[-A]
  AA[A, A] <- r$pf[A]
  AA[cbind(A + 2:A, A + 1:(A - 1))] <- r$pm[-A]
  AA[2 * A, 2 * A] <- r$pm[A]
  AA[1, 1:A] <- AA[1, 1:A] + r$bf * r$ff
  AA[A + 1, 1:A] <- AA[A + 1, 1:A] + (1 - r$bf) * r$ff
  AA
}

# Age distributions of mothers and fathers at birth, given the population vector w.
pi_from_w <- function(w, r) {
  A <- r$A
  wf <- w[1:A]
  wm <- w[(A + 1):(2 * A)]
  list(pif = wf * r$ff / sum(wf * r$ff), pim = wm * r$fm / sum(wm * r$fm), w = w)
}

#' Dense projection matrices of the two-sex model
#'
#' @description Builds the matrices of Caswell's (2022) two-sex kinship model
#'   exactly as `DemoKin` does: `Ut` (survival to the next age and transition
#'   to the dead states), `Ft` (fertility of female and male kin) and
#'   `Ft_star` (fertility of female kin only, used for siblings and for the
#'   parents' siblings). The model functions do not build these matrices; they
#'   compute the products with them directly from the rates.
#' @param pf,pm numeric vectors of female and male survival probabilities by age.
#' @param ff,fm numeric vectors of female and male age-specific fertility rates.
#' @param birth_female numeric. Proportion of births that are female.
#' @return A list with `Ut`, `Ft`, `Ft_star` (each `4A x 4A`), `A` (number of
#'   age classes) and `Gt` (Focal's ageing operator).
#' @examples
#' mats <- build_matrices_2sex(pak_pf[, "2000"], pak_pm[, "2000"],
#'                             pak_ff[, "2000"], pak_fm[, "2000"], 0.49)
#' dim(mats$Ut)
#' @export
build_matrices_2sex <- function(pf, pm, ff, fm, birth_female = 1 / 2.04) {
  A <- length(pf)
  zeros <- matrix(0, A, A)
  Uf <- Um <- Ff <- Fm <- G <- zeros
  Uf[cbind(2:A, 1:(A - 1))] <- pf[-A]
  Uf[A, A] <- pf[A]
  Um[cbind(2:A, 1:(A - 1))] <- pm[-A]
  Um[A, A] <- pm[A]
  Mf <- diag(1 - pf, A)
  Mm <- diag(1 - pm, A)
  bd <- function(X, Y) rbind(cbind(X, zeros), cbind(zeros, Y))
  Ut <- rbind(cbind(bd(Uf, Um), matrix(0, 2 * A, 2 * A)),
              cbind(bd(Mf, Mm), matrix(0, 2 * A, 2 * A)))
  Ff[1, ] <- ff
  Fm[1, ] <- fm
  Ft <- Ft_star <- matrix(0, 4 * A, 4 * A)
  Ft[1:(2 * A), 1:(2 * A)] <- rbind(cbind(birth_female * Ff, birth_female * Fm),
                                    cbind((1 - birth_female) * Ff, (1 - birth_female) * Fm))
  Ft_star[1:(2 * A), 1:A] <- rbind(birth_female * Ff, (1 - birth_female) * Ff)
  G[cbind(2:A, 1:(A - 1))] <- 1
  Gt <- matrix(0, 4 * A, 4 * A)
  Gt[1:(2 * A), 1:(2 * A)] <- bd(G, G)
  list(Ut = Ut, Ft = Ft, Ft_star = Ft_star, Gt = Gt, A = A)
}

# Output builders

# Long table of one year's (or the stable model's) kin matrices.
# kin_list: named list of 4A x A matrices restricted to the Focal ages `ages_sel`
# (columns); `dead_list`: the matrices holding the deaths to attach, restricted
# to the columns `ages_sel + step` (NA where missing), or NULL for no deaths.
# Row order follows DemoKin: kin (sorted), sex_kin (f, m), age_kin, age_focal.
# The matrices are named with the internal codes; the output uses the public ones.
kin_mats_to_df <- function(kin_list, dead_list, age, ages_sel, year = NA_integer_) {
  A <- length(age)
  names(kin_list) <- to_public_code(names(kin_list))
  if (!is.null(dead_list)) names(dead_list) <- to_public_code(names(dead_list))
  kin_sorted <- sort(names(kin_list), method = "radix")
  nA <- length(ages_sel)
  block <- 2 * A * nA
  ids_sex <- rep(c("f", "m"), each = A)
  ids_age <- rep(age, 2)
  living <- unlist(lapply(kin_sorted, function(k)
    as.vector(t(kin_list[[k]][1:(2 * A), , drop = FALSE]))), use.names = FALSE)
  dead <- unlist(lapply(kin_sorted, function(k) {
    if (is.null(dead_list[[k]])) return(rep(NA_real_, block))
    as.vector(t(dead_list[[k]][(2 * A + 1):(4 * A), , drop = FALSE]))
  }), use.names = FALSE)
  out <- data.table::data.table(
    year = rep(as.integer(year), block * length(kin_sorted)),
    kin = rep(kin_sorted, each = block),
    sex_kin = rep(rep(ids_sex, each = nA), length(kin_sorted)),
    age_kin = rep(rep(ids_age, each = nA), length(kin_sorted)),
    age_focal = rep(as.integer(ages_sel), times = 2 * A * length(kin_sorted)),
    living = living, dead = dead)
  out[, cohort := year - age_focal]
  out
}

#' APC combination to return
#'
#' @description Internal copy of `DemoKin::output_period_cohort_combination()`:
#'   the (age, year) cells to keep given `output_cohort` and `output_period`.
#'   For periods, the following year is added because the deaths of year `y`
#'   are read from the projection to `y + step`.
#' @param output_cohort,output_period integer vectors (or `NULL`).
#' @param age integer vector of ages.
#' @param years_data integer vector of years.
#' @return data.frame with columns `age` and `year`.
#' @keywords internal
#' @noRd
output_period_cohort_combination <- function(output_cohort = NULL, output_period = NULL,
                                             age = NULL, years_data = NULL) {
  year_step <- diff(years_data)[1]
  sel <- list()
  if (!is.null(output_cohort)) {
    sel$cohort <- data.frame(age = rep(age, length(output_cohort)),
                             year = unlist(lapply(output_cohort, function(cc) cc + age), use.names = FALSE))
  }
  if (!is.null(output_period)) {
    output_period <- c(output_period, max(output_period) + year_step)
    sel$period <- expand.grid(age = age, year = output_period)
  }
  if (is.null(output_period) & is.null(output_cohort)) {
    message("No specific output was set. Return all period data.")
    output_period <- c(years_data, max(years_data) + year_step)
    sel$period <- expand.grid(age = age, year = output_period)
  }
  out <- do.call(rbind, unname(sel))
  out[!duplicated(out), ]
}

# Summary indicators of kin_full, as DemoKin's kin2sex() computes them.
# `cum` (time-varying model): kin deaths experienced by Focal before the start
# of each year, followed along her cohort (attribute "cum_dead" of
# kin_time_variant_2sex_lineage()); count_cum_dead and mean_age_lost are built
# from it, so that they refer to Focal's own life whatever the output. Without
# `cum` (stable model) they are running sums over the Focal ages of kin_full,
# which must then hold all ages from 0.
kin_summary_lineage <- function(kin_full, group_vars, cum = NULL) {
  living <- dead <- age_kin <- age_focal <- count_dead <- cohort <- year <- yr <- NULL
  cum_dead <- cum_dead_age <- NULL
  kf <- data.table::as.data.table(kin_full)
  grp <- c("age_focal", "kin", "sex_kin", group_vars)
  grp0 <- c("kin", "sex_kin", group_vars)
  s1 <- kf[, {
    tot <- sum(living)
    ma <- sum(living * age_kin) / tot
    list(count_living = tot, mean_age = ma,
         sd_age = (sum(living * age_kin^2) / tot - ma^2)^0.5)
  }, by = grp]
  s2 <- kf[, list(count_dead = sum(dead)), by = grp]
  if (is.null(cum)) {
    data.table::setorderv(s2, c(grp0, "age_focal"))
    s2[, `:=`(count_cum_dead = cumsum(count_dead),
              mean_age_lost = cumsum(count_dead * age_focal) / cumsum(count_dead)), by = grp0]
  } else {
    s2[, yr := if ("year" %in% group_vars) year else cohort + age_focal]
    cm <- cum[, list(yr = year, age_focal, kin, sex_kin, cum_dead, cum_dead_age)]
    s2 <- merge(s2, cm, by = c("yr", "age_focal", "kin", "sex_kin"), all.x = TRUE, sort = FALSE)
    s2[, `:=`(count_cum_dead = cum_dead + count_dead,
              mean_age_lost = (cum_dead_age + count_dead * age_focal) / (cum_dead + count_dead))]
    s2 <- s2[, c(grp, "count_dead", "count_cum_dead", "mean_age_lost"), with = FALSE]
  }
  out <- merge(s1, s2, by = grp, all = TRUE)
  data.table::setorderv(out, grp)
  dplyr::as_tibble(out)
}

# Sum lineage components under the labels requested in output_kin, keeping
# only the kin of one sex when the request fixes it (paths such as "MM").
# The same for the cumulative deaths table, with its own keys and values.
regroup_lineage <- function(kin_full, map,
                            keys = c("year", "cohort", "age_focal", "sex_kin", "kin", "age_kin"),
                            vals = c("living", "dead")) {
  kin <- sex_kin <- .SD <- NULL
  kf <- data.table::as.data.table(kin_full)
  out <- lapply(unique(map$label), function(lab) {
    comp <- map$kin[map$label == lab]
    sex <- map$sex[map$label == lab][1]
    x <- kf[kin %in% comp]
    if (!is.na(sex)) x <- x[sex_kin == sex]
    if (length(comp) == 1 && comp == lab) return(x)
    x[, kin := lab]
    x[, lapply(.SD, sum), by = keys, .SDcols = vals]
  })
  out <- data.table::rbindlist(out, use.names = TRUE)
  data.table::setcolorder(out, c(keys, vals))
  out
}
