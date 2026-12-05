#' Lineage kin codes and labels
#'
#' @description The 32 lineage kin types returned by [kin2sex_lineage()]
#'   (`level == "lineage"`) and the aggregated codes that its `output_kin`
#'   argument also accepts (`level == "aggregate"`: DemoKin codes, DemoKin
#'   groups and partial lineage codes, each the sum of several lineage
#'   types). A lineage code is a DemoKin two-sex code followed by a hyphen and
#'   one letter per intermediate relative between Focal and the kin, read from
#'   Focal outwards: `m` when the link passes through a female relative,
#'   `p` through a male relative (`gm-m`: maternal grandparents, `coa-mp`:
#'   children of the mother's older brothers). Types with no intermediate
#'   relative keep the plain DemoKin code (`d`, `m`, `os`, `ys`). The sex of
#'   the kin themselves is not part of the code (column `sex_kin` of the
#'   output).
#' @format A data frame with 64 rows and 9 columns:
#' \describe{
#'  \item{kin}{the code}
#'  \item{anthro}{the same kin type as a kinship path in the notation of
#'   anthropologists (`MP`, `FeBC`, `PGC`), as accepted by `output_kin_anthro`}
#'  \item{DemoKin}{the DemoKin two-sex code of which it is a part (`s`, `n`,
#'   `a`, `c` for DemoKin's groups)}
#'  \item{lineage}{the lineage letters (the part after the hyphen)}
#'  \item{level}{`"lineage"` (one of the 32 types) or `"aggregate"`}
#'  \item{path}{the path from Focal to the kin}
#'  \item{Labels_female, Labels_male, Labels_2sex}{labels for female kin, male
#'   kin and kin of both sexes, used by [rename_kin()]}
#' }
#' @examples
#' subset(demokin_lineage_codes, level == "lineage", c(kin, anthro, Labels_2sex))
"demokin_lineage_codes"

#' Pakistan 1950-2023: survival probabilities by sex (WPP 2024)
#'
#' @description Probability of surviving from age x to x + 1 for females
#'   (`pak_pf`) and males (`pak_pm`), single ages 0 to 100 (the last age class
#'   is open), years 1950 to 2023. From the complete life tables of the UN
#'   World Population Prospects 2024 (medium variant).
#' @format A numeric matrix with 101 rows (ages, row names `0` to `100`) and
#'   74 columns (years, column names `1950` to `2023`).
#' @source United Nations, Department of Economic and Social Affairs,
#'   Population Division (2024). World Population Prospects 2024.
#'   \url{https://population.un.org/wpp/}. Built by
#'   `data-raw/pak_wpp2024.R` in the package repository.
#' @name pak_px
#' @aliases pak_pf pak_pm
NULL

#' @rdname pak_px
"pak_pf"

#' @rdname pak_px
"pak_pm"

#' Pakistan 1950-2023: fertility rates by sex (WPP 2024)
#'
#' @description Age-specific fertility rates (births of both sexes per person
#'   per year) for females (`pak_ff`, ages 15 to 49 from WPP 2024) and males
#'   (`pak_fm`). WPP gives no male fertility rates: `pak_fm` is the female
#'   schedule shifted six years towards older ages (about the difference between
#'   the mean ages of fathers and mothers in Pakistan), so that the male and
#'   female total fertility rates are equal. The male rates are illustrative.
#' @format A numeric matrix with 101 rows (ages 0 to 100) and 74 columns
#'   (years 1950 to 2023).
#' @source United Nations, Department of Economic and Social Affairs,
#'   Population Division (2024). World Population Prospects 2024.
#'   \url{https://population.un.org/wpp/}. Built by
#'   `data-raw/pak_wpp2024.R` in the package repository.
#' @name pak_fx
#' @aliases pak_ff pak_fm
NULL

#' @rdname pak_fx
"pak_ff"

#' @rdname pak_fx
"pak_fm"

#' Pakistan 1950-2023: population by sex on 1 January (WPP 2024)
#'
#' @description Female (`pak_nf`) and male (`pak_nm`) population by single age
#'   on 1 January, in persons, from the UN World Population Prospects 2024
#'   (medium variant). Used to weight the fertility rates into the age
#'   distributions of mothers and fathers at birth (`pif`, `pim`).
#' @format A numeric matrix with 101 rows (ages 0 to 100) and 74 columns
#'   (years 1950 to 2023).
#' @source United Nations, Department of Economic and Social Affairs,
#'   Population Division (2024). World Population Prospects 2024.
#'   \url{https://population.un.org/wpp/}. Built by
#'   `data-raw/pak_wpp2024.R` in the package repository.
#' @name pak_nx
#' @aliases pak_nf pak_nm
NULL

#' @rdname pak_nx
"pak_nf"

#' @rdname pak_nx
"pak_nm"
