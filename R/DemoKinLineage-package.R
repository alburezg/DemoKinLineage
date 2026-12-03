#' DemoKinLineage: kinship models with maternal and paternal lineages
#'
#' @description Two-sex, time-varying matrix kinship models (Caswell 2022;
#'   Caswell and Song 2021) in which every kin type is split by the sex of each
#'   intermediate relative between Focal and the kin: maternal and paternal
#'   grandparents and great-grandparents, the mother's and the father's older
#'   and younger siblings, cousins through each of them, nieces and nephews
#'   through sisters and brothers, grandchildren through daughters and sons.
#'   The package follows the structure and the output conventions of DemoKin
#'   (\url{https://github.com/IvanWilli/DemoKin}); its main function,
#'   [kin2sex_lineage()], has the arguments and the output of
#'   `DemoKin::kin2sex()`.
#' @keywords internal
#' @importFrom data.table := .SD
#' @importFrom magrittr %>%
"_PACKAGE"

# columns used in data.table expressions
utils::globalVariables(c(".", "year", "cohort", "age_focal", "sex_kin", "kin", "age_kin",
                         "living", "dead", "count_dead"))
