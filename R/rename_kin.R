#' Add labels to lineage kin codes
#'
#' @description Adds a column `kin_label` with the meaning of each code in the
#'   `kin` column, looked up in [demokin_lineage_codes]. Works with the 32
#'   lineage codes and with the aggregated codes that `output_kin` accepts
#'   (DemoKin codes, partial lineage codes and groups); unknown codes get `NA`.
#' @param df data.frame. A data frame with a column `kin` (for example
#'   `kin_full` or `kin_summary` from [kin2sex_lineage()]).
#' @param sex character. `"f"`: labels for female kin (`"Mother's older
#'   sisters"`), `"m"`: labels for male kin (`"Mother's older brothers"`),
#'   `"2sex"`: labels for kin of both sexes (`"Mother's older siblings"`).
#'   Default `"f"`. With `sex = "auto"`, the label follows the `sex_kin`
#'   column of `df` row by row.
#' @return `df` with the column `kin_label` added.
#' @examples
#' k <- kin2sex_lineage(pak_pf[, "2000"], pak_pm[, "2000"],
#'                      pak_ff[, "2000"], pak_fm[, "2000"],
#'                      time_invariant = TRUE,
#'                      output_kin = c("gm-m", "gm-p", "oa-m"))
#' head(rename_kin(k$kin_summary, sex = "2sex"))
#' @export
rename_kin <- function(df, sex = "f") {
  if (!"kin" %in% names(df)) stop("Input df needs a column named kin.")
  sex <- match.arg(sex, c("f", "m", "2sex", "auto"))
  codes <- DemoKinLineage::demokin_lineage_codes
  col <- c(f = "Labels_female", m = "Labels_male", `2sex` = "Labels_2sex")
  if (sex == "auto") {
    if (!"sex_kin" %in% names(df)) stop("sex = 'auto' needs a column sex_kin.")
    lab <- ifelse(df$sex_kin == "m",
                  codes$Labels_male[match(df$kin, codes$kin)],
                  codes$Labels_female[match(df$kin, codes$kin)])
  } else {
    lab <- codes[[col[[sex]]]][match(df$kin, codes$kin)]
  }
  df$kin_label <- lab
  df
}
