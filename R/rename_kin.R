#' Add labels to lineage kin codes
#'
#' @description Adds a column `kin_label` with the meaning of each code in the
#'   `kin` column, looked up in [demokin_lineage_codes]. Works with the 32
#'   lineage codes, with the aggregated codes that `output_kin` accepts
#'   (DemoKin codes, partial lineage codes and groups) and with kinship paths
#'   (`"MeBC"`, `"PP"`, `"MM"`); unknown codes get `NA`.
#' @param df data.frame. A data frame with a column `kin` (for example
#'   `kin_full` or `kin_summary` from [kin2sex_lineage()]).
#' @param sex character. `"f"`: labels for female kin (`"Mother's older
#'   sisters"`), `"m"`: labels for male kin (`"Mother's older brothers"`),
#'   `"2sex"`: labels for kin of both sexes (`"Mother's older siblings"`).
#'   Default `"f"`. With `sex = "auto"`, the label follows the `sex_kin`
#'   column of `df` row by row. A kinship path whose last letter gives the
#'   sex of the kin (`"MM"`, `"FBD"`) is always labelled with that sex.
#' @return `df` with the column `kin_label` added.
#' @examples
#' k <- kin2sex_lineage(pak_pf[, "2000"], pak_pm[, "2000"],
#'                      pak_ff[, "2000"], pak_fm[, "2000"],
#'                      time_invariant = TRUE,
#'                      output_kin = c("gm-m", "gm-p", "oa-m"))
#' head(rename_kin(k$kin_summary, sex = "2sex"))
#' # kinship paths: the label of "MM" is always for female kin
#' kp <- kin2sex_lineage(pak_pf[, "2000"], pak_pm[, "2000"],
#'                       pak_ff[, "2000"], pak_fm[, "2000"],
#'                       time_invariant = TRUE,
#'                       output_kin_anthro = c("MP", "MM"))
#' head(rename_kin(kp$kin_summary, sex = "2sex"))
#' @export
rename_kin <- function(df, sex = "f") {
  if (!is.data.frame(df) || !"kin" %in% names(df)) stop("Input df needs a column named kin.")
  sex <- match.arg(sex, c("f", "m", "2sex", "auto"))
  codes <- DemoKinLineage::demokin_lineage_codes
  kin <- as.character(df$kin)

  # Codes are matched as written, so "m" (parents) and "M" (mother) differ.
  # A path is looked up in its sex-neutral form ("MM" -> "MP").
  row <- match(kin, codes$kin)
  last <- substring(kin, nchar(kin))
  neutral <- paste0(substring(kin, 1, nchar(kin) - 1), unname(path_neutral[last]))
  is_path <- is.na(row) & last %in% names(path_neutral)
  row[is_path] <- match(neutral[is_path], codes$anthro)

  if (sex == "auto") {
    if (!"sex_kin" %in% names(df)) stop("sex = 'auto' needs a column sex_kin.")
    sex_row <- ifelse(df$sex_kin == "m", "m", "f")
  } else {
    sex_row <- rep(sex, length(kin))
  }
  fixed <- is_path & last %in% names(path_sex)
  sex_row[fixed] <- path_sex[last[fixed]]

  col <- c(f = "Labels_female", m = "Labels_male", `2sex` = "Labels_2sex")
  lab <- rep(NA_character_, length(kin))
  for (s in names(col)) {
    i <- which(sex_row == s)
    lab[i] <- codes[[col[[s]]]][row[i]]
  }
  df$kin_label <- lab
  df
}
