#' Plot an anthropological kinship diagram of expected living kin by lineage
#'
#' @description Draws a traditional anthropological kinship diagram of the
#'   expected number of living kin of a Focal person, by lineage: circles are
#'   female kin, triangles are male kin, Focal is a filled black symbol, and
#'   every kin type of [kin2sex_lineage()] occupies its own position in the
#'   genealogy. Generations run from the great-grandparents (top) to the
#'   great-grandchildren (bottom); the mother's side of the family is drawn to
#'   the left of Focal and the father's side to the right. Couples are joined
#'   by a double line; from a couple or a parent a line descends to a
#'   horizontal sibling bar from which their children hang. Each lineage code
#'   (`"gm-m"`, `"coa-mp"`, ...) is a pair of symbols, one per sex of the kin,
#'   with the expected number of living kin under each symbol and the code
#'   under the pair. The lines follow the lineage letters: for example the
#'   cousins `coa-mp` hang from the triangle (the uncle) of `oa-m`, and the
#'   grandchildren `gd-p` hang from the triangle (the sons) of `d`.
#'
#'   This is the lineage-aware counterpart of `DemoKin::plot_diagram()`, which
#'   draws a Keyfitz-style network of the 14 DemoKin kin types.
#' @param kin_total data.frame. One row per kin type and sex of the kin, with
#'   columns `kin` (the 32 lineage codes of [demokin_lineage_codes], all of
#'   them, none grouped), `sex_kin` (`"f"` or `"m"`) and `count` (the expected
#'   number of living kin). Typically `kin_summary` from [kin2sex_lineage()]
#'   filtered to one `age_focal` (and one `year` or `cohort`), with
#'   `count_living` renamed to `count`.
#' @param rounding integer. Number of decimals shown for the counts. Default 2.
#' @param title character. Title drawn above the diagram. Default `NULL` (no
#'   title).
#' @param cex numeric. Scaling factor for the symbols and the text. Default 1,
#'   tuned for a 10 x 8 inch device.
#' @param sex_focal character. `"f"` (default) draws Focal as a filled circle,
#'   `"m"` as a filled triangle. Only the symbol changes: the sex of Focal is
#'   not part of `kin_total`.
#' @param ... further graphical parameters passed to [graphics::par()] for the
#'   duration of the plot, for example `family = "serif"` or `bg`.
#' @return The layout, invisibly: a data frame with one row per symbol
#'   (`kin`, `sex_kin`, `x`, `y`, `count`), the 64 kin symbols and Focal
#'   (`kin = "Focal"`, `count = NA`). `y` is the generation (3 for
#'   great-grandparents, 0 for Focal, -3 for great-grandchildren) and `x` the
#'   horizontal position in the same units. It can be used to annotate the
#'   plot or to build another layout.
#' @details The diagram needs every lineage code with both sexes of the kin:
#'   it stops with an error if codes are missing, grouped (`"gm"`, `"c"`, ...)
#'   or repeated, as `DemoKin::plot_diagram()` does. The symbols are drawn in
#'   inches, so they keep their shape whatever the aspect ratio of the device.
#' @seealso [kin2sex_lineage()], [demokin_lineage_codes], [rename_kin()]
#' @examples
#' # stable model with the rates of Pakistan in 2000
#' k <- kin2sex_lineage(pak_pf[, "2000"], pak_pm[, "2000"],
#'                      pak_ff[, "2000"], pak_fm[, "2000"],
#'                      time_invariant = TRUE)
#' k30 <- subset(k$kin_summary, age_focal == 30,
#'               c(kin, sex_kin, count_living))
#' names(k30)[3] <- "count"
#' plot_diagram(k30, title = "Living kin of a woman aged 30, stable model")
#' \donttest{
#' # with dplyr, and the layout returned invisibly
#' library(dplyr)
#' lay <- k$kin_summary |>
#'   filter(age_focal == 70) |>
#'   select(kin, sex_kin, count = count_living) |>
#'   plot_diagram(rounding = 1)
#' head(lay)
#' }
#' @export
plot_diagram <- function(kin_total, rounding = 2, title = NULL, cex = 1,
                         sex_focal = "f", ...) {
  sex_focal <- match.arg(sex_focal, c("f", "m"))
  kt <- check_kin_total_diagram(kin_total)
  kt$kin <- to_internal_code(kt$kin)       # the layout is indexed by the internal prefix codes
  lay <- diagram_layout()
  lay$sex_kin[lay$kin == "Focal"] <- sex_focal
  key <- paste(kt$kin, kt$sex_kin)
  lay$count <- kt$count[match(paste(lay$kin, lay$sex_kin), key)]

  # --- device and coordinate system -------------------------------------
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(mar = c(1.2, 0.3, if (is.null(title)) 0.3 else 2, 0.3), xpd = NA, ...)
  xr <- range(lay$x) + c(-0.9, 0.9)
  yr <- c(-3.75, 3.35)
  graphics::plot.new()
  graphics::plot.window(xlim = xr, ylim = yr, xaxs = "i", yaxs = "i")
  if (!is.null(title)) graphics::title(main = title, cex.main = 1.1 * cex, font.main = 1)

  # inches per user unit, to draw symbols of a fixed size in inches
  pin <- graphics::par("pin")
  usr <- graphics::par("usr")
  xin <- pin[1] / (usr[2] - usr[1])
  yin <- pin[2] / (usr[4] - usr[3])
  r_in <- 0.105 * cex                      # symbol radius, inches
  rx <- r_in / xin                        # radius in user units, x
  ry <- r_in / yin                        # radius in user units, y
  cex_count <- 0.55 * cex
  cex_code <- 0.6 * cex
  bar_drop <- 0.56                        # sibling bar sits this far below the parents' row
  col_line <- "grey30"
  col_code <- "grey35"
  lwd <- 1.2 * cex

  circle <- function(x, y, fill) {
    t <- seq(0, 2 * pi, length.out = 60)
    graphics::polygon(x + rx * cos(t), y + ry * sin(t), col = fill, border = "black", lwd = lwd)
  }
  triangle <- function(x, y, fill) {
    s <- 1.25                             # a triangle looks smaller than its circumcircle
    t <- c(pi / 2, pi / 2 + 2 * pi / 3, pi / 2 + 4 * pi / 3)
    graphics::polygon(x + s * rx * cos(t), y + s * ry * sin(t) - 0.15 * ry, col = fill,
                      border = "black", lwd = lwd)
  }
  boxed_text <- function(x, y, txt, cex_t, col = "black", font = 1) {
    sw <- graphics::strwidth(txt, cex = cex_t, font = font)
    sh <- graphics::strheight("0", cex = cex_t, font = font)
    graphics::rect(x - sw / 2 - 0.08, y - sh / 2 - 0.02, x + sw / 2 + 0.08, y + sh / 2 + 0.02,
                   col = "white", border = NA)
    graphics::text(x, y, txt, cex = cex_t, col = col, font = font)
  }
  node <- function(k, s) lay[lay$kin == k & lay$sex_kin == s, ]
  pair <- function(k) lay[lay$kin == k, ]
  # text positions: count under each symbol, code under the pair (above it for
  # the ancestor couples, whose descent line leaves from the middle of the link)
  sh <- graphics::strheight("0", cex = cex_count)
  above <- c("mmggm", "mpggm", "pmggm", "ppggm", "mgm", "pgm")
  lay$y_count <- lay$y - ry - sh * 0.95
  lay$y_code <- ifelse(lay$kin %in% above, lay$y + ry + sh * 1.1, lay$y_count - sh * 1.9)
  lay$y_code[lay$kin == "Focal"] <- lay$y_count[lay$kin == "Focal"]
  # where a descent line leaves a single symbol: below its count (below its label for Focal)
  lay$y_out <- ifelse(lay$kin == "Focal", lay$y_code, lay$y_count) - sh / 2 - 0.03

  # --- lines: couples and descent ---------------------------------------
  couple_link <- function(k) {
    p <- pair(k)
    f <- p[p$sex_kin == "f", ]; m <- p[p$sex_kin == "m", ]
    x0 <- f$x + rx; x1 <- m$x - rx
    dy <- 0.022 / yin
    graphics::segments(x0, f$y + dy, x1, f$y + dy, col = col_line, lwd = lwd)
    graphics::segments(x0, f$y - dy, x1, f$y - dy, col = col_line, lwd = lwd)
    c(x = (f$x + m$x) / 2, y = f$y)
  }
  descend <- function(px, py, children) {
    # children: data frame of nodes one generation below
    cy <- children$y[1]
    if (nrow(children) == 1) {
      graphics::segments(px, py, children$x, cy + ry, col = col_line, lwd = lwd)
    } else {
      yb <- py - bar_drop
      graphics::segments(px, py, px, yb, col = col_line, lwd = lwd)
      graphics::segments(min(c(children$x, px)), yb, max(c(children$x, px)), yb, col = col_line, lwd = lwd)
      graphics::segments(children$x, yb, children$x, cy + ry, col = col_line, lwd = lwd)
    }
  }
  from_symbol <- function(k, s, children_codes) {
    p <- node(k, s)
    descend(p$x, p$y_out, lay[lay$kin %in% children_codes, ])
  }
  # ancestors: couples
  for (k in c("mmggm", "mpggm", "pmggm", "ppggm", "mgm", "pgm", "m")) {
    c0 <- couple_link(k)
    kids <- switch(k,
                   mmggm = node("mgm", "f"), mpggm = node("mgm", "m"),
                   pmggm = node("pgm", "f"), ppggm = node("pgm", "m"),
                   mgm = rbind(pair("moa"), pair("mya"), node("m", "f")),
                   pgm = rbind(node("m", "m"), pair("pya"), pair("poa")),
                   m = rbind(pair("os"), node("Focal", sex_focal), pair("ys")))
    descend(c0[["x"]], c0[["y"]], kids)
  }
  # collaterals and descendants: from a single parent symbol
  from_symbol("moa", "f", "mmcoa"); from_symbol("moa", "m", "mpcoa")
  from_symbol("mya", "f", "mmcya"); from_symbol("mya", "m", "mpcya")
  from_symbol("poa", "f", "pmcoa"); from_symbol("poa", "m", "ppcoa")
  from_symbol("pya", "f", "pmcya"); from_symbol("pya", "m", "ppcya")
  from_symbol("os", "f", "mnos"); from_symbol("os", "m", "pnos")
  from_symbol("ys", "f", "mnys"); from_symbol("ys", "m", "pnys")
  from_symbol("Focal", sex_focal, "d")
  from_symbol("d", "f", "mgd"); from_symbol("d", "m", "pgd")
  from_symbol("mgd", "f", "mmggd"); from_symbol("mgd", "m", "mpggd")
  from_symbol("pgd", "f", "pmggd"); from_symbol("pgd", "m", "ppggd")

  # --- symbols ------------------------------------------------------------
  for (i in seq_len(nrow(lay))) {
    is_focal <- lay$kin[i] == "Focal"
    fill <- if (is_focal) "black" else "white"
    if (lay$sex_kin[i] == "f") circle(lay$x[i], lay$y[i], fill) else triangle(lay$x[i], lay$y[i], fill)
  }

  # --- counts and codes ---------------------------------------------------
  for (i in seq_len(nrow(lay))) {
    if (lay$kin[i] == "Focal") next
    boxed_text(lay$x[i], lay$y_count[i],
               formatC(round(lay$count[i], rounding), format = "f", digits = rounding), cex_count)
  }
  for (k in unique(lay$kin)) {
    p <- pair(k)
    if (k == "Focal") {
      boxed_text(p$x, p$y_code, "Focal", cex_code, font = 2)
    } else if (k == "m") {
      for (j in seq_len(nrow(p))) boxed_text(p$x[j], p$y_code[j], k, cex_code, col = col_code)
    } else {
      boxed_text(mean(p$x), p$y_code[1], to_public_code(k), cex_code, col = col_code)
    }
  }

  # --- legend ---------------------------------------------------------------
  yl <- yr[1] + 0.08
  xl <- xr[1] + 0.6
  circle(xl, yl, "white"); graphics::text(xl + 0.6, yl, "female kin", adj = 0, cex = cex_code)
  xl <- xl + 3.8
  triangle(xl, yl, "white"); graphics::text(xl + 0.6, yl, "male kin", adj = 0, cex = cex_code)
  xl <- xl + 3.4
  if (sex_focal == "f") circle(xl, yl, "black") else triangle(xl, yl, "black")
  graphics::text(xl + 0.6, yl, "Focal", adj = 0, cex = cex_code)
  xl <- xl + 3.0
  graphics::segments(xl - 0.25, yl + 0.022 / yin, xl + 0.25, yl + 0.022 / yin, col = col_line, lwd = lwd)
  graphics::segments(xl - 0.25, yl - 0.022 / yin, xl + 0.25, yl - 0.022 / yin, col = col_line, lwd = lwd)
  graphics::text(xl + 0.5, yl, "couple", adj = 0, cex = cex_code)
  graphics::text(xr[2] - 0.3, yl,
                 "Numbers: expected living kin. Code letters (from Focal outwards): m = through a female, p = through a male relative",
                 adj = 1, cex = cex_code, col = col_code)

  lay$kin <- to_public_code(lay$kin)
  invisible(lay[, c("kin", "sex_kin", "x", "y", "count")])
}

# Validate kin_total for plot_diagram(): all 32 lineage codes, both sexes, once each.
check_kin_total_diagram <- function(kin_total) {
  if (!is.data.frame(kin_total)) stop("kin_total must be a data frame.")
  need <- c("kin", "sex_kin", "count")
  miss_col <- setdiff(need, names(kin_total))
  if (length(miss_col))
    stop("kin_total needs the columns kin, sex_kin and count; missing: ", paste(miss_col, collapse = ", "),
         ". For kin_summary, rename count_living to count.")
  kt <- as.data.frame(kin_total)[, need]
  kt$kin <- as.character(kt$kin); kt$sex_kin <- as.character(kt$sex_kin)
  codes <- DemoKinLineage::demokin_lineage_codes
  lin <- codes$kin[codes$level == "lineage"]
  extra <- setdiff(unique(kt$kin), lin)
  if (length(extra))
    stop("kin_total has codes that are not lineage codes: ", paste(extra, collapse = ", "),
         ". plot_diagram() needs the 32 lineage codes (see demokin_lineage_codes), not grouped or DemoKin codes.")
  missing <- setdiff(lin, kt$kin)
  if (length(missing))
    stop("kin_total is missing the lineage codes: ", paste(missing, collapse = ", "),
         ". All 32 lineage codes are needed.")
  bad_sex <- setdiff(unique(kt$sex_kin), c("f", "m"))
  if (length(bad_sex) || anyNA(kt$sex_kin))
    stop("sex_kin must be 'f' or 'm'.")
  key <- paste(kt$kin, kt$sex_kin)
  if (anyDuplicated(key))
    stop("kin_total has more than one row for some kin and sex_kin (",
         paste(unique(key[duplicated(key)]), collapse = ", "),
         "). Filter it to a single age_focal and year or cohort.")
  need_key <- paste(rep(lin, each = 2), c("f", "m"))
  miss_key <- setdiff(need_key, key)
  if (length(miss_key))
    stop("Every lineage code needs a row for sex_kin 'f' and one for 'm'; missing: ",
         paste(miss_key, collapse = ", "), ".")
  if (!is.numeric(kt$count)) stop("count must be numeric.")
  kt
}

# Node positions of the diagram (generation in y, horizontal position in x).
# w = distance between the two symbols of a pair, g = gap between pairs with the
# same parent (e.g. mmcoa and mpcoa, both children of moa), G = gap between
# pairs of different parents.
diagram_layout <- function(w = 1, g = 0.9, G = 1.7) {
  rows <- list()
  add <- function(kin, xf, xm, y) rows[[length(rows) + 1]] <<- data.frame(
    kin = kin, sex_kin = c("f", "m"), x = c(xf, xm), y = y, stringsAsFactors = FALSE)
  pr <- function(kin, centre, y) add(kin, centre - w / 2, centre + w / 2, y)
  # Focal's descendants (rows -1 to -3), symmetric around x = 0
  mgd_m <- -(w + G) / 2; mgd_f <- mgd_m - (w + g)   # ggd pairs hang under each
  pgd_f <- -mgd_m; pgd_m <- -mgd_f
  d_f <- (mgd_f + mgd_m) / 2; d_m <- -d_f
  add("d", d_f, d_m, -1)
  add("mgd", mgd_f, mgd_m, -2); add("pgd", pgd_f, pgd_m, -2)
  pr("mmggd", mgd_f, -3); pr("mpggd", mgd_m, -3); pr("pmggd", pgd_f, -3); pr("ppggd", pgd_m, -3)
  # siblings (row 0) and their children (row -1)
  pnos_m <- d_f - G; pnos_f <- pnos_m - w
  mnos_m <- pnos_f - g; mnos_f <- mnos_m - w
  os_f <- (mnos_f + mnos_m) / 2; os_m <- (pnos_f + pnos_m) / 2
  add("os", os_f, os_m, 0); add("ys", -os_m, -os_f, 0)
  add("mnos", mnos_f, mnos_m, -1); add("pnos", pnos_f, pnos_m, -1)
  add("mnys", -pnos_m, -pnos_f, -1); add("pnys", -mnos_m, -mnos_f, -1)
  # cousins (row 0) and parents' siblings (row 1)
  mpcya_m <- os_f - G; mpcya_f <- mpcya_m - w
  mmcya_m <- mpcya_f - g; mmcya_f <- mmcya_m - w
  mpcoa_m <- mmcya_f - G; mpcoa_f <- mpcoa_m - w
  mmcoa_m <- mpcoa_f - g; mmcoa_f <- mmcoa_m - w
  add("mmcoa", mmcoa_f, mmcoa_m, 0); add("mpcoa", mpcoa_f, mpcoa_m, 0)
  add("mmcya", mmcya_f, mmcya_m, 0); add("mpcya", mpcya_f, mpcya_m, 0)
  add("pmcya", -mpcya_m, -mpcya_f, 0); add("ppcya", -mmcya_m, -mmcya_f, 0)
  add("pmcoa", -mpcoa_m, -mpcoa_f, 0); add("ppcoa", -mmcoa_m, -mmcoa_f, 0)
  moa_f <- (mmcoa_f + mmcoa_m) / 2; moa_m <- (mpcoa_f + mpcoa_m) / 2
  mya_f <- (mmcya_f + mmcya_m) / 2; mya_m <- (mpcya_f + mpcya_m) / 2
  add("moa", moa_f, moa_m, 1); add("mya", mya_f, mya_m, 1)
  add("pya", -mya_m, -mya_f, 1); add("poa", -moa_m, -moa_f, 1)
  # parents (row 1), grandparents (row 2), great-grandparents (row 3)
  m_f <- -2; m_m <- 2
  add("m", m_f, m_m, 1)
  c_m <- (moa_f + m_f) / 2                  # mid-point of the mother's sibling bar
  wc <- 1.4 * w                             # couples are drawn a little wider than sibling pairs
  mgm_f <- c_m - (wc + g) / 2; mgm_m <- c_m + (wc + g) / 2
  add("mgm", mgm_f, mgm_m, 2); add("pgm", -mgm_m, -mgm_f, 2)
  add("mmggm", mgm_f - wc / 2, mgm_f + wc / 2, 3); add("mpggm", mgm_m - wc / 2, mgm_m + wc / 2, 3)
  add("pmggm", -mgm_m - wc / 2, -mgm_m + wc / 2, 3); add("ppggm", -mgm_f - wc / 2, -mgm_f + wc / 2, 3)
  lay <- do.call(rbind, rows)
  lay <- rbind(lay, data.frame(kin = "Focal", sex_kin = "f", x = 0, y = 0, stringsAsFactors = FALSE))
  lay$count <- NA_real_
  rownames(lay) <- NULL
  lay
}
