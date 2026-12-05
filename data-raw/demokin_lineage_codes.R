# Builds the data set `demokin_lineage_codes`: the 32 lineage kin codes, their DemoKin
# base code, lineage prefix, kinship path and labels, plus the aggregated codes that
# `output_kin` accepts (DemoKin codes, groups and partial prefixes).
# Run from the package root: source("data-raw/demokin_lineage_codes.R")

# `kin` is given in the internal prefix form (mgm, mpcoa); the public code puts
# the DemoKin base first, then a hyphen and the lineage letters (gm-m, coa-mp).
lab <- function(kin, base, path, f, m, both, level = "lineage") {
  lineage <- substr(kin, 1, nchar(kin) - nchar(base))
  data.frame(kin = if (lineage == "") base else paste0(base, "-", lineage),
             DemoKin = base, lineage = lineage,
             level = level, path = path, Labels_female = f, Labels_male = m, Labels_2sex = both,
             stringsAsFactors = FALSE)
}

codes <- rbind(
  # descendants
  lab("d", "d", "Focal > child", "Daughters", "Sons", "Children"),
  lab("mgd", "gd", "Focal > daughter > child", "Daughters' daughters", "Daughters' sons", "Grandchildren via daughters"),
  lab("pgd", "gd", "Focal > son > child", "Sons' daughters", "Sons' sons", "Grandchildren via sons"),
  lab("mmggd", "ggd", "Focal > daughter > daughter > child", "Daughters' daughters' daughters", "Daughters' daughters' sons", "Great-grandchildren via daughters' daughters"),
  lab("mpggd", "ggd", "Focal > daughter > son > child", "Daughters' sons' daughters", "Daughters' sons' sons", "Great-grandchildren via daughters' sons"),
  lab("pmggd", "ggd", "Focal > son > daughter > child", "Sons' daughters' daughters", "Sons' daughters' sons", "Great-grandchildren via sons' daughters"),
  lab("ppggd", "ggd", "Focal > son > son > child", "Sons' sons' daughters", "Sons' sons' sons", "Great-grandchildren via sons' sons"),
  # parents and ancestors
  lab("m", "m", "Focal > parent", "Mother", "Father", "Parents"),
  lab("mgm", "gm", "Focal > mother > parent", "Maternal grandmother", "Maternal grandfather", "Maternal grandparents"),
  lab("pgm", "gm", "Focal > father > parent", "Paternal grandmother", "Paternal grandfather", "Paternal grandparents"),
  lab("mmggm", "ggm", "Focal > mother > mother > parent", "Mother's mother's mother", "Mother's mother's father", "Mother's mother's parents"),
  lab("mpggm", "ggm", "Focal > mother > father > parent", "Mother's father's mother", "Mother's father's father", "Mother's father's parents"),
  lab("pmggm", "ggm", "Focal > father > mother > parent", "Father's mother's mother", "Father's mother's father", "Father's mother's parents"),
  lab("ppggm", "ggm", "Focal > father > father > parent", "Father's father's mother", "Father's father's father", "Father's father's parents"),
  # siblings and nieces/nephews
  lab("os", "os", "Focal > mother > older child", "Older sisters", "Older brothers", "Older siblings"),
  lab("ys", "ys", "Focal > mother > younger child", "Younger sisters", "Younger brothers", "Younger siblings"),
  lab("mnos", "nos", "Focal > older sister > child", "Older sisters' daughters", "Older sisters' sons", "Nieces/nephews via older sisters"),
  lab("pnos", "nos", "Focal > older brother > child", "Older brothers' daughters", "Older brothers' sons", "Nieces/nephews via older brothers"),
  lab("mnys", "nys", "Focal > younger sister > child", "Younger sisters' daughters", "Younger sisters' sons", "Nieces/nephews via younger sisters"),
  lab("pnys", "nys", "Focal > younger brother > child", "Younger brothers' daughters", "Younger brothers' sons", "Nieces/nephews via younger brothers"),
  # parents' siblings
  lab("moa", "oa", "Focal > mother > her older sibling", "Mother's older sisters", "Mother's older brothers", "Mother's older siblings"),
  lab("poa", "oa", "Focal > father > his older sibling", "Father's older sisters", "Father's older brothers", "Father's older siblings"),
  lab("mya", "ya", "Focal > mother > her younger sibling", "Mother's younger sisters", "Mother's younger brothers", "Mother's younger siblings"),
  lab("pya", "ya", "Focal > father > his younger sibling", "Father's younger sisters", "Father's younger brothers", "Father's younger siblings"),
  # cousins
  lab("mmcoa", "coa", "Focal > mother > her older sister > child", "Mother's older sisters' daughters", "Mother's older sisters' sons", "Cousins via mother's older sisters"),
  lab("mpcoa", "coa", "Focal > mother > her older brother > child", "Mother's older brothers' daughters", "Mother's older brothers' sons", "Cousins via mother's older brothers"),
  lab("pmcoa", "coa", "Focal > father > his older sister > child", "Father's older sisters' daughters", "Father's older sisters' sons", "Cousins via father's older sisters"),
  lab("ppcoa", "coa", "Focal > father > his older brother > child", "Father's older brothers' daughters", "Father's older brothers' sons", "Cousins via father's older brothers"),
  lab("mmcya", "cya", "Focal > mother > her younger sister > child", "Mother's younger sisters' daughters", "Mother's younger sisters' sons", "Cousins via mother's younger sisters"),
  lab("mpcya", "cya", "Focal > mother > her younger brother > child", "Mother's younger brothers' daughters", "Mother's younger brothers' sons", "Cousins via mother's younger brothers"),
  lab("pmcya", "cya", "Focal > father > his younger sister > child", "Father's younger sisters' daughters", "Father's younger sisters' sons", "Cousins via father's younger sisters"),
  lab("ppcya", "cya", "Focal > father > his younger brother > child", "Father's younger brothers' daughters", "Father's younger brothers' sons", "Cousins via father's younger brothers")
)

# aggregated codes accepted by output_kin (summed over lineage components)
agg <- function(kin, base, path, f, m, both) lab(kin, base, path, f, m, both, level = "aggregate")
aggregates <- rbind(
  agg("gd", "gd", "Focal > child > child", "Grand-daughters", "Grand-sons", "Grandchildren"),
  agg("ggd", "ggd", "Focal > child > child > child", "Great-grand-daughters", "Great-grand-sons", "Great-grandchildren"),
  agg("mggd", "ggd", "Focal > daughter > child > child", "Daughters' grand-daughters", "Daughters' grand-sons", "Great-grandchildren via daughters"),
  agg("pggd", "ggd", "Focal > son > child > child", "Sons' grand-daughters", "Sons' grand-sons", "Great-grandchildren via sons"),
  agg("gm", "gm", "Focal > parent > parent", "Grandmothers", "Grandfathers", "Grandparents"),
  agg("ggm", "ggm", "Focal > parent > parent > parent", "Great-grandmothers", "Great-grandfathers", "Great-grandparents"),
  agg("mggm", "ggm", "Focal > mother > parent > parent", "Mother's grandmothers", "Mother's grandfathers", "Mother's grandparents"),
  agg("pggm", "ggm", "Focal > father > parent > parent", "Father's grandmothers", "Father's grandfathers", "Father's grandparents"),
  agg("s", "s", "Focal > mother > child", "Sisters", "Brothers", "Siblings"),
  agg("nos", "nos", "Focal > older sibling > child", "Nieces via older siblings", "Nephews via older siblings", "Nieces/nephews via older siblings"),
  agg("nys", "nys", "Focal > younger sibling > child", "Nieces via younger siblings", "Nephews via younger siblings", "Nieces/nephews via younger siblings"),
  agg("n", "n", "Focal > sibling > child", "Nieces", "Nephews", "Nieces/nephews"),
  agg("mn", "n", "Focal > sister > child", "Sisters' daughters", "Sisters' sons", "Nieces/nephews via sisters"),
  agg("pn", "n", "Focal > brother > child", "Brothers' daughters", "Brothers' sons", "Nieces/nephews via brothers"),
  agg("oa", "oa", "Focal > parent > older sibling", "Aunts older than parent", "Uncles older than parent", "Aunts/uncles older than parent"),
  agg("ya", "ya", "Focal > parent > younger sibling", "Aunts younger than parent", "Uncles younger than parent", "Aunts/uncles younger than parent"),
  agg("a", "a", "Focal > parent > sibling", "Aunts", "Uncles", "Aunts/uncles"),
  agg("ma", "a", "Focal > mother > sibling", "Mother's sisters", "Mother's brothers", "Mother's siblings"),
  agg("pa", "a", "Focal > father > sibling", "Father's sisters", "Father's brothers", "Father's siblings"),
  agg("coa", "coa", "Focal > parent > older sibling > child", "Cousins via older aunts/uncles (female)", "Cousins via older aunts/uncles (male)", "Cousins via older aunts/uncles"),
  agg("cya", "cya", "Focal > parent > younger sibling > child", "Cousins via younger aunts/uncles (female)", "Cousins via younger aunts/uncles (male)", "Cousins via younger aunts/uncles"),
  agg("c", "c", "Focal > parent > sibling > child", "Cousins (female)", "Cousins (male)", "Cousins"),
  agg("mc", "c", "Focal > mother > sibling > child", "Maternal cousins (female)", "Maternal cousins (male)", "Maternal cousins"),
  agg("pc", "c", "Focal > father > sibling > child", "Paternal cousins (female)", "Paternal cousins (male)", "Paternal cousins"),
  agg("mcoa", "coa", "Focal > mother > her older sibling > child", "Cousins via mother's older siblings (female)", "Cousins via mother's older siblings (male)", "Cousins via mother's older siblings"),
  agg("pcoa", "coa", "Focal > father > his older sibling > child", "Cousins via father's older siblings (female)", "Cousins via father's older siblings (male)", "Cousins via father's older siblings"),
  agg("mcya", "cya", "Focal > mother > her younger sibling > child", "Cousins via mother's younger siblings (female)", "Cousins via mother's younger siblings (male)", "Cousins via mother's younger siblings"),
  agg("pcya", "cya", "Focal > father > his younger sibling > child", "Cousins via father's younger siblings (female)", "Cousins via father's younger siblings (male)", "Cousins via father's younger siblings"),
  agg("mmc", "c", "Focal > mother > her sister > child", "Mother's sisters' daughters", "Mother's sisters' sons", "Cousins via mother's sisters"),
  agg("mpc", "c", "Focal > mother > her brother > child", "Mother's brothers' daughters", "Mother's brothers' sons", "Cousins via mother's brothers"),
  agg("pmc", "c", "Focal > father > his sister > child", "Father's sisters' daughters", "Father's sisters' sons", "Cousins via father's sisters"),
  agg("ppc", "c", "Focal > father > his brother > child", "Father's brothers' daughters", "Father's brothers' sons", "Cousins via father's brothers")
)
demokin_lineage_codes <- rbind(codes, aggregates)
rownames(demokin_lineage_codes) <- NULL

# Kinship paths: those of the 32 types come from the package; an aggregate gets
# the sex-neutral path that selects the same types (checked below).
devtools::load_all(".", quiet = TRUE)
aggregate_paths <- c(
  gd = "CC", ggd = "CCC", "ggd-m" = "DCC", "ggd-p" = "SCC",
  gm = "PP", ggm = "PPP", "ggm-m" = "MPP", "ggm-p" = "FPP",
  s = "G", nos = "eGC", nys = "yGC", n = "GC", "n-m" = "ZC", "n-p" = "BC",
  oa = "PeG", ya = "PyG", a = "PG", "a-m" = "MG", "a-p" = "FG",
  coa = "PeGC", cya = "PyGC", c = "PGC", "c-m" = "MGC", "c-p" = "FGC",
  "coa-m" = "MeGC", "coa-p" = "FeGC", "cya-m" = "MyGC", "cya-p" = "FyGC",
  "c-mm" = "MZC", "c-mp" = "MBC", "c-pm" = "FZC", "c-pp" = "FBC")
demokin_lineage_codes$anthro <- c(lineage_paths, aggregate_paths)[demokin_lineage_codes$kin]
stopifnot(!anyNA(demokin_lineage_codes$anthro), !anyDuplicated(demokin_lineage_codes$anthro))
for (i in seq_len(nrow(demokin_lineage_codes))) {
  by_code <- expand_lineage_kin(demokin_lineage_codes$kin[i])$kin
  by_path <- expand_lineage_kin(demokin_lineage_codes$anthro[i])$kin
  stopifnot(setequal(by_code, by_path))
}
demokin_lineage_codes <- demokin_lineage_codes[, c("kin", "anthro", setdiff(names(demokin_lineage_codes), c("kin", "anthro")))]
usethis::use_data(demokin_lineage_codes, overwrite = TRUE)
