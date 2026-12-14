# DemoKinLineage (development version)

* `count_cum_dead` and `mean_age_lost` in `kin_summary` now follow Focal's own
  cohort from birth. Before, they were running sums over the rows of the
  output: for `output_period` they added up deaths of different cohorts, with
  `output_age_focal` they started at the first age requested, and with neither
  output argument they equalled `count_dead`. Cohort output for all ages is
  unchanged. In the time-varying model both are now `NA` for Focals born
  before the first year of the rates.

# DemoKinLineage 0.2.0

* New argument `output_kin_anthro` in `kin2sex_lineage()`: kin types written
  as kinship paths in the notation of anthropologists (`"MP"`, `"FeBC"`).
  `P`, `C` and `G` leave the sex of a relative open and a missing `e`/`y` the
  birth order (`"FBC"`, `"PP"`); a sex-specific last letter keeps only kin of
  that sex (`"MM"`, `"FBD"`). Give either `output_kin` or
  `output_kin_anthro`, not both.
* `demokin_lineage_codes` has a new column `anthro` with the path of every code.
* `rename_kin()` labels kinship paths.
* Clearer errors for missing, empty or non-character codes in `output_kin`.

# DemoKinLineage 0.1.0

* Initial version.
* `kin2sex_lineage()`: the two-sex, time-varying matrix kinship model of
  DemoKin with every kin type split by the sex of each intermediate relative
  between Focal and the kin (32 lineage kin types). Same arguments and output
  as `DemoKin::kin2sex()`. Lineage codes are the DemoKin code, a hyphen and
  one letter per intermediate relative (`gm-m`, `gm-p`, `coa-mp`);
  `output_kin` also accepts DemoKin codes, partial lineage codes (`c-m`) and
  DemoKin's groups, which are summed over their lineage parts.
* Engines `kin_time_invariant_2sex_lineage()`, `kin_time_variant_2sex_lineage()`
  and `timevarying_kin_2sex_lineage()`; `build_matrices_2sex()` for the dense
  projection matrices.
* `rename_kin()` and the codes table `demokin_lineage_codes`; `plot_diagram()`
  draws the expected living kin by lineage as an anthropological kinship
  diagram.
* Example data for Pakistan, 1950 to 2023 (UN World Population Prospects 2024):
  `pak_pf`, `pak_pm`, `pak_ff`, `pak_fm`, `pak_nf`, `pak_nm`.
* For a female Focal the lineage types add up to the DemoKin 1.2.0 two-sex
  types to floating-point precision. For a male Focal all siblings are the
  children of Focal's mother, which differs from DemoKin's older siblings
  (see `?kin2sex_lineage`).
* Vignette "Kinship by maternal and paternal lineage".
