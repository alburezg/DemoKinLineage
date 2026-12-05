
# DemoKinLineage

This is an R package for the demographic analysis of kinship networks by
maternal and paternal lineage. It extends the two-sex matrix kinship
models of [Caswell (2022)](https://doi.org/10.4054/DemRes.2022.47.13)
and [Caswell and Song
(2021)](https://doi.org/10.4054/DemRes.2021.45.16), as implemented in
[DemoKin](https://github.com/IvanWilli/DemoKin), by splitting every kin
type by the sex of each relative that connects the focal person to the
kin: maternal and paternal grandparents, the mother’s and the father’s
siblings, cousins through each of them, nieces and nephews through
sisters and brothers, and grandchildren through daughters and sons.

## Features

- Estimate kin counts and age distributions for 32 lineage kin types,
  from children to great-grandparents and first cousins
- Two-sex models, time-varying (default) and time-invariant
- The arguments and the output of `DemoKin::kin2sex()`; the lineage
  parts of a kin type add up to the DemoKin count
- Output for any combination of lineage types, DemoKin types or partial
  lineages (for example, all maternal cousins)
- Kin types can also be requested as kinship paths in anthropological
  notation, with `output_kin_anthro` (`"MBC"`, `"FeZC"`, `"MM"`)
- Visualization of the whole kin network as a kinship diagram

## Installation

You can install the development version of DemoKinLineage from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("alburezg/DemoKinLineage")
library(DemoKinLineage)
```

## Usage

The code below can be copied and run as it is after installing the
package.

``` r
library(DemoKinLineage)
library(dplyr)
library(ggplot2)
```

### Data

The package contains rates for Pakistan from 1950 to 2023, from the UN
World Population Prospects 2024. Each object is a matrix with ages 0 to
100 in rows and years in columns:

- `pak_pf`, `pak_pm`: probabilities of surviving from age x to x + 1,
  women and men
- `pak_ff`, `pak_fm`: fertility rates, women and men (`pak_fm` is the
  female schedule shifted six years towards older ages; it is
  illustrative)
- `pak_nf`, `pak_nm`: population on 1 January, women and men

``` r
dim(pak_pf)
#> [1] 101  74
pak_ff[c("20", "25", "30", "35"), c("1950", "2000", "2023")]
#>        1950     2000     2023
#> 20 0.261055 0.188615 0.129280
#> 25 0.290734 0.285728 0.221691
#> 30 0.294766 0.260920 0.190724
#> 35 0.234495 0.186124 0.111772
```

Your own data must have the same layout: one row per single year of age,
one column per year, with the years as column names.

### Running the model

`kin2sex_lineage()` takes the same arguments as `DemoKin::kin2sex()`.
Here, the kin of women (`sex_focal = "f"`, the default) of every age in
the year 2000:

``` r
kin_2000 <- kin2sex_lineage(
  pf = pak_pf, pm = pak_pm,   # survival, women and men
  ff = pak_ff, fm = pak_fm,   # fertility, women and men
  nf = pak_nf, nm = pak_nm,   # population, for the ages of parents at birth
  output_period = 2000        # kin of women of all ages in 2000
)
```

For a birth cohort use `output_cohort` instead of `output_period`; for
the stable (time-invariant) model give vectors of rates for one year and
`time_invariant = TRUE`.

### Output

The result is a list with two data frames. `kin_full` has the expected
number of living kin (`living`) and of kin dying during the year
(`dead`) by age of Focal (`age_focal`), kin type (`kin`), sex of the kin
(`sex_kin`) and age of the kin (`age_kin`):

``` r
head(kin_2000$kin_full)
#>   year cohort age_focal sex_kin    kin age_kin     living        dead
#> 1 2000   2000         0       f coa-mm       0 0.09638592 0.007878446
#> 2 2000   1999         1       f coa-mm       0 0.09199232 0.007519320
#> 3 2000   1998         2       f coa-mm       0 0.08681017 0.007095739
#> 4 2000   1997         3       f coa-mm       0 0.08194275 0.006697883
#> 5 2000   1996         4       f coa-mm       0 0.07629326 0.006236101
#> 6 2000   1995         5       f coa-mm       0 0.07076330 0.005784090
```

`kin_summary` sums over the age of the kin and gives their mean age and
the cumulative number of deaths:

``` r
kin_2000$kin_summary %>%
  filter(age_focal == 30, kin %in% c("gm-m", "gm-p"))
#> # A tibble: 4 × 10
#>   age_focal kin   sex_kin  year count_living mean_age sd_age count_dead
#>       <int> <chr> <chr>   <int>        <dbl>    <dbl>  <dbl>      <dbl>
#> 1        30 gm-m  f        2000       0.199      75.5   6.34    0.0166 
#> 2        30 gm-m  m        2000       0.0949     79.0   5.45    0.0116 
#> 3        30 gm-p  f        2000       0.0991     79.3   5.57    0.0112 
#> 4        30 gm-p  m        2000       0.0360     82.7   4.66    0.00585
#> # ℹ 2 more variables: count_cum_dead <dbl>, mean_age_lost <dbl>
```

The `kin` column holds 32 lineage codes: the DemoKin code, a hyphen, and
one letter for each relative between Focal and the kin, `m` for a woman
and `p` for a man (`gm-m`: the mother’s parents; `coa-mp`: the children
of the mother’s older brothers). `rename_kin()` adds labels, and
`demokin_lineage_codes` lists all codes:

``` r
demokin_lineage_codes %>%
  filter(kin %in% c("gm-m", "gm-p", "oa-m", "coa-mp")) %>%
  select(kin, anthro, Labels_2sex)
#>      kin anthro                         Labels_2sex
#> 1   gm-m     MP               Maternal grandparents
#> 2   gm-p     FP               Paternal grandparents
#> 3   oa-m    MeG             Mother's older siblings
#> 4 coa-mp   MeBC Cousins via mother's older brothers
```

### Choosing kin types

`output_kin` selects kin by lineage code or DemoKin code; DemoKin codes
and partial codes are sums of lineage types (`"c-m"`: all cousins on the
mother’s side). `output_kin_anthro` does the same with kinship paths:
`M` mother, `F` father, `Z` sister, `B` brother, `D` daughter, `S` son,
`P` parent, `G` sibling, `C` child, with `e`/`y` for older/younger. A
sex-specific last letter keeps only kin of that sex. Only one of the two
arguments can be given.

``` r
cousins <- kin2sex_lineage(pak_pf, pak_pm, pak_ff, pak_fm, nf = pak_nf, nm = pak_nm,
                           output_period = 2000,
                           output_kin_anthro = c("MZC", "MBC", "FZC", "FBC"))

cousins$kin_summary %>%
  filter(age_focal %in% c(0, 30, 60)) %>%
  group_by(age_focal, kin) %>%
  summarise(count = sum(count_living), .groups = "drop") %>%
  rename_kin(sex = "2sex")
#> # A tibble: 12 × 4
#>    age_focal kin   count kin_label                    
#>        <int> <chr> <dbl> <chr>                        
#>  1         0 FBC    4.54 Cousins via father's brothers
#>  2         0 FZC    6.60 Cousins via father's sisters 
#>  3         0 MBC    2.91 Cousins via mother's brothers
#>  4         0 MZC    4.79 Cousins via mother's sisters 
#>  5        30 FBC    8.82 Cousins via father's brothers
#>  6        30 FZC    8.24 Cousins via father's sisters 
#>  7        30 MBC    8.92 Cousins via mother's brothers
#>  8        30 MZC    8.87 Cousins via mother's sisters 
#>  9        60 FBC    5.27 Cousins via father's brothers
#> 10        60 FZC    4.16 Cousins via father's sisters 
#> 11        60 MBC    6.18 Cousins via mother's brothers
#> 12        60 MZC    5.04 Cousins via mother's sisters
```

### Plots

``` r
kin_2000$kin_summary %>%
  filter(kin %in% c("gm-m", "gm-p", "oa-m", "oa-p")) %>%
  rename_kin(sex = "2sex") %>%
  ggplot(aes(age_focal, count_living, colour = sex_kin)) +
  geom_line() +
  facet_wrap(~kin_label, scales = "free_y") +
  labs(x = "Age of Focal in 2000", y = "Expected number of living kin", colour = "Sex of kin")
```

<img src="man/figures/README-plot-1.png" alt="" width="100%" />

`plot_diagram()` draws the whole network for one age of Focal, with
circles for female and triangles for male kin, the mother’s side on the
left and the father’s side on the right:

``` r
kin_2000$kin_summary %>%
  filter(age_focal == 30) %>%
  select(kin, sex_kin, count = count_living) %>%
  plot_diagram(title = "Expected living kin of a woman aged 30, Pakistan 2000")
```

<img src="man/figures/README-diagram-1.png" alt="" width="100%" />

## Documentation

The vignette reproduces the example of the paper that describes the
method. [Read it
online](https://raw.githack.com/alburezg/DemoKinLineage/main/doc/lineage_kinship.html),
or open it in R:

``` r
vignette("lineage_kinship", package = "DemoKinLineage")
```

Every function and argument is documented in the help pages:

- `kin2sex_lineage()`: the main function, with the arguments and the
  output of `DemoKin::kin2sex()`
- `kin_time_invariant_2sex_lineage()` and
  `kin_time_variant_2sex_lineage()`: the time-invariant and time-varying
  models
- `timevarying_kin_2sex_lineage()`: one projection step of the
  time-varying model
- `build_matrices_2sex()`: the projection matrices
- `rename_kin()`: labels for the lineage codes
- `plot_diagram()`: the kinship diagram

## Contributors

- **Diego Alburez-Gutierrez** (Max Planck Institute for Demographic
  Research) developed the package.

The package builds on `DemoKin` and on the work of its contributors.

## Citation

Alburez-Gutierrez, Diego. (2026) DemoKinLineage: Kinship models by
maternal and paternal lineage. URL:
<https://github.com/alburezg/DemoKinLineage>.

## Get involved!

`DemoKinLineage` is under development. If you’re interested in
contributing, please get in touch, create an
[issue](https://github.com/alburezg/DemoKinLineage/issues), or submit a
pull request.

## License

This project is licensed under the MIT License - see the LICENSE file
for details.
