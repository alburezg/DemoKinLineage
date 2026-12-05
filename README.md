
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

A lineage code is the DemoKin code followed by a hyphen and one letter
per intermediate relative, read from Focal outwards: `m` for a link
through a female relative, `p` for a link through a male relative. So
`gm-m` are the mother’s parents, `gm-p` the father’s parents, and
`coa-mp` the children of the mother’s older brothers. The sex of the kin
is given by the column `sex_kin`, as in DemoKin. The 32 codes are listed
in the data set `demokin_lineage_codes`.

Here’s a basic example of how to use DemoKinLineage:

``` r
# Run a two-sex time-varying kinship model with rates for Pakistan, 1950-2023
kin_results <- kin2sex_lineage(
  pf = pak_pf, pm = pak_pm,   # Survival probabilities, women and men
  ff = pak_ff, fm = pak_fm,   # Fertility rates, women and men
  nf = pak_nf, nm = pak_nm,   # Population, for the ages of parents at birth
  output_period = 2000,       # Kin of women of all ages in the year 2000
  output_kin = c("gm-m", "gm-p", "oa-m", "oa-p", "ya-m", "ya-p")
)

# Visualize the expected number of living relatives by age
kin_results$kin_summary %>%
  ggplot2::ggplot(ggplot2::aes(age_focal, count_living, colour = sex_kin)) +
  ggplot2::geom_line() +
  ggplot2::facet_wrap(~kin, scales = "free_y") +
  ggplot2::labs(
    title = "Expected number of living relatives by age and lineage",
    x = "Age of focal individual",
    y = "Number of relatives",
    colour = "Sex of kin"
  )
```

<img src="man/figures/README-usage-1.png" alt="" width="100%" />

The whole kin network of a focal person of a given age can be drawn as a
kinship diagram, with circles for female and triangles for male kin, the
mother’s side on the left and the father’s side on the right:

``` r
all_kin <- kin2sex_lineage(pak_pf, pak_pm, pak_ff, pak_fm,
                           nf = pak_nf, nm = pak_nm, output_period = 2000)
#> Running kinship model...
#>  Preparing output...
#> Assuming stable population before 1950.

all_kin$kin_summary %>%
  dplyr::filter(age_focal == 30) %>%
  dplyr::select(kin, sex_kin, count = count_living) %>%
  plot_diagram(title = "Expected living kin of a woman aged 30, Pakistan 2000")
```

<img src="man/figures/README-diagram-1.png" alt="" width="100%" />

## Documentation

The vignette goes through the lineage codes, the data, the kinship
diagram, and the grandparents, aunts and uncles by lineage:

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
