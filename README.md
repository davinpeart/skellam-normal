# skellam-normal

Three Stan models fitted to a count-difference measure, compared by posterior
predictive check.

The response is the difference between two counts — dipper head entries during
the CS minus head entries during the preceding Pre-CS interval — so it is an
integer on the whole line. In the analysed data it is negative in 5.5% of
observations, zero in 16.9%, and its variance is about 3.9 times its mean. A
Poisson cannot represent it: negative values fall outside the support, and the
overdispersion falls outside the one-parameter family. The three models are:

- **Gaussian** — normal likelihood, treats the response as continuous.
- **Skellam** — difference of two Poisson variables, the direct count-difference
  distribution.
- **Skellam-normal mixture** — Skellam likelihood with a per-observation latent
  mean drawn from a normal, adding overdispersion the Skellam alone cannot
  absorb.

All three carry a by-subject random intercept (non-centred) and share the same
fixed-effect design, `DS ~ 1 + Dose * cPhase`, built in R and passed in as a
design matrix.

## Files

| File | Contents |
| --- | --- |
| `skellam_normal_gaussian.R` | The analysis. Reads the data, builds the design matrix, compiles and fits the three models, draws the posterior predictive comparison. |
| `ppc_theme.R` | Plot theme and `bayesplot` colour scheme. Sourced by the analysis script. |
| `gaussian.stan` | Normal likelihood. |
| `skellam.stan` | Skellam likelihood. |
| `skellam_normal.stan` | Skellam-normal mixture. |
| `head_entries.xlsx` | The data. |

## Parameterisation

The Skellam is parameterised by mean `mu` and variance `phi` rather than by its
two Poisson rates, with

```
phi = sqrt(square(mu) + square(delta))
```

where `delta > 0`. This keeps `phi > |mu|`, which the Skellam requires, for every
value the sampler can propose, so no constraint has to be imposed after the fact.

A consequence used in `skellam_normal.stan`: the Bessel term in the Skellam log
density takes the argument `sqrt(square(phi) - square(mu))`, which under this
parameterisation is exactly `delta` — the same for every observation. Only the
integer order `abs(Y[n])` varies. The model therefore evaluates
`log_modified_bessel_first_kind(i, delta)` once for each `i` in `0:max(abs(Y))`
and indexes into that vector, rather than calling the Bessel function once per
observation. `skellam.stan` evaluates it inline.

## Data

`head_entries.xlsx` is session-level data, one row per subject per session:
415 rows, 30 subjects. From:

> Peart, D. et al. (2024). *Hormones and Behavior*, 162:105541.
> doi:[10.1016/j.yhbeh.2024.105541](https://doi.org/10.1016/j.yhbeh.2024.105541)

Also deposited at <https://osf.io/e4ufx/>.

| Column | Used | Meaning |
| --- | --- | --- |
| `Subject` | yes | Animal identifier, 30 in the file. Grouping factor for the random intercept. |
| `Sex` | retained | `F` / `M`. 19 females and 9 males after filtering. |
| `Dose` | yes | Dose level: `0`, `1`, `3.2`, `5.4`. Fixed effect. |
| `Phase` | yes | Estrous stage for females (`di` diestrus, `met` metestrus, `pro` proestrus, `est` estrus) and `M` for males, which occurs only when `Sex == "M"`. The script collapses it into `cPhase`: `di`/`met` to `MD`, `pro`/`est` to `PE`, `M` to `M`. `cPhase` is the fixed effect. |
| `PreCS` | retained | Head entries during the Pre-CS interval. Renamed `PR`. |
| `FirstCS` | retained | Head entries during the CS. Renamed `CS`. |
| `Elev` | yes | The difference score. Equals `FirstCS - PreCS` exactly, in every row of the file. Renamed `DS` and used as the response. Range -12 to 17. |
| `Total Activity` | retained | Locomotor count for the session. Renamed `LM`. |
| `Cycle` | retained | Recorded for the male subjects only, `NA` for females. Not used in the model. |
| `Date` | dropped | Dropped by `select()`. |
| `Box` | dropped | Dropped by `select()`. |

The script drops subjects `1170` and `1176`, leaving 397 rows from 28 subjects.
"Used" means the column enters the model; "retained" means it survives into the
analysis data frame but is not modelled.

## Running it

Requires R with `rstan`, `bayesplot`, `tidyverse`, `magrittr`, `readxl`, and
`patchwork`, and a working C++ toolchain for Stan.

```r
setwd("path/to/skellam-normal")
source("skellam_normal_gaussian.R")
```

Paths in the script are relative to the repository root, so run it from there.
Everything the script needs is in the repository. The three models compile on
first run; `rstan_options(auto_write = TRUE)` caches
the compiled models as `.rds` files next to the `.stan` sources, which are
gitignored.

Tested on R 4.5.3 with rstan 2.32.7 (StanHeaders 2.32.10). The Stan files
compile under stanc 2.39.0.

## Licence

MIT — see `LICENSE`. This covers the code; `head_entries.xlsx` is the published
dataset from the paper cited above and is redistributed here under the terms of
its OSF deposit.
