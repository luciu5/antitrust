# antitrust

`antitrust` calibrates structural demand and cost models from market observations
and simulates mergers and other changes to competition. It also provides
welfare, market definition, unilateral-effects screens, and synthetic markets.

## Installation

Install the published 0.99.33 release from CRAN. Its help pages and direct model
constructors are available from R.

```r
install.packages("antitrust")
help(package = "antitrust")
```

The development examples below use `calibrate()`, `counterfactual()`, and
`simulate()`. Install development version 0.99.43.9000 from the maintained repository
to use this workflow. For guides rendered and installed with the package,
install `knitr` and `rmarkdown`, have Pandoc available, and use
`build_vignettes = TRUE`.

```r
install.packages("remotes")
remotes::install_github("luciu5/antitrust")
```

The [shared iovrse installer](https://github.com/luciu5/competitiontoolbox/blob/master/tools/install_iovrse.R)
installs required dependencies and the selected compatible packages. In a
fresh R session use the following commands when installing the companion stack.

```r
source(url("https://raw.githubusercontent.com/luciu5/competitiontoolbox/master/tools/install_iovrse.R"))
install_iovrse(packages = "antitrust")
```

Use `install_iovrse()` for the full cohort.

## Simulate a merger

Three single-product firms sell to consumers with a 20% outside share.
Under Logit demand and Bertrand competition the observed product prices,
quantity shares and proportional margins inform demand and cost calibration.

```r
fit <- antitrust::calibrate(
  "logit", "bertrand",
  prices = c(2, 2.2, 2.5), shares = c(.35, .25, .20),
  margins = c(.40, .35, .30), ownerPre = c("A", "B", "C"),
  insideSize = 100
)
merger <- antitrust::counterfactual(ownership = c("A", "A", "C"))
result <- antitrust::simulate(fit, merger)
100 * antitrust::calcPriceDelta(result)
```

To evaluate efficiencies, pass `costs = c(0, -.10, 0)` with the merger
ownership in `counterfactual()`. Repeat `simulate(fit, ...)` to solve
independent proposals from the same fitted baseline. Use `add_step()` for
successive changes and `result_at()` to inspect their equilibria.
With CRAN 0.99.33, the corresponding direct call fits the observed market
and solves the ownership change at once.

```r
result <- antitrust::logit(
  prices = c(2, 2.2, 2.5), shares = c(.35, .25, .20),
  margins = c(.40, .35, .30), ownerPre = c("A", "B", "C"),
  ownerPost = c("A", "A", "C"), insideSize = 100
)
100 * antitrust::calcPriceDelta(result)
```

## Choose a model and inspect results

```r
antitrust::supportedModels()[c("demand", "conduct", "variant",
                              "calibrate", "specify", "simulate")]
```

The registry lists complete models. Demand includes Logit, CES, their
nested versions, BLP, Linear, LogLin, and AIDS/PCAIDS. The conduct column
distinguishes Bertrand, Cournot, Stackelberg, monopolistic competition,
auctions, and bargaining where implemented.

| Task | Public interface |
| --- | --- |
| Recover demand and costs from observations | `calibrate()` |
| Supply identified structural parameters | `specify()` |
| Refit after changing an observed input | `update()` |
| Carry portable primitives to a registered target model | `respecify()` and `model_transition()` |
| Check fitted moments and inspect counterfactual results | `calcDiagnostics()`, `calcShares()`, `elast()`, `diversion()`, `CV()`, `summary()` |
| Construct and realize a synthetic market | `synthetic_market()`, `fake_market()`, `realize_market()` |

## Documentation and migration

- [Workflow](https://github.com/luciu5/antitrust/blob/master/vignettes/Workflow.Rmd) follows one market from observed margins to
  prices, diversion, welfare, HMT and efficiency sensitivity. Its migration
  section maps older constructors, `sim()`, and relocated functions.
- [Economic models](https://github.com/luciu5/antitrust/blob/master/vignettes/Models.Rmd) explains demand and conduct,
  identification, BLP integration, and model-specific welfare and screening.
- [Architecture](https://github.com/luciu5/antitrust/blob/master/vignettes/Architecture.Rmd) describes fitted objects,
  sequential paths, result dispatch, and the extension interface.

Use `help("antitrust", package = "antitrust")` for the package overview and
`browseVignettes("antitrust")` when the development vignettes were installed.
The [CRAN package page](https://cran.r-project.org/package=antitrust) describes
the published release. The current guides and lifecycle help describe the
development source shown here.

## Companion packages

| Package | Scope |
| --- | --- |
| [coordination](https://github.com/luciu5/coordination) | Price leadership, role games and repeated-game incentives, including grim trigger |
| [vertical](https://github.com/luciu5/vertical) | Linked-market and vertical bargaining |
| [trade](https://github.com/luciu5/trade) | Tariffs and quotas applied to fitted market models |
| [financial](https://github.com/luciu5/financial) | Financial structure, limited liability and liquidity |
| [antitrustBayes](https://github.com/luciu5/antitrustBayes) | Posterior simulation and inference |
| [competitiontoolbox](https://github.com/luciu5/competitiontoolbox) | Shiny interface and exportable R scripts |

`competitiontoolbox::ct_shiny()` replaces the deprecated
`antitrust::antitrust_shiny()`. `vertical::vertical.barg()` replaces the
defunct wrapper in this development version. Use
`coordination::calcProducerSurplusGrimTrigger()` for grim-trigger analysis.

Contributor tests and extended numerical tiers are described in the
[test audit](TEST_SUITE_AUDIT.md).
