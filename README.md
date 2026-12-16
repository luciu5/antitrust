# antitrust

`antitrust` is a suite of tools for assessing the implications of horizontal
mergers. The package calibrates supply and demand models from market
observations and simulates the effects of a merger in different strategic
environments. For example, an analyst can compare what buyers would pay if
firms set prices, chose quantities, or bid for a contract. When the available
data are too limited for a full simulation, measures of diversion, pricing
pressure and compensating marginal cost reductions can still help evaluate
the likely effects of common ownership.

## Where to start

Run your first merger in [Workflow](https://github.com/luciu5/antitrust/blob/master/vignettes/Workflow.Rmd),
compare theory and conduct in [Models](https://github.com/luciu5/antitrust/blob/master/vignettes/Models.Rmd),
design [Monte Carlo experiments](https://github.com/luciu5/antitrust/blob/master/vignettes/MonteCarlo.Rmd),
or learn to extend the package in [Architecture](https://github.com/luciu5/antitrust/blob/master/vignettes/Architecture.Rmd).
The [R-universe package page](https://luciu5.r-universe.dev/antitrust) has the
rendered guides and the source revision used to build them.

## Installation

The fitted examples require **antitrust 1.0 or later**. For
`checkEquilibrium()` and the current development version of `trade`, use
**1.0.1 or later**. To follow this README while CRAN still has 0.99.33,
install from GitHub in a fresh R session.

```r
install.packages("remotes")
remotes::install_github("luciu5/antitrust")
packageVersion("antitrust")
```

Read the [four rendered guides](https://luciu5.r-universe.dev/antitrust#articles)
online and check the version shown there. To install from GitHub with
all four guides available from R, install the rendering dependencies and
request the vignettes. RStudio includes Pandoc. In another R session, check
that `rmarkdown::pandoc_available()` returns `TRUE` before installing.

```r
install.packages(c("remotes", "knitr", "bookdown", "rmarkdown"))
remotes::install_github("luciu5/antitrust", build_vignettes = TRUE)
vignette(package = "antitrust")
```

If you previously installed the same GitHub revision without the guides,
add `force = TRUE` to `install_github()` to rebuild it.

If you are working from a local checkout, an ordinary development install
can skip vignette generation and leave the installed index empty. From the
project directory, build and install the checkout with the guides explicitly.

```r
devtools::install(build = TRUE, build_vignettes = TRUE)
vignette(package = "antitrust")
```

The index should list `Architecture`, `Models`, `MonteCarlo` and `Workflow`.
If the checkout contains a local R-devel build, use a clean checkout for
this command. Some versions of `R CMD build` copy the source directory before
applying `.Rbuildignore`.

For the published release and the direct constructor example below, use
`install.packages("antitrust")`.

If you are installing several companion packages together, the
[shared installer](https://github.com/luciu5/competitiontoolbox/blob/master/tools/install_iovrse.R)
also supports installing a compatible set.

## Simulate a merger

Suppose A buys B in a market with three single-product firms. The firms
sell to 80% of potential buyers and the rest choose the outside option.
Under Logit demand, some customers who leave A when its price rises switch
to B. Once A owns both products it earns a margin on those sales. The
following comparison lets all firms set prices again under Bertrand
competition.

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

Prices rise by about 11% for A, 16% for B and 2% for the independent
rival. To see whether these increases persist if B becomes cheaper to
supply, repeat the ownership change from `fit` with
`costs = c(0, -.10, 0)` in the counterfactual. This represents a 10%
reduction in B's marginal cost.

With CRAN 0.99.33, the following direct constructor fits the same observed
market and solves the merger in one call.

```r
result <- antitrust::logit(
  prices = c(2, 2.2, 2.5), shares = c(.35, .25, .20),
  margins = c(.40, .35, .30), ownerPre = c("A", "B", "C"),
  ownerPost = c("A", "A", "C"), insideSize = 100
)
100 * antitrust::calcPriceDelta(result)
```

## Explore the example markets

After loading `library(antitrust)` in version 1.0, run any example below.
Each help page documents the inputs and the proposed transaction.

| Example | Question |
| --- | --- |
| `example(beer)` | Why does Bud's price rise more than Old Style's when their owners merge? |
| `example(procurement)` | What can one supplier's known cost tell us about the other bidders? |
| `example(pnb)` | What happens to deposit rates when two banks merge? |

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
| Check stored equilibria, including optional portfolio gradients and curvature | `checkEquilibrium(result, level = "full")` |
| Check fitted moments and inspect counterfactual results | `calcDiagnostics()`, `calcShares()`, `elast()`, `diversion()`, `CV()`, `summary()` |
| Construct and realize a synthetic market | `synthetic_market()`, `fake_market()`, `realize_market()` |
| Repeat an experiment across markets | `simulate_markets()` |

## Documentation and migration

- [Workflow](https://github.com/luciu5/antitrust/blob/master/vignettes/Workflow.Rmd) follows one market from observed margins to
  prices, diversion, welfare, HMT and efficiency sensitivity. Its migration
  section maps older constructors, `sim()`, and relocated functions.
- [Economic models](https://github.com/luciu5/antitrust/blob/master/vignettes/Models.Rmd) explains demand and conduct,
  identification, BLP integration, and model-specific welfare and screening.
- [Monte Carlo experiments](https://github.com/luciu5/antitrust/blob/master/vignettes/MonteCarlo.Rmd)
  examines how market structure, cost savings and product quality affect
  consumer welfare across simulated mergers.
- [Architecture](https://github.com/luciu5/antitrust/blob/master/vignettes/Architecture.Rmd) describes fitted objects,
  sequential paths, result dispatch, and the extension interface.

Use `help("antitrust", package = "antitrust")` for the package overview and
`browseVignettes("antitrust")` after installing the vignettes.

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
defunct `antitrust::vertical.barg()` wrapper. Use
`coordination::calcProducerSurplusGrimTrigger()` for grim-trigger analysis.

## Bug reports and fixes

Include a runnable R example, the result you expected, and your package and R
versions. [GitHub Issues](https://github.com/luciu5/antitrust/issues)

Link a fix to its issue with `Fixes #123` in the pull request description.
GitHub closes the issue when the pull request merges into `master`.

Contributor tests and extended numerical tiers are described in the
[test audit](TEST_SUITE_AUDIT.md).
