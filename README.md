# antitrust

Would a new product offset the price increase from a horizontal merger?
How much would marginal costs have to fall to leave buyers as well off?

`antitrust` lets you compare counterfactuals against the same baseline market.
Change ownership or marginal costs, add or remove products, or reposition a
product by changing its attractiveness to buyers. Compare the results when
firms set prices, choose quantities, or bid for contracts. The available
changes depend on the model.

## Installation

In a fresh R session, install from [R-universe](https://oligopod.r-universe.dev/packages).

```r
install.packages("antitrust", repos = c(
  oligopod = "https://oligopod.r-universe.dev",
  CRAN = "https://cloud.r-project.org"
))
```

For the CRAN release, use `install.packages("antitrust")`.

Start with the [workflow guide](https://oligopod.github.io/antitrust/articles/Workflow.html)
or browse the [package reference](https://oligopod.github.io/antitrust/reference/index.html).
To read the guides for your installed version, run `vignette(package = "antitrust")`.

The fitted examples below require version 1.0 or later. For
`checkEquilibrium()`, use version 1.0.1 or later. If your CRAN version
predates the feature you need, you can use the
[direct constructor](#direct-constructor) or install the development
version in a fresh session.

```r
install.packages("remotes")
remotes::install_github("oligopod/antitrust")
```

The [documentation site](https://oligopod.github.io/antitrust/) follows
the development branch. To build those guides locally, install Pandoc
(included with RStudio) and run

```r
install.packages(c("knitr", "bookdown", "rmarkdown"))
remotes::install_github("oligopod/antitrust", build_vignettes = TRUE, force = TRUE)
```

If you are installing several companion packages together, the
[shared installer](https://github.com/oligopod/ioverse)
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

### Compare scenarios

For several named results, `compare()` shows final price **levels** by default.
Request `reference = "initial"` for percentage changes from each baseline.
For a path, `reference = "previous"` isolates each step. A Paasche comparison
can be missing after entry because the new product has no earlier price.

```r
savings <- antitrust::simulate(fit, antitrust::counterfactual(
  ownership = c("A", "A", "C"), costs = c(0, -.10, 0)))
antitrust::compare(merger = result, efficiencies = savings,
                   reference = "initial", outcomes = "price")
```

### Direct constructor

The direct constructor also works with version 0.99.33. It fits the same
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

These examples require antitrust version 1.0 or later. Run
`library(antitrust)` before trying them.
Each help page documents the inputs and the proposed transaction.

| Example | Question |
| --- | --- |
| `example(beer)` | Why does Bud's price rise more than Old Style's when their owners merge? |
| `example(procurement)` | What can one supplier's known cost tell us about the other bidders? |
| `example(pnb)` | How do calibrated input markdowns inform the deposit-rate effects of PNB acquiring Girard? |

Two further examples require antitrust 1.0.1.9012 or later.
`example(inBev)` compares a Logit simulation with published beer price
predictions using model-implied price indices. `example(archCoal)` shows
how two demand elasticities affect a Cournot merger with a mine divestiture.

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

Use `supportedModels()` to check which changes a model accepts and what
`validation` and `full_check` cover. For a sequence, run
`checkEquilibrium(path)` to inspect the baseline and every step.

For homogeneous Cournot and Stackelberg, `quantity_kkt` checks physical
marginal costs, including at zero output and binding capacity. Stackelberg
leaders anticipate how followers jointly adjust their output. See
`?cournot` for a three-plant merger example.

## Documentation and migration

- [Workflow](https://oligopod.github.io/antitrust/articles/Workflow.html) follows one market from observed margins to
  prices, diversion, welfare, HMT and efficiency sensitivity. Its migration
  section maps older constructors, `sim()`, and relocated functions.
- [Economic models](https://oligopod.github.io/antitrust/articles/Models.html) explains demand and conduct,
  identification, BLP integration, and model-specific welfare and screening.
- [Monte Carlo experiments](https://oligopod.github.io/antitrust/articles/MonteCarlo.html)
  examines how market structure, cost savings and product quality affect
  consumer welfare across simulated mergers.
- [Architecture](https://oligopod.github.io/antitrust/articles/Architecture.html) describes fitted objects,
  sequential paths, result dispatch, and the extension interface.

Use `help("antitrust", package = "antitrust")` for the package overview and
`browseVignettes("antitrust")` after installing the vignettes.

## Companion packages

| Package | Scope |
| --- | --- |
| [coordination](https://github.com/oligopod/coordination) | Price leadership, role games and repeated-game incentives, including grim trigger |
| [vertical](https://github.com/oligopod/vertical) | Linked-market and vertical bargaining |
| [trade](https://github.com/oligopod/trade) | Tariffs and quotas applied to fitted market models |
| [financial](https://github.com/oligopod/financial) | Financial structure, limited liability and liquidity |
| [antitrustBayes](https://github.com/oligopod/antitrustBayes) | Posterior simulation and inference |
| [competitiontoolbox](https://github.com/oligopod/competitiontoolbox) | Shiny interface and exportable R scripts |

`competitiontoolbox::ct_shiny()` replaces the deprecated
`antitrust::antitrust_shiny()`. `vertical::vertical.barg()` replaces the
defunct `antitrust::vertical.barg()` wrapper. Use
`coordination::calcProducerSurplusGrimTrigger()` for grim-trigger analysis.

## Bug reports and fixes

Include a runnable R example, the result you expected, and your package and R
versions. [GitHub Issues](https://github.com/oligopod/antitrust/issues)

Link a fix to its issue with `Fixes #123` in the pull request description.
GitHub closes the issue when the pull request merges into `master`.

Contributor tests and extended numerical tiers are described in the
[test audit](https://github.com/oligopod/antitrust/blob/master/TEST_SUITE_AUDIT.md).
