# antitrust

Estimate demand and simulate horizontal and vertical mergers using the original model constructors. This example reports percentage price changes when A acquires B.

```r
fit <- antitrust::logit(
  prices = c(2, 2.2, 2.5), shares = c(.35, .25, .20),
  margins = c(.40, .35, .30), ownerPre = c("A", "B", "C"),
  ownerPost = c("A", "A", "C"), insideSize = 100
)
100 * antitrust::calcPriceDelta(fit)
```

## Installation

The published version is available with `install.packages("antitrust")`. To install this maintenance branch from GitHub, start a fresh R session and run

```r
install.packages("remotes")
remotes::install_github("luciu5/antitrust@legacy", upgrade = "never")
```

To install the reference manual too, install Pandoc and the R packages
`knitr`, `rmarkdown` and `bookdown`, then add `build_vignettes = TRUE`
to the final `install_github()` call. Open it with `vignette("Reference", package = "antitrust")`.

The [legacy branch](https://github.com/luciu5/antitrust/tree/legacy) maintains the original interface.
The [development branch](https://github.com/luciu5/antitrust/tree/master) contains the next generation of the package.

[Release notes](NEWS.md) · [Report a bug](https://github.com/luciu5/antitrust/issues)

Include a small reproducible example, the result you expected and the output of `sessionInfo()`.
