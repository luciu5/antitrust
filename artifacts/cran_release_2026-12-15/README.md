# antitrust 1.0.1 release checks, December 15, 2026

The working tree based on `cd1055b` passed the local package check. Two
release items remain open. Run the incoming checks with network access
and coordinate the vertical vignette migration with the mergersim maintainer.

## Package check

On Ubuntu 22.04.5 with R 4.6.2, the following check of the built source
archive reported zero errors, zero warnings and one note about verifying the
system clock. Examples, tests, all four vignette rebuilds and both PDF and
HTML manuals passed. The archive lists Michael Sandfort as a contributor.

```sh
_R_CHECK_CRAN_INCOMING_REMOTE_=false R CMD check --as-cran antitrust_1.0.1.tar.gz
```

The online attempt stopped at the CRAN incoming index because DNS could
not resolve the hostname. The local check also lacked live repository
indexes. Repeat without the environment override on the release archive.

The checked archive's SHA-256 was
`ec85c64277f0a1e75e7529cdea9d33060ab9ca74553a827fa21d7beacfc58461`.

The fast test suite passed 1,938 expectations, up from 1,917 on
`cd1055b`. Both runs skipped 75 tests and emitted the same 77 test-level
warnings, compared by test name, file and message. The extended synthetic
QA run passed 2,239 expectations. Its one unclassified warning concerned
solver convergence in the capacity-constrained Logit input-rate test.
That test checks the price-domain error, capacity bounds and first-order
conditions. The solver warning remains visible for review.

## Downstream checks

The default downstream suites used the candidate antitrust installation.
Counts refer to expectations. All four runs had zero failures and errors.

| Package | Source | Passed | Skipped | Warnings |
| --- | --- | ---: | ---: | ---: |
| trade 0.8.6 | CRAN mirror | 68 | 0 | 0 |
| trade 0.9.1 | `1022e17` | 1,251 | 8 | 69 |
| coordination 0.1.1 | `0ae845f` | 1,109 | 0 | 0 |
| vertical 0.3.0 | `2726913` | 1,217 | 0 | 0 |

The trade development suite produced the same warnings and skips with
antitrust at `cd1055b`. All eight skips belong to extended or nightly tests.
The current vertical suite includes the corrected shadow-value assertion.

## Proposed mergersim 0.2.0 patch

The demand calibration and horizontal merger vignette scripts ran on both
`cd1055b` and the candidate. Both failed the vertical vignette at the call
to the defunct `antitrust::vertical.barg()`. The [patch](mergersim-0.2.0.patch)
targets `vignettes/vertical-merger-simulations.Rmd` in the
[CRAN mirror](https://github.com/cran/mergersim), Git blob
`bdbfb58918f61de6c5a3e476ac9fb95fc87e517a`.
It has only been applied to a temporary copy.

From the root of the mergersim 0.2.0 source tree, set `PATCH` to the
absolute path of the downloaded patch and run

```sh
git apply --check "$PATCH"
git apply "$PATCH"
Rscript -e 'rmarkdown::render("vignettes/vertical-merger-simulations.Rmd")'
```

The patched vignette runs the optional comparison automatically with
antitrust 0.99.33. For antitrust 1.0 and later it shows the interactive
call using the separate vertical package. This keeps vertical optional.
The vignette rendered with both 0.99.33 and 1.0.1. With 1.0.1 and no
vertical installed, both rendering and running the extracted R code passed.
The original and patched scripts each emitted 15 solver warnings about
initial values already satisfying convergence tolerance.

With seed 1949, the explicit comparison using vertical 0.3.0 and antitrust
1.0.1 matched the six fractional retail price changes obtained using
antitrust 0.99.33 to a maximum absolute difference of `8.37e-11`.
