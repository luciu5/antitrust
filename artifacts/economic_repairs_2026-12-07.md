# Economic repairs after the documentation audit, 7 December 2026

The [documentation audit](documentation_audit_2026-12-07.md) identified incorrect welfare, concentration and market-definition results. This follow-up changes the calculations. Starting revision was `05e008b` on local master. The package inputs at `213eb51` retain version 0.99.43.9000.

## Results and interpretation

| Method | Earlier result | Correction and independent check |
| --- | --- | --- |
| Closed-market BLP CV | 1.023824 when every price rose by 0.10 for 100 consumers obliged to buy | 10.000000. Each draw's inclusive value uses the fitted outside option and active alternatives in each state. The weighted, heterogeneous test also checks different pre/post availability and nesting. The corresponding nonuniform audit example changes from −4.934033 to −35.45783. |
| Flat and nested CES CV at posted output prices | Monetary price derivatives 17.49999 and 27.34374 for a product with quantity 21.875 | Both forward differences are 21.87499. The Hicksian change is total baseline expenditure multiplied by the proportional change in the unit-expenditure index. The outside good enters at its own price. Independent finite-change and gradient tests check every product, nests, a non-unit outside price, and the percentage returned when spending is missing. |
| 2010 HMT and threshold | A coalition composed entirely of nonparty plants could pass. Exact equality failed. Plant count was used as product count. | The candidate must include a merging party. The price condition checks eligible candidate products, or one common Cournot price. The 2023 mode checks any candidate. Equality passes in either direction. Direct helpers also validate indices. Cournot conditions on active plant/product combinations, fixed rival output, and available plant capacity after other production. |
| Signed input HMT | Flat Logit returned 0 for both candidates in the audit fixture | −0.5544964 and −0.9305193, agreeing with independent maximization of buyer surplus at fixed rival rates. Positive benchmark rates admit proportional comparisons across zero. Nonpositive benchmarks produce missing proportions and a warning. If another eligible product passes, the market still passes. |
| Capacity and CES HMT | The capacity helper could fail to return output prices, mishandle infinite capacities, and overlook joint incentives at binding capacities. The CES helper used quantity shares when total units change with price. | Capacity Logit optimizes joint surplus using the inverse mapping from Logit weights to prices. This enforces all coalition capacities and permits other products' quantities to respond. In the reviewer's public output example the constrained prices are 5.439 and 6.432 and the 29% screen fails. Ordinary CES now uses expenditure shares divided by prices to recover physical sales per dollar. |
| AIDS HMT | An arbitrary candidate list could return a second, invalid subset of its already-selected changes. Outside prices and post-merger cost changes could enter the baseline screen. | Solve in candidate order against fixed baseline costs, retention and noncandidate prices. A regression uses products 3 and 1, in that order, and varies irrelevant post-merger inputs. |
| General Cournot HHI | 2600.890 under pre-merger ownership applied to post-merger shares | 3417.953 using post-merger owners. Fully owned multiplant firms enter once. The same ownership/control weighting as standalone HHI applies per market. Tests cover an already-concentrated baseline, two markets, quantity/revenue selection and partial ownership. |
| Nested CES singleton | Warning described a normalization to one | The message reports the zero stored for its unidentified elasticity. Fitted shares and parameter storage are covered by regression tests. |
| Diversion interpretation | Quantity, price-weighted units and own-revenue derivatives were previously confused in help | Their respective audit results are 0.3846154, 0.4230769 and 0.7372762. Finite differences check the established calculations, including AIDS budget-share and quantity diversion. |

The price and quantity equilibria used for ordinary merger simulations continue to use the established solvers. Signed Logit simulation results now retain their selected price domain for subsequent HMT calls. Input CES and second-score CES retain the historical price-index statistic. Interpreting conditional second-score prices as posted consumer prices would require a separate welfare derivation. The consumer expenditure result above applies to posted output prices. [Numerical replay](economic_repairs_2026-12-07/numbers.txt)

## Independent review and downstream exposure

A fresh reviewer examined the diff and differentiated CES coalition profit, evaluated fixed-utility expenditure at non-unit outside prices, aggregated plant shares independently, and solved binding-capacity input and output problems. The review led to a corrected capacity objective, a full-coalition positive-domain case, a physical-unit CES profit objective, product availability checks for Cournot plants, and a valid partial-ownership fixture. In the posted-price CES example, the independently measured marginal profit per unit of baseline spending was below 1.1e−7 in absolute value. In the closed positive-domain input-capacity example the minimum returned rate was machine epsilon and the implied shares matched the capacity allocation within 3e−17. The reviewer also checked this follow-up against the numerical output and the four saved deposit markets. Their corrections to the price-index precision statement and links to the tracked evidence are incorporated. No disagreement remained on the verified examples.

A separate agent traced the following research projects without editing their files.

| Repository and revision inspected | Exposure and action |
| --- | --- |
| `supreme_eff` `c46ee60` | The deposit study calls the two HMT helpers in `code/unilateral_blp_bootstrapped_pkg.R`. Its spatial test assumes zero-bounded rates. Four available open-market point estimates retained their 5% decisions and smallest passing coalitions on replay. Three had previously recorded at least one rate at zero. Recompute the HMT levels, hypothetical-monopsonist welfare and coalition searches from the bootstrap draws used by the paper before updating the table in `output/blp_summary.Rmd`. The ordinary merger CV on these open BLP fits has a different interpretation. |
| `mergerBayes` `c07472e` | The deterministic replication-101 merger and tariff policies use ordinary open Logit; the tariff path reaches CV through `trade::tariff_welfare`. Both candidate price indices agree within 1e−10 with their saved values. The corresponding price effects round to 4.669886% and 7.339394%. Monetary consumer changes matched the pinned calculations. Both runs emitted the same existing solver warning. Three manifests check the exact installed antitrust code digest. Keep the historical manifests with their pins and generate new deterministic validation records if adopting this revision. No posterior refit was indicated. |
| `hhiperform` `5b96051` | The paper's 9,160 saved rows cover 2,290 open ordinary-Logit markets across four conduct models. Its main analysis calls standalone HHI with explicit owners. Both HHI columns were reproduced exactly in all 2,290 markets. An older `code/banksims/RunSims.Rmd` calls HMT; regenerate those screening columns if reusing that analysis. |

| Saved deposit market | Cached hypothetical-monopsonist CV, millions | Corrected CV, millions |
| --- | ---: | ---: |
| Philadelphia | 1,078.36 | 3,858.91 |
| Lexington | 60.95 | 107.83 |
| Nashville | 819.01 | 870.98 |
| Phillipsburg | 221.80 | 221.80 |

Values use each fitted model's monetary units. The available point estimates cannot certify the published bootstrap columns. For Lexington, independently optimizing plausible signed rates reproduced the change in welfare and the decision. [Candidate replay for all four saved fits](economic_repairs_2026-12-07/downstream-replay.txt)

## Reproduction and verification

The welfare commit is `97045d1`, HMT and diversion tests `2821a54`, Cournot HHI `21b5c05`, the singleton convention `a2fd151`, and practitioner guidance `ed29dbc`. The first package check at `ed29dbc` flagged unqualified S4 inheritance checks. Revision `213eb51` uses explicit methods namespace references. The first staged website omitted the linked repository-only test audit; the release website is built from a complete Git archive. The historical audit, package version and unrelated local files were preserved.

The four focused regression files are in `tests/testthat` under `test-welfare-expenditure.R`, `test-hmt-coalitions.R`, `test-cournot-concentration.R`, and `test-diversion-valuation.R`. The audit's independent numerical script runs against the installed candidate with its two intentionally ineligible 2010 calls caught as expected errors. All other errors propagate. The replay and downstream checks above used the economic code at `ed29dbc`; the only subsequent R changes qualify five S4 inheritance calls.

### Final local validation

| Check | Result at `213eb51` |
| --- | --- |
| Environment and build | Ubuntu 22.04, R 4.6.2, roxygen2 8.0.0, pkgdown 2.2.1. All 87 installed Rd sources matched the staging regeneration apart from line endings. Source build with the three HTML vignettes took 48.64 s. The tarball is 517,229 bytes, SHA-256 `bc87222991ddd8267252cde005c0e0be51bfcf0c5aadf5bb4a60df90c253afbf`. Checked R, help and test sources inside it against the checkout and verified the absence of repository audit artifacts. [Build](economic_repairs_2026-12-07/build.txt) |
| Tests | Fast QA passed 1,913 expectations, versus 1,832 in the documentation audit. The runner captured 87 warnings, including the previously recorded capacity-equilibrium solver termination code 2. Ordinary check tests reported 1,707 passes, zero failures, 128 warnings and 78 skips. Four additional warnings relative to baseline concern intentionally identical owners in the two BLP welfare fixtures. The 77 focused expectations passed. Existing numerical tolerances and warning classifications were retained. Extended and nightly tiers were not run. [Fast QA](economic_repairs_2026-12-07/fast-qa.md) |
| Examples and articles | All 28 example topics executed, including conditional examples, in 4.582 s, versus 4.085 s in the documentation audit. Independent R processes rendered Workflow in 2.51 s, Models in 27.80 s and Architecture in 1.79 s. These wall times include interpreter startup and concurrent work. |
| Website | Complete local pkgdown build in 79.40 s. The checker verified 99 HTML pages with zero unresolved local links and 157 equations rendered by KaTeX. The local installed `trade` package emitted its import replacement warning for `simulate` during the site build. No website was published. [Inspection](economic_repairs_2026-12-07/site-inspection.txt) |
| Package checks | Ordinary source-tarball check, including manual, tests, examples and rebuilt vignettes, returned **Status: OK** in 123.94 s. With remote incoming queries disabled, the CRAN-style check returned **0 errors, 0 warnings and 3 notes** in 131.42 s. The notes concern development version/Date, remote clock verification, and unavailable HTML Tidy/R V8 manual validation. These are the same categories recorded in the documentation audit. [Ordinary check](economic_repairs_2026-12-07/standard-check.txt) · [Local CRAN-style check](economic_repairs_2026-12-07/local-cran-check.txt) |
| Outstanding certification | The unmodified `--as-cran` run and the network-permitted retry stopped when the CRAN incoming index hostname failed to resolve. Windows and macOS certification remain outstanding. No CRAN submission or version change was made. [Incoming attempt](economic_repairs_2026-12-07/incoming-attempt.txt) |

The following shell commands identify the tested inputs and main verification entry points. The site used the existing integrity-checked pkgdown cache described in the documentation audit.

```sh
repo=/mnt/d/Projects/antitrust
qa=/tmp/antitrust-econ-fixes
export TZ=America/New_York
cd "$repo"
git archive 213eb51 | tar -C "$qa/release" -xf -
R CMD INSTALL -l "$qa/release-lib" "$qa/release"
(cd "$qa/releasebuild" && R CMD build ../release)
tarball="$qa/releasebuild/antitrust_0.99.43.9000.tar.gz"
(cd "$qa/release-check" && R CMD check "$tarball")
(cd "$qa/release-offline" && _R_CHECK_CRAN_INCOMING_REMOTE_=false R CMD check --as-cran "$tarball")
(cd "$qa/release-incoming" && R CMD check --as-cran "$tarball")
Rscript --vanilla ai/package_audit/run_qa.R . "$qa/release-qa"
export R_LIBS="$qa/release-lib"
for article in Workflow Models Architecture; do
  Rscript --vanilla -e 'a <- commandArgs(TRUE); rmarkdown::render(a[1], output_dir=a[2], intermediates_dir=tempdir(), quiet=TRUE)' "$qa/release/vignettes/$article.Rmd" "$qa/release-html"
done
(cd "$qa/release" && XDG_CACHE_HOME=/tmp/antitrust-docs-U0O9MO/cache Rscript --vanilla -e 'pkgdown::build_site(install=FALSE, new_process=FALSE, preview=FALSE, override=list(destination="/tmp/antitrust-econ-fixes/release-site"))')
python3 artifacts/documentation_2026-12-07/inspect-html.py "$qa/release-site" /usr/share/R/doc/html/katex/katex.js
```
