# Documentation audit for the next CRAN release

## Executive summary

A practitioner could run the original merger tutorial, but several help pages
would lead them to use the wrong share, margin, welfare unit or screening
criterion. The revised tutorial carries one merger through price effects,
consumer compensation, producer surplus, pricing pressure, market definition
and efficiency sensitivity. The models guide now connects identifying
observations to equilibrium conditions and compares four conduct assumptions
on one market. The reference and migration material give the input conventions
for reproducing those calculations.

The audit reproduced limitations in market-definition, concentration and
welfare methods. Of particular consequence, monetary CV for certain CES and
closed-market BLP applications fails independent welfare identities. The help
now identifies those cases. Their economic implementation requires separate
release decisions.

## Scope and baselines

This audit covers development version **0.99.43.9000** on `master`, starting
at `45eec86`. The comparison is the published **0.99.33** release dated
2026-08-26, represented locally by `antitrust_0.99.33.tar.gz` and in Git by
`3a83318`. The development package version and date were left at their
existing values. The task changed explanatory sources, generated help, the
website configuration, package-build exclusions, and one unused Suggested
dependency. The package's model definitions, first-order conditions,
solvers and callable interfaces were outside the change scope.
[Published package](https://cran.r-project.org/package=antitrust),
[published reference manual](https://cran.r-project.org/web/packages/antitrust/refman/antitrust.html),
[published DESCRIPTION mirror](https://raw.githubusercontent.com/cran/antitrust/master/DESCRIPTION).

The documentation baseline included three active vignettes, their shared
bibliography, 87 reference pages (one manual), the README, NEWS, CRAN
comments and pkgdown configuration. The review also used `AGENTS.md`,
`ARCHITECTURE.md`, `TEST_SUITE_AUDIT.md`, `ai/package_audit/audit_report.md`,
the prior [vignette reorganization report](vignette_reorganization_report.md),
the [structural migration report](refactor_migration_report.md), the
[cohort practitioner review](../doc/iovrse_vignette_implementation_20261109.md),
the BLP integration report and the historical
`origin/legacy:vignettes/Reference.Rmd` at `e6ca9d5`. Its Git blob
`9fe062ecdb288e953a6e828ab20035968a14b96f` also appears at `3d11eff^`. The package source, S4 method
definitions and economic fixtures determine current behavior.

| Surface | Inventory and disposition |
| --- | --- |
| Public functions, methods and classes | CRAN namespace had 40 function exports, 33 class exports and 39 method exports. The development namespace has 76 function exports, 48 class exports, 48 method exports and seven S3 registrations. The removed economic export is the grim-trigger method. The functions for lifecycle, paths, synthetic markets, additional conduct models and BLP diagnostics are development interfaces. |
| Namespace-to-help crosswalk | The initial development reference indexed 467 unique aliases, covering package-specific exports and registrations. Base graphics/methods generics `plot`, `show` and `summary` are documented via their package-specific dispatch topics. The standalone `upp.bertrand` and `cmcr.bertrand` page previously owned the unqualified generic aliases. Those aliases now point to the method pages. `setRetention.Rd` remains the deliberately hand-maintained page. |
| Model support | The registry includes 40 calibrated and simulatable model rows, of which 23 support supplied specification. It tracks complete demand/conduct/variant combinations and the observed-synthetic inversion route. Registered transitions and family-specific counterfactual fields have additional constraints. |
| Current vignettes | Workflow carries the retail example through identification, equilibrium, welfare and scenarios. Models supplies equations, inputs, numerical integration and conduct sensitivity. Architecture documents the S4 object and extension boundaries. The three active vignette IDs, including the GUI's Workflow target, remain stable. |
| Reference and examples | References group constructors, outcomes, screening, lifecycle, integration and extension hooks. Existing diverse examples are retained where informative. CES, second-score Logit, and Logit bargaining examples now use small compatible or rounded moments after baseline examples exposed convergence or negative-cost warnings. The three AIDS routes use explicit price and nesting starts. A direct replay leaves the caller’s RNG state intact. |
| Release surfaces | README distinguishes CRAN and development installs, links the three guides and maps companion packages. NEWS identifies development behavior and migration. CRAN comments describe preparation. The pkgdown index assigns the full reference inventory to nine groups. Build exclusions keep repository-local and audit files out of source bundles. |

## Findings and dispositions

Severity reflects likely impact on interpretation or reproducibility.
**Resolved** indicates a correction to the documentation. **Documented
limit** indicates an implementation issue retained for separate review.

| Location and original issue | Severity | Verification | Resolution, economic impact and status |
| --- | --- | --- | --- |
| `Diversion-Methods` and former Reference formulas gave incompatible defaults or treated price-weighted quantity diversion as a revenue derivative. | High | Dispatch defaults and finite differences on the Workflow market. Product 1 to 2 is .3846154 in quantity, .4230769 price-weighted, and .7372762 using actual revenue derivatives. | Define rows as origins, columns as destinations, and diagonal as −1 when defined. Explicitly distinguish quantity, prevailing-price valuation and derivatives of own revenue. Avoids applying the wrong recapture rate in a merger screen. Resolved. |
| AIDS `diversion()` and `diversionHypoMon()` help misstated quantity versus budget-share diversion. | High | Compare calibrated slopes with direct finite differences of budget shares. The default slope ratio agrees within about 5.2e-12. The HMT AIDS helper matches quantity diversion, unlike the general Bertrand helper. | Document both dispatch paths, the role of observed prices and the meaning of absent price levels. Avoids interpreting a share derivative as dollars lost. Resolved. |
| `HypoMonTest()` bundled the 2010 and 2023 candidate and threshold rules. | High | Source and 2010 §4.1.1 and 2023 §4.3.A. Test at the computed maximum of about .150994 returns FALSE at equality and TRUE just below it. | State which products or markets are checked, separate price directions and distinguish strict package comparisons from the Guidelines' inclusive threshold wording. The 2023 guidance includes non-price terms. Resolved for the documented comparison. [2010 Guidelines](https://www.justice.gov/atr/horizontal-merger-guidelines-08192010), [2023 Guidelines](https://www.justice.gov/atr/merger-guidelines/tools/market-definition). |
| General Cournot HMT can pass a 2010 coalition of nonparties and validates `prodIndex` against the ownership matrix. Logit HMT imposes a zero lower price bound. | High | In a four-plant market only plants 1 and 2 merge. Plants 3 and 4 alone pass at .001. Product 2 reaches a subscript error although a one-product market was supplied. In an input Logit example, the unconstrained coalition rates are about −.555 and −.931, while the helper returns zero for both. | Explain plant versus product inputs and require a merging-party member in the analyst's candidate selection. Avoid using the current helper to certify membership or perform an unrestricted signed-rate HMT. Documented limit. |
| `hhi()` and `HHI()` help conflated share basis, partial control and support for updated ownership. | High | General Cournot returns 2600.89 post under baseline ownership, versus 3417.953 with post owners on the same shares. A standalone valid fractional-ownership/control example can exceed 10,000. | Explain inside normalization, quantity/revenue selection, ordinary 10,000-point scale and explicit counterfactual plant ownership. Resolved for the scale. General Cournot post-ownership is a documented limit. |
| Logit, CES and nested constructor help misstated shares, normalizations, units and solver controls. | High | Inspect signatures, nested parameters and independent moments. Known nested CES curvature 2.3 and within-nest elasticity 4.2 were recovered with a zero singleton sentinel. Check market size against inside quantities and inferred outside shares. | Family topics cover quantity versus expenditure margins and shares, identifying information, ALM, output-domain curvature, capacity and solver controls. Actual nested CES singleton storage is documented alongside its stale runtime warning. Resolved except runtime warning. |
| Sparse discussion of ALM and model identification made absent outside shares easy to conflate with absence of an outside product. | High | Known Logit ALM outside share .25 recovered as .2500013 with coefficient near −2. Check supplied and calibrated pathways and registry flags. | Explain inside normalization, unknown outside share and weak identification. Report variation in fitted moments separately from FOC residuals. Resolved. |
| BLP help and teaching text mixed price-only calibration, supplied state, historical Monte Carlo, high-dimensional integration, and SQUAREM. | High | Follow dispatch in `BLPCalibration.R`, `BLPIntegration.R`, `BLPMeanval.R`, `ParamsMethods.R`, `ModelArchitecture.R` and `SimFunctions.R`. Independently construct a four-node mixture and Bertrand margin moments. | Show price heterogeneity calibration, deterministic integration, profile and model-specific controls. Document the 5,000-draw compatibility default under applicable Monte Carlo, the 31-node automatic price-only rule, tensor quadrature and provided weights. Identify the SQUAREM setting with its actual legacy supplied-parameter contraction. Explain that margin calibration does not identify an econometric BLP model. Resolved. |
| Auction and bargaining references generalized conditioning, price-scale margins and cost shocks across models. | High | Trace `calcPrices()`, `calcMargins()`, `calcShares()` and `calcMC()` by class. Check same-observation Logit bidding and auction/bargaining examples. | Distinguish conditional payment, unconditional expected contribution, different margin units, and additive or proportional cost shocks. Describe auction competition and bargaining disagreement in Models. Resolved. |
| Outcome reference blurred stored versus recalculated prices, proportions versus percentages, modeled market sizes, plant indexing and CV availability. | High | Check dispatch, baseline fit and independent price, share/Jacobian, surplus and cost identities. Verified full ordinary Bertrand CMCR restores the pricing FOCs to within 4.6e-10. Logit CV equals the independent log-sum calculation. | Clarify method defaults, unrounded outcomes, where levels require scale, model-specific welfare signs and when CV is missing. Restore theory for producer surplus, UPP and CMCR; separate generic and standalone screens. Resolved. |
| Previous Models reading path summarized conduct using one table and supplied little operational intuition. | Medium | Inspect distinct FOC and inverse-demand paths, then run a same-baseline comparison of Bertrand, Cournot and atomistic pricing, with a separate auction conditioning table and comparison to a Cournot translation. | Price and quantity conduct recover different slopes from the same observation. A registered conduct transition carries demand and recomputes costs. Separate allocation, conditional payment and expected-payment contributions. Resolved. |
| Workflow omitted market units, welfare, HMT, screening and efficiency sensitivity. | Medium | Execute the expanded vignette, inspect both sensitivity figures and compare independently calculated outputs. | Keep one coherent teaching market. Report fitted marginal costs, parameter and margin discrepancies, substitution, price and welfare changes, screening, and explicit HMT scopes. Show both price and welfare sensitivity. Preserve simultaneous and sequential scenarios, entry, exit and synthetic-market examples. Resolved. |
| Legacy cross-package links and release notes gave an ambiguous install and migration path. | Medium | Compare CRAN and development exports and source archives. Inspect companion READMEs and exported functions. | Install CRAN for the published constructors or development for the fitted guides. Point vertical bargaining, grim trigger and the GUI to the owning packages. Remove the unused GUI Suggests entry after replacing the cross-package help link. The wrapper issues a deprecation message and does not load the GUI. Resolved. |
| Site navigation and source packaging lacked an explicit full reference map and included checkout-local paths in the candidate build scope. | Medium | Match each Rd topic to a unique pkgdown section. Run a normal source build and inspect contents. | Keep authored source destinations, install the three vignettes, use local source-relative guide navigation with GitHub fallbacks, and exclude development and audit metadata from tarballs. Resolved in configuration. |
| `CVMethods.R`, `LogitBLP` without an outside good | High | Increase every price by 0.10 with 100 consumers, one purchase each and no outside alternative. Compensation is exactly 10. The method returns 1.023824 because its inclusive value includes an outside alternative. | The BLP help and Models guide flag the closed-market case. The monetary value can substantially understate harm. Potential implementation issue, reproduced. |
| `CVMethods.R`, `CES` and `CESNests` with positive outside expenditure | High | Increase only price 1 by one millionth from an unchanged baseline. The expenditure derivative must equal observed consumption at the original utility. With baseline consumption 21.875 the two reported derivatives are 17.49999 and 27.34374. | Record the scale discrepancy in help and Models. Aggregating these figures with currency-valued producer surplus requires independent verification. Potential implementation issue, reproduced. |
| `ModelRegistry.R`, observed synthetic support | Medium | Inspect all 40 values of `supportedModels()$observed_synthetic`. Fourteen contain the string `"unsupported"`; none are missing. | The documented filter excludes that value. Prevents treating unsupported models as invertible. Resolved. |
| Bargaining constructor parameters | Medium | Trace `calcSlopes()` dispatch and try a missing pre-merger power with CES bargaining and the second-score variants. The CES routes stop, and second-score Logit can return a missing price. | Specify finite powers for these routes. Describe ordinary Logit's limited common-power calibration separately. Resolved for the input contract. |
| BLP integration and profiling | Medium | The weighted mean of the supplied four nodes is 0.5. With location −5 and spread 0.8, the weighted price slope is −4.6. | Distinguish the slope location from the weighted mixture mean in the example and profiling documentation. Resolved. |
| Figure interpretation and navigation | Low | Inspect both rendered Workflow figures, their numerical series, and site links. All displayed efficiency scenarios leave positive compensation. | Clarify the plotted range, keep axes and labels visible, and repair the source links used by the rendered homepage and repository audit. Resolved. |

## Legacy Reference disposition

The former reference manual joined teaching material, constructor
recipes, foundational equations and deprecated interfaces. Its section
headings were compared against the current guides and help. The audit
restores economic content that supports an existing public route.

| Legacy material | Current location or reason for retirement |
| --- | --- |
| Introductory calibration/simulation narrative, efficiencies, exits, summaries and plotting | Workflow follows a common market and shows equilibrium and welfare sensitivity. Function help documents method arguments and result units. |
| Bertrand game, marginal cost recovery, substitution and demand calibration | Models derives the ownership-adjusted condition and diversion. Family topics retain API arguments and method assumptions. |
| Linear, Log-linear, AIDS/PCAIDS, Logit, nested models, ALM, CES and capacity | Models restores identifying equations and restrictions. Family help holds normalization, solver, moments and availability details. BLP tests and profile illustrate calibration and supplied integration routes omitted by the old manual. |
| Cournot, Stackelberg and capacity, cost and exclusion scenarios | Models covers inverse demand, plant-level choices, follower responses and endogenous cost. Cournot help holds plant/market indexing, technology and solver details. |
| Capacity auctions, differentiated second-score auction and Nash bargains | Models restores cost order statistics, second-score competition, disagreement surplus and conditional versus ex-ante results. The constructor topics keep different moments, distributions and shock units. |
| Welfare, market definition, UPP, CMCR and HHI | Workflow computes the measures. Models gives interpreting equations and limits, and reference pages state exact method behavior. Guidelines links lead to the current official source for each version. |
| Comparison of consumer utility under price or variety changes | Welfare sections now cover Logit inclusive values, CES/AIDS expenditure, general Cournot surplus, admissible Linear integration, and the availability boundary for LogLin. |
| Vertical supply, grim-trigger and leader/role models | Companion packages own these economics and examples. Workflow and Architecture map their entry points. Old derivations and obsolete extension recipes stay in history. |
| Old class diagram, hardcoded method tables, stale installers and Shiny material | Replaced by the S4 diagram, live registry table, full topic index, CRAN/development installation and a GUI migration link. A few specialized characterizations in the legacy manual remain in cited literature rather than being duplicated. |

## Remaining implementation questions

- Closed-market BLP CV and monetary CES/CESNests CV fail the welfare identities above. Treat those outputs as unresolved before relying on them in a release analysis.

- HMT currently tests strict boundaries. The nonparty membership guard uses
  an integer-length result compared with a double zero through `identical()`,
  so it does not reliably reject nonparty coalitions. Cournot checks an
  ownership-matrix dimension for product indices. Fixes need separate
  economic and API tests, including exact-boundary, plant/product index
  and signed-rate cases.
- General Cournot `hhi()` uses `ownerPre` even when `preMerger = FALSE`.
  The documented standalone workaround is to use the post plant shares and
  explicit post ownership for the selected market.
- Nested CES calibration warns that singleton values are set to one even
  though the fitted value is zero. The nested-share formula and stored coefficient
  agree on zero. Review the warning and any relevant supplied-parameter
  path together if changing this convention.
- Global inference guarantees for BLP heterogeneity, alternative
  equilibria, sparse moment sets and off-baseline extrapolation remain
  outside the documentation audit. The profile and fit diagnostics
  provide numerical and local identification information.

## Size and release accounting

The three starting sources at `45eec86` totaled 30,204 Git blob bytes. The earlier
reorganization report measured 26.6 KB at a different revision. The actual
legacy branch reference reviewed here contains 137,981 bytes and 2,346 lines. Most growth is in Models
and in the executable welfare, screening and migration material in
Workflow. Architecture remains an extension overview. Generated HTML,
rendered figures and temporary build libraries are excluded from Git and
package-source authorship.

The delivered documentation is split into focused local commits for the
user guides, reference sources, release material, generated help and
validation evidence. The baseline git revision appears above. The final
verification and independent review log records the exact inspected
revisions, changed-file counts, help/example coverage, build sizes and
runtimes.

The reproducible economic checks associated with the findings are retained
in [economic-checks.R](documentation_2026-12-07/economic-checks.R).

## Validation on the committed candidate

The package inputs tested came from commit
`ba2de5c23a6d913f0800c58572bc416df9b9f310`. The comparison started at
`45eec867d00a1058e5cafb617933c849aa01bfc0`. A clean local clone separated
both the package build and the repository QA runner from unpublished
workspace files. The audit and the subsequent evidence-only CRAN comments
are excluded by `.Rbuildignore`.

| Local check | Outcome |
| --- | --- |
| R environment | R 4.6.2, x86_64 Ubuntu 22.04.5, system BLAS/LAPACK, C.UTF-8, America/New_York. The repository's canonical version is 4.6.1. The locally available release interpreter was one patch newer. roxygen2 8.0.0, knitr 1.51, rmarkdown 2.31, pkgdown 2.2.1, testthat 3.3.2, Pandoc 2.9.2.1. |
| Roxygen and help inventory | Regenerated with `roxygen2::roxygenise(".")` in a staging copy. All 87 resulting pages agree with the committed versions after normalizing file line endings. The manual `setRetention.Rd` was preserved. Roxygen also reported the historical package `@docType` deprecation. The generated namespace had identical directives in a different order and the default Collate ordering differed from the maintained ordering. Those incidental changes were discarded. The package's actual NAMESPACE is byte-identical across the two commits. |
| Export and signature coverage | The reference has 469 distinct aliases. All 400 namespace inventory rows have a documentation destination, comprising 76 function exports, 48 classes, 48 S4 generics, 221 S4 method signatures and seven S3 registrations (one update method has two registrations). The crosswalk records actual method arguments and section presence. External base generic/fallback rows are identified. Sixty-one pages have a value section, 38 have a see-also section, and 28 contain examples. Pages can also specify a result in their descriptions. Package check found no missing documentation or code/documentation mismatches. [API crosswalk](documentation_2026-12-07/reference-inventory.csv) |
| Examples | Executed every example block, including any conditional examples, in an isolated candidate library. All 28 completed with zero warnings in 4.085 s (baseline 28 in 3.137 s with four warnings). The package check also executed all examples. In its timing file the total is 3.102 s, with a maximum of 1.584 s for Linear. Different clocks, process startup and concurrent work affect single-run comparisons. [Per-topic check timings](documentation_2026-12-07/examples.tsv) |
| Independent vignette renders | Each vignette rendered in its own R process. Elapsed seconds for baseline → revised were Workflow 0.812 → 1.487, Models 0.982 → 22.117, Architecture 1.069 → 1.264. Most additional work is the four-node BLP fit/profile in Models. The website and package checks exercise the main examples. Neutral pre/post ownership and baseline-cost initialization messages remain visible where applicable. |
| Website | pkgdown built the local Bootstrap 5 site in 65.82 s, including home, articles, reference, NEWS, search assets and both figures. Checked all 99 HTML pages and found zero unresolved local links, fragment targets or local assets. All 87 topics appear in nine reference groups. A separate render of 151 extracted TeX expressions with R's bundled KaTeX 0.15.3 completed without errors. The Models article resolves its 14 bibliography entries. Inspected the two emitted PNG figures, direction and scale of the tables, navigation and rendered HTML. An interactive browser/display could not be started on this host, so JavaScript search and live MathJax in a browser were not certified. [Site and math inspection](documentation_2026-12-07/site-inspection.txt) |
| Ordinary tests | The repository fast QA runner passed 1,832 expectations in 58.55 s. Its 86 captured warning records include one unclassified `nleqslv` termination code 2 for a capacity-constrained signed-rate test. No warning was suppressed or reclassified. The ordinary package check's testthat reporter returned 1,630 passes, 124 warnings, 78 skips and zero failures, identical counts to the starting checkout. The runners count different things. Extended and nightly tiers were not separately run. [QA report and warning contexts](documentation_2026-12-07/fast-qa.md) |
| Build and ordinary check | The 511,710-byte source tarball contains the three installed HTML guides and no repository audit/checkout material. SHA-256 `512dc939b5c5a5addbe9b355c0d1d1c3d1db5a58a49a5347d9ee8313e301732a`. Build 40.46 s. Ordinary `R CMD check` including examples, tests, vignette rebuilding, and manual returned **Status: OK** in 109.16 s. A comparison build from the baseline package inputs took 19.82 s, and its ordinary check with `--no-manual` took 97.64 s. [Build](documentation_2026-12-07/build.txt), [ordinary check](documentation_2026-12-07/standard-check.txt) |
| CRAN-style checks | The unmodified `--as-cran` command stopped during CRAN incoming feasibility while opening `PACKAGES.in`. The retry with network permission had the same DNS failure. With only remote incoming queries disabled, the final check completed in 117.81 s with **0 errors, 0 warnings and 3 notes** at check level. The incoming metadata note identifies the development version and old Date. The clock could not be verified remotely. HTML Tidy and the optional R V8 package were unavailable for the manual's HTML/math validation. The PDF manual built. Baseline under the same local incoming setting also produced these three notes (102.46 s). [Incoming attempt](documentation_2026-12-07/incoming-attempt.txt), [local CRAN-style check](documentation_2026-12-07/offline-cran-check.txt) |
| Migration and numerical claims | Compared the local 0.99.33 source archive against the published manual and DESCRIPTION. Installed the archived source in a separate library and ran the README direct-constructor example (price effects 11.434%, 15.560%, 1.705%). The development analysis code also ran against the candidate. Companion API boundaries were checked against local source revisions `coordination c45b427`, `trade 0cb6263`, `vertical e950701` and `competitiontoolbox ff680b1`. No companion was installed into the candidate library or needed to run the guides. [Economic reproduction output](documentation_2026-12-07/economic-output.txt) |

The previous vignette reorganization recorded 28 example blocks, an ordinary
package-check pass, 1,256 fast QA expectations and 84 captured warnings.
The suite has grown since that revision. The same-revision baseline and
candidate had identical package-test counts; no new tolerance or warning
filter was introduced. The archived graphical package was removed from
Suggests after confirming that its sole wrapper only emits a deprecation
message and the final help uses a repository link. The build and tests ran
with this declaration. [CRAN archive notice](https://cran.r-project.org/web/packages/competitiontoolbox/index.html)

### Commands and source provenance

The temporary directory was `/tmp/antitrust-docs-U0O9MO`; below, `$qa`
denotes it, `$repo` is the antitrust checkout, and `$evidence` is this
report's sibling `documentation_2026-12-07` directory. All package checks
used the same built tarball. Pre-existing package dependencies were read
from the normal R 4.6 library.

```sh
qa=/tmp/antitrust-docs-U0O9MO
repo=/mnt/d/Projects/antitrust
evidence=$repo/artifacts/documentation_2026-12-07
export TZ=America/New_York

# Run from the frozen package revision ba2de5c (local checkout at audit time).
git clone --shared --quiet "$repo" "$qa/release"
git -C "$qa/release" rev-parse HEAD
R CMD INSTALL -l "$qa/lib" "$qa/release"
export R_LIBS="$qa/lib"
(cd "$qa/release-build" && R CMD build ../release)
(cd "$qa/release" && Rscript --vanilla ai/package_audit/run_qa.R . "$qa/release-qa")
(cd "$qa/release-standard" && R CMD check ../release-build/antitrust_0.99.43.9000.tar.gz)
(cd "$qa/release-incoming" && R CMD check --as-cran ../release-build/antitrust_0.99.43.9000.tar.gz)
(cd "$qa/release-offline" && _R_CHECK_CRAN_INCOMING_REMOTE_=false R CMD check --as-cran ../release-build/antitrust_0.99.43.9000.tar.gz)
Rscript --vanilla "$evidence/economic-checks.R"
Rscript --vanilla "$evidence/reference-inventory.R" "$qa/release" inventory.csv
python3 "$evidence/inspect-html.py" "$qa/release-site" /usr/share/R/doc/html/katex/katex.js
```

For independent renders, each interpreter ran
`rmarkdown::render(path, output_dir=out, intermediates_dir=work, envir=new.env(parent=globalenv()), quiet=TRUE)`
on a single source with a fresh temporary working directory. The independent
example pass used `example(topic, package="antitrust", character.only=TRUE, ask=FALSE, echo=FALSE, run.dontrun=TRUE, run.donttest=TRUE)` for each Rd page with an
examples section, with a temporary graphics device. The CRAN README example
used `R CMD INSTALL -l "$qa/cran-lib" antitrust_0.99.33.tar.gz` and a separate
`R_LIBS="$qa/cran-lib"` process.

From the clean clone the site command was
`pkgdown::build_site(install=FALSE, new_process=FALSE, preview=FALSE, override=list(destination="/tmp/antitrust-docs-U0O9MO/release-site"))`.
The build used `XDG_CACHE_HOME="$qa/cache"`. Default pkgdown CDN downloads
failed DNS resolution even after a permitted retry. The seven standard JS
files were fetched read-only from the pkgdown project's own generated site
(`r-lib/pkgdown`, `gh-pages:deps`). The bytes of every file matched the
integrity digest pinned by `pkgdown:::external_dependencies()` before it
entered the temporary cache. No alternative JavaScript or site dependency
was substituted. pkgdown's metadata check reports a missing canonical URL
because no published site URL was established. The site build also emitted
an installed `trade` namespace warning about its imported `simulate`
binding. No site was published.

## Independent review and release decision

A fresh reviewer examined the economic equations, implementation, user
routes and audit report, then rechecked the corrections. Its numerical
counterexamples to BLP and CES monetary welfare are reproduced in the
economic script. Other accepted findings corrected the applicability of
missing bargaining powers, the observed-synthetic sentinel, interpretation
of an uncentered BLP integration grid, outside-share sensitivity and the
range shown in the efficiency figure. A second pass caught wording that
implied `update()` could change the model specification. The final help
directs users to `respecify()` or a new calibration. The namespace pass
also added three S3 aliases, and the AIDS examples now run with explicit
starting values. No reviewer disagreement remains open.

- **Documentation readiness.** The candidate's articles, reference, examples and ordinary source-package check passed locally. No known documentation build blocker remains.
- **Economic release decisions.** The affected CES and no-outside BLP welfare calculations, 2010 HMT eligibility, Cournot indexing and post-merger HHI, signed-rate HMT constraints and misleading singleton warning remain implementation issues. The help records where they matter. Generalizing the numerical examples into corrections requires a separate economic change and tests.
- **Remaining certification.** Complete remote CRAN incoming and Windows/macOS checks on the actual release revision. Resolve development version/Date during release versioning and rerun HTML Tidy/V8 checks on a suitable host. The unavailable network incoming stage was not waived or counted as passing.
- **Optional follow-up.** Check interactive browser search and MathJax rendering on a display-enabled host. The current release has local link, equation and rendered figure evidence.

### Size, files and commits

Git blob bytes for Workflow grew from 9,259 to 17,100, Models from 12,236
to 30,350, and Architecture from 8,709 to 9,575. Together they total
57,025 bytes. The 97 files in the package/documentation diff at `ba2de5c`
include 40 R documentation sources, 46 generated Rd pages, the three
vignettes and bibliography, README, NEWS, DESCRIPTION, CRAN comments,
pkgdown configuration, build exclusions and five repaired relative links
in the existing contributor audit. The later audit evidence and CRAN
comments do not enter the tarball. Comparing all 65 R files with
`identical(parse(file=before, keep.source=FALSE), parse(file=after, keep.source=FALSE))`
confirmed identical executable expressions. No production calculation,
solver setting, test, namespace export or package version changed.

| Commit | Scope |
| --- | --- |
| `a566953` | Workflow, model economics, architecture and bibliography |
| `19a1784` | Model and outcome help sources |
| `c99e6d6` | Installation, navigation and release hygiene |
| `8d9d550` | Independent review corrections and teaching examples |
| `9f4f9b4` | Reproducible AIDS starts and contributor links |
| `1e0f354` | Model-family entry points and lifecycle help |
| `e2746c6` | S3 aliases and specification-change guidance |
| `ba2de5c` | Regenerated reference pages and validated package input revision |
