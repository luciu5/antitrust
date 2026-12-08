# Merger screening, procurement auctions and Logit calibration, 7 December 2026

A fresh reassessment of `02492f2` reproduced four economic defects in the development package. All four could change reported results. Local commits `a90358f` (economic methods, regression tests and help) and `e72ae78` (vignettes and NEWS) repair them. The source tarball was built from `e72ae7842af7055cd27ca94fe4bec4e285f06fba` on master, version 0.99.43.9000. The December 7 date refers to the maintainer's local time. Check logs use UTC on December 8.

## Findings and resolutions

| Location | Original issue and economic impact | Independent verification and resolution | Status |
| --- | --- | --- | --- |
| `R/UPPMethods.R`, fitted Bertrand price screen | High. Combining elasticities and proportional margins across products at unequal prices could reverse the direction of pressure. | For product i, differentiate each controlled product's retained profit with respect to price i and take the change across ownership and cost states. Divide both gradients by the baseline quantity denominator. Central differences with a 20% cost saving give **+0.0774667**, formerly **−0.010033**. Currency conversion leaves the gradient on this scale invariant. On an input market a positive derivative favors raising the payment. AIDS uses physical quantities at observed prices. The differentiated Cournot classes inherit this local price screen. Their merger equilibria still use quantity-setting conditions. | Resolved for the fixed-assortment price screen. |
| `R/AuctionCapMethods.R`, `OutputMethods.R`, `CostMethods.R`, `PSMethods.R`, `SummaryMethods.R` | High. Conditional win shares could exceed one. Reordering bidder rows could exchange the named costs and payments, and summary omitted absorbed bidders' baseline surplus. | For a common cost CDF F and total capacity T = Σtᵢ, the purchase probability at reserve R is **1 − [1 − F(R)]ᵀ**. Conditional on purchase each bidder wins with probability tᵢ/T. Preserve absolute capacities for the distribution and integrations. In the reviewed merger the conditional shares are 1.08/1.13 and .05/1.13. Ex ante shares sum to **0.7142632**. Permuting rows gives the same named seller prices, 3.984337 and 3.700557. Conditional costs are missing for a bidder with zero chance of winning. Aggregate producer benefit is **0.13895**, including the acquired seller's pre-merger surplus. | Resolved. |
| `R/CMCRMethods.R` and `CMCRCournotFunctions.R` | High. An incorrect two-party shortcut returned 5.33% for a three-firm merger and a nonzero market reduction with unchanged owners. The standalone party-specific price option used the cost denominator. | At baseline plant outputs q in each market, the required level reduction on the marginal unit is −P′(Q) times the change in quantities internalized through that plant's ownership column. Use quantity-weighted savings divided by affected baseline expenditure or cost for market percentages. Unchanged owners now give zero. With target shares (.40, .30, .20) and unit absolute elasticity the price-relative aggregate is **57.7778%**. The fitted market gives **57.7757%** using its calibrated baseline. The standalone two-party results are **34.21053% and 2.63158%**. The screen applies to simultaneous homogeneous Cournot competition. | Resolved. |
| `R/LogitFunctions.R`, `ParamsMethods.R` and `ModelArchitecture.R` | High. Applying seller retention after observing margins biased the ordinary Logit price slope, recovered costs and merger prices when retention varied within an owner. | The pricing FOC sums controlled products' level margins times their **own** retention and quantity derivatives. Use these moments in the demand fit before recovering costs. Generate margins with slope −0.5 and retention (.6, 1, .85, .9). The revised fit estimates **−0.5000181**, formerly −0.4880527. Product 3's post-merger price is **12.65573**, versus **12.65579** from the independently solved primitives and **12.69632** before repair. An inside numeraire uses normalized inside shares. | Resolved for ordinary observed-margin Logit-Bertrand. |

The permanent tests compare with profit derivatives, probability identities, plant-level marginal revenues and an independent merger equilibrium. Two older UPP snapshots had encoded the incorrect formula. Their replacements use the analytical cross-product derivative −α sᵢ sⱼ multiplied by the acquired product's level margin at the original tolerance. The remaining equilibrium and model-parameter snapshots passed. [Regression tests](../tests/testthat/test-screening-and-auction-regressions.R) · [Migration oracle](../tests/testthat/test-refactor-oracle.R) · [Numerical replay](screening_repairs_2026-12-07/numerical-results.txt)

## Independent review and downstream exposure

A separate reviewer differentiated portfolio profits in input and output markets with asymmetric control and heterogeneous retention. Agreement was within 6.3 × 10⁻¹² in the tested pricing examples. Four plants in two Cournot markets, one linear and one isoelastic, matched independent marginal-revenue differences within 7 × 10⁻¹⁰ in levels. Review findings corrected the AIDS inheritance case, the inside-share normalization, explicit capacity vectors, CDFs below the support and the auction summary. The reviewer reran the corrections and the 26 expectations in the refactor-oracle tests.

A second agent examined the three downstream research repositories read-only. The four saved `supreme_eff` CMCR values use the unaffected differentiated BLP methods and matched within 1.11 × 10⁻¹³ percentage points. The legacy `hhiperform` notebook uses standalone screens, including the unaffected default cost-relative Cournot aggregate. The `mergerBayes` policy simulations use distinct baseline owners and zero baseline tariffs, with tariff shocks applied later. The replication-101 merger and tariff price effects reproduced 4.669886% and 7.339394% respectively, with the existing solver termination warning. These four repairs do not indicate a need to recompute those specific outputs. The earlier finding on signed-rate HMT in the deposit study and the package-digest pins in mergerBayes remain relevant. [Earlier study-specific audit](economic_repairs_2026-12-07.md)

The `coordination` Grim Trigger and price-leadership invariant test files at `872226b` passed against the candidate with 24 warnings. Direct and unified ordinary Logit fits gave identical punishment payoffs in the four-product probe and the same critical discount factors, 0.3278008 and 0.5139374.

## Verification of the committed package

| Check | Result |
| --- | --- |
| Build | Ubuntu 22.04.5 x86-64, R 4.6.2. A clean Git archive built with all three vignettes in 51.06 s. Tarball 523,528 bytes, SHA-256 `b50cd24a5f30a069e74c406e574da8fd463696ea8d4b0cdfc3502888e8b2c2f2`. Audit records are excluded by the existing build ignore. |
| Tests | The new regression file produced 18 failing comparisons on the starting implementation. All 35 final economic expectations passed. The three warnings concern two intentional unchanged-owner markets and one CES calibration residual. Final fast suite and ordinary check tests recorded **1,742 passes, 131 warnings, 78 skips**. Full extended suite recorded **1,891 passes, 155 warnings, 45 skips**. Both had zero failures. The QA runner's counts also include warning and skip records. Its one unclassified warning is the previously recorded capacity Logit solver termination code 2. Nightly was not run. [Fast QA](screening_repairs_2026-12-07/fast-qa.md) · [Extended QA](screening_repairs_2026-12-07/extended-qa.md) |
| Package checks | Ordinary check passed in **124.28 s**. With incoming disabled, CRAN-style check completed in **131.92 s**, with zero errors, zero warnings and two notes concerning remote time verification and missing HTML Tidy/R V8. The full incoming check, including its network-permitted retry, stopped resolving the CRAN index. Hosted Windows, macOS and R-devel checks are outstanding. The first staged build caught the two obsolete UPP expectations and an unqualified `setNames` reference. Both were repaired before the final build. [Ordinary check](screening_repairs_2026-12-07/ordinary-check.txt) · [Local CRAN-style check](screening_repairs_2026-12-07/local-cran-check.txt) · [Incoming attempt](screening_repairs_2026-12-07/incoming-attempt.txt) |
| Examples, vignettes and help | All 28 example topics ran in 4.975 s, including conditional examples, versus 4.582 s in the prior economic audit. Independent article renders took 2.70 s for Workflow, 27.72 s for Models and 2.01 s for Architecture. roxygen2 8.0.0 regeneration agreed with all 87 Rd files. The existing package-page deprecation notice and manually maintained retention page were preserved. Five Rd files grew by 27 lines net and the two revised vignettes by 13. |
| Compiled views | pkgdown 2.2.1 built the local site in 76.83 s. The HTML inspector found zero broken local links on 99 pages and validated 159 equations. As before, loading the installed trade package emitted a simulate import-masking warning. The PDF manual has 143 pages. pdfTeX reported font substitutions and unresolved external function destinations. [HTML inspection](screening_repairs_2026-12-07/site-inspection.txt) |

The QA runner's commit field reads `unavailable` in a Git archive. The archive for both final tiers was generated from `e72ae78`. The previous reassessment recorded an ordinary-check time of 121.36 s and 1,707 passing expectations. Timings vary with simultaneous processes. The economic repairs change production results in the cases above. No version or dependency change was made.

## Reproduction

In the following shell commands `root` is the repository and `qa` is a fresh staging directory. The site build used the locally cached pkgdown assets. Run each article render in its own R process.

```sh
root=$PWD
qa=$(mktemp -d)
mkdir -p "$qa"/{src,lib,build,check,offline,incoming,manual,articles}
git archive e72ae78 | tar -C "$qa/src" -xf -
R CMD INSTALL -l "$qa/lib" "$qa/src"
export R_LIBS="$qa/lib"
(cd "$qa/build" && R CMD build ../src)
tarball="$qa/build/antitrust_0.99.43.9000.tar.gz"
(cd "$qa/check" && R CMD check "$tarball")
(cd "$qa/offline" && _R_CHECK_CRAN_INCOMING_=false R CMD check --as-cran "$tarball")
(cd "$qa/incoming" && R CMD check --as-cran "$tarball")
Rscript --vanilla "$qa/src/ai/package_audit/run_qa.R" "$qa/src" "$qa/fast"
ANTITRUST_TEST_TIER=extended Rscript --vanilla "$qa/src/ai/package_audit/run_qa.R" "$qa/src" "$qa/extended"
for a in Workflow Models Architecture; do
  Rscript --vanilla -e 'a <- commandArgs(TRUE); rmarkdown::render(a[1],output_dir=a[2],intermediates_dir=tempdir(),quiet=TRUE)' "$qa/src/vignettes/$a.Rmd" "$qa/articles"
done
(cd "$qa/src" && Rscript --vanilla -e 'pkgdown::build_site(install=FALSE,new_process=FALSE,preview=FALSE,override=list(destination=commandArgs(TRUE)[1]))' "$qa/site")
python3 "$root/artifacts/documentation_2026-12-07/inspect-html.py" "$qa/site" /usr/share/R/doc/html/katex/katex.js
(cd "$qa/manual" && R CMD Rd2pdf --no-preview --output=antitrust-reference.pdf ../src)
```

The locally compiled [workflow](../.scratch/pkgdown/e72ae78/articles/Workflow.html), [models](../.scratch/pkgdown/e72ae78/articles/Models.html), [architecture](../.scratch/pkgdown/e72ae78/articles/Architecture.html), [function reference](../.scratch/pkgdown/e72ae78/reference/index.html) and [PDF manual](../.scratch/pkgdown/e72ae78/antitrust-reference.pdf) are available in this checkout. Completing incoming and cross-platform checks remains a release task.
