# Reading and validating the antitrust guides against CRAN 0.99.33

## Editorial judgment

The earlier revision organized the material by the questions a practitioner or developer might bring to the package. Within many sections, however, it presented a sequence of parameter definitions, commands and cautions before explaining the economic decision they represented. The historical *Reference Manual* by Charles Taragin and Michael Sandfort usually introduced the firm's decision first, derived a restriction and then explained what the practitioner needed to observe. This revision follows that order within the three existing guides. The terminology and economic explanations come from the published release wherever they still describe the model. The worked examples use the current interfaces and their actual fitted results.

The largest change is in the [models guide](../vignettes/Models.Rmd). For example, the reader first considers what happens to the sales a firm loses when it raises a price. That explains why the margins earned on its other products enter the pricing condition, why an observed margin reveals something about the demand response and how the calculation changes after a merger. In the discussion of outside shares, the same product can account for half of observed sales in two markets while its share among potential buyers is 40% in one and 20% in the other. That example motivates the additional margin or elasticity information an ALM calibration requires.

## Sources and disposition

The historical source is tag `v0.99.33` (`3a83318c2eeb88a87fa7eb5f7a195b77f702c43c`). The comparison starts from `580d56f261eed20f50a8a9df91e9935abfc726c6` on master. The revised documentation is commit `198eeb959ff22f58fc09459410734d3cfc386b60`. The [previous documentation audit](documentation_audit_2026-12-07.md), [record of economic corrections](economic_repairs_2026-12-07.md), [screening audit](screening_repairs_2026-12-07.md) and [vignette reorganization report](vignette_reorganization_report.md) cover the earlier changes. In particular, readers should use the current diversion, UPP and CMCR definitions when comparing current results with historical formulae.

| Material in the published manual | Treatment in this revision |
| --- | --- |
| Introduction and overview of merger tools | Restored the package's description as a suite for assessing horizontal mergers. The README and package help introduce both a full simulation and the screens available with less information. |
| Bertrand game, cost recovery, capacity constraints | Adapted the published progression from the pricing decision to portfolio margins, diversion, cost recovery and the capacity shadow value. The fitted workflow now uses the same terminology as the model reference. |
| Linear, Log-linear, LA-AIDS, Logit, CES and nests | Restored the discussion of what remains constant, substitution following a price change, the treatment of market expansion and how margins pin down parameters. Model-specific normalizations, argument units and solver restrictions remain accessible through help. |
| Cournot and first-mover advantage | Condensed the homogeneous-product derivation and explained how the calculation changes for differentiated products and for a leader anticipating its followers. The new executable comparison distinguishes fitting Cournot directly from translating a fitted Bertrand demand system. |
| Second-price and second-score auctions, Nash bargaining | Restored the procurement decisions behind capacity, the reserve and the next best offer. Distinguished conditional winning payments from expected payments per opportunity. The bargaining discussion begins with what the buyer and seller would receive if negotiations failed. |
| Efficiencies, market definition, consumer welfare and other merger tools | Integrated these into one worked retail merger. The example follows prices, diversion, producer surplus, consumer compensation and the efficiencies needed to offset particular price effects. General definitions and restrictions remain in the model guide and help. |
| Known-demand simulations, extensions and internal class diagrams | Retained the distinction between known parameters and fitting from observations. Explained the current extension contract through a tariff example. Omitted retired internal slots and repeated listings of available methods. |
| Vertical supply and Grim Trigger applications | Retained the migration pointers to the companion packages. The former applications rely on functionality now maintained there. |
| BLP, fitted objects, sequential proposals and synthetic markets | Used new prose where the historical manual had no account of the present interfaces. The BLP section follows share inversion, margin fitting, integration and objective profiling. |

The [topic inventory](editorial_revision_2026-12-08/help-topics.csv) identifies the historical counterpart and the edited sections for each of the 87 current help pages. It uses filenames and aliases, with an explicit entry for the earlier package-level roxygen source. Sixty-two Rd pages changed. Twenty-five retained their existing text. The commit covers 43 R documentation sources, the README, three guides and 62 help files, including the manually maintained retention page. The sources for the three guides grew from 2,287 to 2,931 whitespace-delimited words for Workflow, 4,210 to 5,867 for Models, and 1,132 to 1,155 for Architecture. These counts include code and front matter.

## Independent review and resolutions

A fresh reviewer read the rendered guides, selected reference topics, the published manual and the implementation. After corrections, the reviewer reread the three rendered guides and the six corrected reference topics. A final displayed-rounding correction was checked in the rebuilt HTML.

| Location | Finding and significance | Verification and resolution |
| --- | --- | --- |
| Models, comparison of conduct | High. The original Cournot calibration reached a bound and missed the observed margin. An apparent cost difference on a product with a known price and margin could be mistaken for an effect of conduct. | Changed the observed margin to 40% and printed the fitted margin and maximum share discrepancy for each retail model. All three match the margin to within 0.001 percentage point. The comparison now reports the cost of product 2, whose margin is unobserved. Cournot predicts about 3.4% for A when fitted directly and 6.1% under the translated Bertrand demand curve. The optimizer warning remains visible. |
| Workflow, efficiencies | Medium. The end of the plotted efficiency range could be mistaken for the saving needed to restore B's price or to offset the whole merger. | Independently located the root of B's price change. A saving of 30.34% on B returns B's price to 2.20 while A remains about 16.48% above baseline. Clarified the distinction from simultaneous product-level CMCRs. |
| Workflow, Models and Architecture | Medium. The synthetic example appeared to use observed prices. The capacity example needed a precise statement about margins at binding capacities. The diagrams, registry table and solver warnings were difficult to interpret in the rendered pages. | Reframed the synthetic question around the prices implied by shares, costs and one observed margin. Clarified the capacity margin requirement, reduced the registry display to the relevant columns and interpreted the warnings where they appear. Described the stages of the diagram without counting distinct objects incorrectly. |
| Linear and Log-linear help | High. Reading the two models as having the same margin requirements could lead a user to supply missing margins to Log-linear or asymmetric Linear. | Checked the S4 validators and slope calibration. Described the symmetry restriction, the information carried by diversions and the two cases requiring a margin on every product. |
| Cournot and Stackelberg help | High. The old text directed user cost functions to expect total firm quantities and mislabeled the post-merger role. | Traced the actual cost call to the quantity row for the individual plant. Clarified plant/product indexing, the market elasticity alternative and the post-merger leader matrix. |
| Bertrand ALM and capacity auction help | High. The former implied that a single margin generally identified demand with an unknown outside share. The latter obscured which prices and probabilities were conditional. | Related margin information to the number of independent restrictions. Restored the minimum-cost distribution for a bidder with capacity K and explained the reserve and the probabilities of purchase and winning. |
| HHI and standalone Cournot screens | High. HHI referred only to the merging parties. Cournot UPP described two input prices. | Included all firms' shares in the HHI denominator and verified 5,200 for independent sellers with shares 0.6 and 0.4. Documented the common market price and the relation between margins, shares and absolute demand elasticity. |
| Function help and manual | Medium. Some new help displayed Markdown backticks or bracketed function names literally. | Used native Rd markup for code and links, regenerated the pages and checked links and equations in the compiled site. The manual retention topic was edited directly. |

No new error in a calculated price or welfare measure was established in this editorial review. A focused call to `upp.cournot(10, c(.3,.2), c("A","B"))` returned 20 and 30 as expected, but the second default output label was missing. Explicitly supplying two labels returned the same values with the correct names. This remains a labeling issue for a future code change. The [earlier screening audit](screening_repairs_2026-12-07.md) records the status of the preceding numerical repairs.

## Builds and verification

The final source was built with R 4.6.2 on x86_64 Ubuntu 22.04.5 LTS, using roxygen2 8.0.0, knitr 1.51, rmarkdown 2.31, pkgdown 2.2.1 and testthat 3.3.2. The tarball was `antitrust_0.99.43.9000.tar.gz`, SHA-256 `c6a0eb17b877e5f4acfe5d5a0d91aa6dad237a874b840b9a5b34660c64449a4f`. Its 158 README, namespace, R, Rd, bibliography and vignette source files matched the commit apart from whitespace. All three compiled articles were included. Inspection confirmed that the tarball excludes the audit directory.

| Check | Result |
| --- | --- |
| Regenerate and inventory help | All 87 regenerated or manually maintained Rd pages match the worktree, allowing for line endings. All 469 aliases and the exported interfaces were inventoried. No unresolved entries among 76 exports, 48 S4 classes, 48 generics, 221 S4 methods and seven S3 registrations. Roxygen reported the existing package documentation tag deprecation and preserved the manual retention page. |
| Independent renders, site and PDF | All three guides rendered. The website contained 99 HTML pages with zero unresolved local links and 177 expressions that parsed with KaTeX. The standalone PDF is 142 pages and has searchable text. The site build reported the existing companion `trade` import warning for `simulate`. |
| Examples and ordinary check | Ran all 28 help topics with examples, including normally optional examples. Ordinary tarball check returned **Status: OK**. The ordinary testthat run reported 1,742 passes, zero failures, 131 warnings and 78 skips, the same totals as the preceding screening audit. |
| Local CRAN-style check without incoming queries | Finished with two environment notes. R could not verify the system clock remotely and HTML Tidy was unavailable. The separate R manual math check was skipped because V8 was unavailable. The KaTeX check above covered the rendered website. |
| Full incoming and remote platforms | Both the sandboxed and network-permitted local incoming attempts stopped when DNS could not resolve CRAN's incoming package index. Neither completed. Windows and macOS certification remain outstanding. |
| Behavior | Parsed all 65 R source files with source references disabled and compared their expression trees against the baseline. All matched. NAMESPACE, DESCRIPTION and the tests also matched the earlier commit. |

Wall-clock timings in seconds use a single run on this host. The preceding screening revision is included for context. Some jobs ran concurrently, so differences include machine load.

| Operation | Earlier candidate | Editorial candidate |
| --- | ---: | ---: |
| Workflow / Models / Architecture | 2.70 / 27.72 / 2.01 | 3.64 / 28.03 / 2.09 |
| All example topics, including R startup | 6.03 | 6.20 |
| Source build with vignettes | 51.06 | 54.36 |
| Ordinary tarball check | 124.28 | 133.84 |
| Website / PDF manual | 76.83 / 5.21 | 84.45 / 5.27 |

The local CRAN-style run with incoming queries disabled took 130.75 seconds. Each failed incoming attempt stopped after 2.70 seconds. Logs are available for the [ordinary check](editorial_revision_2026-12-08/ordinary-check.txt), [test outcomes](editorial_revision_2026-12-08/ordinary-tests.txt), [local CRAN-style check](editorial_revision_2026-12-08/offline-cran-check.txt), [incoming attempt](editorial_revision_2026-12-08/incoming-attempt.txt), [examples and API inventory](editorial_revision_2026-12-08/reference-and-examples.txt) and [website inspection](editorial_revision_2026-12-08/site-inspection.txt).

### Reproducing the checks

In the recorded run, `qa=/tmp/antitrust-prose-9gjwPV/final`. Its source directory was prepared from the preceding commit and overlaid with the revision's documentation sources. A fresh archive of `198eeb9` supplies those same sources. The independent R processes rendered the following entry points.

```sh
(cd "$qa/src" && Rscript --vanilla -e 'roxygen2::roxygenise(roclets="rd")')
(cd "$qa" && R CMD INSTALL --library=lib src)
(cd "$qa/build" && R CMD build ../src)
tarball="$qa/build/antitrust_0.99.43.9000.tar.gz"
(cd "$qa/check" && R CMD check "$tarball")
(cd "$qa/offline" && _R_CHECK_CRAN_INCOMING_=false R CMD check --as-cran "$tarball")
(cd "$qa/incoming" && R CMD check --as-cran "$tarball")
(cd "$qa/manual" && R CMD Rd2pdf --output=antitrust-reference.pdf --no-preview ../src)
export R_LIBS="$qa/lib"
for topic in Workflow Models Architecture; do
  Rscript --vanilla -e 'a <- commandArgs(TRUE); rmarkdown::render(a[1],output_dir=a[2],intermediates_dir=tempdir(),quiet=TRUE)' "$qa/src/vignettes/$topic.Rmd" "$qa/articles"
done
(cd "$qa/src" && XDG_CACHE_HOME=/tmp/antitrust-docs-U0O9MO/cache Rscript --vanilla -e 'pkgdown::build_site(install=FALSE,new_process=FALSE,preview=FALSE,override=list(destination=commandArgs(TRUE)[1]))' "$qa/site")
Rscript --vanilla artifacts/documentation_2026-12-07/reference-inventory.R "$qa/src" "$qa/inventory.csv"
python3 artifacts/documentation_2026-12-07/inspect-html.py "$qa/site" /usr/share/R/doc/html/katex/katex.js
```

The examples runner opened a temporary PDF device, selected every Rd file containing an examples section and ran `example(topic, package="antitrust", character.only=TRUE, ask=FALSE, echo=FALSE, run.dontrun=TRUE, run.donttest=TRUE)` in the isolated library.

## Compiled copies

The local website opens at [Getting started](../.scratch/pkgdown/198eeb9/articles/Workflow.html). The [economic models](../.scratch/pkgdown/198eeb9/articles/Models.html), [architecture](../.scratch/pkgdown/198eeb9/articles/Architecture.html), [function reference](../.scratch/pkgdown/198eeb9/reference/index.html) and [PDF manual](../.scratch/pkgdown/198eeb9/antitrust-reference.pdf) are in the same build directory. These are local previews. The documentation is ready for maintainer review in the release candidate. Full incoming and platform checks are still needed for release certification.
