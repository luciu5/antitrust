## Preparation for the next antitrust submission

The published antitrust release is 0.99.33. The development branch documents
the fitted workflow, counterfactual paths, supported model registry, and
synthetic-market tools being prepared for a subsequent CRAN release. The
Workflow, Models, Monte Carlo and Architecture vignettes are included in
normal source builds. The help pages explain model-specific conventions
and how to migrate older scripts.

Vertical bargaining and grim-trigger analysis now live in vertical and
coordination, respectively. The optional graphical interface remains
available separately through competitiontoolbox. The deprecated wrapper only
issues a migration message, so competitiontoolbox is no longer a suggested
package.

The 1.0.1 source archive credits Michael Sandfort as a contributor.
On December 15, 2026, the local CRAN-style check with remote incoming
queries disabled reported one note for clock verification. All four
vignettes and both manuals rebuilt successfully. DNS resolution blocked
the online incoming check.

The vertical merger vignette in mergersim 0.2.0 still calls the defunct
antitrust vertical bargaining function. A proposed migration patch passed
local tests with antitrust 0.99.33 and 1.0.1. Upstream coordination remains
open. The patch and test results are in `artifacts/cran_release_2026-12-15/`.

The documentation audit and local verification evidence are recorded in
'artifacts/documentation_audit_2026-12-07.md' in the source repository.
Prior coordinated-release checks and the documentation audit cover
their recorded source revisions. Incoming checks for an actual submission
belong to its selected release revision.

On 2026-12-07, R 4.6.2 on Ubuntu checked the source tarball built with all
three vignettes from `ba2de5c`. Ordinary `R CMD check` returned
`Status: OK`. With remote incoming queries disabled, `R CMD check --as-cran`
completed with three notes covering the development version and Date, remote
clock verification, and unavailable HTML Tidy/V8 checks. The full incoming
run stopped because the CRAN index hostname did not resolve. Examples,
ordinary tests, vignette rebuilding and the PDF manual completed locally.
Windows and macOS incoming checks remain outstanding. The audit records
reproduced limitations of selected HMT, HHI and welfare methods for the
maintainer's release decision.

The economic corrections were subsequently checked at `213eb51` on
2026-12-07 with R 4.6.2. The ordinary package check returned
`Status: OK`. The local CRAN-style check returned the same three notes.
A network-permitted incoming attempt on that tarball still stopped at
the CRAN index hostname. The source repository records the numerical
regressions, independent review, and downstream implications in
`artifacts/economic_repairs_2026-12-07.md`.

The December 7 screening and calibration repairs at `e72ae78` passed
ordinary tarball checks, the fast and extended suites, examples and all
three vignette rebuilds on Ubuntu with R 4.6.2. With incoming disabled,
the CRAN-style check reported two notes for remote time verification and
unavailable HTML Tidy/R V8. The incoming index hostname failed to resolve
on both local attempts. The independent economic checks, downstream
findings and remaining platform checks are recorded in
`artifacts/screening_repairs_2026-12-07.md`.
