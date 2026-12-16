## antitrust 1.0.1

This update from 0.99.33 separates model fitting from merger simulation
and adds equilibrium checks, sequential counterfactuals and synthetic
markets. Vertical bargaining moved to vertical and grim-trigger analysis
to coordination. The Workflow vignette describes migration.

## Checks on December 16, 2026

R-devel r91103 on Debian 13, x86_64. R CMD check --as-cran on the
built source archive with online incoming checks enabled returned
zero errors, zero warnings and zero notes. All four vignettes and both
manuals rebuilt successfully.

## Reverse dependencies

We checked both CRAN reverse dependencies against 0.99.33 and 1.0.1.

* mergersim 0.2.0 passes with 0.99.33. Its vertical merger vignette
  calls the defunct vertical.barg() and fails to rebuild with 1.0.1.
  The proposed vignette patch rendered successfully with both versions.
* trade 0.8.6 has a new installation warning because stats and antitrust
  both export simulate. Excluding simulate from the stats import in a
  local build removed the warning. Both checks of that build reported
  only the pre-existing Rd note for the archived competitiontoolbox.

Both fixes still need release coordination. Refresh these results against
the published versions before submission.
