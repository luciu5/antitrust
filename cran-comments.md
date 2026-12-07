## Preparation for the next antitrust submission

The published antitrust release is 0.99.33. The development branch documents
the fitted workflow, counterfactual paths, supported model registry, and
synthetic-market tools being prepared for a subsequent CRAN release. The
Workflow, Models, and Architecture vignettes are included in normal source
builds. The help pages explain model-specific conventions and how to migrate
older scripts.

Vertical bargaining and grim-trigger analysis now live in vertical and
coordination, respectively. The optional graphical interface remains
available separately through competitiontoolbox. The deprecated wrapper only
issues a migration message, so competitiontoolbox is no longer a suggested
package.

The documentation audit and local verification evidence are recorded in
'artifacts/documentation_audit_2026-12-07.md' in the source repository.
Prior coordinated-release checks and the documentation audit cover
their recorded source revisions. Incoming checks for an actual submission
belong to its selected release revision.
