Run both scripts with Rscript from any directory, with all four modern packages
installed in dependency order in a fresh library on R_LIBS. Keep this suite
outside the CRAN tests so the base package has no expansion dependencies.

For a before/after check, run `Rscript --vanilla ci/economics.R /tmp/base.rds`
with an unused filename against the original packages. Repeat with the same
file and the candidate library. It compares the full recorded outputs at
tolerance 1e-7. Omit the filename for standalone checks.
Run `Rscript --vanilla ci/attachments.R` against the candidates. Use
`--baseline` only when testing older packages with distinct proposal wrappers.
It skips the new re-export checks. Each attachment order runs in a new process.

The standalone economics run requires model-specific checks at every expected
stage, tests default and explicit promotion routes, and compares selected
leadership and PCAIDS results to numerical benchmarks. The standard tariff
route reports effective costs. The accounting route reports physical costs.
Only the latter is the default for the Logit Bertrand fixture.
