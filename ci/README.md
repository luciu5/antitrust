# Package QA

Run `Rscript ci/qa/run_qa.R . qa-output` from the package root. See
[the tier guide](../tests/testthat/TESTING.md) for extended checks.
The runner and its warning dispositions travel together in `ci/qa/`.

The [shared ioverse suite](https://github.com/oligopod/ioverse/tree/main/ci)
owns the four-package economic benchmarks and all 24 attachment orders.
Pushes to master test the exact antitrust commit. The shared repository
also runs the suite weekly. These jobs keep the extensions out of the
package's CRAN dependencies.

The [coordinated release tools](https://github.com/oligopod/ioverse/tree/main/ci/release)
now live with the shared suite. Historical release evidence stays under artifacts/.
