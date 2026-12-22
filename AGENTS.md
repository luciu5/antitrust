Routine implementation may be performed directly on `master`, the maintained default branch. The `refactor` migration is integrated; do not recreate that branch. Start any necessary isolated task branch from `master`.
Preserve uncommitted local changes.
Legacy S4 economics are the behavioral source of truth.
calibrate, update, respecify, counterfactual, and simulate have distinct semantics.
Registries list complete implemented models, not arbitrary demand × conduct combinations.
respecify() must not secretly recalibrate.
Synthetic-market code must respect multi-product ownership and test FOCs.
Test economic behavior, not just object construction.
trade depends on/reuses antitrust; synthetic-market design and realization are antitrust-owned.
Report tests and substantive changes; never claim a test was run when it wasn't.
Every permanent test must name a plausible material economic, numerical, API, or
cross-package failure that other tests would miss. Prefer independent FOCs and
identities to snapshots or construction checks. Label migration parity A
(permanent), B (temporary with a sunset), or C (legacy trap). Deep-test distinct
economic logic; use representative smoke checks for syntactic variants. Route
expensive statistical validation to an explicit extended tier.

## oligopod dependency versioning

- When a change to `antitrust` affects its public interface or behavior that
  downstream packages rely on, increment its development version in
  `DESCRIPTION` in the same commit. Reusing a version can cause R-universe
  to install a stale binary that still satisfies the version requirement.
- For each affected package, set the minimum `antitrust` version in
  `DESCRIPTION` to the first version that provides the required behavior.
  Keep applicable `Remotes`, installer requirements, and QA pins aligned
  with the tested dependency revisions.
- Before interpreting integration failures, verify the installed version,
  library path, and source revision or build provenance. Rebuild stale
  dependencies and rerun the affected checks before changing model code
  or test tolerances.

## Shared ioverse practices

### Issues and review

- Use [oligopod/ioverse issues](https://github.com/oligopod/ioverse/issues)
  for cross-package work, unresolved model limitations and decisions that
  future maintainers will need. Search first. Link the affected repositories,
  reproducer or evidence, decision rationale and completion criteria.
  Record the resolving commit and checks on the issue.
- Routine documentation, maintenance and straightforward fixes may go
  directly to the maintained branch. For substantive changes to equilibrium
  solvers, welfare calculations, estimation, mathematical derivations or
  shared APIs, use a short-lived branch and a pull request, even for a
  small diff. Link related issues with the full repository and issue number.
- Before merging those changes, have an independent AI reviewer examine
  the diff, assumptions, equations, edge cases and downstream effects.
  Ask for an independent calculation or counterexample where feasible.
  Record findings, responses and test evidence in the pull request.
  Resolve material findings and verify relevant checks before merging.

### Scientific checks

- Add a permanent regression test for every confirmed economic bug.
  Reproduce the failure before the fix and demonstrate the corrected
  result against an independent identity, benchmark or invariant. Put
  package-specific tests in the owning repository and cross-package
  scenarios in ioverse. Report what ran, including skips and limitations.
- Use low-resource antitrustBayes checks by default. Prefer small fixtures,
  supplied parameters and fixed draws. Match draws by ID across scenarios.
  Reserve Stan compilation, sampling and expensive recovery experiments
  for explicitly requested work or designated extended runs.

### Coordinated publication

- For changes spanning dependent packages, prepare reviewed candidates
  without merging directly into branches tracked by R-universe. Follow the
  [staged publication procedure](https://github.com/oligopod/ioverse/blob/main/ci/release/README.md).
  Review the final candidate SHAs before promotion. Candidate uploads use
  `push_coordinated_release.py --push`. Default-branch promotion uses
  `publish_universe.py --check-remote` followed by `--publish` in ioverse.
- Let each stage verify upstream versions, commit IDs and platform checks.
  Stop on failure and resume with the same reviewed inputs. Do not bypass
  these checks with simultaneous default-branch pushes. Verify published
  archives against the release manifest. Defer GitHub Releases until CRAN
  publication.
