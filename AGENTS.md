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
