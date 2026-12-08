# antitrust synthetic QA run

Generated: 2026-12-08 03:16:11 UTC
Commit: `unavailable`
R: `R version 4.6.2 (2026-10-29)` on `x86_64-pc-linux-gnu`
BLAS: `/usr/lib/x86_64-linux-gnu/blas/libblas.so.3.10.0`; LAPACK: `NA`
Package tarball: `antitrust_0.99.43.9000.tar.gz` (MD5 `f76cbc3c90b2fa261bbf275e916f5fb7`)
Test tier: `fast`
Formal expectations: 1951; status: PASS
Warnings captured: 90; unclassified: 1

## Warning dispositions

Warnings are recorded rather than fatal under the QA policy. Every warning is retained in `warnings.csv`; an unclassified warning is a review item.

- `no-merger-identity` — sim BLP initialization: 'ownerPost' and 'ownerPre' are the same
- `default-assumption` — sim CES initialization: 'demand.param' does not contain either 'alpha' or 'shareInside'. Setting shareInside=1 and alpha=NULL.
- `default-assumption` — sim bargaining CES initialization: 'demand.param' does not contain either 'alpha' or 'shareInside'. Setting shareInside=1 and alpha=NULL.
- `default-assumption` — sim second-score CES initialization: 'demand.param' does not contain either 'alpha' or 'shareInside'. Setting shareInside=1 and alpha=NULL.
- `no-merger-identity` — no-merger identity: 'ownerPost' and 'ownerPre' are the same
- `calibration-fit` — oracle CES calibration: 'calcSlopes' optimizer may not have found a good solution. Objective: 0.000543835044265965
- `economic-input` — oracle Linear calibration: Matrix of demand slopes coefficients is not symmetric. Demand parameters may not be consistent with utility maximization theory.
- `economic-input` — BLP no-outside contraction: Negative marginal costs were calibrated for the following firms: Prod1,Prod2
- `ignored-input` — specify Logit contract: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — legacy supplied Logit contract: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — respecified Cournot fit: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `capacity-boundary` — LogitCap direct simulation: utilization is greater than capacity
- `capacity-boundary` — LogitCap direct simulation: utilization equal capacity for all products
- `diagnostic-fallback` — show method: 'insideSize' is missing; using normalized shares instead of quantities. Producer-surplus results are not in market units.
- `no-merger-identity` — deterministic BLP first run: 'ownerPost' and 'ownerPre' are the same
- `no-merger-identity` — deterministic BLP second run: 'ownerPost' and 'ownerPre' are the same
- `default-assumption` — CES no-outside monopoly: 'demand.param' does not contain either 'alpha' or 'shareInside'. Setting shareInside=1 and alpha=NULL.
- `calibration-fit` — CES AG no-outside monopoly: 'calcSlopes' optimizer may not have found a good solution. Objective: 0.000713183359812033
- `ignored-input` — LogLin unit-elastic boundary: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'LogLin', shares will be ignored.
- `no-merger-identity` — test-blp-conduct-regressions.R::sigma-zero Auction2ndBLP margins match homogeneous Auction2ndLogit: 'ownerPost' and 'ownerPre' are the same
- `no-merger-identity` — test-blp-conduct-regressions.R::sigma-zero BargainingBLP margins match homogeneous BargainingLogit: 'ownerPost' and 'ownerPre' are the same
- `coefficient-domain-clipping` — test-blp-integration-regressions.R::calcMeanval keeps wrong-mean correction consistent with draw clipping: 1 out of 3 individual price coefficients had the wrong sign before clipping (weighted mass 0.2). They were clipped to enforce correct sign (negative).
- `coefficient-domain-clipping` — test-blp-integration-regressions.R::calcMeanval keeps wrong-mean correction consistent with draw clipping: 1 out of 3 individual price coefficients had the wrong sign before clipping (weighted mass 0.5). They were clipped to enforce correct sign (positive).
- `ignored-input` — test-counterfactual.R::Counterfactual supports exit and rejects model changes: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::flat Logit and CES translations require and use target primitives: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::flat Logit and CES translations require and use target primitives: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CES', shares will be ignored.
- `no-merger-identity` — test-local-demand-translations.R::flat Logit and CES translations require and use target primitives: 'ownerPost' and 'ownerPre' are the same
- `ignored-input` — test-local-demand-translations.R::demand translations retain bargaining primitives: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::demand translations retain bargaining primitives: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CES', shares will be ignored.
- `no-merger-identity` — test-local-demand-translations.R::demand translations retain bargaining primitives: 'ownerPost' and 'ownerPre' are the same
- `ignored-input` — test-local-demand-translations.R::flat Logit/CES translations retain Cournot conduct: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::flat Logit/CES translations retain Cournot conduct: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CES', shares will be ignored.
- `no-merger-identity` — test-local-demand-translations.R::flat Logit/CES translations retain Cournot conduct: 'ownerPost' and 'ownerPre' are the same
- `ignored-input` — test-local-demand-translations.R::Logit auction2nd respecification uses outside-good mean utilities: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::Logit auction2nd respecification retains mean utilities without an outside good: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::auction2nd to Logit reconstructs price-dependent mean utilities: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::nested-to-flat transitions are structural restrictions: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'LogitNests', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::nested-to-flat transitions are structural restrictions: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `no-merger-identity` — test-local-demand-translations.R::nested-to-flat transitions are structural restrictions: 'ownerPost' and 'ownerPre' are the same
- `ignored-input` — test-local-demand-translations.R::nested-to-flat transitions are structural restrictions: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CESNests', shares will be ignored.
- `default-assumption` — test-local-demand-translations.R::nested-to-flat transitions are structural restrictions: 'demand.param' does not contain either 'alpha' or 'shareInside'. Setting shareInside=1 and alpha=NULL.
- `ignored-input` — test-local-demand-translations.R::nested-to-flat transitions are structural restrictions: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CES', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::nested Logit/CES translations preserve nests and derive curvature: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'LogitNests', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::nested Logit/CES translations preserve nests and derive curvature: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CESNests', shares will be ignored.
- `no-merger-identity` — test-local-demand-translations.R::nested Logit/CES translations preserve nests and derive curvature: 'ownerPost' and 'ownerPre' are the same
- `ignored-input` — test-local-demand-translations.R::flat-to-nested transitions require all new structural primitives: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::flat-to-nested transitions require all new structural primitives: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'LogitNests', shares will be ignored.
- `no-merger-identity` — test-local-demand-translations.R::flat-to-nested transitions require all new structural primitives: 'ownerPost' and 'ownerPre' are the same
- `ignored-input` — test-local-demand-translations.R::flat-to-nested transitions require all new structural primitives: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CES', shares will be ignored.
- `default-assumption` — test-local-demand-translations.R::flat-to-nested transitions require all new structural primitives: 'demand.param' does not contain either 'alpha' or 'shareInside'. Setting shareInside=1 and alpha=NULL.
- `ignored-input` — test-local-demand-translations.R::flat-to-nested transitions require all new structural primitives: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CESNests', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::first-order Linear and LogLin translations are canonical: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::first-order Linear and LogLin translations are canonical: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Linear', shares will be ignored.
- `no-merger-identity` — test-local-demand-translations.R::first-order Linear and LogLin translations are canonical: 'ownerPost' and 'ownerPre' are the same
- `ignored-input` — test-local-demand-translations.R::first-order Linear and LogLin translations are canonical: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'LogLin', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::first-order Linear and LogLin translations are canonical: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CES', shares will be ignored.
- `default-assumption` — test-local-demand-translations.R::first-order Linear and LogLin translations are canonical: 'demand.param' does not contain either 'alpha' or 'shareInside'. Setting shareInside=1 and alpha=NULL.
- `ignored-input` — test-local-demand-translations.R::AIDS can be translated to tangent Linear and LogLin demand: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Linear', shares will be ignored.
- `no-merger-identity` — test-local-demand-translations.R::AIDS can be translated to tangent Linear and LogLin demand: 'ownerPost' and 'ownerPre' are the same
- `ignored-input` — test-local-demand-translations.R::AIDS can be translated to tangent Linear and LogLin demand: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'LogLin', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::respecification is deterministic, explicit, and non-mutating: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::respecification is deterministic, explicit, and non-mutating: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CES', shares will be ignored.
- `no-merger-identity` — test-local-demand-translations.R::respecification is deterministic, explicit, and non-mutating: 'ownerPost' and 'ownerPre' are the same
- `ignored-input` — test-local-demand-translations.R::translation validates CES and nested-Logit parameter domains: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::translation validates CES and nested-Logit parameter domains: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CES', shares will be ignored.
- `default-assumption` — test-local-demand-translations.R::translation validates CES and nested-Logit parameter domains: 'demand.param' does not contain either 'alpha' or 'shareInside'. Setting shareInside=1 and alpha=NULL.
- `ignored-input` — test-local-demand-translations.R::respecify preserves output/input orientation and disables update: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — test-local-demand-translations.R::respecify preserves output/input orientation and disables update: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CES', shares will be ignored.
- `no-merger-identity` — test-local-demand-translations.R::respecify preserves output/input orientation and disables update: 'ownerPost' and 'ownerPre' are the same
- `ignored-input` — test-model-api-contracts.R::respecify retains source baseline metadata: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CES', shares will be ignored.
- `no-merger-identity` — test-model-api-contracts.R::respecify retains source baseline metadata: 'ownerPost' and 'ownerPre' are the same
- `no-merger-identity` — test-moncom-blp.R::MonCom BLP uses the integrated draw-level own derivative: 'ownerPost' and 'ownerPre' are the same
- `no-merger-identity` — test-moncom-blp.R::MonCom BLP sigma zero has the homogeneous Logit limit: 'ownerPost' and 'ownerPre' are the same
- `no-merger-identity` — test-moncom-blp.R::MonCom BLP ownership is irrelevant but cost shocks are not: 'ownerPost' and 'ownerPre' are the same
- `ignored-input` — test-moncom.R::MonCom known primitives use the ordinary specify and sim APIs: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `ignored-input` — test-moncom.R::MonCom is a first-class conduct transition: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `economic-input` — test-moncom.R::MonCom is a first-class conduct transition: Negative marginal costs were calibrated for the following firms: Prod1,Prod2
- `ignored-input` — test-moncom.R::MonCom Cournot transitions work for CES when both targets are complete: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'CES', shares will be ignored.
- `ignored-input` — test-moncom.R::Bertrand and MonCom differ on multiproduct ownership but both respond to costs: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Logit', shares will be ignored.
- `no-merger-identity` — test-release-economic-regressions.R::input BLP solves its level FOCs instead of accepting a tail root: 'ownerPost' and 'ownerPre' are the same
- `no-merger-identity` — test-screening-and-auction-regressions.R::Cournot reductions internalize each partner at baseline quantities: 'ownerPost' and 'ownerPre' are the same
- `no-merger-identity` — test-screening-and-auction-regressions.R::Observed heterogeneous retention identifies the known Logit price coefficient: 'ownerPost' and 'ownerPre' are the same
- `calibration-fit` — test-screening-and-auction-regressions.R::CES and AIDS pricing pressure uses physical quantity responses: 'calcSlopes' optimizer may not have found a good solution. Objective: 0.000219214180619338
- `no-merger-identity` — test-sequential-counterfactuals.R::quality applies a sigmaNest-scaled choice-weight change to LogitBLP: 'ownerPost' and 'ownerPre' are the same
- `unclassified-review-required` — test-signed-input-rates.R::capacity Logit input rates satisfy level FOCs and capacity bounds: 'calcPrices' may not have fully converged. 'nleqslv' termcd: 2
- `no-merger-identity` — test-structural-public-hooks.R::cost shocks preserve multiplicative and second-score additive conventions: 'ownerPost' and 'ownerPre' are the same
- `ignored-input` — test-synthetic-market.R::Linear Bertrand identifies only slope scale from the reference margin: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'Linear', shares will be ignored.
- `ignored-input` — test-synthetic-market.R::Log-linear Bertrand identifies elasticity scale from a singleton reference FOC: 'shares' argument is only used for BLP demand (for BLP contraction mapping). For 'LogLin', shares will be ignored.
- `no-merger-identity` — test-welfare-expenditure.R::BLP compensation follows the fitted choice set for every weighted draw: 'ownerPost' and 'ownerPre' are the same
- `no-merger-identity` — test-zeta-equilibrium.R::post-merger price updates preserve conduct-specific roots with exit and unequal retention: 'ownerPost' and 'ownerPre' are the same

## Reproduction

Run `Rscript ai/package_audit/run_qa.R .` from a clean checkout. The runner builds a temporary tarball, runs the formal testthat suite, records fixture hashes and session details, and writes machine-readable outputs to the selected output directory.
