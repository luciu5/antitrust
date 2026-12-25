# antitrust 1.0.1.9020

- Rename the state argument from `preMerger` to `pre`. For each counterfactual
  step, `pre = TRUE` reads the state immediately before the step and
  `pre = FALSE` reads its outcome. The defaults are unchanged.

# antitrust 1.0.1.9019

- Accept `conduct` as a named alias for `supply` in `synthetic_market()`.
  If both are supplied they must identify the same conduct model.

# antitrust 1.0.1.9018

- Keep the modeled outside share consistent with the Logit and second-score
  auction normalization when inside shares are close to one.
- Retain conditional margin information in second-score Logit auctions
  without prices. Honor explicit expected-payment comparisons.
- Normalize level price indices over the comparable products in the basket.

# antitrust 1.0.1.9017

- Calibrate nested Logit input markets from observed shares and buyer markdowns.

# antitrust 1.0.1.9016

- In input markets, `combine = TRUE` gives the replacement offer the higher
  marginal value to the buyer. The PNB example compares one deposit offer
  with two rates under common ownership.

# antitrust 1.0.1.9015

- Use observed deposit markdowns to calibrate the Philadelphia National Bank
  example and compare its rate effects with the specified BLP example.
- Store the canola study's assumed crush margin and inverse demand intercept.

# antitrust 1.0.1.9012

- Add InBev and Anheuser-Busch beer pricing and Arch Coal mine production
  examples. Both simulate changes in ownership using published inputs.

# antitrust 1.0.1.9011

- Match supplied nested Logit and CES scales by label and retain the
  full nest vector when a singleton contributes no free parameter.
- Preserve the CES outside-good specification across entry and report zero
  quantity shares for inactive products.
- Normalize nested Logit market elasticity by active inside sales.
- Compare CES expenditure shares in calibration diagnostics. Report
  missing discrepancies when a specification lacks observed shares.

# antitrust 1.0.1.9010

- Flat Bertrand Logit ALM solves an admissible single-margin, known-elasticity
  calibration directly for a wholly owned anchor portfolio. Other flat ALM
  fits use dimensionless prices and slope parameters. Changing currency units
  preserves fitted proportional margins and the estimated outside share.

# antitrust 1.0.1.9009

- Solve flat Logit Bertrand margin calibration analytically so that changing
  currency units preserves fitted margins.
- Retry BLP calibration with the selected run's warm start if the final
  cold contraction fails, and report a calibration error if both fail.
- Keep extreme trial values finite during Logit Cournot optimization.
  Check input markdowns with the correct sign and use current expenditure
  shares for CES Cournot margins after a counterfactual.
- Qualify horizontal specification calls in case examples so they also
  work with vertical attached.

# antitrust 1.0.1.9008

- Add JetBlue/Spirit, Kroger/Albertsons and Altria/JUUL market examples.

# antitrust 1.0.1.9007

- Add ten market datasets with cited examples and identify the Bazaarvoice
  and PowerReviews inputs in procurement.

# antitrust 1.0.1.9005

- Validate homogeneous Cournot ownership matrices against the number of
  plants so mergers with more than two plants work again.
- Preserve pre-shock quality in nested Logit, nested CES and BLP welfare
  calculations. Only reuse initial prices for linear welfare comparisons
  when no entry or quality change has intervened.

# antitrust 1.0.1.9004

- Compare linear Bertrand outcomes across steps and report the required
  ownership matrix dimensions when the product set changes.

# antitrust 1.0.1.9003

- Use conditional within-nest shares in standard nested Logit calibration.
- Solve no-outside-good Logit Cournot prices by portfolio where possible.
  Check the margin equations and warn when a deal changes the reference
  portfolio. Stabilize shares for large common price shifts.

# antitrust 1.0.1.9002

- Move integration checks and coordinated release tools to ioverse. Keep the retired GUI entry point as a warning only.

# antitrust 1.0.1.9001

- Add `compare()` for final predictions and within-model counterfactual changes.

# antitrust 1.0.1

- Solve homogeneous Cournot and Stackelberg games subject to output and plant capacity constraints. Report physical marginal costs. Stackelberg calibration and simulation now account for joint follower responses. Recalibrate existing fits before comparing merger estimates.

- Check homogeneous Cournot and Stackelberg output against physical costs and dispatch path diagnostics to each solved model.
- The shared PNB application now includes all 39 banks, annual rates on total deposits and operating markdowns. Use `bank` for labels and compute shares from quantities and an explicit outside share. Ownership uses holding company IDs.

- Use `calibrate_model()` and `specify_model()` to dispatch on model specifications. Saved update calls now identify their calibration package.

- Convert statutory rates to buyer-price fractions with `tariff_rate()`. A 25% statutory duty is a 20% share of the buyer price.
- Compute Cournot consumer welfare at and near unit elasticity using the logarithmic limit.
- Honor `mktElast` in observed synthetic PCAIDS markets. Plain and nested PCAIDS calibration warn when assuming -1.
- Warn when an entrant defaults to buyer power 0.5 and any incumbent differs.

- Correct quality changes in specialized Logit models. A positive shock now increases choice weight even when baseline utility is negative or zero. Nested Logit uses the within-nest scale.
- Check stored outcomes with `checkEquilibrium()`. The full option differentiates each eligible firm's portfolio profit with rival prices fixed.
- Correct the optional `isMax` check and report unavailable curvature for unsupported objectives.
- Mark synthetic first-order residuals verified only when they satisfy the reported tolerance.

# antitrust 1.0

The fitted workflow separates market calibration from simulation. Calibrate
with `calibrate()` or supply structural parameters with `specify()`, then pass
the fit and a `counterfactual()` to `simulate()`. The direct constructors
remain available for one-off simulations.

- Add three worked datasets. Use `beer` for multiproduct pricing, `procurement` for auction calibration with one known cost, and `pnb` for deposit competition with heterogeneous depositors.
- Label and compose counterfactual steps with `add_step()`, change ownership by product name, and add entrants with an optional starting price. Use `result_at()` to retrieve a step by label and inspect the whole path with `summary()`, `calcPrices()` and `CV()`.
- Baseline prices, margins, marginal costs, shares, quantities, revenues, producer surplus, elasticities and diversion can be calculated directly on an `AntitrustFit`. `coef(fit)` retrieves its structural parameters. Requests for post-merger outcomes, price changes, compensating variation, UPP or CMCR on a fit now direct the caller to simulate a proposal.
- Recompute fitted Bertrand UPP for unequal product prices, changes in seller retention and input rates. The corrected profit gradient can reverse the direction of pricing pressure.
- Recompute capacity-auction bidder probabilities and conditional outcomes following capacity changes or reordering of supplier rows. Post-merger capacities are normalized only for the conditional winning shares.
- Recompute Cournot CMCR for multiple merging firms, unchanged ownership or party-specific price-relative standalone screens. Market cost percentages use the baseline cost of the affected units.
- Refit observed-margin Logit-Bertrand and CES-Bertrand markets with heterogeneous retention within a portfolio. Demand calibration now uses retained margins before recovering costs and simulating mergers.
- Correct compensating variation for BLP fits with no outside alternative and for flat and nested CES demand at posted output prices. Recalculate monetary welfare and expenditure percentages for affected analyses.
- Enforce merging-party eligibility in the 2010 hypothetical monopolist test, count equality at the threshold, and validate general Cournot plant and product indices separately. Input Logit coalitions can optimize over signed rates. Proportional changes require positive baseline rates.
- Compute general Cournot concentration with the selected state's plant ownership, counting each fully owned firm once per market. The nested CES singleton warning now reports the fitted zero convention.
- Add a Monte Carlo vignette with paired Logit-Bertrand simulations of market structure, cost savings and product quality.
- Expand the installed Workflow, Models, and Architecture guides. Examples cover fitted costs, price and welfare effects, efficiency sensitivity, conduct comparisons, BLP calibration, and migration from direct constructors.
- Document class-specific conventions for diversion, HMT, auction payments and margins, signed input rates, and output scales. The family help pages give calibration equations for nested Logit, nested CES, LA-AIDS and capacity-constrained auctions. The reference index groups help topics by task.
- Add checked `solver = "zeta"` equilibrium updates for supported differentiated models. Allow signed simulated rates in supported input Logit and BLP models and retain the optional positive price domain.
- Preserve plain Logit auction value indices, incremental cost shocks, and active products when advancing sequential counterfactuals. This maintains the solved post-state as the next baseline without recalibration.
- Vectorize nested `elast()` for BLP over draws, and return zero instead of NaN for draws whose inside shares underflow.
- Solve input-market (signed-rate) BLP level FOCs and level margins with the analytic share Jacobian from `elast(partial = TRUE)` instead of a numerical Jacobian of `calcShares()`.
- Select the input-market level-FOC solver and level margins by inheritance rather than exact class name, so subclasses of `LogitBLP` (and `Logit`) are solved like their parent classes.
- Fix nested shares in the `calcMeanval()` BLP contraction, which omitted the within-nest factor `H^(sigmaNest - 1)`; nested models now recover mean utilities consistent with `calcShares()`.
- Compute BLP nested shares and log inclusive values with one max-shifted kernel in `calcShares()`, `calcSlopes()`, `calcMeanval()` and `CV()`, so draws with utilities beyond the range of `exp()` stay finite and calibration no longer clips utilities at +/-700.
- Add an opt-in SQUAREM-accelerated contraction for the legacy supplied-parameter BLP route (`contractionMethod = "squarem"` in the demand parameters). Its damped fixed point remains the default. Retain `contractionTol`, `contractionMaxIter` and `contractionMethod` when `calcSlopes()` rebuilds the slopes.

# antitrust 0.99.43

Development milestone after CRAN 0.99.33.

- Keep homogeneous Cournot calibration inside its finite objective domain and scale optimization across price and quantity units.
- Separate calibration, structural specification, updating, model translation and simulation while retaining established S4 result methods.
- Add reusable counterfactual paths and ownership-aware synthetic markets.
- Correct signed input BLP equilibria, fractional ownership weights, rare-share convergence, and legacy heterogeneous draw reconstruction.
- Use `coordination` for price leadership and repeated-game models, and `vertical` for vertical bargaining. The deprecated graphical interface redirects users to `competitiontoolbox::ct_shiny()`.
