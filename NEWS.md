# antitrust 0.99.36

- Fix calibration of Cournot models when an optimizer step would divide by zero. Scale parameters to the units of the market.
- Correct nested BLP share inversion. Add deterministic quadrature options, two-dimensional welfare integration and signed input-market calculations.
- Measure Bertrand pricing pressure at observed prices and compute Cournot cost reductions using each plant's exposure to newly acquired products.
- Normalize capacity-auction win probabilities after capacity changes and keep results aligned with bidder identities.
- Allow unlimited quotas in Logit capacity objects. The optional GUI is installed separately.
- Keep the legacy vertical bargaining and coordinated-effects interfaces available.
- Handle the unit-elastic limit in Cournot consumer welfare.
- Require MASS for generalized inverses and declare rmarkdown and bookdown as builders for the reference vignette.
- Add GitHub issue reporting and release notes.
