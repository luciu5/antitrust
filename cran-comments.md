## antitrust 0.99.36

This maintenance update from 0.99.33 preserves the vertical bargaining
and coordination interfaces. It fixes nested BLP inversion, auction
accounting, pricing pressure, Cournot calibration, cost reductions and
welfare at unit elasticity. Unbounded Logit quota objects remain valid.
The deprecated GUI launcher no longer requires an archived package.

The two published reverse dependencies, mergersim 0.2.0 and trade 0.8.6,
both passed R CMD check unchanged. The vertical merger vignette in
mergersim rebuilt without a patch. The separate synthetic QA run passed.
The price leadership test intentionally requests slack without timing
parameters and reports the immediate payoff difference.

## Verification on 2026-12-16

R-devel r91103, Debian 13, x86_64. R CMD check --as-cran with online
incoming checks enabled. No errors, warnings or notes. The reference manual was rebuilt from its R Markdown source.

Tested archive SHA-256

`1c6a1328599cbfb5478e50b2751044544f1be111b46e5afd390ad43752bd6b3b`
