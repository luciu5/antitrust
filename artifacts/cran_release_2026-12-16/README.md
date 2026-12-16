# antitrust 1.0.1 checks, December 16, 2026

Built from `48939e0` plus the installation and example edits to README.md
in this commit. Both this directory and cran-comments.md are excluded by
.Rbuildignore. The tested archive antitrust_1.0.1.tar.gz has SHA-256
`ad049d71f0b48f779dd712953370e91a77f58e0368bab5af8a400f4041f44601`.

## Candidate

R-devel r91103 (2026-12-15), x86_64 Linux, Debian 13.

```sh
R CMD build antitrust
_R_CHECK_CRAN_INCOMING_REMOTE_=true R CMD check --as-cran antitrust_1.0.1.tar.gz
```

Status was OK with zero errors, warnings or notes. The online incoming
check, examples, all four vignette rebuilds and both manuals passed.
The default testthat run recorded 1,941 passes, 75 skips, 76 test-level
warnings and no failures. A separate rerun reproduced the 76 warnings,
including 43 identical-ownership messages, 22 BLP shares messages and
one calcSlopes optimizer warning.

The fitted and direct README examples gave the same three percentage
price changes (11.43, 15.56 and 1.71). All four guides were installed.

## CRAN reverse dependencies

The CRAN source index identified two reverse dependencies. Install
antitrust 0.99.33 and 1.0.1 in separate libraries. For each library,
put it first in R_LIBS, verify packageVersion("antitrust") and run the
following in a separate directory with the original CRAN archives.

```sh
_R_CHECK_FORCE_SUGGESTS_=false R CMD check trade_0.8.6.tar.gz
_R_CHECK_FORCE_SUGGESTS_=false R CMD check mergersim_0.2.0.tar.gz
```

| CRAN package | With 0.99.33 | With 1.0.1 |
| --- | --- | --- |
| mergersim 0.2.0 | OK | One error rebuilding the vertical merger vignette |
| trade 0.8.6 | One note | One installation warning and the same note |

The [mergersim patch](../cran_release_2026-12-15/mergersim-0.2.0.patch)
applied to the CRAN source. The patched vertical merger vignette rendered
with both versions. The original calls the now defunct `vertical.barg()`.

The two broad imports in trade cause `stats::simulate` to replace
`antitrust::simulate` during installation. In a temporary copy of 0.8.6,
excluding `simulate` from the stats import (`import(stats,except=simulate)`
in NAMESPACE, with the matching change in R/TariffClasses.R) eliminated
the warning. After rebuilding, both checks reported only the existing
Rd cross-reference note for the archived competitiontoolbox package.

These are local compatibility tests. Recheck the published reverse
dependencies before submitting. Development trade 0.9.1 already requires
antitrust 1.0.1 and coordination 0.1.1, so it cannot precede them on CRAN.
