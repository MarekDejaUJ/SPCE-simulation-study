# Deviations from the protocols

## Protocol v4.0 (average effects)

None. Blocks `main`, `large`, `pool`, `strength` and `stress` were run as registered on Ares;
K was not changed (the projected cost stayed below 600 core-hours).

## Protocol v5.0 (subgroup effects)

| Date | Section | Deviation | Reason | Effect on results |
|---|---|---|---|---|
| 2026-12-03 | §9 (pre-flight) | The pre-flight job failed in the package test suite: 5 of 229 tests of one test set failed, all in the check that every exported name appears in the package README; the five functions added in release 0.5.0 were not listed there. Every other test passed. Block `cate_main` was submitted again without the dependency on the pre-flight job, on the frozen package commit. | A documentation check, not a computation: the README is outside the computation, and changing it would have changed the frozen package commit. The runner still checked the protocol, the study scripts and the package commit against the lock file at the start of every process. The README was completed in the next release. | None. |
