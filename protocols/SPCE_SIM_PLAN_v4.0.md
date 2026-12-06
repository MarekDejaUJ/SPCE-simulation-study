# SPCE simulation study: protocol v4.0

Frozen on 30 November 2026, before any replication of the study was computed. A lock file
recorded the SHA-256 of the protocol file, the package commit and the SHA-256 of the study
scripts. This copy gives the text of the protocol without the file paths of the working
repository and without notes on the computing workflow; the frozen file and its lock file are
available from the author on request. Departures from the protocol are listed in
`DEVIATIONS.md`. Protocol v3.0 was the pilot study.

## 1. Aim

The pilot (protocol v3.0, 130,000 panels) showed that the test is exact under random
assignment, that route M loses its level under selection on level from 30 treated units, and
that the rule that held everywhere had low power. This study answers three questions for the
revised settings of §2, on seeds that did not exist before the freeze:

1. **How many treated cases does an evaluation need?** Power curves on a fine grid of effect
   sizes and the smallest effect with power 0.80, for 10, 20, 30, 40, 50, 100 and 200 treated
   researchers.
2. **Do the revised settings keep the level** under random assignment, under selection on
   level in both directions and under selection on a transitory shock, for every group size?
3. **Where does the reliability end?** Stronger selection, a larger control pool, effects on
   the count scale, unequal effects, unit trends and lognormal levels.

Not in this study: comparison with other methods; staggered onsets; subgroup effects.

## 2. Method under test

SPCE as implemented in the Julia package SPCE.jl, release 0.4.0 (the commit recorded in the
lock file), with the configuration `study_config()` of the study scripts. Nothing is tuned
after the freeze.

| Constant | Value | Pilot (v3.0) |
|---|---|---|
| Pre-treatment periods, post periods | 1–6, 7–10 | same |
| Weights | leave-one-out, distance-penalised, ridge 1e-6 × mean squared deviation of the window vectors | same |
| Penalty grid | 0 and 10^-2, 10^-1.5, …, 10^2; chosen by one-period-ahead holdout | same |
| Solver certificate | relative KKT residual ≤ 1e-8; without it the replication is not evaluable | same |
| Tie tolerance (support, penalty choice) | 1e-6 relative | same |
| Support | all units (no support screen) | units with fit score at or below the 0.75 quantile |
| Level strata | none (one stratum) | floor(n1 / 10) bins |
| Held-out lead periods of route D | three (periods 4–6), their gaps averaged; weights fitted on periods 1–3 | one (period 6); weights on 1–5 |
| Reference distribution | 9,999 random relabellings; p = (1 + count) / 10,000 | same |
| Level | 0.05; rejection when p ≤ 0.05 | same |

Why the three changes (evidence in §12, development seeds): with level strata, route D was
biased under selection on level from 30 treated units, because the stratifying level includes
the held-out period; one held-out period made route D noisy; without the support screen the
robust rule kept its level in every condition tried, detected smaller effects, most clearly in
small groups, and kept every treated unit, at the price of a larger bias of route M under
selection on level.

Three decision rules are computed on every panel and compared:

- **Route M** (matched): weights fitted on periods 1–6; studentized statistic.
- **Route D** (lead-differenced): weights fitted on periods 1–3; the mean gap of periods 4–6 is
  subtracted from the post-period gaps; studentized statistic.
- **Robust rule**: reject only when routes M and D both reject; interval from the smaller lower
  end to the larger upper end of the two routes' intervals.

Also recorded for routes M and D: the plain statistic with its exact interval, the
falsification tests of the package (pseudo-onset inside the pre-treatment period) and the
sensitivity bound.

## 3. Data-generating mechanism

Code: `code/dgp.jl`, unchanged from the pilot. N = n1 + n0 units, 10 periods.

**Untreated outcomes.** Unit level μ_i is Pareto with shape α and scale 1.5 · 2^(-1/α), so the
median is 1.5 for every α. Log multiplier u_it is a stationary AR(1) with coefficient 0.6 and
standard deviation 0.4. Rate

    λ_it = μ_i · (1 + 0.05 (t - 1)) · exp(u_it - 0.08) · exp(γ_i (t - 5.5)),

with γ_i = 0 unless stated. Counts are Poisson(λ_it), drawn by inverse CDF from stored uniforms.
The outcome is Y_it = log(1 + count_it).

**Assignment** of exactly n1 units, separate from the panel, so one panel serves all regimes:

| Regime | Rule | Role |
|---|---|---|
| R0 | simple random sample | random assignment |
| R1 | Gumbel-top-k on β log μ_i | selection of high-level units |
| R1low | Gumbel-top-k on -β log μ_i | selection of low-level units |
| S1up | Gumbel-top-k on β_s u_i6 / 0.4 | selection on a transitory shock in the last pre-treatment period |
| S1down | Gumbel-top-k on -β_s u_i6 / 0.4 | the same, opposite sign |

Selection strength is the AUC of the selection variable between treated and untreated units at
prevalence 0.25. At the standard strength 0.65, β is the value of the earlier protocol v2.1
(0.72418212891 at α = 1.5, 0.97595214844 at α = 2, 1.4433288574 at α = 3) and β_s is calibrated
by the study scripts. At strength 0.75 (block `strength`) both are calibrated by the study
scripts. Calibrations use fixed seeds and are written to every provenance file.

**Effect** on treated units in periods 7–10, size δ in log points: log-additive (Y_it + δ)
unless stated.

## 4. Design

Within a panel every regime uses the same untreated outcomes (common random numbers).

**Effect sizes.** For a constant log-additive effect δ the residuals are r(0) + δ c, so the
p-value of "no effect" on outcomes shifted by δ equals the p-value of the null value -δ on the
untreated panel (tested in the package: `tau_grid`). One test per assignment therefore gives
the rejection decision at every effect of the grid δ ∈ {-1.0, -0.9, …, 1.0} (21 values) from
the same relabellings. Blocks `main`, `large`, `pool` and `strength` use this grid. Block
`stress` has effects for which the identity does not hold and applies δ ∈ {-0.6, -0.3, 0, 0.3,
0.6} one by one.

| Block | Cells | n1 | n0 | α | Regimes | K |
|---|---|---|---|---|---|---|
| `main` | 18 | 10, 20, 30, 40, 50, 100 | 3 n1 | 1.5, 2, 3 | all five | 5,000 |
| `large` | 1 | 200 | 600 | 2 | all five | 2,000 |
| `pool` | 3 | 10, 20, 30 | 10 n1 | 2 | all five | 5,000 |
| `strength` | 3 | 10, 30, 50 | 3 n1 | 2 | all five, selection strength 0.75 | 5,000 |
| `stress` | 12 | 10, 30, 50 | 3 n1 | 2 | R0, R1, R1low | 5,000 |

`stress` has one departure per cell: `count` (the effect multiplies the Poisson rate by exp(δ);
the count is redrawn from the same uniform), `het` (unit effects δ + 0.3 ξ_i, ξ_i standard
normal), `trend` (unit trends γ_i normal with standard deviation 0.05), `lognormal` (μ_i
lognormal with log-mean log 1.5 and log-sd 0.5; β of α = 2). In `het` cells the condition δ = 0
is a zero-mean heterogeneous effect and carries no level verdict.

Conditions of block `main`, per rule: **primary null conditions** (54): δ = 0 under R0, R1,
R1low in the 18 cells; **threat null conditions** (36): δ = 0 under S1up and S1down;
**primary power conditions** (108): δ = ±0.3 under R0, R1, R1low.

## 5. Estimands

- Test: the null hypothesis of no effect on any treated unit.
- Estimate and interval: the average effect on log(1 + citations) over periods 7–10 for the
  treated units in the analysis set (`truth_U`, the realised effect in the panel). Without a
  support screen the analysis set holds all units, so the target is the effect on all treated
  units.
- Retention (share of treated units in the analysis set) is recorded and equals 1 by design.

## 6. Seeds

seed64(s) = first 8 bytes of SHA-256(s) as a little-endian 64-bit integer; generator
Xoshiro(seed64(s)).

    panel          SPCEv4.0|stream=<token>|cell=<cell id>|rep=<5 digits>
    assignment     <panel string>|assign=<regime>
    relabellings   <assignment string>|an=<M, D, fM or fD>

`<token>` is the first 16 hexadecimal digits of the SHA-256 of the protocol file as frozen
(`5c9a0b66abb343ed`). No production replication can therefore have been computed before the
freeze, and the runner refused to start when the protocol file, the study scripts or the
package commit differed from the lock file. Development and test runs use the same strings
without `stream=<token>|` and are never reported as results. Results do not depend on the
number of processes or chunks.

## 7. Performance measures

Per (cell, regime, δ, rule), from `code/average/summarise.jl`:

| Measure | Definition | Monte Carlo error |
|---|---|---|
| Rejection rate at 0.05, 0.01, 0.10 (δ = 0 or the applied δ) | rejections / K | sqrt(p(1-p)/K) |
| Power curve | rejection rate at 0.05 for each δ of the grid | sqrt(p(1-p)/K) |
| Smallest effect with power 0.80, positive and negative | linear interpolation of the power curve between grid points; "above 1" when the curve stays below 0.80 | sqrt(0.16/K) divided by the slope of the curve there |
| Rejection rate, plain statistic | at 0.05 | sqrt(p(1-p)/K) |
| Evaluable rate; failure rate = 1 - evaluable rate | evaluable / K | same |
| Bias; RMSE (routes M and D) | estimate - `truth_U` | SD / sqrt(K_ev); bootstrap, 2,000 draws |
| Coverage of the 95% interval (studentized; plain) | covered / K_ev | sqrt(c(1-c)/K_ev) |
| Share of bounded intervals; interval width | bounded / K_ev; median | binomial; distribution-free 95% interval |
| Retention | mean of kept treated / n1 | SD / sqrt(K) |
| Falsification rejection rate | at 0.05 | sqrt(p(1-p)/K) |
| Sensitivity | share with rejection up to Γ = 1.5; median Γ* | binomial; order statistics |
| Time per condition | mean seconds | SD / sqrt(K) |

A replication is not evaluable for a rule when the preparation or the test raises an error,
when a weight problem of the fits in use lacks its certificate, when the analysis set has no
treated or no control unit, or, for the robust rule, when either route is not evaluable; the
reason is recorded in every row. A replication that is not evaluable stays in every
denominator of a rejection rate and counts as a non-rejection. No table shows a number without
its error.

## 8. Rules fixed in advance

### 8.1 Level verdict (null conditions: δ = 0, no heterogeneity)

From the interval p ± 1.96 · MCSE of the rejection rate at 0.05: **calibrated** if inside
[0.025, 0.075]; **anti-conservative** if entirely above 0.075; **conservative** if entirely
below 0.025; otherwise **indeterminate**. Coverage is judged by the mirrored rule on
[0.925, 0.975].

### 8.2 Exactness check (implementation check)

Under R0 the test has exact level for any sample size (Proposition 2 of the specification).
For every null condition under R0 and each of five rates (studentized at 0.01, 0.05, 0.10;
plain at 0.05; falsification at 0.05) the upper tail probability of the observed rejection
count under Binomial(K, level) is computed. A tail probability below 0.01 divided by the
number of such checks in the block is a flag. A flag means an implementation error: no result
of the block is interpreted until the cause is found and recorded in the deviations file.

### 8.3 Headline rule (block `main`)

**Criterion A:** the upper limit p + 1.96 · MCSE of the rejection rate at 0.05 is at most
0.075 in all 90 null conditions (primary and threat). **Criterion B:** the same in the 54
primary null conditions. The **headline rule** is the rule with the highest power score (mean
rejection rate over the 108 primary power conditions; ties: M before D before robust) among
the rules that meet criterion A; if no rule meets criterion A, among the rules that meet
criterion B, with the statement that the headline rule does not hold under selection on a
transitory shock; if no rule meets criterion B, no headline rule is named. The other rules are
always reported beside the headline rule.

### 8.4 Expectations stated before the run

From the experiments of §12: (i) the robust rule meets criterion A; (ii) route D meets
criterion B and exceeds 0.075 in threat conditions from about 30 treated units; (iii) route M
exceeds 0.075 under R1 from about 30 treated units; (iv) the robust rule's smallest effect with
power 0.80 under random assignment is about 0.63 at 10 treated units, 0.31 at 30, 0.24 at 50
and below 0.20 at 100. The results stand whether or not the expectations hold.

### 8.5 Reading of the other blocks

`large`, `pool`, `strength` and `stress` are reported with the same measures and verdicts and
do not change §8.3. Each cell is read against the `main` cell with the same α and n1.

### 8.6 No pruning

No cell, replication or condition is dropped; nothing is re-run to change a number; no
constant is changed after the freeze.

## 9. Execution

- Ares (ACK Cyfronet), partition `plgrid`, one array task per cell on one 48-core node, as 48
  single-thread Julia processes that share the cell's list of chunks; BLAS single-threaded.
  Julia 1.12.6 (official binary).
- Order: pre-flight job (package tests on the frozen commit; this also precompiles the package
  once; production stream check); block `main`; then `large`, `pool`, `strength`, `stress`.
  Rows go to the group storage in chunk files of 10 replications, written atomically; a
  resubmitted task skips finished chunks. Summaries are computed on Ares by the summary script.
- Verification: the files on the cluster are the frozen ones (SHA-256 against the lock file,
  printed by the pre-flight job and checked by the runner), and the run time is watched at the
  start of each block: within the first minutes the number of finished chunk files of the
  smallest cell is compared with the rate expected from §12; a block that runs at less than a
  third of the expected rate is cancelled, examined and resubmitted (finished chunks are kept),
  with an entry in the deviations file. No replication on a second machine is part of this
  protocol; the pilot's replication check (99,000 rows identical on two machines) concerns the
  same code family.
- Expected cost: about 300 core-hours. If block `main` shows that the whole study would exceed
  600 core-hours, K of blocks `pool`, `strength` and `stress` is 2,000.
- Every cell directory carries one provenance file per process (host, job, package commit,
  SHA-256 of the sources, of the study scripts and of this protocol, seed stream, calibration
  constants).

## 10. Outputs

- `summary.csv` per block (all measures of §7, the power curve in columns `pw_<δ>`) and
  `DECISION.txt` for block `main` (§8.3, with the table of smallest detectable effects by
  group size).
- Tables and figures by script from `summary.csv`: level by assignment and group size; power
  curves by group size and rule; smallest effect with power 0.80 against group size; bias,
  RMSE, coverage, retention; boundaries (strength, pool, stress); applicability map with three
  classes from §8.1 (level holds, level fails, undecided).
- Cost: seconds per panel by N and core-hours per block.

## 11. Limitations stated in advance

- The two revised settings were chosen on the data-generating family that the study uses; the
  study confirms them on new seeds, and the blocks `stress` and `strength` vary the family
  only in the stated ways.
- Route D fits its weights on three periods; panels with fewer pre-treatment periods are not
  studied.
- No support screen: poorly fitted units stay in the analysis. The screen's effect was seen
  in development experiments only (§12) and is not part of this study.
- With a constant effect, results at different δ come from the same residuals; block `stress`
  is the check on that.
- Selection on unit trends is not simulated (trends are independent of assignment).
- The intervals assume a constant additive effect; under `het` and `count` the coverage of
  the realised average effect is measured, with no guarantee from theory.
- No comparison with other methods.

## 12. Evidence before the freeze (development seeds; none of it is a study result)

Development experiments (α = 2 unless stated; 700 to 3,000 panels per cell; 999 relabellings;
route variants built from the fits of the package). Rejection rates below are at δ = 0.

- **Pilot settings (level strata, support quantile 0.75).** Bias of route D under R1: +0.013
  at 10 treated units (one stratum), +0.048 at 30 (three strata), +0.054 at 50 (five strata);
  route M +0.059 to +0.061 at every size.
- **No strata.** Bias of route D under R1 +0.013 (30) and +0.016 (50); rejection 0.051 and
  0.055. Route M unchanged in kind: bias +0.050 to +0.052, rejection 0.066 (30) and 0.092 (50).
- **Three held-out leads.** At 30 treated units the standard deviation of the estimate is
  0.173 for route D with one lead, 0.111 with three leads and 0.107 for route M; under R1 the
  three-lead route has bias +0.014 and rejection 0.045. Under selection on the shock its
  rejection is 0.068 to 0.073 at 30 and 0.079 to 0.089 at 50, while route M stays at 0.044 to
  0.053.
- **Robust rule with no strata and three leads.** Rejection at most 0.023 in all five regimes
  at 30 and 50 treated units, at most 0.029 at 100 (700 panels), and the same at α = 1.5 and 3
  (30 treated units; at most 0.021). Rejection at an effect of ±0.3 under random assignment:
  0.69 to 0.71 at 30 and 0.94 to 0.96 at 50; the pilot's robust rule had 0.39 to 0.42 at 30.
- **Support screen off.** Robust rule: rejection at most 0.029 in all five regimes at 10, 30
  and 50 treated units (α = 2) and at 10 and 30 (α = 1.5). Smallest effect with power 0.80
  under random assignment: 0.62 to 0.64 at 10, 0.31 at 30, 0.24 at 50, against 0.76 to 0.77,
  0.34 to 0.35 and 0.26 with the screen. Route M under R1: bias +0.117 to +0.119 at 10 and +0.073 to
  +0.084 at 30 and 50, rejection 0.066 to 0.072 (10), 0.100 to 0.108 (30), 0.147 (50). Route D
  under R1: bias +0.010 to +0.018, rejection 0.039 to 0.050.
- **Larger control pool** (10 treated, 100 controls, with the screen): smallest effect with
  power 0.80 for the robust rule 0.60 to 0.62 against 0.76 to 0.77 with 30 controls.
- **Route M at 100 treated units** (with the screen): rejection 0.127 under R1 and 0.100 under
  R1low; route D with three leads 0.051 and 0.054.

Package: all 568 tests pass on 0.4.0, among them the identity between a shifted outcome and
the grid of null values.

Gate through the frozen study scripts (grid `check`: random assignment, 10, 30 and 50 treated
units, 6,000 panels in all, 9,999 relabellings, development seeds): passed. 45 exactness
checks, no flag (smallest tail probability 0.032; limit 0.00022). Rejection rate at 0.05:
route M 0.047 to 0.053, route D 0.049 to 0.055, robust rule 0.013 to 0.018; every replication
evaluable. Smallest effect with power 0.80 of the robust rule: 0.62 to 0.64 at 10 treated
units, 0.30 at 30, 0.24 at 50. A dry run of all 37 cells with two replications each gave the
expected row counts.

## 13. Freeze checklist

1. Settings of §2 fixed from §12; package release 0.4.0 with its changelog entry and tag.
2. Gate: grid `check` (random assignment) through the frozen study scripts, exactness check
   without a flag; dry run of every grid.
3. Lock file written (SHA-256 of this file, package commit, SHA-256 of the study scripts).
4. Pre-flight job on Ares; deviations file created.
5. Block `main` submitted and its start watched, then the other blocks.
