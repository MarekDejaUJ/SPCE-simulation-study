# SPCE subgroup effects: simulation protocol v5.0

Frozen on 3 December 2026, before any replication of the study was computed. A lock file
recorded the SHA-256 of the protocol file, the package commit and the SHA-256 of the study
scripts. This copy gives the text of the protocol without the file paths of the working
repository and without notes on the computing workflow; the frozen file and its lock file are
available from the author on request. Departures from the protocol are listed in
`DEVIATIONS.md`. This study adds subgroup effects and recomputes nothing of the average-effect
study (protocol v4.0).

## 1. Aim

The average-effect procedure (release 0.4.1, identical in computation to the registered 0.4.0)
is evaluated in protocol v4.0. This study asks whether the same construction gives usable
subgroup effects on the treated (CATE for subgroups defined by a baseline covariate, such as
field or career stage), and which variant to recommend:

1. **Level.** Does the test of no effect in one subgroup keep its level when another subgroup
   has an effect, under random assignment and under the selection mechanisms of v4.0?
2. **Power.** Which effects in one subgroup are detected with probability 0.80, for 10, 20, 30
   and 50 treated researchers per subgroup?
3. **Estimation.** Bias, RMSE and coverage of the subgroup estimates and intervals.
4. **Heterogeneity.** Level and power of the test of equal effects in two subgroups.
5. **Variants.** Pooled donors against donors from the researcher's own subgroup.

Not in this study: the average-effect results (protocol v4.0); staggered onsets; subgroups
defined after treatment; real data.

## 2. Method under test

The subgroup analysis of the Julia package SPCE.jl, release 0.5.0 (the commit recorded in the
lock file), configuration of v4.0 (`leads = 3`, `nbins = 1`, `q_support = 1`, 9,999
relabellings, level 0.05), with the subgroup label `g_i` a baseline covariate known before
treatment.

Shared by every variant: weights fitted without treatment labels; the matched and the
differenced comparison of v4.0; labels relabelled **within subgroups only**, so the test for
subgroup g conditions on the labels of the other subgroups; studentized statistic; combined
rule per subgroup (reject when both comparisons reject; interval from the smaller lower to the
larger upper end).

| Variant | Donors of researcher i | Exposure c_i | Registered for |
|---|---|---|---|
| **Pooled** | all other researchers | Z_i − Σ_{j in g(i)} w_ij Z_j (treated donors of i's own subgroup) | subgroup tests, estimates, intervals, power curves |
| **Separate** | other researchers of i's subgroup | Z_i − Σ_j w_ij Z_j | the same |
| Pooled, total exposure | all other researchers | Z_i − Σ_j w_ij Z_j | heterogeneity test |

Why the test is exact under random assignment: with effects constant within subgroups, the
residuals adjusted for a null value τ0 of subgroup g are r_i(0) plus an offset
−Σ_{j outside g} w_ij Z_j (τ_j − τ0·[exposure counts j]), which depends only on labels outside
g. Relabelling within g with the labels outside g fixed leaves the adjusted residuals
unchanged; under complete randomization within subgroups the observed labels of g are a
uniform draw given the labels outside g, so the plus-one p-value is valid for any effects in
the other subgroups. The test of no effect (τ0 = 0) is the same for pooled donors with either
exposure.

Heterogeneity test (subgroups g and h, H0: τ_g = τ_h with the common value unknown): studentized
contrast of the adjusted mean differences under joint relabelling, maximised over a 0.999
confidence set for the common effect, plus 0.001 (Berger and Boos 1994).

## 3. Data-generating mechanism

The mechanism of v4.0 (`code/dgp.jl`, unchanged) is drawn separately for each subgroup and
stacked (`generate_groups`): subgroup g has its own median latent level m_g, the same Pareto
shape α = 2, AR(1) fluctuation, trend and Poisson counts. Two subgroups have m = (1.5, 3.0)
(fields with different citation levels); the three-subgroup cell has m = (1.5, 3.0, 6.0).
Assignment draws n1_g treated units within each subgroup with the regimes of v4.0 (R0, R1,
R1low, S1up, S1down; β at α = 2 as in v4.0) applied to that subgroup's panel
(`assign_groups`). Effects are log-additive in periods 7–10, constant within a subgroup
(`apply_effect_groups`).

## 4. Design

**Effect patterns** applied to the data: (δ1, δ2) = (0, 0), (0, 0.5), (0, 1.0), (0.5, 0.5).
**Power curve of subgroup 1:** with the pooled variant (subgroup exposure) and the separate
variant, the residuals satisfy r(δ1) = r(0) + δ1 c, so the p-value for an effect δ1 in subgroup 1
alone equals the p-value of the null value −δ1 at δ1 = 0 (grid −1.0, −0.9, …, 1.0; 21 values),
for each δ2.

| Block | Subgroups | n1 per subgroup | n0 per subgroup | Regimes | Patterns | K |
|---|---|---|---|---|---|---|
| `cate_main` | 2 | 10, 20, 30, 50 | 3 n1 | all five | all four | 5,000 |
| `cate_unequal` | 2 | 10 and 30 | 3 n1 | R0, R1, S1up | all four | 2,000 |
| `cate_three` | 3 | 20 each | 3 n1 | R0, R1, S1up | (0,0,0), (0,0.5,1.0) | 2,000 |

Within a panel every regime and pattern uses the same untreated outcomes; one preparation of
the pooled weights serves all of them.

## 5. Estimands

- Subgroup test: no effect on any treated researcher of subgroup g.
- Estimate and interval: the average effect on the treated of subgroup g over periods 7–10
  (realised in the panel).
- Heterogeneity: equal average effects in subgroups g and h.

## 6. Seeds

As v4.0 with prefix `SPCEv5.0`: panel `SPCEv5.0|stream=<token>|cell=<cell>|rep=<5 digits>`;
assignment `<panel>|assign=<regime>`; relabellings `<assignment>|pat=<pattern>|an=cate-<M or D>`
(separate variant `|var=sep`). `<token>` = first 16 hex digits of the SHA-256 of the protocol
file as frozen (`7250fb1e43b8673c`).

## 7. Performance measures

Per (block, cell, regime, pattern, variant, rule, subgroup), with Monte Carlo errors as in v4.0:
rejection rate at 0.05 (level where the subgroup's effect is 0); power curve and smallest effect
with power 0.80 for subgroup 1; bias, RMSE, coverage and median width of the 95% interval
(matched and differenced comparisons; coverage also for the combined interval); heterogeneity
test rejection rate (level under (0, 0) and (0.5, 0.5), power under (0, 0.5) and (0, 1.0));
familywise rejection over subgroups under (0, 0); evaluable rate; seconds per panel. A
replication that is not evaluable counts as a non-rejection.

## 8. Rules fixed in advance

- **8.1 Level verdict** as v4.0 §8.1, applied to every condition in which the subgroup's own
  effect is 0 (including conditions where the other subgroup has an effect).
- **8.2 Exactness check** as v4.0 §8.2 for R0 conditions with the subgroup's effect 0.
- **8.3 Recommended variant and rule.** A rule (variant × comparison) is *valid* if its upper
  limit is at most 0.075 in every level condition of `cate_main`. Among valid rules the
  recommended one has the highest mean power over subgroup 1 at δ1 = ±0.5 under R0, R1, R1low;
  ties: pooled before separate, matched before differenced before combined. If no rule is
  valid, the subgroup method is reported as not recommended, with the conditions where it fails.
- **8.4 Heterogeneity test.** Recommended for reporting if its upper limit is at most 0.075
  under (0, 0) and (0.5, 0.5) in every regime of `cate_main`.
- **8.5 Expectations stated before the run** (from §12): (i) the combined rule of both
  variants is valid; (ii) the matched comparison exceeds 0.075 under R1 from about 30 treated per
  subgroup, more for the separate variant; (iii) the differenced comparison exceeds 0.075 under
  S1up from about 30 treated per subgroup; (iv) the recommended rule is the pooled combined rule;
  (v) its smallest effect with power 0.80 in one subgroup under R0 is about 0.55 to 0.60 at 10
  treated per subgroup and below 0.30 at 30; (vi) the heterogeneity test of the pooled variant is
  recommended. The results stand whether or not the expectations hold.
- **8.6 No pruning** as v4.0.

## 9. Execution

Ares, as v4.0: one array task per cell, 48 single-thread Julia processes per node, chunk files
of 10 replications on the group storage, checksums against the lock file, start-up rate
watched; Lem (WCSS) is the reserve if Ares queues are long. Expected cost from the timing of
§12 (seconds per panel on a development machine times about 2.2 for an Ares core, plus about
20% for queue tails): `cate_main` about 160 to 190 core-hours, `cate_unequal` and `cate_three`
about 25 together. If block `cate_main` shows that the study would exceed 300 core-hours, K of
`cate_unequal` and `cate_three` falls to 1,000. One array task per cell, time limit 4 hours.

## 10. Outputs

`summary.csv` per block; `DECISION.txt` (§8.3–8.4); tables and figures by script.

## 11. Limitations stated in advance

- Subgroups are fixed baseline categories; effects are constant within a subgroup; selection
  acts within subgroups with the same strength in each.
- Two or three subgroups only; the subgroups differ in level only.
- Intervals assume a constant effect within the subgroup.

## 12. Evidence before the freeze (development seeds; none of it is a study result)

Development experiment with package 0.5.0-DEV.1 (α = 2, two subgroups with m = 1.5 and 3.0,
10 or 30 treated per subgroup and three controls each, R0, R1 and S1up, effect 0 in subgroup 1
and 0, 0.5 or 1.0 in subgroup 2; 400 panels per cell, 999 relabellings). "Pooled" is pooled
donors with subgroup exposure, "separate" donors from the unit's own subgroup. Rejection rates
of subgroup 1 at 0.05, ranges over the three effects of subgroup 2:

| Treated per subgroup, regime | Pooled M / D / combined | Separate M / D / combined |
|---|---|---|
| 10, R0 | 0.040–0.043 / 0.040–0.052 / 0.013–0.015 | 0.030–0.033 / 0.040–0.043 / 0.005 |
| 10, R1 | 0.050–0.068 / 0.043–0.052 / 0.013–0.018 | 0.062–0.072 / 0.028–0.030 / 0.005–0.010 |
| 10, S1up | 0.045–0.050 / 0.025–0.028 / 0.005–0.010 | 0.043–0.045 / 0.043–0.050 / 0.005–0.007 |
| 30, R0 | 0.048–0.062 / 0.055–0.060 / 0.018–0.028 | 0.040–0.045 / 0.055–0.062 / 0.013 |
| 30, R1 | 0.055–0.085 / 0.058–0.070 / 0.015–0.025 | 0.100–0.107 / 0.035–0.043 / 0.007–0.010 |
| 30, S1up | 0.040–0.055 / 0.090–0.098 / 0.025–0.028 | 0.035–0.043 / 0.083–0.100 / 0.013–0.020 |

- Under random assignment the subgroup test kept its level whatever the effect in the other
  subgroup, as the argument of §2 implies.
- Power in subgroup 1 under R0 (effect 0.3 / 0.5): pooled combined 0.268 / 0.700 at 10 and
  0.877 / 1.000 at 30; separate combined 0.237 / 0.620 and 0.820 / 1.000; pooled matched 0.448 /
  0.850 and 0.955 / 1.000.
- Bias of the matched comparison under R1 for subgroup 1: pooled +0.08 (10) and +0.06 (30);
  separate +0.11 (10) and +0.08 (30). Coverage of the single-comparison intervals 0.90 to 0.97,
  of the combined interval 0.97 to 0.995.
- Pooled donors with total exposure give the same test of no effect as with subgroup exposure;
  with subgroup exposure the grid p-values equal tests on outcomes shifted in that subgroup alone
  (package test), so the power curve answers the subgroup question; the variant with total
  exposure is kept only for the heterogeneity test.
- Heterogeneity test (combined): rejection at most 0.018 with equal effects (0, 0) in any
  regime; with effects (0, 0.5) and (0, 1.0) under R0, 0.117 and 0.713 at 10, 0.865 and 1.000 at
  30 (pooled); 0.090 and 0.632, 0.800 and 1.000 (separate).

Timing at 9,999 relabellings (one thread): seconds per panel (all regimes, patterns and
variants of one replication) 5.8 at 10 treated per subgroup (N = 80), 8.6 at 20, 12.2 at 30,
25.2 at 50 (N = 400), 7.4 for `cate_unequal` and 10.4 for `cate_three`. K of `cate_main` was
set to 5,000 (Monte Carlo error 0.003 at a rate of 0.05, as in v4.0) after this timing.

Gate through the study scripts (grid `check`: R0, 10 and 30 treated per subgroup, 1,000 and
500 panels, 9,999 relabellings, development seeds): passed. 96 exactness checks, no flag
(smallest tail probability 0.094; limit 0.0001). Rejection rate at 0.05 in the level
conditions: matched and differenced comparisons 0.034 to 0.064, combined rule 0.010 to 0.024;
every replication evaluable. Smallest effect with power 0.80 in subgroup 1 (combined rule,
effects (0, 0)): pooled 0.58 at 10 and 0.30 at 30 treated per subgroup, separate 0.62 and
0.30. A dry run of all six registered cells with two replications each gave the expected row
counts (240, 144 and 108 per replication).

## 13. Freeze checklist

1. Package release 0.5.0 with its changelog entry and tag; tests pass.
2. Study scripts with a gate run (R0, exactness check, no flag) and a dry run of every block.
3. Lock file written (SHA-256 of this file, package commit, SHA-256 of the study scripts).
4. Pre-flight job on Ares; deviations file created.
5. Block `cate_main` submitted and its start watched, then the other blocks.
