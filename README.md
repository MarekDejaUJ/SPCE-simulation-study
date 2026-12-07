# SPCE simulation study: protocols, code and results

This repository holds the registered protocols, the simulation code and the results of the
Monte Carlo study of SPCE (Synthetic Permutation Causal Evaluator), a randomization test for
the effect of an intervention on a group of treated units in a panel, such as researchers
whose citations are followed over years. The procedure is implemented in the Julia package
[SyntheticPermutationTests.jl](https://github.com/MarekDejaUJ/SyntheticPermutationTests.jl).

The study has two parts, each fixed in a protocol before any replication was computed:

| Protocol | Question | Blocks | Panels |
|---|---|---|---|
| `protocols/SPCE_SIM_PLAN_v4.0.md` | average effect on the treated: level, power, smallest detectable effect, bias, coverage, limits | `main`, `large`, `pool`, `strength`, `stress` | 182,000 |
| `protocols/SPCE_SIM_PLAN_v5.0.md` | effects in subgroups fixed before the intervention, and the test of equal effects | `cate_main`, `cate_unequal`, `cate_three` | 24,000 |

Both parts ran on the Ares cluster (ACK Cyfronet AGH) with 9,999 random relabellings per test,
about 275 and 122 core-hours. Departures from the protocols are listed in
`protocols/DEVIATIONS.md`.

## Contents

```
protocols/          protocols v4.0 and v5.0, deviations
code/dgp.jl         data-generating mechanism (panels, assignment regimes, effects)
code/average/       harness.jl, run_cell.jl and summarise.jl of protocol v4.0
code/subgroups/     harness.jl, run_cell.jl and summarise.jl of protocol v5.0
code/Project.toml   Julia environment; Manifest.toml fixes every package version
results/average/    summary.csv per block; DECISION.txt of block main
results/subgroups/  summary.csv and DECISION.txt per block
```

The row-level results (one line per replication, assignment regime, effect and rule; 20,600 files,
3.8 GB uncompressed) are archived separately: https://doi.org/10.5281/zenodo.24921494.

## Reproducing the results

Julia 1.12 is required. From the folder `code`:

```
julia --project=. -e 'using Pkg; Pkg.instantiate()'

julia --project=. average/run_cell.jl --block main --list
julia --project=. -t 8 average/run_cell.jl --block main --cell 1 --out runs/main
julia --project=. average/summarise.jl runs/main runs/main/summary.csv

julia --project=. subgroups/run_cell.jl --block cate_main --list
julia --project=. -t 8 subgroups/run_cell.jl --block cate_main --cell 1 --out runs/cate_main
julia --project=. subgroups/summarise.jl runs/cate_main runs/cate_main/summary.csv
```

`run_cell.jl` options: `--reps a:b` (a range of replications), `--chunk 10` (replications per
output file), `--part i/P` (process i of P sharing one cell), `--B` (relabellings; 9,999 in the
study). An interrupted run resumes and skips finished files. `--block smoke` runs a few small
cells for a first test.

Every random number is derived from a string that names the protocol, the cell, the
replication and the assignment regime (`seed64` = first eight bytes of SHA-256, generator
Xoshiro), so results do not depend on the number of threads, processes or output files. The
token in the seed strings is the first 16 hexadecimal digits of the SHA-256 of the protocol
file as frozen.

The study ran with the package SPCE.jl 0.4.0 (protocol v4.0) and 0.5.0 (protocol v5.0), whose
computations are released as SyntheticPermutationTests.jl 0.1.0. The study scripts set the
iteration limit of the weight solver to 200, the value of those releases (the package default
is now 2,000). With these settings the scripts reproduce the published rows: in a check of
1,242 rows from all eight blocks every p-value, rejection, coverage indicator and power-curve
value was identical, and estimates and interval ends agreed to within 2 × 10⁻⁹, the size of
floating-point differences between processors. The summary scripts applied to the published
rows reproduce the files in `results/` byte for byte.

## Columns

Average effects (`results/average/*/summary.csv`): one line per cell, assignment regime,
effect and rule. `cell` encodes the tail index of the level distribution, the numbers of
treated and control units and the block (`a2.0_n30_d90_main`); `regime` is R0 (random
assignment), R1 and R1low (selection of high- and low-level units) or S1up and S1down
(selection on a positive or negative shock in the last pre-intervention period); `delta` is
the applied effect in log points (0 in blocks with a power curve); `effect` and `het_sd`
describe the effect; `method` is always `spce2`; `route` is M (matched comparison), D
(differenced comparison) or robust (the combined rule, which rejects when both comparisons
reject). Measures: `K` (panels), `evaluable_rate`, `reject` (rejection rate at 0.05) with its
Monte Carlo standard error `reject_mcse`, `verdict` and `reject_upper` (upper end of the 95%
interval), `exact_p` and `exact_check` (exactness check under random assignment), `reject01`,
`reject10`, `reject_plain`, `bias`, `rmse`, `coverage`, `coverage_plain`, `bounded_rate`,
`width_median` with a distribution-free interval, `retention`, `fals_reject`, `gamma15_rate`,
`gamma_star_median`, `seconds_mean`, `mde_pos` and `mde_neg` (smallest positive and negative
effect with power 0.80) and `pw_-1.0` to `pw_+1.0` (power curve at 0.05). Every measure has
its Monte Carlo standard error (suffix `_mcse` or `_se`) or an interval from order statistics
(`_lo`, `_hi`).

Subgroup effects (`results/subgroups/*/summary.csv`): one line per cell, regime, `pattern`
(effects of the subgroups in log points), `variant` (pooled donors, or separate donors from
the unit's own subgroup), `rule` (M, D, combined) and `subgroup`; `delta_own` (effect of the
subgroup), `K`, `evaluable_rate`, `reject` with `reject_mcse`, `reject_upper` and `verdict`,
`reject01`, `reject10`, `reject_fwer` (familywise over subgroups), `het_reject` with
`het_mcse` (test of equal effects, on subgroup-1 lines), `bias`, `rmse`, `coverage`,
`width_median`, `mde_pos` and `mde_neg` with standard errors, `seconds_mean` and `pw_-1.0` to
`pw_+1.0` (power curve of the subgroup at 0.05).

## Licence

Code: GPL-3.0-only (`LICENSE`). Protocols and results: CC BY 4.0
(https://creativecommons.org/licenses/by/4.0/). Copyright (C) 2026 Marek Deja.
