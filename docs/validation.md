# Validation

This page covers four synthetic studies of how the estimates behave, plus the regression suite. Each study states its question, setup, result, limits and the command that reproduces it. The tables and figures come from the CSV files in [`results/`](results/), so they can be inspected without MATLAB. All inputs are synthetic.

The reported runs used MATLAB R2024b, with EEGLAB 2026.1.0 where needed. FieldTrip was release 20251218. The [EEGMMIDB evaluation](eegmmidb.md) reports the eyes-closed vs eyes-open contrast on public EEG.

## Regression suite

`run_all_tests()` runs 118 tests in seven suites:

| Suite | Tests |
|---|---:|
| Core | 63 |
| Graph | 8 |
| Statistics | 16 |
| Vigilance | 8 |
| Source | 8 |
| PowerCorr/MI | 9 |
| End-to-end demo | 6 |

The run writes `validation_record.txt`, which contains the dependency versions and the outcome of every test. Tests whose dependency is missing are reported as filtered, not passed. [`methods.md`](methods.md#syntheticregression-coverage) lists what each suite asserts.

## 1. Estimator controls

**Question.** How do dWPLI, PLV and coherence respond when phase consistency, observation noise, instantaneous shared input or trial count changes?

**Setup.** Each realization is a pair of synthetic channels at 250 Hz with 2 s epochs (−0.5 to 1.5 s). Each channel is a sum of 9–12 Hz sinusoids plus white Gaussian noise. The production estimator, [`compute_connectivity`](../pipeline/compute_connectivity.m), analyzes the 0–1 s window in the 8–13 Hz band. Each condition has 80 trials unless stated otherwise. Each scenario has 200 realizations, with seed `20261006 + 10000·scenario + replication`.

| Scenario | A → B | Held fixed |
|---|---|---|
| No change | Two independent samples of one model | Everything; shows sampling variation |
| Phase consistency | Phase SD 1.2 → 0.25 | Signal power, mean lag π/3, noise draws |
| SNR only | Noise SD 6 → 1 | Identical latent signals and phase offsets |
| Instantaneous shared input | Independent X, Y → `√0.3·X + √0.7·C` in both channels | Expected power; C enters both channels with zero lag |
| Unequal trials | 20 vs 80 trials, also 20:40 and 20:20 | Zero population dependence |

**Result.** Each cell is the mean B − A difference, with the approximate 95% Monte Carlo CI of that mean in brackets.

| Comparison | dWPLI (squared scale) | PLV | Coherence (magnitude) |
|---|---:|---:|---:|
| No change, 80:80 | +0.004 [−0.010, +0.019] | +0.001 [−0.007, +0.009] | +0.001 [−0.006, +0.009] |
| Phase consistency | +0.569 [+0.559, +0.579] | +0.403 [+0.398, +0.407] | +0.400 [+0.396, +0.405] |
| SNR only | +0.633 [+0.624, +0.643] | +0.490 [+0.485, +0.495] | +0.486 [+0.481, +0.490] |
| Instantaneous shared input | −0.002 [−0.005, +0.001] | +0.443 [+0.437, +0.449] | +0.494 [+0.488, +0.499] |
| Unequal trials, 20:80 | −0.001 [−0.011, +0.008] | −0.103 [−0.110, −0.095] | −0.100 [−0.109, −0.092] |
| Trial counts, 20:40 | −0.001 [−0.011, +0.010] | −0.061 [−0.070, −0.053] | −0.060 [−0.070, −0.051] |
| Matched trials, 20:20 | +0.002 [−0.012, +0.015] | +0.002 [−0.007, +0.012] | +0.003 [−0.007, +0.014] |

![Estimator controls: absolute A/B estimates and paired differences for dWPLI, PLV and coherence](results/estimator_controls.png)

Each dot is one realization, and the black markers show the mean with its 95% CI. The plotted values are in [`estimator_controls_differences.csv`](results/estimator_controls_differences.csv), and the table comes from [`estimator_controls_summary.csv`](results/estimator_controls_summary.csv).

**Reading the results.**

- **SNR alone moves dWPLI.** The latent signals are identical, yet lower noise raised mean dWPLI from 0.326 to 0.959. PLV rose from 0.320 to 0.810 and coherence from 0.359 to 0.845. A dWPLI increase is therefore not, by itself, evidence of stronger latent phase dependence.
- **Instantaneous shared input does not move dWPLI.** dWPLI stayed near zero, while PLV rose from 0.097 to 0.541 and coherence from 0.099 to 0.592. This supports keeping dWPLI as the primary measure. It does not identify where a zero-lag signal comes from.
- **Trial imbalance biases PLV and coherence.** Under zero dependence, 20 vs 80 trials shifted both means by about −0.10. Matching the counts removed the shift but increased the spread: the SD of the PLV difference went from 0.055 to 0.069. dWPLI's mean stayed near zero in every trial-count comparison.
- **Sampling variation is wide even with no change.** The central 95% of dWPLI differences ran from −0.219 to +0.195. A narrow CI of the mean is not an equivalence claim.

**Limits.** The model has two channels and one band. These results do not establish robustness across SNRs, trial counts or real EEG, and they say nothing about inferential error rates.

## 2. NBS under a symmetric null

**Question.** Does the custom paired NBS ([`nbs_signflip.m`](../extensions/stats/nbs_signflip.m)) control the family-wise rejection rate when no effect exists?

**Correctness checks.** These come first and are part of the regression suite. [`tests/nbs_reference.m`](../tests/nbs_reference.m) is a separately written reference implementation. It works on edge arrays, computes residual-based standard errors, and finds components with MATLAB `graph`/`conncomp`. Seven tests in `test_statistics` compare it with the production code on:

- signed components that share a node but must stay separate;
- extent and intensity statistics;
- exact small-N p-values, e.g. 2/64 two-sided;
- sign flips shared across bands;
- degenerate inputs;
- Bonferroni correction across tested contrasts.

These describe the methods themselves; the parameters and limits specific to this repository are the ones documented above.

**Setup.** The null diagnostic uses 200 contrast datasets, each with 12 units, 6 nodes and 2 bands. Edges and bands are correlated, and each unit's contrast is sign-symmetric:

$$
D_{sijb}=\sqrt{0.2}\,g_s+\sqrt{0.1}(u_{si}+u_{sj})+\sqrt{0.2}\,e_{sij}+\sqrt{0.4}\,v_{sijb}
$$

The forming threshold is t = 3.1, with two-sided extent, 999 sign flips and α = 0.05. Each dataset counts once.

**Result.** 5 of 200 datasets were rejected, a rate of 2.5% (Wilson 95% interval 1.07–5.72%). Per-dataset outcomes are in [`nbs_null_datasets.csv`](results/nbs_null_datasets.csv).

**Limits.** This shows no sign of gross anti-conservatism under one null model. It does not cover other thresholds, other statistics, or asymmetric or heavy-tailed contrasts, and it is not an error rate for the EEG pipeline.

## 3. The full pipeline with no programmed change

**Question.** What does the complete pipeline report when nothing is programmed to change?

**Setup.** [`run_pipeline_nochange`](../validation/run_pipeline_nochange.m) uses the standard five-recording generator with shared alpha amplitude 0.30 both before and after (seed 61007001). It runs the unchanged [`run_pipeline`](../run_pipeline.m) and graph runner, and imposes no direction or acceptance criterion.

| Recording | Outcome | Retained Pre / Post Switch trials |
|---|---|---|
| rec01 | Included | 20 / 19 |
| rec02 | Included | 18 / 21 |
| rec03 | Included | 18 / 20 |
| rec04 | Excluded at channel QC: 10/32 bad channels (31.25%; limit 15%) | Not epoched |
| rec05 | Excluded: 14 Pre Switch trials, below the minimum of 15 | 14 / 21 |

rec05's exclusion was not planned. The thresholds were not relaxed to keep it.

**Sensor result.** Alpha band, 16 preselected posterior edges, three paired recordings ([`nochange_paired_alpha.csv`](results/nochange_paired_alpha.csv)):

| Measure | Pre | Post | Post − Pre | Range across recordings |
|---|---:|---:|---:|---:|
| dWPLI | 0.262 | 0.205 | −0.058 | −0.175 to +0.052 |
| PLV | 0.360 | 0.336 | −0.025 | −0.075 to +0.001 |
| Coherence | 0.392 | 0.355 | −0.036 | −0.082 to +0.000 |

**Graph result.** Alpha band, Post − Pre ([`nochange_graph.csv`](results/nochange_graph.csv)):

| Density | Δ clustering | Δ efficiency | Δ modularity Q | Δ path length (finite pairs) |
|---|---:|---:|---:|---:|
| 0.10 | +0.010 | +0.035 | +0.036 | missing (0/3) |
| 0.15 | +0.051 | +0.021 | +0.029 | missing (0/3) |
| 0.20 | +0.116 | +0.005 | +0.018 | missing (0/3) |
| 0.25 | +0.053 | +0.026 | +0.006 | −0.008 (1/3) |
| 0.30 | −0.019 | +0.010 | +0.007 | −0.029 (2/3) |

**Reading the results.**

- **The clustering change flips sign with density.** All three recordings are positive at 0.20 and 0.25 and negative at 0.30. A result reported at a single density would misrepresent this case.
- **Most alpha graphs are disconnected.** Only 9 of 30 are connected, so every alpha path-length AUC is missing. Those values are left missing, not imputed.
- **Noise and attrition alone produce nonzero changes.** Even with equal programmed amplitude, the sensor differences are nonzero and vary across recordings.

**Limits.** This is one descriptive case. It does not estimate a false-positive rate or establish absence of bias.

## 4. Positive integration demo

**Question.** Does the pipeline exclude an unusable recording by its stated criterion, and does it recover an increase in shared lagged alpha?

**Setup.** [`run_demo`](../run_demo.m) raises the shared alpha amplitude from 0.30 to 0.75, keeping the 20 ms lag fixed. The shown run uses the test fixture: four recordings, recording 3 deliberately spoiled, and 32 channels at 500 Hz.

| Recording | QC | Pre / Post Switch trials | Alpha dWPLI Pre → Post |
|---|---|---:|---:|
| rec01 | Included (87.5% epochs retained) | 17 / 16 | 0.354 → 0.583 |
| rec02 | Included (92.9%) | 17 / 17 | 0.110 → 0.523 |
| rec03 | Excluded: 10/32 bad channels | — | — |
| rec04 | Included (95.5%) | 22 / 25 | 0.109 → 0.615 |
| **Mean** | | | **0.191 → 0.574** |

![Positive synthetic demo: channel QC and paired alpha dWPLI](results/demo.png)

Values are in [`demo_qc.csv`](results/demo_qc.csv) and [`demo_alpha_pairs.csv`](results/demo_alpha_pairs.csv), which also holds PLV and coherence.

**Limits.** This shows execution and amplitude recovery. It is not a significance test, and it does not isolate phase dependence from SNR; section 1 does that.

## Reproduce

Call `setup` first. Without a folder argument, each runner writes to `derivatives/<name>` inside the repository, which git ignores. Each refuses a folder that already holds results, so earlier results are never mixed with new ones.

```matlab
results  = run_all_tests();                          % full stack
controls = run_estimator_controls([], 'preflight');  % FieldTrip; 3 realizations per scenario
controls = run_estimator_controls([], 'evaluation'); % 200 per scenario, about 18 min
nulls    = run_nbs_null();                           % base MATLAB, under a minute
control  = run_pipeline_nochange();                  % full stack + BCT, a few minutes

options.dataset = struct('nSubjects', 4, 'badSubject', 3, ...
                         'nSingleTrials', 8, 'nMixedTrials', 40);
demo = run_demo([], options);   % stops if derivatives/demo already holds a demo
```

The estimator-control runs save their results before drawing the figure. `run_estimator_controls(dir, 'render')` redraws it from the saved MAT file. If the estimator controls or the no-change case stop partway, the output folder keeps what was completed.
