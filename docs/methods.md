# Methods and limitations

The pipeline estimates within-recording differences in EEG connectivity and summarizes their network structure. The defaults in `config_example.m` describe the synthetic example. The EEGMMIDB analysis has a separate configuration for the two resting conditions.

## Evidence from simulations and resting EEG

The synthetic experiments isolate changes in phase consistency, signal-to-noise ratio (SNR), shared input, and trial count. In EEGMMIDB, the spectral and connectivity estimates come from the same two resting runs. The table summarizes what each analysis contributes to the interpretation of a paired difference. [Synthetic validation](validation.md) · [EEGMMIDB evaluation](eegmmidb.md)

| Analysis | Observation | Interpretation |
|---|---|---|
| Event reconstruction | Synthetic recordings with known event sequences recover the configured block, predecessor, and time-locking labels. | These tests cover the synthetic designs. The historical study design is outside their scope. |
| Quality control | Channel and trial-count criteria exclude synthetic recordings. The same QC thresholds exclude three EEGMMIDB participants, with a reason recorded for each. | The exclusions document attrition, which may still affect the group contrast. |
| Shared lagged signal | Increasing the amplitude of a shared lagged signal raised mean alpha dWPLI from 0.191 to 0.574 in three retained synthetic recordings. | This descriptive comparison has no significance test and cannot separate phase dependence from SNR. |
| Estimator controls | Simulations with 200 realizations per scenario varied phase consistency, SNR, instantaneous shared input, and trial count (20, 40, or 80), including matched-count comparisons. | The effects characterize the simulated conditions. A near-zero mean difference does not establish equivalence, general robustness, or an inferential error rate. |
| Resting EEG | Posterior relative alpha increased in all 17 participants. Mean alpha dWPLI was higher with eyes closed, including after post hoc epoch matching. | Eye condition and run order coincide. Relative alpha does not measure SNR directly, and the state difference supplies no ground truth for coupling. |
| Paired inference | Tests cover the recording-level contrasts and multiplicity corrections, including seven comparisons with a reference NBS implementation. NBS rejected 5 of 200 datasets under a symmetric null (Wilson 95% interval 1.07–5.72%). | This interval describes rejection under the simulated null. The error rate of the full pipeline remains unknown. |
| Network and graph analyses | In the no-change simulation, the clustering difference reversed sign across densities and alpha path-length AUCs were missing. EEGMMIDB yielded three corrected NBS components and no testable path-length AUC contrast. | NBS inference applies to whole components. Graph metrics depend on density and connectedness. Source localization accuracy and removal of vigilance confounding remain untested. |

## Events, preprocessing, and QC

Nonzero trigger samples separated by less than the refractory interval are grouped; decoding uses the largest value in the post-onset decode window. Unmapped codes are retained and reported. Encoding selection is configurable per recording. The phase boundary uses a qualifying pause-to-block gap, a configured marker, or an explicit sample; gap mode errors if no gap qualifies. Repeated block markers within the configured interval are collapsed.

Explicit block markers determine membership. A contradictory task invalidates the entire declared block, retaining its label for review and clearing analytical condition/transition labels. Trials preceding the first block are invalid. Switch/repetition classification requires a valid immediate predecessor in the same block and phase within the configured maximum interval. After epoching and rejection, labels are read from the event at time zero (within half a sample), never from the first nonempty neighboring event. An intentionally empty transition remains empty; an ambiguous time-lock raises an error.

EEGLAB handles import, resampling, high-pass/optional low-pass and line-notch filtering. `clean_rawdata` uses channel criteria with ASR burst/window repair disabled. Picard ICA is fitted on the higher-pass copy and transferred to the analysis copy. ICLabel thresholds select artifact components; flagged components are not restored to meet a rejection quota.

Cleaning removes components, interpolates channels, applies average reference, epochs, and rejects amplitude/joint-probability/kurtosis outliers. Optional baseline subtraction uses `cfg.epoch.baselineSec` in seconds, converted to milliseconds at the EEGLAB call; the default is disabled (`[]`). Subject QC uses bad-channel fraction, component rejection fraction, epoch retention, and trial counts for the requested paired contrast. Retention is final epochs / candidate epochs; candidate epochs / valid trial events is reported separately as availability. Gates run only when their required metric exists.

*Limits.* Automated channel/component/epoch gates do not replace review of new data. Short windows limit frequency resolution. The primary analysis reports the retained trial counts in each condition. Unequal counts can affect the estimates.

## Sensor connectivity

For eligible conditions, FieldTrip selects epochs/window, computes `mtmfft` Fourier spectra with a Hanning taper and retained trials, then estimates connectivity per frequency bin. The implementation averages real-valued estimates within configured bands, symmetrizes, and zeros the diagonal. Source connectivity and PowerCorr/MI use the same `cfg.connectivity` bands, minimum epoch count and analysis window (`windowSec`, 0–1 s after onset by default); source also uses the same measures. The LCMV filter is fitted on whole epochs. PowerCorr/MI also filters whole epochs, using pre-onset samples as padding before selecting the analysis window. Vigilance markers summarize spectral power over the whole epoch.

| Role | Output | FieldTrip method |
|---|---|---|
| Primary | Debiased squared wPLI, abbreviated dWPLI (`dwpli`) | `wpli_debiased` |
| Complementary | PLV (`plv`) | `plv` |
| Complementary | Coherence (`coh`) | `coh` |

FieldTrip's `wpli_debiased` estimates squared wPLI. All results retain this scale, on which finite-sample estimates can be negative. PLV and coherence retain zero-lag contributions. dWPLI suppresses them, including contributions from genuine zero-lag dependence.

*Limits.* Electrode networks are not anatomical parcel networks. Volume conduction, common reference, evoked activity, interpolation, and preprocessing can all affect connectivity. dWPLI reduces sensitivity to zero-lag mixing but does not remove every confound, and none of the three measures diagnoses volume conduction or establishes an anatomical connection.

## Graph/network analysis

BCT provides unthresholded weighted strength, clustering, and global efficiency. Proportional thresholding spans the configured density range (example 0.10–0.30), with achieved density and connected-component QC saved. Thresholded outputs include node degree, binary clustering/efficiency, characteristic path length, and repeated weighted Louvain modularity. Density-normalized AUC summarizes metrics across densities.

Negative debiased dWPLI estimates are truncated to zero under the example graph policy, with their frequency recorded. Negative PLV/coherence stops the run. Disconnected graphs are not repaired: path length and small-worldness remain `NaN`. Degree-preserving connected-network normalization for small-world sigma exists but is disabled by default.

*Limits.* Metrics depend on the weights and the density. A fixed proportional density constrains mean degree, so density is QC, not an inferential endpoint. AUC does not remove the missing path lengths of disconnected graphs. Louvain is stochastic: best-Q partitions are descriptive, and module numbers are not comparable identities across recordings.

## Paired inference and NBS

Configured zero-sum linear contrasts form within-recording scores. Two-sided sign-flip tests report the t statistic, effect summaries, and paired Cohen's dz. For scalar endpoints (graph AUC summaries, vigilance markers), n is the number of recordings with a finite contrast score. These tests are exact when n ≤ 15 and 2^n ≤ nPermutations + 1: all 2^n sign patterns are enumerated, the observed one included, and p is the fraction whose |t| reaches the observed |t|, so p ≥ 2/2^n. Otherwise nPermutations random sign vectors are drawn and p = (1 + count)/(nPermutations + 1). BH-FDR uses the configured endpoint/band/contrast family. Insufficient finite pairs are skipped rather than imputed.

NBS uses unthresholded connectivity contrasts, separates positive and negative suprathreshold components, and sign-flips each recording's complete contrast matrix. The same sign vector applies across edges/bands in a permutation. NBS never enumerates the sign space: it always draws nPermutations random sign vectors, with p = (1 + count)/(nPermutations + 1), where count is the number of permutations whose largest component statistic reaches the observed one. The null maximum covers signs and, by default, requested bands; optional Bonferroni correction uses the number of actually tested configured contrasts, including tests with no observed component. Component size is extent (edge count) or intensity (sum of absolute t values on selected edges, without subtracting the forming threshold). Intensity values from other implementations are comparable only if they use the same definition. The analysis uses the repository's MATLAB implementation of NBS.

*Limits.* Sign flipping assumes independent recording-level units and a symmetric contrast distribution under the null. FDR control depends on the declared family. NBS supports component-level conclusions only: `pFWE_global` in `nbs_components.csv` is the corrected result, `nbs_edges.csv` carries no edge-wise p-values, and the component-forming t threshold is not an edge-level significance claim.

## Vigilance/confound extension

Per-epoch spectral markers summarize relative delta/theta/alpha/beta power (a 1–30 Hz relative-power partition in `cfg.vigilance.bands`; any band name it shares with `cfg.connectivity.bands` must have identical edges, checked at run time), global slow/fast and engagement log-ratios, frontal theta and theta/alpha, and posterior alpha. Missing regional channels yield regional `NaN`s without discarding global markers. Within-recording condition aggregation feeds sign-flip tests, effect sizes, and BH-FDR within contrasts and across the marker panel. Expected directions are metadata; no binary drowsiness conclusion is produced.

*Limits.* The markers are nonspecific state proxies, not a drowsiness detector, and alpha direction depends on context. In an ordered pre/post design they cannot separate the exposure from time-on-task.

## Template source extension

FieldTrip template BEM anatomy, standard 10-5 electrodes, an MNI grid, and an AAL ROI panel support exploratory LCMV reconstruction. Channel-label matching and average reference precede a common spatial filter fitted across retained epochs and reused across conditions. Each ROI uses a first-PC weight vector estimated across epochs. ROI connectivity supports dWPLI, PLV, and coherence.

*Limits.* The reconstruction uses neither individual MRI nor participant-specific electrode coregistration. Template anatomy, label-based electrode matching, beamformer assumptions, and ROI choice limit localization. Source leakage can also affect dWPLI, so the source results are exploratory.

## PowerCorr and mutual information

PowerCorr band-pass filters each whole epoch independently, obtains Hilbert amplitude, transforms to log power by default, keeps samples inside the analysis window and away from the epoch edges, then pools them for Pearson correlation. MI uses band-limited samples with approximately equiprobable bins; raw MI, the default Miller–Madow correction, and corrected MI in bits are retained; an optional clamp to nonnegative values is on by default. PAC is left out: a defensible PAC analysis needs surrogate-based inference.

*Limits.* Both measures retain zero-lag mixing and shared modulation. MI is affected by autocorrelation and finite samples, and its bias correction is not a significance test. Filtering short epochs and trimming edges can leave little usable data. Neither measure is causal.

## Synthetic/regression coverage

The 118 regression tests use synthetic recordings and matrices with known properties. The table lists the inputs and outcomes for each stage. [Estimator controls and NBS reference comparisons](validation.md)

| Analysis step | Implementation | Synthetic test |
|---|---|---|
| Events are rebuilt from raw pulses (refractory grouping, decode window, several trigger encodings per dataset); unmapped codes are kept and reported | `pipeline/extract_events.m` | `test_core`: a widened pulse followed by a 2 ms stutter decodes as one event with its code (10 ms refractory interval); an encoding that names the recording overrides the default; an unknown code is kept as `unmapped` and counted |
| EEGLAB recordings convert to the part-file input without changing what the pipeline decodes | `pipeline/eeglab_to_parts.m` | `test_core`: a synthetic recording converted through an EEGLAB struct gives the same data, part join, events, exposure boundary and trial labels; an unmapped event type, events too close to decode, a recording id outside `folderPattern`, epoched input and existing part files are refused |
| The pre/post boundary must meet its criterion; there is no fallback to "the largest gap" | `pipeline/extract_events.m` | `test_core`: a 9 s pause-to-block interval is chosen over a 1 s one; when no interval reaches the criterion, the run stops with `noExposureBoundary` |
| Switch/repeat labels require a valid immediate predecessor; block-opening and post-pause trials stay unclassified | `pipeline/assign_conditions.m` | `test_core`: the opening trial of a mixed block is unclassified; the same task gives a repeat and a changed task a switch; a predecessor further than `maxGapSec` away leaves the trial unclassified |
| Trials before the first block marker are invalid; a block whose trials contradict its declared task is invalidated, not relabeled | `pipeline/assign_conditions.m` | `test_core`: the pre-marker trial is invalid; every trial of the contradicting block, before and after the contradiction, is invalid; the next block and a second block with the same label are unaffected |
| ICA is trained on a 1 Hz copy and applied to 0.5 Hz data; ASR is off; ICLabel rejections are never reverted to meet a quota | `pipeline/preprocess_eeg.m`, `clean_and_epoch.m` | Exercised end to end by `test_demo`; no test isolates these policies |
| Optional baseline intervals use seconds in configuration and milliseconds in EEGLAB | `pipeline/clean_and_epoch.m` | `test_core`: a nonzero prestimulus interval matches direct subtraction from input samples; the disabled default preserves epoched values |
| Empty graph/statistics results cannot retain a CSV from a preceding successful run | `extensions/graph/run_graph_analysis.m`, `extensions/stats/run_group_inference.m` | `test_graph` and `test_statistics`: populate exports, overwrite with empty results, compare MAT state and CSV absence, preserve unrelated files, and preserve old MAT/CSV files when overwrite is refused |
| Recordings are included by criteria (channels, components, retention, contrast trials), reported with reasons; no IDs in code | `pipeline/evaluate_subject_qc.m` | `test_core`: each of the four gates excludes with a stated reason; a gate runs only when its metric exists; a short condition outside the contrast does not exclude. `test_demo`: the recording whose flat channels exceed the 15% limit is excluded at the channel gate, before epoching |
| dWPLI is primary; PLV and coherence are complementary, not interchangeable | `pipeline/compute_connectivity.m` | `test_core` (10 Hz fixture, 60 epochs): dWPLI > 0.5 for a π/2-lagged pair and \|dWPLI\| < 0.3 for a zero-lag copy, while PLV > 0.6 for both. `test_demo`: mean alpha dWPLI on the planted 20 ms-lagged pairs is higher Post than Pre (no significance test) |
| Graphs are analyzed across a density range; density is QC; disconnected graphs are not repaired; negative dWPLI is truncated and counted | `extensions/graph/` | `test_graph`: achieved density equals the target on a graph with unique weights; a two-component graph has a NaN characteristic path length; one negative edge is counted (fraction 1/6) under truncation and refused under the `error` policy |
| Scalar sign-flip tests (n = recordings with a finite contrast score) are exact when n ≤ 15 and 2^n ≤ nPermutations + 1, Monte Carlo otherwise; NBS always uses random sign flips on unthresholded contrasts, with component-level inference FWE-corrected across bands by default | `extensions/stats/` | `test_statistics`: consistent positive scores give an exact p < 0.05 and symmetric scores p > 0.2; BH q-values are monotone and ≥ p. In 8-subject fixtures: with a 3-edge component planted in alpha, the lowest-p component is in alpha, has ≥ 3 edges and pFWE < 0.05; planted positive and negative paths yield components of both signs; a balanced mean-zero fixture yields no component with pFWE ≤ 0.05 (a regression check, not a false-positive rate). `test_demo`: every exact p ≥ 2/2^n (n = included recordings) |
| Vigilance markers are a confound check with no binary drowsiness verdict | `extensions/vigilance/` | `test_vigilance`: five ratio-based markers are unchanged by a 7.25× amplitude scale; across 10 synthetic recordings with a planted theta-up/beta-down shift, frontal theta rises and engagement falls (p < 0.05 each); missing frontal labels leave the frontal markers NaN while global markers stay finite; the output has no drowsiness-conclusion field |
| Template source: one LCMV filter per recording, reused across conditions; first-PC ROI time series | `extensions/source/` | `test_source`: the first PC explains > 90% of within-ROI variance for two ROIs built from correlated signal pairs (the recovered waveforms are not compared with the planted ones); a lagged ROI coupling gives higher dWPLI Post than Pre; a reduced-grid BEM/LCMV run on random data completes with a 2 × 2 ROI matrix. `test_demo`: full grid, every channel matched, one leadfield for all recordings |
| PowerCorr and MI are secondary measures; MI is bias-corrected, not a significance test; PAC is excluded | `extensions/powercorr_mi/` | `test_powercorr_mi`: MI is unchanged under affine transforms, including a sign flip; independent Gaussians give < 0.03 bits; a y = x² dependence exceeds its shuffle by > 0.1 bits; a shared alpha envelope gives higher PowerCorr and MI than an unrelated channel; the analysis window fixes the pooled sample count; no PAC field is produced |

## Selected methodological references

- Vinck, M., et al. (2011). *An improved index of phase-synchronization for electrophysiological data in the presence of volume-conduction, noise and sample-size bias*. NeuroImage, 55(4), 1548–1565. [doi:10.1016/j.neuroimage.2011.01.055](https://doi.org/10.1016/j.neuroimage.2011.01.055)
- Pion-Tonachini, L., Kreutz-Delgado, K., & Makeig, S. (2019). *ICLabel: An automated electroencephalographic independent component classifier, dataset, and website*. NeuroImage, 198, 181–197. [doi:10.1016/j.neuroimage.2019.05.026](https://doi.org/10.1016/j.neuroimage.2019.05.026)
- Rubinov, M., & Sporns, O. (2010). *Complex network measures of brain connectivity: Uses and interpretations*. NeuroImage, 52(3), 1059–1069. [doi:10.1016/j.neuroimage.2009.10.003](https://doi.org/10.1016/j.neuroimage.2009.10.003)
- Zalesky, A., Fornito, A., & Bullmore, E. T. (2010). *Network-based statistic: Identifying differences in brain networks*. NeuroImage, 53(4), 1197–1207. [doi:10.1016/j.neuroimage.2010.06.041](https://doi.org/10.1016/j.neuroimage.2010.06.041)
- Van Veen, B. D., van Drongelen, W., Yuchtman, M., & Suzuki, A. (1997). *Localization of brain electrical activity via linearly constrained minimum variance spatial filtering*. IEEE Transactions on Biomedical Engineering, 44(9), 867–880. [doi:10.1109/10.623056](https://doi.org/10.1109/10.623056)
- Goldberger, A. L., et al. (2000). *PhysioBank, PhysioToolkit, and PhysioNet: Components of a new research resource for complex physiologic signals*. Circulation, 101(23), e215–e220. [doi:10.1161/01.CIR.101.23.e215](https://doi.org/10.1161/01.CIR.101.23.e215)
- EEGLAB [epoch/event data structures](https://eeglab.org/tutorials/ConceptsGuide/Data_Structures.html#eegepoch) define the time-locking metadata used for label recovery.
- EEGLAB [`pop_rmbase` API](https://sccn.ucsd.edu/~arno/eeglab/auto/pop_rmbase.html) specifies baseline intervals in milliseconds.
- FieldTrip [`ft_connectivityanalysis`](https://github.com/fieldtrip/fieldtrip/blob/master/ft_connectivityanalysis.m) identifies `wpli_debiased` as an estimator of squared wPLI.
