# EEGMMIDB: eyes closed vs eyes open

**Question.** When estimated connectivity changes, what else could have changed? Closing the eyes usually raises posterior alpha power. The two resting runs in EEGMMIDB let us ask whether mean alpha dWPLI changes with that spectral state and how much of the difference remains at equal epoch counts. [Barry et al. (2007), eyes-closed and eyes-open resting EEG](https://pubmed.ncbi.nlm.nih.gov/17911042/)

**Setup.** The example uses S001–S020 from PhysioNet's EEG Motor Movement/Imagery Dataset. Each participant completed two approximately one-minute baseline recordings in a fixed order, R01 with eyes open and R02 with eyes closed (64 scalp channels, 160 Hz). The converter joins the runs and places an epoch onset every two seconds within each run. The pipeline cleans epochs from −0.5 to 1.5 s and estimates connectivity in the 0–1 s window with a Hanning taper. All differences below are eyes closed minus eyes open. The participant is the unit of inference. [Dataset](https://physionet.org/content/eegmmidb/1.0.0/) · [Example configuration](../examples/eegmmidb/config_eegmmidb.m) · [Methods](methods.md)

## QC and exclusions

All 20 recordings were converted. Seventeen entered the group contrast. The usual QC thresholds applied throughout. [QC decisions for all 20](results/eegmmidb/qc_summary.csv)

| Recording | Reason for exclusion |
|---|---|
| S005 | 40.6% bad channels, above the 15% limit |
| S009 | 53.3% epoch retention, below the required 70%. Only 3 eyes-open epochs remained, below the required 15 |
| S011 | 18.8% bad channels, above the 15% limit |

## Paired results

| Endpoint | Eyes open | Eyes closed | Mean difference | Paired Cohen's dz | Two-sided sign-flip p | Increased |
|---|---:|---:|---:|---:|---:|---:|
| Mean alpha dWPLI | 0.0469 | 0.1024 | +0.055453 | 0.777 | 0.0046 | 13/17 |
| Posterior relative alpha | 0.187 | 0.519 | +0.332 | 1.674 | 0.0002 | 17/17 |

**Primary sensor endpoint.** For each condition, the endpoint is the mean 8–13 Hz debiased squared wPLI across unique sensor pairs, excluding the diagonal. It retains the signed finite-sample estimates. The paired test used 5,000 sign flips. [Participant endpoints and epoch counts](results/eegmmidb/eegmmidb_primary_endpoint.csv)

**Spectral positive control.** Posterior alpha was measured over the whole epoch as the fraction of 1–30 Hz power in the alpha band at O1, O2, Oz, POz, PO7 and PO8. The increase in all 17 participants recovers the expected physiological state difference. It supplies no biological ground truth for the connectivity estimate. [Spectral condition means](results/eegmmidb/vigilance_condition_means.csv) · [Spectral group tests](results/eegmmidb/vigilance_group_tests.csv)

![Paired spectral and connectivity values, original and matched dWPLI differences, and the association between participant changes](results/eegmmidb/eegmmidb_results.png)

**Figure.** In A and B, each line joins one participant's two observations and black diamonds mark condition means. In C and D, each point is one participant. The dashed identity line in C marks equality of the original and matched differences. D shows the post hoc, exploratory association between spectral and connectivity changes.

**Matched-epoch sensitivity (post hoc).** Within each participant, the larger condition was sampled without replacement to the smaller condition's epoch count. Equal-count pairs used all epochs. The estimates were averaged within participant over 100 repetitions (seed 42) before the paired test. The mean matched difference was +0.054614 (dz = 0.7705, sign-flip p = 0.004999), or 98.49% of the original mean difference. All 17 participants retained their original direction. All 100 draws gave positive group-mean differences. Matching addresses the observed count imbalance. It leaves other sampling and preprocessing effects unresolved. [Matched participant results](results/eegmmidb/matched_epochs.csv) · [Group mean for each draw](results/eegmmidb/matched_epoch_draw_means.csv)

**Spectral–connectivity association (post hoc).** Across the 17 participants, larger increases in posterior relative alpha tended to accompany larger increases in mean alpha dWPLI (Pearson r = 0.558, p = 0.0198). The rank association was weaker (Spearman rho = 0.449, p = 0.0709, two-sided t approximation on ranks). Relative alpha power does not measure SNR directly. Neither correlation establishes mediation or causation.

## Secondary NBS and graph results

The network-based statistic (NBS) used unthresholded dWPLI contrasts, a component-forming threshold of |t| = 3.1, and component extent. Each of 5,000 permutations took the largest component across both signs and all four bands. Three components survived correction, all higher with eyes closed. The corrected p-values apply to whole components. [Test settings](results/eegmmidb/nbs_tests.csv) · [All components](results/eegmmidb/nbs_components.csv)

| Band | Edges | Nodes | Component pFWE |
|---|---:|---:|---:|
| Alpha | 127 | 46 | 0.0064 |
| Beta | 84 | 47 | 0.0204 |
| Gamma | 143 | 51 | 0.0042 |

For graphs, negative dWPLI estimates were truncated to zero before proportional thresholding. Only 159 of 680 graphs were connected at the tested densities (0.10–0.30). No band had a complete pair of characteristic path-length AUCs, so all four comparisons were skipped. Gamma clustering AUC was lower with eyes closed (mean difference −0.0288, FDR q = 0.0048). No other graph comparison survived FDR correction. [Density-specific graphs](results/eegmmidb/graph_thresholded_global.csv) · [Participant AUCs](results/eegmmidb/graph_density_auc.csv) · [Graph tests](results/eegmmidb/graph_permutation_tests.csv) · [Skipped tests](results/eegmmidb/stats_skipped.csv)

**Limits.** Run order confounds eye condition with time. Short recordings and one-second connectivity windows limit sampling and frequency resolution. With 17 included participants, the correlations in particular are imprecise. Sensor-space dWPLI can change with signal quality and common sources, and it cannot identify anatomical connections. The graph results also depend on truncation, density and disconnectedness. The [synthetic estimator controls](validation.md#1-estimator-controls) isolate changes in SNR and phase consistency that these recordings cannot separate.

## Reproduce

From the repository root, redraw the figure using only MATLAB and the public tables.

```matlab
addpath(fullfile('examples', 'eegmmidb'));
render_eegmmidb_results();
```

To check the two dWPLI sign-flip tests and the correlations from the tables, use the participant IDs to pair rows. The correlation commands use Statistics and Machine Learning Toolbox.

```matlab
d = fullfile('docs', 'results', 'eegmmidb');
E = readtable(fullfile(d, 'eegmmidb_primary_endpoint.csv'), 'TextType', 'string');
M = readtable(fullfile(d, 'matched_epochs.csv'), 'TextType', 'string');
V = readtable(fullfile(d, 'vigilance_condition_means.csv'), 'TextType', 'string');
addpath(fullfile('extensions', 'stats'));
rng(42, 'twister');
primary = paired_signflip_test(E.dwpli_diff, 5000);
rng(42, 'twister');
matched = paired_signflip_test(M.matchedDifference, 5000);

E = sortrows(E, 'recording');
O = sortrows(V(V.conditionLabel == "EyesOpen_Rest", :), 'recording');
C = sortrows(V(V.conditionLabel == "EyesClosed_Rest", :), 'recording');
assert(isequal(E.recording, O.recording, C.recording));
x = C.posterior_alpha_relative - O.posterior_alpha_relative;
[r, pPearson] = corr(x, E.dwpli_diff);
[rho, pSpearman] = corr(tiedrank(x), tiedrank(E.dwpli_diff));
```

For a full reproduction, place the two EDFs per participant under `<dataDir>/S001/S001R01.edf`, `<dataDir>/S001/S001R02.edf`, and so on through S020. Use a fresh work directory, the [pipeline dependencies](../README.md#scope), BCT and EEGLAB's Biosig extension.

```matlab
setup
addpath(fullfile('examples', 'eegmmidb'));
dataDir = uigetdir(pwd, 'Select the directory containing S001 through S020');
workDir = fullfile(pwd, 'derivatives', 'eegmmidb_reproduction');
study = run_eegmmidb_study(dataDir, workDir);
sensitivity = run_eegmmidb_matched_epochs(workDir);
```

The public CSVs retain their derivative filenames. The one additional table, `matched_epoch_draw_means.csv`, summarizes the saved participant-by-draw differences. It can be exported from an existing run without recomputing connectivity.

```matlab
s = fullfile(workDir, 'derivatives', 'sensitivity');
S = load(fullfile(s, 'matched_epochs.mat'), 'out');
draw = (1:S.out.nDraws)';
meanDifference = mean(S.out.drawDifferences, 1)';
writetable(table(draw, meanDifference), fullfile(s, 'matched_epoch_draw_means.csv'));
```

## References

- Schalk, G. (2009). *EEG Motor Movement/Imagery Dataset*, version 1.0.0. PhysioNet. Open Data Commons Attribution License v1.0. [Dataset and DOI](https://physionet.org/content/eegmmidb/1.0.0/)
- Schalk, G., et al. (2004). *BCI2000: A general-purpose brain-computer interface (BCI) system*. IEEE Transactions on Biomedical Engineering, 51(6), 1034–1043. [PubMed](https://pubmed.ncbi.nlm.nih.gov/15188875/)
- Pollard, T., et al. (2026). *PhysioNet as a global platform for biomedical research*. Nature Health, 1, 792–795. [Publisher](https://www.nature.com/articles/s44360-026-00096-z)
- Vinck, M., et al. (2011). *An improved index of phase-synchronization for electrophysiological data in the presence of volume-conduction, noise and sample-size bias*. NeuroImage, 55(4), 1548–1565. [PubMed](https://pubmed.ncbi.nlm.nih.gov/21276857/)
- Zalesky, A., Fornito, A., & Bullmore, E. T. (2010). *Network-based statistic: Identifying differences in brain networks*. NeuroImage, 53(4), 1197–1207. [PubMed](https://pubmed.ncbi.nlm.nih.gov/20600983/)
- Rubinov, M., & Sporns, O. (2010). *Complex network measures of brain connectivity: Uses and interpretations*. NeuroImage, 52(3), 1059–1069. [PubMed](https://pubmed.ncbi.nlm.nih.gov/19819337/)
