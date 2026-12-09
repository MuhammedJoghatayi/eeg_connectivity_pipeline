# EEGMMIDB: eyes closed vs eyes open

Closing the eyes usually increases posterior alpha power. Does alpha-band connectivity also increase, and how much of the difference persists when both conditions contribute the same number of epochs? The two baseline runs in EEGMMIDB provide a paired comparison in which both spectral power and connectivity can be measured in the same participants. [Barry et al. (2007), eyes-closed and eyes-open resting EEG](https://pubmed.ncbi.nlm.nih.gov/17911042/)

## Recordings and quality control

The analysis used participants S001–S020 from PhysioNet's EEG Motor Movement/Imagery Dataset. Each participant rested for approximately one minute with eyes open (R01), then for approximately one minute with eyes closed (R02). EEG was recorded from 64 scalp electrodes at 160 Hz. The converter joined the two runs and placed epoch onsets at two-second intervals within each run. Epochs extended from −0.5 to 1.5 s around each onset. Connectivity was estimated over the 0–1 s interval with a Hanning taper. [Dataset](https://physionet.org/content/eegmmidb/1.0.0/) · [Example configuration](../examples/eegmmidb/config_eegmmidb.m) · [Methods](methods.md)

All 20 recordings were converted. Seventeen met the pipeline's standard quality criteria and contributed to the paired contrast. Two participants exceeded the bad-channel limit. A third had low overall epoch retention and too few eyes-open epochs. [QC decisions for all 20 participants](results/eegmmidb/qc_summary.csv)

| Participant | Reason for exclusion |
|---|---|
| S005 | 40.6% bad channels (maximum 15%) |
| S009 | 53.3% of epochs retained (minimum 70%) and 3 eyes-open epochs retained (minimum 15) |
| S011 | 18.8% bad channels (maximum 15%) |

## Alpha connectivity and posterior alpha power

The primary endpoint was mean alpha-band (8–13 Hz) debiased squared weighted phase lag index (dWPLI). Each distinct sensor pair contributed once to the mean, including pairs with negative finite-sample estimates. For each participant, the contrast was the eyes-closed value minus the eyes-open value. Mean alpha dWPLI was higher with eyes closed in 13 of 17 participants. [Participant endpoints and epoch counts](results/eegmmidb/eegmmidb_primary_endpoint.csv)

Posterior relative alpha power served as a spectral positive control. It was measured over the whole epoch as the alpha fraction of 1–30 Hz power across O1, O2, Oz, POz, PO7, and PO8. All 17 participants showed the expected increase with eyes closed. The table gives participant means by condition and paired effects, with two-sided p-values from 5,000 sign flips. [Spectral condition means](results/eegmmidb/vigilance_condition_means.csv) · [Spectral group tests](results/eegmmidb/vigilance_group_tests.csv)

| Endpoint | Eyes open | Eyes closed | Mean paired difference | Cohen's dz | p |
|---|---:|---:|---:|---:|---:|
| Mean alpha dWPLI | 0.047 | 0.102 | +0.055 | 0.78 | 0.0046 |
| Posterior relative alpha | 0.187 | 0.519 | +0.332 | 1.67 | 0.0002 |

![Paired spectral and connectivity values, original and matched dWPLI differences, and the association between participant changes](results/eegmmidb/eegmmidb_results.png)

**Figure.** Lines join each participant's eyes-open and eyes-closed values for posterior relative alpha (A) and mean alpha dWPLI (B). Black diamonds mark condition means. Each point in C and D represents one participant. The dashed line in C marks equality of the original and epoch-matched dWPLI differences. Panel D shows the exploratory association between changes in posterior relative alpha and dWPLI.

## Epoch matching and spectral–connectivity association

Two post hoc analyses examined potential contributors to the dWPLI difference. The first matched epoch counts within each participant by sampling the condition with more epochs without replacement until its count equaled that of the smaller condition. Pairs with equal counts retained all epochs. Estimates from 100 repetitions (seed 42) were averaged within participant before inference.

The matched mean difference was +0.0546 (paired dz = 0.77, sign-flip p = 0.0050), or 98.5% of the original difference. Every participant retained the original direction of change, and the group mean was positive in all 100 draws. Matching accounts for the observed count imbalance, although other effects of epoch selection and preprocessing remain possible. [Matched participant results](results/eegmmidb/matched_epochs.csv) · [Group mean for each draw](results/eegmmidb/matched_epoch_draw_means.csv)

The second analysis examined whether participants with larger increases in posterior relative alpha also had larger increases in mean alpha dWPLI. Across the 17 participants, Pearson r was 0.56 (p = 0.0198) and Spearman rho was 0.45 (p = 0.0709, two-sided t approximation on ranks). Relative alpha power does not measure signal-to-noise ratio directly. These exploratory correlations cannot establish whether a change in alpha power caused or mediated the connectivity difference.

## Secondary network and graph results

The network-based statistic (NBS) identified three components with higher dWPLI during eyes-closed rest. The analysis used the unthresholded dWPLI contrasts and a two-sided component-forming threshold of |t| = 3.1. Family-wise correction used the largest component extent (number of edges) across both signs and all four bands in each of 5,000 permutations. The resulting p-values apply to each component as a whole. [Test settings](results/eegmmidb/nbs_tests.csv) · [All components](results/eegmmidb/nbs_components.csv)

| Band | Edges | Nodes | Component pFWE |
|---|---:|---:|---:|
| Alpha | 127 | 46 | 0.0064 |
| Beta | 84 | 47 | 0.0204 |
| Gamma | 143 | 51 | 0.0042 |

The graph analysis set negative dWPLI estimates to zero before proportional thresholding and summarized each metric by its area under the density curve (AUC). Across densities of 0.10–0.30, only 159 of 680 graphs were connected. No participant had a characteristic path-length AUC in both conditions in any band, precluding all four paired comparisons. Gamma clustering AUC was lower with eyes closed (mean difference −0.029, FDR q = 0.0048). It was the only graph comparison to survive FDR correction. [Density-specific graphs](results/eegmmidb/graph_thresholded_global.csv) · [Participant AUCs](results/eegmmidb/graph_density_auc.csv) · [Graph tests](results/eegmmidb/graph_permutation_tests.csv) · [Skipped tests](results/eegmmidb/stats_skipped.csv)

## Interpretation

The increase in posterior relative alpha during eyes-closed rest confirms the expected spectral difference. The underlying phase coupling in these recordings is unknown. Sensor-space dWPLI is sensitive to signal quality and common sources and cannot identify anatomical connections. The synthetic controls show how a change in signal-to-noise ratio or phase consistency can affect the estimate when either is varied in isolation. [Synthetic estimator controls](validation.md#1-estimator-controls)

Eyes-open rest always came first, so eye condition is confounded with time. The short runs limit the number of epochs, and the one-second connectivity window limits frequency resolution. With 17 participants, the correlations are imprecise. Interpretation of the graph results also depends on the treatment of negative weights, the choice of density, and the prevalence of disconnected graphs.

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

For a full reproduction, place the two EDFs per participant under `<dataDir>/S001/S001R01.edf`, `<dataDir>/S001/S001R02.edf`, and so on through S020. Use a fresh work directory, the [pipeline dependencies](../README.md#running-the-examples), BCT and EEGLAB's Biosig extension.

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
