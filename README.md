# Interpreting EEG connectivity in MATLAB

When estimated connectivity changes, what else could have changed? This pipeline examines that question with synthetic signals and paired eyes-open and eyes-closed EEG recordings. Its primary measure is FieldTrip's debiased estimator of squared weighted phase lag index (dWPLI). Phase-locking value (PLV) and coherence provide complementary measures of dependence between sensors.

## Signal quality, shared input, and trial count

In synthetic signals, mean dWPLI increased both when phase differences became more consistent and when observation noise decreased. In the noise experiment, the underlying signals and their phase offsets were identical across conditions, yet reducing the noise raised mean dWPLI from 0.33 to 0.96. An increase of this kind can therefore occur without a change in phase coupling.

The three measures also responded differently to shared input and trial count. Adding the same instantaneous signal to two independent channels left dWPLI near zero while PLV and coherence rose by 0.44 and 0.49, respectively. With independent channels and 20 trials in one condition versus 80 in the other, PLV and coherence were each about 0.10 lower in the condition with more trials. Matching the counts removed this mean difference and increased the variability of the estimates. Each comparison used 200 realizations. [Synthetic experiments and results](docs/validation.md#1-estimator-controls)

![Estimates and paired differences for dWPLI, PLV, and coherence across the synthetic controls](docs/results/estimator_controls.png)

## Alpha connectivity during eyes-open and eyes-closed rest

Eye closure provides a familiar change in spectral state. In the PhysioNet EEG Motor Movement/Imagery Dataset (EEGMMIDB), 17 of 20 participants met the quality criteria for the paired comparison. Posterior relative alpha power increased with eyes closed in all 17. Mean alpha dWPLI across sensor pairs increased in 13, from a group mean of 0.047 with eyes open to 0.102 with eyes closed (paired difference +0.055, two-sided sign-flip p = 0.0046).

After matching epoch counts within participants, the mean dWPLI difference was +0.0546. Larger increases in posterior relative alpha tended to accompany larger dWPLI increases in a post hoc comparison. The recordings recover the expected spectral response to eye closure, but they cannot distinguish a change in coupling from the influence of signal quality on the estimate. Relative alpha power does not measure signal-to-noise ratio directly. [EEGMMIDB results, exclusions, and limitations](docs/eegmmidb.md)

![Paired posterior relative alpha and mean alpha dWPLI, original and matched differences, and the exploratory association between changes](docs/results/eegmmidb/eegmmidb_results.png)

## Analysis workflow

The pipeline reconstructs events from continuous recordings, assigns conditions, preprocesses and epochs the EEG, and records the reason for each quality-control exclusion. Paired contrasts can be evaluated at the level of sensor networks with the network-based statistic (NBS), or across graph densities using summaries of network topology. Optional analyses cover spectral markers of vigilance, connectivity in template source space, power correlation, and mutual information. Sensor networks cannot identify anatomical connections, and source localization with template anatomy is exploratory. [Methods and limitations](docs/methods.md)

```mermaid
flowchart LR
    A[Raw EEG] --> B[Events + conditions] --> C[Preprocessing + QC] --> D[Sensor connectivity]
    D --> E[Graph metrics] --> F[Paired inference]
    D -->|NBS| F
```

In an end-to-end simulation, the pipeline excluded an unusable recording and recovered an increase in shared lagged alpha. In a second simulation with no programmed change, noise and attrition produced nonzero differences, and the clustering difference reversed sign across graph densities. The NBS implementation agreed with an independent reference implementation in the tested cases and rejected 5 of 200 datasets under a symmetric null at α = 0.05. These simulations characterize the specified conditions and do not estimate the error rate of the full pipeline. All 118 regression tests passed in the reported run with MATLAB R2024b and EEGLAB 2026.1.0. [Validation studies](docs/validation.md)

## Running the examples

The full pipeline requires MATLAB with Signal Processing Toolbox, EEGLAB with clean_rawdata, Picard, ICLabel and DIPFIT, and FieldTrip. Graph analysis uses the Brain Connectivity Toolbox (BCT). Run the synthetic example and regression tests from the repository root.

```matlab
setup
demo = run_demo();           % writes the synthetic results and figure to derivatives/demo
results = run_all_tests();   % writes validation_record.txt
```

The EEGMMIDB figure can be redrawn in MATLAB from the included CSV tables.

```matlab
addpath(fullfile('examples', 'eegmmidb'));
render_eegmmidb_results();
```

To reproduce the EEGMMIDB analysis, install EEGLAB's Biosig extension, set `dataDir` to the folder containing the participant EDF directories, and choose a fresh `workDir`. [Input layout and reproduction commands](docs/eegmmidb.md#reproduce)

```matlab
setup
addpath(fullfile('examples', 'eegmmidb'));
study = run_eegmmidb_study(dataDir, workDir);
sensitivity = run_eegmmidb_matched_epochs(workDir);
```

### Using other recordings

`run_pipeline` accepts a pre/post design with block markers. Each recording occupies one folder of numbered `.mat` parts, with event codes stored as pulses on a trigger row. Set `cfg.recording.folderPattern` to match the recording IDs. For a continuous EEGLAB dataset, the following example converts the input and sets the channel rows and sampling rate.

```matlab
cfg = config_example(projectDir);
cfg.recording.folderPattern = 'sub*';
info = eeglab_to_parts(cfg, pop_loadset('filename', 'sub01.set'), 'sub01');
cfg.recording.dataChannels = 1:info.nChannels;
cfg.recording.triggerChannel = info.triggerChannel;
cfg.recording.expectedSrate = info.srate;
% Set the event codes in cfg.events and describe the design in cfg.design.
run_pipeline(cfg);
```

Existing outputs stop the run unless `cfg.overwrite = true`. For other designs, `compute_connectivity(cfg, EEG, labels)` accepts an epoched EEGLAB dataset with one condition per epoch in `labels.condition`. The epoch-based extensions accept a `records` array. [Input format](docs/pipeline.md) · [Extension inputs](docs/pipeline.md#extensions)

## Repository layout

```text
pipeline/     import, events, preprocessing, quality control, and sensor connectivity
extensions/   graph analysis, paired inference, vigilance, source analysis, and PowerCorr/MI
synthetic/    deterministic signal and recording generators
validation/   estimator controls, NBS null simulation, and no-change pipeline example
examples/     EEGMMIDB conversion, analysis, epoch matching, and figure
tests/        regression tests (matlab.unittest)
docs/         methods, data formats, validation studies, and results
```

## Provenance and AI assistance

Muhammed Joghatayi developed and ran the original analysis for a private EEG study using recordings collected by the study team. The private participant data, results, and configuration are excluded from this repository. The event codes and contrasts in `config_example.m` are synthetic defaults. The public EEGMMIDB example has its own configuration and includes numerical results derived from the PhysioNet recordings.

The author used Claude (Anthropic) for code cleanup, comments, and documentation when preparing the private-study code for public release. No private-study participant data were shared with AI systems. For the later EEGMMIDB example, AI assistance included writing example code and documentation and reviewing numerical outputs derived from public EEG. The author is responsible for the analysis and its interpretation.

**Inference limits:**

- Sensor networks are not anatomical connections.
- The source analysis uses template anatomy and is exploratory.
- Passing tests show that the software behaves as specified on synthetic fixtures. They do not establish biological validity or the error rate of the full pipeline. [Methods and limitations](docs/methods.md)

**About this repository:**

- The pipeline was adapted from a private EEG study. Its participant data, results and study configuration are excluded. The trigger codes and contrasts in `config_example.m` are synthetic defaults.
- The EEGMMIDB example has its own recording configuration and includes numerical results from public EEG.

**AI assistance:**

- The author wrote the original private EEG analysis and used Claude (Anthropic) for code cleanup, comments and documentation when preparing it for public release. No private-study participant data were shared with AI systems.
- For the EEGMMIDB example, AI assistance included writing example code and documentation and reviewing numerical outputs derived from public EEG. The author is responsible for the analysis and its interpretation.

**Author:** Muhammed Joghatayi developed and ran the private EEG analysis. Its study team collected those recordings. The public example uses PhysioNet EEGMMIDB.

**Dependencies:**

- MATLAB with Signal Processing Toolbox;
- EEGLAB with clean_rawdata, Picard, ICLabel and DIPFIT;
- FieldTrip;
- BCT (graph analysis).

**License:** BSD 3-Clause ([LICENSE](LICENSE)). External toolboxes keep their own licenses.
