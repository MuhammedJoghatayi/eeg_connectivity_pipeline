# EEG connectivity: a MATLAB pipeline with estimator controls

This is a MATLAB workflow that takes raw multi-part EEG through to sensor connectivity, graph metrics and paired inference. Every QC exclusion is criterion-based and reported. The workflow uses EEGLAB, FieldTrip and BCT. It has been tested on synthetic data and run on public resting EEG.

The central question is: **when estimated connectivity changes, what else could have changed?**

## Key result

From 200 synthetic realizations per scenario, run through the same estimator the pipeline uses:

- **SNR alone moves dWPLI.** With identical latent signals, lower observation noise raised mean dWPLI from 0.326 to 0.959. A dWPLI increase is therefore not, by itself, evidence of stronger phase coupling.
- **Instantaneous shared input does not.** dWPLI stayed near zero while PLV and coherence rose by 0.44 and 0.49. This is why dWPLI is the primary measure here.
- **Trial imbalance biases PLV and coherence.** With 20 vs 80 trials and zero true dependence, both shifted by about −0.10. Matching trial counts removes the shift but widens the spread.

![Synthetic controls: A/B estimates and paired differences for dWPLI, PLV and coherence](docs/results/estimator_controls.png)

[Setup, full table and limits](docs/validation.md#1-estimator-controls)

## Empirical example: eyes closed vs eyes open

Seventeen of 20 EEGMMIDB participants entered the paired contrast. With eyes closed, posterior relative alpha increased in all 17 and mean alpha dWPLI increased in 13. The mean dWPLI difference was +0.055453 (two-sided sign-flip p = 0.0046) and remained +0.054614 after matching epoch counts. The spectral result recovers an expected state difference. The underlying phase coupling is unknown.

![Paired posterior relative alpha and mean alpha dWPLI, epoch-count matching, and the exploratory association between changes](docs/results/eegmmidb/eegmmidb_results.png)

[Setup, exclusions, results and limits](docs/eegmmidb.md)

## Pipeline

```mermaid
flowchart LR
    A[Raw EEG] --> B[Events + conditions] --> C[Preprocessing + QC] --> D[Sensor connectivity]
    D --> E[Graph metrics] --> F[Paired inference]
    D -->|NBS| F
```

The primary measure is dWPLI, FieldTrip's debiased squared wPLI. PLV and coherence are reported alongside it, because they respond to different things.

Optional extensions cover vigilance confounds, template-source connectivity, and power correlation and mutual information.

```
pipeline/     core stages: EEGLAB import, events, conditions, preprocessing, QC, connectivity
extensions/   graph, stats (sign-flip, FDR, NBS), vigilance, source, powercorr_mi
synthetic/    deterministic data generators
validation/   estimator controls, NBS null diagnostic, no-change pipeline case
examples/     EEGMMIDB conversion, study, matched epochs and figure
tests/        118 tests (matlab.unittest)
docs/         methods.md · pipeline.md · validation.md · eegmmidb.md · results/
```

## Quick start

```matlab
setup                        % add folders, check dependencies
demo    = run_demo();        % synthetic end-to-end run and figure, in derivatives/demo
results = run_all_tests();   % writes validation_record.txt
```

For EEGMMIDB, run the following from the repository root. The figure needs only MATLAB and the retained CSVs.

```matlab
addpath(fullfile('examples', 'eegmmidb'));
render_eegmmidb_results();
```

To reproduce the analysis with local EDFs, run `setup`, then `run_eegmmidb_study(dataDir, workDir)` and `run_eegmmidb_matched_epochs(workDir)`. Use a fresh work directory and install the EEGLAB Biosig extension. [Input layout and commands](docs/eegmmidb.md#reproduce)

`run_pipeline` expects one folder per recording, holding numbered `.mat` part files with the events as pulses on a trigger row ([data contracts](docs/pipeline.md)). It is built for a pre/post exposure design with block markers. To use your own recordings:

  1. Call `cfg = config_example(projectDir)` and set `cfg.recording.folderPattern` to match your recording ids.

  2. Convert each recording; anything EEGLAB opens will do: `info = eeglab_to_parts(cfg, pop_loadset('filename', 'sub01.set'), 'sub01');`

  3. Set `cfg.recording.dataChannels = 1:info.nChannels`, `cfg.recording.triggerChannel = info.triggerChannel` and `cfg.recording.expectedSrate = info.srate`, then describe your codes and design in `cfg.events` and `cfg.design`.

  4. Run `run_pipeline(cfg)`. Existing outputs stop the run unless `cfg.overwrite = true`.

For any other design, skip `run_pipeline` and bring your own epochs. `compute_connectivity(cfg, EEG, labels)` takes an epoched EEGLAB dataset with one condition per epoch in `labels.condition`, and the epoch-based extensions take a `records` array ([extensions](docs/pipeline.md#extensions)).

## Validation

On MATLAB R2024b with EEGLAB 2026.1.0, all 118 tests pass. Beyond the estimator controls above, [validation](docs/validation.md) reports three more studies:

- **NBS:** the custom NBS matches a separately written reference implementation. Under a symmetric null it rejected 5 of 200 datasets at α = 0.05.
- **No-change pipeline case:** the full pipeline was run with no programmed change. Noise and attrition alone produce nonzero differences, and the clustering change reverses sign across graph densities.
- **Positive demo:** an unusable recording is excluded by its criterion, and an increase in shared lagged alpha is recovered.

## Scope

**Inference limits:**

- Sensor networks are not anatomical connections.
- The source analysis uses template anatomy and is exploratory.
- Passing tests show that the software behaves as specified on synthetic fixtures. They do not establish biological validity or the error rate of the full pipeline. [Methods and limitations](docs/methods.md)

**About this repository:**

- The pipeline was adapted from a private EEG study. Its participant data, results and study configuration are excluded. The trigger codes and contrasts in `config_example.m` are synthetic defaults.
- The EEGMMIDB example has its own recording configuration and includes numerical results from public EEG.

**AI assistance:**

- The author wrote the original private EEG analysis and used Claude (Anthropic) for code cleanup, comments and documentation when preparing it for public release. No private-study participant data were shared with AI systems.
- For the later EEGMMIDB example, AI assistance included example code, review of numerical outputs derived from public EEG, and documentation. The author is responsible for the analysis and its interpretation.

**Author:** Muhammed Joghatayi developed and ran the private EEG analysis. Its study team collected those recordings. The public example uses PhysioNet EEGMMIDB.

**Dependencies:**

- MATLAB with Signal Processing Toolbox;
- EEGLAB with clean_rawdata, Picard, ICLabel and DIPFIT;
- FieldTrip;
- BCT (graph analysis).

**License:** BSD 3-Clause ([LICENSE](LICENSE)). External toolboxes keep their own licenses.
