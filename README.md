# EEG connectivity: a MATLAB pipeline with estimator controls

This is a MATLAB workflow that takes raw multi-part EEG through to sensor connectivity, graph metrics and paired inference. Every QC exclusion is criterion-based and reported. It is built on EEGLAB, FieldTrip and BCT, and it is validated on synthetic data only.

The central question is: **when estimated connectivity changes, what else could have changed?**

## Key result

From 200 synthetic realizations per scenario, run through the same estimator the pipeline uses:

- **SNR alone moves dWPLI.** With identical latent signals, lower observation noise raised mean dWPLI from 0.326 to 0.959. A dWPLI increase is therefore not, by itself, evidence of stronger phase coupling.
- **Instantaneous shared input does not.** dWPLI stayed near zero while PLV and coherence rose by 0.44 and 0.49. This is why dWPLI is the primary measure here.
- **Trial imbalance biases PLV and coherence.** With 20 vs 80 trials and zero true dependence, both shifted by about −0.10. Matching trial counts removes the shift but widens the spread.

![Synthetic controls: A/B estimates and paired differences for dWPLI, PLV and coherence](docs/results/estimator_controls.png)

[Setup, full table and limits](docs/validation.md#1-estimator-controls)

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
tests/        118 tests (matlab.unittest)
docs/         methods.md · pipeline.md · validation.md
```

## Quick start

```matlab
setup                        % add folders, check dependencies
demo    = run_demo();        % synthetic end-to-end run and figure, in derivatives/demo
results = run_all_tests();   % writes validation_record.txt
```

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

- The code is adapted from a research analysis for this portfolio. It is not the code or data package of any study.
- Participant data, results or study configuration are removed. Trigger codes and contrasts are invented defaults.

**AI assistance:**

- The code in this repository was originally written by the author for the underlying research analysis. When preparing the code for public release, the author used Claude (Anthropic) as an assistant for adding and revising code comments, cleaning up the code, and editorial work on the documentation. No participant data were shared with any AI system. All AI-assisted changes were reviewed by the author; the methodological decisions, the final code, and responsibility for both remain the author's.

**Author:** Muhammed Joghatayi developed and ran the underlying research analysis; the study team collected the EEG.

**Dependencies:**

- MATLAB with Signal Processing Toolbox;
- EEGLAB with clean_rawdata, Picard, ICLabel and DIPFIT;
- FieldTrip;
- BCT (graph analysis).

**License:** BSD 3-Clause ([LICENSE](LICENSE)). External toolboxes keep their own licenses.
