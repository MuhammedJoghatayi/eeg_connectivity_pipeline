# Running the pipeline: stages and data contracts

## Core execution

`run_pipeline(cfg)` calls the following stages. `config_example.m` is the synthetic example configuration, not a participant-study configuration.

| Stage | Behavior |
|---|---|
| `load_recording` | Load numbered parts, concatenate, retain junction samples, and select configured data/trigger rows |
| `extract_events` | Detect/decode pulses, locate the phase boundary, and segment explicit blocks |
| `assign_conditions` | Assign phase/block/task and valid switch/repetition labels |
| `preprocess_eeg` | EEGLAB import, resampling, filters, bad-channel detection, Picard ICA, ICLabel |
| `evaluate_subject_qc` | Check channel quality; a failure skips cleaning, epoching, and connectivity |
| `clean_and_epoch` | Remove flagged components, interpolate channels, average reference, epoch, and reject artifacts |
| `evaluate_subject_qc` | Apply all available channel/component/epoch/contrast-trial gates |
| `compute_connectivity` | Estimate dWPLI, PLV, and coherence for eligible conditions |
| `extract_group_contrast` | Stack paired conditions from included recordings with matching metadata |

ICA and ICLabel run inside preprocessing, before the first QC gate. A recording that fails channel QC is saved with what is known at that point, and its `epochInfo` and `conn` stay empty. One that fails later keeps its QC reasons and skips connectivity. Existing subject or epoch files stop the run unless `cfg.overwrite` is true, so they are never reused by accident. Files from recordings outside the current raw selection are refused even with overwrite on. A fresh derivatives folder is the simplest way to change inputs or settings. If you do overwrite, rerun the core and every extension you need; no runner updates the stages before it. With `saveEpochs` off, old epoch files of the recomputed recordings are deleted.

After the input and overwrite checks pass, the target group MAT file and `group/qc_summary.csv` are removed before recording processing starts. A failure can still leave partial subject and epoch outputs. Do not run extensions on that partial folder; rerun the core successfully in a fresh derivatives directory first. Input or overwrite refusals leave existing aggregates intact.

## Input

The synthetic layout is `raw/rec01/rec01_part1.mat`, `raw/rec01/rec01_part2.mat`, and similarly for other generated recordings. `rec01` is a synthetic identifier. Folder and part patterns are configurable; numeric part order places part 10 after part 9.

| Variable in each part file | Contract |
|---|---|
| `data` | Numeric rows × samples; extra singleton dimensions are squeezed |
| `srate` | Scalar sampling rate in Hz, consistent across parts |
| `labels` | Optional row labels; if present, label every stored row, including the trigger |

Parts must have the same number of rows, in the same order. If labels are supplied, they must match exactly across parts, and labeled and unlabeled parts can't be mixed. Without labels, channel identity and order are up to whoever supplies the files. Row roles are set in the configuration: `dataChannels`, `excludeChannels` and `triggerChannel`. The trigger row is zero between pulses and holds the code value during a pulse; the codes shipped here are invented for the synthetic generator. Channel coordinates come from a supplied montage file, or from the standard DIPFIT template by electrode label.

`eeglab_to_parts(cfg, EEG, recordingId)` writes this layout from any continuous EEGLAB dataset. Boundary events split it into parts, and every other event becomes a one-sample pulse on a trigger row placed after the EEG channels. Numeric event types, or text types such as `'11'`, are used as codes; other types need `options.codeMap` or `options.ignore`. A type left over, events too close for `extract_events` to separate, a recording id that doesn't match `cfg.recording.folderPattern`, epoched input and existing part files are all errors, and nothing is written.

## Core outputs

All paths below are relative to `cfg.paths.derivatives` and are generated at runtime. The public EEGMMIDB example includes a copy of its [QC summary](results/eegmmidb/qc_summary.csv).

| File | Contents |
|---|---|
| `subjects/<id>.mat` | `result`: id, settings (`cfg` without `paths`), MATLAB version, eventInfo, trials, trialSummary, prep, epochInfo, qc, conn |
| `group/<contrastName>.mat` | `group`: paired arrays, settings (`cfg` without `paths`), metadata, included/excluded recordings, trial counts |
| `group/qc_summary.csv` | Inclusion, reasons, bad-channel/component fractions, epoch retention |
| `epochs/<id>.mat` | `record`: cleaned epochs, per-epoch labels, QC decision (when `cfg.saveEpochs`) |

`result.conn.results(k)` holds a condition's `label`, `nTrials`, `skipped`, `reason`, and requested connectivity matrices of size channel × channel × band. Metadata are `channelLabels`, `bandNames`, and `measures`. `group.A.<measure>` and `group.B.<measure>` have dimensions recording × channel × channel × band, corresponding to `cfg.contrast.condA` and `condB`. Both conditions must be usable; if no recording qualifies, the run stops and lists every exclusion. Channel labels, band names, measure names, their ordering, and both matrix shapes must match before stacking.

## Extensions

Every extension takes the same `cfg`. Its own section (`cfg.graph`, `cfg.stats`, `cfg.vigilance`, `cfg.source`, `cfg.powercorrMI`) holds only the settings specific to it. Bands, measures, the minimum epochs per condition, the analysis window, seed, `overwrite` and `verbose` come from the core sections, and outputs go to `<derivatives>/<extension>/`. As in the core, existing result files cause an error unless `cfg.overwrite` is true. Extension outputs keep their module settings and the MATLAB version; the full analysis settings are in the subject files. Recompute upstream stages first after changing inputs or core settings. `setup` puts every extension folder on the path.

After `demo = run_demo()` has produced derivatives and `demo.figureFile` (a QC/paired-connectivity PNG):

```matlab
cfg = demo.result.cfg;
cfg.stats.graph.minSubjects = 4;   % demo only: inspect the current retained count in demo.result.qcTable
cfg.stats.nbs.minSubjects   = 4;   % demo only; not a setting for real data

graph     = run_graph_analysis(cfg);      % needs BCT
stats     = run_group_inference(cfg);
vigilance = run_vigilance_analysis(cfg);  % these three read epochs/*.mat
source    = run_source_analysis(cfg);     % needs FieldTrip template assets
pcmi      = run_powercorr_mi(cfg);
```

The graph runner reads `subjects/*.mat` and writes `graph/graph_results.mat` and CSV tables of weighted metrics, density-specific topology, node metrics, density-normalized AUC summaries, and skipped cells.

A graph or statistics CSV is written only when its table has rows. On a successful overwrite, a CSV left from the previous run is deleted if its new table is empty; that includes the skip, component and inclusion exports. The MAT file keeps the empty table. Only files the runners name themselves are touched. A missing CSV is therefore not a null result: check the MAT output and the skip and inclusion records.

The statistics runner reads graph summaries and **unthresholded** subject connectivity. It writes `stats/stats_results.mat`, graph permutation tests, NBS test/component/edge/inclusion tables, and skips when applicable. NBS inference is component-level (see [methods](methods.md)). The default `minSubjects` of 10 exceeds the demo sample, so without the override above the statistics runner skips on demo output, as it should. The override exercises the code; four recordings support no inferential conclusion.

The epoch-based extensions (vigilance, source, PowerCorr/MI) read the records that `load_epoch_records(cfg)` returns from `epochs/`:

```matlab
record.id                 % recording identifier
record.EEG.data           % channels x samples x epochs
record.EEG.srate          % Hz
record.EEG.times          % ms, one value per sample
record.EEG.chanlocs       % .labels names the channels
record.labels.condition   % one label per epoch
record.labels.transition  % one label per epoch ('' when none)
record.include            % subject QC decision
record.reason             % QC reasons when excluded
```

Recordings excluded at channel QC were never epoched and have no file. Those excluded at the second QC pass are saved with `include = false` and reported as skipped. Each runner also accepts a `records` struct array directly, for example `run_vigilance_analysis(cfg, records)`, for epochs prepared elsewhere.

## Running the tests

Run `run_all_tests` from the repository root. It writes `validation_record.txt` with dependency versions and every test outcome. See [validation](validation.md). Generated outputs are excluded from version control.
