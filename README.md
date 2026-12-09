# Figure scripts

| Script | Manuscript figure |
|---|---|
| [`plot_condition_onsets.m`](plot_condition_onsets.m) | Figure 1b. Condition onsets for an example Olesen session. |
| [`plot_position_correctness.m`](plot_position_correctness.m) | Figure 1c. Per-position correctness for an example Olesen session. |
| [`plot_response_navigation.m`](plot_response_navigation.m) | Figures 1d and 1e. Response-window button timing and navigation efficiency for an example Olesen session. |
| [`plot_figure2.m`](plot_figure2.m) | Figures 2a–d. Paired WM5 accuracy, between-group change, response initiation, and serial-position accuracy. Uses [`figure2_bootstrap_plan.mat`](figure2_bootstrap_plan.mat). |
| [`plot_figure3.m`](plot_figure3.m) | Figures 3a–c. Paired MB accuracy and longitudinal accuracy trajectories. |

## Study data

The repository provides MATLAB code for the manuscript. Reproducing the study results requires access to the study data described in the manuscript’s Data Availability statement. Keep the participant-level trial TSV and generated workbooks in a study-data directory outside the repository.

## Working-memory location recall and relative order

| File in `src/` | Purpose |
|---|---|
| `olesen_wm_memory_components.m` | Scores location recall and relative order in WM3 and WM5, estimates earlier-to-later changes, and runs the 12 component tests. |
| `olesen_MB34_resampling.mat` | Supplies the saved bootstrap and permutation indices for the primary comparison. Keep this file beside `olesen_wm_memory_components.m`. |
| `olesen_export_trial_workbook.m` | Exports the trial rows and their recalled and missed targets to Excel. |

Location recall is the fraction of target locations selected at least once, regardless of order. For relative order, the analysis collapses consecutive duplicate selections and scores the order of target pairs for which both locations were selected exactly once. `estimate_pp` is expressed in percentage points. The analysis reports within-diagnosis change and the ALL-minus-MB difference in change, with Holm adjustment across the 12 tests.

Run from the repository root in MATLAB. Set `dataDir` to your study-data directory and `trialFile` to the matching trial-level TSV. The analysis uses the primary intervention-window comparison (`MB34`). The TSV includes `group`, `subject`, `visit`, `condition`, `run`, `trial`, `correct`, `target`, and `response`. The target and response columns contain JSON arrays of grid locations. Visit 1 is earlier and visit 2 is later. Reproducing the saved resampling draws requires the same sorted participant order within each diagnosis.

```matlab
addpath('src')
dataDir = 'path/to/study_data';
trialFile = fullfile(dataDir, 'trials.tsv');
result = olesen_wm_memory_components(trialFile);
```

The primary input contains 936 WM3 and WM5 trials from 17 ALL and 22 MB participants. The analysis returns the statistical tests in `result.tests` and the WM5 misordering counts in `result.misordering`. The reference run found 29 of 468 WM5 trials with all five targets selected in the wrong order.

### Trial workbook

Use the same TSV to create eight Excel sheets, one for each diagnosis, condition, and visit. Columns `recalled_targets` and `missed_targets` list locations in target order. `recalled_count` and `target_count` give the numerator and denominator for each trial.

```matlab
workbookFile = fullfile(dataDir, 'Olesen_trials_by_visit.xlsx');
sheetSummary = olesen_export_trial_workbook(trialFile, workbookFile);
```

Pass `false` as the third argument to export four diagnosis-by-condition sheets with both visits together. Choose a new output filename for each export. For a manual check, sum `recalled_count` and `target_count` within each participant, condition, and visit. Each visit has 18 possible target locations for WM3 and 30 for WM5.
