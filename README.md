# Figure scripts

| Script | Manuscript figure |
|---|---|
| [`plot_condition_onsets.m`](plot_condition_onsets.m) | Figure 1b. Condition onsets for an example Olesen session. |
| [`plot_position_correctness.m`](plot_position_correctness.m) | Figure 1c. Per-position correctness for an example Olesen session. |
| [`plot_response_navigation.m`](plot_response_navigation.m) | Figures 1d and 1e. Response-window button timing and navigation efficiency for an example Olesen session. |
| [`plot_figure2.m`](plot_figure2.m) | Figures 2a–d. Paired WM5 accuracy, between-group change, response initiation, and serial-position accuracy. Uses the saved `figure2_bootstrap_plan.mat` input (obtain separately if not available in your local copy). |
| [`plot_figure3.m`](plot_figure3.m) | Figures 3a–c. Paired MB accuracy and longitudinal accuracy trajectories. |
| [`Figure5bc/+ppi_followup/plot_figure5.m`](Figure5bc/+ppi_followup/plot_figure5.m) | Figures 5b–c. Condition-specific recall coupling and adjusted associations between WM5 coupling decreases and accuracy gains. |

## Study data

The repository provides MATLAB analysis and figure-generation code for the manuscript. Reproducing the study results requires authorized access to the study data described in the manuscript’s Data Availability statement. Participant-level data, MRI images, and patient-derived numerical input and output tables for Figures 5b–c are not provided here. Keep restricted inputs and generated results, including trial TSVs and workbooks, in an authorized study-data directory outside the repository.

## Working-memory location recall and relative order

| File | Purpose |
|---|---|
| `olesen_wm_memory_components.m` | Scores location recall and relative order in WM3 and WM5, estimates earlier-to-later changes, and runs the 12 component tests. |
| `olesen_MB34_resampling.mat` | Required saved bootstrap and permutation indices for the primary comparison. Obtain the authorized input separately and keep it beside `olesen_wm_memory_components.m` in a local working copy. |
| `olesen_export_trial_workbook.m` | Exports the trial rows and their recalled and missed targets to Excel. |

Location recall is the fraction of target locations selected at least once, regardless of order. For relative order, the analysis collapses consecutive duplicate selections and scores the order of target pairs for which both locations were selected exactly once. `estimate_pp` is expressed in percentage points. The analysis reports within-diagnosis change and the ALL-minus-MB difference in change, with Holm adjustment across the 12 tests.

Run from the repository root in MATLAB. Set `dataDir` to your study-data directory and `trialFile` to the matching trial-level TSV. The analysis uses the primary intervention-window comparison (`MB34`). The TSV includes `group`, `subject`, `visit`, `condition`, `run`, `trial`, `correct`, `target`, and `response`. The target and response columns contain JSON arrays of grid locations. Visit 1 is earlier and visit 2 is later. Reproducing the saved resampling draws requires the same sorted participant order within each diagnosis.

```matlab
addpath(pwd)
dataDir = 'path/to/study_data';
trialFile = fullfile(dataDir, 'trials.tsv');
result = olesen_wm_memory_components(trialFile);
```

The analysis returns the statistical tests in `result.tests` and the WM5 misordering counts in `result.misordering`.

### Trial workbook

Use the same TSV to create eight Excel sheets, one for each diagnosis, condition, and visit. Columns `recalled_targets` and `missed_targets` list locations in target order. `recalled_count` and `target_count` give the numerator and denominator for each trial.

```matlab
workbookFile = fullfile(dataDir, 'Olesen_trials_by_visit.xlsx');
sheetSummary = olesen_export_trial_workbook(trialFile, workbookFile);
```

Pass `false` as the third argument to export four diagnosis-by-condition sheets with both visits together. Choose a new output filename for each export. For a manual check, sum `recalled_count` and `target_count` within each participant, condition, and visit. Each visit has 18 possible target locations for WM3 and 30 for WM5.

## Recall coupling and accuracy gain (Figures 5b–c)

The [`Figure5bc/`](Figure5bc/) directory contains the MATLAB follow-up analysis and plotting code. Preserve the `+ppi_followup`, `+olesen` and `private` folder names and their hierarchy.

| Script | Purpose |
|---|---|
| [`run.m`](Figure5bc/+ppi_followup/run.m) | Runs the PPI follow-up and writes the component and regression result tables. |
| [`recall_components.m`](Figure5bc/+ppi_followup/recall_components.m) | Extracts condition-specific PPI estimates, combines runs using inverse-variance weighting and calculates paired changes for Figure 5b. |
| [`coupling_gain.m`](Figure5bc/+ppi_followup/coupling_gain.m) | Matches WM5 accuracy and covariates to the imaging observations. |
| [`gain_statistics.m`](Figure5bc/+ppi_followup/gain_statistics.m) | Estimates associations between WM5 coupling decreases and accuracy gains, with HC3 robust inference and Holm adjustment for the three primary slopes (Figure 5c). |
| [`plot_figure5.m`](Figure5bc/+ppi_followup/plot_figure5.m) | Draws Figures 5b–c from the generated aggregate result tables (Supplementary Tables 7 and 8). |

From the repository root, add the package directory to the MATLAB path. With authorized fitted PPI inputs and matching behavioral and motion covariates, run:

```matlab
addpath(fullfile(pwd, 'Figure5bc'));
dataDir = 'path/to/authorized_study_data';
fitRoot = fullfile(dataDir, 'ppi');
paired = fullfile(dataDir, 'paired_wm5_motion.tsv');
outDir = fullfile(dataDir, 'ppi_followup_results');

ppi_followup.run(fitRoot, outDir, 'PairedCovariates', paired);

components = fullfile(outDir, 'Olesen_MB34_recall_PPI_components.tsv');
slopes = fullfile(outDir, 'Olesen_MB34_WM5_coupling_gain.tsv');
fig = ppi_followup.plot_figure5(components, slopes, ...
    fullfile(outDir, 'Figure5bc.pdf'));
set(fig, 'Visible', 'on');
```

The paths above are placeholders for authorized local inputs. The follow-up requires the upstream FSL PPI fit products and their accompanying manifests; extraction of NIfTI values requires MATLAB Image Processing Toolbox. If the two result tables already exist, the plotting function can be called directly without rerunning the imaging follow-up. The archived plotting function labels these panels A and B, corresponding to Figures 5b and 5c in the manuscript.

The repository does not distribute the patient-derived input or result tables for this analysis. Consequently, the figures and complete validation tests cannot be reproduced from the repository alone. All restricted inputs and generated outputs should remain outside the repository.
