# Olesen working-memory fMRI

MATLAB analysis and figure-generation code for the manuscript *Divergent Spatial Recall and Functional MRI Connectivity Changes after Childhood Acute Lymphoblastic Leukemia and Medulloblastoma*.

The repository contains MATLAB figure-generation and behavioral scripts, behavioral and neuroimaging analysis packages at the repository root, and the `Figure5bc/` recall-coupling follow-up package.

Figure and table references in this README follow the *Radiology* manuscript. Existing script, function, directory, input and example output filenames retain their original names for compatibility. In particular, the addition of the participant flow diagram as Figure 1 shifted the subsequent manuscript figures by one position; these legacy filenames do not indicate the current manuscript numbering.

## Figure scripts

| Script | Manuscript figure |
|---|---|
| [`plot_condition_onsets.m`](plot_condition_onsets.m) | Figure 2b (left). Condition onsets for an example Olesen session. |
| [`plot_position_correctness.m`](plot_position_correctness.m) | Figure 2b (right). Per-position correctness for an example Olesen session. |
| [`plot_response_navigation.m`](plot_response_navigation.m) | Figure 2c (left and right). Response-window button timing and navigation efficiency for an example Olesen session. |
| [`plot_figure2.m`](plot_figure2.m) | Figure 3a–d. Paired WM5 accuracy, between-group change, response initiation, and serial-position accuracy. Uses the saved `figure2_bootstrap_plan.mat` input (obtain separately if not available in your local copy). |
| [`plot_figure3.m`](plot_figure3.m) | Figure 4a–c. Paired MB accuracy and longitudinal accuracy trajectories. |
| [`Figure5bc/+ppi_followup/plot_figure5.m`](Figure5bc/+ppi_followup/plot_figure5.m) | Figure 6b–c. Condition-specific recall coupling and adjusted associations between WM5 coupling decreases and accuracy gains. |
| [`figures.figure4`](+figures/figure4.m) | Two-panel visualization utility for learning-phase activation clusters (related to Figure 5). |
| [`figures.brain_maps`](+figures/brain_maps.m) | Visualization of activation and PPI clusters in MNI space (related to Figures 5 and 6a). |
| [`figures.supplementary_figure1`](+figures/supplementary_figure1.m) | Supplementary Figure 1. Earlier MB comparison. |
| [`training_assigned.Olesen_plot_assigned_WM5`](+training_assigned/Olesen_plot_assigned_WM5.m) | Supplementary Figure 2. Training-assigned paired-score display. |

## Study data and access restrictions

Reproducing the study results requires authorized access to the study data described in the manuscript’s Data Availability statement. Behavioral, clinical and neuroimaging datasets, participant rosters, separate result-table files, seed masks and saved resampling plans are not provided in this repository. Store authorized inputs and generated outputs outside the repository. The included contrast-definition JSON files specify task design and contrast weights.

## Analysis packages and software

| Package | Purpose |
|---|---|
| [`+behavior_scoring/`](+behavior_scoring/) | Parse task logs; score exact recall, response initiation, and serial position; calculate Figure 3 summaries. |
| [`+behavior_models/`](+behavior_models/) | Paired binomial random-intercept models, three-way likelihood-ratio tests, Holm families, covariate sensitivity models, longitudinal MB timepoint models, paired intervals, and Supplementary Table 2. |
| [`+training_assigned/`](+training_assigned/) | Training assignment reconciliation, unadjusted assignment-restricted comparisons, within-SJMB12 training versus waitlist analysis, and Supplementary Figure 2 rendering. |
| [`+activation_preprocessing/`](+activation_preprocessing/) | Slice-timing correction, derivative-free first-level task modeling, motion terms and visit-level fixed effects. |
| [`+activation_groups/`](+activation_groups/) | Longitudinal whole-brain activation, FLAME1, signed cluster inference, across-map correction, learning-phase adjusted TFCE, Table 2 and Supplementary Tables 3–5. |
| [`+ppi/`](+ppi/) | Seed reconstruction, PPI design and FSL fits, run combination, longitudinal group comparison and Table 3 / Supplementary Table 6. |
| [`+figures/`](+figures/) | Activation and PPI cluster visualization, Supplementary Figure 1 and Supplementary Table 1. |
| [`+olesen/`](+olesen/) | Shared I/O and integrity utilities. |

The `+` package names and `private/` directories are required for MATLAB function resolution. The analysis workflow uses MATLAB R2023b and FSL 6. The imaging routines also require the Image Processing Toolbox for NIfTI operations where applicable. The behavioral maximum-likelihood fitting uses Optimization Toolbox; parallel bootstrap execution optionally uses Parallel Computing Toolbox. The imaging pipelines require the appropriate FSL installation, native binaries, anatomical template and authorized inputs. Some imaging routines require a Java-enabled MATLAB session and DICOM support. No FSL executables or MRI files are distributed here.

## Setup

From the repository root in a fresh MATLAB session:

```matlab
addpath(pwd);
P = 'path/to/authorized_inputs';
W = 'path/to/authorized_outputs';
if ~isfolder(W), mkdir(W); end
```

Paths below are placeholders; the necessary study inputs are not supplied with the repository.

## Behavioral scoring and statistical analyses

```matlab
behavior_scoring.score_runs(fullfile(P,'runs.tsv'),fullfile(W,'scored'));
counts = fullfile(W,'scored','behavior_counts.tsv');
covariates = fullfile(P,'covariates.tsv');
pairedOut = fullfile(W,'paired');
behavior_models.paired_models(counts,covariates,pairedOut);
behavior_models.table_s2(fullfile(pairedOut,'BEHAVIOR_MODELS.json'), ...
    fullfile(pairedOut,'Supplementary_Table_2.tsv'));

behavior_scoring.summarize_fig2(fullfile(W,'scored'),fullfile(W,'panels'), ...
    'MB34',fullfile(P,'figure2_bootstrap_plan.mat'));

behavior_models.paired_intervals(fullfile(P,'mb_visits.tsv'), ...
    fullfile(P,'mb_pairs.tsv'),fullfile(W,'intervals'), ...
    fullfile(P,'figure3_bootstrap_plan.mat'));
behavior_models.longitudinal_mb(fullfile(P,'mb_visits.tsv'), ...
    fullfile(W,'timepoints'),999,1,fullfile(P,'timepoint_random_draws.mat'));
behavior_models.cohort_summary(fullfile(P,'assignment_roster.tsv'), ...
    fullfile(P,'mb_pairs.tsv'),fullfile(W,'cohort'));
```

Required TSV schemas (header names):

- Run manifest: `window, subject, group, visit, run, performance, events`. Optional checksum and adjudicated trial-count columns are described in `score_runs.m`.
- Behavioral counts: `window, subject, group, visit, condition, correct, n`.
- Behavioral covariates: `window, subject, protocol, sex, age, interval_days, mean_FD, FD_change`.
- MB visits: `subject, session, condition, tp, joint_eligible, correct, n`.
- MB pair manifest: `interval, subject, earlier_session, later_session, interval_days`.
- Adjudicated training roster: `subject, group, protocol, assignment, include` (one row per primary participant).

The paired comparison identifiers are MB34 and MB12. Visit 1 precedes visit 2; condition is Control, WM3 or WM5. The original draw plans must be supplied separately for exact numerical reproduction. The legacy draw-plan filenames `figure2_bootstrap_plan.mat` and `figure3_bootstrap_plan.mat` shown above correspond to current manuscript Figures 3 and 4, respectively. These are illustrative local paths; the files must contain the respective saved indices expected by each function. The paired interval and longitudinal functions also accept an explicit empty string in the draw-plan argument to generate new deterministic draws, which need not reproduce the original bootstrap results exactly. Synthetic scoring and likelihood validation functions do not require study data.

## Training assignment

```matlab
roster = fullfile(P,'assignment_roster.tsv');
training_assigned.Olesen_assigned_WM5(counts,roster, ...
    fullfile(W,'assigned_WM5_summary.tsv'));
training_assigned.compare_waitlist(counts,roster, ...
    fullfile(W,'waitlist_summary.tsv'));
training_assigned.Olesen_plot_assigned_WM5(fullfile(P,'assigned_transitions.tsv'), ...
    fullfile(W,'Supplementary_Figure_2.pdf'));
```

The private transition table required by the supplementary plot contains `group, before_correct, after_correct, people`. The assignment reconciliation utility accepts the seven original authorized clinical/administrative sources, plus optional private output and linkage crosswalk paths; refer to the function header. Keep the roster and any linkage keys outside the repository.

## Imaging

Run in a properly configured FSL environment. Use verified task EVs, original FEAT design inputs, reviewed slice-timing information, and private fit manifests. `activation_preprocessing.run` takes an authorized visit/run JSON roster with two acquisitions per visit, a cohort name, a private data root and a separate private output root. The function documents and validates the expected nested run fields. The activation group manifest uses `group, participant, earlier_dir, later_dir`; adjusted TFCE additionally requires `age, sex, earlier_motion1, earlier_motion2, later_motion1, later_motion2`.

```matlab
activation_preprocessing.run(fullfile(P,'activation_roster.json'), ...
    'ALL',fullfile(P,'raw_and_preprocessed'),fullfile(W,'first_level'));
% Repeat for MB34 and MB12 with the verified roster.
activation_groups.run(fullfile(P,'primary_activation.tsv'), ...
    'intervention',fullfile(W,'activation_primary'),'all',false);
activation_groups.run(fullfile(P,'earlier_activation.tsv'), ...
    'first_two',fullfile(W,'activation_earlier'),'all',false);
activation_groups.tables('runs',fullfile(W,'activation_tables'), ...
    fullfile(W,'activation_primary'),fullfile(W,'activation_earlier'));
```

PPI takes a private TSV with `cohort, participant, visit, run, feat_dir`. The seed source is an authorized original seed archive or directory containing the expected seed masks. For PPI, the original source provenance JSON (including `historical_assets_sha256` and `seed_geometry`) must be supplied from outside the repository; its hash is included in the local job signature. For exact manuscript region labels in the PPI tables, supply a private target-label TSV with `comparison, seed, cope, voxels, peak_x_mm, peak_y_mm, peak_z_mm, manuscript_target`. Otherwise the report uses the atlas cortical label rather than the manuscript label. Neither provenance nor the label TSV is distributed.

```matlab
setenv('OLESEN_PPI_PROVENANCE',fullfile(P,'source_provenance.json'));
setenv('OLESEN_PPI_TARGET_LABELS',fullfile(P,'ppi_target_labels.tsv'));
setenv('FSLOUTPUTTYPE','NIFTI_GZ');
atlasDir = fullfile(getenv('FSLDIR'),'data','atlases');
ppi.run_corrected_ppi(fullfile(P,'ppi_runs.tsv'), ...
    fullfile(P,'seed_archive.zip'),atlasDir,fullfile(W,'ppi'),true);
% After preflight, run the model with the same inputs:
ppi.run_corrected_ppi(fullfile(P,'ppi_runs.tsv'), ...
    fullfile(P,'seed_archive.zip'),atlasDir,fullfile(W,'ppi'),false);
```

The original upstream PPI results can be consumed by the `Figure5bc/` follow-up package. The repository root and `Figure5bc/` contain shared `+olesen` utilities. Use separate MATLAB sessions for the main pipeline and follow-up to avoid package-path ambiguity. Start a new MATLAB session or clear cached functions when changing private PPI provenance inputs.

## Brain maps and remaining figure scripts

`figures.figure4` renders two learning-phase activation panels using externally supplied cluster parameters. This utility retains its historical name and does not generate the complete three-panel Figure 5 in the current manuscript. Its arguments are `template, archive, out, cases, titles`, with two rows of `[COPE cluster_id extent peak_x peak_y peak_z]` in `cases` and two corresponding title strings in a cell array.

`figures.brain_maps` renders MNI cluster overlays for activation and PPI results. It accepts an authorized selection TSV with `zmap, indexmap, cluster_id, peak_x_mm, peak_y_mm, peak_z_mm, title, sign`. `sign` is +1 or -1 to convert the supplied signed statistic map to positive cluster values. For a map already sign-reversed, use +1. The renderer requires the actual signed Z maps and index masks, produces orthogonal slices, and does not include study-specific selected coordinates or results. Color scales are determined separately for each cluster. The example selection and map output filenames below retain their historical numbering: `figure4_selection.tsv` and `Figure4_maps.pdf` relate to current Figure 5, while `figure5a_selection.tsv` and `Figure5a_maps.pdf` relate to current Figure 6a. These utilities generate cluster overlays rather than the final composite layouts.

```matlab
figures.brain_maps(fullfile(P,'MNI152_T1_2mm.nii.gz'), ...
    fullfile(P,'figure4_selection.tsv'),fullfile(W,'Figure4_maps.pdf'));
figures.brain_maps(fullfile(P,'MNI152_T1_2mm.nii.gz'), ...
    fullfile(P,'figure5a_selection.tsv'),fullfile(W,'Figure5a_maps.pdf'));
figures.supplementary_figure1(counts,W);
figures.table_s1(counts,covariates,fullfile(W,'Supplementary_Table_1.tsv'));
```

## Working-memory location recall and relative order

| File | Purpose |
|---|---|
| [`olesen_wm_memory_components.m`](olesen_wm_memory_components.m) | Scores location recall and relative order in WM3 and WM5, estimates earlier-to-later changes, and runs the 12 component tests. |
| `olesen_MB34_resampling.mat` | Required saved bootstrap and permutation indices for the primary comparison. Obtain the authorized input separately and keep it beside `olesen_wm_memory_components.m` in a local working copy outside the Git repository. |
| [`olesen_export_trial_workbook.m`](olesen_export_trial_workbook.m) | Exports the trial rows and their recalled and missed targets to Excel. |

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

## Recall coupling and accuracy gain (Figure 6b–c)

The [`Figure5bc/`](Figure5bc/) directory contains the MATLAB follow-up analysis and plotting code. Preserve the `+ppi_followup`, `+olesen` and `private` folder names and their hierarchy.

| Script | Purpose |
|---|---|
| [`run.m`](Figure5bc/+ppi_followup/run.m) | Runs the PPI follow-up and writes the component and regression result tables. |
| [`recall_components.m`](Figure5bc/+ppi_followup/recall_components.m) | Extracts condition-specific PPI estimates, combines runs using inverse-variance weighting and calculates paired changes for Figure 6b. |
| [`coupling_gain.m`](Figure5bc/+ppi_followup/coupling_gain.m) | Matches WM5 accuracy and covariates to the imaging observations. |
| [`gain_statistics.m`](Figure5bc/+ppi_followup/gain_statistics.m) | Estimates associations between WM5 coupling decreases and accuracy gains, with HC3 robust inference and Holm adjustment for the three primary slopes (Figure 6c). |
| [`plot_figure5.m`](Figure5bc/+ppi_followup/plot_figure5.m) | Draws Figure 6b–c from the generated aggregate result tables (Supplementary Tables 7 and 8). |

In a fresh MATLAB session, start from the repository root and add the follow-up package directory to the MATLAB path. With authorized fitted PPI inputs and matching behavioral and motion covariates, run:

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

The paths above are placeholders for authorized local inputs. The follow-up requires the upstream FSL PPI fit products and their accompanying manifests (`group_products.tsv`, `PPI_CLUSTERS.tsv` and `private_visit_models.tsv`). The paired covariate table contains `participant`, `group`, `baseline_age`, `sex`, `wm5_trials_v1`, `wm5_correct_v1`, `mean_fd_v1`, `wm5_trials_v2`, `wm5_correct_v2` and `mean_fd_v2`. Extraction of NIfTI values requires MATLAB Image Processing Toolbox. If the two result tables already exist, the plotting function can be called directly without rerunning the imaging follow-up. The plotting function labels its two output panels A and B; these correspond to manuscript Figures 6b and 6c.

The input and result tables are not distributed. The figures and data-dependent validation tests require authorized local inputs. The full `ppi_followup.selftest` additionally requires reference tables that are not included.

## Code coverage

The repository provides the analysis and visualization workflows described above. The participant flow diagram (Figure 1) is not generated by the scripts documented here. The current release does not include the run and trial-position sensitivity analysis, covariate-adjusted training-assignment analysis, or three-group imaging sensitivity analysis. The brain-map utilities generate cluster overlays rather than the final composite figure layouts. Numerical reproduction requires authorized access to the study data, reference configurations, and specified software.
