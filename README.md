# Olesen working-memory fMRI

MATLAB analysis and figure-generation code for the manuscript *Divergent changes in spatial recall and functional coupling after childhood acute lymphoblastic leukemia and medulloblastoma*.

The repository contains root-level figure and behavioral scripts, the `Figure5bc/` follow-up package, and the `Additional_Olesen_Code/` behavioral and imaging analysis packages. Some MATLAB implementations are translations of earlier analysis programs; see the version and source notes below.

## Figure scripts

| Script | Manuscript figure |
|---|---|
| [`plot_condition_onsets.m`](plot_condition_onsets.m) | Figure 1b. Condition onsets for an example Olesen session. |
| [`plot_position_correctness.m`](plot_position_correctness.m) | Figure 1c. Per-position correctness for an example Olesen session. |
| [`plot_response_navigation.m`](plot_response_navigation.m) | Figures 1d and 1e. Response-window button timing and navigation efficiency for an example Olesen session. |
| [`plot_figure2.m`](plot_figure2.m) | Figures 2a–d. Paired WM5 accuracy, between-group change, response initiation, and serial-position accuracy. Uses the saved `figure2_bootstrap_plan.mat` input (obtain separately if not available in your local copy). |
| [`plot_figure3.m`](plot_figure3.m) | Figures 3a–c. Paired MB accuracy and longitudinal accuracy trajectories. |
| [`Figure5bc/+ppi_followup/plot_figure5.m`](Figure5bc/+ppi_followup/plot_figure5.m) | Figures 5b–c. Condition-specific recall coupling and adjusted associations between WM5 coupling decreases and accuracy gains. |
| [`figures.figure4`](Additional_Olesen_Code/+figures/figure4.m) | Archived two-panel Figure 4 renderer; not the final three-panel artwork. |
| [`figures.brain_maps`](Additional_Olesen_Code/+figures/brain_maps.m) | General cluster-map renderer for Figures 4 and 5a; not the exact final plotting implementation. |
| [`figures.supplementary_figure1`](Additional_Olesen_Code/+figures/supplementary_figure1.m) | Supplementary Figure 1. Earlier MB comparison. |
| [`training_assigned.Olesen_plot_assigned_WM5`](Additional_Olesen_Code/+training_assigned/Olesen_plot_assigned_WM5.m) | Supplementary Figure 2. Training-assigned paired-score display. |

## Study data and access restrictions

Reproducing the study results requires authorized access to the study data described in the manuscript’s Data Availability statement. Participant-level behavioral and clinical records, MRI images, patient-derived numerical input and output tables (including aggregate result tables), seed masks, participant rosters, trial logs, allocation workbooks, saved resampling matrices, and private provenance files are not intended for distribution in this repository. Keep them, along with all generated outputs, in an authorized study-data directory outside the repository. The two contrast-definition JSON files in `Additional_Olesen_Code/` contain methodological design information only. Some archived scripts contain study-specific methodological checks, cluster-selection constants or validation references; these must be reviewed for institutional release authorization. No confidential inputs are provided by this README.

## Additional analysis packages and software

| Package | Purpose |
|---|---|
| `Additional_Olesen_Code/+behavior_scoring/` | Parse task logs; score exact recall, response initiation, and serial position; calculate Figure 2 summaries. |
| `Additional_Olesen_Code/+behavior_models/` | Paired binomial random-intercept models, three-way likelihood-ratio tests, Holm families, covariate sensitivity models, longitudinal MB timepoint models, paired intervals, and Supplementary Table 2. |
| `Additional_Olesen_Code/+training_assigned/` | Training assignment reconciliation, unadjusted assignment-restricted comparisons, within-SJMB12 training versus waitlist analysis, and Supplementary Figure 2 rendering. |
| `Additional_Olesen_Code/+activation_preprocessing/` | Slice-timing correction, derivative-free first-level task modeling, motion terms and visit-level fixed effects. |
| `Additional_Olesen_Code/+activation_groups/` | Longitudinal whole-brain activation, FLAME1, signed cluster inference, across-map correction, learning-phase adjusted TFCE, Tables 1 and S3–S5. |
| `Additional_Olesen_Code/+ppi/` | Seed reconstruction, PPI design and FSL fits, run combination, longitudinal group comparison and Table 2 / Supplementary Table 6. |
| `Additional_Olesen_Code/+figures/` | Archived two-learning-panel Figure 4 renderer with external selection, supplementary Figure 1, Supplementary Table 1, and new general cluster-map rendering helper. |
| `Additional_Olesen_Code/+olesen/` | Shared I/O and integrity utilities. |

The `+` package names and `private/` directories are required for MATLAB function resolution. MATLAB R2023b is suitable for the intended workflow. The behavioral maximum-likelihood fitting uses Optimization Toolbox; parallel bootstrap execution optionally uses Parallel Computing Toolbox. The imaging pipelines require the appropriate FSL installation, native binaries, anatomical template and authorized inputs. Some imaging routines require a Java-enabled MATLAB session and DICOM support. No FSL executables or MRI files are distributed here.

## Setup for the additional analysis packages

From the repository root in a fresh MATLAB session:

```matlab
addpath(fullfile(pwd,'Additional_Olesen_Code'));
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
    'MB34',fullfile(P,'bootstrap_plan.mat'));

behavior_models.paired_intervals(fullfile(P,'mb_visits.tsv'), ...
    fullfile(P,'mb_pairs.tsv'),fullfile(W,'intervals'), ...
    fullfile(P,'bootstrap_plan.mat'));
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

The paired comparison identifiers are MB34 and MB12. Visit 1 precedes visit 2; condition is Control, WM3 or WM5. The original draw plans must be supplied separately for exact numerical reproduction. The paired interval and longitudinal functions also accept an explicit empty string in the draw-plan argument to generate new deterministic draws, which need not reproduce the archived bootstrap results exactly. The archived scoring and likelihood synthetic validation functions remain available; these do not need real patient data.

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
% After preflight, repeat the call with false to perform native fitting.
```

The original upstream PPI results can be consumed by the `Figure5bc/` follow-up package. The two folders contain shared `+olesen` utilities. Use separate MATLAB sessions for the two packages, or verify that the utility versions are identical before placing both package roots on the path. Start a new MATLAB session or clear cached functions when changing private PPI provenance inputs.

## Brain maps and remaining figure scripts

`figures.figure4` is the archived two-learning-panel renderer, adapted to require external selected-cluster parameters rather than embedding the original result geometry. Its arguments are `template, archive, out, cases, titles`, with two rows of `[COPE cluster_id extent peak_x peak_y peak_z]` in `cases` and two corresponding title strings in a cell array. It is not the final three-panel renderer.

`figures.brain_maps` is a newly written general MNI cluster overlay renderer for use with Figures 4 and 5a. It accepts an authorized selection TSV with `zmap, indexmap, cluster_id, peak_x_mm, peak_y_mm, peak_z_mm, title, sign`. `sign` is +1 or -1 to convert the supplied signed statistic map to positive cluster values. For a map already sign-reversed, use +1. The renderer requires the actual signed Z maps and index masks, produces orthogonal slices, and does not include study-specific selected coordinates or results. It is not the exact final artwork code and its output should be checked against the manuscript before use. Its color scales are per cluster, not necessarily those of the final published display.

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

The paths above are placeholders for authorized local inputs. The follow-up requires the upstream FSL PPI fit products and their accompanying manifests; extraction of NIfTI values requires MATLAB Image Processing Toolbox. If the two result tables already exist, the plotting function can be called directly without rerunning the imaging follow-up. The archived plotting function labels these panels A and B, corresponding to Figures 5b and 5c in the manuscript.

The patient-derived input and result tables are not distributed. Consequently, the figures and complete validation tests cannot be reproduced from the repository alone. The archived follow-up code contains cluster-selection constants and validation references, including hashes and expected reference results in `selftest.m`. These are not participant-level datasets, but must be reviewed for institutional release authorization. Keep all restricted inputs and generated outputs outside the repository.

## Version and coverage notes

The source companion predates parts of the December manuscript. The final trial-level run/trial-position sensitivity analysis, adjusted training-assigned standardized accuracy and delta-method interval, three-group imaging sensitivity analyses, and exact final Figure 4c / Figure 5a plotting code were not recovered. They are not claimed to be covered here. The existing paired-model code is not a substitute for those later analyses. Add their original scripts once available.

Study-output validation scripts with embedded reference results were deliberately excluded from `Additional_Olesen_Code/`. This extraction was checked against archived source checksums; modifications are documented below. No full MATLAB or FSL execution against the protected study data was performed for this package. Complete reproducibility requires the original authorized inputs, native software, resampling plans and remaining final-analysis sources.

## Source and release changes

Source: archived `Olesen_MATLAB_Author_Companion.html` (November 29, 2026). The two design-only contrast JSON files are from `Olesen_Author_Code_Companion.html`. The unchanged MATLAB source files were extracted without changing their archived bytes; the original hashes were verified at extraction. The modified scripts below (paths relative to `Additional_Olesen_Code/`) are public-release adaptations, not claimed to be byte-identical historical scripts.

| File | Change |
|---|---|
| `+behavior_models/paired_intervals.m` | Require an explicit authorized bootstrap-plan path, or explicit empty string for fresh draws. |
| `+behavior_models/longitudinal_mb.m` | Require explicit draw-plan path or explicit empty string for fresh draws when the original fixed plan would otherwise be selected. |
| `+behavior_scoring/summarize_fig2.m` | Require an explicit authorized bootstrap-plan path. |
| `+training_assigned/compare_waitlist.m` | Require explicit authorized inputs; remove default distributed transition-table path. |
| `+figures/figure4.m` | Require private case parameters and titles; preserve archived two-panel plotting logic. |
| `+ppi/private/ppi_config.m` | Read original private provenance via `OLESEN_PPI_PROVENANCE`. |
| `+ppi/run_corrected_ppi.m` | Include external provenance file checksum in local job signature. |
| `+ppi/report_tables.m` | Read manuscript cluster-label mapping via `OLESEN_PPI_TARGET_LABELS`, otherwise use atlas cortical labels. |
| `+figures/brain_maps.m` | New generic renderer, not exact historical artwork. |

Excluded study-result validation files: `+behavior_models/validate_study_outputs.m`, `+training_assigned/selftest.m`, `+training_assigned/waitlist_selftest.m`, `+ppi/selftest.m`. No private study-data artifacts are included. The code retains methodological constants and cohort-size checks needed for the reported design.

This is an archive-based MATLAB implementation. The newer analyses listed in the version and coverage notes above remain to be recovered from their actual source. Static inspection and hash verification are not a full MATLAB/FSL execution audit.
