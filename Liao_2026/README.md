# Analysis code for the MF-TMS TRD study

## Short Zenodo description

This repository contains the data-preprocessing and statistical-analysis code used for the study *Personalized big-data connectivity-guided accelerated iTBS (MF-TMS) for treatment-resistant depression: preliminary efficacy and DMN correlates*. The code covers longitudinal linear mixed-effects models for clinical outcomes, exploratory anxiety-comorbidity subgroup analyses, daily HAMD-6 and PANAS models, pre–post analyses of all self-report scales, cognitive-task preprocessing and paired statistical tests, DMN functional-connectivity linear mixed-effects models with and without global signal regression, and partial correlations between NBS-selected DMN connectivity changes and HAMD-17 improvement. The files below are ordered according to the analyses as they appear in the manuscript.

---

## README

All paths are relative to this `Codes/` directory unless stated otherwise. The scripts contain absolute Windows paths from the original analysis environment; update the input and output paths before rerunning them on another machine. The participant-level data are not included in this repository.

### 1. Primary longitudinal clinical outcomes: linear mixed-effects models

**Script:** `ClinicalOutcomes_LMM_analysis.R`

**Purpose.**  
This script analyzes the longitudinal clinical trajectory from Baseline, TMS-End, and Follow-up 1 to Follow-up 4. It fits a linear mixed-effects model for each clinical scale with a participant-specific random intercept:

`Score ~ Time + (1 | SubjectID)`

The script covers HAMD-17 and MADRS as the principal depression outcomes, as well as HAMA, GAF, QIDS-SR16, and PHQ-9.

**Main features.**

- Restricted maximum likelihood (REML) estimation.
- Overall Time effect tested with Satterthwaite degrees of freedom.
- Cluster-robust CR2 covariance for all post-hoc LMM contrasts, clustered by `SubjectID`.
- Two contrast families: each time point versus Baseline and consecutive time points.
- Bonferroni adjustment within each contrast family and within each scale.
- Complete-case paired *t*-tests as sensitivity analyses.
- Cohen's *d* for LMM contrasts and Cohen's *d*z for paired change scores.
- True 95% confidence intervals from *t* critical values, not normal-approximation intervals.

**Outputs.**

- `Longitudinal_Analysis_AllScales_Report.txt`
- `Longitudinal_Analysis_AllScales_Results.xlsx`

The workbook contains a Methods sheet, an overall Summary sheet, combined contrast tables, and one sheet per scale.

---

### 2. Exploratory anxiety-comorbidity subgroup analysis

**Script:** `Anxiety_comorbid_HAMD_MADRS_revised.R`

**Purpose.**  
This script tests whether comorbid anxiety moderated HAMD-17 and MADRS change trajectories. Participants were grouped as No comorbid anxiety (`n = 12`) or Yes comorbid anxiety (`n = 18`). HAMD-17 and MADRS were treated as two independent result families, and the analysis is explicitly exploratory.

**Model.**

`Score ~ Time * Comorbid + (1 | SubjectID)`

Sum-to-zero contrasts are used for both `Time` and `Comorbid`. Therefore:

- the Time main effect is the time effect averaged across the two comorbidity groups;
- the Comorbid main effect is the group difference averaged across all time points;
- the Time × Comorbid term tests whether the change trajectories differ between groups.

**Main features.**

- CR2 cluster-robust Wald HTZ *F* tests for all omnibus terms.
- Estimated marginal means computed from the CR2 covariance matrix.
- Timepoint-specific group contrasts reported as Yes − No with 95% confidence intervals.
- Bonferroni adjustment across the six timepoint contrasts within each scale only.
- No cross-scale multiplicity adjustment.
- Model diagnostics, descriptive statistics, and trajectory plots.

**Outputs.**

- `Comorbid_comparison_results_exploratory_sumcontrasts.xlsx`
- `HAMD17_Comorbid_trajectory_exploratory.png`
- `MADRS_Comorbid_trajectory_exploratory.png`
- `HAMD17_MADRS_comorbid_trajectories_combined.png`

The combined figure contains panel (A) HAMD-17 and panel (B) MADRS.

---

### 3. Daily HAMD-6 and PANAS linear mixed-effects models

**Script:** `ClinicalOutcomes_LMM_analysis.R`  
**Relevant sheets:** `HAMD6`, `PANAS_Neg`, `PANAS_Pos`

**Purpose.**  
The same longitudinal LMM script also analyzes daily symptoms during the five-day treatment period. HAMD-6, PANAS Negative Affect, and PANAS Positive Affect use the daily time structure `Day0`–`Day5` rather than the standard clinical visit structure.

**Main features.**

- Same `Score ~ Time + (1 | SubjectID)` model and CR2 contrast framework as the primary clinical analyses.
- Day 0 is the reference time point for daily contrasts.
- Bonferroni adjustment is applied within each scale's contrast family.
- The output distinguishes clinically rated daily depressive symptoms (HAMD-6) from self-reported daily mood (PANAS).

**Outputs.**  
The daily HAMD-6 and PANAS results are included in the same report and workbook described in Section 1, in the worksheets `HAMD6_LMM`, `PANASneg_LMM`, and `PANASpos_LMM`.

---

### 4. Pre–post analyses of all self-report scales

**Script:** `Phase3_allscales_prepost_analysis_code.R`

**Purpose.**  
This script analyzes pre-treatment versus post-treatment change across the full questionnaire battery. It uses `Phase3_allscales_prepost_data.xlsx`, in which each sheet contains one scale or subscale with `Pre` and `Post` columns.

**Main features.**

- Complete-case pre–post pairs are analyzed per sheet.
- Change is defined as `Post − Pre`.
- Shapiro–Wilk normality test is applied to the change scores.
- Normally distributed change scores are analyzed with paired *t*-tests and a *t*-based 95% CI for the mean change.
- Non-normal change scores are analyzed with Wilcoxon signed-rank tests and a Hodges–Lehmann 95% interval.
- Effect sizes are Cohen's *d*z for paired *t*-tests and *r* for Wilcoxon tests.
- Wilcoxon *Z* values are derived from the two-sided *p* value and signed according to the direction of change.
- Benjamini–Hochberg FDR correction is applied within predefined scale families.
- A global Bonferroni correction is applied across all scales.

**Output.**

- `Phase3_allscales_stats_report.xlsx`

The workbook contains an `All_Scales` sheet and an `Info` sheet documenting the CI, effect-size, and multiplicity conventions.

---

### 5. Cognitive tasks

This part of the repository has two layers: Python code for trial-level preprocessing and R code for the pre–post statistical analysis of the derived cognitive indices.

#### 5.1 Trial-level preprocessing package

**Directory:** `cognitive_four_tasks/`

**Files.**

- `behavior_core.py`: shared preprocessing and computation functions.
- `SST_preprocessing.py`, `WCST_preprocessing.py`, `ENB_preprocessing.py`, `RecMEm_preprocessing.py`: single-task entry points.
- `run_all_preprocessing.py`: runs all four tasks in one call.
- `read_WCST_summary.py`: reads the already-uploaded WCST error-rate summary table; it does not treat this summary as trial-level data.
- `config_your_data.json`: template for subject/session, accuracy, reaction time, condition labels, and row filters.
- `requirements.txt`: Python dependencies.
- `README_cognitive_preprocessing.txt`: detailed usage instructions.
- `Source_and_verification_scope.json`: provenance and verification scope.
- `examples/`: synthetic demonstration inputs and example configuration.
- `validation/`: validation records.

**Purpose.**  
The package computes trial-level accuracy, error rates, and reaction-time summaries from raw trial tables. Accuracy is computed before reaction-time cleaning. Reaction time is reported separately for all responded trials and correct responded trials, with one sample-SD-based 3 SD cleaning pass within each output view.

**Outputs.**  
Each task output directory contains task-specific CSV tables, `trial_audit.csv`, `excluded_rows.csv`, and `run_info.json`. The WCST summary reader produces `WCST_error_rates_long.csv`, `subjects.csv`, and `summary_audit.json`.

**Note.**  
The example configuration and synthetic files are demonstrations only. Real raw trial tables and verified field mappings are required to reproduce study results.

#### 5.2 Statistical analysis of cognitive indices

**Directory:** `CognitiveTasks/`

**Scripts.**

- `TMS_SST_5indices_final.R`: five stop-signal task indices.
- `TMS_ENB_final_analysis.R`: emotional n-back indices.
- `TMS_WCST_Final_analysis.R`: Wisconsin Card Sorting Test indices.
- `TMS_RecMem_final_analysis.R`: recognition memory indices.

**Purpose.**  
Each script reads a pre–post summary workbook for one task, performs paired pre/post comparisons, applies FDR correction within that task's indicator family, and generates a manuscript-ready table and violin plot.

**Main features.**

- Paired *t*-test or Wilcoxon signed-rank test selected by Shapiro–Wilk normality of change scores.
- 95% CI based on the mean change for normal outcomes and the Hodges–Lehmann interval for non-normal outcomes.
- Cohen's *d*z for paired *t*-test rows and *r* for Wilcoxon rows.
- BH-FDR adjustment across all indicators within each task.
- Three-line summary tables with baseline, post-treatment, change, 95% CI, FDR-adjusted *p*, and effect size.

**Outputs.**

- `SST_three_line_table_FDR.docx`, `SST_violinplots.png`
- `ENB_three_line_table_FDR.docx`, `ENB_violinplots.png`
- `WCST_three_line_table_FDR.docx`, `WCST_violinplots.png`
- `RecMem_three_line_table_FDR.docx`, `RecMem_violinplots.png`

---

### 6. DMN average/subsystem functional connectivity: GSR pipeline

**Script:** `DMN_average_subsystem_LMM_effectsize.m`

**Purpose.**  
This MATLAB script tests pre–post changes in functional connectivity within the whole DMN and among DMN subsystems using the global-signal-regressed (GSR) preprocessing pipeline.

**Connectivity metrics.**  
`WholeDMN`, `Core`, `DMPFC`, `MTL`, `Core-DMPFC`, `Core-MTL`, and `DMPFC-MTL`.

**Model.**

`FC ~ Time + FD + (1 | Subject)`

Head motion is entered as a time-varying covariate: `preFD` for Pre rows and `postFD` for Post rows. The subject-specific random intercept accounts for repeated measurements.

**Multiplicity.**  
Whole DMN is treated as a single prespecified outcome, so its FDR-adjusted *p* value equals the raw *p* value. The six subsystem metrics are corrected as one Benjamini–Hochberg FDR family.

**Effect estimates and CIs.**  
The Time coefficient, its standard error, degrees of freedom, 95% CI, *t* statistic, and *p* value are all taken from the same FD-adjusted LMM coefficient row. The reported adjusted *d*z is the FD-adjusted Time coefficient divided by the SD of the observed pre–post change scores; its 95% CI is the LMM coefficient CI divided by the same SD. Therefore, the effect size, CI, and *p* value share the same FD-adjusted LMM basis. A standardized LMM beta and its CI are also derived from the same coefficient and CI. No raw paired-difference *d*z CI is reported.

**Output.**

- `DMN_FC_Table2_LMM_with_effect_size.csv`

---

### 7. DMN average/subsystem functional connectivity: no-GSR pipeline

**Script:** `NoGSR_DMN_average_subsystem_LMM_effectsize_revised.m`

**Purpose.**  
This script repeats the DMN LMM analysis using the no-global-signal-regression (no-GSR) preprocessing pipeline. It is a sensitivity analysis for the robustness of the DMN findings to global signal modeling.

**Model and multiplicity.**  
The model, time-varying FD covariate, DMN metrics, and FDR scheme are the same as in Section 6.

**Effect estimates and CIs.**  
The same LMM-based effect-size convention as in Section 6 is used.

**Output.**

- `NoGSR_DMN_FC_Table2_LMM_with_effect_size_unified.csv`

---

### 8. Partial correlations between DMN FC change and HAMD-17 improvement at Week 4

**Script:** `Corr_HAMDratio_W4/Corr_NBSCorrected_partialcorr_W4.R`

**Purpose.**  
This script quantifies the relationship between DMN functional-connectivity change and clinical improvement for two peak edges previously selected by the network-based statistic (NBS) analysis.

**Inputs.**  
`FCchange_HAMDratio_data_W4.xlsx`, with separate `Neg` and `Pos` sheets:

- Negative edge: `PHC_2_L (DMN-MTL) – IPL_2_R (DMN-Core)`
- Positive edge: `Temp_1_L (DMN-DMPFC) – pCunPCC_3_R (DMN-Core)`

**Analysis.**

- FC change is Post minus Baseline Fisher-*z* connectivity.
- HAMD-17 improvement ratio is `(Baseline − Week 4) / Baseline × 100`.
- Pearson partial correlations are computed by residualizing both variables with respect to Sex, Age, Education, and baseline resting motor threshold (RMT).
- Degrees of freedom are `n − 2 − 4`.
- Zero-order Pearson and Spearman correlations and Shapiro–Wilk normality tests are reported for comparison.

**Outputs.**

- `partial_corr_results_W4.csv`
- `Partial_corr_Negative_residualplot_W4.png` / `.pdf`
- `Partial_corr_Positive_residualplot_W4.png` / `.pdf`

**Note.**  
Edge selection, the edge-forming threshold, permutations, and component-level FWER correction are performed upstream in the NBS analysis. This script does not redo the NBS search; it only analyzes and plots the two already-selected peak edges.

---

## Software requirements

- **R** (4.x recommended): `readxl`, `dplyr`, `tidyr`, `openxlsx`, `lme4`, `lmerTest`, `emmeans`, `clubSandwich`, `effsize`, `knitr`, `flextable`, `officer`, `ggplot2`, `patchwork`.
- **Python** (3.10 or newer): `numpy`, `pandas`, `openpyxl`.
- **MATLAB** with Statistics and Machine Learning Toolbox for `fitlme`.

## Reporting conventions used across the repository

- All intervals described as 95% CI are computed with 95% coverage.
- R-based LMM contrast CIs use CR2 standard errors with Satterthwaite degrees of freedom; MATLAB DMN LMM CIs use the 95% CI reported in the `fitlme` coefficient table.
- Paired *t*-test CIs are *t*-based intervals for the mean change.
- Wilcoxon intervals are Hodges–Lehmann intervals.
- Paired effect sizes are labeled Cohen's *d*z when derived from change scores.
- Multiplicity adjustments are applied within the relevant scale or indicator family; unless stated otherwise, no cross-scale adjustment is applied.
- In the MATLAB DMN scripts, adjusted *d*z is the FD-adjusted LMM Time coefficient divided by the SD of observed change scores, and its CI is the same LMM coefficient CI rescaled by that SD; raw paired-difference *d*z intervals are not reported.
