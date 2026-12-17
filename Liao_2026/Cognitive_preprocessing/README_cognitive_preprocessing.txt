Cognitive task preprocessing code: SST, WCST, ENB, RecMEm
Reconstructed 2026-12-01

1. Package contents

run_all_preprocessing.py: runs all four tasks in one pass. If any task fails input validation, no task results are written.
SST_preprocessing.py / WCST_preprocessing.py / ENB_preprocessing.py / RecMEm_preprocessing.py: run one task each.
behavior_core.py: all actual computation, shared by the four entry points so that conventions cannot diverge.
read_WCST_summary.py: reads the uploaded WCST error-rate summary; it does not pretend to recompute trial-level results.
config_your_data.json: template for real data; its column names are examples that still need verification.
examples/config_demo.json, examples/*_synthetic.csv: fully synthetic demo inputs with no real participant data.
validation: validation records for the actual WCST summary and synthetic computation checks.
WCST_uploaded_summary: long table and audit records derived from the real uploaded attachment.

2. Installation and quick trial run

Python 3.10 or newer is required. Enter the extracted cognitive_four_tasks directory in a terminal.

    python -m pip install -r requirements.txt
    python run_all_preprocessing.py --config examples/config_demo.json --output results_demo

The output directory must not already exist. Use a different directory name on later runs. Input files are not modified.

3. Using your own trial-level files

First inspect the exact column names and worksheet name:

    python run_all_preprocessing.py --inspect "your_raw_file.xlsx"

Then edit config_your_data.json:
1. Set input to the raw file path. Relative paths start from the configuration file's directory.
2. Set sheet to the exact worksheet name. Do not include duplicate trial sheets or summary columns arranged to the right.
3. On the right side of columns, enter source field names; on the left side, enter the unified variable names used by the code.
   subject = participant ID; session = assessment session; acc = trial-level 0/1 correctness; rt = trial-level reaction time.
   ENB also needs block (e.g., 0-back/2-back) and stim (stimulus type); RecMEm needs stim; SST needs trial_type.
4. Set rt_unit explicitly to ms or s. All outputs are in milliseconds; timestamps are not accepted as RT.
5. row_filters can select formal trials or the recognition phase, e.g., {"Phase": ["recognition"]}.
   Fill this according to the real task definition; the code does not guess practice, study phases, or technically invalid trials.
6. Go/Stop, 2-back, negative-face, and neutral-face labels in values must match the source table exactly.
7. min_rt_ms and max_rt_ms default to null, meaning only finite RT > 0 is required. No 200 or 3000 ms bounds are added.

    python run_all_preprocessing.py --config config_your_data.json --output results_four_tasks

A single task can also be run:

    python WCST_preprocessing.py --config config_your_data.json --output results_wcst_trials
    python SST_preprocessing.py --config config_your_data.json --output results_sst_trials

Missing ACC, missing IDs, non-0/1 ratings, and unmapped SST trial types raise explicit errors; they are not silently dropped to inflate accuracy.
The optional allow_trailing_summary_rows only permits removal of trailing rows whose identity, condition, and rating are all blank; it defaults to false.
If an omitted response is explicitly coded ACC=0 by the task, it remains in the accuracy denominator; blank ACC is not recoded to 0 without a scoring rule.

4. Computation steps

Each output view selects its own trials, then groups by subject x session x that view's conditions.

Accuracy = number of correct trials / all included trials in the group.
Error rate = number of incorrect trials / all included trials in the group = 1 - accuracy.
Accuracy is computed first; later RT cleaning never reduces its denominator.

All responded-trial RT (rt_all): all finite RT > 0 trials in the group, including correct and incorrect responses.
Correct responded-trial RT (rt_correct): trials with ACC=1 and finite RT > 0 in the group.

Both RT pools are processed separately:
  1. Apply eligibility filters; record exclusions for missing, non-numeric, infinite, zero, negative, and optional absolute-bound values.
  2. Compute mean M and sample SD on the remaining RTs, with ddof=1.
  3. Apply one pass that excludes RT < M-3SD or RT > M+3SD; values exactly at the bounds are retained and the pass is not iterated.
  4. Compute mean, median, and sample SD on the retained RTs.

M, SD, and bounds are computed separately for the two RT pools; rt_correct is not treated as a cleaned subset of rt_all.
n_candidate_trials counts candidates before RT values are screened; n_before_3sd counts values after finite-positive and optional-bound checks.
When no RT is available, the mean is missing rather than zero; a single RT is retained; SD=0 retains all eligible RTs.
Each condition view recomputes its own bounds, so a simple average of condition-level cleaned means cannot replace the overall view result.
The two RT pools are provided to help check historical conventions; neither is presented as a confirmed historical primary analysis.

5. Task-specific outputs

SST:
  SST_go.csv: Go accuracy, all responded Go RT, correct Go RT.
  SST_stop.csv: stop-success rate, stop-failure rate, and RT for failed-stop trials with recorded responses.
  Successful-stop RT=0 remains in the numerator and denominator of stop-success rate but does not enter Go RT.
  Only explicit ACC/feedback ratings define stop success; RT=0 alone is not used to infer success.
  If a Stop trial with ACC=1 has a positive RT, n_success_with_recorded_positive_rt is reported separately for checking.
  Failed-stop RT is not SSRT. This package does not subtract an unverified 250 ms from Go mean, nor treat successful-stop zeros as SSRT.
  SSRT requires separate confirmation of stop-signal delay and estimation method; this package delivers observable RT and accuracy/success rates only.

WCST:
  WCST_overall.csv: trial-level overall accuracy, error rate, and both RT pools.
  If the source table contains genuine trial-level 0/1 error-category flags, map perseverative_error and nonperseverative_error and set wcst_error_columns_are_trial_flags=true.
  The code checks that the two categories do not overlap and do not occur on correct trials, uses all valid trials in the group as the denominator, and reports unclassified errors.
  The experimental program's classification definitions must be verified first; cumulative counts, PercentCorrect, and Score cannot replace trial-level 0/1 fields.
  The uploaded summary uses two source-language error-category labels; the reader renames them to English labels without inventing a standard classification.

ENB:
  overall_pooled_blocks: all provided loads and stimuli pooled; the name states that loads are pooled.
  by_block: 0-back, 2-back, and other loads computed separately.
  by_block_stim: load x stimulus category computed separately.
  2back_overall: 2-back with stimulus types pooled.
  negface_by_block: negative faces only, by load.
  When a label has no matching trials, run_info records no_matching_trials and the terminal prints a warning; empty results are not fabricated.

RecMEm:
  overall: included recognition trials pooled.
  by_stim: each stimulus type computed separately.
  negative_face, neutral_face: corresponding conditions extracted separately.
  If the source table mixes study-phase trials, row_filters must select the recognition phase.
  Hit rate, false-alarm rate, and d-prime are not derived without definitions of old/new stimuli and response meanings.

6. Using the uploaded WCST summary table

    python read_WCST_summary.py --input "WCST_error_rates_bySubject_bySession.xlsx" --output results_wcst_summary

By default, the script only reads the two error rates and converts them to a long table; it produces no RT, accuracy, or fixed trial count.
The script expects five columns in the verified order: Subject, Session 1 conservative rate, Session 1 nonconservative rate, Session 2 conservative rate, Session 2 nonconservative rate.
Source headers are renamed by position; the original headers are stored in summary_audit.json.
Use --derive-accuracy only after confirming that the two error categories are mutually exclusive and exhaustive and share all valid trials as the denominator; it computes 1 minus the sum of the two error rates. The option is off by default.

7. Tracing each result

Each task directory contains trial_audit.csv, excluded_rows.csv, and run_info.json.
Audit tables retain source_row, original RT, RT in milliseconds, ACC, view, inclusion status, stepwise exclusion reasons, and 3SD bounds.
A trial can appear in multiple views, so use view + source_row for checking; do not count across views as independent observations.
run_info records the input SHA256, field mapping, filters, RT parameters, and grouping variables for each view.
Outputs retain original Session values; the code does not recode the two assessments or pre/post labels by itself.
By default, all eligible participants in the input are processed; no participant list from another project is introduced, and the four tasks are not forced to share a sample.

Reproducing historical results would require the corresponding original trial-level tables; trial-level RT distributions cannot be recovered from summary error rates alone.

SST terminology reference: Verbruggen et al. (2019), eLife 8:e46323. https://doi.org/10.7554/eLife.46323
This paper is used only to distinguish observable reaction time from SSRT, not to infer this project's historical computation parameters.
