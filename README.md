# KI-SSDM: code, results and reproducibility package

**Knowledge-informed competing-risk state-space model for remaining useful life prediction of ball-screw fleets under fatigue and wear**

Harikrishna S. Thota<sup>1</sup>, P. S. Saikrishna<sup>2</sup>, Nagahanumaiah<sup>1</sup>

<sup>1</sup> Central Manufacturing Technology Institute (CMTI), Bengaluru, India
<sup>2</sup> Department of Electrical Engineering, Indian Institute of Technology Tirupati, India

This repository holds everything needed to check the results of the article above: the evaluated MATLAB code, the analysis plan that was fixed before the confirmatory runs, every test forecast, all result tables, and the programs that recompute the hypotheses and rebuild the figures and tables. **All data are simulated.** The repository contains no bench telemetry.

> **Archived copy.** Zenodo, DOI [10.5281/zenodo.24934125](https://doi.org/10.5281/zenodo.24934125) (all versions; version 1.0: [10.5281/zenodo.24934126](https://doi.org/10.5281/zenodo.24934126)). Please cite the archived copy.

> **Status.** Confirmatory studies and post-hoc analyses (D1, D2, R1–R3): complete.

## Contents

1. [What the package is](#1-what-the-package-is)
2. [The model in brief](#2-the-model-in-brief)
3. [Main results](#3-main-results)
4. [Repository layout](#4-repository-layout)
5. [Requirements](#5-requirements)
6. [Getting started](#6-getting-started)
7. [How to use the package](#7-how-to-use-the-package)
8. [Data dictionary](#8-data-dictionary)
9. [Names used in the code](#9-names-used-in-the-code)
10. [Integrity and provenance](#10-integrity-and-provenance)
11. [Computing cost](#11-computing-cost)
12. [Limitations](#12-limitations)
13. [How to cite](#13-how-to-cite)
14. [Funding, acknowledgements and contact](#14-funding-acknowledgements-and-contact)

---

## 1. What the package is

Ball-screw feed drives govern the accuracy and availability of machine tools. Each screw retires through wear-induced preload loss or rolling-contact fatigue, whichever comes first, and most screws are replaced before they fail, so a fleet record consists largely of right-censored lifetimes. **KI-SSDM** (knowledge-informed state-space degradation model) forecasts the remaining useful life (RUL) of every drive in a fleet from controller telemetry, learns from failed and censored units together, and sets replacement times with calibrated bounds.

The package is the complete record of the simulation studies that test the model:

| Part | What it gives you |
|---|---|
| Evaluated code | The model, the fleet simulators, seven comparators and the analysis, exactly as evaluated; the SHA-256 hash of the code is recorded in the freeze record |
| Analysis plan | The plan fixed before the confirmatory runs (PDF), its SHA-256 hash, the seed derived from it, and the deviations log |
| Forecasts | Every test forecast of both confirmatory studies: 134,064 rows (benchmark), 114,650 rows (censoring study) and 37,320 rows (catalogue sensitivity) |
| Result tables | Errors, coverage, selected models, fitted parameters and unit lives per fleet, and every table written by the planned analysis |
| Checks | An independent recomputation of the eight hypotheses from the individual forecasts, numerical checks of the formal results, and the programs for all figures and tables |
| Post-hoc analyses | The written specification (made before the runs), the code and the results of the descriptive analyses added after the confirmatory analysis |

Two confirmatory studies were run:

- **Benchmark (Study A):** 142 independent simulated fleets in eight scenarios (S1–S6 fatigue, S7–S8 fatigue with competing wear), 10,508 units. Each fleet has 24 training, 10 validation, 24 calibration and 16 test units. KI-SSDM is compared with seven methods.
- **Censoring study (Study C):** 190 training sets (19 fleets × 2 failure laws × 5 numbers of observed training failures: 24, 12, 6, 3, 0), plus a catalogue-sensitivity study with 60 training sets.

## 2. The model in brief

- **Two competing damage clocks.** An ISO 3408-5 fatigue clock (Lundberg–Palmgren load exponent, anchored to the catalogue rating) and an Archard-type wear clock. Every unit has a frailty on each clock (truncated normal). A unit retires when the first clock completes.
- **Observation through the controller.** Records of the q-axis current, the motor speed and a temperature-compensated torque residual (computed with a digital twin of the drive) observe the damage. The duty-driven part of each channel is assigned to input terms.
- **Reversible nuisance integrated out.** Thermal and lubrication effects enter as an Ornstein–Uhlenbeck process that a Kalman filter integrates out exactly, so a transient recovery is never read as healing.
- **One survival integral.** A single integral over the frailties gives the likelihood of a failed unit (its time derivative), the likelihood of a censored unit (its value) and the predictive RUL distribution (a ratio of two values). The failure cause is summed out.
- **Selection of physical structure.** One clock with the fixed exponent p = 3, one clock with p estimated, or two competing clocks, chosen for each duty protocol on held-out units by a one-standard-error rule.
- **Calibrated bounds and decisions.** Origin-stratified split-conformal calibration gives two-sided RUL bands and a one-sided lower bound that sets the replacement time. The bound stays valid when it is calibrated on right-censored units. Replacement rules are compared by their long-run cost rate (renewal–reward theorem).

## 3. Main results

Eight hypotheses were fixed in the analysis plan before the confirmatory runs, and all eight were supported. *R* is the per-fleet log ratio of the comparator's test MAE to that of KI-SSDM (mean and 95% interval); positive values favour KI-SSDM. The last column converts *R* into the error of KI-SSDM relative to the comparator. The non-inferiority margin is an error ratio of 1.05.

| Hypothesis | Scenarios (fleets) | Comparator | Claim | *R* [95% CI] | KI-SSDM error vs comparator | Status |
|---|---|---|---|---|---|---|
| A1 | S1–S6 (85) | Physics SSM | non-inferior | 0.063 [0.053, 0.073] | −6% | supported |
| A1 | S1–S6 (85) | Physics FreeExponent | non-inferior | −0.003 [−0.011, 0.004] | +0.3% | supported |
| A2 | S7 (19) | Physics FreeExponent | superior | 0.317 [0.225, 0.409] | −27% [−34%, −20%] | supported |
| A3 | S8 (38) | Physics FreeExponent | superior | 0.262 [0.211, 0.314] | −23% [−27%, −19%] | supported |
| A4 | S6 (60) | Physics SSM | superior | 0.402 [0.354, 0.450] | −33% [−36%, −30%] | supported |
| A5 | S7 + S8 (57) | Gamma RE-duty | superior | 0.213 [0.151, 0.275] | −19% [−24%, −14%] | supported |
| A6 | S6 (60) | Physics FreeExponent | non-inferior | −0.011 [−0.028, 0.006] | +1.1% | supported |
| C1 | S1 law, 3 training failures (19) | Rating only | superior | 2.136 [1.867, 2.406] | −88% [−91%, −85%] | supported |
| C2 | S1 law, no training failure (19) | Rating only | superior | 0.430 [0.208, 0.652] | −35% [−48%, −19%] | supported |

Further findings (descriptive):

- Under fatigue, the error of KI-SSDM is within 4–5% of the error attainable with the true fleet parameters (S1 and S6).
- With three instead of 24 observed training failures, the error under the S1 law rises by 5.7% (95% CI 0.3–11.4%). The validation and calibration units still run to failure, so such a fleet uses 34 complete lifetimes for selection and calibration.
- Without training failures, the error under the S7 law (138 h) exceeds that of the catalogue rating alone (106 h): failures, not telemetry, fix the damage scale.
- At a failure-cost ratio of 8, replacement at the one-sided bound costs about 80% less than replacement at failure and is the cheapest rule in S7 and S8; its saving over age replacement is established at a cost ratio of 4 but not of 8. Calibrated on censored units, the bound keeps its coverage.
- In 18 of 50 wear fleets the fitted clocks exchanged their roles. **The model forecasts when a unit fails, not by which mechanism.**

## 4. Repository layout

```
KI_SSDM_RUL/
├── README.md               this file
├── CHECKSUMS.sha256        SHA-256 hash of every file
├── .gitattributes          stores every file byte for byte, so that the hashes match on every system
├── plan/                   analysis plan, freeze record, deviations log
├── code/                   evaluated code (frozen) and the scripts that froze and ran the studies
├── outputs/
│   ├── benchmark/          Study A: every test forecast (zip) and the per-fleet tables
│   ├── censoring/          Study C and the catalogue sensitivity: forecasts (zip) and tables
│   └── analysis/           tables written by the planned analysis, including both hypothesis tables
├── figures_and_tables/     hypothesis check, formal checks, figure and table programs
│   └── cache/              small extracts of the complete run folders
└── posthoc/                post-hoc analyses: specification, code and results
    └── code/               option-gated copy of the evaluated code used by the refits
```

| File | Content |
|---|---|
| `plan/analysis_plan.pdf` | The analysis plan as frozen before the confirmatory runs. It also describes later studies (B and D) that are not part of the article |
| `plan/freeze_record.json` | Hashes of the plan and of the code, the derived seeds and the list of runs |
| `plan/DEVIATIONS.md` | Deviations log: no deviations; one note that the post-hoc analyses are not deviations |
| `code/KI_SSDM_v19.m` | The model, the fleet simulators, the comparators and the study drivers (one file, run by mode) |
| `code/v19_analysis_A.m`, `v19_analysis_C.m` | Planned analysis of Study A (hypotheses A1–A6) and Study C (C1, C2) |
| `code/v19_secondary_A.m` | Secondary outcomes of Study A: errors, coverage, selected members, maintenance cost rates |
| `code/v19_confirm_analysis.m` | Confirmatory analysis run once after all runs were finished; writes `outputs/analysis` |
| `code/v19_freeze.ps1`, `v19_confirm.ps1` | Freeze of the study (hashes, seeds, run list) and the launcher of the confirmatory runs (Windows PowerShell) |
| `figures_and_tables/verify_hypotheses.m` | Independent recomputation of the eight hypotheses from the forecast tables |
| `figures_and_tables/check_theory.m` | Numerical checks of the formal results and of the simulator equations |
| `figures_and_tables/check_attribution.m` | Whether the fitted clocks name the simulated failure mechanism |
| `figures_and_tables/make_results_figures.m`, `make_method_figures.m`, `make_results_tables.m` | Figures and tables of the article |
| `figures_and_tables/results_data.m`, `results_paths.m`, `evaluated_code.m`, `unpack_forecasts.m` | Shared helpers: frozen results, folders, access to the evaluated code, unzipping of the forecasts |
| `posthoc/POSTHOC_PLAN.md` | Specification of the post-hoc analyses, written before they were run |
| `posthoc/ph1_paired_failures.m` (+ `.csv`) | D1: paired comparison of the error with f and with 24 observed training failures |
| `posthoc/ph3_decision_extras.m` (+ `ph3_*.csv`, `.mat`, log) | D2: decision layer: rank existence, paired cost differences, restricted level grid, calibration on censored units |
| `posthoc/ph_worker.m`, `ph4_refits_summary.m` (+ `ph4_*.csv`, `refits/`) | R1–R3: farm worker of the refits, their result tables, and their summary against the frozen results |
| `posthoc/code/KI_SSDM_posthoc.m` | Option-gated copy of the evaluated code; with all options at their defaults it reproduces the confirmatory computations |

## 5. Requirements

| Item | Needed for |
|---|---|
| MATLAB R2025b | Everything (developed and run with this release; earlier releases are not tested) |
| Statistics and Machine Learning Toolbox | Everything |
| Deep Learning Toolbox | Only the LSTM comparator when the studies are rerun |
| Parallel Computing Toolbox (optional) | Parallel reruns |
| Windows PowerShell 5.1 | Only the freeze and launch scripts in `code/` |

No GPU is needed. The checks, figures and tables run in a few minutes on a laptop. The complete reruns are expensive (Section 11).

## 6. Getting started

**Download.** Clone the repository or use *Code → Download ZIP* on GitHub:

```bash
git clone https://github.com/HST-20/KI_SSDM_RUL.git
cd KI_SSDM_RUL
```

**Verify the files.** Every file is listed with its SHA-256 hash in `CHECKSUMS.sha256`.

```bash
sha256sum -c CHECKSUMS.sha256              # Linux
shasum -a 256 -c CHECKSUMS.sha256          # macOS
```

```powershell
# Windows PowerShell: prints nothing if every file matches
Get-Content CHECKSUMS.sha256 | ForEach-Object {
    $h, $f = $_ -split '  ', 2
    if ((Get-FileHash $f -Algorithm SHA256).Hash -ne $h) { "MISMATCH $f" }
}
```

**Quick check (about one minute).** In MATLAB, from the repository folder:

```matlab
cd figures_and_tables
verify_hypotheses
```

The program prints the eight hypothesis decisions recomputed from the individual forecasts and compares them with the confirmatory analysis.

## 7. How to use the package

### 7.1 Recompute the eight hypotheses

```matlab
cd figures_and_tables
ok = verify_hypotheses      % true if every hypothesis agrees with the confirmatory analysis
```

`verify_hypotheses` does not use the analysis code of the study. It unzips the forecast tables on first use, computes the test MAE of every fleet under the planned duty (a missing forecast counts as 1,600 h, the rule of the plan), tests the eight hypotheses as defined in the article, and compares the result with `outputs/analysis/FamilyA_hypotheses.csv` and `FamilyC_hypotheses.csv`.

### 7.2 Check the formal results and the simulators

```matlab
cd figures_and_tables
check_theory('simulators')  % the simulator equations printed in the article against the evaluated code
```

`check_theory` also contains the checks `'coherence'` (the failed-unit density is minus the time derivative of the censored-unit integral), `'scale'` (likelihood along the damage scale), `'exposure'` (similarity of the two exposures), `'oracle'` (forecast with the true parameters) and `'recovery'` (recovery of the parameters). These use the saved fits and therefore need the complete run folders (about 19 GB), which are not included; their results are in `figures_and_tables/cache/theory_*.csv`, and `theory_oracle.csv` holds the oracle forecast of every test unit. `check_attribution` (mechanism named by the fitted clocks) also needs the complete run folders; its results are in `cache/attribution_*.csv`. These checks were made after the confirmatory analysis and are descriptive.

### 7.3 Rebuild the figures and tables

```matlab
cd figures_and_tables
make_results_figures        % figures of the results
make_method_figures         % framework diagram, identification of the damage scale, filtered states
make_results_tables         % LaTeX tables of the results (the article arranges some differently)
```

The output goes to `figures_and_tables/results` (PDF and 300-dpi PNG figures, one `.tex` file per table, a LaTeX document with all tables and figures, and an HTML preview when the figures exist). Every value is read from the frozen outputs; nothing is refitted or tuned. `results_data.m` recomputes every estimate that the frozen analysis also reports from the fleet values and requires agreement to 1e-9.

### 7.4 Run the model

```matlab
cd code
KI_SSDM_v19('v19check')     % numerical self-tests of the parts added in this version
KI_SSDM_v19('selftest')     % software tests of the whole code (a few minutes)
KI_SSDM_v19('bench_smoke', struct('studyCRunDir', fullfile(pwd,'smoke_run'), ...
    'parallelMode','off', 'startParallelPool',false))
                            % two very small fleets with all methods: a software check, not a result
```

To repeat the confirmatory benchmark, use the plan hash and the seed of `plan/freeze_record.json`:

```matlab
KI_SSDM_v19('bench_confirm', struct('studyCRunDir', fullfile(pwd,'run_A'), 'studyCSkipSelftest', true, ...
    'parallelMode','off', 'startParallelPool',false, ...
    'v19PlanSHA256','1a1d54a1b7095f4297390e4db266147f54f7927ad41c7ef31655600c293b3e9d', ...
    'v19ConfirmSeed',438129825))
```

Use `'censoring_confirm'` in the same way for the censoring study. Several MATLAB processes can share one run folder if `'v19Farm',true` is added; a last call without it collects the tables. A complete rerun needs about 19 GB of disk space for the run folders.

### 7.5 Post-hoc analyses

The post-hoc analyses were specified in `posthoc/POSTHOC_PLAN.md` before they were run. They are descriptive: they change, re-test or replace no confirmatory result, and frozen files are not edited.

| Analysis | Script | Results | Inputs |
|---|---|---|---|
| D1 Paired failure counts | `ph1_paired_failures.m` | `ph1_paired_failures.csv` | `StudyC_metrics.csv`, included as `outputs/censoring/StudyC_metrics.csv` |
| D2 Decision layer | `ph3_decision_extras.m` | `ph3_counts.csv`, `ph3_costs.csv`, `ph3_differences.csv`, `ph3_censored.csv`, `ph3_results.mat`, `ph3_log.txt` | Evaluated code and complete benchmark run folder (not included) |
| R1 Competing clocks, robustness | `ph_worker.m` | `refits/B1_competing_robust/` | Option-gated code; frozen stages of the benchmark (not included) |
| R2 Two usage clocks | `ph_worker.m` | `refits/B2_usage_clocks/` | as R1 |
| R3 Observability stress (noise ×2, ×4, correlated channels, late onset; B3e: unchanged reproduction) | `ph_worker.m` | `refits/B3a_noise2/` … `refits/B3e_check/` | Option-gated code |
| Summary of R1–R3 | `ph4_refits_summary.m` | `ph4_R1R2.csv`, `ph4_R2vsR1.csv`, `ph4_R3.csv` | Refit outputs (`refits/`) and the frozen result tables |

**Refit results (R1–R3).** Relaxing the fatigue-frailty bound and retaining all competing fits (R1) lowered the KI-SSDM error by 10% (S7) and 5% (S8). Replacing both physical exposures by revolutions (R2) raised it again by 13% and 8%. Doubling and quadrupling the channel noise raised the error by 61% and 125%, correlated channel errors (0.8) by 23%, and a damage signature visible only above D = 0.5 tripled it; calibrated coverage stayed at 0.90–0.95. The unchanged reproduction (B3e) matched the confirmatory forecasts exactly.

The folder paths at the top of the post-hoc scripts are those of the computer on which the analyses were run. To rerun D1 from this repository, point its input to `../outputs/censoring/StudyC_metrics.csv`.

### 7.6 Using the model with other fleet data

`KI_SSDM_v19.m` was written for the simulation studies, and the article evaluates it on simulated fleets only. The code also has a mode `'data'` for measured fleets, which was **not** used in the article. It reads a MAT file (`dataFile`) with a struct array `units` (at least four units). `validate_units` in the code checks the following fields of every unit:

| Field | Content |
|---|---|
| `id` | Unique identifier |
| `t` | Record times in hours, starting at 0 and increasing (at least four records) |
| `u` | n × 3 inputs: calibrated load ratio and speed ratio (both ≥ 0), and temperature |
| `y` | n × m channels (m ≥ 2); NaN where a record is missing |
| `inspection` | Inspection values at the record times; NaN where there is none |
| `failureObserved`, `failureTime` | Whether the unit failed; an observed failure must be the last record time |
| `plan` | Empty, or the planned future duty (fields `issuedAt`, `t`, `u`) |
| `initialD` | Independently known initial damage |

The mode refuses to run until the user confirms, through the configuration flags `axialLoadCalibrationVerified`, `fatigueCriterionVerified` and `physicalAnchorsVerified`, that the axial-load calibration, the failure criterion and the damage anchors (or failure labels) have been verified independently. Set them only after that verification. The channels must be formed as described in the article: a healthy-drive baseline of the torque residual, fitted and frozen before use, and records averaged over repeated diagnostic moves.

## 8. Data dictionary

All times are in hours. The forecast tables (`outputs/*/forecasts_*.zip`) use the names of the article; the `Study*` tables use the names of the code (Section 9).

**Forecast tables** (one row per test unit, method, duty protocol and forecast origin):

| Column | Meaning |
|---|---|
| `scenario`, `fleet`, `unit` | Scenario (S1–S8), fleet and test unit |
| `catalogue_rate` | Catalogue condition (catalogue sensitivity only) |
| `observed_training_failures` | Number of observed training failures (censoring study only) |
| `method`, `duty` | Method; duty protocol (`planned`: future duty known; `probabilistic`: future duty drawn from an empirical transition law) |
| `origin_h` | Forecast origin (80, 160, 240 or 320 h) |
| `true_RUL_h`, `median_RUL_h` | True remaining life; median forecast |
| `raw_lower_h`, `raw_upper_h` | Raw 90% limits (conditional on the fitted fleet parameters) |
| `lower90_h`, `upper90_h` | Conformally calibrated 90% band, per origin |
| `lower90_unitmax_h`, `upper90_unitmax_h` | Band calibrated with each calibration unit's largest score over its origins |
| `lower90_onesided_h` | One-sided calibrated lower bound that sets the replacement time |
| `available` | Whether the method produced a forecast |
| `estimated_damage`, `model_member` | Estimated damage at the origin; selected KI-SSDM member |

**Per-fleet tables** (keys: `law` = scenario, `replicate` = fleet, `policy` = duty protocol, `method`; Study C adds `observedTrainFailures`):

| File | Content |
|---|---|
| `Study*_metrics.csv` | Errors (MAE, RMSE, bias, relative errors), coverage, band widths and interval scores, before and after calibration |
| `Study*_selection.csv`, `StudyC_KI_selection.csv` | KI-SSDM candidate members with their validation and cross-validation log-RUL losses, eligibility, complexity and the selected member |
| `Study*_parameters.csv` | Fitted fatigue rate and its error against the catalogue, load exponent, frailty SDs, wear rate, gradient norm and convergence |
| `Study*_competing.csv` | Admission of the competing member and the expected number of wear failures |
| `StudyA_lifetimes.csv`, `StudyA_lateMetrics.csv` | Life and split of every unit; errors restricted to short true remaining lives |
| `StudyC_censoring.csv`, `StudyC_rating.csv` | Censoring of every unit (observed failure, reason, last record); catalogue rate and its error |

**Analysis tables** (`outputs/analysis`): `FamilyA_hypotheses.csv` and `FamilyC_hypotheses.csv` hold the hypothesis tests (`meanR` is the mean per-fleet log ratio of the comparator's MAE to that of KI-SSDM, with its interval, p value and decision); `StudyA_secondary_*.csv` hold the secondary outcomes, the selected members and the maintenance cost rates; `StudyC_*.csv` hold the error and coverage curves against the number of failures, the contrasts with the comparators, the catalogue error, the sensitivity study and the selected members.

## 9. Names used in the code

| In the code and in the `Study*` tables | In the article |
|---|---|
| `PI_DSSDM` | KI-SSDM |
| `Physics_SSM`, `Physics_FreeExponent`, `Bayesian_PF`, `Gamma_RE_Duty`, `Wiener_RE`, `LSTM`, `Weibull_Lifetime`, `Rating_Only` | Physics SSM, Physics FreeExponent, Bayesian PF, Gamma RE-duty, Wiener RE, LSTM, Weibull Lifetime, rating only |
| `fatigue_matched`, `fatigue_discrepancy`, `fatigue_emission_mismatch`, `fatigue_combined_mismatch`, `fatigue_weak_gap`, `fatigue_load_exponent` | S1, S2, S3, S4, S5, S6 |
| `mech_wear_preload`, `mech_thermal_transient` | S7, S8 |
| `Study A` / `family A`, `Study C` / `family C` | Benchmark (hypotheses A1–A6), censoring study (hypotheses C1, C2) |

## 10. Integrity and provenance

- **Plan fixed in advance.** The analysis plan was hashed (SHA-256 `1a1d54a1…3e9d`) and frozen on 3 December 2026, before the confirmatory runs. The confirmatory seed was derived from the plan hash. `plan/freeze_record.json` records the hashes of the plan and of the code.
- **Code unchanged.** `figures_and_tables/evaluated_code.m` uses the evaluated code only if its hash equals the frozen hash, and the launcher checked the hashes before every action.
- **Deviations.** The deviations log contains no deviation. One note records that the post-hoc analyses are not deviations.
- **File integrity.** `CHECKSUMS.sha256` lists every file. `.gitattributes` makes Git store every file byte for byte, so the hashes match after a clone on any system.
- **Development history.** The comments in `KI_SSDM_v19.m` describe the whole development history, including earlier versions and parts that are switched off in the evaluated configuration, such as the learned correction.
- **Folder paths.** `freeze_record.json`, one unused setting in `KI_SSDM_v19.m` and `v19_confirm.ps1`, and the post-hoc scripts contain folder paths of the computer on which the study was run. The frozen files are left unchanged so that their hashes remain valid. The commands in Sections 6 and 7 do not need these paths.
- **Software assistance.** The code was written with the assistance of an AI coding assistant (Claude, Anthropic) under the direction of the authors. It was checked by numerical self-tests, against reference solutions, and by the independent recomputation of the hypotheses described above.

## 11. Computing cost

The confirmatory studies took 351 core-hours on two 12-core Intel Xeon Silver 4214 processors (18.5 h on 20 cores). One fleet with all methods and refits needs 30–45 min on one core in the fatigue scenarios and 100–110 min in S7 and S8.

## 12. Limitations

- All accuracy and coverage results come from simulated fleets. The simulators are not calibrated to a measured failure of an industrial screw, the channel errors are simulated as independent, and neither KI-SSDM nor a comparator has been run on bench telemetry.
- The one-sided bound can be calibrated on censored units, but the selection rule and the two-sided bands still need units observed to failure.
- The fitted clocks do not identify the failure mechanism: under the simulated duty the two clocks are nearly exchangeable.
- Joint degradation–survival models and models of dependent competing failure processes were not implemented as comparators.

## 13. How to cite

Please cite the article (the full reference will be added here on publication):

> H. S. Thota, P. S. Saikrishna, Nagahanumaiah. Knowledge-informed competing-risk state-space model for remaining useful life prediction of ball-screw fleets under fatigue and wear.

and, for the code and results:

```bibtex
@misc{Thota_KISSDM_code,
  author       = {Thota, Harikrishna S. and Saikrishna, P. S. and {Nagahanumaiah}},
  title        = {{KI-SSDM}: code, results and reproducibility package for a knowledge-informed competing-risk state-space model
                  for remaining useful life prediction of ball-screw fleets},
  year         = {2026},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24934125},
  howpublished = {\url{https://doi.org/10.5281/zenodo.24934125}}
}
```

The test rig and the digital twin of the drive were developed in: H. S. Thota, P. S. Saikrishna, P. Vinod, Nagahanumaiah, Remaining useful life estimation of ball-screw feed drives using a nonlinear digital twin and PINN–AIDB framework, *Mechanical Systems and Signal Processing* 258 (2026) 114673, <https://doi.org/10.1016/j.ymssp.2026.114673>.

## 14. Funding, acknowledgements and contact

This work was funded by the Ministry of Heavy Industries (MHI), Government of India, under the SMDDC [DPP1701203] project. The authors acknowledge the computing support and test-bench facilities of the Central Manufacturing Technology Institute (CMTI), Bengaluru, and collaborative insights from the Indian Institute of Technology Tirupati.

Questions and problems: please open an [issue](https://github.com/HST-20/KI_SSDM_RUL/issues) in this repository. The bench telemetry summarised in the article is available from the corresponding author, Harikrishna S. Thota (CMTI, Bengaluru), on reasonable request.
