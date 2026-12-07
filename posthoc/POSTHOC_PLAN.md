# KI-SSDM post-hoc analyses for the MSSP revision (written 2026-12-07, before any of the runs below)

Status: **post hoc and descriptive.** Not part of the frozen v19 analysis plan (SHA-256 1a1d54a1…). No confirmatory
result is changed, re-tested or replaced. Every result is reported as descriptive, with unadjusted 95% intervals.
Frozen files are not edited; the refits use an option-gated copy (`code/KI_SSDM_posthoc.m`) whose defaults reproduce
the frozen fleets bit for bit (checked 2026-12-07 on the S1 law: identical failure times and channels).

Motivation: external review of the v7 manuscript (issues 2, 4, 5 and 6) and the authors' own critique.

## D. Descriptive analyses of saved outputs (no refit)

- **D1 Paired failure counts** (`ph1_paired_failures.m`). Censoring study, planned duty, both laws: per fleet
  log(MAE with f observed training failures / MAE with 24), f = 12, 6, 3, 0; geometric-mean ratio and mean
  difference (h) with t intervals; KI-SSDM and the two single-clock models.
- **D2 Decision layer** (`ph3_decision_extras.m`), benchmark, planned duty:
  1. calibration units at risk per origin; share of fleet-origins where the conformal rank exceeds n at
     alpha = 0.02, 0.05, 0.10;
  2. paired bootstrap (same 2,000 two-stage draws as the frozen analysis) of cost-rate differences,
     KI-SSDM 90% bound minus age replacement / Physics FreeExponent bound / Gamma RE-duty bound / KI tuned rules;
  3. cost-tuned rule restricted to the levels whose rank exists at every origin (alpha >= 0.10);
  4. one-sided bound calibrated on right-censored calibration units (censoring law of the censoring study,
     12, 6 or 3 observed calibration failures, 25 draws per fleet), with the observed residual time
     min(T, C) - t0 in the signed score (valid but conservative under censoring independent of the unit).

## R. Refits (option-gated copy, same seeds and fleets as the confirmatory runs)

- **R1 Competing clocks, robustness** (S7 19 fleets, S8 38 fleets): fatigue frailty SD bound 0.6 -> 1.0 (equal to
  the wear bound), five dispersed wear-rate starts (offsets -1, 0, 1, 2, 3 instead of 0, 2), non-converged
  competing fits eligible (retained). Single-clock stages reused from the frozen run. KI-SSDM only.
  Outcomes: test MAE (planned duty) and its ratio to the frozen Physics FreeExponent and to frozen KI-SSDM per fleet;
  convergence; fits on the bound; selected member; expected wear failures (label exchange).
- **R2 Two usage clocks** (same fleets): the competing member with both exposures replaced by revolutions,
  E_j = k_j * integral of v (no load exponent, no temperature coefficient), same emission, nuisance, frailties,
  priors on rates and frailties, R1 starts, bounds and retention; member forced (no selection).
  Outcome: test MAE ratio to R1 and to frozen KI-SSDM per fleet (does the gain need the physical exposure laws?).
- **R3 Observability stress** (censoring study design, S1 law, first 10 fleets, 24 and 3 observed failures):
  R3a channel noise x2; R3b noise x4; R3c correlation 0.8 between the noise of channels 1 and 3 (common current
  measurement); R3d late onset: damage signature only above D = 0.5, Ds = max(0, D-0.5)/0.5, same terminal change;
  R3e no change, 2 fleets (reproduction check against the frozen run). Same random streams (paired).
  Outcomes: KI-SSDM test MAE, ratio 3 vs 24 failures per condition, ratio to frozen unmodified fleets,
  raw and calibrated coverage.

No outcome of R1-R3 will be used to change the model, the selection rule or any confirmatory number.
