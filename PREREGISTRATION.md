# Preregistration: lunar gravity and sleep onset in the American Time Use Survey

Written before any ATUS data were downloaded or inspected.

## Hypothesis under test
Rodríguez Ferrante et al. (PNAS 2026): sleep onset is later when daily-mean lunisolar
gravitational deviation is higher. Our rerun of their data found ~+25 min
(highest vs lowest gravity night of a recording, ~50 uGal swing) in Seattle only.

## Data
ATUS multi-year microdata 2003-2025 (Activity + Respondent files).
Unit: one respondent-diary. Diary day runs 4:00 to 4:00.

## Outcome
Sleep onset = start time of the first sleep episode (activity code 010101, "Sleeping")
that begins between 18:00 on the diary day and 04:00 the next morning, expressed as
hours after 18:00. Diaries with no such episode are excluded.
Exclusions: diaries flagged by BLS as unusable are not in the public files;
additionally drop onsets that begin exactly at 04:00 (diary boundary artifact).

## Exposure
Daily-mean total tidal gravity deviation (lunar + solar) at the population-weighted
centroid of the respondent's state, on the night of the diary date (18:00 diary day to
06:00 next day, local time), computed from lunar/solar ephemerides with a standard
Love-number-free tidal formula (only the time course matters; units uGal).
Also computed: lunar illumination fraction and moon phase angle at local midnight.

## Primary test (P1)
OLS of onset on standardized gravity, with fixed effects for year x month, day of week,
holiday indicator, state, and controls for age, sex, employment status, presence of
children; respondent weights (TUFNWGTP / TU20FWGT). Effect reported as minutes per
50 uGal. Inference: surrogate-date null - replace each respondent's gravity by the
value on a date shifted by a random whole number of synodic months (+-1..+-24, same
for all respondents sharing a diary date), 2,000 draws; two-sided p.
Prediction: positive effect. PNAS-consistent if >= +10 min per 50 uGal and p < 0.05.
Refutation: 95% interval excludes +10 min.

## Secondary tests
S1. 15-day (semilunar) component: cosinor on moon age with periods 29.53 d and 14.77 d;
    predicted non-zero 14.77-d amplitude if gravity (not light) is the cue.
S2. Gravity effect holding moon phase fixed: same as P1 but add 12 moon-phase bins as
    fixed effects. If gravity is the cue, the effect survives.
S3. Moonlight: effect of illumination, restricted to the same model.
S4. Subgroup: age 18-25 (closest to Seattle students).

## Decision rule
Report all results regardless of outcome. Multiple-comparison note: P1 is the only
confirmatory test; S1-S4 are exploratory.

---
## Deviation 1 (added 2026-12-11 ~13:15 UTC, before any ATUS sleep outcome was computed or inspected)
My preregistered exposure (night-mean vertical tidal acceleration) correlates only r = -0.42 (Seattle),
-0.43 (Davis) and +0.19 (Ingeniero Juarez) with the authors' published daily gravity series
(Data_S4, mean_Total_C), whose computation code is not public. The closest physically defined
quantity found is the daily mean MAGNITUDE of the combined lunar+solar tidal acceleration vector
(r = +0.66, +0.74, +0.89). Because the test is of the authors' hypothesis, I add:
  P1b: identical to P1 with exposure = night-mean (18:00-06:00 local) tidal-vector magnitude.
P1 (vertical) and P1b (magnitude) are both reported; neither is privileged after seeing results.
Holm correction across the two is applied to the confirmatory p-values.

---
## Post hoc audit (2026-12-11, after results were seen) - NOT preregistered
Audit found that neither preregistered exposure matches the authors' published gravity series
(their series carries a ~13.6 uGal annual component in Seattle and a weaker spring-neap term).
Added tests in the authors' own units:
  T1: authors' actual Seattle series as exposure for all diaries on 2020-2025 dates.
  T2: emulator of their series (linear in tidal basis terms; out-of-sample r = 0.99 at each of their
      three sites; leave-one-site-out r = 0.95-0.99), applied to all states and years.
Also added: global-shift null, lag scan (-7..+7 d), spectrum of bedtime at 11-45 d periods,
alternative bedtime definition, event positive controls, independent ephemeris check (PyEphem).

---
## Post hoc audit revision (2026-12-11, after code/statistical review) - NOT preregistered
Review identified several statistical and exposure-definition issues in the initial implementation:
  1. Per-date synodic-month shifts froze the 14.77-d spring-neap component of M (biasing null_median
     off zero) and broke within-month smoothness of V (shrinking null_sd by ~42%). Replaced with a
     contiguous year-month block-shift null ([-725, -15] U [15, 725] d per month) and centered p.
  2. Date-only clustered SEs ignored multi-day serial correlation and finite-sample DoF; added
     Driscoll-Kraay HAC SEs (14-day Bartlett kernel), year x month clustered SEs, and Student-t CIs.
  3. 12-hour nighttime averaging of signed vertical tide (V) aliases diurnal O1 into 14.19 d and P1
     into 365 d (explaining its negative correlation with the authors' US series); added unaliased
     24-hour exposures (V24, M24) and evaluated P1 two-sided against +-10 min/50 uGal.
  4. Raw BLS multi-year weights overweighted 2020-2025 due to shrinking sample sizes; added
     year-rebalanced weights (mean 1.0 per TUYEAR) alongside raw, unweighted, and ex-2020 checks.
  5. Added 13.66 d (Mf) and local-band spectrum checks, UTC-3 vs local-day emulator validation,
     S3 illumination sensitivity checks (unweighted and final-activity bedtime), direct PNAS Seattle
     and Tobas cohort reruns with seasonal/year-month FE (consolidated into benchmark.py), a summary
     figure (plot_results.py -> summary.png), and persisted JSON outputs for all audit scripts. All
     population-wide null conclusions remained unchanged.

---
## Erratum (2026-12-11, documentation only; no ATUS estimate changed) - NOT preregistered
The text above is left as written. Two statements in it are wrong:
  1. Deviation 1 quotes r = -0.42 / -0.43 / +0.19 (Seattle / Davis / Ingeniero Juarez) for "my
     preregistered exposure (night-mean vertical tidal acceleration)" and r = +0.66 / +0.74 / +0.89
     for the tidal-vector magnitude. Those are the correlations of the 24-HOUR daily means with the
     authors' series, not of the 18:00-06:00 night means that P1 and P1b use. For the night means
     (audit6.py, on-the-hour sampling as used at the time):
       vertical (P1):   raw +0.56 / +0.45 / +0.12; within year-month +0.12 / +0.14 / +0.09
       magnitude (P1b): raw +0.74 / +0.73 / +0.81; within year-month +0.77 / +0.75 / +0.81
  2. Revision item 3 says the night-mean vertical exposure has a "negative correlation with the
     authors' US series". It does not: against the emulated per-state series it is +0.46 raw and
     +0.02 within year-month (median across states). The negative correlation belongs to the
     24-hour vertical mean (V24: -0.40 raw, -0.52 within year-month).
Consequences: P1's exposure is essentially unrelated to the authors' series in the variation the
model identifies, so the P1 null is uninformative about their hypothesis. P1b (within-month r about
+0.75) is informative. Evaluating P1 two-sided remains reasonable, but because its exposure carries
no sign prediction, not because it is negatively correlated. Deviation 1's choice of the magnitude
exposure is unaffected: as a night mean it still tracks the authors' series at all three sites.
