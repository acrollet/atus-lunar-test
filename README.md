# ATUS test of "Sleep timing is associated with lunar gravity" (PNAS 2026)

`PREREGISTRATION.md` was written and hashed (SHA-256 `ca790230...ad19`, 12:47 UTC 11 Dec 2026) before any
ATUS data were downloaded. Deviation 1 (exposure definition) was appended before any outcome was computed.

## Summary of Results

![Summary of PNAS 2026 vs ATUS sleep onset results](summary.png)

Across 252,146 US sleep diaries (2003–2025, 8,068 diary dates; mean onset 22:33, SD 93 min), we find no
evidence of the `+10` to `+25 min / 50 uGal` bedtime delay reported for Seattle in Rodríguez Ferrante et al.
(PNAS 2026). All population-wide estimates—using both physical tidal exposures and the authors' actual or
emulated `mean_Total_C` series—sit tightly near zero with Driscoll-Kraay HAC 95% CIs (`hac_lags=14`)
excluding `+10 min / 50 uGal` (full JSON outputs in `results.json`, `audit_results.json`, and
`pnas_rerun_results.json`):

| Test (`n`) | Effect (min / 50 uGal) | 95% HAC CI | `se_hac` / `se_date` / `se_ym` | Block-null median (SD) | `p_surr` / `p_hac` |
|---|---:|---:|---:|---:|---:|
| `P1` 12h vertical, prereg (`252,146`) | `-0.32` | `[-1.90, +1.26]` | `0.80 / 0.79 / 0.78` | `+0.05 (0.79)` | `0.632 / 0.689` |
| `P1b` 12h magnitude, dev. 1 (`252,146`) | `-0.41` | `[-1.63, +0.81]` | `0.62 / 0.61 / 0.64` | `+0.01 (0.61)` | `0.497 / 0.510` |
| `A_M24` 24h unaliased mag (`252,146`) | `-0.71` | `[-2.18, +0.76]` | `0.75 / 0.72 / 0.77` | `+0.02 (0.72)` | `0.304 / 0.342` |
| `A_V24` 24h unaliased vert (`252,146`) | `+1.09` | `[-7.32, +9.50]` | `4.27 / 4.43 / 4.36` | `+0.94 (4.41)` | `0.970 / 0.799` |
| `T2a` emulated Seattle (`252,146`) | `-0.06` | `[-2.21, +2.09]` | `1.09 / 1.11 / 1.19` | — | `— / 0.956` |
| `T2b` emulated per-state (`252,146`) | `-0.31` | `[-2.25, +1.63]` | `0.98 / 0.99 / 1.05` | `-0.02 (1.07)` | `0.781 / 0.754` |
| `T2b` unweighted (`252,146`) | `-0.15` | `[-1.52, +1.22]` | `0.70 / 0.73 / 0.74` | — | `— / 0.830` |
| `T2b` raw BLS weights (`252,146`) | `-0.40` | `[-2.42, +1.61]` | `1.02 / 1.03 / 1.11` | — | `— / 0.693` |
| `T2b` excluding 2020 (`243,586`) | `-0.45` | `[-2.42, +1.51]` | `1.00 / 1.01 / 1.06` | — | `— / 0.650` |
| `T2b` ages 18–25 (`17,457`) | `-3.84` | `[-11.49, +3.82]` | `3.89 / 4.07 / 4.31` | — | `— / 0.325` |
| `T1` authors' CSV, all states (`47,116`) | `-0.46` | `[-5.15, +4.24]` | `2.35 / 2.47 / 2.59` | — | `— / 0.846` |
| `T1` authors' CSV, WA+OR+CA (`6,535`) | `-1.52` | `[-15.47, +12.43]` | `6.99 / 7.17 / 7.50` | — | `— / 0.828` |
| `T1` authors' CSV, WA only (`1,291`) | `+5.39` | `[-19.79, +30.57]` | `12.62 / 12.82 / 12.16` | — | `— / 0.671` |
| `F` final-activity bedtime, `EM` (`245,367`) | `-0.43` | `[-2.43, +1.57]` | `1.02 / 1.02 / 1.09` | — | `— / 0.675` |

### PNAS 2026 Cohort Rerun & Seasonal-Control Check (`pnas_rerun_results.json`)

To verify that our `year x month` fixed effects do not simply remove the signal driving the PNAS Seattle
finding, `pnas_rerun.py` re-runs sleep onset (`Start_Time`) on `mean_Total_C` directly on the authors'
published human datasets (`Data_S1` Seattle and `Data_S2` Toba/Qom in Ingeniero Juárez):

- **Seattle main 3 cohorts** (`AW2020`, `SS2020`, `SS2024`; `n = 4,212`, 90 subjects): `+24.71 min / 50 uGal`
  with `ID_year + dow` FE (`95% HAC CI +17.82 to +31.59`), and **`+23.73 min / 50 uGal`** (`+17.07 to +30.40`)
  after adding `year x month` FE (`resid_grav_sd` barely changes, from `11.15` to `10.80 uGal`). Thus
  `year x month` FE in ATUS does **not** remove the within-month variation driving Seattle's positive slope.
- **Seattle all 5 cohorts** (`n = 4,741`, 100 subjects, including `SS2023` and `AW2024`): `+16.14 min / 50 uGal`
  (`ID_year + dow`) → **`+13.99 min / 50 uGal`** with `year x month` FE (`95% HAC CI +1.35 to +26.62`;
  subject-clustered `SE = 8.73`, `p = 0.112`).
- **Toba/Qom all 7 cohorts** (`n = 7,850`, 101 subjects): **`-10.78 min / 50 uGal`** (`ID_year + dow`) →
  **`-9.37 min / 50 uGal`** with `year x month` FE (`95% HAC CI -23.55 to +4.82`)—the **opposite sign**.

### Verification & Exploratory Findings

- **Ephemeris & alignment (`audit1_results.json`):** `weekday(TUDIARYDATE) == TUDIARYDAY` matches 100%;
  independent PyEphem recomputation agrees to `r = 1.000000` (RMS difference `0.002–0.016 uGal`, max
  `0.055 uGal`) across all four exposures (`V`, `M`, `V24`, `M24`). Positive control Super Bowl Sunday
  registers `+11.4 min` (95% HAC CI `+5.4` to `+17.4 min`). Note that `July 3` and `Dec 31` have `n = 0`
  because BLS does not conduct ATUS interviews on July 4 or Jan 1.
- **Emulator validation (`emulate_results.json`):** Local standard-time calendar days outperformed UTC-3
  days on leave-one-site-out validation (mean LOSO RMSE `3.76` vs `4.28 uGal`; LOSO `r = 0.965` Seattle,
  `0.992` Davis, `0.951` Ingeniero Juárez; on 2020–25 ATUS dates, `r = 0.992` Seattle-equiv and `0.960`
  per-state).
- **Wild block-bootstrap calibration (`analyze.py sanity`):** Under `plant = 0` (40 reps), empirical SD,
  HAC SE, and block-surrogate SD closely agree across all four exposures (`M_night`: emp SD `0.60`, HAC SE
  `0.62`, null SD `0.63`, null median `-0.01`, false-positive rate `0.025`; `plant = +10` recovers `+9.93`
  with null median `+0.14`).
- **Lag scan & spectrum (`audit_results.json`):** Across lags `-7..+7 d`, max `|t_hac|` is `0.70` (`V`),
  `1.09` (`M`), and `1.07` (`EM`). Neither `14.77 d` (`0.49 min`, 45% larger), `13.66 d` ($M_f$, `0.52 min`,
  40% larger), `27.55 d` (`0.21 min`, 86% larger), nor `27.32 d` (`0.61 min`, 28% larger) stands out above
  non-lunar periods.
- **Exploratory moonlight (`S3`) sensitivity:** On the preregistered first-evening-sleep outcome, Full vs.
  New Moon shows `-1.95 min` (95% HAC CI `-3.33` to `-0.57`, `p_hac = 0.006`, opposite the direction of
  delayed sleep before Full Moon). However, this is fragile: switching to unweighted halves it to `-0.97 min`
  (`p_hac = 0.048`, `p_ym = 0.08`), and excluding evening naps via final-activity bedtime (`n = 245,367`,
  Section `G`) reduces it to `-1.07 min` (95% HAC CI `-2.47` to `+0.34`, `p_hac = 0.135`).

### Scope & Limitations

- **What is refuted:** A `+10` to `+25 min / 50 uGal` sub-monthly lunisolar gravity delay in the general US
  adult population (`T2b` 95% CI `[-2.25, +1.63]`) and national ages 18–25 cohort (`T2b ages 18–25` 95% CI
  `[-11.49, +3.82]`).
- **What is not ruled out:** Geographic subsets matching Seattle/PNW are underpowered (`T1 WA only`,
  `n = 1,291`, 95% CI `[-19.79, +30.57]`; `WA+OR+CA`, `n = 6,535`, 95% CI `[-15.47, +12.43]`). Cross-sectional
  next-day telephone recall (with 15/30-min heaping and right-truncation at `04:00`) cannot rule out small
  (`1–2 min`) objective actigraphy shifts. Additionally, `year x month` fixed effects intentionally remove
  the `~13.6 uGal` annual/seasonal component of the authors' Seattle series (though `pnas_rerun.py` shows
  Seattle's `+23.7 min` slope survives `year x month` FE).

## Setup & Data

Install dependencies:

    pip install -r requirements.txt

Download BLS American Time Use Survey 2003–2025 multi-year files (Activity, Respondent, Roster, ATUS-CPS)
from https://www.bls.gov/tus/data/datafiles-0325.htm in a web browser (BLS returns HTTP 403 to bare `curl`)
and unzip each into `raw/act`, `raw/resp`, `raw/rost`, `raw/cps`. For the authors' comparisons (`S5`,
`pnas_rerun.py`, `audit2.py`, `audit3.py`, `emulate.py`, `audit5.py`), download `Data_S1_all_sleepData_Seattle.csv`,
`Data_S2_all_sleepData_Tobas.csv`, and `Data_S4_meanDaily_Gravitational_variation.csv` from
`guadarf/Lunar-gravity-sleep` into `data/` or configure paths via environment variables:

- `ATUS_DATA_DIR` (default: repository directory) — where `atus.pkl`, `exposure.npz`, `emulated.npz`, and `*.json` are read/written
- `ATUS_RAW_DIR` (default: `$ATUS_DATA_DIR/raw`) — unzipped BLS ATUS `.dat` files
- `AUTHORS_GRAVITY_CSV` (default: `$ATUS_DATA_DIR/data/Data_S4_meanDaily_Gravitational_variation.csv`)

## Running

    python3 build.py           # per-state nightly & 24h tidal exposures + atus.pkl (no outcomes)
    python3 analyze.py sanity  # wild-block-bootstrap calibration & planted-effect recovery
    python3 analyze.py real    # analysis -> results.json

## Audit, Rerun & Plotting Scripts

    python3 audit1.py        # date alignment, event positive controls, PyEphem check -> audit1_results.json
    python3 audit2.py        # physical candidates vs authors' mean_Total_C; spectra -> audit2_results.json
    python3 audit3.py        # solar-event window candidates using authors' timestamps -> audit3_results.json
    python3 emulate.py       # emulator validation (local vs UTC-3 day) + emulated.npz -> emulate_results.json
    python3 audit5.py        # authors'-units tests, block/gshift nulls, lag scan, spectrum, alt. bedtime, S3 check -> audit_results.json
    python3 pnas_rerun.py    # PNAS Seattle & Tobas regressions with/without seasonal & year-month FE -> pnas_rerun_results.json
    python3 plot_results.py  # 3-panel summary figure -> summary.png

`core.py`, `states.py`, and `tides.py` are shared helpers.

## Methodological & Code Fixes

Following code/statistical review, the pipeline was updated and re-run to address issues found in the initial
implementation:

1. **Calibrated surrogate null (`core.py`, `analyze.py`, `audit5.py`):** Replaced the per-date synodic-month
   shift null (which froze the 14.77-d spring-neap component of `M`, shifting `null_median` to `-0.62`, and
   destroyed `V`'s seasonal smoothness within months, shrinking `null_sd` by ~42%) with a contiguous
   year-month block-shift null (`[-725, -15] U [15, 725]` d per calendar month) and median-centered two-sided
   p-values.
2. **Cross-day serial correlation & DoF (`core.py`, `analyze.py`, `audit5.py`):** Added Driscoll-Kraay /
   Newey-West HAC SEs (`hac_lags=14`) and `year x month`-clustered SEs alongside lag-0 date-clustered SEs,
   finite-sample `(N-1)/(N-K)` DoF scaling, and Student-$t$ critical values.
3. **12-hour diurnal aliasing & sign-aware verdict (`build.py`, `analyze.py`):** Added unaliased 24-hour
   full-day exposures (`V24`, `M24`), centered nightly sampling on local midnight via `:30` mid-hour points,
   and switched `P1` (12h night-mean vertical, dominated by the 14.19-d $O_1$ alias and negatively correlated
   with the authors' US series) to a two-sided `+-10 min/50 uGal` refutation check.
4. **ATUS multi-year weights (`build.py`, `audit5.py`):** Normalized annual weights to mean `1.0` within
   each `TUYEAR` (preserving within-year survey weights while preventing 2020–2025's smaller sample sizes
   from receiving 2.5–3× per-person weight), while retaining `w_raw` and unweighted/excluding-2020 checks.
5. **Emulator, PNAS rerun, figure & audit completeness (`emulate.py`, `audit1-5.py`, `pnas_rerun.py`, `plot_results.py`):**
   Stopped penalizing the ridge intercept, validated both local standard-time and UTC-3 calendar days,
   stored/verified `day0` in `emulated.npz`, added `13.66 d` ($M_f$) and local-band comparisons to the
   spectrum test, added `S3` illumination robustness checks, added the PNAS cohort rerun with seasonal
   controls, added `summary.png`, persisted all audit outputs to JSON, and removed hardcoded paths/duplicated
   code.
