# ATUS test of "Sleep timing is associated with lunar gravity" (PNAS 2026)

The first section of `PREREGISTRATION.md` (everything above the first `---`) was written and hashed
(SHA-256 `ca79023051a53b84e75824c9e96331bc8a4ce5ef07e7a70d25c1c7fd9574ad19`, 12:47 UTC 11 Dec 2026) before
any ATUS data were downloaded. Deviation 1 (exposure definition) was appended before any outcome was
computed. To check the hash:

    sed '/^---$/,$d' PREREGISTRATION.md | sed '$d' | sha256sum

The hash fixes the text, not the time. The first commit in this repository (`d3206b3`, 13:57 UTC the same
day) already contains results, so the stated ordering cannot be verified from the repository history.
`P1` (preregistered) turns out to say little about the paper's claim (see the note under the table);
`P1b` was added in Deviation 1 before outcomes were computed, and `T1`/`T2` were added post hoc after
results were seen.

## Summary of Results

![Summary of PNAS 2026 vs ATUS sleep onset results](summary.png)

Across 252,146 US sleep diaries (2003–2025, 8,068 diary dates; mean onset 22:33, SD 93 min), we find no
evidence of the bedtime delay seen in the Seattle data of Rodríguez Ferrante et al. (PNAS 2026). That
benchmark is estimated here from the authors' public data rather than quoted from the paper
(`benchmark.py`): `+24.5 min / 50 uGal` (95% CI `+9.9` to `+39.2`, clustered by subject and night) in the
three Seattle cohorts the paper analyzes, `+16.0` (`+0.6` to `+31.5`) across all five. All
population-wide ATUS estimates—using both physical tidal exposures and the authors' actual or emulated
`mean_Total_C` series—sit near zero with Driscoll-Kraay HAC 95% CIs (`hac_lags=14`) excluding the
preregistered `+10 min / 50 uGal` threshold (full JSON outputs in `results.json`, `audit_results.json`, and
`benchmark_results.json`):

| Test (`n`) | Status | Effect (min / 50 uGal) | 95% HAC CI | `se_hac` / `se_date` / `se_ym` | Block-null median (SD) | `p_surr` / `p_hac` |
|---|---|---:|---:|---:|---:|---:|
| `P1` 12h vertical (`252,146`) | prereg | `-0.32` | `[-1.90, +1.26]` | `0.80 / 0.79 / 0.78` | `+0.05 (0.79)` | `0.632 / 0.689` |
| `P1b` 12h magnitude (`252,146`) | deviation 1 | `-0.41` | `[-1.63, +0.81]` | `0.62 / 0.61 / 0.64` | `+0.01 (0.61)` | `0.497 / 0.510` |
| `A_M24` 24h unaliased mag (`252,146`) | post hoc | `-0.71` | `[-2.18, +0.76]` | `0.75 / 0.72 / 0.77` | `+0.02 (0.72)` | `0.304 / 0.342` |
| `A_V24` 24h unaliased vert (`252,146`) | post hoc | `+1.09` | `[-7.32, +9.50]` | `4.27 / 4.43 / 4.36` | `+0.94 (4.41)` | `0.970 / 0.799` |
| `T2a` emulated Seattle (`252,146`) | post hoc | `-0.06` | `[-2.21, +2.09]` | `1.09 / 1.11 / 1.19` | — | `— / 0.956` |
| `T2b` emulated per-state (`252,146`) | post hoc | `-0.31` | `[-2.25, +1.63]` | `0.98 / 0.99 / 1.05` | `-0.02 (1.07)` | `0.781 / 0.754` |
| `T2b` unweighted (`252,146`) | post hoc | `-0.15` | `[-1.52, +1.22]` | `0.70 / 0.73 / 0.74` | — | `— / 0.830` |
| `T2b` raw BLS weights (`252,146`) | post hoc | `-0.40` | `[-2.42, +1.61]` | `1.02 / 1.03 / 1.11` | — | `— / 0.693` |
| `T2b` excluding 2020 (`243,586`) | post hoc | `-0.45` | `[-2.42, +1.51]` | `1.00 / 1.01 / 1.06` | — | `— / 0.650` |
| `T2b` ages 18–25 (`17,457`) | post hoc | `-3.84` | `[-11.49, +3.82]` | `3.89 / 4.07 / 4.31` | — | `— / 0.325` |
| `T1` authors' CSV, all states (`47,116`) | post hoc | `-0.46` | `[-5.15, +4.24]` | `2.35 / 2.47 / 2.59` | — | `— / 0.846` |
| `T1` authors' CSV, WA+OR+CA (`6,535`) | post hoc | `-1.52` | `[-15.47, +12.43]` | `6.99 / 7.17 / 7.50` | — | `— / 0.828` |
| `T1` authors' CSV, WA only (`1,291`) | post hoc | `+5.39` | `[-19.79, +30.57]` | `12.62 / 12.82 / 12.16` | — | `— / 0.671` |
| `F` final-activity bedtime, `EM` (`245,367`) | post hoc | `-0.43` | `[-2.43, +1.57]` | `1.02 / 1.02 / 1.09` | — | `— / 0.675` |

**Which rows carry the weight.** Within year-month (the variation these models identify), `P1`'s exposure is
essentially uncorrelated with the authors' series: `r = +0.12` Seattle, `+0.13` Davis, `+0.10` Ingeniero
Juárez, and a median `+0.02` across states against the emulated series (`audit6_results.json`). Its null
therefore neither supports nor undercuts the paper. The informative rows are `P1b` and `A_M24` (within-month
`r = +0.75` to `+0.90`) and `T1`/`T2`, which use the authors' own units. All of those are a pre-outcome
deviation (`P1b`) or post hoc (`A_M24`, `T1`, `T2`).

**As originally preregistered.** `P1` and `P1b` above use the revised inference (year-rebalanced weights,
HAC SEs, contiguous block-shift null; see "Methodological & Code Fixes"). The specification as preregistered
(raw BLS weights, date-clustered SEs, per-date synodic-shift null) is in commit `d3206b3` and gave the same
answer:

| Test | Effect (min / 50 uGal) | 95% CI (date-clustered) | Synodic-shift null median (SD) | `p_surr` |
|---|---:|---:|---:|---:|
| `P1` 12h vertical | `-0.37` | `[-2.01, +1.26]` | `-0.02 (0.48)` | `0.451` |
| `P1b` 12h magnitude | `-0.52` | `[-1.77, +0.74]` | `-0.62 (0.39)` | `0.594` |

### Verification & Exploratory Findings

- **Benchmark from the authors' data (`benchmark_results.json`):** Within-person regression of nightly
  actigraphic sleep onset (`Start_Time`) on the authors' `mean_Total_C`. Intervals below are two-way
  clustered by subject (`ID`) and night (Cameron-Gelbach-Miller), because repeated nights from the same
  person are the main dependence in actigraphy and nights are shared across people. Driscoll-Kraay HAC
  (`L=14`) intervals are narrower for Seattle (e.g. `+17.07` to `+30.40` for the ATUS-style row) because they
  do not account for within-person correlation beyond 14 days; all four SE types are in the JSON.
  - Seattle cohorts with `>= 10` participants (the paper's criterion: `AW2020`, `SS2020`, `SS2024`;
    `n = 4,212` nights, 90 subjects): `+24.53 min / 50 uGal` (95% CI `+9.88` to `+39.17`) with person FE +
    weekend; with ATUS-style controls (person, day-of-week, and year-month FE) **`+23.73`** (`+8.51` to
    `+38.95`, `p = 0.003`); adding moon illumination **`+22.37`** (`+6.79` to `+37.95`).
  - All five Seattle cohorts (`n = 4,741`, 100 subjects, including `SS2023` and `AW2024`): `+16.02` (`+0.56`
    to `+31.49`); ATUS-style **`+13.99`** (`-2.49` to `+30.46`, `p = 0.095`); adding moon illumination
    **`+12.78`** (`-4.20` to `+29.77`). Across all cohorts the authors' own Seattle estimate is not
    distinguishable from zero once seasonal controls are added.
  - Toba/Qom (`n = 7,850`, 101 subjects): **`-10.78`** (`-22.62` to `+1.06`) with person + day-of-week FE;
    ATUS-style **`-9.37`** (`-22.16` to `+3.43`); excluding `Spring2017` (as the authors do, `n = 7,556`):
    `-10.88` / ATUS-style `-9.64`—the opposite sign, though not significant.
  - Because Seattle's slope barely changes under `year x month` FE (`resid_grav_sd` shifts only from `11.15`
    to `10.80 uGal`), the ATUS models test the same sub-monthly variation. The median gravity range within
    one Seattle recording is `36.9 uGal`, so "per 50 uGal" is a mild extrapolation in both datasets.
- **Ephemeris & alignment (`audit1_results.json`):** `weekday(TUDIARYDATE) == TUDIARYDAY` matches 100%;
  independent PyEphem recomputation agrees to `r = 1.000000` (RMS difference `0.002–0.016 uGal`, max
  `0.055 uGal`) across all four exposures (`V`, `M`, `V24`, `M24`). Positive control Super Bowl Sunday
  registers `+11.4 min` (95% HAC CI `+5.4` to `+17.4 min`). Note that `July 3` and `Dec 31` have `n = 0`
  because BLS does not conduct ATUS interviews on July 4 or Jan 1.
- **Exposure vs the authors' series (`audit6_results.json`):** Correlation with `mean_Total_C` at Seattle /
  Davis / Ingeniero Juárez (mid-hour sampling), raw and [within year-month]: night-mean vertical (`P1`)
  `+0.57 / +0.46 / +0.12` [`+0.12 / +0.13 / +0.10`]; night-mean magnitude (`P1b`) `+0.74 / +0.73 / +0.80`
  [`+0.77 / +0.75 / +0.81`]; 24h vertical (`A_V24`) `-0.42 / -0.45 / +0.15` [`-0.58 / -0.54 / +0.15`]; 24h
  magnitude (`A_M24`) `+0.66 / +0.74 / +0.89` [`+0.81 / +0.84 / +0.90`].
- **Emulator validation (`emulate_results.json`):** Local standard-time calendar days outperformed UTC-3
  days on leave-one-site-out validation (mean LOSO RMSE `3.76` vs `4.28 uGal`; LOSO `r = 0.965` Seattle,
  `0.992` Davis, `0.951` Ingeniero Juárez; on 2020–25 ATUS dates, `r = 0.992` Seattle-equiv and `0.960`
  per-state).
- **Wild block-bootstrap calibration (`sanity_results.json`):** Under `plant = 0` (40 reps), empirical SD,
  HAC SE, and block-surrogate SD agree for `M_night` (emp SD `0.60`, HAC SE `0.62`, null SD `0.61`, null
  median `+0.00`, surrogate false-positive rate `0.050`; `plant = +10` recovers `+9.79` with null median
  `+0.02`) and `M_24h` (emp SD `0.74`, HAC SE `0.74`). The vertical exposures are conservative: HAC SE `0.81`
  vs emp SD `0.70` for `V_night`, `4.30` vs `3.54` for `V_24h`, with no false positives in 40 reps. `V_24h`
  has the least power: a planted `+10` reaches `p < 0.05` in only 5 of 8 reps (surrogate) or 6 of 8 (HAC), so the `A_V24` row
  is the weakest test of the `+10` threshold.
- **Preregistered secondary tests (`results.json`):**
  - `S1` cosinor on lunar elongation: the 29.5-d term has amplitude `1.13 min` (peak-to-trough `2.27 min`;
    `p_hac = 0.003`, `p_date = 0.008`), with latest bedtimes at elongation `329°` (~2.5 days before New
    Moon). The 14.8-d term predicted by a gravity cue is absent: amplitude `0.50 min`, `p_hac = 0.39`.
    Fixed-period versions (`29.53 d` / `14.77 d`) agree: `1.13 min` (`p_hac = 0.003`) and `0.48 min`
    (`p_hac = 0.42`).
  - `S2` gravity with 12 moon-phase bins held fixed: vertical `-0.28` (`-1.86` to `+1.29`), magnitude
    `+0.27` (`-1.51` to `+2.05`) min / 50 uGal.
  - `S4` ages 18–25 (`n = 17,457`): vertical `-3.39` (`-9.80` to `+3.02`), magnitude `+0.95` (`-3.93` to
    `+5.83`) min / 50 uGal.
- **Lag scan & spectrum (`audit_results.json`):** Across lags `-7..+7 d`, max `|t_hac|` is `0.70` (`V`),
  `1.09` (`M`), and `1.07` (`EM`). In the bedtime spectrum the synodic `29.53 d` line stands out
  (`1.13 min`; 1.7% of non-lunar background periods are larger, 3.3% in the local `±25%` band). The
  gravity-specific periods do not: `14.77 d` (`0.49 min`, 45% larger), `13.66 d` ($M_f$, `0.52 min`, 40%
  larger), `27.55 d` (`0.21 min`, 86% larger), `27.32 d` (`0.61 min`, 28% larger).
- **Moon phase (`S3`, same signal as `S1`'s 29.5-d term):** On the preregistered first-evening-sleep
  outcome, Full vs. New Moon shows `-1.95 min` (95% HAC CI `-3.33` to `-0.57`, `p_hac = 0.006`): bedtimes
  run slightly later near New Moon. That is the same sign as the Full-vs-New contrast in the authors' own
  Seattle data (`-11.67 min`, 95% CI `-21.10` to `-2.25`, in the three analyzed cohorts; `-13.43 min` across
  all five; `benchmark_results.json`) at about one-sixth the size, and opposite to the "later before Full
  Moon" pattern in the same group's 2021 paper (Casiraghi et al., *Science Advances*). The estimate keeps
  its sign in every specification, but its magnitude depends on specification: raw BLS weights `-2.06`
  (`p_hac = 0.006`), excluding 2020 `-2.04` (`p_hac = 0.004`), unweighted `-0.97` (`p_hac = 0.048`,
  `p_ym = 0.08`), final-activity bedtime (`n = 245,367`, Section `G`) `-1.07` (95% HAC CI `-2.47` to
  `+0.34`, `p_hac = 0.135`). It is exploratory, one of roughly ten secondary estimates, and is not a gravity
  signature (tidal forcing peaks at both New and Full Moon). Untested alternatives include moonlight and
  lunar-calendar holidays (Easter, Passover, Ramadan, Lunar New Year).

### Scope & Limitations

- **What the data are inconsistent with:** A `+10` to `+25 min / 50 uGal` sub-monthly lunisolar gravity
  delay in the general US population aged 15 and over (`T2b` 95% CI `[-2.25, +1.63]`) and in the national
  ages 18–25 group (`T2b ages 18–25` 95% CI `[-11.49, +3.82]`). The effect in the authors' Seattle
  recordings does not generalize nationally. (`results.json` verdict strings say "refuted" in this narrow
  sense: the CI excludes the threshold.)
- **What is not ruled out:** Geographic subsets matching Seattle/PNW are underpowered (`T1 WA only`,
  `n = 1,291`, 95% CI `[-19.79, +30.57]`; `WA+OR+CA`, `n = 6,535`, 95% CI `[-15.47, +12.43]`). Cross-sectional
  next-day telephone recall (with 15/30-min heaping and right-truncation at `04:00`) cannot rule out small
  (`1–2 min`) objective actigraphy shifts. Additionally, `year x month` fixed effects intentionally remove
  the `~13.6 uGal` annual/seasonal component of the authors' Seattle series (though `benchmark.py` shows
  Seattle's `+23.7 min` slope survives `year x month` FE).
- **Benchmark uncertainty:** The Seattle benchmark is itself imprecise. In the three analyzed cohorts its
  ATUS-style 95% CI (`+8.5` to `+39.0`) lies entirely above the national ATUS intervals (upper bounds `+1.6`
  to `+2.1` for `T2`, `+4.2` for `T1`). Across all five cohorts the CI (`-2.5` to `+30.5`) includes zero and
  overlaps them.
- **Per-state emulator:** `T2b` rests on a 19-term ridge fit to three sites, two of them at nearly the same
  longitude. A Seattle-only fit transfers poorly (RMSE `26` and `63 uGal` at Davis and Ingeniero Juárez,
  against `1.9` at Seattle), so accuracy at other US latitudes and longitudes is untested. `T1` (the
  authors' actual series) and `T2a` (the Seattle-equivalent series applied nationwide) do not depend on
  per-state extrapolation and agree with it.

## Setup & Data

Install dependencies (Python 3.9; `requirements.txt` pins the exact versions that produced the committed
outputs):

    pip install -r requirements.txt

Newer versions also work (checked with Python 3.13, numpy 2.5, pandas 3.0), but `emulate_results.json` then
differs from the committed file in the seventh significant digit, because the emulator's ridge fit is
ill-conditioned.

Download BLS American Time Use Survey 2003–2025 multi-year files (Activity, Respondent, Roster, ATUS-CPS)
from https://www.bls.gov/tus/data/datafiles-0325.htm in a web browser (BLS returns HTTP 403 to bare `curl`)
and unzip each into `raw/act`, `raw/resp`, `raw/rost`, `raw/cps`. For the authors' comparisons (`S5`,
`benchmark.py`, `audit2.py`, `audit3.py`, `emulate.py`, `audit5.py`, `audit6.py`), download
`Data_S1_all_sleepData_Seattle.csv`, `Data_S2_all_sleepData_Tobas.csv`, and
`Data_S4_meanDaily_Gravitational_variation.csv` from `guadarf/Lunar-gravity-sleep` into `data/` or configure
paths via environment variables:

- `ATUS_DATA_DIR` (default: repository directory) — where `atus.pkl`, `exposure.npz`, `emulated.npz`, and `*.json` are read/written
- `ATUS_RAW_DIR` (default: `$ATUS_DATA_DIR/raw`) — unzipped BLS ATUS `.dat` files
- `AUTHORS_GRAVITY_CSV` (default: `$ATUS_DATA_DIR/data/Data_S4_meanDaily_Gravitational_variation.csv`)

## Running

    python3 build.py           # per-state nightly & 24h tidal exposures + atus.pkl (no outcomes)
    python3 analyze.py sanity  # wild-block-bootstrap calibration & planted-effect recovery -> sanity_results.json
    python3 analyze.py real    # analysis -> results.json

## Audit, Benchmark & Plotting Scripts

    python3 audit1.py        # date alignment, event positive controls, PyEphem check -> audit1_results.json
    python3 audit2.py        # physical candidates vs authors' mean_Total_C; spectra -> audit2_results.json
    python3 audit3.py        # solar-event window candidates using authors' timestamps -> audit3_results.json
    python3 emulate.py       # emulator validation (local vs UTC-3 day) + emulated.npz -> emulate_results.json
    python3 audit5.py        # authors'-units tests, block/gshift nulls, lag scan, spectrum, alt. bedtime, S3 check -> audit_results.json
    python3 audit6.py        # night vs 24h exposures against the authors' series, raw and within month -> audit6_results.json
    python3 benchmark.py     # Seattle / Toba-Qom effect sizes (two-way subject x night, HAC, date, subject SEs) -> benchmark_results.json
    python3 plot_results.py  # 3-panel summary figure -> summary.png

`audit2.py`, `audit3.py`, `emulate.py`, `audit6.py`, and `benchmark.py` need only the authors' files, not
ATUS data. `core.py`, `states.py`, and `tides.py` are shared helpers.

## Methodological & Writeup Revisions

Following code/statistical review and a subsequent writeup audit, the pipeline and documentation were
updated and re-run:

1. **Calibrated surrogate null (`core.py`, `analyze.py`, `audit5.py`):** Replaced the per-date synodic-month
   shift null (which froze the 14.77-d spring-neap component of `M`, shifting `null_median` to `-0.62`, and
   destroyed `V`'s seasonal smoothness within months, shrinking `null_sd` by ~42%) with a contiguous
   year-month block-shift null (`[-725, -15] U [15, 725]` d per calendar month) and median-centered two-sided
   p-values.
2. **Cross-day serial correlation & DoF (`core.py`, `analyze.py`, `audit5.py`, `benchmark.py`):** Added
   Driscoll-Kraay / Newey-West HAC SEs (`hac_lags=14`) and `year x month`-clustered SEs alongside lag-0
   date-clustered SEs, finite-sample `(N-1)/(N-K)` DoF scaling, and Student-$t$ critical values. For the
   actigraphy benchmark, where people contribute many nights, the primary intervals are two-way clustered
   by subject and night.
3. **12-hour diurnal aliasing & exposure-correlation erratum (`build.py`, `analyze.py`, `audit6.py`, `PREREGISTRATION.md`):**
   Added unaliased 24-hour full-day exposures (`V24`, `M24`) and centered nightly sampling on local midnight
   via `:30` mid-hour points. `audit6.py` showed that Deviation 1's `-0.42 / -0.43 / +0.19` correlations
   belong to `V24`, while 12h night-mean vertical `V` (`P1`) is weakly positive raw (`+0.57 / +0.46 / +0.12`)
   and near zero within year-month (`+0.12 / +0.13 / +0.10`, median `+0.02` across US states). An erratum is
   appended to `PREREGISTRATION.md`, the `P1` note in `analyze.py` was corrected, and `results.json` was
   regenerated by re-running `analyze.py real`.
4. **ATUS multi-year weights (`build.py`, `audit5.py`):** Normalized annual weights to mean `1.0` within
   each `TUYEAR` (preserving within-year survey weights while preventing 2020–2025's smaller sample sizes
   from receiving 2.5–3× per-person weight), while retaining `w_raw` and unweighted/excluding-2020 checks.
5. **Benchmark, secondary results, figure & audit completeness (`emulate.py`, `audit1-6.py`, `benchmark.py`, `plot_results.py`):**
   Stopped penalizing the ridge intercept, validated both local standard-time and UTC-3 calendar days,
   stored/verified `day0` in `emulated.npz`, added `13.66 d` ($M_f$) and local-band comparisons to the
   spectrum test, added `S3` illumination robustness checks and Seattle Full-vs-New contrast, restored the
   as-preregistered `d3206b3` numbers and missing `S1`/`S2`/`S4`/`29.53 d` results to the README, added
   `summary.png`, persisted all audit outputs to JSON, and removed hardcoded paths/duplicated code.

## License

Code and documentation in this repository are released under the MIT License (see `LICENSE`). The ATUS
microdata (U.S. Bureau of Labor Statistics) and the authors' data files (`guadarf/Lunar-gravity-sleep`) are
not included and remain under their own terms.

## Authorship disclosure

All code and text in this repository was AI generated. This was created for personal interest, and no guarantee of accuracy or correctness is offered or implied.
