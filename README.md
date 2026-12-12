# Do Americans go to bed later when lunar gravity is stronger?

*An empirical check of Rodríguez Ferrante et al. ("Sleep timing is associated with lunar gravity", PNAS 2026) using 252,146 sleep diaries from the US American Time Use Survey (2003–2025).*

*(For a dense technical reference, full diagnostic tables, and file-by-file schemas, see [`llms.txt`](llms.txt).)*

![Summary of PNAS 2026 vs ATUS sleep onset results](summary.png)

## The short version

A 2026 *PNAS* study reported that human sleep timing tracks daily changes in the combined gravitational pull of the Moon and Sun. Estimating a linear effect size from the authors' public wrist-actigraphy data (`benchmark.py`), students in the three Seattle cohorts analyzed in the paper fell asleep about **24.5 minutes later** per 50 microgals (uGal) of daily tidal pull (95% CI `+9.9` to `+39.2` min), where 50 uGal is roughly the swing between the highest- and lowest-gravity days of a month.

To see whether an effect of that size shows up in the broader US population, this repository checks **252,146 time-use diaries** collected across all 50 states and DC between 2003 and 2025. Across every national measure that tracks the authors' gravity series, the estimated bedtime shift is close to zero (**between `-0.7` and `-0.1` minutes per 50 uGal**, with 95% confidence intervals inside `-2.4` to `+2.1` minutes). The three-cohort Seattle pattern does not generalize nationally, and it does not appear among US young adults aged 18 to 25 (`-3.8` min, 95% CI `-11.5` to `+3.8`).

---

## Background: what the PNAS data show

The PNAS paper itself does not report a minutes-per-uGal slope, so the benchmark here is re-derived directly from the authors' public files (`guadarf/Lunar-gravity-sleep`, `benchmark_results.json`), with standard errors clustered two ways by person and night:

- **Seattle, three cohorts with at least 10 participants** (`AW2020`, `SS2020`, `SS2024`; 4,212 nights from 90 students): **`+24.5 min / 50 uGal`** (`+9.9` to `+39.2`). Adding the same day-of-week and year-by-month controls used in ATUS leaves it almost unchanged at **`+23.7 min`** (`+8.5` to `+39.0`, `p = 0.003`), and controlling for moonlight gives **`+22.4 min`** (`+6.8` to `+38.0`).
- **Seattle, all five cohorts in the public file** (4,741 nights from 100 students, adding two smaller cohorts of 6 and 7 people): **`+16.0 min`** (`+0.6` to `+31.5`), dropping to **`+14.0 min`** (`-2.5` to `+30.5`, `p = 0.095`) with year-by-month controls. Across all five cohorts, the Seattle estimate is no longer statistically distinguishable from zero once calendar month is controlled for.
- **Toba/Qom communities in Argentina** (7,850 nights from 101 people across seven cohorts): **`-10.8 min / 50 uGal`** (`-22.6` to `+1.1`), or **`-9.4 min`** (`-22.2` to `+3.4`) with year-by-month controls (excluding the nine-person `Spring2017` cohort, as the authors do, gives `-10.9` and `-9.6`). That points in the opposite direction, with wide uncertainty.

Because the three-cohort Seattle effect barely moves when year-by-month fixed effects are added, testing within calendar months in ATUS targets the same day-to-day gravitational variation. (Within a single Seattle recording, the median gravity swing is `36.9 uGal`, so reporting effects "per 50 uGal" is a modest extrapolation in both datasets.)

---

## Testing the claim in the American Time Use Survey

In ATUS, the Census Bureau interviews a nationally representative sample of Americans aged 15 and older about every activity they did from 4:00 a.m. on their diary day to 4:00 a.m. the next morning. Bedtime is defined here as the start of the first sleep episode between 6:00 p.m. and 4:00 a.m. (mean bedtime 10:33 p.m., standard deviation 93 minutes).

A single recalled night per person is much noisier than weeks of wrist actigraphy, and respondents often round to the nearest 15 or 30 minutes. Before testing gravity, `audit1.py` checks whether ATUS diaries still detect known single-night bedtime shifts. They do: on Super Bowl Sunday, Americans report going to bed **`+11.4` minutes later** than on comparable Sundays (95% CI `+5.4` to `+17.4`). With 252,146 diaries across 8,068 dates, random recall noise averages down enough to estimate a national slope to within about `±2` minutes per 50 uGal.

Each model regresses bedtime on tidal gravity while controlling for year-by-month, day of week, federal holidays, state, age, sex, employment status, and household children. Confidence intervals use 14-day Driscoll-Kraay HAC standard errors (which account for correlation across people on the same night and across nearby nights), paired with a month-block permutation null validated by wild block bootstrap (`sanity_results.json`).

### Why several gravity measures are tested (and two preregistration caveats)

Before any ATUS data were downloaded, an analysis plan was written and hashed (`PREREGISTRATION.md`, SHA-256 `ca79023051a53b84e75824c9e96331bc8a4ce5ef07e7a70d25c1c7fd9574ad19`) specifying a primary test (`P1`) based on average upward vertical tidal pull from 6:00 p.m. to 6:00 a.m. local time, with `+10 min / 50 uGal` set as the minimum effect consistent with the Seattle result.

Before any sleep outcomes were computed, comparing physical formulas against the authors' published daily gravity series (`mean_Total_C`, whose computation code is not public) showed that their series did not match simple 24-hour signed vertical tide. The closest standard physical quantity found was the **magnitude** (total length) of the 3D tidal acceleration vector, so `P1b` was appended as Deviation 1. After seeing the results, tests were also added using the authors' actual Seattle CSV values on overlapping 2020–2025 dates (`T1`) and a 19-term tidal emulator trained on their three published sites (`r = 0.95` to `0.99` when predicting a held-out site) to estimate their series for every state and day from 2003 to 2025 (`T2`).

Two caveats about that timeline:
1. **What the hash proves:** Anyone can check the preregistered text with `sed '/^---$/,$d' PREREGISTRATION.md | sed '$d' | sha256sum` (or `shasum -a 256` on macOS). A hash fixes text, not time: the first git commit in this repository (`d3206b3`) already included results, so the repository history cannot independently verify that the plan came first.
2. **Why `P1` does not carry the weight:** A later check (`audit6.py`) showed that averaging signed vertical tide over a 12-hour night aliases the 25.8-hour lunar diurnal tide into a 14.2-day wave that has almost no correlation with the authors' gravity series once calendar month is controlled for (`r = +0.12` in Seattle, median `+0.02` across US states). So `P1`'s zero result neither supports nor undercuts the paper. The tests that actually track the authors' series within each month are `P1b` (`r = +0.75` to `+0.81`), the 24-hour tidal magnitude `A_M24` (`r = +0.81` to `+0.90`), and `T1`/`T2` in the authors' own units.

---

## Main results

Every informative national test lands near zero and excludes `+10 min / 50 uGal`:

| Test | When specified | Diaries (`n`) | Estimate (min / 50 uGal) | 95% HAC CI | `p` (HAC) |
|---|---|---:|---:|---:|---:|
| `P1` 12h vertical tide *(uninformative; see above)* | Preregistered | 252,146 | `-0.32` | `-1.90` to `+1.26` | 0.689 |
| `P1b` 12h tidal vector magnitude | Deviation 1 (pre-outcome) | 252,146 | `-0.41` | `-1.63` to `+0.81` | 0.510 |
| `A_M24` 24h tidal vector magnitude | Post hoc | 252,146 | `-0.71` | `-2.18` to `+0.76` | 0.342 |
| `T2a` emulated Seattle series, applied nationwide | Post hoc | 252,146 | `-0.06` | `-2.21` to `+2.09` | 0.956 |
| `T2b` emulated authors' series, per state | Post hoc | 252,146 | `-0.31` | `-2.25` to `+1.63` | 0.754 |
| `T2b` unweighted | Post hoc | 252,146 | `-0.15` | `-1.52` to `+1.22` | 0.830 |
| `T2b` raw BLS annual weights | Post hoc | 252,146 | `-0.40` | `-2.42` to `+1.61` | 0.693 |
| `T2b` excluding 2020 COVID year | Post hoc | 243,586 | `-0.45` | `-2.42` to `+1.51` | 0.650 |
| `F` final-activity bedtime (excludes evening naps) | Post hoc | 245,367 | `-0.43` | `-2.43` to `+1.57` | 0.675 |
| `T2b` young adults aged 18–25 | Post hoc (`S4` group) | 17,457 | `-3.84` | `-11.49` to `+3.82` | 0.325 |
| `T1` authors' actual Seattle CSV, all states (2020–25) | Post hoc | 47,116 | `-0.46` | `-5.15` to `+4.24` | 0.846 |
| `T1` authors' actual Seattle CSV, WA + OR + CA | Post hoc | 6,535 | `-1.52` | `-15.47` to `+12.43` | 0.828 |
| `T1` authors' actual Seattle CSV, WA only | Post hoc | 1,291 | `+5.39` | `-19.79` to `+30.57` | 0.671 |

Other preregistered and diagnostic estimates (`results.json`):
- **As originally run in commit `d3206b3`** (before code-review fixes to the permutation null, multi-year weight normalization, and HAC standard errors): `P1` was `-0.37` (date-clustered 95% CI `-2.01` to `+1.26`, `p_surr = 0.451`) and `P1b` was `-0.52` (`-1.77` to `+0.74`, `p_surr = 0.594`).
- **Remaining preregistered secondary tests:** Holding moon phase fixed in 12 bins (`S2`) gives `-0.28` (`-1.86` to `+1.29`) for vertical tide and `+0.27` (`-1.51` to `+2.05`) for magnitude. Restricting `P1` and `P1b` to ages 18–25 (`S4`, `n = 17,457`) gives `-3.39` (`-9.80` to `+3.02`) and `+0.95` (`-3.93` to `+5.83`). The 24-hour signed vertical mean (`A_V24`) has very little within-month variation (`SD = 8.0 uGal`, making it the lowest-powered test in `sanity_results.json`) and gives `+1.09` (`-7.32` to `+9.50`).
- **Lag scan:** Shifting the gravity calendar backward or forward by up to 7 days also turns up nothing (`max |t| = 1.07` on `T2b`, largest effect `+1.05` min; Panel B).

### Moon phase vs. gravity (`S1` and `S3`)

Tidal forcing peaks **twice** every lunar month, at both New Moon and Full Moon (every 14.77 days). Moonlight peaks **once** per lunar month, at Full Moon (every 29.53 days).

In ATUS, the 14.8-day gravity rhythm is absent (amplitude `0.50` min, `p = 0.39`), as are the other gravity-specific periods at `13.66`, `27.32`, and `27.55` days (Panel C).

There is, however, a small 29.5-day monthly cycle (`1.13` min amplitude, or `2.27` min peak-to-trough, `p = 0.003`; larger than 96.7% of nearby non-lunar periods). Comparing Full Moon directly to New Moon (`S3`), Americans report going to bed **`-1.95` minutes earlier at Full Moon** (95% CI `-3.33` to `-0.57`, `p = 0.006`), meaning slightly later bedtimes near New Moon. That is the same direction seen in the authors' Seattle dataset (`-11.7` min Full vs. New, 95% CI `-21.1` to `-2.3` in the three analyzed cohorts; `-13.4` min, `-23.8` to `-3.0` across all five), at about one-sixth the size, and opposite to the "later before Full Moon" pattern in the same research group's 2021 *Science Advances* paper.

How much weight to put on a 1-to-2-minute monthly cycle in ATUS is unclear. Its sign stays negative in every specification, and it changes very little under raw BLS weights (`-2.06` min, `p = 0.006`) or when 2020 is excluded (`-2.04` min, `p = 0.004`), but it drops in half when survey weights are removed (`-0.97` min, `p = 0.048`, or `p = 0.08` clustered by month) or when evening naps are excluded by taking the final sleep episode of the diary day (`-1.07` min, 95% CI `-2.47` to `+0.34`, `p = 0.135`). It is also one of roughly ten exploratory secondary estimates. Either way, a once-a-month cycle is not a tidal-gravity signature, and untested alternatives include moonlight and lunar-calendar holidays (Easter, Passover, Ramadan, Lunar New Year).

---

## What this does and does not show

- **What the data are inconsistent with:** A sub-monthly tidal-gravity delay of 10 to 25 minutes per 50 uGal in the general US population aged 15+ (`T2b` 95% CI `-2.25` to `+1.63`) or among US 18-to-25-year-olds as a group (`-11.49` to `+3.82`).
- **What is not ruled out:**
  - *A Seattle-specific effect:* ATUS has only 1,291 Washington diaries on the 2020–2025 dates in the authors' file, leaving a very wide confidence interval (`-19.8` to `+30.6` min).
  - *Uncertainty in the Seattle benchmark itself:* In the three Seattle cohorts analyzed by the paper, the ATUS-style 95% CI (`+8.5` to `+39.0`) sits entirely above the national ATUS intervals. Across all five Seattle cohorts in the public file, however, the interval (`-2.5` to `+30.5`) includes zero and overlaps the ATUS estimates.
  - *Very small shifts:* Self-reported phone diaries with 15- and 30-minute rounding (and a 4:00 a.m. diary cutoff) cannot rule out a 1-to-2-minute biological effect that wrist actigraphy might detect.
  - *Seasonal variation:* Year-by-month fixed effects deliberately strip out the `~13.6 uGal` annual cycle in the authors' series so seasons do not confound lunar cycles (though the three-cohort Seattle slope survives those same monthly controls).
  - *Emulator extrapolation:* `T2b` fits 19 tidal terms to three cities (two at nearly the same longitude) and projects them across US states. A fit trained on Seattle alone transfers poorly to other latitudes, so `T2b` should be read alongside `T1` (the authors' raw CSV) and `T2a` (Seattle-equivalent applied nationwide), which do not extrapolate across latitudes and give the same zero result.

---

## Reproducing the analysis

1. **Install dependencies** (Python 3.9; `requirements.txt` pins the exact versions that produced the committed outputs; newer versions such as Python 3.13, numpy 2.5, and pandas 3.0 also work, differing only in the seventh significant digit of `emulate_results.json` because the ridge fit is ill-conditioned):

       pip install -r requirements.txt

2. **Download the public data:**
   - **ATUS 2003–2025 multi-year microdata:** From https://www.bls.gov/tus/data/datafiles-0325.htm, download the Activity, Respondent, Roster, and ATUS-CPS zip files in a web browser (BLS blocks bare `curl` requests with HTTP 403) and unzip them into `raw/act`, `raw/resp`, `raw/rost`, and `raw/cps`.
   - **PNAS authors' public files:** From `guadarf/Lunar-gravity-sleep` on GitHub, place `Data_S1_all_sleepData_Seattle.csv`, `Data_S2_all_sleepData_Tobas.csv`, and `Data_S4_meanDaily_Gravitational_variation.csv` into `data/`.
   - *(Optional environment variables `ATUS_DATA_DIR`, `ATUS_RAW_DIR`, and `AUTHORS_GRAVITY_CSV` override default paths.)*

3. **Run the pipeline:**

       python3 build.py           # build tidal exposures (exposure.npz) and ATUS table (atus.pkl)
       python3 emulate.py         # fit & validate emulator of authors' gravity series (emulated.npz)
       python3 analyze.py sanity  # block-bootstrap calibration & planted-effect recovery -> sanity_results.json
       python3 analyze.py real    # main & secondary ATUS tests -> results.json
       python3 benchmark.py       # re-derive Seattle & Toba/Qom benchmarks -> benchmark_results.json
       python3 audit1.py          # date alignment, Super Bowl check, PyEphem check -> audit1_results.json
       python3 audit2.py          # candidate physical formulas vs authors' series -> audit2_results.json
       python3 audit3.py          # dusk/dawn window checks -> audit3_results.json
       python3 audit5.py          # authors'-units tests, lag scan, spectrum, nap & S3 checks -> audit_results.json
       python3 audit6.py          # night vs 24h exposure correlations -> audit6_results.json
       python3 plot_results.py    # regenerate summary.png

`audit2.py`, `audit3.py`, `emulate.py`, `audit6.py`, and `benchmark.py` only require the three CSVs from the authors' repository and can be run without downloading ATUS.

---

## License

Code and documentation in this repository are released under the MIT License (see [`LICENSE`](LICENSE)). The ATUS microdata (U.S. Bureau of Labor Statistics) and the authors' data files (`guadarf/Lunar-gravity-sleep`) are not included and remain under their own terms.

## Authorship disclosure

All code and text in this repository was AI generated. This was created for personal interest, and no guarantee of accuracy or correctness is offered or implied.
