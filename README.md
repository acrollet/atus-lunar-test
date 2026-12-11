# ATUS test of "Sleep timing is associated with lunar gravity" (PNAS 2026)

PREREGISTRATION.md was written and hashed (SHA-256 ca790230...ad19, 12:47 UTC 11 Dec 2026) before any
ATUS data were downloaded. Deviation 1 (exposure definition) was appended before any outcome was computed.

Data: BLS American Time Use Survey 2003-2025 multi-year files (Activity, Respondent, Roster, ATUS-CPS),
https://www.bls.gov/tus/data/datafiles-0325.htm. Unzip each into raw/act, raw/resp, raw/rost, raw/cps.

    python3 build.py           # per-state nightly tidal exposures + analysis file (no outcomes)
    python3 analyze.py sanity  # planted-effect recovery on shuffled outcomes
    python3 analyze.py real    # preregistered analysis -> results.json

tides.py: Meeus low-precision Moon/Sun ephemeris + rigid-Earth tidal acceleration (vertical and vector
magnitude). State locations are approximate population centres; the tidal time course varies little
within a state.

## Audit (post hoc)
    python3 audit1.py   # date alignment, event positive controls, PyEphem recomputation of exposures
    python3 audit2.py   # attempts to reproduce the authors' gravity series; spectra
    python3 audit3.py   # window-based candidates using the authors' dusk/dawn timestamps
    python3 emulate.py  # emulator of the authors' series + per-state series (emulated.npz)
    python3 audit5.py   # tests in the authors' units, global-shift null, lag scan, spectrum, alt. bedtime
core.py / states.py are shared helpers. audit_results.json holds the audit numbers.
Paths inside the scripts point at /home/claude/atus and the cloned authors' repo; edit to suit.
