# Pre-scoring Stage-1 Coverage Addendum (T-2080)

**Date:** 2026-12-23 (recorded and committed **before** downloading, decoding, or scoring any full held-out recording; zero inter-click intervals, scatter metrics, or outcomes have been examined).
**Frozen plan & scorer preserved verbatim:** commit `0455aff5f` (`experiments/slow-click-weber-plan.md` and `experiments/slow_click_weber.py` are completely unmodified).

## Coverage shortfall detected at Stage-1 presence screen

Running the initial sparse Stage-1 zero-scatter presence screen (`0455aff5f`: `step_days = 3` on `AMAR370`, `step_days = 6` on `AMAR511`, `hf >= 15` hunting threshold) yielded:

- **WhaleSonic `S09` (Norwegian Sea):** `12 / 12` untouched dates reached (target met).
- **AEON `AMAR370` (2024–2025):** `11 / 30` slow-click dates (`lf >= 3` in 40 s) and `2` hunting-active dates (`hf >= 15`: `2024-10-12` and `2024-06-29`).
- **AEON `AMAR511` (2022–2023):** `2 / 12` slow-click dates (`lf >= 3` in 31 s).

Because `13` screened AEON slow-click dates and `2` screened AEON hunting dates sit right at or below the frozen Section 5.1 support floor (`N_dates(E_fixed) >= 10`, `N_dates(E_1beat) >= 10`, `N_dates(E_hunt_1beat) >= 8`), downloading only those 14 AEON files would risk an uninformative `INCONCLUSIVE_LOW_SUPPORT` result strictly from sparse calendar subsampling (`0.015%` of deployment hours).

## Pre-scoring Stage-1 grid expansion (zero outcome leakage)

Keeping all `26` already-screened recordings intact and leaving every acoustic detector, tracker, scoring metric, and decision rule in `0455aff5f` unchanged, we expand **only** the Stage-1 zero-scatter presence grid on AEON before downloading any full held-out file:

1. **`AMAR370` (2024–2025):** Screen remaining calendar dates (`index % 3 != 0`, 249 dates) at the exact same 4 UTC anchor hours (`00, 06, 12, 18 UTC`, 4 MB prefix) with the exact same zero-scatter slow-click presence rule (`>= 3` coherent LF pulses separated by `>= 400 ms`), stopping at the original cap of **30 distinct `AMAR370` slow-click dates**. For the same-array hunting benchmark, relax only the Stage-1 prefix hunting count threshold from `hf >= 15` to **`hf >= 6`** coherent HF pulses (`lf < 0.50`) in the 40 s prefix (capped at 12 extra hunting-only dates disjoint from slow-click dates, matching the original 12-date cap).
2. **`AMAR511` (2022–2023):** Screen remaining dates (`step_days = 2` on `2022-05-01` to `2023-02-10`, skipping already-screened dates) at the exact same 4 UTC anchor hours (6 MB prefix) with the exact same `lf >= 3` rule, stopping at the original cap of **12 distinct `AMAR511` slow-click dates**.
3. **`S09` (Norwegian Sea):** Unchanged (`12` distinct untouched dates already selected).
