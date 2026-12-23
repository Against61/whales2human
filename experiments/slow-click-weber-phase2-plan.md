# Phase-2 Pre-Registered Plan · T-1842 Weber's law vs target steering on grouped male slow clicks

**Status:** Frozen before opening any Phase-2 audio byte.
**Date:** 2026-12-23
**Owner:** `@Against61`
**Track:** `T-2080` ([PR #2080](https://github.com/DenisSergeevitch/whales2human/pull/2080)); parent track [T-1842](https://github.com/DenisSergeevitch/whales2human/pull/1842) (`hunt-weber.md`, corrected in [#1953](https://github.com/DenisSergeevitch/whales2human/pull/1953)).
**Phase-1 record preserved verbatim:** `experiments/slow-click-weber-plan.md` and `experiments/slow_click_weber.py` (commit `0455aff5f`, coverage addendum `a05ac594f`).

---

## 1. Why Phase 2 is needed (what Phase 1 established and why it was underpowered)

Phase 1 (`0455aff5f` + `a05ac594f`) screened and scored `61` held-out recordings (`49` NW Atlantic AEON dates across `AMAR370` 2024–2025 & `AMAR511` 2022; `12` Norwegian Sea `S09` dates). It returned **`INCONCLUSIVE_LOW_SUPPORT`** on male slow clicks (`1` qualifying AEON date, `7` triplets, `6.83%`; `0` qualifying Norway dates under `W = 7`), while **passing the same-array hunting-click benchmark in both oceans**:

- **NW Atlantic (`AEON`):** `hunt_1beat = 1.34%` (`95% [1.09%, 1.66%]`, `22` dates, `2,392` triplets, `m = 0.55 s`, `rho1 = +0.60`, `rho1_detrend = +0.82`); `hunt_t1842 = 2.64%` (`[1.65%, 5.64%]`, `26` dates, `4,479` triplets).
- **Norwegian Sea (`S09`):** `hunt_1beat = 1.95%` (`95% [1.29%, 2.85%]`, `6` dates, `190` triplets, `m = 0.77 s`, `rho1 = +0.52`, `rho1_detrend = +0.72`).
- **Picking precision audit:** `closure = 0.005 ms`, `MAD(t_peak - t_onset25) = 0.34 ms` (AEON) and `0.17 ms` (Norway) — `< 0.01%` of a 5 s slow click.

Diagnostic inspection of Phase-1's 204 extracted tracks revealed **three exact structural defects** that caused 95–100% triplet loss on real slow clickers (unrelated to timing scatter):

1. **Bout-length mismatch (`W = 7` vs 4–6 click male groups):** Real male slow clickers in both oceans (e.g., `AMAR511 2022-12-03` `TR00198` at `6.4 s`; `S09 2023-12-01` `TriA` at `3.9 s`) click in **short groups of 4 to 7 clicks (`3–6` gaps)** separated by `8–35 s` silences (as also noted in Oliveira et al. 2013 `S378O` and `#1681`). Requiring `W = 7` uninterrupted consecutive gaps (`8` clicks with zero pauses and zero missed clicks) dropped `95.0%` of AEON and `100.0%` of Norway slow-click windows, including `0/18` triplets on `TR00198` and `0/43` on `S09 2023-12-01`.
2. **Stage-1 40-second single-click prefix false positives:** Requiring only `>= 3` low-frequency clicks (`400 ms` apart) in 40 s admitted winter `0.2 s` ship/baleen bursts (`12/02`, `01/22`, `02/03`) and `2.8–2.9 s` bouts (`06/03`, `06/12`, `06/22`, `09/10`), leaving too few true `4–7.5 s` slow-click recordings.
3. **Broadband spectral gate (`lf >= 0.55`) on close-range `S09` slow clicks:** On 200 kHz broadband `S09` hydrophones, a close, high-SNR (`SNR = 144.8`) Norwegian male slow clicker (`2023-12-01`, `44` clicks, `3.91 s` median gap) retained broadband energy above 3.5 kHz (`lf = 0.40`) and was misclassified as `OTHER` instead of `SLOW`.

Phase 1's files, manifests, tracks, and `INCONCLUSIVE_LOW_SUPPORT` verdict remain **100% preserved and unmodified**. Phase 2 executes a fresh, pre-registered test on **strictly disjoint, never-opened calendar dates** fixing all three structural defects before touching a single Phase-2 audio byte.

---

## 2. Strictly disjoint Phase-2 recording split (zero overlap with Dev or Phase 1)

### Excluded dates (permanently banned from Phase 2)
- **AEON:** Dev day `2023-07-14` (`AMAR700`) **plus all `49` calendar dates** listed in Phase 1 (`experiments/slow-click-weber-manifest.tsv`: `41` `AMAR370` dates + `8` `AMAR511` dates).
- **WhaleSonic `S09`:** Dev week `2023-12-16` through `2023-12-22` (`7` dates) **plus all `12` calendar dates** listed in Phase 1 (`2023-11-21`, `11-24`, `11-27`, `12-01`, `12-04`, `12-07`, `12-13`, `12-15`, `12-24`, `12-27`, `12-28`, `2024-01-06`).

### Ocean 1 (Primary) · Northwest Atlantic — AEON (`AMAR370` 2024–2025, `AMAR700` 2023, `AMAR511` 2022)
- **Candidate hour pool (zero slow-click or scatter selection):** To avoid scanning empty ocean, we read **only** the recording timestamps (`seconds >= 500`, `whales >= 1`) from the general sperm-whale presence indices (`2022-recordings.csv`, `2023-recordings.csv`, `2024-recordings.csv` from `#2038`, which contain no slow-click labels and no scatter metrics), restricting strictly to **untouched calendar dates** disjoint from Dev and Phase 1.
- **Blind zero-scatter Stage-1 isolated-pulse screen (`120 s` prefix):** For each untouched date (sorted chronologically, up to 6 recordings per date spaced at least 2 hours apart), stream the first `120 s` (`11 MB` FLAC / `23 MB` WAV via HTTP `Range` request) and run the frozen 4-channel TDOA tracker (`min_snr = 5.5`, `closure <= 0.06 ms`, `0.65 s` multipath collapse). A recording passes Stage 1 if **any** TDOA track in the first `120 s` contains:
  - `>= 5` collapsed direct-path events,
  - `>= 4` gaps in `[2.2, 15.0] s` comprising `>= 50%` of track gaps (`frac_slow >= 0.50`),
  - median of those `[2.2, 15.0] s` gaps inside **`[3.5, 9.0] s`**, and
  - track median `lf >= 0.45`.
  - **STRICTLY ZERO SCATTER, JITTER, OR REGULARITY THRESHOLD!**
- **Date caps (at most 1 full 9-min recording per calendar date):**
  - `AMAR370` (2024–2025): up to **`15`** untouched dates,
  - `AMAR700` (2023, excl. `2023-07-14`): up to **`15`** untouched dates,
  - `AMAR511` (2022): up to **`8`** untouched dates.
  - Total AEON Phase-2 target: up to **`38` completely new independent calendar dates** across **three separate deployment years** (plus concurrent hunting whales in those exact same `whales >= 1` recordings serve as the same-array hunting benchmark!).

### Ocean 2 (Independent Replication) · Norwegian Sea / Arctic — WhaleSonic `S09` (`BottomHydrophones/flac`)
- **Candidate pool:** All `33` remaining untouched dates (`2023-11-21` to `2024-01-11` minus `12-16..22` and minus the `12` Phase-1 dates).
- **Blind zero-scatter Stage-1 screen (`43 s` prefix = `20 MB` HTTP Range @ 20 kHz):** Screen up to 6 UTC anchors (`00:00, 04:00, 08:00, 12:00, 16:00, 20:00 UTC`) per untouched date using the frozen `TriA` / `TriB` 3-channel triangle TDOA tracker (`closure <= 2 ms`, `0.65 s` collapse). A recording passes if any non-echo triangle track in the first `43 s` has `>= 4` direct events, `>= 3` gaps in `[2.2, 15.0] s` (`>= 50%` of track gaps), median gap in `[3.5, 9.0] s`, and `med_lf >= 0.25` (**no `0.55` broadband cutoff, zero scatter check!**). Select the first passing file per date, capped at **`12` brand-new untouched Norwegian dates**.

All downloaded Phase-2 files are pinned by exact byte size and SHA-256 in `experiments/slow-click-weber-phase2-manifest.tsv` and kept strictly outside Git.

---

## 3. Acoustic extraction and classification changes (only the 3 fixes above)

- **AEON extraction & TDOA tracking:** **Identical** to Phase 1 (`0455aff5f`), except `SLOW` track classification relaxes `med_lf >= 0.55` -> **`med_lf >= 0.45`** (still requiring non-echo, `n_events >= 10`, `med_gap >= 2.5 s`, and reporting `med_lf >= 0.55` as a sensitivity stratum).
- **`S09` extraction & triangle TDOA tracking:** **Identical** to Phase 1 (`0455aff5f`), except `SLOW` track classification relaxes `med_lf >= 0.55` -> **`med_lf >= 0.25`** (so close high-SNR broadband slow clicks like `2023-12-01` are retained; `med_lf >= 0.55` is reported separately as a sensitivity).

---

## 4. Phase-2 frozen scoring metric (`W = 3` leave-triplet-out + full sensitivity suite)

For each qualifying track with gap sequence `g_0, ..., g_{M-1}`:

1. **Primary `W = 3` (4-click group) leave-triplet-out metric:**
   - For each consecutive triplet `T_i = (g_{i-1}, g_i, g_{i+1})` (`i = 1 .. M-2`):
     - Collect all **other** gaps in the **same track** outside `{i-1, i, i+1}` that lie in the coarse regime band (`[2.5, 12.0] s` for `SLOW`, `[0.20, 2.50] s` for `HUNT`).
     - Require `>= 4` other gaps so the usual gap `m_i = median(other_gaps)` is estimated strictly from **other** clicks of the same whale (`T-1842` rule: *"Judge the length of a gap by others and not by itself"*).
     - **2nd-difference error:** `e_i = g_i - (g_{i-1} + g_{i+1}) / 2`, relative error `u_i = |e_i| / m_i`.
   - **Primary slow-click usual-gap band:** **`3.5 <= m_i <= 8.0 s`** (capturing both `3.8–4.5 s` and `5–7 s` male slow clickers), with mandatory reported strict **`4.5 <= m_i <= 7.5 s`** (`T-1842` verbatim 5–7 s band) and broad **`3.0 <= m_i <= 10.0 s`** strata!
   - **Date-level aggregation:** Pool all qualifying triplets on calendar date `d`; require `>= 3` qualifying triplets on date `d` (at least one 6-click or two 4-click groups) to form `err2_pct(d) = 100 * median(u_i) * 1.4826 / sqrt(1.5)` and `err2_ms(d) = 1000 * median(|e_i|) * 1.4826 / sqrt(1.5)`.
2. **Primary windows & full `floor.py` sensitivity:**
   - **`E_fixed` (Primary fixed-absolute window, ZERO percent cut!):** all 3 triplet gaps in **`[3.0, 9.0] s`**.
   - **Complete fixed-bound sweep (always shown with `%` excluded):** `[0, inf]`, `[2.0, 15.0] s`, `[2.5, 11.0] s`, `[3.0, 9.0] s`, `[3.0, 8.5] s`, `[3.5, 8.0] s`.
   - **`E_fixed_hiSNR` (Amplitude-only quality stratum):** `[3.0, 9.0] s` restricted to `med_snr >= 10.0` (AEON) / `>= 8.0` (S09) and `isolated = 1`.
   - **`E_1beat` (Missing-beat-protected single-beat window):** all 3 triplet gaps in **`[0.60 * m_i, 1.45 * m_i]`** (removes only `~2×` missed clicks and `< 0.6×` split clicks; unbiased across `0.30%–8.00%` verified in `--self-test`).
   - **Window-length sensitivity:** Report **`W = 3` (Primary), `W = 5`, `W = 7`** AND **consecutive log-ratio `err_ratio_pct`** (`W = 2` adjacent pairs) side by side!
   - **Same-array hunting-click benchmark (`E_hunt`):** `HUNT` tracks with `0.35 <= m_i <= 1.65 s`, scored on the **exact same `W = 3` leave-triplet-out formulation** (plus `W = 7`) under `[0, inf]`, `[0.1, 4.0] s`, and `[0.60 m_i, 1.45 m_i]`, yielding `beta_cross` across the ~10× interval jump and comparing `rho1_detrend` directly between slow and hunting clicks.

---

## 5. Exact frozen Phase-2 decision rule

Identical thresholds to Phase 1 (mapped directly to `T-1842`'s verbatim `<= 1/3` vs `1.4%–3.0%` vs `> 3.0%`), with 5,000-resample date-cluster percentile bootstrap (`seed = 20261224`):

1. **Support & instrument-calibration gate (AEON Primary Ocean):**
   - Require `N_dates(E_fixed) >= 10`, `N_dates(E_1beat) >= 10`, `N_dates(E_hunt_1beat) >= 8`, and `1.00% <= E_hunt_1beat <= 3.50%`. Else -> **`INCONCLUSIVE_LOW_SUPPORT`**.
2. **Fixed-window reference selection:**
   - Let `dbl_med` be the date median of slow-track double-gap (`1.7–2.3 ×`) fraction.
   - If `dbl_med < 0.08`, use `E_fixed`; else if `N_dates(E_fixed_hiSNR) >= 8`, use `E_fixed_hiSNR`; else use `E_fixed`. Always report all three (`E_fixed`, `E_fixed_hiSNR`, `E_1beat`).
3. **Primary regime verdict (both `E_1beat` and fixed reference must agree):**
   - **`TARGET_STEERING_OR_COUNTER`** (`<= 0.70%`): `p_1b <= 0.70`, `hi_1b < 1.00`, `p_ref <= 0.70`, `hi_ref < 1.00`.
   - **`WEBER_CONSISTENT`** (`1.40%–3.00%`): `1.40 <= p_1b <= 3.00`, `lo_1b >= 1.00`, `hi_1b <= 3.60`, `1.40 <= p_ref <= 3.00`, `lo_ref >= 1.00`, `hi_ref <= 3.60`.
   - **`LOOSER_THAN_WEBER`** (`> 3.00%`): `p_1b > 3.00`, `lo_1b > 3.00`, `p_ref > 3.00`, `lo_ref > 3.00` (and `E_fixed_hiSNR.median > 3.00` if `N_hiSNR >= 6`).
   - **`INTERMEDIATE`** (`(0.70%, 1.40%)`): `0.70 < p_1b < 1.40`, `lo_1b > 0.70`, `hi_1b < 1.40`, `0.70 < p_ref < 1.40`, `lo_ref > 0.70`, `hi_ref < 1.40`.
   - Otherwise -> **`INCONCLUSIVE_MIXED_OR_WIDE_CI`**.
4. **Independent-ocean replication (WhaleSonic `S09`, Northern Norway):**
   - Require `N_dates(S09, E_1beat) >= 5`; else `UNDERPOWERED_SECOND_OCEAN`.
   - `REPLICATED_CROSS_OCEAN` if `S09` `E_1beat` point estimate falls in the same regime as AEON and 95% CIs overlap; `DIVERGED_CROSS_OCEAN` if `S09` 95% CI lies wholly outside AEON's verdict regime; else `INCONCLUSIVE_SECOND_OCEAN` (or `SECOND_OCEAN_DESCRIPTIVE_ONLY` if AEON is inconclusive).

---

## 6. Synthetic self-test and grouped-bout power calibration (verified before scoring)

Exact `--self-test` results verified on realistic **5-click grouped slow-click bouts (`5` groups × `5` clicks, `18–32 s` silences)** before opening any Phase-2 audio (`python3 -I experiments/slow_click_weber_phase2.py --self-test`, exit code 0):

- **Grouped-bout recovery & unbiasedness (`30` synthetic dates, `0–10%` missed clicks, `walk = 0.0 / 0.5`):**
  - Phase-1 `W = 7` recovered **`0 / 30`** dates across all 36 cells (reproducing the real-world Phase-1 failure in silico).
  - Phase-2 `W = 3` LOO recovered **`28–30 / 30`** dates with unbiased median accuracy across the full range:
    - `true = 0.30%`: `0.26%–0.36%` (`walk = 0.0`), `0.33%` (`walk = 0.5`).
    - `true = 0.66%`: `0.57%–0.68%` (`walk = 0.0`), `0.68%–0.79%` (`walk = 0.5`).
    - `true = 1.05%`: `0.99%–1.15%` (`walk = 0.0`), `1.03%–1.24%` (`walk = 0.5`).
    - `true = 2.00%`: `1.85%–2.05%` (`walk = 0.0`), `1.85%–2.27%` (`walk = 0.5`).
    - `true = 4.50%`: `3.82%–4.86%` (`walk = 0.0`), `4.44%–4.85%` (`walk = 0.5`).
    - `true = 8.00%`: `6.83%–8.04%` (`walk = 0.0`), `7.01%–9.46%` (`walk = 0.5`).
- **Grouped-bout cross-regime `beta_cross` recovery (`25` dates):**
  - Planted `beta = 0.0` -> `0.006` (`[-0.134, 0.079]`); `beta = 0.5` -> `0.442` (`[0.332, 0.542]`); `beta = 1.0` -> `0.935` (`[0.796, 1.037]`).
- **Monte Carlo power on grouped 5-click bouts (`100` studies/scenario, `5%` missed clicks, date log-SD `0.25`):**
  - At `N_dates = 15`: `0.45%` (`100%` correct, `0%` wrong), `0.60%` (`77%`, `0%` wrong), `1.05%` (`24%`, `0%` wrong), `2.00%` (`95%`, `0%` wrong), `4.20%` (`60%`, `0%` wrong).
  - At `N_dates = 25`: `0.45%` (`100%` correct, `0%` wrong), `0.60%` (`93%`, `0%` wrong), `1.05%` (`51%`, `1%` wrong), `2.00%` (`100%`, `0%` wrong), `4.20%` (`74%`, `0%` wrong).
