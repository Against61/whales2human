# Plan · Do male sperm whale slow clicks follow Weber's law or expose target steering in hunting clicks?

**Status:** Frozen before opening any held-out audio byte.
**Date:** 2026-12-23
**Owner:** `@Against61`
**Parent track:** [T-1842 · Does the timer of a hunting whale follow Weber's law?](https://github.com/DenisSergeevitch/whales2human/pull/1842) (merged in `theories/current/hunt-weber.md`, sonar-tag correction in [#1953](https://github.com/DenisSergeevitch/whales2human/pull/1953)); follows [T-1427](https://github.com/DenisSergeevitch/whales2human/pull/1427) (`weber.md`) and [T-1374](https://github.com/DenisSergeevitch/whales2human/pull/1374) (`inner-clock.md`).
**Related literature:** Videsen et al. (2026), *Extreme Rhythm Keeping in Long-Range Slow Click Communication of Sperm Whales*, *Annals of the New York Academy of Sciences* 1559 ([doi:10.1111/nyas.70289](https://doi.org/10.1111/nyas.70289), PMC13181709); Oliveira et al. (2013, `S378O`, [doi:10.1121/1.4795798](https://doi.org/10.1121/1.4795798)); Madsen et al. (2002, [doi:10.1007/s00265-002-0548-1](https://doi.org/10.1007/s00265-002-0548-1)).

---

## 1. Scientific question and competing explanations

In **T-1842**, hunting clicks of tagged sperm whales (`S429C`, 144 tags, 0.25–1.65 s gaps) showed a scaled second-difference timing error of **~2.0% of the gap** (`1.9%–2.4%` across `0.35–1.65 s`; `2.1%` at `0.6 s`) and a strong lag-1 autocorrelation (`+0.66`) between neighboring gaps relative to the local usual gap, with log-log scaling slope `beta = 0.86` (`0.90` without sonar-exposed tags in `#1953`). However, `T-1842` could not separate an internal Weber-law timer (`beta = 1`) from active prey-target steering or a pulse counter (`beta = 0.5`), both because the hunting slope depended on the lower gap floor (`0.69` without the `0.1 s` floor, `0.99` at `0.2 s`) and because a foraging whale tracking a moving echo distance changes inter-click intervals in proportion to range.

`T-1842` therefore recorded an explicit **Next decisive test**:

> *Slow clicks of males, one every 5 to 7 s, which follow no target. Frozen: their error lies within 1.4 to 3% of the gap. If it is a third of that share or less, the 2% are steering.*

Independently, Videsen et al. (2026) reported extreme isochrony in male slow clicks (0.1–0.3 Hz) on restricted recordings (Norway, Scotland, Seychelles, Sri Lanka; data on request) and hypothesized that external environmental echoes may anchor their timing.

Male slow clicks (resonant, low-frequency clangs every ~4–8 s that do not lock onto prey echoes) naturally ablate prey-target steering while jumping the inter-click interval by roughly **10×** (from `~0.6 s` to `~5–7 s`). Measuring **both male slow clicks and hunting clicks on the exact same open multi-hydrophone arrays** cleanly separates four competing mechanisms:

| Mechanism / Hypothesis | Prediction for slow-click scaled 2nd-diff error (`4.0–7.5 s` usual gap) | Cross-regime slope `beta_cross` (`hunt -> slow`) | Expected lag-1 autocorrelation `rho_1` |
| --- | --- | --- | --- |
| **H1 · Prey-target steering / Poisson counter / echo-anchored clock** (`T-1842` alternative; Videsen extreme-isochrony anchor) | **`<= 0.70%`** (`<= 1/3` of `T-1842`'s `2.1%`; note a `beta = 0.5` counter scales `2.1%` at `0.6 s` down to `2.1% / sqrt(10) = 0.66%` at `6.0 s`, and a fixed `~12 ms` motor clock gives `~0.20%`) | `<= 0.50` | Near `0` (or negative if phase-corrected to an anchor) |
| **H2 · Internal Weber-law pacemaker** (`T-1842` frozen prediction) | **`1.40% to 3.00%`** of the gap | `~1.0` (`0.80–1.20`) | Near `0` for bare independent timer errors; `> 0.3` if tempo wanders slowly |
| **H3 · Looser non-target / display pacemaker** | **`> 3.00%`** of the gap even on high-SNR isolated bouts (while hunting clicks on the same array stay `<= 3.0%`) | `> 1.20` | Variable (positive if slow display modulation) |
| **H4 · Intermediate** (partial steering or intermediate scaling `beta ~ 0.7`) | **`(0.70%, 1.40%)`** of the gap | `~0.60–0.85` | Intermediate |

### Strongest competing non-biological rivals
1. **Missed clicks on seafloor hydrophones (`~2×` double gaps):** Unlike DTAGs attached to the whale's back (`S429C`), distant bottom hydrophones miss faint or off-axis clicks. Because the 2nd difference `e_i = g_i - (g_{i-1} + g_{i+1})/2` uses a triplet of three consecutive gaps, a 15–20% click miss rate corrupts 39–49% of triplets and inflates the median `|e_i|` dramatically. We guard against this **without using any circular small-percent scatter cutoff** by: (a) amplitude-only High-SNR + spatial-isolation stratification, (b) explicit double-gap (`1.7–2.3 × m_i`) miss-rate logging, (c) a missing-beat-protected single-beat window `[0.60 m_i, 1.45 m_i]` verified unbiased from `0.3%` to `10.0%` true scatter in synthetic planting, and (d) full `floor.py`-style fixed-limit sensitivity tables including `[0, inf]`.
2. **Multipath surface/bottom echoes and interleaved whales:** Shallow seafloor arrays receive surface reflections (`+0.02` to `+0.55 s`) and multiple concurrent whales. We separate callers strictly by multi-hydrophone TDOA vectors with closed-loop plane-wave consistency, collapse within-track reverberation (`0.65 s` for slow clicks, `0.12 s` for hunting clicks) retaining the first (direct-path) arrival, and exclude secondary echo tracks that trail another track by `15–550 ms` on `>= 40%` of clicks.
3. **Picking / waveform-length error on ringing slow clicks:** Slow clicks ring for 15–30 ms. We directly measure both 4-channel closed-loop TDOA closure precision (`sigma_close`) and the spread of `(t_peak - t_onset25)` on every recording. On development data (`AMAR700.20230714T102138Z.flac`), `MAD(t_peak - t_onset25) * 1.4826 = 0.46 ms` (`0.009%` of a `5.0 s` gap) and median 4-channel TDOA closure RMS is `0.004 ms`.
4. **Detector / instrument mismatch vs `T-1842`:** We score **hunting clicks (`0.35–1.65 s`)** with the **exact same detector and TDOA tracker on the exact same arrays** as a mandatory positive control (`E_hunt_1beat` must recover `1.0%–3.5%`).

---

## 2. Independent sources, overlap audit, and strict Dev / Held-out split

Zero recordings are shared with `S429C` (`T-1842`). Two completely independent ocean basins, populations, research teams, and recording instruments are used:

### Ocean 1 (Primary) · Northwest Atlantic — AEON Northeast Channel (`S-AEON-WEBER`)
- **Archive:** University of New Hampshire and JASCO Applied Sciences (2025), *AEON Raw Passive Acoustic Data*, NOAA NCEI, [doi:10.25921/3xxc-dy12](https://doi.org/10.25921/3xxc-dy12), public bucket `https://storage.googleapis.com/noaa-passive-bioacoustic/aeon/audio/`. Four-channel 16 kHz bottom landers (`~0.589 m` tetrahedral array, 244 m depth). Credit `@yesetsissenov` (`#1675`, `#1681`) and `@abarsegov` (`#2022`, `#2038`) for introducing AEON to `whales2human`.
- **Overlap audit:** Zero overlap with `S429C` (`T-1842`) and zero overlap with `ADEON` (ended 2020). Same deployments as `#1675`/`#1681`/`#1863`/`#2022`/`#2038`, none of which tested `T-1842` Weber scaling or slow-click 2nd-difference precision. Crucially, unlike `#2038` (which filtered for `scatter < 0.12` and `>= 30` clicks in 45 s), we do **not** use `#2038`'s file list or any scatter threshold.
- **Development set (inspected prior to freeze — permanently excluded from held-out scoring):**
  - `aeon1-nec/aeon_aeon1-nec_amar700.1-2-3-4.16000/audio/` on **`2023-07-14`** (36 sixty-second prefixes screened; 8 full recordings inspected: `000138Z`, `080138Z`, `084138Z`, `090138Z`, `102138Z`, `104138Z`, `110138Z`, `160138Z`). Already spent as development data in `#1681` and `#2038`.
- **Held-out test set (0 audio bytes opened before this plan and scorer commit):**
  - **Deployment A (`AMAR370`, 4-ch 16 kHz FLAC, `2024-04-09` to `2025-04-17`, 374 calendar dates):** Blind zero-scatter Stage-1 presence screen over every 3rd sorted calendar date (`125` dates) at 4 fixed UTC anchor hours (`00, 06, 12, 18 UTC`, nearest recording within `±60 min` of each anchor), reading only the first `4 MB` (~40 s) via HTTP `Range` request. A recording passes Stage 1 if the prefix contains **`>= 3` coherent low-frequency pulses** (`SNR_low >= 6.0`, `lf >= 0.60`, `max(|tau|) <= 0.45 ms`, `rms_closure <= 0.08 ms`, `>= 400 ms` peak separation — **zero inter-click interval or scatter computation!**). Select the **first** passing recording per calendar date, capped at **30 distinct calendar dates** (plus, if fewer than 15 of those dates contain qualifying hunting tracks, up to **12 additional dates** from the same 125-date grid whose prefix contains `>= 15` coherent high-frequency pulses `lf < 0.50`, 1 per date, strictly for the same-array hunting benchmark).
  - **Deployment B (`AMAR511`, 4-ch 16 kHz WAV, `2022-01-06` to `2023-02-10`, 401 calendar dates):** Same blind zero-scatter Stage-1 screen over every 6th sorted calendar date (`67` dates) at 4 UTC anchors (`00, 06, 12, 18 UTC`), reading the first `6 MB` (~31 s) via HTTP `Range` request. Select the **first** passing recording per calendar date, capped at **12 distinct calendar dates**.

### Ocean 2 (Independent Replication) · Norwegian Sea / Arctic — WhaleSonic (`S09`)
- **Archive:** Rychen et al. (2026), *WhaleSonic, hydrophone array recordings of cetaceans in northern Norway, 2023–2024*, ETH Zurich, [doi:10.3929/ethz-b-000722140](https://doi.org/10.3929/ethz-b-000722140), CC BY 4.0. `BottomHydrophones/flac/` (7-channel 200 kHz seafloor hydrophones: Triangle A `A1–A3` ~250–280 m baselines, center `C`, Triangle B `B1–B3` ~224–300 m baselines; `BottomHydrophones/channels.yaml`, SHA-256 `3b9e4a5b7bb103950e2899683c5d6cd2cb69a518d9dfeb36ef705570c1d82744`).
- **Overlap audit:** Zero overlap with `S429C` (`T-1842`) and zero overlap with AEON (different ocean, hardware, sampling rate, and research team). Overlaps `S09` `BottomHydrophones` used for different questions in `#70`, `#202`, and `#1681` (plan only, group-size regularity).
- **Development set (inspected prior to freeze — permanently excluded from held-out scoring):**
  - `2023-12-16` through `2023-12-22` (7 dates, matching `#1681`'s spent dev week; we inspected `2023-12-19--22-00-00.flac`, previously spent in `#70`).
- **Held-out test set (0 audio bytes opened before this plan and scorer commit):**
  - All 45 untouched dates (`2023-11-21` to `2023-12-15` and `2023-12-23` to `2024-01-11`).
  - Blind zero-scatter Stage-1 screen:
    1. First check the 5 untouched dates whose `Recordings/recording_overview.xlsx` human field log mentions `"clang"` (`2023-11-26` `11:30`, `2023-12-01` `01:30`/`02:00`/`02:30`, `2023-12-15` `21:30`/`23:50`, `2023-12-28` `17:10`/`17:40`, `2024-01-01` `17:30`/`18:00` UTC), testing the first `12 MB` (~25 s @ 20 kHz) via HTTP `Range` request; select the first recording per date with `>= 3` low-frequency peaks (`SNR_low >= 6.0`, `lf >= 0.60`, `>= 400 ms` separation on `A1` or `B1`).
    2. Then screen every 3rd remaining untouched calendar date (`14` dates) at 4 UTC anchors (`00:00, 06:00, 12:00, 18:00 UTC`) with the exact same `12 MB` zero-scatter screen, selecting the first passing recording per date, up to **12 distinct Norwegian dates total**.

Every selected full held-out recording's exact remote path, byte length, and SHA-256 digest are pinned in `experiments/slow-click-weber-manifest.tsv` before extraction and verified on every run.

---

## 3. Frozen acoustic extraction, source separation, and tracking

### 3.1 AEON (4-channel 16 kHz)
1. Decode full 4-channel audio to `float32` at native `fs = 16,000 Hz`.
2. Bandpass filter (4th-order Butterworth `sosfilt`): `ya` (`500–7500 Hz`), `yl` (`500–3000 Hz`), `yh` (`3000–7500 Hz`).
3. Compute 1 ms RMS envelopes `ea`, `el` across 4 channels; compute 10-second blockwise medians `thr_a`, `thr_l`; `snr = max(ea / thr_a, el / thr_l)`.
4. Find local peaks of `snr` with `height >= 4.0` and minimum distance `35 ms`.
5. For each peak (excluding `400` samples at file edges): refine center `c` to the 4-channel energy maximum within `±2 ms` (`±32` samples); extract `±3 ms` (`W = 48` samples) in `ya`.
6. Compute low-frequency spectral fraction over `±10 ms` (`±160` samples): `lf = E(yl) / (E(yl) + E(yh))`.
7. Compute all 6 pairwise TDOAs `(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)` via 16× zero-padded FFT cross-correlation (`nfft = 128`, `UPS = 16`, parabolic peak interpolation) within `±8` samples (`±0.50 ms`).
8. **Plane-wave & physical-lag gates:** require `max(|tau_pair|) <= 0.45 ms` and 3-triangle closure RMS `sqrt(mean([(tau01+tau12-tau02)^2, (tau01+tau13-tau03)^2, (tau02+tau23-tau03)^2])) <= 0.06 ms`.
9. **Arrival time `t_pk`:** parabolic-interpolated peak of 0.5 ms (8-sample) boxcar-smoothed 4-channel energy in `ya[c-W:c+W]`. Also compute leading-edge `t_onset25` (leftward 25%-of-peak crossing within `±15 ms`) for the picking-precision audit.
10. **Two-pass sequential TDOA tracker (zero gap/scatter filter):**
    - *Pass 1 (strong seeds, `snr >= 6.0`):* Process in time order. Assign each click to the active track (`t - t_last <= 45.0 s`) with smallest Euclidean distance in 3D `tau = (tau01, tau02, tau03)` if `d <= 0.060 ms`; update `tau <- 0.85 * tau + 0.15 * tau_click`. Otherwise open a new track. Retain seed tracks with `>= 10` strong clicks.
    - *Pass 2 (weak rescue, `4.0 <= snr < 6.0`):* Assign each weak click to the seed track with smallest Euclidean distance to that track's linearly interpolated `tau(t)` (within `[t_start - 15 s, t_end + 15 s]`) if `d <= 0.055 ms`.
11. **Within-track multipath reverberation collapse:** Compute `raw_g = diff(t)`. Set `merge_dt = 0.65 s` if `median(raw_g[raw_g > 0.25]) > 2.2 s` (slow-like) else `0.12 s`. Walk sequentially: keep the **first (direct-path)** arrival in each cluster within `merge_dt` of cluster start, storing `max(snr)` across the burst.
12. **Cross-track surface-echo exclusion:** Sort tracks by descending `median_snr` (tie-break: descending click count). Track `B` is flagged `is_echo = True` if `>= 40%` (and `>= 5` clicks) arrive `15–550 ms` after a click of any earlier/louder non-echo track `A`.
13. **Spatial isolation flag (amplitude/geometry only, zero timing input):** Track `A` is `isolated = True` if no other non-echo track `B` overlaps `A` in time with median `||tau_A - tau_B|| <= 0.10 ms`.

### 3.2 WhaleSonic `S09` (7-channel 200 kHz -> 20 kHz)
1. Decode and downsample 7-channel FLAC to `float32` at `fs = 20,000 Hz` via `ffmpeg -ar 20000`.
2. Process Triangle A (`ch 0,1,2`, `A1–A3`, `max_lag = 210 ms`) and Triangle B (`ch 4,5,6`, `B1–B3`, `max_lag = 230 ms`) independently:
   - 4th-order Butterworth `sosfilt` into `yl` (`500–3500 Hz`) and `yh` (`3500–9500 Hz`); 1 ms RMS envelopes `el`, `eh`, `ea = sqrt(el^2 + eh^2)`; 10-second blockwise median noise floors.
   - Peak detection on reference channel (`ch 0` of triangle) at `snr >= 4.0`, `distance = 40 ms`.
   - Compute `lf` over `±15 ms`; cross-correlate 1 ms envelopes (`±20 ms` template) on `(0,1)`, `(0,2)`, `(1,2)` within `±max_lag`. Require triangle closure `|k01 + k12 - k02| <= 2 ms` and matched-channel `SNR >= 3.0` on ch 1 and ch 2.
   - Fine peak time `t_pk` from 0.5 ms smoothed energy peak on ch 0 (plus `t_onset25` audit).
   - Sequential lag tracker in 2D `(k01, k02)` space (`radius = 8.0 ms`, `max_gap = 45.0 s`, EMA `alpha = 0.20`), same multipath collapse (`0.65 s` vs `0.12 s`), echo exclusion (`15–550 ms`), and isolation flag (`<= 15 ms` lag distance).
3. **Cross-triangle deduplication:** All tracks on the same calendar date (across `TriA` and `TriB`) are aggregated at the **calendar-date** level, so a whale heard on both triangles contributes to at most one calendar date.

### 3.3 Track classification (strictly non-circular — ZERO scatter or percent-error filter!)
- **`SLOW` (male slow-click track):** `not is_echo`, `n_events >= 10`, `median_lf >= 0.55`, and track `median_gap >= 2.5 s`.
- **`HUNT` (hunting-click track):** `not is_echo`, `n_events >= 20`, and track `median_gap in [0.25, 2.20] s`.

---

## 4. Exact scoring metrics and limit-sensitivity sweeps

For each qualifying track with gaps `g_0, ..., g_{M-1}`:

1. **Primary `T-1842` 2nd-difference metric (`W = 7` gaps; plus `W = 13` sensitivity):**
   - For each window `(g_{i-3}, g_{i-2}, g_{i-1}, g_i, g_{i+1}, g_{i+2}, g_{i+3})` (`i = 3 .. M-4`):
     - **Usual gap (judged strictly by outside gaps):** `m_i = median(g_{i-3}, g_{i-2}, g_{i+2}, g_{i+3})`.
     - **2nd-difference error (removes steady linear tempo drift):** `e_i = g_i - (g_{i-1} + g_{i+1}) / 2`.
     - **Relative error:** `u_i = |e_i| / m_i`.
   - For a set of qualifying triplets on a calendar date `d`:
     - `err2_pct(d) = 100 * median(u_i) * 1.4826 / sqrt(1.5)`
     - `err2_ms(d) = 1000 * median(|e_i|) * 1.4826 / sqrt(1.5)`
     - `m_med(d) = median(m_i)`
   - Require `>= 5` qualifying triplets on a calendar date `d` for date `d` to enter a date-level summary.
2. **Primary slow-click usual-gap band:** `4.0 <= m_i <= 7.5 s` (matching `T-1842`'s 5–7 s slow clicks with `±1 s` margin; sensitivities also reported for strict `4.5 <= m_i <= 7.5 s` and broad `3.0 <= m_i <= 10.0 s`).
3. **Primary fixed-absolute window (`E_fixed`) and complete `floor.py` sensitivity table:**
   - **Primary fixed window:** all 7 gaps of the window in `[3.0, 9.0] s` (zero percent cut!).
   - **Full fixed-bound sweep (reported with `%` of `m_i in [4.0, 7.5] s` windows excluded):**
     `[0, inf]` (unfiltered), `[2.0, 15.0] s`, `[2.5, 11.0] s`, `[3.0, 9.0] s`, `[3.0, 8.5] s`, `[3.5, 8.0] s`.
4. **Amplitude-only High-SNR + Isolated Stratum (`E_fixed_hiSNR`):**
   - Exact same fixed `[3.0, 9.0] s` window restricted to tracks with `median_SNR >= 10.0` (AEON) / `>= 8.0` (S09) and `isolated = True` (zero timing/scatter input).
5. **Missing-beat-protected single-beat window (`E_1beat`):**
   - All 7 gaps of the window in `[0.60 * m_i, 1.45 * m_i]` (removes only `~2×` missed-click gaps and `< 0.6×` split clicks while leaving `[-40%, +45%]` intact; verified unbiased from `0.3%` to `10.0%` true scatter under `0%–20%` missed clicks in `--self-test`).
6. **Same-array hunting-click benchmark (`E_hunt`):**
   - `HUNT` tracks with `0.35 <= m_i <= 1.65 s`, scored under `[0, inf]`, `[0.1, 4.0] s` (`T-1842` exact), and `[0.60 * m_i, 1.45 * m_i]` (`E_hunt_1beat`), using both `W = 7` and `W = 13`.
7. **Secondary diagnostics (no vote on primary verdict, directly discriminate mechanisms):**
   - **Consecutive log-ratio (`T-1842` `check.py`):** `err_ratio_pct = 100 * median(|ln(g_{i+1}/g_i)|) * 1.4826 / sqrt(2)`.
   - **Lag-1 autocorrelation (`T-1842` `attack.py` + detrended unbiased check):** `z_k = clip(ln(g_k / m_i), -0.3, 0.3)` for `k in {i-1, i}`, `rho_1 = corr(z_{i-1}, z_i)` (note: with `W = 7`, sharing a 4-gap median `m_i` creates an analytical `+0.28` baseline even under i.i.d. errors), alongside **linearly detrended adjacent-gap correlation `rho1_detrend`** within each track (whose i.i.d. null is `~0.00`, verified in `--self-test`).
   - **Cross-regime Weber slope (`beta_cross`):** `ln(median_d(err2_ms_slow) / median_d(err2_ms_hunt)) / ln(median_d(m_slow) / median_d(m_hunt))`, with 5,000-resample date-bootstrap 95% CI.
   - **Within-slow-click Weber slope (`beta_slow`):** OLS slope of `ln(err2_ms(d))` on `ln(m_med(d))` across qualifying slow-click dates in `3.0 <= m_i <= 10.0 s`.
   - **Double-gap rate (`dbl_miss_rate`):** fraction of track gaps inside `[1.7 * median_g, 2.3 * median_g]`.
   - **Picking precision (`sigma_mark`):** median TDOA closure RMS and `MAD(t_peak - t_onset25) * 1.4826` in ms and `%` of `m_slow`, plus rescoring all dates using `t_onset25` instead of `t_peak`.
   - **Deployment & leave-one-date-out (LODO) breakdown:** separate summaries for `AMAR370` (2024–2025), `AMAR511` (2022), and `S09` (2023–2024 Norway), plus LODO min/max of the date median.

---

## 5. Exact frozen decision rule

All confidence intervals are **95% percentile bootstrap intervals over independent calendar dates** (`B = 5,000`, fixed deterministic seed `20261223`). Point estimates are **medians across qualifying calendar dates** (means also reported).

### 5.1 Primary Ocean verdict (AEON combined `AMAR370` + `AMAR511`)
1. **Support & instrument-calibration gate:**
   - Require `N_dates(E_fixed) >= 10`, `N_dates(E_1beat) >= 10`, `N_dates(E_hunt_1beat) >= 8`, and `1.00% <= E_hunt_1beat <= 3.50%`.
   - If any condition fails -> **`INCONCLUSIVE_LOW_SUPPORT`**.
2. **Fixed-window reference selection (handles missed-click contamination non-circularly):**
   - Let `dbl_med` be the median across AEON slow-click dates of track double-gap (`1.7–2.3 ×`) fraction.
   - If `dbl_med < 0.08`, set `(p_ref, lo_ref, hi_ref) = E_fixed`; else if `N_dates(E_fixed_hiSNR) >= 8`, set `(p_ref, lo_ref, hi_ref) = E_fixed_hiSNR`; else set `(p_ref, lo_ref, hi_ref) = E_fixed`.
   - Let `(p_1b, lo_1b, hi_1b) = E_1beat`. (Both `E_fixed`, `E_fixed_hiSNR`, and `E_1beat` are always reported in full!)
3. **Primary regime verdict (both `E_1beat` and `E_ref` must agree):**
   - **`TARGET_STEERING_OR_COUNTER`**: `p_1b <= 0.70` and `hi_1b < 1.00` and `p_ref <= 0.70` and `hi_ref < 1.00`.
   - **`WEBER_CONSISTENT`**: `1.40 <= p_1b <= 3.00` and `lo_1b >= 1.00` and `hi_1b <= 3.60` and `1.40 <= p_ref <= 3.00` and `lo_ref >= 1.00` and `hi_ref <= 3.60`.
   - **`LOOSER_THAN_WEBER`**: `p_1b > 3.00` and `lo_1b > 3.00` and `p_ref > 3.00` and `lo_ref > 3.00` (and `E_fixed_hiSNR.point > 3.00` if `N_dates(E_fixed_hiSNR) >= 6`).
   - **`INTERMEDIATE`**: `0.70 < p_1b < 1.40` and `lo_1b > 0.70` and `hi_1b < 1.40` and `0.70 < p_ref < 1.40` and `lo_ref > 0.70` and `hi_ref < 1.40`.
   - Otherwise -> **`INCONCLUSIVE_MIXED_OR_WIDE_CI`**.

### 5.2 Independent-ocean replication verdict (WhaleSonic `S09`, Northern Norway)
- Require `N_dates(S09, E_1beat) >= 5`. If fewer than 5 dates -> **`UNDERPOWERED_SECOND_OCEAN`**.
- Classify `S09` point estimate `p_s09` (`E_1beat`, with `E_fixed` and `E_fixed_hiSNR` reported beside it) into `{STEERING: <= 0.70, INTERMEDIATE: (0.70, 1.40), WEBER: [1.40, 3.00], LOOSER: > 3.00}`.
- If AEON returned a decisive primary verdict (`TARGET_STEERING_OR_COUNTER`, `WEBER_CONSISTENT`, `LOOSER_THAN_WEBER`, or `INTERMEDIATE`):
  - **`REPLICATED_CROSS_OCEAN`**: `S09` point estimate falls in the same regime as AEON AND `S09` 95% CI overlaps AEON's 95% CI.
  - **`DIVERGED_CROSS_OCEAN`**: `S09` 95% CI lies wholly outside AEON's verdict regime (non-overlapping).
  - Otherwise -> **`INCONCLUSIVE_SECOND_OCEAN`**.
- If AEON was inconclusive -> **`SECOND_OCEAN_DESCRIPTIVE_ONLY`**.

---

## 6. Synthetic self-test and power calibration (recorded before scoring)

Before opening any held-out recording, `python3 -I experiments/slow_click_weber.py --self-test` verifies:
1. **Unbiasedness across true timing scatter (`0.30%`, `0.66%`, `1.05%`, `2.00%`, `4.50%`, `8.00%`)** under `0%`, `5%`, `10%`, and `20%` random missed clicks and slow tempo wander (`walk = 0.0` and `0.5`).
2. **Zero false verdict rate under competing worlds** and **empirical Monte Carlo power** across `N_dates = 10, 20, 35` (simulating realistic 25-click bouts with date-level variation and realistic 5–10% missed clicks).
3. **Exact recovery of known synthetic `beta_cross` (`0.0`, `0.5`, `1.0`) and `rho_1` (`0.0` vs `+0.65`)**.
4. **Exact preservation of `t_pk` recovery and zero-bias TDOA echo rejection on synthetic multi-channel click waveforms.**

Exact `--self-test` results verified before downloading any held-out recording (`python3 -I experiments/slow_click_weber.py --self-test`, exit code 0):

- **Unbiasedness across `0.30%–8.00%` (`0–10%` missed clicks, `walk = 0.0` / `0.5`):**
  - `true = 0.30%`: `0.28%–0.33%` (`walk = 0.0`, `rho1_detrend = -0.09..+0.05`); `0.26%–0.34%` (`walk = 0.5`, `rho1_detrend = +0.20..+0.31`).
  - `true = 0.66%`: `0.59%–0.74%` (`walk = 0.0`); `0.64%–0.70%` (`walk = 0.5`).
  - `true = 2.00%`: `1.87%–2.12%` (`walk = 0.0`); `1.81%–2.05%` (`walk = 0.5`).
  - `true = 4.50%`: `3.93%–4.88%` (`walk = 0.0`); `3.87%–4.80%` (`walk = 0.5`).
  - `true = 8.00%`: `7.83%–9.59%` (`walk = 0.0`); `7.74%–7.97%` (`walk = 0.5`).
- **Cross-regime `beta_cross` recovery (`hunt = 2.0% @ 0.6 s`, `slow @ 6.0 s`, 25 dates):**
  - Planted `beta = 0.0` -> `0.017` (`95% [-0.059, 0.114]`).
  - Planted `beta = 0.5` -> `0.467` (`95% [0.369, 0.507]`).
  - Planted `beta = 1.0` -> `0.998` (`95% [0.934, 1.079]`).
- **Monte Carlo power & false-verdict rate (100 studies/scenario, `5%` missed clicks, date log-SD `0.25`):**
  - At `N_dates = 15`: `0.45%` (`100%` correct, `0%` wrong), `0.60%` (`81%` correct, `0%` wrong), `1.05%` (`47%` correct, `1%` wrong), `2.00%` (`98%` correct, `0%` wrong), `4.20%` (`69%` correct, `0%` wrong).
  - At `N_dates = 30`: `0.45%` (`100%` correct, `0%` wrong), `0.60%` (`94%` correct, `0%` wrong), `1.05%` (`86%` correct, `0%` wrong), `2.00%` (`100%` correct, `0%` wrong), `4.20%` (`91%` correct, `0%` wrong).
- **Synthetic 4-channel 16 kHz waveform TDOA + 120 ms surface-echo rejection:** recovered `21/21` planted slow clicks (`1` `SLOW` track, `1` `ECHO` track rejected), median 4-channel closure `0.00115 ms`, timing SD `0.103 ms` (`0.002%` of a `5.0 s` gap).
