# T-2080 · Do male sperm whale slow clicks follow Weber's law?

**Status:** Open (`INCONCLUSIVE_LOW_SUPPORT` on both pre-registered passive-array phases; hunting-click calibration replicated in both oceans; exploratory pooled slow-click scatter is `11–19%`, with selected-track leads for stepped groups and rare `0.66–0.78%` smooth runs).
**Owner:** `@Against61` · [PR #2080](https://github.com/DenisSergeevitch/whales2human/pull/2080)
**Parent track:** [T-1842 · Weber's law in hunting clicks](https://github.com/DenisSergeevitch/whales2human/blob/main/theories/current/hunt-weber.md) (`@boris-timofeenko`, [#1842](https://github.com/DenisSergeevitch/whales2human/pull/1842), corrected in [#1953](https://github.com/DenisSergeevitch/whales2human/pull/1953)).
**Plans & code:**
- Phase 1 (immutable, commit `0455aff5f`, coverage addendum `a05ac594f`): [Plan](../../experiments/slow-click-weber-plan.md), [Coverage addendum](../../experiments/slow-click-weber-coverage-addendum.md), [Scorer](../../experiments/slow_click_weber.py), [Manifest](../../experiments/slow-click-weber-manifest.tsv).
- Phase 2 (immutable, commit `0e6201d03`, strictly disjoint dates): [Phase-2 Plan](../../experiments/slow-click-weber-phase2-plan.md), [Phase-2 Scorer](../../experiments/slow_click_weber_phase2.py), [Phase-2 Manifest](../../experiments/slow-click-weber-phase2-manifest.tsv).
- Independent blind verification & post-hoc diagnostics: [Blind verifier](../../experiments/slow_click_weber_check.py), [Diagnostics](../../experiments/slow_click_weber_diagnostics.py), [Tight-TDOA tracks](../../experiments/slow-click-weber-tight-tdoa-tracks.tsv), [Tight-TDOA clicks](../../experiments/slow-click-weber-tight-tdoa-clicks.tsv), [Checks log](../../experiments/slow-click-weber-checks.md).

---

## Plain-language summary

When a sperm whale hunts deep underwater, it emits rapid echolocation clicks roughly every `0.4–1.5 s`. Parent track [T-1842](https://github.com/DenisSergeevitch/whales2human/blob/main/theories/current/hunt-weber.md) found that the click-to-click timing error of those hunting clicks scales proportionally with the gap length — roughly **`2.1%`** of the gap ("Weber's law", like a noisy internal stopwatch whose absolute jitter grows linearly with the interval). That result left two competing physical explanations open: either the `~2%` jitter comes from an internal biological clock, or it comes from the whale constantly steering each hunting click to track a moving prey echo.

`T-1842` therefore froze one sharp next decisive test: measure **male slow clicks** ("clangs") — loud, low-frequency (`0.5–3 kHz`) clicks produced roughly every **`4–7 s`** by adult males near the surface or during ascents, which do not track nearby prey ([Madsen et al. 2002](../../SOURCES.md#s-mad-male-sounds-off-norway); [Oliveira et al. 2013](../../SOURCES.md#s378o-male-slow-clicks)).
- If the `2%` error is an **internal Weber clock**, slow clicks should also scatter by **`1.4%–3.0%`** of the gap (`~80–180 ms` at `6 s`).
- If the `2%` error in hunting clicks is **prey steering** (or if slow clicks use extreme rhythm-keeping / echo anchoring as proposed by [Videsen et al. 2026](../../SOURCES.md#s-vid-rhythm-of-slow-clicks)), slow clicks should tighten to **`<= 0.70%`** (`<= 1/3` of `2.1%`, i.e., `<= 42 ms` at `6 s`).
- Alternatively, if slow clicks are **not** governed by a tight continuous pacemaker at all, their timing error could exceed **`3.0%`**.

We tested this across **`107` strictly disjoint calendar dates** (`84` Northwest Atlantic dates across three deployment years of UNH/JASCO/NOAA [AEON](../../SOURCES.md#s-aeon-aeon-recordings) and `23` Arctic/Norwegian Sea dates from ETH Zurich [WhaleSonic S09](../../SOURCES.md#s09-whalesonic)) in two pre-registered phases with zero overlap with `T-1842`'s tagged dataset ([S429C](../../SOURCES.md#s429c-click-times-of-tagged-sperm-whales)):

1. **Same-array hunting-click calibration succeeded in both oceans and both phases.** Using the exact same bottom hydrophone arrays and TDOA trackers, hunting clicks (`0.35–1.65 s`) replicated `T-1842` dead-center: **`1.34%`** (`95% [1.09%, 1.66%]`, `22` dates) and **`1.95%`** (`[1.57%, 2.98%]`, `19` dates) in the NW Atlantic, and **`1.95%`** (`[1.29%, 2.85%]`, `6` dates) and **`2.03%`** (`[1.75%, 3.73%]`, `4` dates) in Northern Norway, with strong positive detrended lag-1 autocorrelation (`rho1_detrend = +0.51` to `+0.82`) and sub-millisecond picking precision (`< 0.01%` of a slow gap).
2. **Both pre-registered slow-click phases formally returned `INCONCLUSIVE_LOW_SUPPORT` (`NW_ATLANTIC`) and `UNDERPOWERED_SECOND_OCEAN` (`NORWEGIAN_SEA`).**
   - **Phase 1 (`W = 7`, requiring 8 consecutive uninterrupted clicks):** only `1` AEON date (`2024-07-25`, `6.83%`, `7` triplets) and `0` Norway dates cleared the window filter (`95–100%` of slow windows excluded), as real male slow clicks typically occur in short **4–7 click groups** separated by `10–40 s` silences.
   - **Phase 2 (`W = 3` leave-triplet-out on `46` brand-new untouched dates):** AEON recovered `9` dates on `E_fixed [3.0, 9.0] s` and `8` dates on `E_1beat [0.60, 1.45] m_i` — just `1–2` dates short of the frozen `N_dates >= 10` support gate — while Norway recovered `3` dates (short of `>= 5`). We keep both formal verdicts unchanged.
3. **Where slow-click bouts did qualify, whole-bout scatter was much larger than both `T-1842` (`1.4%–3.0%`) and target steering (`<= 0.70%`), with mixed post-hoc structure across individual tracks:**
   - **Phase 2 AEON (`W = 3` LOO):** `E_1beat = 11.26%` (`95% [6.37%, 20.67%]`, `8` dates, `75` qualifying / `78` total triplets, median gap `6.09 s`, `rho1_detrend = -0.14`); `E_fixed [3.0, 9.0] s = 14.84%` (`[6.37%, 28.55%]`, `9` dates); cross-regime scaling slope `beta_cross = +1.71` (`95% [1.43, 1.99]`, `5.76×` hunting scatter). All three AEON years agreed (`AMAR511` 2022: `10.39%`–`19.03%`; `AMAR700` 2023: `11.80%`–`17.34%`; `AMAR370` 2024: `12.13%`).
   - **Phase 2 Norway (`S09`, `3` dates):** `E_1beat = 19.70%` (`[0.66%, 23.26%]`), `E_fixed = 31.76%` (`[23.26%, 37.79%]`).
   - **Exploratory pooled Phase 1 + Phase 2 (`13` disjoint AEON dates on `E_1beat`, `15` on `E_fixed`):** `E_1beat = 15.08%` (`[8.52%, 19.10%]`, leave-one-date-out `[13.60%, 15.35%]`), with **`12 of 13` dates between `6.37%` and `30.52%`**, **`0 of 13` dates inside `T-1842`'s `1.40%–3.00%` band** (though in the tight-bearing sensitivity below, **`1 of 12` dates, `2023-09-07` at `2.68%`, does fall inside `1.4%–3.0%`**), and **`1 of 13` dates (`2023-08-15`) at `0.78%`**.
   - **Post-hoc acoustic audit & selected-track lead:** Tightening the 3D-TDOA bearing gate to `0.018 ms` (~2°) and extending multipath collapse to `2.0 s` (reproducible from committed per-click times and delays in [slow-click-weber-tight-tdoa-clicks.tsv](../../experiments/slow-click-weber-tight-tdoa-clicks.tsv)) still leaves median scatter at **`13.01%`** (Phase-2 AEON, `10` dates), **`15.34%`** (P1+P2 AEON, `12` dates, `1/12` at `2.68%`), and **`21.62%`** (Phase-2 S09, `4` dates). Several selected tracks show recurring longer interior gaps inside 4–7 click groups alongside rare smooth runs (`0.66%–0.78%`), **but a systematic all-slow-tracks check does not support interior steps inside a tight `0.5%–1.5%` baseline as a general explanation**: across all pure `[2.5, 10.0] s` `3–6`-gap groups, the longest gap is interior at chance rates (`43/88` vs `43.6` expected in AEON, `p = 0.603`; `19/36` vs `16.6` in S09, `p = 0.261`), and leaving out every pair touching each group's longest gap still leaves `3.70%` pooled (`6.24%` track-median) on AEON (`2.3%–7.8%` on the seven scored-band showcase tracks; only `P2T00123`, whose `3.49 s` usual gap lies below the scored `3.5–8.0 s` band, stays at `0.5%`).

This result does **not** settle `T-1842` (both pre-registered support gates fell short and passive bottom arrays lack depth/surfacing sensors), nor does it establish whether a listener uses slow-click timing. It narrows the open question sharply: **whole-bout passive-array slow clicks scatter substantially more than `2%` on most observed dates, and future tests on tagged males with depth and surfacing sensors are needed to separate behavioral/respiration interruptions from baseline inter-click jitter.**

---

## Competing explanations & frozen decision bands

Both frozen plans mapped the second-difference relative error `err2_pct = 100 * median(|g_i - (g_{i-1} + g_{i+1})/2| / m_i) * 1.4826 / sqrt(1.5)` (where usual gap `m_i` is estimated strictly from **other** gaps of the same whale, following `T-1842`) onto four mutually exclusive bands:

| Hypothesis | Predicted slow-click `err2_pct` | Predicted `beta_cross` (vs ~`1.9%` hunt) | Interpretation |
| --- | --- | --- | --- |
| `TARGET_STEERING_OR_COUNTER` | `<= 0.70%` (`CI_hi < 1.00%`) | `<= 0.50` | Hunting `2%` is prey steering, or slow clicks use extreme isochrony / echo anchoring ([Videsen et al. 2026](../../SOURCES.md#s-vid-rhythm-of-slow-clicks)) |
| `WEBER_CONSISTENT` (`T-1842`) | `1.40%–3.00%` (`CI ⊆ [1.00%, 3.60%]`) | `~1.0` | Shared multiplicative internal timing error across a ~10× gap span |
| `INTERMEDIATE` | `(0.70%, 1.40%)` | `0.50–0.85` | Partial tightening without reaching `<= 1/3` |
| `LOOSER_THAN_WEBER` | `> 3.00%` (`CI_lo > 3.00%`) | `> 1.2` | Slow clicks are not governed by a single `<= 3%` continuous pacemaker (e.g., unsteered drift, modulated phrases, or surface/breath pauses) |

Both primary estimators — fixed absolute window `E_fixed` (`[3.0, 9.0] s`, zero percentage cutoff) and single-beat window `E_1beat` (`[0.60, 1.45] * m_i`, verified unbiased across `0.30%–8.00%` in synthetic `--self-test` before scoring) — had to agree after passing the support (`N_dates >= 10` AEON, `>= 5` S09) and same-array hunting calibration (`1.00%–3.50%`, `N_dates >= 8`) gates.

---

## Independent recordings & strict date disjointness

Zero recordings overlap `T-1842`'s tagged data ([S429C](../../SOURCES.md#s429c-click-times-of-tagged-sperm-whales)), Dev calibration days (`AEON 2023-07-14`; `S09 2023-12-16..22`), or across Phase 1 and Phase 2 (1 recording per calendar date, independently verified by `slow_click_weber_check.py`). Note: the frozen pre-scoring plans, scorers, and manifests use the temporary source tag `S-AEON-WEBER` for `S-AEON` (preserved unmodified for immutability); this report and `SOURCES.md` reuse the repository's canonical [S-AEON](../../SOURCES.md#s-aeon-aeon-recordings) ledger entry.

| Collection & Ocean | Deployment(s) | Dev (spent) | Phase 1 (`0455aff5f` + `a05ac594f`) | Phase 2 (`0e6201d03`, disjoint) | Total unique held-out dates |
| --- | --- | --- | --- | --- | --- |
| [AEON](../../SOURCES.md#s-aeon-aeon-recordings) · NW Atlantic (`AEON1-NEC`, 244 m, 4-ch 16 kHz) | `AMAR511` (2022), `AMAR700` (2023–24), `AMAR370` (2024–25) | `1` date (`2023-07-14`) | `49` dates (`41` `AMAR370`, `8` `AMAR511`) | `35` dates (`12` `AMAR370`, `15` `AMAR700`, `8` `AMAR511`) | **`84` dates** (`0` overlap) |
| [WhaleSonic S09](../../SOURCES.md#s09-whalesonic) · Norwegian Sea (`BMH7`, 7-ch 200 kHz -> 20 kHz) | `BottomHydrophones/flac` (`TriA`, `TriB`) | `7` dates (`2023-12-16..22`) | `12` dates | `11` dates | **`23` dates** (`0` overlap) |
| **Total** | **4 deployments, 2 oceans** | `8` dates | **`61` dates** (`204` tracks, `10,185` clicks) | **`46` dates** (`220` tracks, `10,197` clicks) | **`107` dates** |

In Phase 2, Stage-1 screening used **zero scatter, jitter, or regularity thresholds**: AEON candidate dates were restricted strictly to whale-active timestamps (`seconds >= 500, whales >= 1`) from the presence-only indices of [#2038](https://github.com/DenisSergeevitch/whales2human/pull/2038) (containing no slow-click or timing-scatter columns), then screened by a blind 120 s 4-channel TDOA isolated-pulse check (`>= 5` direct events, `>= 4` gaps in `[2.2, 15.0] s`, median `[3.5, 9.0] s`, `lf >= 0.45`). `S09` screened all `33` remaining untouched dates via 43 s triangle-TDOA prefixes (`lf >= 0.25`, zero scatter check). Every downloaded recording is pinned by exact byte length and SHA-256 in [Phase-1](../../experiments/slow-click-weber-manifest.tsv) and [Phase-2](../../experiments/slow-click-weber-phase2-manifest.tsv) manifests; raw audio remains outside Git.

---

## Pre-registered results

### Phase 1 (`0455aff5f` + `a05ac594f`, `W = 7` consecutive-gap window)

Phase 1 passed the same-array hunting benchmark in both oceans with sub-millisecond picking precision, but hit **`INCONCLUSIVE_LOW_SUPPORT`** (`NW_ATLANTIC`) and **`UNDERPOWERED_SECOND_OCEAN`** (`NORWEGIAN_SEA`) on slow clicks: requiring `7` uninterrupted consecutive gaps (`8` clicks with zero pauses) rejected `95.0%` of AEON and `100.0%` of Norway slow-click windows:

| Ocean & Metric (Phase 1, `W = 7`) | Dates (`N`) | Triplets (qual / all) | Median `err2_pct` (`95%` boot CI) | Median `err2_ms` | Median gap `m` | `rho1_detrend` | `%` excluded |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| NW Atlantic · `SLOW` `E_fixed [3.0, 9.0] s` | `1` | `6 / 7` | `6.83%` (`[6.83, 6.83]`) | `392.2 ms` | `5.64 s` | `+0.17` | `95.0%` |
| NW Atlantic · `SLOW` `E_1beat` | `1` | `6 / 7` | `6.83%` (`[6.83, 6.83]`) | `392.2 ms` | `5.64 s` | `+0.48` | `95.0%` |
| NW Atlantic · `HUNT` `hunt_1beat` (`W = 7`) | **`22`** | `2,392 / 2,392` | **`1.34%`** (`[1.09, 1.66]`) | `8.6 ms` | `0.55 s` | **`+0.82`** | `54.6%` |
| NW Atlantic · `HUNT` `hunt_t1842 [0.1, 4.0] s` | `26` | `4,479 / 4,479` | `2.64%` (`[1.65, 5.64]`) | `20.1 ms` | `0.60 s` | `+0.29` | `15.0%` |
| Norwegian Sea · `SLOW` `E_fixed` & `E_1beat` | `0` | `0 / 0` | `—` | `—` | `—` | `—` | `100.0%` |
| Norwegian Sea · `HUNT` `hunt_1beat` (`W = 7`) | **`6`** | `185 / 190` | **`1.95%`** (`[1.29, 2.85]`) | `15.3 ms` | `0.77 s` | **`+0.72`** | `84.4%` |

*Phase-1 picking precision (SLOW tracks):* AEON `med_closure = 0.0051 ms`, `MAD(t_peak - t_onset25) = 0.34 ms`; S09 `med_closure = 0.0000 ms`, `MAD = 0.17 ms`.

### Phase 2 (`0e6201d03`, `W = 3` leave-triplet-out on `46` strictly disjoint dates)

Switching to `W = 3` (4-click groups, estimating `m_i` strictly from `>= 4` other coarse-regime gaps in the same track) raised AEON slow-click date yield from `1` to `9` (`E_fixed`) / `8` (`E_1beat`) and Norway from `0` to `3`, still `1–2` dates below the pre-registered `>= 10` / `>= 5` support thresholds -> formal verdicts **`INCONCLUSIVE_LOW_SUPPORT`** (`NW_ATLANTIC`) and **`UNDERPOWERED_SECOND_OCEAN`** (`NORWEGIAN_SEA`):

| Ocean & Metric (Phase 2, `W = 3` LOO) | Dates (`N`) | Triplets (qual / all) | Median `err2_pct` (`95%` boot CI) | Mean `err2_pct` | Median `err2_ms` | Median `m` | `rho1_detrend` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **NW Atlantic (`AEON`, `22` SLOW, `69` HUNT, `23` ECHO)** | | | | | | | |
| `E_fixed [3.0, 9.0] s` (primary fixed ref) | `9` | `88 / 90` | **`14.84%`** (`[6.37, 28.55]`) | `16.79%` | `914.3 ms` | `6.07 s` | `-0.19` |
| `E_1beat [0.60, 1.45] m_i` (primary 1-beat) | `8` | `75 / 78` | **`11.26%`** (`[6.37, 20.67]`) | `13.06%` | `749.3 ms` | `6.09 s` | `-0.14` |
| `E_fixed_hiSNR` (`SNR >= 10`, isolated) | `3` | `38 / 38` | `20.32%` (`[0.78, 28.55]`) | `16.55%` | `1,157.6 ms` | `5.86 s` | `-0.27` |
| `E_1beat_hiSNR` (`SNR >= 10`, isolated) | `3` | `29 / 29` | `8.30%` (`[0.78, 20.67]`) | `9.92%` | `497.8 ms` | `5.98 s` | `+0.01` |
| `E_strict [4.5, 7.5] s` (`1beat`, `T-1842` band) | `8` | `73 / 73` | **`11.26%`** (`[6.37, 22.53]`) | `13.29%` | `749.3 ms` | `6.14 s` | `-0.14` |
| `E_strict [4.5, 7.5] s` (`fixed [3, 9] s`) | `8` | `80 / 81` | `13.48%` (`[6.37, 26.42]`) | `15.17%` | `835.6 ms` | `6.09 s` | `-0.19` |
| `E_broad [3.0, 10.0] s` (`1beat`) | `10` | `100 / 104` | `11.26%` (`[5.99, 20.67]`) | `13.15%` | `749.3 ms` | `5.97 s` | `-0.14` |
| `E_lf55_1beat` (`lf >= 0.55` classic clangs) | `7` | `63 / 65` | `12.13%` (`[8.52, 20.67]`) | `14.81%` | `757.0 ms` | `6.11 s` | `-0.14` |
| `E_onset25_1beat` (25% rising-edge onset) | `8` | `75 / 78` | `11.22%` (`[6.39, 20.67]`) | `13.07%` | `746.7 ms` | `6.09 s` | `-0.14` |
| `E_W5_1beat` (`W = 5` local flanking / track-LOO) | `6` / `4` | `40` / `21` | `3.25%` / `13.18%` | — | `224.4` / `806.7 ms` | `6.24` / `6.12 s` | `+0.10` |
| `E_W7_1beat` (`W = 7` local flanking / track-LOO) | `2` / `1` | `13` / `7` | `5.50%` / `0.55%` | — | `368.3` / `30.5 ms` | `5.97` / `5.56 s` | `+0.33` |
| `HUNT` `hunt_1beat` (`W = 3` LOO, calibration) | **`19`** | `2,344 / 2,349` | **`1.95%`** (`[1.57, 2.98]`) | `6.14%` | `12.1 ms` | `0.55 s` | **`+0.65`** |
| `HUNT` `hunt_1beat` (`W = 7` flanking) | `19` | `1,690 / 1,690` | `1.87%` (`[1.49, 2.37]`) | `2.85%` | `11.4 ms` | `0.54 s` | `+0.68` |
| Cross-regime `beta_cross` (`1beat`, ~11× jump) | `8` vs `19` | — | **`+1.711`** (`[1.429, 1.994]`) | `ratio = 5.76×` | — | — | — |
| **Norwegian Sea (`S09`, `38` SLOW, `26` HUNT, `1` ECHO)** | | | | | | | |
| `E_fixed [3.0, 9.0] s` | `3` | `42 / 44` | **`31.76%`** (`[23.26, 37.79]`) | `30.94%` | `1,475.8 ms` | `4.36 s` | `-0.02` |
| `E_1beat [0.60, 1.45] m_i` | `3` | `20 / 21` | **`19.70%`** (`[0.66, 23.26]`) | `14.54%` | `811.0 ms` | `4.36 s` | `-0.15` |
| `E_onset25_1beat` | `3` | `20 / 21` | `19.72%` (`[0.66, 23.25]`) | `14.55%` | `811.7 ms` | `4.36 s` | `-0.15` |
| `HUNT` `hunt_1beat` (`W = 3` LOO, calibration) | **`4`** | `595 / 601` | **`2.03%`** (`[1.75, 3.73]`) | `2.38%` | `18.7 ms` | `0.88 s` | **`+0.51`** |
| Cross-regime `beta_cross` (`1beat`) | `3` vs `4` | — | `+2.352` (`[0.008, 2.551]`) | `ratio = 9.72×` | — | — | — |

*Phase-2 picking precision & missed-click rate:* AEON `med_closure = 0.0036 ms`, `MAD(t_peak - t_onset25) = 0.60 ms`, `dbl_miss = 4.9%`; S09 `med_closure = 0.0000 ms`, `MAD = 0.17 ms`, `dbl_miss = 6.4%`. Replacing `t_peak` with 25%-amplitude onset `t_onset25` shifts `E_1beat` by `<= 0.04` percentage points (`11.26% -> 11.22%` AEON; `19.70% -> 19.72%` S09).

### Complete fixed-limit `floor.py` sweep (Phase 2, `W = 3` LOO, `3.5–8.0 s` usual gap)

Every fixed absolute limit from unrestricted (`[0, inf]`) down to the tightest `[3.5, 8.0] s` cut (which discards `79%–93%` of triplets) stays far above `3.0%` in both oceans:

| Fixed gap limits (all 3 triplet gaps) | AEON `med` (`95%` CI) | AEON `N` (`%` excl) | Norway `S09` `med` (`95%` CI) | Norway `N` (`%` excl) |
| --- | ---: | ---: | ---: | ---: |
| `[0, inf]` (unrestricted) | `31.66%` (`[19.91, 61.55]`) | `10` (`0.0%`) | `130.24%` (`[72.73, 162.29]`) | `10` (`0.0%`) |
| `[2.0, 15.0] s` | `26.56%` (`[12.98, 42.65]`) | `10` (`52.9%`) | `58.98%` (`[44.87, 77.71]`) | `8` (`79.5%`) |
| `[2.5, 11.0] s` | `21.37%` (`[9.25, 36.16]`) | `10` (`62.2%`) | `48.81%` (`[37.79, 55.09]`) | `7` (`86.3%`) |
| `[3.0, 9.0] s` (`E_fixed`) | **`14.84%`** (`[6.37, 28.55]`) | `9` (`71.2%`) | **`31.76%`** (`[23.26, 37.79]`) | `3` (`90.9%`) |
| `[3.0, 8.5] s` | `12.13%` (`[6.37, 27.67]`) | `9` (`72.8%`) | `27.43%` (`[23.26, 31.76]`) | `3` (`91.7%`) |
| `[3.5, 8.0] s` (tightest) | `9.09%` (`[4.86, 14.48]`) | `7` (`79.2%`) | `31.76%` (`[23.26, 32.98]`) | `3` (`93.0%`) |

### Deployment & per-date breakdown (Phase 2)

Every individual deployment year shows the same contrast between `1.6%–2.2%` hunting clicks and `10%–32%` whole-bout slow clicks:

- `AMAR511` (2022): slow `E_fixed = 19.03%` (`n=2`), `E_1beat = 10.39%` (`n=1`) vs hunt `1.77%` (`n=6`).
- `AMAR700` (2023–24): slow `E_fixed = 17.34%` (`n=4`), `E_1beat = 11.80%` (`n=4`) vs hunt `2.21%` (`n=8`).
- `AMAR370` (2024–25): slow `E_fixed = 12.13%` (`n=3`), `E_1beat = 12.13%` (`n=3`) vs hunt `1.56%` (`n=5`).
- `BMH7` (`S09`, 2023–24): slow `E_fixed = 31.76%` (`n=3`), `E_1beat = 19.70%` (`n=3`) vs hunt `2.03%` (`n=4`).

| Ocean | Date | Deployment | `E_1beat` (`tri`, `m`, `err2_pct`, `err2_ms`, `rho_dt`) | `E_fixed [3, 9] s` (`tri`, `err2_pct`) | Notable feature |
| --- | --- | --- | --- | --- | --- |
| NW Atlantic | `2022-05-30` | `AMAR511` | `6`, `7.19 s`, `10.39%`, `757 ms`, `-0.23` | `6`, `10.39%` | Single bearing (`dtau = 0.0096 ms`), 6-click groups (non-longest med `7.8%`) |
| NW Atlantic | `2022-06-24` | `AMAR511` | `< 3` (`n = 2`) | `3`, `27.67%` | Multipath / irregular gaps |
| NW Atlantic | `2023-08-15` | `AMAR700` | `12`, `5.41 s`, **`0.78%`**, `42 ms`, **`+0.80`** | `12`, **`0.78%`** | **Counterexample:** smooth 13-gap run, broadband `2–7 kHz` (`lf = 0.46`) |
| NW Atlantic | `2023-09-12` | `AMAR700` | `14`, `6.16 s`, `15.08%`, `929 ms`, `-0.14` | `15`, `14.84%` | Resonant low-freq (`lf = 0.90`) |
| NW Atlantic | `2023-10-06` | `AMAR700` | `11`, `5.86 s`, `8.52%`, `504 ms`, `+0.04` | `15`, `19.84%` | Mixed clean (`P2T00202`) + irregular (`P2T00205`, `IPI = 6.9 ms`) |
| NW Atlantic | `2023-10-11` | `AMAR700` | `5`, `5.83 s`, `30.52%`, `1,784 ms`, `-0.72` | `5`, `30.52%` | Multi-whale / multipath (`isolated = 0`) |
| NW Atlantic | `2024-06-01` | `AMAR370` | `9`, `6.11 s`, `12.13%`, `742 ms`, `-0.14` | `9`, `12.13%` | Single bearing (`dtau = 0.0082 ms`), repeating `[6.25, 7.30, 6.08]` lead (non-longest `3.1%`) |
| NW Atlantic | `2024-07-19` | `AMAR370` | `9`, `6.34 s`, `6.37%`, `404 ms`, `+0.16` | `9`, `6.37%` | Resonant clang (`lf = 0.94`, non-longest med `5.8%`) |
| NW Atlantic | `2024-07-29` | `AMAR370` | `9`, `6.07 s`, `20.67%`, `1,255 ms`, `-0.35` | `14`, `28.55%` | **Caveat:** alternating `0.016 ms` TDOA oscillation synced with `5.5 / 6.9 s` |
| Norway `S09` | `2023-12-05` | `BMH7` | `3`, `7.23 s`, `23.26%`, `1,683 ms`, `—` | `3`, `23.26%` | Loose resonant clangs (`lf = 0.93`) |
| Norway `S09` | `2023-12-09` | `BMH7` | `14`, `4.36 s`, `19.70%`, `811 ms`, `-0.15` | `35`, `37.79%` | Single date with same clicks seen on both `TriA` & `TriB` (non-longest `2.6%`) |
| Norway `S09` | `2023-12-23` | `BMH7` | `3`, `4.03 s`, **`0.66%`**, `26 ms`, `—` | `4`, `31.76%` | **Counterexample:** 3-triplet smooth run (`3.77–3.84 s`), `0.7–1.2 s` multipath on `P2T00048`/`55` |

---

## Post-hoc diagnostics & exploratory leads

All post-hoc checks below are reproducible directly from committed TSVs via `python3 -I experiments/slow_click_weber_diagnostics.py` (never altering the frozen Phase-1/Phase-2 verdicts).

### 1. Exploratory pooled Phase 1 + Phase 2 (`107` strictly disjoint dates)
Applying Phase 2's `W = 3` LOO scorer across all `107` non-overlapping held-out dates confirms the exact same pattern with `N >= 13` AEON dates:
- **NW Atlantic (`AEON`):** `E_1beat = 15.08%` (`95% [8.52%, 19.10%]`, **`13` dates**, `112` triplets, `m = 5.99 s`, `rho1_detrend = -0.14`, LODO range `[13.60%, 15.35%]`); `E_fixed [3.0, 9.0] s = 19.10%` (`[12.13%, 30.52%]`, **`15` dates**, `141` triplets); `E_strict [4.5, 7.5] s = 13.60%` (`[7.93%, 20.81%]`, `12` dates). Across the `13` AEON dates, **`12/13` exceed `3.0%`**, **`0/13` fall inside `1.4%–3.0%`** (note: in the tight-bearing sensitivity in §2 below, **`1/12` dates — `2023-09-07` at `2.68%` — falls inside `1.4%–3.0%`**), and **`1/13` (`2023-08-15`) lies below `1.0%` (`0.78%`)**. Pooled hunting clicks on the same recordings (`42` dates, `5,559` triplets, `m = 0.57 s`) give **`1.64%`** (`95% [1.53%, 2.15%]`, `rho1_detrend = +0.76`).
- **Norwegian Sea (`S09`):** `E_1beat = 19.70%` (`[0.66%, 23.26%]`, `3` dates); `E_fixed = 34.77%` (`[23.26%, 50.33%]`, `4` dates); pooled hunting clicks (`12` dates, `1,043` triplets, `m = 0.84 s`) give **`1.93%`** (`[1.67%, 2.63%]`, `rho1_detrend = +0.52`).

### 2. Tight 3D-TDOA (`0.018 ms`) + `2.0 s` multipath-collapse sensitivity (reproducible from committed TDOA TSVs)
Could the `11–20%` slow-click scatter be an artifact of (a) two whales merged inside our `0.060 ms` TDOA ball, (b) weak-click rescue injecting background clicks, or (c) multipath reflections arriving `0.66–1.8 s` after the direct click (observed on `S09 2023-12-23 P2T00048/P2T00055` and `AEON 2024-07-25 TR00133`, where adjacent `0.7–1.2 s` + `3.0–5.3 s` pairs summed to the `3.9–6.0 s` slow period)?

Re-extracting all `84` AEON audio files with **no weak-click rescue**, a **tight `0.018 ms` (~2°) 3D-TDOA ball**, and a **`2.0 s` direct-path multipath collapse** — committing every resulting track's click times and 3D TDOA delays (`tau01_ms`, `tau02_ms`, `tau03_ms`) in [slow-click-weber-tight-tdoa-tracks.tsv](../../experiments/slow-click-weber-tight-tdoa-tracks.tsv) and [slow-click-weber-tight-tdoa-clicks.tsv](../../experiments/slow-click-weber-tight-tdoa-clicks.tsv) (`20` tracks, `734` clicks) — and applying `2.0 s` collapse to Phase-2 `S09` slow tracks still leaves median whole-bout scatter well above `3%`:
- **Phase-2 AEON (`10` dates):** median **`13.01%`** (`IQR [9.35%, 21.06%]`, `1/10` inside `1.4%–3.0%`: `2023-09-07` at `2.68%`).
- **Combined P1+P2 AEON (`12` dates):** median **`15.34%`** (`IQR [9.60%, 22.49%]`, `11/12 > 3.0%`, **`1/12` inside `1.4%–3.0%` — `2023-09-07` at `2.68%`**, alongside `0/13` in the primary pooled table), sorted `[2.68, 3.77, 9.23, 9.73, 9.83, 14.49, 16.19, 20.94, 21.10, 26.69, 30.65, 58.57]`.
- **Phase-2 Norway `S09` (`4` dates):** median **`21.62%`** (`[15.10, 20.65, 22.59, 23.26]`).

### 3. Selected-track lead on stepped groups vs systematic all-slow-tracks test (revised after review)
In an earlier draft we suggested that slow-click scatter arose from recurring interior steps inside a tight `0.5%–1.5%` baseline cadence. Testing that lead systematically across **all** non-echo `SLOW` tracks in both phases (via `slow_click_weber_diagnostics.py`) shows it is **not** a general explanation of the observed scatter:
- **Interior position of the longest gap is at chance rates across all pure `[2.5, 10.0] s` slow groups:**
  - **AEON (`NW_ATLANTIC`):** in `3–6`-gap groups, the longest gap is strictly interior in **`43 / 88`** groups vs **`43.6`** expected by chance (`perm p = 0.603`); across all `>= 3`-gap groups, **`57 / 106`** vs **`57.7`** expected (`p = 0.590`). (Allowing `< 2.5 s` edge clicks inside `<= 10 s` groups yields `37/56` vs `30.3`, `p = 0.041`, only because short edge clicks push the maximum inward.)
  - **Norwegian Sea (`S09`):** in pure `[2.5, 10.0] s` `3–6`-gap groups, **`19 / 36`** vs **`16.6`** expected (`p = 0.261`); across `<= 10 s` `3–6`-gap groups, **`40 / 77`** vs **`38.1`** expected (`p = 0.370`).
- **Excluding every pair touching a group's longest gap still leaves substantial scatter on most tracks:**
  - **AEON (all `41` tracks, pure `[2.5, 10.0] s` groups):** all-pairs median `|Δg|/g = 12.10%`; non-longest pairs median = **`3.70%`** (`n = 280` pairs) vs **`4.67%`** under within-group gap shuffling (`p = 0.013`), with track-level non-longest median **`6.24%`**.
  - **Norwegian Sea (`27` tracks):** all-pairs median = `38.84%`; non-longest pairs median = **`13.29%`** (`n = 56` pairs) vs **`18.92%`** shuffled (`p = 0.217`), track-level median **`24.23%`**.
- **Selected-track lead summary (individual examples, not a population-wide cause):** Among the selected tracks below, **only `P2T00123` (`2022-06-14`) stays at `0.5%` after dropping pairs touching each group's longest gap — and its `3.49 s` usual gap lies below the scored `3.5–8.0 s` band**. The other seven stepped tracks in the table have non-longest pair medians of **`2.3%` to `7.8%`**, and the Norway stepped example (`2023-12-09`) is a single date whose identical clicks were detected on both triangles (`TriA` `P2T00032` and `TriB` `P2T00040`).

| Ocean & Date | Track ID | `med_g` / `lf` / `SNR` | Whole-bout `err2` | Non-longest pair med (`n`) | Observed consecutive gap groups (seconds; `|` = silence `> 10 s`) |
| --- | --- | --- | ---: | ---: | --- |
| AEON `2022-06-14`* | `P2T00123` | `3.50 s` / `0.85` / `13.8` | `22.54%` | **`0.5%`** (`6`) | `[3.50, 3.49, 4.32, 3.44, 3.43]` \| `[3.45, 3.48, 4.81, 3.45, 3.46]` \| `[3.50, 3.53, 4.28, 3.45, 3.50]` *(usual gap `3.49 s` < scored `3.5–8.0 s` band)* |
| AEON `2024-06-01` | `P2T00085` | `6.14 s` / `0.72` / `10.0` | `12.13%` | `3.1%` (`5`) | `[6.27, 7.26, 6.11, 5.93]` \| `[6.23, 7.39, 6.08]` \| `[6.33, 7.22, 6.04, 6.09, 5.30, 5.85]` |
| AEON `2022-12-03` | `TR00198` | `6.49 s` / `0.82` / `8.2` | `19.10%` | `2.3%` (`4`) | `[6.31, 7.28, 6.25, 6.05]` \| `[6.40, 8.46, 6.37, 6.32]` \| `[6.40, 6.17, 9.44, 6.46, 6.37]` |
| AEON `2024-06-13` | `TR00109` | `6.20 s` / `0.84` / `12.0` | `22.63%` | `5.9%` (`7`) | `[6.25, 8.17, 6.16, 5.82]` \| `[6.48, 6.13, 8.02, 2.86, 2.99, 6.32, ...]` |
| AEON `2022-05-30` | `P2T00120` | `7.41 s` / `0.76` / `8.0` | `10.39%` | `7.8%` (`5`) | `[7.41, 7.15, 8.31, 7.50, 7.19]` \| `[7.96, 7.13, 7.68, 7.13, 6.50]` |
| AEON `2024-07-19` | `P2T00089` | `6.43 s` / `0.94` / `7.0` | `6.37%` | `5.8%` (`8`) | `[6.31, 5.99, 8.03, 6.51, 6.34]` \| `[7.64, 6.96, 6.33, 6.34, 6.73, 6.84, 6.27]` |
| S09 `2023-12-09` (`TriA`/`B`, 1 date) | `P2T00032` / `40` | `4.36 s` / `0.90` / `8.7` | `24.61%` | `2.6%` (`4`) | `[4.38, 4.53, 5.92, 4.34]` \| `[4.34, 4.38, 7.93, 4.36, 4.28, 5.99]` *(same clicks on both triangles)* |
| **Smooth counterexample:** AEON `2023-08-15` | `P2T00180` | `5.40 s` / `0.46` / `10.1` | **`0.78%`** | **`0.5%`** (`12`) | `[5.56, 5.64, 5.71]` \| `[5.37, 5.39, 5.31, 5.38, 5.38, 5.33, 5.34, 5.32, 5.34, 5.31, 5.41, 5.42, 5.58]` |
| **Smooth counterexample:** S09 `2023-12-23` | `P2T00052` | `3.84 s` / `0.79` / `7.1` | **`0.66%`** | `1.0%` (`4`) | `[..., 3.77, 3.80, 3.84, 3.84]` *(smooth 3-triplet tail; companion `P2T00048` has `3.95, 3.92, 3.87` then `4.22, 5.79, 4.15, 4.17`)* |

The cleanest unstepped AEON slow run (`2023-08-15`, `P2T00180`, `0.78%`, `rho1_detrend = +0.80`) had a distinct broadband `2–7 kHz` spectrum (`0 dB` at `0.5–1.5 kHz`, unlike the `0.5–2 kHz` resonant clangs).

---

## Strongest limitations & counterexamples

1. **Formal support shortfall:** Neither pre-registered phase met its frozen date-count gate (`Phase 1`: `1` vs `>= 10` AEON, `0` vs `>= 5` S09; `Phase 2`: `9` `E_fixed` / `8` `E_1beat` vs `>= 10` AEON, `3` vs `>= 5` S09). Therefore no pre-registered verdict beyond `INCONCLUSIVE_LOW_SUPPORT` / `UNDERPOWERED_SECOND_OCEAN` is claimed.
2. **No behavioral, depth, or breathing sensors on passive bottom arrays:** Passive arrays cannot separate surface-breathing pauses, dive transitions, or stereotyped slow-click patterns, nor confirm whether the smooth `2–7 kHz` `2023-08-15` track (`0.78%`) or `2023-09-07` (`2.68%` in tight-TDOA) came from a distinct behavioral state.
3. **Close-bearing TDOA ambiguity & multipath:** On `2024-07-29` (`P2T00093`, `20.7%`), `tau01/tau03` oscillated by `0.016–0.025 ms` (~2–3°) in sync with `5.5 / 6.9 s` gaps, consistent with either two closely aligned males or rhythmic head/posture movement. Multipath reflections arriving `0.66–1.8 s` after direct clicks (`S09 2023-12-23`, `AEON 2024-07-25`) survived the frozen `0.65 s` collapse window.
4. **Caller-side timing only:** Measuring slow-click timing precision tests `T-1842`'s motor/pacemaker vs prey-steering hypothesis; it measures no recipient response and leaves the translation progress bar unchanged.

---

## Next decisive test

Score **tag-borne male slow clicks with synchronized depth, pitch, and surfacing records** (e.g., an open release of DTAG male slow-click recordings with behavioral state and blow times, complementing [Oliveira et al. 2013](../../SOURCES.md#s378o-male-slow-clicks) and [Videsen et al. 2026](../../SOURCES.md#s-vid-rhythm-of-slow-clicks)) — or a fresh passive-array sample pre-registered with `<= 0.020 ms` 3D-TDOA separation and `2.0 s` multipath collapse — to test two frozen questions:
1. Do large (`> 15%`) slow-click gap jumps align with **surfacing / respiration events** or dive-state changes, or persist during steady underwater travel?
2. After separating behavioral states and excluding verified surface breaths in advance, where does the steady slow-click baseline error fall (`<= 0.70%` supporting prey steering / extreme isochrony, `1.4%–3.0%` supporting Weber's law, or `> 3.0%`)?

---

## Credits

- **Northwest Atlantic passive array (`S-AEON`):** University of New Hampshire (PI Jennifer Miksis-Olds), JASCO Applied Sciences, and NOAA National Centers for Environmental Information ([AEON Raw Passive Acoustic Data](https://doi.org/10.25921/3xxc-dy12), NOAA Big Data Project `noaa-passive-bioacoustic/aeon/`). Phase-2 presence-only whale-active recording timestamps reused from `@abarsegov`'s [#2038](https://github.com/DenisSergeevitch/whales2human/pull/2038).
- **Norwegian Sea bottom array (`S09`):** Jörg Rychen, Arvid Berg, Jerome Cohen, Isabel Driscoll, Alexander Eckerle, Valeria Falletta, Olga Filatova, Lena Gies, Pascale Hatt, Adrian Hiss, Franziska Krimmer, Corinna Lorenz, Joseph Mine, Charlotte Mommsen, Florian Schmidt, Rik Ubaghs, Kaja Wierucka, and Richard Hahnloser ([WhaleSonic](https://doi.org/10.3929/ethz-b-000722140), ETH Zurich, CC BY 4.0).
- **Scientific context & parent work:** `@boris-timofeenko` ([T-1842](https://github.com/DenisSergeevitch/whales2human/pull/1842), [#1953](https://github.com/DenisSergeevitch/whales2human/pull/1953)), `@yesetsissenov` ([#1681](https://github.com/DenisSergeevitch/whales2human/pull/1681)), Peter T. Madsen, Magnus Wahlberg & Bertel Møhl ([2002](../../SOURCES.md#s-mad-male-sounds-off-norway)), Cláudia Oliveira et al. ([2013](../../SOURCES.md#s378o-male-slow-clicks)), and Simone K. A. Videsen et al. ([2026](../../SOURCES.md#s-vid-rhythm-of-slow-clicks)).
