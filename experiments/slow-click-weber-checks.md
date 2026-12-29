# Verification and checks log · T-2080 (Male slow clicks and Weber's law)

**PR:** [#2080](https://github.com/DenisSergeevitch/whales2human/pull/2080) · **Branch:** `research/slow-click-weber` · **Owner:** `@Against61`
**Report:** [theories/current/slow-click-weber.md](../theories/current/slow-click-weber.md)

---

## 1. Frozen revision immutability

- **Phase-1 frozen plan & scorer:** commit `0455aff5f3b32249343ecc9bf5918fb3ef3c04a2` (`experiments/slow-click-weber-plan.md`, `experiments/slow_click_weber.py`), pushed to GitHub before downloading any held-out audio. Pre-scoring Stage-1 coverage addendum: commit `a05ac594f` (`experiments/slow-click-weber-coverage-addendum.md`).
- **Phase-2 frozen plan & scorer:** commit `0e6201d03` (`experiments/slow-click-weber-phase2-plan.md`, `experiments/slow_click_weber_phase2.py`), pushed to GitHub before screening or downloading any Phase-2 audio byte.
- Verified byte-for-byte immutability of all four frozen files via:
  ```sh
  git diff --exit-code 0455aff5f -- experiments/slow-click-weber-plan.md experiments/slow_click_weber.py
  git diff --exit-code 0e6201d03 -- experiments/slow-click-weber-phase2-plan.md experiments/slow_click_weber_phase2.py
  ```

---

## 2. Synthetic pre-scoring `--self-test` verification

- **Phase 1 (`python3 -I experiments/slow_click_weber.py --self-test`):** exit code `0`. Confirmed unbiased `err2_pct` recovery across `0.30%–8.00%` (`0–10%` missed clicks, `walk = 0.0 / 0.5`), `beta_cross` recovery (`0.0 -> 0.017`, `0.5 -> 0.467`, `1.0 -> 0.998`), Monte Carlo power `94%–100%` at `N = 30`, and 4-channel synthetic waveform TDOA + `120 ms` surface-echo rejection (`21/21` clicks, timing SD `0.103 ms`). Caught `+0.28` shared-median autocorrelation artifact in raw `rho1` and added linearly detrended `rho1_detrend` (i.i.d. null `~0.00`).
- **Phase 2 (`python3 -I experiments/slow_click_weber_phase2.py --self-test`):** exit code `0`. Reproduced Phase-1's real-world failure in silico on realistic grouped 5-click slow bouts (`5` groups × `5` clicks, `18–32 s` silences): `W = 7` recovered `0/30` dates across all 36 cells, whereas Phase-2 `W = 3` LOO recovered `28–30/30` dates unbiased across `0.30%–8.00%`, `beta_cross` (`0.0 -> 0.006`, `0.5 -> 0.442`, `1.0 -> 0.935`), and Monte Carlo power `74%–100%` at `N = 25` (`0%` wrong decisive verdicts across `0.45%`, `0.60%`, `2.00%`, `4.20%`).

---

## 3. Blind independent verification (`experiments/slow_click_weber_check.py`)

A blind independent subagent read **only** the two frozen plans (`experiments/slow-click-weber-plan.md`, `experiments/slow-click-weber-phase2-plan.md`) and the six pinned TSV files (`manifest`, `tracks`, `clicks` for Phase 1 and Phase 2) — never reading `slow_click_weber.py`, `slow_click_weber_phase2.py`, `slow_click_weber_diagnostics.py`, or any JSON report — and implemented `experiments/slow_click_weber_check.py` from scratch (stdlib + NumPy only).

### Exact primary & sensitivity agreement

| Check / Quantity | Primary scorer (`slow_click_weber*.py`) | Blind verifier (`slow_click_weber_check.py`) | Status |
| --- | --- | --- | --- |
| Disjointness audit (`P1` / `P2` / `Dev`) | `61` / `46` / `8` dates (`0` overlaps) | `61` / `46` / `8` dates (`0` overlaps, `0` dupes) | EXACT MATCH |
| TSV integrity (`204` P1 / `220` P2 tracks; `10,185` / `10,197` clicks) | — | `0` regime mismatches, `0` non-monotonic times, `max|Δmed_gap|=1e-6 s` | PASS |
| P1 AEON `E_fixed` / `E_1beat` (`W = 7`) | `6.83%` (`N = 1`, `7` tot triplets) | `6.83%` (`N = 1`, `6` qual / `7` tot triplets) | EXACT MATCH |
| P1 AEON `hunt_1beat` (`W = 7`) | `1.34% [1.09, 1.66]` (`N = 22`, `2,392` tri) | `1.34% [1.09, 1.66]` (`N = 22`, `2,392` tri) | EXACT MATCH |
| P1 S09 `E_fixed` / `E_1beat` (`W = 7`) | `N = 0` (`100%` excl) | `N = 0` (`100%` excl) | EXACT MATCH |
| P1 S09 `hunt_1beat` (`W = 7`) | `1.95% [1.29, 2.85]` (`N = 6`, `190` tot tri) | `1.95% [1.29, 2.85]` (`N = 6`, `185` qual / `190` tot) | EXACT MATCH |
| P2 AEON `E_fixed [3.0, 9.0] s` (`W = 3` LOO) | `14.84% [6.37, 28.55]` (`N = 9`, `90` tot) | `14.84% [6.37, 28.55]` (`N = 9`, `88` qual / `90` tot) | EXACT MATCH |
| P2 AEON `E_1beat` (`W = 3` LOO) | `11.26% [6.37, 20.67]` (`N = 8`, `78` tot) | `11.26% [6.37, 20.67]` (`N = 8`, `75` qual / `78` tot) | EXACT MATCH |
| P2 AEON `E_strict [4.5, 7.5] s` (`1beat`) | `11.26% [6.37, 22.53]` (`N = 8`, `73` tri) | `11.26% [6.37, 22.53]` (`N = 8`, `73` tri) | EXACT MATCH |
| P2 AEON `E_onset25_1beat` | `11.22% [6.39, 20.67]` (`N = 8`) | `11.22% [6.39, 20.67]` (`N = 8`) | EXACT MATCH |
| P2 AEON `hunt_1beat` (`W = 3` LOO) | `1.95% [1.57, 2.98]` (`N = 19`, `2,349` tot) | `1.95% [1.57, 2.98]` (`N = 19`, `2,344` qual / `2,349` tot) | EXACT MATCH |
| P2 AEON `beta_cross` (`1beat`) | `1.711 [1.429, 1.994]` | `1.711` (indep `[1.410, 2.011]`, joint `[1.409, 2.032]`) | EXACT MATCH |
| P2 AEON floor sweep (`[0,inf]` .. `[3.5,8.0] s`) | `31.66, 26.56, 21.37, 14.84, 12.13, 9.09%` | `31.66, 26.56, 21.37, 14.84, 12.13, 9.09%` | EXACT MATCH |
| P2 S09 `E_fixed` / `E_1beat` (`W = 3` LOO) | `31.76%` / `19.70%` (`N = 3`) | `31.76%` / `19.70%` (`N = 3`) | EXACT MATCH |
| P2 S09 `hunt_1beat` (`W = 3` LOO) | `2.03% [1.75, 3.73]` (`N = 4`, `601` tot) | `2.03% [1.75, 3.73]` (`N = 4`, `595` qual / `601` tot) | EXACT MATCH |
| P1 & P2 formal verdicts | `INCONCLUSIVE_LOW_SUPPORT` / `UNDERPOWERED_SECOND_OCEAN` | `INCONCLUSIVE_LOW_SUPPORT` / `UNDERPOWERED_SECOND_OCEAN` | EXACT MATCH |

### Plan ambiguities documented by the blind verifier

The blind verifier flagged five minor specification ambiguities in the frozen plan prose and checked both interpretations explicitly:
1. **Phase-2 `W = 5` and `W = 7` definition of `m_i`:** `slow_click_weber_phase2.py` reused local flanking gaps inside the `W`-gap window (giving `E_W5_1beat = 3.25%` on `6` AEON dates, `E_W7_1beat = 5.50%` on `2` dates), whereas track-LOO excluding all `W` gaps yields `13.18%` (`4` dates) and `0.55%` (`1` date, `2023-08-15`). Both are reported in the main report.
2. **Triplet totals (`qual` vs `all`):** The primary scorer reports `n_triplets_total` across all dates with `>= 1` triplet (including dates later dropped for `< 3` or `< 5` triplets), while `slow_click_weber_check.py` prints `qual / all` explicitly (e.g., `75 / 78` for Phase-2 AEON `E_1beat`). Date-level medians and CIs are identical.
3. **Standalone `W = 2` leave-pair-out log-ratio:** The blind verifier computed standalone leave-pair-out `W = 2` log-ratios (`10.75% [5.31, 17.41]` on `10` AEON dates; `17.32% [2.55, 23.85]` on `6` S09 dates), closely corroborating `W = 3` `E_1beat` (`11.26%` and `19.70%`).
4. **`beta_cross` bootstrap pairing:** Independent date resampling (`[1.410, 2.011]`) and joint same-date resampling (`[1.409, 2.032]`) match the primary scorer (`[1.429, 1.994]`) within Monte Carlo noise.
5. **`rho1_detrend` detrending domain:** Date-median vs pooled and track-wide vs contiguous-run linear detrending agree on the qualitative sign contrast (`SLOW` near `0` or negative, `-0.14` to `+0.004`; `HUNT` strongly positive, `+0.51` to `+0.82`).

### Raw-audio SHA-256 & `ffmpeg` decode spot check

Passing `--audio-dir-p2 "$D2"` to `experiments/slow_click_weber_check.py` verified exact byte counts, SHA-256 digests, stream geometry via `ffprobe`, and zero-error full decoding via `ffmpeg` on three pinned Phase-2 recordings:
- `AMAR370.20240601T230124Z.flac`: `52,670,773` B, `sha256=56773de0fdb6ac45...`, `4 ch @ 16,000 Hz`, `532.99 s`, decode OK.
- `AMAR700.20230815T090138Z.flac`: `56,298,954` B, `sha256=eb730fe3e85d01fa...`, `4 ch @ 16,000 Hz`, `533.00 s`, decode OK.
- `2023-12-09--00-00-00.flac`: `302,720,036` B, `sha256=4d6d8b19fa76eb44...`, `7 ch @ 200,000 Hz`, `600.00 s`, decode OK.

---

## 4. Reproducible post-hoc diagnostics & review amendments (`experiments/slow_click_weber_diagnostics.py`)

Updated after maintainer review on 2026-12-29 so **every** post-hoc check runs offline from committed TSVs (`python3 -I experiments/slow_click_weber_diagnostics.py`, exit code `0`, zero raw audio required):

- **Exploratory pooled P1+P2 AEON `E_1beat`:** `15.08% [8.52%, 19.10%]` (`13` dates, `112` triplets, LODO `[13.60%, 15.35%]`, `12/13 > 3.0%`, `0/13` in `1.4%–3.0%` [note `1/12` tight-bearing dates, `2023-09-07` at `2.68%`, lies inside `1.4%–3.0%`], `1/13 < 1.0%`).
- **All-slow-tracks interior-step & leave-longest-out test (vs shuffled gaps):**
  - Pure `[2.5, 10.0] s` `3–6`-gap groups: AEON longest-gap interior = `43/88` vs `43.6` expected (`perm p = 0.6025`); S09 `19/36` vs `16.6` expected (`perm p = 0.2608`).
  - Leave-longest-out adjacent pair `|Δg|/g`: AEON `3.70%` (`n = 280` pairs) vs `4.67%` shuffled (`p = 0.0130`), track-median `6.24%` (`41` tracks); S09 `13.29%` (`n = 56` pairs) vs `18.92%` shuffled (`p = 0.2169`), track-median `24.23%` (`27` tracks).
  - Showcase tracks leave-longest-out medians: only `P2T00123` (`0.5%`, usual gap `3.49 s` below the scored `3.5–8.0 s` band) stays below `1.5%`; the other seven stepped tracks span `2.3%–7.8%`, and S09 `2023-12-09` (`2.6%`) is one date recorded on both triangles (`TriA` / `TriB`).
- **Tight `0.018 ms` 3D-TDOA + `2.0 s` multipath-collapse audit (recomputed directly from committed `slow-click-weber-tight-tdoa-tracks.tsv` & `slow-click-weber-tight-tdoa-clicks.tsv`, `20` tracks, `734` clicks with per-click `t_pk_s`, `t_onset25_s`, `tau01_ms`, `tau02_ms`, `tau03_ms`):** Phase-2 AEON `13.01%` (`10` dates, `IQR [9.35%, 21.06%]`, `1/10` in `[1.4, 3.0]%`), Combined AEON `15.34%` (`12` dates, `IQR [9.60%, 22.49%]`, `11/12 > 3.0%`, `1/12` in `[1.4, 3.0]%` = `2023-09-07` at `2.68%`), Phase-2 S09 `21.62%` (`4` dates). Regenerating the tight-TDOA TSVs from pinned raw audio (`--export-tight-tdoa --audio-p1 "$D1" --audio-p2 "$D2"`) exited `0` with identical values.
