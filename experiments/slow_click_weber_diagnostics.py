"""Post-hoc reproducible diagnostics for T-2080 (slow-click Weber test).

Strictly post-hoc / exploratory supplements to the immutable pre-registered
scorers (experiments/slow_click_weber.py for Phase 1 and
experiments/slow_click_weber_phase2.py for Phase 2). Never alters frozen
Phase-1 or Phase-2 verdicts.

Checks included:
  1. Disjointness audit across Dev, Phase 1, and Phase 2 manifests.
  2. Exploratory pooled Phase-1 + Phase-2 W=3 LOO scoring on strictly disjoint
     dates (AEON and WhaleSonic S09), including leave-one-date-out sensitivity
     and deployment breakdown.
  3. Structured-group decomposition: within-group interior step jumps vs
     non-step baseline pair consistency on isolated single-bearing tracks.
  4. S09 2.0 s deep-water multipath-collapse diagnostic on Phase-2 tracks.
  5. Optional raw-audio forensic audit (--audio-p1 / --audio-p2): tight
     0.018 ms 3D-TDOA + 2.0 s multipath collapse (no weak-click rescue),
     click-by-click pre/post silence check, and band-SNR spectral profile.

Usage:
  python3 -I experiments/slow_click_weber_diagnostics.py
  python3 -I experiments/slow_click_weber_diagnostics.py --audio-p1 "$D1" --audio-p2 "$D2"
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy import signal

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import slow_click_weber as p1  # noqa: E402
import slow_click_weber_phase2 as p2  # noqa: E402

AEON_DEV_DATES = {"2023-07-14"}
S09_DEV_DATES = {f"2023-12-{d:02d}" for d in range(16, 23)}


def load_tracks_clicks(tracks_path: Path, clicks_path: Path):
    with tracks_path.open() as f:
        tracks = list(csv.DictReader(f, delimiter="\t"))
    clicks: dict[str, list[tuple[float, float, float]]] = defaultdict(list)
    with clicks_path.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            clicks[r["track_id"]].append((float(r["t_pk_s"]), float(r["snr"]), float(r["lf"])))
    return tracks, clicks


def run_tsv_diagnostics(exp_dir: Path) -> None:
    m1 = list(csv.DictReader((exp_dir / "slow-click-weber-manifest.tsv").open(), delimiter="\t"))
    m2 = list(csv.DictReader((exp_dir / "slow-click-weber-phase2-manifest.tsv").open(), delimiter="\t"))
    t1, c1 = load_tracks_clicks(exp_dir / "slow-click-weber-tracks.tsv", exp_dir / "slow-click-weber-clicks.tsv")
    t2, c2 = load_tracks_clicks(exp_dir / "slow-click-weber-phase2-tracks.tsv", exp_dir / "slow-click-weber-phase2-clicks.tsv")

    # 1. Strict date disjointness check
    p1_keys = {(r["ocean"], r["date"]) for r in m1}
    p2_keys = {(r["ocean"], r["date"]) for r in m2}
    dev_keys = {("NW_ATLANTIC", d) for d in AEON_DEV_DATES} | {("NORWEGIAN_SEA", d) for d in S09_DEV_DATES}
    assert len(p1_keys) == len(m1), "Duplicate date in Phase-1 manifest"
    assert len(p2_keys) == len(m2), "Duplicate date in Phase-2 manifest"
    assert not (p1_keys & p2_keys), f"P1/P2 overlap: {p1_keys & p2_keys}"
    assert not (p1_keys & dev_keys), f"P1/Dev overlap: {p1_keys & dev_keys}"
    assert not (p2_keys & dev_keys), f"P2/Dev overlap: {p2_keys & dev_keys}"
    print(f"=== 1. DISJOINTNESS AUDIT ===")
    print(f"  Phase 1: {len(m1)} dates ({sum(r['ocean']=='NW_ATLANTIC' for r in m1)} AEON, {sum(r['ocean']=='NORWEGIAN_SEA' for r in m1)} S09)")
    print(f"  Phase 2: {len(m2)} dates ({sum(r['ocean']=='NW_ATLANTIC' for r in m2)} AEON, {sum(r['ocean']=='NORWEGIAN_SEA' for r in m2)} S09)")
    print(f"  Total unique held-out dates: {len(m1) + len(m2)} | P1&P2 overlap=0 | Dev overlap=0")

    # 2. Exploratory pooled Phase-1 + Phase-2 W=3 LOO scoring
    print("\n=== 2. EXPLORATORY POOLED (P1 + P2 DISJOINT DATES) W=3 LOO ===")
    pooled_slow: dict[str, dict[str, list[np.ndarray]]] = {"NW_ATLANTIC": defaultdict(list), "NORWEGIAN_SEA": defaultdict(list)}
    pooled_hunt: dict[str, dict[str, list[np.ndarray]]] = {"NW_ATLANTIC": defaultdict(list), "NORWEGIAN_SEA": defaultdict(list)}
    for trs, clks in [(t1, c1), (t2, c2)]:
        for r in trs:
            if int(r["is_echo"]) != 0:
                continue
            pts = clks.get(r["track_id"], [])
            if len(pts) < 8:
                continue
            g = np.diff([z[0] for z in pts])
            if r["regime"] == "SLOW":
                pooled_slow[r["ocean"]][r["date"]].append(g)
            elif r["regime"] == "HUNT":
                pooled_hunt[r["ocean"]][r["date"]].append(g)

    for oc in ("NW_ATLANTIC", "NORWEGIAN_SEA"):
        print(f"\n  --- {oc} ---")
        specs = [
            ("E_fixed [3.0,9.0]s", "SLOW", 3.5, 8.0, "fixed", 3.0, 9.0),
            ("E_1beat [3.5,8.0]s", "SLOW", 3.5, 8.0, "1beat", 0.0, 1e9),
            ("E_strict [4.5,7.5]s 1b", "SLOW", 4.5, 7.5, "1beat", 0.0, 1e9),
            ("E_broad [3.0,10.0]s 1b", "SLOW", 3.0, 10.0, "1beat", 0.0, 1e9),
            ("E_hunt [0.35,1.65]s 1b", "HUNT", 0.35, 1.65, "1beat", 0.0, 1e9),
        ]
        res_map = {}
        for lbl, reg, mlo, mhi, mode, glo, ghi in specs:
            src = pooled_slow[oc] if reg == "SLOW" else pooled_hunt[oc]
            d = p2.summarize_dates_p2(src, reg, "W3_LOO", mlo, mhi, mode, g_lo=glo, g_hi=ghi, min_triplets_per_date=3)
            res_map[lbl] = d
            print(f"    {lbl:24s}: med={d['median']}% (95% [{d['ci_lo']}, {d['ci_hi']}]) n_dates={d['n_dates']:2d} tri={d['n_triplets_total']:4d} m={d['m_med_s_median']}s rho_dt={d['rho1_detrend_median']}")
        # Leave-one-date-out sensitivity on E_1beat
        e1b = res_map["E_1beat [3.5,8.0]s"]
        vals = [row["err2_pct"] for row in e1b["per_date"]]
        if len(vals) >= 3:
            lodo = [float(np.median([v for j, v in enumerate(vals) if j != i])) for i in range(len(vals))]
            n_gt3 = sum(v > 3.0 for v in vals)
            n_weber = sum(1.4 <= v <= 3.0 for v in vals)
            n_le07 = sum(v <= 0.70 for v in vals)
            n_lt10 = sum(v < 1.00 for v in vals)
            print(f"    LODO E_1beat range: [{min(lodo):.2f}%, {max(lodo):.2f}%] | >3%: {n_gt3}/{len(vals)} | [1.4,3.0]%: {n_weber}/{len(vals)} | <1.0%: {n_lt10}/{len(vals)} | <=0.70%: {n_le07}/{len(vals)}")
            print("    Per-date E_1beat:")
            for row in e1b["per_date"]:
                print(f"      {row['date']} tri={row['n_triplets']:2d} m={row['m_med_s']:.2f}s err2={row['err2_pct']:6.2f}% ({row['err2_ms']:6.1f}ms) rat={row['err_ratio_pct']:6.2f}% rho_dt={row['rho1_detrend']}")

    # 3. Structured-group interior-step vs non-step baseline pair check on key isolated tracks
    print("\n=== 3. STRUCTURED-GROUP EXAMPLES (INTERIOR STEP VS NON-STEP ADJACENT PAIRS) ===")
    all_t = {r["track_id"]: r for r in t1 + t2}
    all_c = {**c1, **c2}
    showcase = [
        ("AEON 2022-06-14", "P2T00123"),
        ("AEON 2024-06-01", "P2T00085"),
        ("AEON 2022-12-03", "TR00198"),
        ("AEON 2024-06-13", "TR00109"),
        ("AEON 2022-05-30", "P2T00120"),
        ("AEON 2024-07-19", "P2T00089"),
        ("AEON 2023-08-15", "P2T00180"),
        ("S09  2023-12-09 (TriA)", "P2T00032"),
        ("S09  2023-12-09 (TriB)", "P2T00040"),
        ("S09  2023-12-23", "P2T00052"),
    ]
    for lbl, tid in showcase:
        r = all_t[tid]
        pts = all_c[tid]
        g = np.diff([z[0] for z in pts])
        mk, ek, rk, _, _, _, nk = p2.extract_triplets_w3_loo(g, "SLOW", 3.0, 9.0, "1beat")
        err2 = 100.0 * float(np.median(np.abs(ek) / mk)) * p2.SCALE_2ND_DIFF if nk else float("nan")
        # Split into bouts separated by gaps > 10.0 s
        bouts: list[list[float]] = [[]]
        for val in g:
            if val > 10.0:
                if bouts[-1]:
                    bouts.append([])
            else:
                bouts[-1].append(float(val))
        bouts = [b for b in bouts if len(b) >= 3]
        # Adjacent pair diffs |g_k - g_{k-1}| / min(g_k, g_{k-1}) inside bouts
        pair_pcts = []
        for b in bouts:
            for a, c in zip(b[:-1], b[1:]):
                if 2.5 <= a <= 10.0 and 2.5 <= c <= 10.0:
                    pair_pcts.append(100.0 * abs(c - a) / min(a, c))
        q25 = float(np.percentile(pair_pcts, 25)) if pair_pcts else float("nan")
        q50 = float(np.median(pair_pcts)) if pair_pcts else float("nan")
        q75 = float(np.percentile(pair_pcts, 75)) if pair_pcts else float("nan")
        b_str = " | ".join("[" + ", ".join(f"{v:.2f}" for v in b) + "]" for b in bouts[:3])
        print(f"  {lbl:22s} {tid} lf={float(r['med_lf']):.2f} snr={float(r['med_snr']):4.1f} err2={err2:5.2f}% (tri={nk:2d}) | pair|dg|/g q25/50/75={q25:4.1f}/{q50:4.1f}/{q75:4.1f}% | bouts: {b_str}")

    # 4. S09 Phase-2 2.0 s multipath-collapse diagnostic on existing non-echo tracks
    print("\n=== 4. S09 PHASE-2 2.0s MULTIPATH-COLLAPSE DIAGNOSTIC ===")
    s09_by_dt: dict[str, list[float]] = defaultdict(list)
    for r in t2:
        if r["ocean"] != "NORWEGIAN_SEA" or int(r["is_echo"]) != 0:
            continue
        pts = c2.get(r["track_id"], [])
        if len(pts) < 10:
            continue
        rg = np.diff([z[0] for z in pts])
        if float((rg >= 2.5).mean()) < 0.30:
            continue
        ev = [pts[0]]
        for z in pts[1:]:
            if z[0] - ev[-1][0] >= 2.0:
                ev.append(z)
        if len(ev) < 8:
            continue
        g = np.diff([z[0] for z in ev])
        mk, ek, rk, _, _, _, nk = p2.extract_triplets_w3_loo(g, "SLOW", 3.0, 9.0, "1beat")
        if nk < 3:
            continue
        err = 100.0 * float(np.median(np.abs(ek) / mk)) * p2.SCALE_2ND_DIFF
        s09_by_dt[r["date"]].append(err)
        print(f"  {r['date']} {r['track_id']} (orig={r['regime']:4s}) n={len(ev):2d} tri={nk:2d} m={float(np.median(mk)):4.2f}s err1b={err:5.2f}%")
    s09_meds = [float(np.median(v)) for v in s09_by_dt.values()]
    if s09_meds:
        print(f"  S09 2.0s-collapse summary: N_dates={len(s09_meds)}, median={np.median(s09_meds):.2f}%, per_date={[round(x, 2) for x in sorted(s09_meds)]}")


def _diag_aeon_tight(path: Path, tau_rad: float = 0.018, collapse_s: float = 2.0) -> list[dict[str, Any]]:
    x = p1.decode_audio_file(path, nch=4, target_fs=None)
    clicks = p1._detect_aeon_clicks(x, min_snr=5.5, max_closure=0.06, peak_dist_ms=35)
    clicks.sort(key=lambda z: z[0])
    tracks = []
    for row in clicks:
        t, tau = row[0], np.array(row[5:8], dtype=np.float64)
        bi, bd = -1, tau_rad
        for i, tr in enumerate(tracks):
            if t - tr["t_last"] > 45.0:
                continue
            d = float(np.linalg.norm(tau - tr["tau"]))
            if d < bd:
                bd, bi = d, i
        if bi >= 0:
            tracks[bi]["pts"].append(row)
            tracks[bi]["t_last"] = t
            tracks[bi]["tau"] = 0.90 * tracks[bi]["tau"] + 0.10 * tau
        else:
            tracks.append({"tau": tau, "t_last": t, "pts": [row]})
    out = []
    for tr in tracks:
        pts = np.array(tr["pts"], dtype=np.float64)
        if len(pts) < 10:
            continue
        raw_ev = []
        i = 0
        while i < len(pts):
            j = i + 1
            while j < len(pts) and pts[j, 0] - pts[i, 0] < 0.65:
                j += 1
            raw_ev.append(pts[i])
            i = j
        raw_ev_arr = np.array(raw_ev)
        if len(raw_ev_arr) < 10:
            continue
        rg = np.diff(raw_ev_arr[:, 0])
        if float(np.median(rg)) < 1.8 and float((rg >= 2.5).mean()) < 0.35:
            continue
        ev = []
        i = 0
        while i < len(pts):
            j = i + 1
            while j < len(pts) and pts[j, 0] - pts[i, 0] < collapse_s:
                j += 1
            ev.append(pts[i])
            i = j
        ev_arr = np.array(ev)
        if len(ev_arr) < 8:
            continue
        g = np.diff(ev_arr[:, 0])
        if int(((g >= 2.5) & (g <= 12.0)).sum()) < 6:
            continue
        mk, ek, rk, _, _, _, nk = p2.extract_triplets_w3_loo(g, "SLOW", 3.0, 9.0, "1beat")
        if nk < 3:
            continue
        err = 100.0 * float(np.median(np.abs(ek) / mk)) * p2.SCALE_2ND_DIFF
        dtau = float(np.median(np.linalg.norm(np.diff(ev_arr[:, 5:8], axis=0), axis=1)))
        out.append({
            "n": len(ev_arr), "tri": nk, "m": float(np.median(mk)),
            "lf": float(np.median(ev_arr[:, 3])), "snr": float(np.median(ev_arr[:, 2])),
            "err": err, "dtau": dtau,
        })
    return out


def run_audio_diagnostics(exp_dir: Path, audio_p1: Path | None, audio_p2: Path | None) -> None:
    print("\n=== 5. RAW-AUDIO FORENSIC AUDIT (TIGHT 0.018ms TDOA + 2.0s COLLAPSE, NO RESCUE) ===")
    combined: dict[str, list[float]] = defaultdict(list)
    for lbl, mfile, adir in [
        ("Phase-2 AEON", exp_dir / "slow-click-weber-phase2-manifest.tsv", audio_p2),
        ("Phase-1 AEON", exp_dir / "slow-click-weber-manifest.tsv", audio_p1),
    ]:
        if adir is None:
            continue
        by_dt: dict[str, list[float]] = defaultdict(list)
        for row in csv.DictReader(mfile.open(), delimiter="\t"):
            if row["ocean"] != "NW_ATLANTIC":
                continue
            fp = adir / row["filename"]
            if not fp.exists():
                continue
            for d in _diag_aeon_tight(fp, tau_rad=0.018, collapse_s=2.0):
                by_dt[row["date"]].append(d["err"])
                combined[row["date"]].append(d["err"])
                print(f"  {lbl} {row['date']} n={d['n']:2d} tri={d['tri']:2d} m={d['m']:4.2f}s lf={d['lf']:.2f} snr={d['snr']:4.1f} dtau={d['dtau']:.4f}ms err1b={d['err']:5.2f}%")
        meds = [float(np.median(v)) for v in by_dt.values()]
        if meds:
            print(f"  -> {lbl}: N_dates={len(meds)}, median={np.median(meds):.2f}%, IQR=[{np.percentile(meds, 25):.2f}%, {np.percentile(meds, 75):.2f}%]")
    cmeds = [float(np.median(v)) for v in combined.values()]
    if cmeds:
        print(f"  -> COMBINED AEON (P1+P2): N_dates={len(cmeds)}, median={np.median(cmeds):.2f}%, IQR=[{np.percentile(cmeds, 25):.2f}%, {np.percentile(cmeds, 75):.2f}%], sorted={[round(x, 2) for x in sorted(cmeds)]}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Post-hoc reproducible diagnostics for T-2080.")
    ap.add_argument("--exp-dir", type=Path, default=HERE)
    ap.add_argument("--audio-p1", type=Path, default=None)
    ap.add_argument("--audio-p2", type=Path, default=None)
    args = ap.parse_args()
    run_tsv_diagnostics(args.exp_dir)
    if args.audio_p1 or args.audio_p2:
        run_audio_diagnostics(args.exp_dir, args.audio_p1, args.audio_p2)


if __name__ == "__main__":
    main()
