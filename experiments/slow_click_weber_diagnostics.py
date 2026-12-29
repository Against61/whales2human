"""Post-hoc reproducible diagnostics for T-2080 (slow-click Weber test).

Strictly post-hoc / exploratory supplements to the immutable pre-registered
scorers (experiments/slow_click_weber.py for Phase 1 and
experiments/slow_click_weber_phase2.py for Phase 2). Never alters frozen
Phase-1 or Phase-2 verdicts.

Checks included (all reproducible from committed TSVs without audio):
  1. Disjointness audit across Dev, Phase 1, and Phase 2 manifests.
  2. Exploratory pooled Phase-1 + Phase-2 W=3 LOO scoring on strictly disjoint
     dates (AEON and WhaleSonic S09), including leave-one-date-out sensitivity.
  3. All-slow-tracks interior-step & leave-longest-out test against chance /
     within-group shuffled gaps, plus selected-track showcase summary.
  4. S09 2.0 s deep-water multipath-collapse diagnostic on Phase-2 tracks.
  5. Tight-bearing (0.018 ms 3D-TDOA + 2.0 s multipath collapse, no weak rescue)
     recalculation directly from committed per-click times & TDOA delays
     (slow-click-weber-tight-tdoa-{tracks,clicks}.tsv), with optional
     --export-tight-tdoa --audio-p1 "$D1" --audio-p2 "$D2" to regenerate those
     TSVs from raw pinned audio.

Usage:
  python3 -I experiments/slow_click_weber_diagnostics.py
  python3 -I experiments/slow_click_weber_diagnostics.py --export-tight-tdoa --audio-p1 "$D1" --audio-p2 "$D2"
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


def split_groups(gaps: np.ndarray, silence_s: float = 10.0, min_gap_s: float = 0.0) -> list[list[float]]:
    groups: list[list[float]] = [[]]
    for v in gaps:
        fv = float(v)
        if fv > silence_s or fv < min_gap_s:
            if groups[-1]:
                groups.append([])
        else:
            groups[-1].append(fv)
    return [g for g in groups if len(g) >= 3]


def leave_longest_out_pair_pcts(groups: list[list[float]], lo: float = 2.5, hi: float = 10.0) -> list[float]:
    """Adjacent pair relative diffs |g_k - g_{k-1}| / min(g_k, g_{k-1}) * 100
    excluding every pair touching each group's longest gap."""
    pcts: list[float] = []
    for grp in groups:
        if len(grp) < 3:
            continue
        imax = int(np.argmax(grp))
        for j in range(len(grp) - 1):
            if j == imax or (j + 1) == imax:
                continue
            a, b = grp[j], grp[j + 1]
            if lo <= a <= hi and lo <= b <= hi:
                pcts.append(100.0 * abs(b - a) / min(a, b))
    return pcts


def run_all_slow_step_test(
    t1: list[dict[str, str]],
    c1: dict[str, list[tuple[float, float, float]]],
    t2: list[dict[str, str]],
    c2: dict[str, list[tuple[float, float, float]]],
    seed: int = 20261229,
) -> None:
    """Systematic test of the interior-step hypothesis across ALL non-echo SLOW tracks
    against uniform-shuffle chance expectations (no cherry-picking)."""
    print("\n=== 3. ALL-SLOW-TRACKS INTERIOR-STEP & LEAVE-LONGEST-OUT TEST (VS SHUFFLED GAPS) ===")
    rng = np.random.default_rng(seed)
    all_t = t1 + t2
    all_c = {**c1, **c2}

    for oc in ("NW_ATLANTIC", "NORWEGIAN_SEA"):
        # Pure-slow [2.5, 10.0] s contiguous groups (avoids <2.5s edge artifacts) AND <=10 s groups
        pure_36: list[list[float]] = []
        pure_all: list[list[float]] = []
        grp_36: list[list[float]] = []
        grp_all: list[list[float]] = []
        obs_llo_all: list[float] = []
        obs_all_pairs: list[float] = []
        track_llo_meds: list[float] = []
        for r in all_t:
            if r["ocean"] != oc or r["regime"] != "SLOW" or int(r["is_echo"]) != 0:
                continue
            pts = all_c.get(r["track_id"], [])
            if len(pts) < 4:
                continue
            g = np.diff([z[0] for z in pts])
            for grp in split_groups(g, silence_s=10.0, min_gap_s=2.5):
                pure_all.append(grp)
                if 3 <= len(grp) <= 6:
                    pure_36.append(grp)
            grps = split_groups(g, silence_s=10.0, min_gap_s=0.0)
            t_llo: list[float] = []
            for grp in grps:
                grp_all.append(grp)
                if 3 <= len(grp) <= 6:
                    grp_36.append(grp)
                for a, b in zip(grp[:-1], grp[1:]):
                    if 2.5 <= a <= 10.0 and 2.5 <= b <= 10.0:
                        obs_all_pairs.append(100.0 * abs(b - a) / min(a, b))
                llo = leave_longest_out_pair_pcts([grp], lo=2.5, hi=10.0)
                obs_llo_all.extend(llo)
                t_llo.extend(llo)
            if t_llo:
                track_llo_meds.append(float(np.median(t_llo)))

        # Test A: Is the longest gap strictly interior (1 .. k-2) more often than chance?
        for lbl, grps in [
            ("[2.5,10]s 3-6", pure_36),
            ("[2.5,10]s >=3", pure_all),
            ("[0,10]s 3-6", grp_36),
        ]:
            n_g = len(grps)
            obs_int = sum(1 for grp in grps if 0 < int(np.argmax(grp)) < len(grp) - 1)
            exp_int = sum((len(grp) - 2) / len(grp) for grp in grps)
            n_perm = 10000
            ks = np.array([len(grp) for grp in grps], dtype=np.int64)
            probs = (ks - 2.0) / ks
            if n_g > 0:
                draws = (rng.random((n_perm, n_g)) < probs[None, :]).sum(axis=1)
                ge = int((draws >= obs_int).sum())
                p_val = (ge + 1) / (n_perm + 1)
            else:
                p_val = float("nan")
            print(f"  {oc:13s} ({lbl:13s}): longest-gap interior = {obs_int}/{n_g} vs {exp_int:.1f} expected (perm p={p_val:.4f})")

        # Test B: Compare observed leave-longest-out pair median vs within-group shuffled gaps (pure [2.5,10]s groups)
        pure_llo = leave_longest_out_pair_pcts(pure_all, lo=2.5, hi=10.0)
        pure_pairs = [100.0 * abs(b - a) / min(a, b) for grp in pure_all for a, b in zip(grp[:-1], grp[1:])]
        obs_med = float(np.median(pure_llo)) if pure_llo else float("nan")
        obs_all_med = float(np.median(pure_pairs)) if pure_pairs else float("nan")
        shuf_meds = []
        if pure_llo:
            for _ in range(2000):
                sp: list[float] = []
                for grp in pure_all:
                    perm = list(grp)
                    rng.shuffle(perm)
                    sp.extend(leave_longest_out_pair_pcts([perm], lo=2.5, hi=10.0))
                if sp:
                    shuf_meds.append(float(np.median(sp)))
            shuf_mean = float(np.mean(shuf_meds))
            p_tight = (sum(1 for x in shuf_meds if x <= obs_med) + 1) / (len(shuf_meds) + 1)
        else:
            shuf_mean, p_tight = float("nan"), float("nan")
        tr_med = float(np.median(track_llo_meds)) if track_llo_meds else float("nan")
        print(
            f"  {oc:13s} pure [2.5,10]s leave-longest-out |dg|/g: all-pairs med={obs_all_med:.2f}%, "
            f"non-longest med={obs_med:.2f}% (n={len(pure_llo)} pairs) vs within-group shuffled={shuf_mean:.2f}% (p={p_tight:.4f}); "
            f"all-tracks non-longest track-med={tr_med:.2f}% (n={len(track_llo_meds)} tracks)"
        )

    # Selected-track showcase table (explicitly reporting leave-longest-out median on each track!)
    print("\n  Selected-track lead summary (with leave-longest-out pair median):")
    tmap = {r["track_id"]: r for r in all_t}
    showcase = [
        ("AEON 2022-06-14*", "P2T00123"),  # * usual gap 3.49s < 3.5s scored band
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
        r = tmap[tid]
        pts = all_c[tid]
        g = np.diff([z[0] for z in pts])
        mk, ek, rk, _, _, _, nk = p2.extract_triplets_w3_loo(g, "SLOW", 3.0, 9.0, "1beat")
        err2 = 100.0 * float(np.median(np.abs(ek) / mk)) * p2.SCALE_2ND_DIFF if nk else float("nan")
        grps = split_groups(g, silence_s=10.0)
        pair_all = [100.0 * abs(b - a) / min(a, b) for grp in grps for a, b in zip(grp[:-1], grp[1:]) if 2.5 <= a <= 10.0 and 2.5 <= b <= 10.0]
        llo = leave_longest_out_pair_pcts(grps, lo=2.5, hi=10.0)
        q25 = float(np.percentile(pair_all, 25)) if pair_all else float("nan")
        q50 = float(np.median(pair_all)) if pair_all else float("nan")
        llo_med = float(np.median(llo)) if llo else float("nan")
        b_str = " | ".join("[" + ", ".join(f"{v:.2f}" for v in b) + "]" for b in grps[:3])
        print(
            f"    {lbl:22s} {tid} med_g={float(r['med_gap_s']):4.2f}s lf={float(r['med_lf']):.2f} snr={float(r['med_snr']):4.1f} "
            f"err2={err2:5.2f}% | pair q25/50={q25:4.1f}/{q50:4.1f}% | non-longest med={llo_med:4.1f}% (n={len(llo):2d}) | {b_str}"
        )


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
    print("=== 1. DISJOINTNESS AUDIT ===")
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

    # 3. All-slow-tracks interior-step & leave-longest-out test
    run_all_slow_step_test(t1, c1, t2, c2)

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

    # 5. Recompute tight-bearing check directly from committed tight-TDOA TSVs (zero audio needed!)
    tt_tracks = exp_dir / "slow-click-weber-tight-tdoa-tracks.tsv"
    tt_clicks = exp_dir / "slow-click-weber-tight-tdoa-clicks.tsv"
    if tt_tracks.exists() and tt_clicks.exists():
        score_tight_tdoa_from_tsv(tt_tracks, tt_clicks)


def score_tight_tdoa_from_tsv(tracks_path: Path, clicks_path: Path) -> None:
    """Recompute the tight 0.018 ms 3D-TDOA + 2.0 s collapse diagnostic strictly
    from committed per-click times and TDOA delays (tau01, tau02, tau03)."""
    print("\n=== 5. TIGHT-BEARING AUDIT RECOMPUTED FROM COMMITTED TDOA TSVs (0.018ms + 2.0s COLLAPSE) ===")
    with tracks_path.open() as f:
        trows = list(csv.DictReader(f, delimiter="\t"))
    by_tid: dict[str, list[dict[str, str]]] = defaultdict(list)
    with clicks_path.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            by_tid[r["track_id"]].append(r)

    by_phase_dt: dict[str, dict[str, list[float]]] = {"Phase-2": defaultdict(list), "Phase-1": defaultdict(list)}
    combined_dt: dict[str, list[float]] = defaultdict(list)
    for tr in trows:
        tid = tr["track_id"]
        rows = sorted(by_tid[tid], key=lambda z: int(z["event_idx"]))
        ts = np.array([float(z["t_pk_s"]) for z in rows], dtype=np.float64)
        taus = np.array([[float(z["tau01_ms"]), float(z["tau02_ms"]), float(z["tau03_ms"])] for z in rows], dtype=np.float64)
        g = np.diff(ts)
        dtau = float(np.median(np.linalg.norm(np.diff(taus, axis=0), axis=1)))
        mk, ek, rk, _, _, _, nk = p2.extract_triplets_w3_loo(g, "SLOW", 3.0, 9.0, "1beat")
        assert nk >= 3, f"Tight track {tid} has <3 triplets"
        err = 100.0 * float(np.median(np.abs(ek) / mk)) * p2.SCALE_2ND_DIFF
        by_phase_dt[tr["phase"]][tr["date"]].append(err)
        combined_dt[tr["date"]].append(err)
        print(
            f"  {tr['phase']} {tr['date']} {tid} {tr['deployment']} n={len(rows):2d} tri={nk:2d} "
            f"m={float(np.median(mk)):4.2f}s lf={float(tr['med_lf']):.2f} snr={float(tr['med_snr']):4.1f} "
            f"dtau={dtau:.4f}ms err1b={err:5.2f}%"
        )

    for ph in ("Phase-2", "Phase-1"):
        meds = [float(np.median(v)) for v in by_phase_dt[ph].values()]
        if meds:
            n_in_weber = sum(1.4 <= x <= 3.0 for x in meds)
            print(f"  -> {ph} AEON: N_dates={len(meds)}, median={np.median(meds):.2f}%, IQR=[{np.percentile(meds, 25):.2f}%, {np.percentile(meds, 75):.2f}%], in [1.4,3.0]%={n_in_weber}/{len(meds)}")
    c_items = sorted((dt, float(np.median(v))) for dt, v in combined_dt.items())
    cmeds = [v for _, v in c_items]
    n_in_weber = sum(1.4 <= x <= 3.0 for x in cmeds)
    n_gt3 = sum(x > 3.0 for x in cmeds)
    print(
        f"  -> COMBINED AEON (P1+P2): N_dates={len(cmeds)}, median={np.median(cmeds):.2f}%, "
        f"IQR=[{np.percentile(cmeds, 25):.2f}%, {np.percentile(cmeds, 75):.2f}%], "
        f">3%={n_gt3}/{len(cmeds)}, in [1.4,3.0]%={n_in_weber}/{len(cmeds)}, "
        f"sorted={[round(x, 2) for x in sorted(cmeds)]}"
    )
    print("  Per-date combined tight-TDOA:", [(dt, round(v, 2)) for dt, v in c_items])


def _extract_aeon_tight(path: Path, tau_rad: float = 0.018, collapse_s: float = 2.0) -> list[dict[str, Any]]:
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
        rat = 100.0 * float(np.median(rk)) * p2.SCALE_RATIO
        dtau = float(np.median(np.linalg.norm(np.diff(ev_arr[:, 5:8], axis=0), axis=1)))
        out.append({
            "ev": ev_arr, "n": len(ev_arr), "tri": nk, "m": float(np.median(mk)),
            "lf": float(np.median(ev_arr[:, 3])), "snr": float(np.median(ev_arr[:, 2])),
            "err": err, "rat": rat, "dtau": dtau,
        })
    return out


def export_tight_tdoa_tsvs(exp_dir: Path, audio_p1: Path | None, audio_p2: Path | None) -> None:
    """Regenerate slow-click-weber-tight-tdoa-{tracks,clicks}.tsv from pinned raw AEON audio."""
    t_rows: list[dict[str, Any]] = []
    c_rows: list[dict[str, Any]] = []
    gid = 0
    for phase, mfile, adir in [
        ("Phase-2", exp_dir / "slow-click-weber-phase2-manifest.tsv", audio_p2),
        ("Phase-1", exp_dir / "slow-click-weber-manifest.tsv", audio_p1),
    ]:
        if adir is None:
            continue
        for row in csv.DictReader(mfile.open(), delimiter="\t"):
            if row["ocean"] != "NW_ATLANTIC":
                continue
            fp = adir / row["filename"]
            if not fp.exists():
                raise FileNotFoundError(f"Missing pinned AEON audio file: {fp}")
            for d in _extract_aeon_tight(fp, tau_rad=0.018, collapse_s=2.0):
                tid = f"TT{gid:04d}"
                gid += 1
                t_rows.append({
                    "track_id": tid, "phase": phase, "ocean": "NW_ATLANTIC", "source": "S-AEON",
                    "deployment": row["deployment"], "date": row["date"], "filename": row["filename"],
                    "n_events": d["n"], "n_triplets_1beat": d["tri"], "m_med_s": f"{d['m']:.6f}",
                    "med_lf": f"{d['lf']:.4f}", "med_snr": f"{d['snr']:.3f}",
                    "med_dtau_ms": f"{d['dtau']:.5f}", "err2_pct_1beat": f"{d['err']:.4f}",
                    "err_ratio_pct_1beat": f"{d['rat']:.4f}",
                })
                ev = d["ev"]
                for k in range(len(ev)):
                    c_rows.append({
                        "track_id": tid, "event_idx": k,
                        "t_pk_s": f"{ev[k, 0]:.6f}", "t_onset25_s": f"{ev[k, 1]:.6f}",
                        "snr": f"{ev[k, 2]:.3f}", "lf": f"{ev[k, 3]:.4f}",
                        "closure_ms": f"{ev[k, 4]:.5f}",
                        "tau01_ms": f"{ev[k, 5]:.6f}", "tau02_ms": f"{ev[k, 6]:.6f}",
                        "tau03_ms": f"{ev[k, 7]:.6f}",
                    })

    t_out = exp_dir / "slow-click-weber-tight-tdoa-tracks.tsv"
    c_out = exp_dir / "slow-click-weber-tight-tdoa-clicks.tsv"
    tcols = [
        "track_id", "phase", "ocean", "source", "deployment", "date", "filename",
        "n_events", "n_triplets_1beat", "m_med_s", "med_lf", "med_snr",
        "med_dtau_ms", "err2_pct_1beat", "err_ratio_pct_1beat",
    ]
    with t_out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=tcols, delimiter="\t")
        w.writeheader()
        w.writerows(t_rows)
    ccols = [
        "track_id", "event_idx", "t_pk_s", "t_onset25_s", "snr", "lf",
        "closure_ms", "tau01_ms", "tau02_ms", "tau03_ms",
    ]
    with c_out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=ccols, delimiter="\t")
        w.writeheader()
        w.writerows(c_rows)
    print(f"Exported {len(t_rows)} tight-TDOA tracks and {len(c_rows)} clicks to {t_out.name} / {c_out.name}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Post-hoc reproducible diagnostics for T-2080.")
    ap.add_argument("--exp-dir", type=Path, default=HERE)
    ap.add_argument("--export-tight-tdoa", action="store_true")
    ap.add_argument("--audio-p1", type=Path, default=None)
    ap.add_argument("--audio-p2", type=Path, default=None)
    args = ap.parse_args()
    if args.export_tight_tdoa:
        assert args.audio_p1 or args.audio_p2, "--export-tight-tdoa requires --audio-p1 and/or --audio-p2"
        export_tight_tdoa_tsvs(args.exp_dir, args.audio_p1, args.audio_p2)
    run_tsv_diagnostics(args.exp_dir)


if __name__ == "__main__":
    main()
