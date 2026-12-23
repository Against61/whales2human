#!/usr/bin/env python3
"""Blind independent verification script for T-2080 (PR #2080).

Implemented strictly from the two frozen plans:
  - experiments/slow-click-weber-plan.md (Phase 1)
  - experiments/slow-click-weber-phase2-plan.md (Phase 2)

Reads only the pinned Phase-1 and Phase-2 manifest/tracks/clicks TSV files
(plus optional local Phase-2 audio files when --audio-dir-p2 is provided).
"""

from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import math
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

# Frozen constants from slow-click-weber-plan.md and slow-click-weber-phase2-plan.md
MAD_SCALE = 1.4826
ERR2_SCALE = MAD_SCALE / math.sqrt(1.5)
RATIO_SCALE = MAD_SCALE / math.sqrt(2.0)

PHASE1_SEED = 20261223
PHASE2_SEED = 20261224
DEFAULT_BOOT = 5000

DEV_DATES = {
    "NW_ATLANTIC": {"2023-07-14"},
    "NORWEGIAN_SEA": {f"2023-12-{day:02d}" for day in range(16, 23)},
}

FIXED_SWEEP: List[Tuple[str, float, float]] = [
    ("[0, inf]", 0.0, float("inf")),
    ("[2.0, 15.0] s", 2.0, 15.0),
    ("[2.5, 11.0] s", 2.5, 11.0),
    ("[3.0, 9.0] s", 3.0, 9.0),
    ("[3.0, 8.5] s", 3.0, 8.5),
    ("[3.5, 8.0] s", 3.5, 8.0),
]

DEFAULT_SPOT_CHECK_FILES = [
    "AMAR370.20240601T230124Z.flac",
    "AMAR700.20230815T090138Z.flac",
    "2023-12-09--00-00-00.flac",
]

EXPECTED_AUDIO_SPEC = {
    "NW_ATLANTIC": (4, 16000),
    "NORWEGIAN_SEA": (7, 200000),
}


@dataclass(frozen=True)
class Track:
    track_id: str
    ocean: str
    source: str
    deployment: str
    date: str
    role: str
    filename: str
    subarray: str
    regime: str
    is_echo: int
    isolated: int
    n_events: int
    med_gap_s: float
    med_lf: float
    med_snr: float
    med_closure_ms: float
    mad_peak_onset_ms: float
    dbl_miss_rate: float
    split_rate: float


@dataclass(frozen=True)
class Click:
    track_id: str
    event_idx: int
    t_pk_s: float
    t_onset25_s: float
    snr: float
    lf: float
    closure_ms: float


@dataclass(frozen=True)
class TripletObs:
    date: str
    deployment: str
    track_id: str
    u_i: float
    abs_e_i: float
    m_i: float
    g_prev: float
    g_curr: float
    g_next: float


@dataclass(frozen=True)
class DateSummary:
    date: str
    deployment: str
    n_triplets: int
    err2_pct: float
    err2_ms: float
    m_med_s: float
    err_ratio_pct: float
    rho1: float


@dataclass(frozen=True)
class MetricSummary:
    name: str
    n_dates: int
    n_triplets_qual: int
    n_triplets_all: int
    median_pct: float
    ci_lo_pct: float
    ci_hi_pct: float
    mean_pct: float
    lodo_min_pct: float
    lodo_max_pct: float
    median_ms: float
    m_med_s: float
    err_ratio_pct: float
    rho1_date_med: float
    rho1_pooled: float
    date_rows: Dict[str, DateSummary]


def load_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_tracks(path: Path) -> List[Track]:
    out: List[Track] = []
    for r in load_tsv(path):
        out.append(
            Track(
                track_id=r["track_id"],
                ocean=r["ocean"],
                source=r["source"],
                deployment=r["deployment"],
                date=r["date"],
                role=r["role"],
                filename=r["filename"],
                subarray=r["subarray"],
                regime=r["regime"],
                is_echo=int(r["is_echo"]),
                isolated=int(r["isolated"]),
                n_events=int(r["n_events"]),
                med_gap_s=float(r["med_gap_s"]),
                med_lf=float(r["med_lf"]),
                med_snr=float(r["med_snr"]),
                med_closure_ms=float(r["med_closure_ms"]),
                mad_peak_onset_ms=float(r["mad_peak_onset_ms"]),
                dbl_miss_rate=float(r["dbl_miss_rate"]),
                split_rate=float(r["split_rate"]),
            )
        )
    return out


def load_clicks(path: Path) -> Dict[str, List[Click]]:
    by_tid: Dict[str, List[Click]] = collections.defaultdict(list)
    for r in load_tsv(path):
        by_tid[r["track_id"]].append(
            Click(
                track_id=r["track_id"],
                event_idx=int(r["event_idx"]),
                t_pk_s=float(r["t_pk_s"]),
                t_onset25_s=float(r["t_onset25_s"]),
                snr=float(r["snr"]),
                lf=float(r["lf"]),
                closure_ms=float(r["closure_ms"]),
            )
        )
    for tid in by_tid:
        by_tid[tid].sort(key=lambda c: c.event_idx)
    return by_tid


def is_hisnr(track: Track) -> bool:
    if track.regime != "SLOW":
        return False
    snr_thr = 10.0 if track.ocean == "NW_ATLANTIC" else 8.0
    return track.med_snr >= snr_thr and track.isolated == 1


def safe_corr(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 3:
        return float("nan")
    sx = float(np.std(x))
    sy = float(np.std(y))
    if sx == 0.0 or sy == 0.0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def bootstrap_median_ci(
    values: Sequence[float], n_boot: int, seed: int
) -> Tuple[float, float]:
    arr = np.asarray(values, dtype=np.float64)
    if len(arr) == 0:
        return float("nan"), float("nan")
    if len(arr) == 1:
        v = float(arr[0])
        return v, v
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(arr), size=(n_boot, len(arr)))
    meds = np.median(arr[idx], axis=1)
    lo, hi = np.percentile(meds, [2.5, 97.5])
    return float(lo), float(hi)


def lodo_range(values: Sequence[float]) -> Tuple[float, float]:
    arr = np.asarray(values, dtype=np.float64)
    if len(arr) <= 1:
        v = float(arr[0]) if len(arr) == 1 else float("nan")
        return v, v
    meds = [float(np.median(np.delete(arr, i))) for i in range(len(arr))]
    return min(meds), max(meds)


def extract_triplets_flanking(
    tracks: Sequence[Track],
    clicks_by_tid: Dict[str, List[Click]],
    window_w: int,
    m_lo: float,
    m_hi: float,
    win_filter: Callable[[np.ndarray, float], bool],
    use_onset25: bool = False,
) -> Tuple[List[TripletObs], int]:
    """Extract triplets using local flanking gaps inside a W-gap window (W=5, 7, 13)."""
    assert window_w >= 5 and window_w % 2 == 1
    half = window_w // 2
    obs: List[TripletObs] = []
    n_in_band = 0
    for tr in tracks:
        cs = clicks_by_tid.get(tr.track_id)
        if not cs or len(cs) < window_w + 1:
            continue
        t = np.array([c.t_onset25_s if use_onset25 else c.t_pk_s for c in cs], dtype=np.float64)
        g = np.diff(t)
        m_len = len(g)
        for i in range(half, m_len - half):
            win = g[i - half : i + half + 1]
            out_gaps = np.concatenate((g[i - half : i - 1], g[i + 2 : i + half + 1]))
            m_i = float(np.median(out_gaps))
            if not (m_lo <= m_i <= m_hi):
                continue
            n_in_band += 1
            if not win_filter(win, m_i):
                continue
            e_i = float(g[i] - 0.5 * (g[i - 1] + g[i + 1]))
            obs.append(
                TripletObs(
                    date=tr.date,
                    deployment=tr.deployment,
                    track_id=tr.track_id,
                    u_i=abs(e_i) / m_i,
                    abs_e_i=abs(e_i),
                    m_i=m_i,
                    g_prev=float(g[i - 1]),
                    g_curr=float(g[i]),
                    g_next=float(g[i + 1]),
                )
            )
    return obs, n_in_band


def extract_triplets_track_loo(
    tracks: Sequence[Track],
    clicks_by_tid: Dict[str, List[Click]],
    window_w: int,
    coarse_lo: float,
    coarse_hi: float,
    m_lo: float,
    m_hi: float,
    win_filter: Callable[[np.ndarray, float], bool],
    min_other: int = 4,
    use_onset25: bool = False,
) -> Tuple[List[TripletObs], int]:
    """Phase-2 leave-window-out triplets (primary W=3, coarse band, >=4 other gaps)."""
    assert window_w >= 3 and window_w % 2 == 1
    half = window_w // 2
    obs: List[TripletObs] = []
    n_in_band = 0
    for tr in tracks:
        cs = clicks_by_tid.get(tr.track_id)
        if not cs or len(cs) < window_w + 1:
            continue
        t = np.array([c.t_onset25_s if use_onset25 else c.t_pk_s for c in cs], dtype=np.float64)
        g = np.diff(t)
        m_len = len(g)
        for i in range(half, m_len - half):
            win = g[i - half : i + half + 1]
            mask = np.ones(m_len, dtype=bool)
            mask[i - half : i + half + 1] = False
            other = g[mask]
            other = other[(other >= coarse_lo) & (other <= coarse_hi)]
            if len(other) < min_other:
                continue
            m_i = float(np.median(other))
            if not (m_lo <= m_i <= m_hi):
                continue
            n_in_band += 1
            if not win_filter(win, m_i):
                continue
            e_i = float(g[i] - 0.5 * (g[i - 1] + g[i + 1]))
            obs.append(
                TripletObs(
                    date=tr.date,
                    deployment=tr.deployment,
                    track_id=tr.track_id,
                    u_i=abs(e_i) / m_i,
                    abs_e_i=abs(e_i),
                    m_i=m_i,
                    g_prev=float(g[i - 1]),
                    g_curr=float(g[i]),
                    g_next=float(g[i + 1]),
                )
            )
    return obs, n_in_band


def summarize_triplets(
    name: str,
    obs: Sequence[TripletObs],
    min_triplets: int,
    n_boot: int,
    seed: int,
) -> MetricSummary:
    by_date: Dict[str, List[TripletObs]] = collections.defaultdict(list)
    for o in obs:
        by_date[o.date].append(o)

    date_rows: Dict[str, DateSummary] = {}
    pooled_z0: List[float] = []
    pooled_z1: List[float] = []

    for d in sorted(by_date):
        items = by_date[d]
        if len(items) < min_triplets:
            continue
        u_arr = np.array([x.u_i for x in items], dtype=np.float64)
        e_arr = np.array([x.abs_e_i for x in items], dtype=np.float64)
        m_arr = np.array([x.m_i for x in items], dtype=np.float64)
        lr_arr = np.array([abs(math.log(x.g_next / x.g_curr)) for x in items], dtype=np.float64)

        z0 = np.array([np.clip(math.log(x.g_prev / x.m_i), -0.3, 0.3) for x in items], dtype=np.float64)
        z1 = np.array([np.clip(math.log(x.g_curr / x.m_i), -0.3, 0.3) for x in items], dtype=np.float64)
        pooled_z0.extend(z0.tolist())
        pooled_z1.extend(z1.tolist())

        date_rows[d] = DateSummary(
            date=d,
            deployment=items[0].deployment,
            n_triplets=len(items),
            err2_pct=float(100.0 * np.median(u_arr) * ERR2_SCALE),
            err2_ms=float(1000.0 * np.median(e_arr) * ERR2_SCALE),
            m_med_s=float(np.median(m_arr)),
            err_ratio_pct=float(100.0 * np.median(lr_arr) * RATIO_SCALE),
            rho1=safe_corr(z0, z1),
        )

    qual_dates = sorted(date_rows)
    n_dates = len(qual_dates)
    n_trip_qual = sum(date_rows[d].n_triplets for d in qual_dates)
    n_trip_all = len(obs)

    if n_dates == 0:
        return MetricSummary(
            name=name,
            n_dates=0,
            n_triplets_qual=0,
            n_triplets_all=n_trip_all,
            median_pct=float("nan"),
            ci_lo_pct=float("nan"),
            ci_hi_pct=float("nan"),
            mean_pct=float("nan"),
            lodo_min_pct=float("nan"),
            lodo_max_pct=float("nan"),
            median_ms=float("nan"),
            m_med_s=float("nan"),
            err_ratio_pct=float("nan"),
            rho1_date_med=float("nan"),
            rho1_pooled=float("nan"),
            date_rows={},
        )

    pcts = [date_rows[d].err2_pct for d in qual_dates]
    mss = [date_rows[d].err2_ms for d in qual_dates]
    ms_s = [date_rows[d].m_med_s for d in qual_dates]
    ratios = [date_rows[d].err_ratio_pct for d in qual_dates]
    rho1s = [date_rows[d].rho1 for d in qual_dates if not math.isnan(date_rows[d].rho1)]

    ci_lo, ci_hi = bootstrap_median_ci(pcts, n_boot=n_boot, seed=seed)
    l_min, l_max = lodo_range(pcts)

    return MetricSummary(
        name=name,
        n_dates=n_dates,
        n_triplets_qual=n_trip_qual,
        n_triplets_all=n_trip_all,
        median_pct=float(np.median(pcts)),
        ci_lo_pct=ci_lo,
        ci_hi_pct=ci_hi,
        mean_pct=float(np.mean(pcts)),
        lodo_min_pct=l_min,
        lodo_max_pct=l_max,
        median_ms=float(np.median(mss)),
        m_med_s=float(np.median(ms_s)),
        err_ratio_pct=float(np.median(ratios)),
        rho1_date_med=float(np.median(rho1s)) if rho1s else float("nan"),
        rho1_pooled=safe_corr(np.asarray(pooled_z0), np.asarray(pooled_z1)),
        date_rows=date_rows,
    )


def compute_w2_logratio(
    tracks: Sequence[Track],
    clicks_by_tid: Dict[str, List[Click]],
    coarse_lo: float,
    coarse_hi: float,
    m_lo: float,
    m_hi: float,
    min_pairs: int,
    n_boot: int,
    seed: int,
) -> Tuple[int, int, float, float, float]:
    """Standalone W=2 leave-pair-out consecutive log-ratio error (Phase 2)."""
    by_date: Dict[str, List[float]] = collections.defaultdict(list)
    for tr in tracks:
        cs = clicks_by_tid.get(tr.track_id)
        if not cs or len(cs) < 3:
            continue
        g = np.diff(np.array([c.t_pk_s for c in cs], dtype=np.float64))
        m_len = len(g)
        for i in range(m_len - 1):
            mask = np.ones(m_len, dtype=bool)
            mask[i : i + 2] = False
            other = g[mask]
            other = other[(other >= coarse_lo) & (other <= coarse_hi)]
            if len(other) < 4:
                continue
            m_i = float(np.median(other))
            if not (m_lo <= m_i <= m_hi):
                continue
            if not (0.60 * m_i <= g[i] <= 1.45 * m_i and 0.60 * m_i <= g[i + 1] <= 1.45 * m_i):
                continue
            by_date[tr.date].append(abs(math.log(g[i + 1] / g[i])))

    vals = [
        float(100.0 * np.median(v) * RATIO_SCALE)
        for _, v in sorted(by_date.items())
        if len(v) >= min_pairs
    ]
    n_pairs = sum(len(v) for v in by_date.values() if len(v) >= min_pairs)
    if not vals:
        return 0, 0, float("nan"), float("nan"), float("nan")
    lo, hi = bootstrap_median_ci(vals, n_boot=n_boot, seed=seed)
    return len(vals), n_pairs, float(np.median(vals)), lo, hi


def compute_rho1_detrend(
    tracks: Sequence[Track],
    clicks_by_tid: Dict[str, List[Click]],
    coarse_lo: float,
    coarse_hi: float,
    m_lo: float,
    m_hi: float,
) -> Tuple[float, float]:
    """Linearly detrended adjacent-gap lag-1 correlation within tracks.

    Returns (date_median_of_track_r, pooled_residual_r).
    """
    by_date_r: Dict[str, List[float]] = collections.defaultdict(list)
    all_r0: List[float] = []
    all_r1: List[float] = []

    for tr in tracks:
        cs = clicks_by_tid.get(tr.track_id)
        if not cs or len(cs) < 7:
            continue
        g = np.diff(np.array([c.t_pk_s for c in cs], dtype=np.float64))
        coarse = g[(g >= coarse_lo) & (g <= coarse_hi)]
        if len(coarse) < 6:
            continue
        m_tr = float(np.median(coarse))
        if not (m_lo <= m_tr <= m_hi):
            continue
        idx = np.where((g >= 0.60 * m_tr) & (g <= 1.45 * m_tr))[0]
        if len(idx) < 6:
            continue
        coef = np.polyfit(idx.astype(np.float64), g[idx], 1)
        res = g[idx] - np.polyval(coef, idx.astype(np.float64))
        adj = np.where(np.diff(idx) == 1)[0]
        if len(adj) < 4:
            continue
        r0 = res[adj]
        r1 = res[adj + 1]
        r_val = safe_corr(r0, r1)
        if not math.isnan(r_val):
            by_date_r[tr.date].append(r_val)
            all_r0.extend(r0.tolist())
            all_r1.extend(r1.tolist())

    date_meds = [float(np.median(v)) for v in by_date_r.values() if v]
    return (
        float(np.median(date_meds)) if date_meds else float("nan"),
        safe_corr(np.asarray(all_r0), np.asarray(all_r1)),
    )


def compute_beta_cross(
    slow_sum: MetricSummary,
    hunt_sum: MetricSummary,
    n_boot: int,
    seed: int,
) -> Dict[str, float]:
    """Cross-regime Weber slope beta_cross with date-cluster bootstrap 95% CIs.

    Computes both:
      - independent date bootstrap (resampling slow dates and hunt dates separately)
      - joint/union date-cluster bootstrap (resampling union of calendar dates)
    """
    if slow_sum.n_dates == 0 or hunt_sum.n_dates == 0:
        return {
            "point": float("nan"),
            "indep_lo": float("nan"),
            "indep_hi": float("nan"),
            "cluster_lo": float("nan"),
            "cluster_hi": float("nan"),
        }

    s_dates = sorted(slow_sum.date_rows)
    h_dates = sorted(hunt_sum.date_rows)
    s_ms = np.array([slow_sum.date_rows[d].err2_ms for d in s_dates], dtype=np.float64)
    s_m = np.array([slow_sum.date_rows[d].m_med_s for d in s_dates], dtype=np.float64)
    h_ms = np.array([hunt_sum.date_rows[d].err2_ms for d in h_dates], dtype=np.float64)
    h_m = np.array([hunt_sum.date_rows[d].m_med_s for d in h_dates], dtype=np.float64)

    point = math.log(float(np.median(s_ms)) / float(np.median(h_ms))) / math.log(
        float(np.median(s_m)) / float(np.median(h_m))
    )

    # 1. Independent date bootstrap
    rng1 = np.random.default_rng(seed)
    si = rng1.integers(0, len(s_dates), size=(n_boot, len(s_dates)))
    hi = rng1.integers(0, len(h_dates), size=(n_boot, len(h_dates)))
    s_ms_b = np.median(s_ms[si], axis=1)
    s_m_b = np.median(s_m[si], axis=1)
    h_ms_b = np.median(h_ms[hi], axis=1)
    h_m_b = np.median(h_m[hi], axis=1)
    valid = (s_ms_b > 0) & (h_ms_b > 0) & (s_m_b > 0) & (h_m_b > 0) & (s_m_b != h_m_b)
    b_indep = np.log(s_ms_b[valid] / h_ms_b[valid]) / np.log(s_m_b[valid] / h_m_b[valid])
    indep_lo, indep_hi = np.percentile(b_indep, [2.5, 97.5])

    # 2. Union date-cluster bootstrap (preserves same-date slow/hunt pairing)
    union_dates = sorted(set(s_dates) | set(h_dates))
    rng2 = np.random.default_rng(seed + 1)
    b_clust: List[float] = []
    n_u = len(union_dates)
    for _ in range(n_boot):
        draw = rng2.integers(0, n_u, size=n_u)
        sm_list: List[float] = []
        smed_list: List[float] = []
        hm_list: List[float] = []
        hmed_list: List[float] = []
        for idx in draw:
            d = union_dates[int(idx)]
            if d in slow_sum.date_rows:
                sm_list.append(slow_sum.date_rows[d].err2_ms)
                smed_list.append(slow_sum.date_rows[d].m_med_s)
            if d in hunt_sum.date_rows:
                hm_list.append(hunt_sum.date_rows[d].err2_ms)
                hmed_list.append(hunt_sum.date_rows[d].m_med_s)
        if not sm_list or not hm_list:
            continue
        num = math.log(float(np.median(sm_list)) / float(np.median(hm_list)))
        den = math.log(float(np.median(smed_list)) / float(np.median(hmed_list)))
        if den != 0.0:
            b_clust.append(num / den)
    clust_lo, clust_hi = (
        np.percentile(b_clust, [2.5, 97.5]) if b_clust else (float("nan"), float("nan"))
    )

    return {
        "point": float(point),
        "indep_lo": float(indep_lo),
        "indep_hi": float(indep_hi),
        "cluster_lo": float(clust_lo),
        "cluster_hi": float(clust_hi),
    }


def compute_beta_slow(broad_sum: MetricSummary) -> float:
    """OLS slope of ln(err2_ms(d)) on ln(m_med(d)) across qualifying slow dates."""
    rows = [
        r
        for r in broad_sum.date_rows.values()
        if r.err2_ms > 0.0 and r.m_med_s > 0.0
    ]
    if len(rows) < 3:
        return float("nan")
    x = np.log(np.array([r.m_med_s for r in rows], dtype=np.float64))
    y = np.log(np.array([r.err2_ms for r in rows], dtype=np.float64))
    if float(np.std(x)) == 0.0:
        return float("nan")
    return float(np.polyfit(x, y, 1)[0])


def compute_dbl_miss_date_median(slow_tracks: Sequence[Track]) -> Tuple[float, float, int]:
    """Return (date_median_of_track_medians, all_track_median, n_slow_dates)."""
    if not slow_tracks:
        return float("nan"), float("nan"), 0
    by_date: Dict[str, List[float]] = collections.defaultdict(list)
    for t in slow_tracks:
        by_date[t.date].append(t.dbl_miss_rate)
    d_meds = [float(np.median(v)) for v in by_date.values()]
    all_t = [t.dbl_miss_rate for t in slow_tracks]
    return float(np.median(d_meds)), float(np.median(all_t)), len(by_date)


def compute_picking_audit(
    tracks: Sequence[Track],
    clicks_by_tid: Dict[str, List[Click]],
) -> Dict[str, float]:
    """Compute track-median and click-level picking precision on SLOW tracks."""
    slow = [t for t in tracks if t.regime == "SLOW"]
    if not slow:
        return {
            "track_med_closure_ms": float("nan"),
            "track_mad_peak_onset_ms": float("nan"),
            "click_med_closure_ms": float("nan"),
            "click_mad_peak_onset_ms": float("nan"),
        }
    t_clo = float(np.median([t.med_closure_ms for t in slow]))
    t_mad = float(np.median([t.mad_peak_onset_ms for t in slow]))
    cs = [c for t in slow for c in clicks_by_tid.get(t.track_id, [])]
    c_clo = float(np.median([c.closure_ms for c in cs])) if cs else float("nan")
    if cs:
        dpo = np.array([(c.t_pk_s - c.t_onset25_s) * 1000.0 for c in cs], dtype=np.float64)
        c_mad = float(np.median(np.abs(dpo - np.median(dpo))) * MAD_SCALE)
    else:
        c_mad = float("nan")
    return {
        "track_med_closure_ms": t_clo,
        "track_mad_peak_onset_ms": t_mad,
        "click_med_closure_ms": c_clo,
        "click_mad_peak_onset_ms": c_mad,
    }


def classify_regime_point(p: float) -> str:
    if p <= 0.70:
        return "TARGET_STEERING_OR_COUNTER"
    if p < 1.40:
        return "INTERMEDIATE"
    if p <= 3.00:
        return "WEBER_CONSISTENT"
    return "LOOSER_THAN_WEBER"


def evaluate_primary_verdict(
    e_fixed: MetricSummary,
    e_fixed_hisnr: MetricSummary,
    e_1beat: MetricSummary,
    hunt_1beat: MetricSummary,
    dbl_med: float,
) -> Tuple[str, str, str]:
    """Frozen Primary Ocean (NW_ATLANTIC) decision rule (identical in Phase 1 & Phase 2)."""
    gate_issues: List[str] = []
    if e_fixed.n_dates < 10:
        gate_issues.append(f"N_dates(E_fixed)={e_fixed.n_dates}<10")
    if e_1beat.n_dates < 10:
        gate_issues.append(f"N_dates(E_1beat)={e_1beat.n_dates}<10")
    if hunt_1beat.n_dates < 8:
        gate_issues.append(f"N_dates(hunt_1beat)={hunt_1beat.n_dates}<8")
    if math.isnan(hunt_1beat.median_pct) or not (1.00 <= hunt_1beat.median_pct <= 3.50):
        gate_issues.append(f"hunt_1beat={hunt_1beat.median_pct:.3f}% not in [1.00, 3.50]%")

    if dbl_med < 0.08:
        ref_name, ref = "E_fixed", e_fixed
    elif e_fixed_hisnr.n_dates >= 8:
        ref_name, ref = "E_fixed_hiSNR", e_fixed_hisnr
    else:
        ref_name, ref = "E_fixed", e_fixed

    if gate_issues:
        return "INCONCLUSIVE_LOW_SUPPORT", ref_name, "; ".join(gate_issues)

    p_1b, lo_1b, hi_1b = e_1beat.median_pct, e_1beat.ci_lo_pct, e_1beat.ci_hi_pct
    p_ref, lo_ref, hi_ref = ref.median_pct, ref.ci_lo_pct, ref.ci_hi_pct

    if p_1b <= 0.70 and hi_1b < 1.00 and p_ref <= 0.70 and hi_ref < 1.00:
        return "TARGET_STEERING_OR_COUNTER", ref_name, "both <=0.70% and upper CI <1.00%"

    if (
        1.40 <= p_1b <= 3.00
        and lo_1b >= 1.00
        and hi_1b <= 3.60
        and 1.40 <= p_ref <= 3.00
        and lo_ref >= 1.00
        and hi_ref <= 3.60
    ):
        return "WEBER_CONSISTENT", ref_name, "both in [1.40, 3.00]% with CI in [1.00, 3.60]%"

    hisnr_ok = True if e_fixed_hisnr.n_dates < 6 else (e_fixed_hisnr.median_pct > 3.00)
    if p_1b > 3.00 and lo_1b > 3.00 and p_ref > 3.00 and lo_ref > 3.00 and hisnr_ok:
        return (
            "LOOSER_THAN_WEBER",
            ref_name,
            f"both >3.00% with lower CI >3.00% (hiSNR check ok, N_hiSNR={e_fixed_hisnr.n_dates})",
        )

    if (
        0.70 < p_1b < 1.40
        and lo_1b > 0.70
        and hi_1b < 1.40
        and 0.70 < p_ref < 1.40
        and lo_ref > 0.70
        and hi_ref < 1.40
    ):
        return "INTERMEDIATE", ref_name, "both strictly inside (0.70, 1.40)% with CIs inside"

    return (
        "INCONCLUSIVE_MIXED_OR_WIDE_CI",
        ref_name,
        f"E_1beat={p_1b:.2f}% [{lo_1b:.2f}, {hi_1b:.2f}], {ref_name}={p_ref:.2f}% [{lo_ref:.2f}, {hi_ref:.2f}]",
    )


def evaluate_second_ocean_verdict(
    aeon_verdict: str,
    aeon_1beat: MetricSummary,
    s09_1beat: MetricSummary,
) -> Tuple[str, str]:
    """Frozen Independent-Ocean Replication decision rule (WhaleSonic S09)."""
    if s09_1beat.n_dates < 5:
        return "UNDERPOWERED_SECOND_OCEAN", f"N_dates(S09, E_1beat)={s09_1beat.n_dates}<5"

    decisive = {
        "TARGET_STEERING_OR_COUNTER",
        "WEBER_CONSISTENT",
        "LOOSER_THAN_WEBER",
        "INTERMEDIATE",
    }
    if aeon_verdict not in decisive:
        return "SECOND_OCEAN_DESCRIPTIVE_ONLY", f"AEON verdict={aeon_verdict}"

    p_s09, lo_s09, hi_s09 = s09_1beat.median_pct, s09_1beat.ci_lo_pct, s09_1beat.ci_hi_pct
    s09_regime = classify_regime_point(p_s09)
    ci_overlaps = (lo_s09 <= aeon_1beat.ci_hi_pct) and (aeon_1beat.ci_lo_pct <= hi_s09)

    if s09_regime == aeon_verdict and ci_overlaps:
        return (
            "REPLICATED_CROSS_OCEAN",
            f"S09 regime={s09_regime} matches AEON and 95% CIs overlap "
            f"[{lo_s09:.2f}, {hi_s09:.2f}] vs [{aeon_1beat.ci_lo_pct:.2f}, {aeon_1beat.ci_hi_pct:.2f}]",
        )

    # Check if S09 95% CI lies wholly outside AEON's verdict regime
    wholly_outside = False
    if aeon_verdict == "TARGET_STEERING_OR_COUNTER":
        wholly_outside = lo_s09 > 0.70
    elif aeon_verdict == "INTERMEDIATE":
        wholly_outside = (hi_s09 <= 0.70) or (lo_s09 >= 1.40)
    elif aeon_verdict == "WEBER_CONSISTENT":
        wholly_outside = (hi_s09 < 1.40) or (lo_s09 > 3.00)
    elif aeon_verdict == "LOOSER_THAN_WEBER":
        wholly_outside = hi_s09 <= 3.00

    if wholly_outside:
        return (
            "DIVERGED_CROSS_OCEAN",
            f"S09 95% CI [{lo_s09:.2f}, {hi_s09:.2f}] wholly outside {aeon_verdict}",
        )
    return (
        "INCONCLUSIVE_SECOND_OCEAN",
        f"S09 regime={s09_regime} (p={p_s09:.2f}%, CI [{lo_s09:.2f}, {hi_s09:.2f}]) vs AEON {aeon_verdict}",
    )


def fmt_metric(m: MetricSummary) -> str:
    if m.n_dates == 0:
        return f"{m.name:28s} | N_d= 0 (trip=   0/{m.n_triplets_all:4d}) | med=   nan%"
    return (
        f"{m.name:28s} | N_d={m.n_dates:2d} (trip={m.n_triplets_qual:4d}/{m.n_triplets_all:4d}) | "
        f"med={m.median_pct:6.2f}% [{m.ci_lo_pct:5.2f}, {m.ci_hi_pct:6.2f}] | "
        f"mean={m.mean_pct:6.2f}% | LODO=[{m.lodo_min_pct:5.2f},{m.lodo_max_pct:5.2f}] | "
        f"ms={m.median_ms:6.1f} | m={m.m_med_s:4.2f}s | ratio={m.err_ratio_pct:5.2f}% | rho1={m.rho1_date_med:+.2f}"
    )


def audit_disjointness_and_integrity(
    m1: Sequence[Dict[str, str]],
    t1: Sequence[Track],
    c1: Dict[str, List[Click]],
    m2: Sequence[Dict[str, str]],
    t2: Sequence[Track],
    c2: Dict[str, List[Click]],
) -> bool:
    print("=" * 98)
    print("1. DISJOINTNESS & INTERNAL TSV INTEGRITY AUDIT")
    print("=" * 98)
    ok = True

    for oc in ("NW_ATLANTIC", "NORWEGIAN_SEA"):
        d1_list = [r["date"] for r in m1 if r["ocean"] == oc]
        d2_list = [r["date"] for r in m2 if r["ocean"] == oc]
        d1_set = set(d1_list)
        d2_set = set(d2_list)
        dup1 = len(d1_list) - len(d1_set)
        dup2 = len(d2_list) - len(d2_set)
        ov_p1_p2 = sorted(d1_set & d2_set)
        ov_p1_dev = sorted(d1_set & DEV_DATES[oc])
        ov_p2_dev = sorted(d2_set & DEV_DATES[oc])
        print(
            f"  {oc:14s}: P1={len(d1_list):2d} rows ({len(d1_set):2d} unique dates, dup={dup1}) | "
            f"P2={len(d2_list):2d} rows ({len(d2_set):2d} unique dates, dup={dup2})"
        )
        print(
            f"                  P1∩P2={ov_p1_p2} | P1∩Dev={ov_p1_dev} | P2∩Dev={ov_p2_dev}"
        )
        if dup1 or dup2 or ov_p1_p2 or ov_p1_dev or ov_p2_dev:
            ok = False

    all_d1 = [r["date"] for r in m1]
    all_d2 = [r["date"] for r in m2]
    cross_dup1 = len(all_d1) - len(set(all_d1))
    cross_dup2 = len(all_d2) - len(set(all_d2))
    cross_ov = sorted(set(all_d1) & set(all_d2))
    print(
        f"  ALL OCEANS    : P1={len(all_d1):2d} rows ({len(set(all_d1)):2d} unique, dup={cross_dup1}) | "
        f"P2={len(all_d2):2d} rows ({len(set(all_d2)):2d} unique, dup={cross_dup2}) | P1∩P2={cross_ov}"
    )
    if cross_dup1 or cross_dup2 or cross_ov:
        ok = False

    for label, mrows in (("Phase 1", m1), ("Phase 2", m2)):
        dep_counts = collections.Counter((r["ocean"], r["deployment"]) for r in mrows)
        summary = ", ".join(f"{dep}={cnt}" for (_, dep), cnt in sorted(dep_counts.items()))
        print(f"  {label} deployments: {summary}")

    # Verify track regime rules and clicks consistency
    for label, tracks, clicks, is_p2 in (("Phase 1", t1, c1, False), ("Phase 2", t2, c2, True)):
        reg_bad = 0
        missing_clicks = 0
        non_mono = 0
        max_gap_err = 0.0
        max_dbl_err = 0.0
        for tr in tracks:
            lf_thr = (0.45 if tr.ocean == "NW_ATLANTIC" else 0.25) if is_p2 else 0.55
            if tr.is_echo:
                exp = "ECHO"
            elif tr.n_events >= 10 and tr.med_lf >= lf_thr and tr.med_gap_s >= 2.5:
                exp = "SLOW"
            elif tr.n_events >= 20 and 0.25 <= tr.med_gap_s <= 2.20:
                exp = "HUNT"
            else:
                exp = "OTHER"
            if exp != tr.regime:
                reg_bad += 1
            if tr.regime in ("SLOW", "HUNT"):
                cs = clicks.get(tr.track_id)
                if not cs or len(cs) != tr.n_events:
                    missing_clicks += 1
                    continue
                tpk = np.array([c.t_pk_s for c in cs], dtype=np.float64)
                ton = np.array([c.t_onset25_s for c in cs], dtype=np.float64)
                if np.any(np.diff(tpk) <= 0) or np.any(np.diff(ton) <= 0):
                    non_mono += 1
                g = np.diff(tpk)
                mg = float(np.median(g))
                max_gap_err = max(max_gap_err, abs(mg - tr.med_gap_s))
                dbl = float(np.mean((g >= 1.7 * mg) & (g <= 2.3 * mg)))
                max_dbl_err = max(max_dbl_err, abs(dbl - tr.dbl_miss_rate))
        print(
            f"  {label} integrity  : tracks={len(tracks)}, regime_mismatch={reg_bad}, "
            f"missing_clicks={missing_clicks}, non_monotonic={non_mono}, "
            f"max|d_med_gap|={max_gap_err:.6f}s, max|d_dbl_miss|={max_dbl_err:.6f}"
        )
        if reg_bad or missing_clicks or non_mono or max_gap_err > 1e-4 or max_dbl_err > 1e-4:
            ok = False

    print(f"  AUDIT STATUS  : {'PASS' if ok else 'FAIL'}")
    return ok


def run_phase1(
    tracks: Sequence[Track],
    clicks: Dict[str, List[Click]],
    n_boot: int,
) -> None:
    print("\n" + "=" * 98)
    print(f"2. PHASE 1 (W=7 local flanking, slow m in [4.0, 7.5] s, min_trip=5, B={n_boot}, seed={PHASE1_SEED})")
    print("=" * 98)

    results: Dict[str, Dict[str, object]] = {}

    for ocean in ("NW_ATLANTIC", "NORWEGIAN_SEA"):
        oc_tracks = [t for t in tracks if t.ocean == ocean]
        slow = [t for t in oc_tracks if t.regime == "SLOW"]
        hisnr = [t for t in slow if is_hisnr(t)]
        hunt = [t for t in oc_tracks if t.regime == "HUNT"]
        echo = [t for t in oc_tracks if t.regime == "ECHO"]
        other = [t for t in oc_tracks if t.regime == "OTHER"]

        pick = compute_picking_audit(oc_tracks, clicks)
        dbl_date_med, dbl_track_med, n_slow_dates = compute_dbl_miss_date_median(slow)

        print(f"\n--- Phase 1 · {ocean} ---")
        print(
            f"  Tracks: SLOW={len(slow)} (hiSNR={len(hisnr)}), HUNT={len(hunt)}, "
            f"ECHO={len(echo)}, OTHER={len(other)} | SLOW dates={n_slow_dates}"
        )
        print(
            f"  Picking (SLOW tracks): med_closure={pick['track_med_closure_ms']:.5f} ms, "
            f"mad_peak_onset={pick['track_mad_peak_onset_ms']:.4f} ms | "
            f"(SLOW clicks): med_closure={pick['click_med_closure_ms']:.5f} ms, "
            f"mad_peak_onset={pick['click_mad_peak_onset_ms']:.4f} ms"
        )
        print(f"  dbl_miss: date_med={dbl_date_med:.4f}, track_med={dbl_track_med:.4f}")

        f_fixed = lambda win, _m: bool(np.all((win >= 3.0) & (win <= 9.0)))
        f_1beat = lambda win, m: bool(np.all((win >= 0.60 * m) & (win <= 1.45 * m)))
        f_t1842 = lambda win, _m: bool(np.all((win >= 0.10) & (win <= 4.00)))
        f_unfilt = lambda win, _m: True

        obs_fix, _ = extract_triplets_flanking(slow, clicks, 7, 4.0, 7.5, f_fixed)
        obs_fix_hi, _ = extract_triplets_flanking(hisnr, clicks, 7, 4.0, 7.5, f_fixed)
        obs_1b, _ = extract_triplets_flanking(slow, clicks, 7, 4.0, 7.5, f_1beat)
        obs_1b_hi, _ = extract_triplets_flanking(hisnr, clicks, 7, 4.0, 7.5, f_1beat)
        obs_h1b, _ = extract_triplets_flanking(hunt, clicks, 7, 0.35, 1.65, f_1beat)
        obs_ht, _ = extract_triplets_flanking(hunt, clicks, 7, 0.35, 1.65, f_t1842)
        obs_hu, _ = extract_triplets_flanking(hunt, clicks, 7, 0.35, 1.65, f_unfilt)
        obs_h1b13, _ = extract_triplets_flanking(hunt, clicks, 13, 0.35, 1.65, f_1beat)

        e_fixed = summarize_triplets("E_fixed [3.0,9.0]s", obs_fix, 5, n_boot, PHASE1_SEED)
        e_fixed_hi = summarize_triplets("E_fixed_hiSNR", obs_fix_hi, 5, n_boot, PHASE1_SEED)
        e_1beat = summarize_triplets("E_1beat [0.60,1.45]m", obs_1b, 5, n_boot, PHASE1_SEED)
        e_1beat_hi = summarize_triplets("E_1beat_hiSNR", obs_1b_hi, 5, n_boot, PHASE1_SEED)
        hunt_1beat = summarize_triplets("hunt_1beat (W=7)", obs_h1b, 5, n_boot, PHASE1_SEED)
        hunt_t1842 = summarize_triplets("hunt_t1842 [0.1,4.0]s", obs_ht, 5, n_boot, PHASE1_SEED)
        hunt_unfilt = summarize_triplets("hunt_unfiltered", obs_hu, 5, n_boot, PHASE1_SEED)
        hunt_w13 = summarize_triplets("hunt_1beat (W=13)", obs_h1b13, 5, n_boot, PHASE1_SEED)

        h_det_d, h_det_p = compute_rho1_detrend(hunt, clicks, 0.20, 2.50, 0.35, 1.65)
        s_det_d, s_det_p = compute_rho1_detrend(slow, clicks, 2.50, 12.0, 4.0, 7.5)

        for m in (e_fixed, e_fixed_hi, e_1beat, e_1beat_hi, hunt_1beat, hunt_t1842, hunt_unfilt, hunt_w13):
            print("  " + fmt_metric(m))
        print(
            f"  rho1_detrend: SLOW date_med={s_det_d:+.3f} (pooled={s_det_p:+.3f}) | "
            f"HUNT date_med={h_det_d:+.3f} (pooled={h_det_p:+.3f})"
        )

        print("  Fixed-window floor sweep (SLOW, W=7, m_i in [4.0, 7.5] s):")
        for lbl, lo, hi in FIXED_SWEEP:
            f_sw = lambda win, _m, lo=lo, hi=hi: bool(np.all((win >= lo) & (win <= hi)))
            sw_obs, n_band = extract_triplets_flanking(slow, clicks, 7, 4.0, 7.5, f_sw)
            sw_sum = summarize_triplets(lbl, sw_obs, 5, n_boot, PHASE1_SEED)
            excl_pct = (100.0 * (n_band - len(sw_obs)) / n_band) if n_band > 0 else float("nan")
            print(
                f"    {lbl:14s} | pass={len(sw_obs):4d}/{n_band:4d} (excl={excl_pct:5.1f}%) | "
                f"N_d={sw_sum.n_dates:2d} | med={sw_sum.median_pct:6.2f}% [{sw_sum.ci_lo_pct:5.2f}, {sw_sum.ci_hi_pct:6.2f}]"
            )

        results[ocean] = {
            "E_fixed": e_fixed,
            "E_fixed_hiSNR": e_fixed_hi,
            "E_1beat": e_1beat,
            "hunt_1beat": hunt_1beat,
            "dbl_med": dbl_date_med,
        }

    aeon = results["NW_ATLANTIC"]
    s09 = results["NORWEGIAN_SEA"]
    p1_prim, p1_ref, p1_reason = evaluate_primary_verdict(
        aeon["E_fixed"], aeon["E_fixed_hiSNR"], aeon["E_1beat"], aeon["hunt_1beat"], aeon["dbl_med"]
    )
    p1_rep, p1_rep_reason = evaluate_second_ocean_verdict(p1_prim, aeon["E_1beat"], s09["E_1beat"])
    print("\n--- Phase 1 Formal Verdicts ---")
    print(f"  Primary (NW_ATLANTIC)  : {p1_prim} (ref={p1_ref}; {p1_reason})")
    print(f"  Replication (S09)      : {p1_rep} ({p1_rep_reason})")


def run_phase2(
    tracks: Sequence[Track],
    clicks: Dict[str, List[Click]],
    n_boot: int,
) -> None:
    print("\n" + "=" * 98)
    print(
        f"3. PHASE 2 (W=3 track-LOO >=4 other coarse gaps, slow m in [3.5, 8.0] s, "
        f"min_trip=3, B={n_boot}, seed={PHASE2_SEED})"
    )
    print("=" * 98)

    results: Dict[str, Dict[str, object]] = {}

    f_fixed = lambda win, _m: bool(np.all((win >= 3.0) & (win <= 9.0)))
    f_1beat = lambda win, m: bool(np.all((win >= 0.60 * m) & (win <= 1.45 * m)))
    f_t1842 = lambda win, _m: bool(np.all((win >= 0.10) & (win <= 4.00)))
    f_unfilt = lambda win, _m: True

    for ocean in ("NW_ATLANTIC", "NORWEGIAN_SEA"):
        oc_tracks = [t for t in tracks if t.ocean == ocean]
        slow = [t for t in oc_tracks if t.regime == "SLOW"]
        hisnr = [t for t in slow if is_hisnr(t)]
        lf55 = [t for t in slow if t.med_lf >= 0.55]
        hunt = [t for t in oc_tracks if t.regime == "HUNT"]
        echo = [t for t in oc_tracks if t.regime == "ECHO"]
        other = [t for t in oc_tracks if t.regime == "OTHER"]

        pick = compute_picking_audit(oc_tracks, clicks)
        dbl_date_med, dbl_track_med, n_slow_dates = compute_dbl_miss_date_median(slow)

        print(f"\n--- Phase 2 · {ocean} ---")
        print(
            f"  Tracks: SLOW={len(slow)} (hiSNR={len(hisnr)}, lf>=0.55={len(lf55)}), "
            f"HUNT={len(hunt)}, ECHO={len(echo)}, OTHER={len(other)} | SLOW dates={n_slow_dates}"
        )
        print(
            f"  Picking (SLOW tracks): med_closure={pick['track_med_closure_ms']:.5f} ms, "
            f"mad_peak_onset={pick['track_mad_peak_onset_ms']:.4f} ms | "
            f"(SLOW clicks): med_closure={pick['click_med_closure_ms']:.5f} ms, "
            f"mad_peak_onset={pick['click_mad_peak_onset_ms']:.4f} ms"
        )
        print(f"  dbl_miss: date_med={dbl_date_med:.4f}, track_med={dbl_track_med:.4f}")

        # Primary & sensitivity metrics (W=3 track-LOO)
        obs_fix, _ = extract_triplets_track_loo(slow, clicks, 3, 2.5, 12.0, 3.5, 8.0, f_fixed)
        obs_fix_hi, _ = extract_triplets_track_loo(hisnr, clicks, 3, 2.5, 12.0, 3.5, 8.0, f_fixed)
        obs_1b, _ = extract_triplets_track_loo(slow, clicks, 3, 2.5, 12.0, 3.5, 8.0, f_1beat)
        obs_1b_hi, _ = extract_triplets_track_loo(hisnr, clicks, 3, 2.5, 12.0, 3.5, 8.0, f_1beat)
        obs_st_1b, _ = extract_triplets_track_loo(slow, clicks, 3, 2.5, 12.0, 4.5, 7.5, f_1beat)
        obs_st_fix, _ = extract_triplets_track_loo(slow, clicks, 3, 2.5, 12.0, 4.5, 7.5, f_fixed)
        obs_br_1b, _ = extract_triplets_track_loo(slow, clicks, 3, 2.5, 12.0, 3.0, 10.0, f_1beat)
        obs_lf55, _ = extract_triplets_track_loo(lf55, clicks, 3, 2.5, 12.0, 3.5, 8.0, f_1beat)
        obs_on25, _ = extract_triplets_track_loo(
            slow, clicks, 3, 2.5, 12.0, 3.5, 8.0, f_1beat, use_onset25=True
        )

        # W=5 and W=7 sensitivities: report BOTH local flanking AND track-LOO outside W
        obs_w5_flank, _ = extract_triplets_flanking(slow, clicks, 5, 3.5, 8.0, f_1beat)
        obs_w5_loo, _ = extract_triplets_track_loo(slow, clicks, 5, 2.5, 12.0, 3.5, 8.0, f_1beat)
        obs_w7_flank, _ = extract_triplets_flanking(slow, clicks, 7, 3.5, 8.0, f_1beat)
        obs_w7_loo, _ = extract_triplets_track_loo(slow, clicks, 7, 2.5, 12.0, 3.5, 8.0, f_1beat)

        # Hunting benchmarks
        obs_ht, _ = extract_triplets_track_loo(hunt, clicks, 3, 0.20, 2.50, 0.35, 1.65, f_t1842)
        obs_h1b, _ = extract_triplets_track_loo(hunt, clicks, 3, 0.20, 2.50, 0.35, 1.65, f_1beat)
        obs_hu, _ = extract_triplets_track_loo(hunt, clicks, 3, 0.20, 2.50, 0.35, 1.65, f_unfilt)
        obs_h1b_w7, _ = extract_triplets_flanking(hunt, clicks, 7, 0.35, 1.65, f_1beat)

        e_fixed = summarize_triplets("E_fixed [3.0,9.0]s", obs_fix, 3, n_boot, PHASE2_SEED)
        e_fixed_hi = summarize_triplets("E_fixed_hiSNR", obs_fix_hi, 3, n_boot, PHASE2_SEED)
        e_1beat = summarize_triplets("E_1beat [0.60,1.45]m", obs_1b, 3, n_boot, PHASE2_SEED)
        e_1beat_hi = summarize_triplets("E_1beat_hiSNR", obs_1b_hi, 3, n_boot, PHASE2_SEED)
        e_strict_1b = summarize_triplets("E_strict_4.5_7.5_1beat", obs_st_1b, 3, n_boot, PHASE2_SEED)
        e_strict_fix = summarize_triplets("E_strict_4.5_7.5_fixed", obs_st_fix, 3, n_boot, PHASE2_SEED)
        e_broad_1b = summarize_triplets("E_broad_3.0_10.0_1beat", obs_br_1b, 3, n_boot, PHASE2_SEED)
        e_lf55 = summarize_triplets("E_lf55_1beat", obs_lf55, 3, n_boot, PHASE2_SEED)
        e_onset25 = summarize_triplets("E_onset25_1beat", obs_on25, 3, n_boot, PHASE2_SEED)
        e_w5_flank = summarize_triplets("E_W5_1beat (local flank)", obs_w5_flank, 3, n_boot, PHASE2_SEED)
        e_w5_loo = summarize_triplets("E_W5_1beat (track LOO)", obs_w5_loo, 3, n_boot, PHASE2_SEED)
        e_w7_flank = summarize_triplets("E_W7_1beat (local flank)", obs_w7_flank, 3, n_boot, PHASE2_SEED)
        e_w7_loo = summarize_triplets("E_W7_1beat (track LOO)", obs_w7_loo, 3, n_boot, PHASE2_SEED)
        hunt_t1842 = summarize_triplets("hunt_t1842 (W=3 LOO)", obs_ht, 3, n_boot, PHASE2_SEED)
        hunt_1beat = summarize_triplets("hunt_1beat (W=3 LOO)", obs_h1b, 3, n_boot, PHASE2_SEED)
        hunt_unfilt = summarize_triplets("hunt_unfiltered (W=3)", obs_hu, 3, n_boot, PHASE2_SEED)
        hunt_w7 = summarize_triplets("hunt_1beat (W=7 flank)", obs_h1b_w7, 3, n_boot, PHASE2_SEED)

        w2_nd, w2_np, w2_med, w2_lo, w2_hi = compute_w2_logratio(
            slow, clicks, 2.5, 12.0, 3.5, 8.0, 3, n_boot, PHASE2_SEED
        )

        for m in (
            e_fixed,
            e_fixed_hi,
            e_1beat,
            e_1beat_hi,
            e_strict_1b,
            e_strict_fix,
            e_broad_1b,
            e_lf55,
            e_onset25,
            e_w5_flank,
            e_w5_loo,
            e_w7_flank,
            e_w7_loo,
            hunt_t1842,
            hunt_1beat,
            hunt_unfilt,
            hunt_w7,
        ):
            print("  " + fmt_metric(m))
        print(
            f"  E_W2_logratio (standalone)   | N_d={w2_nd:2d} (pairs={w2_np:4d}) | "
            f"med={w2_med:6.2f}% [{w2_lo:5.2f}, {w2_hi:6.2f}]"
        )

        bc = compute_beta_cross(e_1beat, hunt_1beat, n_boot=n_boot, seed=PHASE2_SEED)
        bs = compute_beta_slow(e_broad_1b)
        s_det_d, s_det_p = compute_rho1_detrend(slow, clicks, 2.5, 12.0, 3.5, 8.0)
        h_det_d, h_det_p = compute_rho1_detrend(hunt, clicks, 0.20, 2.50, 0.35, 1.65)
        print(
            f"  beta_cross (E_1beat vs hunt_1beat): {bc['point']:.3f} | "
            f"indep 95% [{bc['indep_lo']:.3f}, {bc['indep_hi']:.3f}] | "
            f"cluster 95% [{bc['cluster_lo']:.3f}, {bc['cluster_hi']:.3f}]"
        )
        print(
            f"  beta_slow (3.0-10.0s OLS): {bs:.3f} | "
            f"rho1_detrend: SLOW={s_det_d:+.3f} (pool={s_det_p:+.3f}), HUNT={h_det_d:+.3f} (pool={h_det_p:+.3f})"
        )

        # Complete fixed-window floor sweep
        print("  Fixed-window floor sweep (SLOW, W=3 LOO, m_i in [3.5, 8.0] s):")
        for lbl, lo, hi in FIXED_SWEEP:
            f_sw = lambda win, _m, lo=lo, hi=hi: bool(np.all((win >= lo) & (win <= hi)))
            sw_obs, n_band = extract_triplets_track_loo(slow, clicks, 3, 2.5, 12.0, 3.5, 8.0, f_sw)
            sw_sum = summarize_triplets(lbl, sw_obs, 3, n_boot, PHASE2_SEED)
            excl_pct = (100.0 * (n_band - len(sw_obs)) / n_band) if n_band > 0 else float("nan")
            print(
                f"    {lbl:14s} | pass={len(sw_obs):4d}/{n_band:4d} (excl={excl_pct:5.1f}%) | "
                f"N_d={sw_sum.n_dates:2d} | med={sw_sum.median_pct:6.2f}% [{sw_sum.ci_lo_pct:5.2f}, {sw_sum.ci_hi_pct:6.2f}]"
            )

        # Per-date table for E_1beat and E_fixed
        print(f"  Per-date table ({ocean}, E_1beat and E_fixed):")
        print(
            "    date       | deploy  | n_1b | 1b_pct | 1b_ms  | 1b_m  | n_fix | fix_pct | fix_ms | fix_m | dbl_m | hiSNR"
        )
        slow_by_date: Dict[str, List[Track]] = collections.defaultdict(list)
        for t in slow:
            slow_by_date[t.date].append(t)
        all_qual_dates = sorted(set(e_1beat.date_rows) | set(e_fixed.date_rows))
        for d in all_qual_dates:
            r1 = e_1beat.date_rows.get(d)
            rf = e_fixed.date_rows.get(d)
            dep = r1.deployment if r1 else rf.deployment
            trs_d = slow_by_date[d]
            dbl_d = float(np.median([t.dbl_miss_rate for t in trs_d])) if trs_d else float("nan")
            hi_1b = d in e_1beat_hi.date_rows
            hi_fx = d in e_fixed_hi.date_rows
            hi_flag = "YES" if (hi_1b or hi_fx) else "no"
            s_1b = (
                f"{r1.n_triplets:4d} | {r1.err2_pct:6.2f} | {r1.err2_ms:6.1f} | {r1.m_med_s:5.2f}"
                if r1
                else "   - |      - |      - |     -"
            )
            s_fx = (
                f"{rf.n_triplets:5d} | {rf.err2_pct:7.2f} | {rf.err2_ms:6.1f} | {rf.m_med_s:5.2f}"
                if rf
                else "    - |       - |      - |     -"
            )
            print(f"    {d} | {dep:7s} | {s_1b} | {s_fx} | {dbl_d:5.3f} | {hi_flag}")

        results[ocean] = {
            "E_fixed": e_fixed,
            "E_fixed_hiSNR": e_fixed_hi,
            "E_1beat": e_1beat,
            "hunt_1beat": hunt_1beat,
            "dbl_med": dbl_date_med,
        }

    # Deployment breakdown (AMAR370, AMAR511, AMAR700, BMH7)
    print("\n--- Phase 2 · Deployment Breakdown ---")
    for dep in ("AMAR370", "AMAR511", "AMAR700", "BMH7"):
        d_slow = [t for t in tracks if t.deployment == dep and t.regime == "SLOW"]
        d_hunt = [t for t in tracks if t.deployment == dep and t.regime == "HUNT"]
        obs_1b, _ = extract_triplets_track_loo(d_slow, clicks, 3, 2.5, 12.0, 3.5, 8.0, f_1beat)
        obs_fx, _ = extract_triplets_track_loo(d_slow, clicks, 3, 2.5, 12.0, 3.5, 8.0, f_fixed)
        obs_hb, _ = extract_triplets_track_loo(d_hunt, clicks, 3, 0.20, 2.50, 0.35, 1.65, f_1beat)
        m_1b = summarize_triplets(f"{dep} E_1beat", obs_1b, 3, n_boot, PHASE2_SEED)
        m_fx = summarize_triplets(f"{dep} E_fixed", obs_fx, 3, n_boot, PHASE2_SEED)
        m_hb = summarize_triplets(f"{dep} hunt_1beat", obs_hb, 3, n_boot, PHASE2_SEED)
        print(
            f"  {dep:7s} (SLOW tr={len(d_slow):2d}, HUNT tr={len(d_hunt):2d}): "
            f"E_1beat={m_1b.median_pct:5.2f}% [{m_1b.ci_lo_pct:5.2f},{m_1b.ci_hi_pct:5.2f}] (N_d={m_1b.n_dates:2d}, trip={m_1b.n_triplets_qual:3d}) | "
            f"E_fixed={m_fx.median_pct:5.2f}% [{m_fx.ci_lo_pct:5.2f},{m_fx.ci_hi_pct:5.2f}] (N_d={m_fx.n_dates:2d}, trip={m_fx.n_triplets_qual:3d}) | "
            f"hunt_1b={m_hb.median_pct:5.2f}% (N_d={m_hb.n_dates:2d})"
        )

    aeon = results["NW_ATLANTIC"]
    s09 = results["NORWEGIAN_SEA"]
    p2_prim, p2_ref, p2_reason = evaluate_primary_verdict(
        aeon["E_fixed"], aeon["E_fixed_hiSNR"], aeon["E_1beat"], aeon["hunt_1beat"], aeon["dbl_med"]
    )
    p2_rep, p2_rep_reason = evaluate_second_ocean_verdict(p2_prim, aeon["E_1beat"], s09["E_1beat"])
    print("\n--- Phase 2 Formal Verdicts ---")
    print(f"  Primary (NW_ATLANTIC)  : {p2_prim} (ref={p2_ref}; {p2_reason})")
    print(f"  Replication (S09)      : {p2_rep} ({p2_rep_reason})")


def sha256_file(path: Path) -> Tuple[int, str]:
    h = hashlib.sha256()
    total = 0
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            total += len(chunk)
            h.update(chunk)
    return total, h.hexdigest()


def verify_audio_spot_checks(
    audio_dir: Path,
    manifest_p2: Sequence[Dict[str, str]],
    filenames: Sequence[str],
) -> bool:
    print("\n" + "=" * 98)
    print("4. PHASE-2 AUDIO SHA-256 & FFMPEG DECODE SPOT CHECK")
    print("=" * 98)
    by_name = {r["filename"]: r for r in manifest_p2}
    ffprobe_bin = shutil.which("ffprobe")
    ffmpeg_bin = shutil.which("ffmpeg")
    ok = True

    for fname in filenames:
        row = by_name.get(fname)
        if row is None:
            print(f"  [FAIL] {fname}: not found in Phase-2 manifest")
            ok = False
            continue
        fpath = audio_dir / fname
        if not fpath.is_file():
            print(f"  [FAIL] {fname}: file missing in audio directory")
            ok = False
            continue

        nbytes, digest = sha256_file(fpath)
        exp_bytes = int(row["actual_bytes"])
        exp_sha = row["sha256"].strip().lower()
        bytes_ok = nbytes == exp_bytes
        sha_ok = digest == exp_sha

        exp_ch, exp_sr = EXPECTED_AUDIO_SPEC[row["ocean"]]
        probe_info = "ffprobe unavailable"
        probe_ok = True
        decode_ok = True

        if ffprobe_bin:
            proc = subprocess.run(
                [
                    ffprobe_bin,
                    "-v",
                    "error",
                    "-select_streams",
                    "a:0",
                    "-show_entries",
                    "stream=channels,sample_rate,duration",
                    "-of",
                    "json",
                    str(fpath),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            if proc.returncode != 0:
                probe_ok = False
                probe_info = f"ffprobe rc={proc.returncode}: {proc.stderr.strip()}"
            else:
                streams = json.loads(proc.stdout).get("streams", [])
                if not streams:
                    probe_ok = False
                    probe_info = "no audio stream"
                else:
                    st = streams[0]
                    ch = int(st["channels"])
                    sr = int(st["sample_rate"])
                    dur = float(st.get("duration", "nan"))
                    probe_ok = (ch == exp_ch) and (sr == exp_sr) and (dur > 0.0)
                    probe_info = f"{ch} ch @ {sr} Hz, dur={dur:.2f} s (expected {exp_ch} ch @ {exp_sr} Hz)"

        if ffmpeg_bin:
            dec = subprocess.run(
                [ffmpeg_bin, "-v", "error", "-i", str(fpath), "-f", "null", "-"],
                capture_output=True,
                text=True,
                check=False,
            )
            decode_ok = dec.returncode == 0 and dec.stderr.strip() == ""
            dec_info = "OK (full decode, 0 errors)" if decode_ok else f"FAIL rc={dec.returncode}: {dec.stderr.strip()}"
        else:
            dec_info = "ffmpeg unavailable"

        item_ok = bytes_ok and sha_ok and probe_ok and decode_ok
        if not item_ok:
            ok = False
        status = "PASS" if item_ok else "FAIL"
        print(
            f"  [{status}] {fname} ({row['ocean']} / {row['deployment']} / {row['date']})\n"
            f"         bytes={nbytes} (match={bytes_ok}) | sha256={digest[:16]}... (match={sha_ok})\n"
            f"         ffprobe: {probe_info} | ffmpeg decode: {dec_info}"
        )

    print(f"  AUDIO SPOT-CHECK STATUS: {'PASS' if ok else 'FAIL'}")
    return ok


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Blind independent verification for T-2080 (Phase 1 + Phase 2)."
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=Path(__file__).resolve().parent,
        help="Directory containing the six pinned TSV files (default: experiments/).",
    )
    parser.add_argument(
        "--audio-dir-p2",
        type=Path,
        default=None,
        help="Optional directory with local Phase-2 audio files for SHA-256 & ffmpeg spot checks.",
    )
    parser.add_argument(
        "--spot-check-files",
        nargs="+",
        default=DEFAULT_SPOT_CHECK_FILES,
        help="Phase-2 filenames to spot-check when --audio-dir-p2 is provided.",
    )
    parser.add_argument(
        "--boot",
        type=int,
        default=DEFAULT_BOOT,
        help=f"Number of date-bootstrap resamples (default: {DEFAULT_BOOT}).",
    )
    args = parser.parse_args(argv)

    data_dir: Path = args.data_dir
    m1 = load_tsv(data_dir / "slow-click-weber-manifest.tsv")
    t1 = load_tracks(data_dir / "slow-click-weber-tracks.tsv")
    c1 = load_clicks(data_dir / "slow-click-weber-clicks.tsv")

    m2 = load_tsv(data_dir / "slow-click-weber-phase2-manifest.tsv")
    t2 = load_tracks(data_dir / "slow-click-weber-phase2-tracks.tsv")
    c2 = load_clicks(data_dir / "slow-click-weber-phase2-clicks.tsv")

    ok_audit = audit_disjointness_and_integrity(m1, t1, c1, m2, t2, c2)
    run_phase1(t1, c1, n_boot=args.boot)
    run_phase2(t2, c2, n_boot=args.boot)

    ok_audio = True
    if args.audio_dir_p2 is not None:
        ok_audio = verify_audio_spot_checks(args.audio_dir_p2, m2, args.spot_check_files)

    return 0 if (ok_audit and ok_audio) else 1


if __name__ == "__main__":
    sys.exit(main())
