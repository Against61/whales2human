"""Pre-registered test of T-1842 Weber's law on male sperm whale slow clicks.

See experiments/slow-click-weber-plan.md for the exact frozen protocol.
Zero hardcoded local paths; all audio files stay outside the repository and
are SHA-256 verified against the pinned manifest before extraction.

Usage:
  python3 -I experiments/slow_click_weber.py --self-test
  python3 -I experiments/slow_click_weber.py --screen --out-list /tmp/candidates.tsv
  python3 -I experiments/slow_click_weber.py --download --in-list /tmp/candidates.tsv --audio-dir "$D" --manifest experiments/slow-click-weber-manifest.tsv
  python3 -I experiments/slow_click_weber.py --extract --audio-dir "$D" --manifest experiments/slow-click-weber-manifest.tsv --out-tracks experiments/slow-click-weber-tracks.tsv --out-clicks experiments/slow-click-weber-clicks.tsv
  python3 -I experiments/slow_click_weber.py --score --tracks experiments/slow-click-weber-tracks.tsv --clicks experiments/slow-click-weber-clicks.tsv --out-json /tmp/report.json
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import subprocess
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
from scipy import signal

# ---------------------------------------------------------------------------
# Frozen constants (match slow-click-weber-plan.md exactly)
# ---------------------------------------------------------------------------
AEON_FS = 16000
S09_FS = 20000
PAIRS_4CH = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]

GCS_API = "https://storage.googleapis.com/storage/v1/b/noaa-passive-bioacoustic/o"
GCS_BASE = "https://storage.googleapis.com/noaa-passive-bioacoustic/"
S09_DAV_BASE = "https://libdrive.ethz.ch/public.php/dav/files/teraP2NGnZWWSAi/BottomHydrophones/flac/"

AEON_AMAR370_PREFIX = "aeon/audio/aeon1-nec/aeon_aeon1-nec_amar370.1-2-3-4.16000/audio/"
AEON_AMAR511_PREFIX = "aeon/audio/aeon1/aeon_aeon1_amar511.1-2-3-4.16000/audio/"

# Human-logged S09 untouched clang excursion candidate timestamps (UTC)
S09_LOGGED_CANDIDATES = [
    ("2023-11-26", ["2023-11-26--11-30-00.flac", "2023-11-26--11-40-00.flac"]),
    ("2023-12-01", ["2023-12-01--01-30-00.flac", "2023-12-01--02-00-00.flac", "2023-12-01--02-30-00.flac"]),
    ("2023-12-15", ["2023-12-15--21-30-00.flac", "2023-12-15--22-00-00.flac", "2023-12-15--23-50-00.flac"]),
    ("2023-12-28", ["2023-12-28--17-10-00.flac", "2023-12-28--17-40-00.flac", "2023-12-28--18-00-00.flac"]),
    ("2024-01-01", ["2024-01-01--17-30-00.flac", "2024-01-01--17-50-00.flac", "2024-01-01--18-00-00.flac"]),
]
S09_DEV_DATES = {f"2023-12-{d:02d}" for d in range(16, 23)}

SCALE_2ND_DIFF = 1.4826 / math.sqrt(1.5)
SCALE_RATIO = 1.4826 / math.sqrt(2.0)
BOOT_SEED = 20261223
BOOT_REPS = 5000


# ---------------------------------------------------------------------------
# Low-level I/O & decoding
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            buf = f.read(1 << 20)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


def fetch_bytes(url: str, byte_end: int | None = None, tries: int = 4, timeout: int = 120) -> bytes:
    headers = {"Range": f"bytes=0-{byte_end}"} if byte_end is not None else {}
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(2 ** k)
    raise RuntimeError(f"Failed to fetch {url}")


def decode_audio_bytes(raw: bytes, nch: int, target_fs: int | None = None, is_wav_prefix: bool = False) -> np.ndarray:
    """Decode FLAC or WAV bytes to float32 array of shape (nch, n_samples)."""
    if is_wav_prefix:
        # Truncated 24-bit PCM WAV header parsing (clean, zero ffmpeg length warnings)
        pos = raw.find(b"data")
        if pos >= 0 and pos + 8 < len(raw):
            pcm = raw[pos + 8:]
            frame_bytes = 3 * nch
            n_frames = len(pcm) // frame_bytes
            if n_frames > 0:
                b = np.frombuffer(pcm[: n_frames * frame_bytes], dtype=np.uint8).reshape(n_frames, nch, 3)
                # signed 24-bit little-endian -> float32 in [-1, 1]
                v = (
                    b[:, :, 0].astype(np.int32)
                    | (b[:, :, 1].astype(np.int32) << 8)
                    | (b[:, :, 2].astype(np.int32) << 16)
                )
                v = np.where(v >= 0x800000, v - 0x1000000, v)
                return (v.astype(np.float32) / float(1 << 23)).T
    cmd = ["ffmpeg", "-v", "error", "-i", "pipe:0"]
    if target_fs is not None:
        cmd += ["-ar", str(target_fs)]
    cmd += ["-f", "f32le", "-acodec", "pcm_f32le", "pipe:1"]
    proc = subprocess.run(cmd, input=raw, capture_output=True)
    arr = np.frombuffer(proc.stdout, dtype="<f4")
    n = (len(arr) // nch) * nch
    if n == 0:
        return np.zeros((nch, 0), dtype=np.float32)
    return arr[:n].reshape(-1, nch).T


def decode_audio_file(path: Path, nch: int, target_fs: int | None = None) -> np.ndarray:
    """Decode local audio file to float32 (nch, n_samples)."""
    cmd = ["ffmpeg", "-v", "error", "-i", str(path)]
    if target_fs is not None:
        cmd += ["-ar", str(target_fs)]
    cmd += ["-f", "f32le", "-acodec", "pcm_f32le", "pipe:1"]
    out = subprocess.check_output(cmd)
    arr = np.frombuffer(out, dtype="<f4")
    n = (len(arr) // nch) * nch
    return arr[:n].reshape(-1, nch).T


# ---------------------------------------------------------------------------
# Acoustic detection, TDOA, tracking, echo exclusion (frozen plan Section 3)
# ---------------------------------------------------------------------------
def _aeon_filters() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    sos_all = signal.butter(4, [500, 7500], "bandpass", fs=AEON_FS, output="sos")
    sos_low = signal.butter(4, [500, 3000], "bandpass", fs=AEON_FS, output="sos")
    sos_hi = signal.butter(4, [3000, 7500], "bandpass", fs=AEON_FS, output="sos")
    return sos_all, sos_low, sos_hi


def _s09_filters() -> tuple[np.ndarray, np.ndarray]:
    sos_low = signal.butter(4, [500, 3500], "bandpass", fs=S09_FS, output="sos")
    sos_hi = signal.butter(4, [3500, 9500], "bandpass", fs=S09_FS, output="sos")
    return sos_low, sos_hi


def _detect_aeon_clicks(x: np.ndarray, min_snr: float = 4.0, max_closure: float = 0.06, peak_dist_ms: int = 35) -> list[tuple]:
    """Return list of (t_pk, t_onset25, snr, lf, rms_cl, tau01, tau02, tau03)."""
    if x.shape[0] != 4 or x.shape[1] < AEON_FS * 10:
        return []
    sos_all, sos_low, sos_hi = _aeon_filters()
    ya = signal.sosfilt(sos_all, x, axis=1)
    yl = signal.sosfilt(sos_low, x, axis=1)
    yh = signal.sosfilt(sos_hi, x, axis=1)

    nblk = (x.shape[1] // 16) * 16
    ea = np.sqrt((ya[:, :nblk] ** 2).mean(axis=0).reshape(-1, 16).mean(axis=1))
    el = np.sqrt((yl[:, :nblk] ** 2).mean(axis=0).reshape(-1, 16).mean(axis=1))

    blk_ms = 10000
    nb = max(1, len(ea) // blk_ms)
    if len(ea) >= blk_ms:
        med_a = np.median(ea[: nb * blk_ms].reshape(nb, blk_ms), axis=1)
        med_l = np.median(el[: nb * blk_ms].reshape(nb, blk_ms), axis=1)
        bidx = np.minimum(np.arange(len(ea)) // blk_ms, nb - 1)
        thr_a = med_a[bidx]
        thr_l = med_l[bidx]
    else:
        thr_a = np.full(len(ea), float(np.median(ea)))
        thr_l = np.full(len(el), float(np.median(el)))

    snr_a = ea / np.maximum(thr_a, 1e-12)
    snr_l = el / np.maximum(thr_l, 1e-12)
    snr = np.maximum(snr_a, snr_l)
    pks, _ = signal.find_peaks(snr, height=min_snr, distance=peak_dist_ms)

    ups, max_lag, w = 16, 8, 48
    ml = max_lag * ups
    nfft = 128
    box8 = np.ones(8, dtype=np.float64) / 8.0
    clicks = []

    for m in pks:
        c = int(m * 16)
        if c < 400 or c + 400 >= x.shape[1]:
            continue
        ew0 = (ya[:, c - 32 : c + 32] ** 2).mean(axis=0)
        c = c - 32 + int(np.argmax(ew0))
        if c < 400 or c + 400 >= x.shape[1]:
            continue
        seg = ya[:, c - w : c + w]
        e_lo = float(np.sum(yl[:, c - 160 : c + 160] ** 2))
        e_hi = float(np.sum(yh[:, c - 160 : c + 160] ** 2))
        lf = e_lo / max(e_lo + e_hi, 1e-18)

        F = np.fft.rfft(seg, n=nfft, axis=1)
        tp = []
        for i, j in PAIRS_4CH:
            cc = np.fft.irfft(F[i] * np.conj(F[j]), n=nfft * ups)
            pos = np.concatenate([cc[-ml:], cc[: ml + 1]])
            k = int(np.argmax(pos)) - ml
            if 0 < k + ml < len(pos) - 1:
                y0, y1, y2 = float(pos[k + ml - 1]), float(pos[k + ml]), float(pos[k + ml + 1])
                den = y0 - 2.0 * y1 + y2
                dk = 0.5 * (y0 - y2) / den if abs(den) > 1e-15 else 0.0
            else:
                dk = 0.0
            tp.append((k + dk) / (AEON_FS * ups) * 1000.0)
        tp_arr = np.array(tp, dtype=np.float64)
        if float(np.max(np.abs(tp_arr))) > 0.45:
            continue
        cl = np.array([
            tp_arr[0] + tp_arr[3] - tp_arr[1],
            tp_arr[0] + tp_arr[4] - tp_arr[2],
            tp_arr[1] + tp_arr[5] - tp_arr[2],
        ])
        rms_cl = float(np.sqrt(np.mean(cl ** 2)))
        if rms_cl > max_closure:
            continue

        ew = np.convolve((seg ** 2).mean(axis=0), box8, mode="same")
        im = int(np.argmax(ew))
        if 0 < im < len(ew) - 1:
            y0, y1, y2 = float(ew[im - 1]), float(ew[im]), float(ew[im + 1])
            den = y0 - 2.0 * y1 + y2
            di = 0.5 * (y0 - y2) / den if abs(den) > 1e-15 else 0.0
        else:
            di = 0.0
        t_pk = (c - w + im + di) / AEON_FS

        # Leading-edge 25%-of-peak onset time within +/- 15 ms around c
        ew_wide = np.convolve((ya[:, c - 240 : c + 240] ** 2).mean(axis=0), box8, mode="same")
        ipk = int(np.argmax(ew_wide))
        thr25 = 0.25 * float(ew_wide[ipk])
        io_idx = ipk
        while io_idx > 0 and float(ew_wide[io_idx]) > thr25:
            io_idx -= 1
        t_onset25 = (c - 240 + io_idx) / AEON_FS

        clicks.append((t_pk, t_onset25, float(snr[m]), lf, rms_cl, float(tp_arr[0]), float(tp_arr[1]), float(tp_arr[2])))
    return clicks


def _collapse_multipath(pts: np.ndarray) -> np.ndarray:
    """Collapse reverberation/multipath within merge_dt; keep direct (first) arrival & max SNR."""
    if len(pts) < 2:
        return pts
    raw_g = np.diff(pts[:, 0])
    pos_g = raw_g[raw_g > 0.25]
    med_pos = float(np.median(pos_g)) if len(pos_g) > 0 else 0.5
    merge_dt = 0.65 if med_pos > 2.2 else 0.12
    ev = []
    i = 0
    while i < len(pts):
        j = i + 1
        while j < len(pts) and pts[j, 0] - pts[i, 0] < merge_dt:
            j += 1
        row = pts[i].copy()
        row[2] = float(pts[i:j, 2].max())  # max SNR across burst
        ev.append(row)
        i = j
    return np.array(ev, dtype=np.float64)


def _flag_echoes_and_isolation(
    tracks_ev: list[np.ndarray], iso_radius: float, tau_cols: slice
) -> tuple[list[bool], list[bool]]:
    """Flag multipath echo tracks (15-550 ms trailing a louder track) and spatial isolation."""
    n = len(tracks_ev)
    order = sorted(range(n), key=lambda k: (-float(np.median(tracks_ev[k][:, 2])), -len(tracks_ev[k])))
    is_echo = [False] * n
    non_echo_ordered: list[int] = []

    for idx in order:
        t = tracks_ev[idx][:, 0]
        flagged = False
        for prev_idx in non_echo_ordered:
            pt = tracks_ev[prev_idx][:, 0]
            pos = np.searchsorted(pt, t) - 1
            dt = np.where(pos >= 0, t - pt[np.maximum(pos, 0)], 999.0)
            in_w = (dt > 0.015) & (dt < 0.550)
            if int(in_w.sum()) >= 5 and float(in_w.mean()) >= 0.40:
                flagged = True
                break
        is_echo[idx] = flagged
        if not flagged:
            non_echo_ordered.append(idx)

    # Spatial isolation among non-echo tracks
    isolated = [True] * n
    med_taus = [np.median(ev[:, tau_cols], axis=0) for ev in tracks_ev]
    spans = [(float(ev[0, 0]), float(ev[-1, 0])) for ev in tracks_ev]
    for i in range(n):
        if is_echo[i]:
            isolated[i] = False
            continue
        for j in range(n):
            if i == j or is_echo[j]:
                continue
            # Check time overlap
            if spans[i][0] <= spans[j][1] and spans[j][0] <= spans[i][1]:
                if float(np.linalg.norm(med_taus[i] - med_taus[j])) <= iso_radius:
                    isolated[i] = False
                    break
    return is_echo, isolated


def track_aeon_recording(x: np.ndarray) -> tuple[list[dict[str, Any]], list[np.ndarray]]:
    """Run frozen AEON two-pass TDOA tracker. Returns track dicts and per-track event arrays."""
    clicks = _detect_aeon_clicks(x, min_snr=4.0, max_closure=0.06, peak_dist_ms=35)
    clicks.sort(key=lambda z: z[0])
    strong = [r for r in clicks if r[2] >= 6.0]
    weak = [r for r in clicks if r[2] < 6.0]

    tracks: list[dict[str, Any]] = []
    for row in strong:
        t = row[0]
        tau = np.array(row[5:8], dtype=np.float64)
        best_i, best_d = -1, 0.060
        for i, tr in enumerate(tracks):
            if t - tr["t_last"] > 45.0:
                continue
            d = float(np.linalg.norm(tau - tr["tau"]))
            if d < best_d:
                best_d = d
                best_i = i
        if best_i >= 0:
            tr = tracks[best_i]
            tr["pts"].append(row)
            tr["t_last"] = t
            tr["tau"] = 0.85 * tr["tau"] + 0.15 * tau
        else:
            tracks.append({"tau": tau, "t_last": t, "pts": [row]})

    big = [tr for tr in tracks if len(tr["pts"]) >= 10]
    for tr in big:
        arr = np.array(tr["pts"], dtype=np.float64)
        tr["t_arr"] = arr[:, 0]
        tr["tau_arr"] = arr[:, 5:8]

    for row in weak:
        t = row[0]
        tau = np.array(row[5:8], dtype=np.float64)
        best_i, best_d = -1, 0.055
        for i, tr in enumerate(big):
            if t < tr["t_arr"][0] - 15.0 or t > tr["t_arr"][-1] + 15.0:
                continue
            ti = np.array([np.interp(t, tr["t_arr"], tr["tau_arr"][:, k]) for k in range(3)])
            d = float(np.linalg.norm(tau - ti))
            if d < best_d:
                best_d = d
                best_i = i
        if best_i >= 0:
            big[best_i]["pts"].append(row)

    ev_list: list[np.ndarray] = []
    for tr in big:
        pts = np.array(sorted(tr["pts"], key=lambda z: z[0]), dtype=np.float64)
        ev = _collapse_multipath(pts)
        if len(ev) >= 10:
            ev_list.append(ev)

    if not ev_list:
        return [], []
    is_echo, isolated = _flag_echoes_and_isolation(ev_list, iso_radius=0.10, tau_cols=slice(5, 8))

    meta_list = []
    for idx, ev in enumerate(ev_list):
        g = np.diff(ev[:, 0])
        med_g = float(np.median(g))
        med_lf = float(np.median(ev[:, 3]))
        med_snr = float(np.median(ev[:, 2]))
        med_cl = float(np.median(ev[:, 4]))
        dt_po = (ev[:, 0] - ev[:, 1]) * 1000.0
        mad_po = float(np.median(np.abs(dt_po - np.median(dt_po))) * 1.4826)
        if is_echo[idx]:
            regime = "ECHO"
        elif med_g >= 2.5 and med_lf >= 0.55 and len(ev) >= 10:
            regime = "SLOW"
        elif 0.25 <= med_g <= 2.20 and len(ev) >= 20:
            regime = "HUNT"
        else:
            regime = "OTHER"
        dbl = float(((g >= 1.7 * med_g) & (g <= 2.3 * med_g)).mean()) if len(g) > 0 else 0.0
        spl = float((g < 0.6 * med_g).mean()) if len(g) > 0 else 0.0
        meta_list.append({
            "subarray": "AMAR4",
            "track_idx": idx,
            "regime": regime,
            "is_echo": int(is_echo[idx]),
            "isolated": int(isolated[idx]),
            "n_events": int(len(ev)),
            "med_gap_s": med_g,
            "med_lf": med_lf,
            "med_snr": med_snr,
            "med_closure_ms": med_cl,
            "mad_peak_onset_ms": mad_po,
            "dbl_miss_rate": dbl,
            "split_rate": spl,
        })
    return meta_list, ev_list


def track_s09_recording(x: np.ndarray) -> tuple[list[dict[str, Any]], list[np.ndarray]]:
    """Run frozen S09 7-ch triangle TDOA tracker independently on TriA and TriB."""
    if x.shape[0] != 7 or x.shape[1] < S09_FS * 10:
        return [], []
    sos_low, sos_hi = _s09_filters()
    box10 = np.ones(10, dtype=np.float64) / 10.0

    all_meta: list[dict[str, Any]] = []
    all_ev: list[np.ndarray] = []

    for sub_name, chs, max_ms in [("TriA", [0, 1, 2], 210), ("TriB", [4, 5, 6], 230)]:
        sub = x[chs]
        yl = signal.sosfilt(sos_low, sub, axis=1)
        yh = signal.sosfilt(sos_hi, sub, axis=1)
        nblk = (yl.shape[1] // 20) * 20
        el = np.sqrt((yl[:, :nblk] ** 2).reshape(3, -1, 20).mean(axis=2))
        eh = np.sqrt((yh[:, :nblk] ** 2).reshape(3, -1, 20).mean(axis=2))
        ea = np.sqrt(el ** 2 + eh ** 2)

        blk_ms = 10000
        nb = max(1, ea.shape[1] // blk_ms)
        if ea.shape[1] >= blk_ms:
            thr_a = np.median(ea[:, : nb * blk_ms].reshape(3, nb, blk_ms), axis=2)
            thr_l = np.median(el[:, : nb * blk_ms].reshape(3, nb, blk_ms), axis=2)
            bidx = np.minimum(np.arange(ea.shape[1]) // blk_ms, nb - 1)
        else:
            thr_a = np.median(ea, axis=1, keepdims=True)
            thr_l = np.median(el, axis=1, keepdims=True)
            bidx = np.zeros(ea.shape[1], dtype=np.int64)

        snr0 = np.maximum(
            ea[0] / np.maximum(thr_a[0, bidx], 1e-12),
            el[0] / np.maximum(thr_l[0, bidx], 1e-12),
        )
        pks, _ = signal.find_peaks(snr0, height=4.0, distance=40)
        clicks = []
        for idx in pks:
            if idx < max_ms + 50 or idx + max_ms + 50 >= ea.shape[1]:
                continue
            e_lo = float(np.sum(el[0, idx - 15 : idx + 15] ** 2))
            e_hi = float(np.sum(eh[0, idx - 15 : idx + 15] ** 2))
            lf = e_lo / max(e_lo + e_hi, 1e-18)
            env = el if lf >= 0.55 else ea
            thr_use = thr_l if lf >= 0.55 else thr_a
            s0 = env[0, idx - 20 : idx + 21]
            c01 = signal.correlate(env[1, idx - max_ms - 20 : idx + max_ms + 21], s0, mode="valid")
            k01 = int(np.argmax(c01)) - max_ms
            c02 = signal.correlate(env[2, idx - max_ms - 20 : idx + max_ms + 21], s0, mode="valid")
            k02 = int(np.argmax(c02)) - max_ms
            i1 = idx + k01
            if i1 < max_ms + 30 or i1 + max_ms + 30 >= env.shape[1]:
                continue
            c12 = signal.correlate(env[2, i1 - max_ms - 20 : i1 + max_ms + 21], env[1, i1 - 20 : i1 + 21], mode="valid")
            k12 = int(np.argmax(c12)) - max_ms
            cl = abs(k01 + k12 - k02)
            if cl > 2:
                continue
            i2 = idx + k02
            if float(env[1, i1 - 3 : i1 + 4].max()) / max(float(thr_use[1, bidx[i1]]), 1e-12) < 3.0:
                continue
            if float(env[2, i2 - 3 : i2 + 4].max()) / max(float(thr_use[2, bidx[i2]]), 1e-12) < 3.0:
                continue
            c = idx * 20
            if c < 300 or c + 300 >= yl.shape[1]:
                continue
            sig0 = yl[0] if lf >= 0.55 else (yl[0] + yh[0])
            ew = np.convolve(sig0[c - 300 : c + 300] ** 2, box10, mode="same")
            im = int(np.argmax(ew))
            if 0 < im < len(ew) - 1:
                y0, y1, y2 = float(ew[im - 1]), float(ew[im]), float(ew[im + 1])
                den = y0 - 2.0 * y1 + y2
                di = 0.5 * (y0 - y2) / den if abs(den) > 1e-15 else 0.0
            else:
                di = 0.0
            t_pk = (c - 300 + im + di) / S09_FS
            thr25 = 0.25 * float(ew[im])
            io_idx = im
            while io_idx > 0 and float(ew[io_idx]) > thr25:
                io_idx -= 1
            t_onset25 = (c - 300 + io_idx) / S09_FS
            clicks.append((t_pk, t_onset25, float(snr0[idx]), lf, float(cl), float(k01), float(k02), 0.0))

        clicks.sort(key=lambda z: z[0])
        tracks: list[dict[str, Any]] = []
        for row in clicks:
            t = row[0]
            lag = np.array(row[5:7], dtype=np.float64)
            bi, bd = -1, 8.0
            for i, tr in enumerate(tracks):
                if t - tr["t_last"] > 45.0:
                    continue
                d = float(np.linalg.norm(lag - tr["lag"]))
                if d < bd:
                    bd = d
                    bi = i
            if bi >= 0:
                tr = tracks[bi]
                tr["pts"].append(row)
                tr["t_last"] = t
                tr["lag"] = 0.80 * tr["lag"] + 0.20 * lag
            else:
                tracks.append({"lag": lag, "t_last": t, "pts": [row]})

        ev_list: list[np.ndarray] = []
        for tr in tracks:
            if len(tr["pts"]) < 10:
                continue
            pts = np.array(tr["pts"], dtype=np.float64)
            ev = _collapse_multipath(pts)
            if len(ev) >= 10:
                ev_list.append(ev)
        if not ev_list:
            continue
        is_echo, isolated = _flag_echoes_and_isolation(ev_list, iso_radius=15.0, tau_cols=slice(5, 7))
        for idx, ev in enumerate(ev_list):
            g = np.diff(ev[:, 0])
            med_g = float(np.median(g))
            med_lf = float(np.median(ev[:, 3]))
            med_snr = float(np.median(ev[:, 2]))
            med_cl = float(np.median(ev[:, 4]))
            dt_po = (ev[:, 0] - ev[:, 1]) * 1000.0
            mad_po = float(np.median(np.abs(dt_po - np.median(dt_po))) * 1.4826)
            if is_echo[idx]:
                regime = "ECHO"
            elif med_g >= 2.5 and med_lf >= 0.55 and len(ev) >= 10:
                regime = "SLOW"
            elif 0.25 <= med_g <= 2.20 and len(ev) >= 20:
                regime = "HUNT"
            else:
                regime = "OTHER"
            dbl = float(((g >= 1.7 * med_g) & (g <= 2.3 * med_g)).mean()) if len(g) > 0 else 0.0
            spl = float((g < 0.6 * med_g).mean()) if len(g) > 0 else 0.0
            all_meta.append({
                "subarray": sub_name,
                "track_idx": len(all_meta),
                "regime": regime,
                "is_echo": int(is_echo[idx]),
                "isolated": int(isolated[idx]),
                "n_events": int(len(ev)),
                "med_gap_s": med_g,
                "med_lf": med_lf,
                "med_snr": med_snr,
                "med_closure_ms": med_cl,
                "mad_peak_onset_ms": mad_po,
                "dbl_miss_rate": dbl,
                "split_rate": spl,
            })
            all_ev.append(ev)
    return all_meta, all_ev


# ---------------------------------------------------------------------------
# Stage-1 blind zero-scatter presence screening (frozen plan Section 2)
# ---------------------------------------------------------------------------
def _list_gcs_prefix(prefix: str) -> list[tuple[str, int]]:
    items: list[tuple[str, int]] = []
    tok = None
    while True:
        q = {"prefix": prefix, "maxResults": 1000, "fields": "nextPageToken,items(name,size)"}
        if tok:
            q["pageToken"] = tok
        url = GCS_API + "?" + urllib.parse.urlencode(q)
        with urllib.request.urlopen(url, timeout=30) as r:
            d = json.load(r)
        for it in d.get("items", []):
            sz = int(it.get("size", 0))
            if sz > 10_000_000 and (it["name"].endswith(".flac") or it["name"].endswith(".wav")):
                items.append((it["name"], sz))
        tok = d.get("nextPageToken")
        if not tok:
            break
    items.sort()
    return items


def _pick_anchor_files(items: list[tuple[str, int]], step_days: int) -> list[tuple[str, str, int]]:
    """Group by YYYYMMDD, step by step_days, pick nearest file to 00, 06, 12, 18 UTC within +/- 60 min."""
    by_date: dict[str, list[tuple[int, str, int]]] = defaultdict(list)
    for name, sz in items:
        base = name.split("/")[-1]
        parts = base.split(".")
        if len(parts) < 3:
            continue
        ts = parts[-2]  # YYYYMMDDTHHMMSSZ
        if len(ts) < 15 or ts[8] != "T":
            continue
        date = f"{ts[0:4]}-{ts[4:6]}-{ts[6:8]}"
        sec = int(ts[9:11]) * 3600 + int(ts[11:13]) * 60 + int(ts[13:15])
        by_date[date].append((sec, name, sz))

    out: list[tuple[str, str, int]] = []
    dates = sorted(by_date.keys())[::step_days]
    anchors = [0, 6 * 3600, 12 * 3600, 18 * 3600]
    for date in dates:
        recs = by_date[date]
        seen_names = set()
        for anc in anchors:
            best = min(recs, key=lambda r: abs(r[0] - anc))
            if abs(best[0] - anc) <= 3600 and best[1] not in seen_names:
                seen_names.add(best[1])
                out.append((date, best[1], best[2]))
    return out


def _screen_aeon_prefix(name: str, is_wav: bool) -> tuple[int, int]:
    """Zero-scatter prefix check: returns (n_lf_coherent_400ms, n_hf_coherent_35ms)."""
    nbytes = 6_000_000 if is_wav else 4_000_000
    raw = fetch_bytes(GCS_BASE + name, byte_end=nbytes - 1, timeout=60)
    x = decode_audio_bytes(raw, nch=4, is_wav_prefix=is_wav)
    if x.shape[1] < AEON_FS * 15:
        return 0, 0
    # Strictly zero inter-click interval or scatter check!
    clicks = _detect_aeon_clicks(x, min_snr=6.0, max_closure=0.08, peak_dist_ms=35)
    lf_times = sorted(r[0] for r in clicks if r[3] >= 0.60)
    # Count LF pulses separated by >= 400 ms (no gap regularity check!)
    n_lf = 0
    last_t = -999.0
    for t in lf_times:
        if t - last_t >= 0.40:
            n_lf += 1
            last_t = t
    n_hf = sum(1 for r in clicks if r[3] < 0.50)
    return n_lf, n_hf


def _screen_s09_prefix(fname: str) -> int:
    """Zero-scatter S09 prefix check on A1 and B1 (first 12 MB -> ~25 s @ 20 kHz)."""
    raw = fetch_bytes(S09_DAV_BASE + fname, byte_end=12_000_000 - 1, timeout=90)
    x = decode_audio_bytes(raw, nch=7, target_fs=S09_FS, is_wav_prefix=False)
    if x.shape[1] < S09_FS * 10:
        return 0
    sos_low, sos_hi = _s09_filters()
    best_n = 0
    for ch in (0, 4):  # A1, B1
        yl = signal.sosfilt(sos_low, x[ch])
        yh = signal.sosfilt(sos_hi, x[ch])
        nblk = (len(yl) // 20) * 20
        el = np.sqrt((yl[:nblk] ** 2).reshape(-1, 20).mean(axis=1))
        eh = np.sqrt((yh[:nblk] ** 2).reshape(-1, 20).mean(axis=1))
        med_l = float(np.median(el))
        pks, _ = signal.find_peaks(el / max(med_l, 1e-12), height=6.0, distance=400)
        n_lf = 0
        for idx in pks:
            s0, s1 = max(0, idx - 15), min(len(el), idx + 15)
            e_lo = float(np.sum(el[s0:s1] ** 2))
            e_hi = float(np.sum(eh[s0:s1] ** 2))
            if e_lo / max(e_lo + e_hi, 1e-18) >= 0.60:
                n_lf += 1
        if n_lf > best_n:
            best_n = n_lf
    return best_n


def run_blind_screen(out_list: Path) -> None:
    """Execute frozen Stage-1 zero-scatter screening across AEON and S09."""
    selected: list[dict[str, Any]] = []

    # 1. AEON AMAR370 (2024-2025, every 3rd date, cap 30 slow dates + up to 12 hunt-only dates)
    print("Listing AEON AMAR370 (2024-2025)...", flush=True)
    items_370 = _list_gcs_prefix(AEON_AMAR370_PREFIX)
    cand_370 = _pick_anchor_files(items_370, step_days=3)
    print(f"AMAR370 candidates: {len(cand_370)} files across {len({c[0] for c in cand_370})} dates", flush=True)

    slow_370_dates: set[str] = set()
    hunt_370_pool: list[tuple[str, str, int, int]] = []
    by_date_370: dict[str, list[tuple[str, int]]] = defaultdict(list)
    for d, nm, sz in cand_370:
        by_date_370[d].append((nm, sz))

    for date in sorted(by_date_370.keys()):
        if len(slow_370_dates) >= 30:
            break
        for nm, sz in by_date_370[date]:
            try:
                n_lf, n_hf = _screen_aeon_prefix(nm, is_wav=False)
            except Exception as exc:
                print(f"  WARN skip {nm}: {exc}", flush=True)
                continue
            if n_lf >= 3:
                slow_370_dates.add(date)
                selected.append({
                    "ocean": "NW_ATLANTIC", "source": "S-AEON-WEBER", "deployment": "AMAR370",
                    "date": date, "role": "SLOW_SCREEN", "remote_url": GCS_BASE + nm,
                    "filename": nm.split("/")[-1], "bytes": sz, "screen_lf": n_lf, "screen_hf": n_hf,
                })
                print(f"  [AMAR370 SLOW {len(slow_370_dates):2d}/30] {date} {nm.split('/')[-1]} lf={n_lf} hf={n_hf}", flush=True)
                break
            elif n_hf >= 15 and date not in {h[0] for h in hunt_370_pool}:
                hunt_370_pool.append((date, nm, sz, n_hf))

    # Add up to 10 extra hunting-active AMAR370 dates (disjoint from slow dates) to ensure robust hunting benchmark
    n_hunt_in_slow = sum(1 for s in selected if s["deployment"] == "AMAR370" and s["screen_hf"] >= 15)
    need_hunt = max(0, 15 - n_hunt_in_slow)
    added_hunt = 0
    for date, nm, sz, n_hf in hunt_370_pool:
        if added_hunt >= min(12, need_hunt):
            break
        if date in slow_370_dates:
            continue
        selected.append({
            "ocean": "NW_ATLANTIC", "source": "S-AEON-WEBER", "deployment": "AMAR370",
            "date": date, "role": "HUNT_BENCHMARK", "remote_url": GCS_BASE + nm,
            "filename": nm.split("/")[-1], "bytes": sz, "screen_lf": 0, "screen_hf": n_hf,
        })
        added_hunt += 1
        print(f"  [AMAR370 HUNT {added_hunt:2d}] {date} {nm.split('/')[-1]} hf={n_hf}", flush=True)

    # 2. AEON AMAR511 (2022-2023, every 6th date, cap 12 dates)
    print("Listing AEON AMAR511 (2022)...", flush=True)
    items_511 = _list_gcs_prefix(AEON_AMAR511_PREFIX)
    cand_511 = _pick_anchor_files(items_511, step_days=6)
    print(f"AMAR511 candidates: {len(cand_511)} files across {len({c[0] for c in cand_511})} dates", flush=True)
    by_date_511: dict[str, list[tuple[str, int]]] = defaultdict(list)
    for d, nm, sz in cand_511:
        by_date_511[d].append((nm, sz))

    slow_511_dates: set[str] = set()
    for date in sorted(by_date_511.keys()):
        if len(slow_511_dates) >= 12:
            break
        for nm, sz in by_date_511[date]:
            try:
                n_lf, n_hf = _screen_aeon_prefix(nm, is_wav=True)
            except Exception as exc:
                print(f"  WARN skip {nm}: {exc}", flush=True)
                continue
            if n_lf >= 3:
                slow_511_dates.add(date)
                selected.append({
                    "ocean": "NW_ATLANTIC", "source": "S-AEON-WEBER", "deployment": "AMAR511",
                    "date": date, "role": "SLOW_SCREEN", "remote_url": GCS_BASE + nm,
                    "filename": nm.split("/")[-1], "bytes": sz, "screen_lf": n_lf, "screen_hf": n_hf,
                })
                print(f"  [AMAR511 SLOW {len(slow_511_dates):2d}/12] {date} {nm.split('/')[-1]} lf={n_lf} hf={n_hf}", flush=True)
                break

    # 3. WhaleSonic S09 BottomHydrophones (untouched dates outside 2023-12-16..22, cap 12 dates)
    print("Listing S09 BottomHydrophones/flac...", flush=True)
    req = urllib.request.Request(S09_DAV_BASE, method="PROPFIND", headers={"Depth": "1"})
    with urllib.request.urlopen(req, timeout=30) as r:
        root = ET.fromstring(r.read())
    ns = {"d": "DAV:"}
    s09_sizes: dict[str, int] = {}
    s09_by_date: dict[str, list[str]] = defaultdict(list)
    for resp in root.findall("d:response", ns):
        href = resp.findtext("d:href", default="", namespaces=ns)
        sz = int(resp.findtext(".//d:getcontentlength", default="0", namespaces=ns) or 0)
        if href.endswith(".flac"):
            fn = href.split("/")[-1]
            dt = fn[:10]
            if dt not in S09_DEV_DATES:
                s09_sizes[fn] = sz
                s09_by_date[dt].append(fn)
    for dt in s09_by_date:
        s09_by_date[dt].sort()

    s09_dates: set[str] = set()
    # 3a. Human-logged clang dates first
    for dt, fns in S09_LOGGED_CANDIDATES:
        if len(s09_dates) >= 12:
            break
        for fn in fns:
            if fn not in s09_sizes:
                continue
            try:
                n_lf = _screen_s09_prefix(fn)
            except Exception as exc:
                print(f"  WARN S09 {fn}: {exc}", flush=True)
                continue
            if n_lf >= 3:
                s09_dates.add(dt)
                selected.append({
                    "ocean": "NORWEGIAN_SEA", "source": "S09", "deployment": "BMH7",
                    "date": dt, "role": "SLOW_SCREEN_LOGGED", "remote_url": S09_DAV_BASE + fn,
                    "filename": fn, "bytes": s09_sizes[fn], "screen_lf": n_lf, "screen_hf": -1,
                })
                print(f"  [S09 LOGGED {len(s09_dates):2d}/12] {dt} {fn} lf={n_lf}", flush=True)
                break

    # 3b. Every 3rd remaining untouched date at 00:00, 06:00, 12:00, 18:00 UTC
    rem_dates = sorted(d for d in s09_by_date if d not in s09_dates)[::3]
    for dt in rem_dates:
        if len(s09_dates) >= 12:
            break
        for hh in ("00-00-00", "06-00-00", "12-00-00", "18-00-00"):
            fn = f"{dt}--{hh}.flac"
            if fn not in s09_sizes:
                continue
            try:
                n_lf = _screen_s09_prefix(fn)
            except Exception as exc:
                print(f"  WARN S09 {fn}: {exc}", flush=True)
                continue
            if n_lf >= 3:
                s09_dates.add(dt)
                selected.append({
                    "ocean": "NORWEGIAN_SEA", "source": "S09", "deployment": "BMH7",
                    "date": dt, "role": "SLOW_SCREEN_GRID", "remote_url": S09_DAV_BASE + fn,
                    "filename": fn, "bytes": s09_sizes[fn], "screen_lf": n_lf, "screen_hf": -1,
                })
                print(f"  [S09 GRID {len(s09_dates):2d}/12] {dt} {fn} lf={n_lf}", flush=True)
                break

    out_list.parent.mkdir(parents=True, exist_ok=True)
    cols = ["ocean", "source", "deployment", "date", "role", "filename", "bytes", "screen_lf", "screen_hf", "remote_url"]
    with out_list.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(selected)
    print(f"Wrote {len(selected)} screened recordings to {out_list}", flush=True)


def run_download(in_list: Path, audio_dir: Path, manifest_path: Path, workers: int = 4) -> None:
    audio_dir.mkdir(parents=True, exist_ok=True)
    with in_list.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    def dl_one(row: dict[str, str]) -> dict[str, str]:
        fn = row["filename"]
        dst = audio_dir / fn
        exp_bytes = int(row["bytes"])
        if not (dst.exists() and dst.stat().st_size == exp_bytes):
            t0 = time.time()
            tmp = audio_dir / (fn + ".part")
            with urllib.request.urlopen(row["remote_url"], timeout=300) as r, tmp.open("wb") as out:
                while True:
                    buf = r.read(1 << 20)
                    if not buf:
                        break
                    out.write(buf)
            tmp.rename(dst)
            print(f"  Downloaded {fn} ({dst.stat().st_size / 1e6:.1f} MB in {time.time() - t0:.1f}s)", flush=True)
        digest = sha256_file(dst)
        out_row = dict(row)
        out_row["actual_bytes"] = str(dst.stat().st_size)
        out_row["sha256"] = digest
        return out_row

    manifest_rows = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(dl_one, rows):
            manifest_rows.append(res)

    manifest_rows.sort(key=lambda r: (r["ocean"], r["deployment"], r["date"], r["filename"]))
    cols = ["ocean", "source", "deployment", "date", "role", "filename", "actual_bytes", "sha256", "screen_lf", "screen_hf", "remote_url"]
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    with manifest_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in manifest_rows:
            w.writerow({k: r[k] for k in cols})
    print(f"Pinned {len(manifest_rows)} files in {manifest_path}", flush=True)


def run_extract(audio_dir: Path, manifest_path: Path, out_tracks: Path, out_clicks: Path) -> None:
    with manifest_path.open() as f:
        mrows = list(csv.DictReader(f, delimiter="\t"))

    track_rows: list[dict[str, Any]] = []
    click_rows: list[dict[str, Any]] = []
    global_tid = 0

    for idx, row in enumerate(mrows):
        fn = row["filename"]
        p = audio_dir / fn
        if not p.exists():
            raise FileNotFoundError(f"Missing pinned input file: {p}")
        got_sha = sha256_file(p)
        if got_sha != row["sha256"]:
            raise ValueError(f"SHA-256 mismatch on {fn}: expected {row['sha256']}, got {got_sha}")

        t0 = time.time()
        if row["ocean"] == "NW_ATLANTIC":
            x = decode_audio_file(p, nch=4, target_fs=None)
            metas, evs = track_aeon_recording(x)
        else:
            x = decode_audio_file(p, nch=7, target_fs=S09_FS)
            metas, evs = track_s09_recording(x)

        for m, ev in zip(metas, evs):
            tid = f"TR{global_tid:05d}"
            global_tid += 1
            tr_rec = {
                "track_id": tid,
                "ocean": row["ocean"],
                "source": row["source"],
                "deployment": row["deployment"],
                "date": row["date"],
                "role": row["role"],
                "filename": fn,
                "subarray": m["subarray"],
                "regime": m["regime"],
                "is_echo": m["is_echo"],
                "isolated": m["isolated"],
                "n_events": m["n_events"],
                "med_gap_s": f"{m['med_gap_s']:.6f}",
                "med_lf": f"{m['med_lf']:.4f}",
                "med_snr": f"{m['med_snr']:.3f}",
                "med_closure_ms": f"{m['med_closure_ms']:.5f}",
                "mad_peak_onset_ms": f"{m['mad_peak_onset_ms']:.4f}",
                "dbl_miss_rate": f"{m['dbl_miss_rate']:.5f}",
                "split_rate": f"{m['split_rate']:.5f}",
            }
            track_rows.append(tr_rec)
            # Only store non-echo SLOW and HUNT click times (keeps derived TSV compact!)
            if m["regime"] in ("SLOW", "HUNT"):
                for k in range(len(ev)):
                    click_rows.append({
                        "track_id": tid,
                        "event_idx": k,
                        "t_pk_s": f"{ev[k, 0]:.6f}",
                        "t_onset25_s": f"{ev[k, 1]:.6f}",
                        "snr": f"{ev[k, 2]:.3f}",
                        "lf": f"{ev[k, 3]:.4f}",
                        "closure_ms": f"{ev[k, 4]:.5f}",
                    })
        n_s = sum(1 for m in metas if m["regime"] == "SLOW")
        n_h = sum(1 for m in metas if m["regime"] == "HUNT")
        print(f"[{idx + 1:2d}/{len(mrows)}] {fn}: SLOW={n_s} HUNT={n_h} total_tracks={len(metas)} ({time.time() - t0:.1f}s)", flush=True)

    out_tracks.parent.mkdir(parents=True, exist_ok=True)
    tcols = [
        "track_id", "ocean", "source", "deployment", "date", "role", "filename",
        "subarray", "regime", "is_echo", "isolated", "n_events", "med_gap_s",
        "med_lf", "med_snr", "med_closure_ms", "mad_peak_onset_ms", "dbl_miss_rate", "split_rate",
    ]
    with out_tracks.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=tcols, delimiter="\t")
        w.writeheader()
        w.writerows(track_rows)

    ccols = ["track_id", "event_idx", "t_pk_s", "t_onset25_s", "snr", "lf", "closure_ms"]
    with out_clicks.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=ccols, delimiter="\t")
        w.writeheader()
        w.writerows(click_rows)
    print(f"Saved {len(track_rows)} tracks and {len(click_rows)} clicks.", flush=True)


# ---------------------------------------------------------------------------
# Scoring engine (frozen plan Sections 4 & 5)
# ---------------------------------------------------------------------------
def extract_triplets(
    gaps: np.ndarray,
    w_len: int,
    m_lo: float,
    m_hi: float,
    mode: str,
    g_lo: float = 0.0,
    g_hi: float = 1e9,
    rel_lo: float = 0.60,
    rel_hi: float = 1.45,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, int, int]:
    """Compute local usual gap m, 2nd-diff error e, ratios, z0, z1, and exclusion counts.

    Returns: (m_ok, e_ok, ratio_ok, z0_ok, z1_ok, n_in_m_band, n_kept)
    """
    if len(gaps) < w_len:
        empty = np.zeros(0, dtype=np.float64)
        return empty, empty, empty, empty, empty, 0, 0

    half = w_len // 2  # 3 for W=7, 6 for W=13
    w = np.lib.stride_tricks.sliding_window_view(gaps, w_len)
    mid_idx = (half - 1, half, half + 1)
    side = np.delete(w, mid_idx, axis=1)
    m = np.median(side, axis=1)
    in_m = (m >= m_lo) & (m <= m_hi)
    n_in_m = int(in_m.sum())

    if mode == "fixed":
        ok_g = ((w >= g_lo) & (w <= g_hi)).all(axis=1)
    elif mode == "1beat":
        ok_g = ((w >= rel_lo * m[:, None]) & (w <= rel_hi * m[:, None])).all(axis=1)
    else:
        raise ValueError(f"Unknown mode {mode}")

    keep = in_m & ok_g
    n_kept = int(keep.sum())
    if n_kept == 0:
        empty = np.zeros(0, dtype=np.float64)
        return empty, empty, empty, empty, empty, n_in_m, 0

    wk = w[keep]
    mk = m[keep]
    e = wk[:, half] - 0.5 * (wk[:, half - 1] + wk[:, half + 1])
    rat = np.abs(np.log(np.maximum(wk[:, half], 1e-9) / np.maximum(wk[:, half - 1], 1e-9)))
    z0 = np.clip(np.log(np.maximum(wk[:, half - 1], 1e-9) / mk), -0.3, 0.3)
    z1 = np.clip(np.log(np.maximum(wk[:, half], 1e-9) / mk), -0.3, 0.3)
    return mk, e, rat, z0, z1, n_in_m, n_kept


def track_detrended_rho1(gaps: np.ndarray, m_lo: float, m_hi: float, mode: str, g_lo: float, g_hi: float) -> tuple[np.ndarray, np.ndarray]:
    """Adjacent-gap lag-1 pairs (d_k, d_{k+1}) after removing track linear trend in ln(g).
    Unbiased i.i.d. null is ~0 (avoids the +0.28 shared-4-gap-median artifact in W=7 z0/z1)."""
    if len(gaps) < 8:
        return np.zeros(0), np.zeros(0)
    med = float(np.median(gaps))
    if not (m_lo <= med <= m_hi):
        return np.zeros(0), np.zeros(0)
    if mode == "fixed":
        ok = (gaps >= g_lo) & (gaps <= g_hi)
    else:
        ok = (gaps >= 0.60 * med) & (gaps <= 1.45 * med)
    idx = np.flatnonzero(ok)
    if len(idx) < 8:
        return np.zeros(0), np.zeros(0)
    lg = np.log(np.maximum(gaps[idx], 1e-9))
    slope, intercept = np.polyfit(idx.astype(np.float64), lg, 1)
    resid = lg - (slope * idx + intercept)
    # Keep strictly consecutive pairs in the original gap array
    adj = np.flatnonzero(np.diff(idx) == 1)
    if len(adj) < 5:
        return np.zeros(0), np.zeros(0)
    return resid[adj], resid[adj + 1]


def date_bootstrap_ci(vals: np.ndarray, seed: int = BOOT_SEED, reps: int = BOOT_REPS) -> dict[str, Any]:
    """Date-clustered median, mean, 95% percentile bootstrap CI of median, and LODO min/max."""
    vals = vals[np.isfinite(vals)]
    n = len(vals)
    if n == 0:
        return {"n_dates": 0, "median": None, "mean": None, "ci_lo": None, "ci_hi": None, "lodo_min": None, "lodo_max": None}
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(reps, n))
    boot_meds = np.median(vals[idx], axis=1)
    med = float(np.median(vals))
    mean = float(np.mean(vals))
    ci_lo = float(np.quantile(boot_meds, 0.025))
    ci_hi = float(np.quantile(boot_meds, 0.975))
    if n >= 2:
        lodo = [float(np.median(np.delete(vals, i))) for i in range(n)]
        lodo_min, lodo_max = min(lodo), max(lodo)
    else:
        lodo_min, lodo_max = med, med
    return {
        "n_dates": int(n),
        "median": round(med, 4),
        "mean": round(mean, 4),
        "ci_lo": round(ci_lo, 4),
        "ci_hi": round(ci_hi, 4),
        "lodo_min": round(lodo_min, 4),
        "lodo_max": round(lodo_max, 4),
    }


def summarize_dates(
    track_gaps_by_date: dict[str, list[np.ndarray]],
    w_len: int,
    m_lo: float,
    m_hi: float,
    mode: str,
    g_lo: float = 0.0,
    g_hi: float = 1e9,
    min_triplets_per_date: int = 5,
    seed: int = BOOT_SEED,
) -> dict[str, Any]:
    """Aggregate triplets by calendar date and compute date-clustered statistics."""
    date_err2: list[float] = []
    date_err2_ms: list[float] = []
    date_m_med: list[float] = []
    date_rat: list[float] = []
    date_rho1: list[float] = []
    date_rho1_dt: list[float] = []
    per_date_rows: list[dict[str, Any]] = []
    tot_in_m = 0
    tot_kept = 0

    for dt in sorted(track_gaps_by_date.keys()):
        ms, es, rats, z0s, z1s, d0s, d1s = [], [], [], [], [], [], []
        d_in_m, d_kept = 0, 0
        for gaps in track_gaps_by_date[dt]:
            mk, ek, rk, z0, z1, nm, nk = extract_triplets(gaps, w_len, m_lo, m_hi, mode, g_lo=g_lo, g_hi=g_hi)
            d_in_m += nm
            d_kept += nk
            if nk > 0:
                ms.append(mk)
                es.append(ek)
                rats.append(rk)
                z0s.append(z0)
                z1s.append(z1)
            r0, r1 = track_detrended_rho1(gaps, m_lo, m_hi, mode, g_lo, g_hi)
            if len(r0) > 0:
                d0s.append(r0)
                d1s.append(r1)
        tot_in_m += d_in_m
        tot_kept += d_kept
        if d_kept < min_triplets_per_date:
            continue
        m_all = np.concatenate(ms)
        e_all = np.concatenate(es)
        r_all = np.concatenate(rats)
        z0_all = np.concatenate(z0s)
        z1_all = np.concatenate(z1s)

        u = np.abs(e_all) / m_all
        err2_pct = float(100.0 * np.median(u) * SCALE_2ND_DIFF)
        err2_ms = float(1000.0 * np.median(np.abs(e_all)) * SCALE_2ND_DIFF)
        m_med = float(np.median(m_all))
        err_rat = float(100.0 * np.median(r_all) * SCALE_RATIO)
        if len(z0_all) >= 8 and float(np.std(z0_all)) > 1e-12 and float(np.std(z1_all)) > 1e-12:
            rho1 = float(np.corrcoef(z0_all, z1_all)[0, 1])
        else:
            rho1 = float("nan")
        if d0s:
            da, db = np.concatenate(d0s), np.concatenate(d1s)
            if len(da) >= 8 and float(np.std(da)) > 1e-12 and float(np.std(db)) > 1e-12:
                rho1_dt = float(np.corrcoef(da, db)[0, 1])
            else:
                rho1_dt = float("nan")
        else:
            rho1_dt = float("nan")

        date_err2.append(err2_pct)
        date_err2_ms.append(err2_ms)
        date_m_med.append(m_med)
        date_rat.append(err_rat)
        if math.isfinite(rho1):
            date_rho1.append(rho1)
        if math.isfinite(rho1_dt):
            date_rho1_dt.append(rho1_dt)
        per_date_rows.append({
            "date": dt,
            "n_triplets": d_kept,
            "n_in_m_band": d_in_m,
            "m_med_s": round(m_med, 4),
            "err2_pct": round(err2_pct, 4),
            "err2_ms": round(err2_ms, 3),
            "err_ratio_pct": round(err_rat, 4),
            "rho1": round(rho1, 4) if math.isfinite(rho1) else None,
            "rho1_detrend": round(rho1_dt, 4) if math.isfinite(rho1_dt) else None,
        })

    arr_e2 = np.array(date_err2, dtype=np.float64)
    arr_ms = np.array(date_err2_ms, dtype=np.float64)
    arr_m = np.array(date_m_med, dtype=np.float64)
    arr_rat = np.array(date_rat, dtype=np.float64)
    arr_rho = np.array(date_rho1, dtype=np.float64)
    arr_rho_dt = np.array(date_rho1_dt, dtype=np.float64)

    out = date_bootstrap_ci(arr_e2, seed=seed)
    out["err2_ms_median"] = round(float(np.median(arr_ms)), 3) if len(arr_ms) else None
    out["m_med_s_median"] = round(float(np.median(arr_m)), 4) if len(arr_m) else None
    out["err_ratio_pct_median"] = round(float(np.median(arr_rat)), 4) if len(arr_rat) else None
    out["rho1_median"] = round(float(np.median(arr_rho)), 4) if len(arr_rho) else None
    out["rho1_n_dates"] = int(len(arr_rho))
    out["rho1_detrend_median"] = round(float(np.median(arr_rho_dt)), 4) if len(arr_rho_dt) else None
    out["rho1_detrend_n_dates"] = int(len(arr_rho_dt))
    out["n_triplets_total"] = int(tot_kept)
    out["n_in_m_band_total"] = int(tot_in_m)
    out["pct_excluded_by_limits"] = round(100.0 * (1.0 - tot_kept / tot_in_m), 2) if tot_in_m > 0 else None
    out["per_date"] = per_date_rows
    return out


def compute_cross_beta(
    slow_dates: list[dict[str, Any]], hunt_dates: list[dict[str, Any]], seed: int = BOOT_SEED + 1
) -> dict[str, Any]:
    """Compute cross-regime Weber slope beta_cross = ln(s_slow/s_hunt) / ln(m_slow/m_hunt) with date bootstrap CI."""
    if len(slow_dates) < 2 or len(hunt_dates) < 2:
        return {"beta_cross": None, "ci_lo": None, "ci_hi": None, "ratio_pct": None}
    s_ms = np.array([r["err2_ms"] for r in slow_dates], dtype=np.float64)
    s_m = np.array([r["m_med_s"] for r in slow_dates], dtype=np.float64)
    h_ms = np.array([r["err2_ms"] for r in hunt_dates], dtype=np.float64)
    h_m = np.array([r["m_med_s"] for r in hunt_dates], dtype=np.float64)

    def _beta(sm: np.ndarray, sg: np.ndarray, hm: np.ndarray, hg: np.ndarray) -> float:
        return float(math.log(max(float(np.median(sm)), 1e-9) / max(float(np.median(hm)), 1e-9)) / math.log(float(np.median(sg)) / float(np.median(hg))))

    b_pt = _beta(s_ms, s_m, h_ms, h_m)
    ratio_pt = float(np.median([r["err2_pct"] for r in slow_dates]) / max(float(np.median([r["err2_pct"] for r in hunt_dates])), 1e-9))
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(BOOT_REPS):
        si = rng.integers(0, len(s_ms), size=len(s_ms))
        hi = rng.integers(0, len(h_ms), size=len(h_ms))
        bs.append(_beta(s_ms[si], s_m[si], h_ms[hi], h_m[hi]))
    return {
        "beta_cross": round(b_pt, 4),
        "ci_lo": round(float(np.quantile(bs, 0.025)), 4),
        "ci_hi": round(float(np.quantile(bs, 0.975)), 4),
        "ratio_slow_over_hunt_pct": round(ratio_pt, 4),
    }


def compute_within_slow_beta(slow_broad_dates: list[dict[str, Any]], seed: int = BOOT_SEED + 2) -> dict[str, Any]:
    """OLS slope of ln(err2_ms) on ln(m_med_s) across slow-click dates in [3.0, 10.0] s."""
    if len(slow_broad_dates) < 6:
        return {"beta_slow": None, "ci_lo": None, "ci_hi": None, "n_dates": len(slow_broad_dates)}
    x = np.log(np.array([r["m_med_s"] for r in slow_broad_dates], dtype=np.float64))
    y = np.log(np.maximum(np.array([r["err2_ms"] for r in slow_broad_dates], dtype=np.float64), 1e-6))
    if float(np.ptp(x)) < math.log(1.25):
        return {"beta_slow": None, "ci_lo": None, "ci_hi": None, "n_dates": len(slow_broad_dates), "note": "span<1.25x"}
    slope = float(np.polyfit(x, y, 1)[0])
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(BOOT_REPS):
        i = rng.integers(0, len(x), size=len(x))
        if float(np.ptp(x[i])) > 1e-6:
            bs.append(float(np.polyfit(x[i], y[i], 1)[0]))
    return {
        "beta_slow": round(slope, 4),
        "ci_lo": round(float(np.quantile(bs, 0.025)), 4) if bs else None,
        "ci_hi": round(float(np.quantile(bs, 0.975)), 4) if bs else None,
        "n_dates": len(slow_broad_dates),
        "span_ratio": round(float(math.exp(np.ptp(x))), 3),
    }


def evaluate_primary_verdict(
    e_fixed: dict[str, Any],
    e_fixed_hi: dict[str, Any],
    e_1beat: dict[str, Any],
    e_hunt_1beat: dict[str, Any],
    dbl_med: float,
) -> dict[str, Any]:
    """Exact frozen primary decision rule (plan Section 5.1)."""
    if (
        e_fixed["n_dates"] < 10
        or e_1beat["n_dates"] < 10
        or e_hunt_1beat["n_dates"] < 8
        or e_hunt_1beat["median"] is None
        or not (1.00 <= e_hunt_1beat["median"] <= 3.50)
    ):
        return {"verdict": "INCONCLUSIVE_LOW_SUPPORT", "fixed_ref_used": "NONE"}

    if dbl_med < 0.08:
        ref = e_fixed
        ref_name = "E_fixed"
    elif e_fixed_hi["n_dates"] >= 8:
        ref = e_fixed_hi
        ref_name = "E_fixed_hiSNR"
    else:
        ref = e_fixed
        ref_name = "E_fixed"

    p1, lo1, hi1 = e_1beat["median"], e_1beat["ci_lo"], e_1beat["ci_hi"]
    pr, lor, hir = ref["median"], ref["ci_lo"], ref["ci_hi"]

    if p1 <= 0.70 and hi1 < 1.00 and pr <= 0.70 and hir < 1.00:
        verdict = "TARGET_STEERING_OR_COUNTER"
    elif (
        1.40 <= p1 <= 3.00 and lo1 >= 1.00 and hi1 <= 3.60
        and 1.40 <= pr <= 3.00 and lor >= 1.00 and hir <= 3.60
    ):
        verdict = "WEBER_CONSISTENT"
    elif (
        p1 > 3.00 and lo1 > 3.00 and pr > 3.00 and lor > 3.00
        and (e_fixed_hi["n_dates"] < 6 or (e_fixed_hi["median"] is not None and e_fixed_hi["median"] > 3.00))
    ):
        verdict = "LOOSER_THAN_WEBER"
    elif (
        0.70 < p1 < 1.40 and lo1 > 0.70 and hi1 < 1.40
        and 0.70 < pr < 1.40 and lor > 0.70 and hir < 1.40
    ):
        verdict = "INTERMEDIATE"
    else:
        verdict = "INCONCLUSIVE_MIXED_OR_WIDE_CI"

    return {
        "verdict": verdict,
        "fixed_ref_used": ref_name,
        "dbl_med": round(dbl_med, 4),
    }


def _regime_of_point(val: float) -> str:
    if val <= 0.70:
        return "TARGET_STEERING_OR_COUNTER"
    if val < 1.40:
        return "INTERMEDIATE"
    if val <= 3.00:
        return "WEBER_CONSISTENT"
    return "LOOSER_THAN_WEBER"


def evaluate_second_ocean_verdict(primary_verdict: str, primary_1b: dict[str, Any], s09_1b: dict[str, Any]) -> str:
    """Exact frozen cross-ocean replication rule (plan Section 5.2)."""
    if s09_1b["n_dates"] < 5 or s09_1b["median"] is None:
        return "UNDERPOWERED_SECOND_OCEAN"
    decisive = {"TARGET_STEERING_OR_COUNTER", "INTERMEDIATE", "WEBER_CONSISTENT", "LOOSER_THAN_WEBER"}
    if primary_verdict not in decisive:
        return "SECOND_OCEAN_DESCRIPTIVE_ONLY"
    s_reg = _regime_of_point(s09_1b["median"])
    p_lo, p_hi = primary_1b["ci_lo"], primary_1b["ci_hi"]
    s_lo, s_hi = s09_1b["ci_lo"], s09_1b["ci_hi"]
    ci_overlap = (s_lo <= p_hi) and (p_lo <= s_hi)

    if s_reg == primary_verdict and ci_overlap:
        return "REPLICATED_CROSS_OCEAN"
    # Check if S09 95% CI lies wholly outside AEON's regime bounds
    bounds = {
        "TARGET_STEERING_OR_COUNTER": (0.0, 0.70),
        "INTERMEDIATE": (0.70, 1.40),
        "WEBER_CONSISTENT": (1.40, 3.00),
        "LOOSER_THAN_WEBER": (3.00, 1e9),
    }[primary_verdict]
    if s_hi < bounds[0] or s_lo > bounds[1]:
        return "DIVERGED_CROSS_OCEAN"
    return "INCONCLUSIVE_SECOND_OCEAN"


def score_from_tables(tracks_path: Path, clicks_path: Path, out_json: Path | None = None) -> dict[str, Any]:
    with tracks_path.open() as f:
        tracks = list(csv.DictReader(f, delimiter="\t"))
    clicks_pk: dict[str, list[float]] = defaultdict(list)
    clicks_on: dict[str, list[float]] = defaultdict(list)
    with clicks_path.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            clicks_pk[row["track_id"]].append(float(row["t_pk_s"]))
            clicks_on[row["track_id"]].append(float(row["t_onset25_s"]))

    def build_date_map(
        ocean: str,
        regime: str,
        deployment: str | None = None,
        hi_snr_only: bool = False,
        use_onset: bool = False,
    ) -> tuple[dict[str, list[np.ndarray]], list[dict[str, str]]]:
        dmap: dict[str, list[np.ndarray]] = defaultdict(list)
        used_tr: list[dict[str, str]] = []
        snr_thr = 10.0 if ocean == "NW_ATLANTIC" else 8.0
        for tr in tracks:
            if tr["ocean"] != ocean or tr["regime"] != regime:
                continue
            if deployment is not None and tr["deployment"] != deployment:
                continue
            if hi_snr_only and not (float(tr["med_snr"]) >= snr_thr and int(tr["isolated"]) == 1):
                continue
            ts = clicks_on[tr["track_id"]] if use_onset else clicks_pk[tr["track_id"]]
            if len(ts) < 8:
                continue
            g = np.diff(np.sort(np.array(ts, dtype=np.float64)))
            dmap[tr["date"]].append(g)
            used_tr.append(tr)
        return dmap, used_tr

    report: dict[str, Any] = {"oceans": {}}
    for ocean in ("NW_ATLANTIC", "NORWEGIAN_SEA"):
        slow_map, slow_tr = build_date_map(ocean, "SLOW")
        slow_hi_map, slow_hi_tr = build_date_map(ocean, "SLOW", hi_snr_only=True)
        slow_on_map, _ = build_date_map(ocean, "SLOW", use_onset=True)
        hunt_map, hunt_tr = build_date_map(ocean, "HUNT")

        # Date-level double-gap median across slow tracks
        dbl_by_date: dict[str, list[float]] = defaultdict(list)
        for tr in slow_tr:
            dbl_by_date[tr["date"]].append(float(tr["dbl_miss_rate"]))
        dbl_med = float(np.median([np.median(v) for v in dbl_by_date.values()])) if dbl_by_date else 0.0

        # Picking precision audit across slow tracks
        cls_ms = [float(tr["med_closure_ms"]) for tr in slow_tr]
        po_ms = [float(tr["mad_peak_onset_ms"]) for tr in slow_tr]

        e_fixed = summarize_dates(slow_map, 7, 4.0, 7.5, "fixed", g_lo=3.0, g_hi=9.0)
        e_fixed_hi = summarize_dates(slow_hi_map, 7, 4.0, 7.5, "fixed", g_lo=3.0, g_hi=9.0)
        e_1beat = summarize_dates(slow_map, 7, 4.0, 7.5, "1beat")
        e_1beat_hi = summarize_dates(slow_hi_map, 7, 4.0, 7.5, "1beat")
        e_onset_1beat = summarize_dates(slow_on_map, 7, 4.0, 7.5, "1beat")
        e_w13_fixed = summarize_dates(slow_map, 13, 4.0, 7.5, "fixed", g_lo=3.0, g_hi=9.0)
        e_w13_1beat = summarize_dates(slow_map, 13, 4.0, 7.5, "1beat")
        e_strict_band = summarize_dates(slow_map, 7, 4.5, 7.5, "1beat")
        e_broad_band = summarize_dates(slow_map, 7, 3.0, 10.0, "1beat")

        # Full floor.py-style fixed-bound sweep (no hidden limits!)
        floor_sweep = {}
        for label, lo, hi in [
            ("all_[0,inf]", 0.0, 1e9),
            ("[2.0,15.0]s", 2.0, 15.0),
            ("[2.5,11.0]s", 2.5, 11.0),
            ("[3.0,9.0]s", 3.0, 9.0),
            ("[3.0,8.5]s", 3.0, 8.5),
            ("[3.5,8.0]s", 3.5, 8.0),
        ]:
            s = summarize_dates(slow_map, 7, 4.0, 7.5, "fixed", g_lo=lo, g_hi=hi)
            floor_sweep[label] = {k: v for k, v in s.items() if k != "per_date"}

        # Same-array hunting benchmark
        hunt_all = summarize_dates(hunt_map, 7, 0.35, 1.65, "fixed", g_lo=0.0, g_hi=1e9)
        hunt_t1842 = summarize_dates(hunt_map, 7, 0.35, 1.65, "fixed", g_lo=0.1, g_hi=4.0)
        hunt_1beat = summarize_dates(hunt_map, 7, 0.35, 1.65, "1beat")
        hunt_w13_1beat = summarize_dates(hunt_map, 13, 0.35, 1.65, "1beat")

        beta_cross_1b = compute_cross_beta(e_1beat["per_date"], hunt_1beat["per_date"])
        beta_cross_fix = compute_cross_beta(e_fixed["per_date"], hunt_t1842["per_date"])
        beta_slow = compute_within_slow_beta(e_broad_band["per_date"])

        deployments = {}
        for dep in sorted({tr["deployment"] for tr in slow_tr}):
            dm, _ = build_date_map(ocean, "SLOW", deployment=dep)
            hm, _ = build_date_map(ocean, "HUNT", deployment=dep)
            deployments[dep] = {
                "slow_fixed": {k: v for k, v in summarize_dates(dm, 7, 4.0, 7.5, "fixed", g_lo=3.0, g_hi=9.0).items() if k != "per_date"},
                "slow_1beat": {k: v for k, v in summarize_dates(dm, 7, 4.0, 7.5, "1beat").items() if k != "per_date"},
                "hunt_1beat": {k: v for k, v in summarize_dates(hm, 7, 0.35, 1.65, "1beat").items() if k != "per_date"},
            }

        report["oceans"][ocean] = {
            "n_slow_tracks": len(slow_tr),
            "n_slow_hiSNR_tracks": len(slow_hi_tr),
            "n_hunt_tracks": len(hunt_tr),
            "n_echo_tracks": sum(1 for tr in tracks if tr["ocean"] == ocean and tr["regime"] == "ECHO"),
            "dbl_miss_rate_date_median": round(dbl_med, 4),
            "picking_audit": {
                "med_closure_ms": round(float(np.median(cls_ms)), 5) if cls_ms else None,
                "med_peak_onset_mad_ms": round(float(np.median(po_ms)), 4) if po_ms else None,
            },
            "E_fixed": e_fixed,
            "E_fixed_hiSNR": e_fixed_hi,
            "E_1beat": e_1beat,
            "E_1beat_hiSNR": {k: v for k, v in e_1beat_hi.items() if k != "per_date"},
            "E_onset25_1beat": {k: v for k, v in e_onset_1beat.items() if k != "per_date"},
            "E_W13_fixed": {k: v for k, v in e_w13_fixed.items() if k != "per_date"},
            "E_W13_1beat": {k: v for k, v in e_w13_1beat.items() if k != "per_date"},
            "E_strict_4.5_7.5_1beat": {k: v for k, v in e_strict_band.items() if k != "per_date"},
            "E_broad_3.0_10.0_1beat": {k: v for k, v in e_broad_band.items() if k != "per_date"},
            "floor_sweep": floor_sweep,
            "hunt_all": {k: v for k, v in hunt_all.items() if k != "per_date"},
            "hunt_t1842": {k: v for k, v in hunt_t1842.items() if k != "per_date"},
            "hunt_1beat": {k: v for k, v in hunt_1beat.items() if k != "per_date"},
            "hunt_W13_1beat": {k: v for k, v in hunt_w13_1beat.items() if k != "per_date"},
            "beta_cross_1beat": beta_cross_1b,
            "beta_cross_fixed": beta_cross_fix,
            "beta_within_slow": beta_slow,
            "deployments": deployments,
        }

    ae = report["oceans"]["NW_ATLANTIC"]
    s09 = report["oceans"]["NORWEGIAN_SEA"]
    pv = evaluate_primary_verdict(ae["E_fixed"], ae["E_fixed_hiSNR"], ae["E_1beat"], ae["hunt_1beat"], ae["dbl_miss_rate_date_median"])
    sv = evaluate_second_ocean_verdict(pv["verdict"], ae["E_1beat"], s09["E_1beat"])
    report["verdicts"] = {
        "primary_ocean_NW_ATLANTIC": pv,
        "independent_ocean_NORWEGIAN_SEA": sv,
    }

    if out_json is not None:
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(report, indent=2))
    print_summary(report)
    return report


def print_summary(report: dict[str, Any]) -> None:
    print("\n================ SLOW-CLICK WEBER SUMMARY ================")
    for ocean, d in report["oceans"].items():
        print(f"\n--- {ocean} (SLOW tracks={d['n_slow_tracks']}, hiSNR={d['n_slow_hiSNR_tracks']}, HUNT={d['n_hunt_tracks']}, ECHO_excl={d['n_echo_tracks']}) ---")
        print(f"  Picking audit: closure={d['picking_audit']['med_closure_ms']} ms, peak-vs-onset MAD={d['picking_audit']['med_peak_onset_mad_ms']} ms, dbl_miss_med={100*d['dbl_miss_rate_date_median']:.1f}%")
        for name in ("E_fixed", "E_fixed_hiSNR", "E_1beat", "E_1beat_hiSNR", "E_onset25_1beat", "E_W13_1beat", "hunt_t1842", "hunt_1beat"):
            s = d[name]
            print(f"  {name:16s}: med={s['median']}% (95% [{s['ci_lo']}, {s['ci_hi']}]) mean={s['mean']}% | n_dates={s['n_dates']} triplets={s['n_triplets_total']} | m={s['m_med_s_median']}s | rat={s['err_ratio_pct_median']}% | rho1={s['rho1_median']} | rho1_dt={s['rho1_detrend_median']}")
        print(f"  beta_cross (1beat): {d['beta_cross_1beat']}")
        print(f"  beta_within_slow:   {d['beta_within_slow']}")
        print("  Floor sweep (fixed bounds, 4.0-7.5 s usual gap):")
        for lbl, s in d["floor_sweep"].items():
            print(f"    {lbl:14s}: med={s['median']}% (95% [{s['ci_lo']}, {s['ci_hi']}]) n_dates={s['n_dates']} excl={s['pct_excluded_by_limits']}%")
        for dep, dd in d["deployments"].items():
            print(f"  Deployment {dep}: slow_fix={dd['slow_fixed']['median']}% (n={dd['slow_fixed']['n_dates']}) | slow_1b={dd['slow_1beat']['median']}% (n={dd['slow_1beat']['n_dates']}) | hunt_1b={dd['hunt_1beat']['median']}% (n={dd['hunt_1beat']['n_dates']})")
    print("\nVERDICTS:", json.dumps(report["verdicts"], indent=2))


# ---------------------------------------------------------------------------
# Comprehensive synthetic self-test & power calibration (plan Section 6)
# ---------------------------------------------------------------------------
def _simulate_bout_gaps(
    rng: np.random.Generator, n_clicks: int, mean_ici: float, true_err_frac: float, p_miss: float, walk: float = 0.0
) -> np.ndarray:
    """Simulate a click train with Gaussian relative timing error, optional tempo wander, and random missed clicks."""
    # Draw latent ICIs: g_k = mean_ici * exp(drift_k + eps_k)
    eps = rng.normal(0.0, true_err_frac, size=n_clicks)
    if walk > 0.0:
        step_sd = walk * true_err_frac
        drift = np.cumsum(rng.normal(0.0, step_sd, size=n_clicks))
        drift -= np.mean(drift)
    else:
        drift = np.zeros(n_clicks)
    g_true = mean_ici * np.exp(drift + eps)
    t_true = np.concatenate([[0.0], np.cumsum(g_true)])
    if p_miss > 0.0:
        keep = rng.random(len(t_true)) >= p_miss
        keep[0] = True
        keep[-1] = True
        t_obs = t_true[keep]
    else:
        t_obs = t_true
    return np.diff(t_obs)


def run_self_test() -> None:
    print("=== SELF-TEST 1: Unbiasedness across true scatter (0.3% to 8.0%) x missed-click rates ===")
    rng = np.random.default_rng(42)
    for walk in (0.0, 0.5):
        print(f"\n-- Tempo wander walk={walk} --")
        for true_pct in (0.30, 0.66, 1.05, 2.00, 4.50, 8.00):
            line = [f"true={true_pct:4.2f}%:"]
            for p_miss in (0.0, 0.05, 0.10, 0.20):
                dmap: dict[str, list[np.ndarray]] = {}
                for d in range(30):
                    ici = float(rng.uniform(4.5, 6.8))
                    dmap[f"D{d:02d}"] = [_simulate_bout_gaps(rng, 35, ici, true_pct / 100.0, p_miss, walk=walk)]
                s_fix = summarize_dates(dmap, 7, 4.0, 7.5, "fixed", g_lo=3.0, g_hi=9.0, seed=100)
                s_1b = summarize_dates(dmap, 7, 4.0, 7.5, "1beat", seed=100)
                line.append(f"miss={int(100*p_miss):2d}%[fix={s_fix['median']:5.2f}%,1b={s_1b['median']:5.2f}%,rho_dt={s_1b['rho1_detrend_median']:+.2f}]")
            print("  " + " | ".join(line))
            # Strict unbiasedness assertion at p_miss=0 and walk=0
            if walk == 0.0:
                dmap0 = {f"D{d:02d}": [_simulate_bout_gaps(rng, 45, 5.5, true_pct / 100.0, 0.0, 0.0)] for d in range(40)}
                r0 = summarize_dates(dmap0, 7, 4.0, 7.5, "1beat", seed=101)["median"]
                assert abs(r0 - true_pct) / true_pct < 0.15, f"Bias failure at {true_pct}%: got {r0}%"

    print("\n=== SELF-TEST 2: Cross-regime beta recovery (beta=0.0, 0.5, 1.0) ===")
    for b_true in (0.0, 0.5, 1.0):
        # Anchor hunting error at 2.0% at 0.6 s -> slow error at 6.0 s scales as 2.0% * 10^(b_true - 1)
        h_frac = 0.020
        s_frac = h_frac * (10.0 ** (b_true - 1.0))
        h_map = {f"D{d:02d}": [_simulate_bout_gaps(rng, 80, 0.60, h_frac, 0.08)] for d in range(25)}
        s_map = {f"D{d:02d}": [_simulate_bout_gaps(rng, 35, 6.00, s_frac, 0.05)] for d in range(25)}
        h_res = summarize_dates(h_map, 7, 0.35, 1.65, "1beat", seed=200)
        s_res = summarize_dates(s_map, 7, 4.0, 7.5, "1beat", seed=200)
        bc = compute_cross_beta(s_res["per_date"], h_res["per_date"], seed=201)
        print(f"  planted beta={b_true:.1f} -> recovered beta_cross={bc['beta_cross']:.3f} (95% [{bc['ci_lo']:.3f}, {bc['ci_hi']:.3f}]) | hunt={h_res['median']:.2f}% slow={s_res['median']:.2f}%")
        assert abs(bc["beta_cross"] - b_true) < 0.08, f"Beta recovery failed for {b_true}: {bc}"

    print("\n=== SELF-TEST 3: Monte Carlo power & false-verdict rates (100 trials/scenario, 5% miss, realistic date heterogeneity) ===")
    scenarios = [
        ("STEERING_0.45%", 0.45, "TARGET_STEERING_OR_COUNTER"),
        ("COUNTER_0.60%", 0.60, "TARGET_STEERING_OR_COUNTER"),
        ("INTERMED_1.05%", 1.05, "INTERMEDIATE"),
        ("WEBER_2.00%", 2.00, "WEBER_CONSISTENT"),
        ("LOOSER_4.20%", 4.20, "LOOSER_THAN_WEBER"),
    ]
    for n_dates in (15, 30):
        print(f"\n-- N_dates = {n_dates} (100 Monte Carlo studies, 5% miss, date log-SD 0.25) --")
        for label, true_pct, exp_verdict in scenarios:
            counts: dict[str, int] = defaultdict(int)
            for rep in range(100):
                s_map: dict[str, list[np.ndarray]] = {}
                h_map: dict[str, list[np.ndarray]] = {}
                for d in range(n_dates):
                    dt_err = true_pct * math.exp(float(rng.normal(0.0, 0.25)))
                    ici = float(rng.uniform(4.5, 6.8))
                    s_map[f"D{d:02d}"] = [_simulate_bout_gaps(rng, 30, ici, dt_err / 100.0, 0.05)]
                    h_map[f"D{d:02d}"] = [_simulate_bout_gaps(rng, 60, float(rng.uniform(0.5, 1.2)), 0.020 * math.exp(float(rng.normal(0.0, 0.2))), 0.08)]
                e_fix = summarize_dates(s_map, 7, 4.0, 7.5, "fixed", g_lo=3.0, g_hi=9.0, seed=300 + rep)
                e_1b = summarize_dates(s_map, 7, 4.0, 7.5, "1beat", seed=300 + rep)
                e_h = summarize_dates(h_map, 7, 0.35, 1.65, "1beat", seed=300 + rep)
                v = evaluate_primary_verdict(e_fix, e_fix, e_1b, e_h, dbl_med=0.05)["verdict"]
                counts[v] += 1
            hit = counts[exp_verdict]
            wrong = sum(c for k, c in counts.items() if k != exp_verdict and not k.startswith("INCONCLUSIVE"))
            inc = sum(c for k, c in counts.items() if k.startswith("INCONCLUSIVE"))
            print(f"  {label:16s} -> correct({exp_verdict})={hit:3d}% | wrong_decisive={wrong:2d}% | inconclusive={inc:2d}%")

    print("\n=== SELF-TEST 4: Synthetic 4-ch acoustic waveform TDOA, timing & echo rejection ===")
    dur_s = 120.0
    n_samp = int(dur_s * AEON_FS)
    x = rng.normal(0.0, 0.01, size=(4, n_samp)).astype(np.float32)
    # Plant a 5.0 s slow clicker with 2.0% true jitter at known sub-sample lags [0, +2.5, -1.5, +3.0] samples
    # PLUS a 120 ms trailing surface echo at different elevation lags [0, +1.0, +2.0, -2.0] samples
    t_clicks = np.cumsum(np.concatenate([[5.0], 5.0 * np.exp(rng.normal(0.0, 0.02, size=20))]))
    t_clicks = t_clicks[t_clicks < dur_s - 5.0]
    tt = np.arange(-80, 81) / AEON_FS
    pulse_base = np.exp(-0.5 * (tt / 0.0025) ** 2) * np.sin(2.0 * np.pi * 1400.0 * tt)
    lags_direct = [0.0, 2.5, -1.5, 3.0]  # samples at 16 kHz -> max ~0.19 ms
    lags_echo = [0.0, 1.0, 2.0, -2.0]
    for tc in t_clicks:
        for ch in range(4):
            # Direct path
            c0 = int(round(tc * AEON_FS + lags_direct[ch]))
            frac = (tc * AEON_FS + lags_direct[ch]) - c0
            tt_s = (np.arange(-80, 81) - frac) / AEON_FS
            w = np.exp(-0.5 * (tt_s / 0.0025) ** 2) * np.sin(2.0 * np.pi * 1400.0 * tt_s)
            x[ch, c0 - 80 : c0 + 81] += (0.5 * w).astype(np.float32)
            # Surface echo 120 ms later, lower amplitude
            ce = int(round((tc + 0.120) * AEON_FS + lags_echo[ch]))
            x[ch, ce - 80 : ce + 81] += (0.25 * pulse_base).astype(np.float32)

    metas, evs = track_aeon_recording(x)
    slow_m = [m for m in metas if m["regime"] == "SLOW"]
    echo_m = [m for m in metas if m["regime"] == "ECHO"]
    print(f"  Planted 1 slow whale ({len(t_clicks)} clicks) + 120 ms surface echo -> detected SLOW={len(slow_m)}, ECHO={len(echo_m)}")
    assert len(slow_m) == 1, f"Expected 1 SLOW track, got {metas}"
    assert len(echo_m) == 1, f"Expected 1 ECHO track rejected, got {metas}"
    ev0 = evs[slow_m[0]["track_idx"]]
    assert len(ev0) == len(t_clicks), f"Missed planted clicks: {len(ev0)} vs {len(t_clicks)}"
    dt_err_ms = (ev0[:, 0] - t_clicks) * 1000.0
    dt_sd_ms = float(np.std(dt_err_ms))
    print(f"  Recovered all {len(ev0)}/{len(t_clicks)} clicks | closure={slow_m[0]['med_closure_ms']:.5f} ms | timing SD={dt_sd_ms:.3f} ms")
    assert dt_sd_ms < 0.5, f"Timing precision too loose: {dt_sd_ms} ms"
    print("\nALL SELF-TESTS PASSED.")


def main() -> None:
    ap = argparse.ArgumentParser(description="T-1842 male slow-click Weber's law test.")
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--screen", action="store_true")
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--extract", action="store_true")
    ap.add_argument("--score", action="store_true")
    ap.add_argument("--out-list", type=Path)
    ap.add_argument("--in-list", type=Path)
    ap.add_argument("--audio-dir", type=Path)
    ap.add_argument("--manifest", type=Path)
    ap.add_argument("--out-tracks", type=Path)
    ap.add_argument("--out-clicks", type=Path)
    ap.add_argument("--tracks", type=Path)
    ap.add_argument("--clicks", type=Path)
    ap.add_argument("--out-json", type=Path)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    if args.self_test:
        run_self_test()
    elif args.screen:
        assert args.out_list is not None
        run_blind_screen(args.out_list)
    elif args.download:
        assert args.in_list and args.audio_dir and args.manifest
        run_download(args.in_list, args.audio_dir, args.manifest, workers=args.workers)
    elif args.extract:
        assert args.audio_dir and args.manifest and args.out_tracks and args.out_clicks
        run_extract(args.audio_dir, args.manifest, args.out_tracks, args.out_clicks)
    elif args.score:
        assert args.tracks and args.clicks
        score_from_tables(args.tracks, args.clicks, args.out_json)
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
