#!/usr/bin/env python3
"""Frozen Stage-A (coda hunt) and Stage-B (10-min stride, 5-min ON-block echo-line extraction)
pipeline for cross-ocean transfer test of T-4386 ("After a call more echo lines sink").

Every constant and rule matches experiments/cross-ocean-postcoda-sinking/plan.md verbatim.
Requires: Python 3.10+, numpy, scipy, and system `flac` binary. Zero numba dependency.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import json
import math
import pathlib
import shutil
import struct
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

import numpy as np
from scipy import signal

# ---- Exact T-4386 / mended.py constants (for 200 kHz HARP .x.flac audio) ----
BUCKET_URL = "https://storage.googleapis.com/noaa-passive-bioacoustic/"
BUCKET_API = "https://storage.googleapis.com/storage/v1/b/noaa-passive-bioacoustic/o"

Q = 4                        # 200 kHz -> 50 kHz (T-4386: 197.368 kHz -> 49.342 kHz)
BIN = 12                     # 0.240 ms per level step (T-4386: 0.2432 ms)
CLICK_DB = 18.0              # dB above local median noise
PRE_MS = 1.0                 # waveform cut start before peak
LONG_MS = 9.0                # waveform cut length
BANDS = (3e3, 6e3, 10e3, 16e3, 25e3, 40e3, 60e3)

# HARP 75 s raw-sector disk-write mask (established on quarantined DEV file USWTR06E_DL08_110820_005345)
HARP_MASK_START_S = 0.50     # drop clicks in [0.00, 0.50] s after each raw-sector start
HARP_MASK_END_S = 0.10       # drop clicks in [-0.10, 0.00] s before each raw-sector end
HARP_ZERO_L_START_S = 0.25   # zero L in [0.00, 0.25] s after each raw-sector start

# Coda rules (verbatim T-4386 whale.py + deterministic continuing-train isolation)
LIKE = 0.65
REACH = 0.60
STEP_DB = 9.0
ALONE = 0.60
COLOUR = -7.0
FAST = 500.0
SLOWEST = 850.0
EVEN = 0.13
ISO_WIN_S = 3.0              # +/- 3.0 s around coda for continuing-train rejection
ISO_MIN_CLICKS = 3           # >= 3 same-band clicks within +/- 25% of med_ici or 2*med_ici -> reject
ISO_TOL = 0.25
APART_S = 6 * 3600.0         # 6 hours between independent encounters

# Echo-line constants (verbatim T-4386 leaving.py / direction.py / after.py / turn.py)
STEPS = 4                    # 4 * 0.240 ms = 0.960 ms echo bin width (T-4386: 0.973 ms)
CAP = 64.0                   # quarter-dB cap
NEAR_ECHO_DB = 3.0           # mask echoes around other clicks >= S_q - 3 dB
FAR_MS = 600.0               # max echo delay searched
COLUMN_S = 5.0               # 5 s columns
LOW_BIN = 20                 # 19.2 ms; best() searches >= 2*LOW_BIN = 38.4 ms (> 26.7 ms 20m seabed bounce)
PIECE_COLS = 12              # 12 * 5 s = 60 s straight echo piece
LEAST_SCORE = 7.0            # minimum piece score
NEXT_BINS = 12               # non-maximum suppression delay bins
WAYS = np.arange(-20, 21, dtype=np.float64) / 10.0   # -2.0 .. +2.0 ms/s step 0.1
MOST_COL = 2.5               # per-column clip
SLOPE = 0.3                  # ms/s threshold for sinking / rising
NEARER = 2.0 / 1000.0        # steepness floor (2 m/s horizontal at 1 km)
NEXT_LINE_S = 95.0
OFF_MS = 14.0
BEND_MS_S = 1.0
BESIDE_MS = 60.0
FURTHER_S = 180.0

# Unified 10-min stride, 5-min ON-block grid
BLOCK_S = 300.0
STRIDE_S = 600.0
ALL_KS = [-8, -7, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6]
# Note: k = -8..-6 provide past lags (1,2,3) for control k = -5!
# Wait: for k=-5, lag 3 is B_{-8}; for k=+5, outcome is B_{+6}.
# All 15 blocks B_{-8}..B_{+6} span [-80 min, +65 min] around B_0!
EVAL_KS = [-5, -4, -3, -2, 0, 2, 3, 4, 5]
CTRL_KS = [-5, -4, -3, -2, 2, 3, 4, 5]


# ---- FLAC + HARP XWAV metadata and SEEKTABLE random-access decoding ----

def parse_flac_harp_header(buf: bytes) -> dict:
    """Parse STREAMINFO, SEEKTABLE, and XWAV 'harp' raw-sector timestamps from header bytes."""
    if len(buf) < 42 or buf[:4] != b"fLaC":
        raise ValueError("Not a valid FLAC stream")
    pos = 4
    sr = nsamp = min_blk = max_blk = ch = bps = 0
    streaminfo = b""
    seekpoints: list[tuple[int, int, int]] = []
    raws: list[tuple[int, int, float, int]] = []
    while pos + 4 <= len(buf):
        is_last = bool(buf[pos] & 0x80)
        btype = buf[pos] & 0x7F
        blen = (buf[pos + 1] << 16) | (buf[pos + 2] << 8) | buf[pos + 3]
        if pos + 4 + blen > len(buf):
            raise ValueError(f"Truncated FLAC metadata block type={btype} need={pos+4+blen} have={len(buf)}")
        data = buf[pos + 4 : pos + 4 + blen]
        if btype == 0:
            streaminfo = data
            min_blk, max_blk = struct.unpack(">HH", data[:4])
            sr = (data[10] << 12) | (data[11] << 4) | (data[12] >> 4)
            ch = ((data[12] >> 1) & 7) + 1
            bps = (((data[12] & 1) << 4) | (data[13] >> 4)) + 1
            nsamp = ((data[13] & 0x0F) << 32) | int.from_bytes(data[14:18], "big")
        elif btype == 3:
            for i in range(0, len(data), 18):
                sp_samp, sp_off, sp_ns = struct.unpack(">QQH", data[i : i + 18])
                if sp_samp != 0xFFFFFFFFFFFFFFFF:
                    seekpoints.append((sp_samp, sp_off, sp_ns))
        elif btype == 2 and b"harp" in data:
            c = data[data.find(b"harp") :]
            nraw = struct.unpack_from("<H", c, 44)[0]
            cum_samp = 0
            for k in range(nraw):
                off = 64 + 32 * k
                if off + 32 > len(c):
                    break
                yr, mo, dy, hr, mn, sc, ticks, _bl, blen_r, _wl, srate, _g = struct.unpack_from("<BBBBBBHIIIIB", c, off)
                if srate <= 0:
                    continue
                n_s = blen_r // 2
                ts = datetime(2000 + yr, mo, dy, hr, mn, sc, min(ticks * 1000, 999999), tzinfo=timezone.utc).timestamp()
                raws.append((cum_samp, cum_samp + n_s, ts, int(srate)))
                cum_samp += n_s
        pos += 4 + blen
        if is_last:
            break
    # Build contiguous ON blocks (consecutive raw sectors with <= 2.0 s gap)
    blocks: list[tuple[int, int, float, float]] = []
    if raws:
        s0, s1, u0, sr0 = raws[0]
        u_end = u0 + (s1 - s0) / float(sr0)
        for rs0, rs1, ru0, rsr in raws[1:]:
            if rsr == sr0 and abs(ru0 - u_end) <= 2.0:
                s1 = rs1
                u_end = ru0 + (rs1 - rs0) / float(rsr)
            else:
                blocks.append((s0, s1, u0, u_end))
                s0, s1, u0, sr0 = rs0, rs1, ru0, rsr
                u_end = ru0 + (rs1 - rs0) / float(rsr)
        blocks.append((s0, s1, u0, u_end))
    return {
        "sr": sr,
        "ch": ch,
        "bps": bps,
        "nsamp": nsamp,
        "min_blk": min_blk,
        "max_blk": max_blk,
        "audio_offset": pos,
        "streaminfo": streaminfo,
        "seekpoints": seekpoints,
        "raws": raws,
        "blocks": blocks,
    }


def http_range_get(gcs_object: str, start: int, end_inclusive: int, retries: int = 6) -> bytes:
    url = BUCKET_URL + urllib.parse.quote(gcs_object, safe="/")
    err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end_inclusive}"})
            with urllib.request.urlopen(req, timeout=45) as r:
                data = r.read()
                if r.status in (200, 206):
                    return data
        except Exception as e:
            err = e
            time.sleep(0.5 + 1.5 * attempt)
    raise RuntimeError(f"Range GET failed for {gcs_object} [{start}-{end_inclusive}]: {err}")


def fetch_header(gcs_object: str, size_bytes: int) -> dict:
    # 131072 bytes safely covers STREAMINFO + SEEKTABLE + HARP + PADDING (70.8 KB typical)
    end_b = min(size_bytes - 1, 131071)
    buf = http_range_get(gcs_object, 0, end_b)
    return parse_flac_harp_header(buf)


def decode_flac_slice(streaminfo: bytes, frame_bytes: bytes, flac_bin: str | None = None) -> np.ndarray:
    flac_exe = flac_bin or shutil.which("flac") or "flac"
    si = bytearray(streaminfo)
    si[13] = si[13] & 0xF0
    si[14:18] = b"\x00\x00\x00\x00"
    si[18:34] = b"\x00" * 16
    mini = b"fLaC\x80" + len(si).to_bytes(3, "big") + bytes(si) + frame_bytes
    proc = subprocess.run(
        [flac_exe, "-d", "-c", "-s", "--force-raw-format", "--endian=little", "--sign=signed", "-"],
        input=mini,
        capture_output=True,
    )
    return np.frombuffer(proc.stdout, dtype=np.int16).astype(np.float32) / 32768.0


def fetch_sample_window(gcs_object: str, size_bytes: int, hdr: dict, samp_a: int, samp_b: int) -> tuple[np.ndarray, int]:
    """Fetch exact samples [samp_a, samp_b) from a remote .x.flac using SEEKTABLE."""
    sps = hdr["seekpoints"]
    audio_off = hdr["audio_offset"]
    if not sps:
        raise ValueError(f"No SEEKTABLE in {gcs_object}")
    # Largest seekpoint <= samp_a
    sp_start = sps[0]
    for sp in sps:
        if sp[0] <= samp_a:
            sp_start = sp
        else:
            break
    # Smallest seekpoint >= samp_b (else EOF)
    byte_a = audio_off + sp_start[1]
    byte_b = size_bytes - 1
    for sp in sps:
        if sp[0] >= samp_b:
            byte_b = audio_off + sp[1] - 1
            break
    raw_frames = http_range_get(gcs_object, byte_a, byte_b)
    x = decode_flac_slice(hdr["streaminfo"], raw_frames)
    trim_lo = max(0, samp_a - sp_start[0])
    trim_hi = min(len(x), samp_b - sp_start[0])
    return x[trim_lo:trim_hi], samp_a


def decode_local_sample_window(local_path: pathlib.Path, hdr: dict, samp_a: int, samp_b: int) -> tuple[np.ndarray, int]:
    """Read exact samples [samp_a, samp_b) from a locally downloaded .x.flac using SEEKTABLE."""
    sps = hdr["seekpoints"]
    audio_off = hdr["audio_offset"]
    size_bytes = local_path.stat().st_size
    sp_start = sps[0]
    for sp in sps:
        if sp[0] <= samp_a:
            sp_start = sp
        else:
            break
    byte_a = audio_off + sp_start[1]
    byte_b = size_bytes
    for sp in sps:
        if sp[0] >= samp_b:
            byte_b = audio_off + sp[1]
            break
    with open(local_path, "rb") as f:
        f.seek(byte_a)
        raw_frames = f.read(byte_b - byte_a)
    x = decode_flac_slice(hdr["streaminfo"], raw_frames)
    trim_lo = max(0, samp_a - sp_start[0])
    trim_hi = min(len(x), samp_b - sp_start[0])
    return x[trim_lo:trim_hi], samp_a


# ---- Signal processing: T-4386 / mended.py click, coda, and echo-line detection ----

def detect_clicks_t4386(x: np.ndarray, fs: int = 200000, sector_bounds_s: list[tuple[float, float]] | None = None) -> dict:
    """Exact vectorized port of T-4386 whale.py + mended.py (float64 energy sum + HARP boundary mask)."""
    f4 = fs / float(Q)
    fb = f4 / float(BIN)
    thin = signal.firwin(56, 20500.0, fs=fs, window=("kaiser", 6.0)).astype(np.float64)
    high = signal.butter(4, 2500.0, btype="high", fs=f4, output="sos")

    x64 = x.astype(np.float64, copy=False)
    xp = np.concatenate([np.zeros(28, np.float64), x64, np.zeros(28, np.float64)])
    y_full = signal.oaconvolve(xp, thin, mode="valid")
    y = y_full[::Q].copy()
    y = signal.sosfilt(high, y)

    w = 10
    y2 = y * y
    cs = np.empty(len(y2) + 1, dtype=np.float64)
    cs[0] = 0.0
    np.cumsum(y2, out=cs[1:])
    idx = np.arange(len(y2))
    i_idx = idx + (w // 2)
    hi_end = np.minimum(len(y2), i_idx + 1)
    lo_start = np.maximum(0, i_idx - w + 1)
    e = np.maximum((cs[hi_end] - cs[lo_start]) / float(w), 1e-20).astype(np.float32)

    n_bin = min((len(x) // (Q * BIN)) * BIN, (len(e) // BIN) * BIN)
    b = e[:n_bin].reshape(-1, BIN).max(axis=1)

    hop = 1028
    m = len(b) // hop + 1
    md = np.array(
        [float(np.median(b[max(0, k * hop - 4 * hop) : k * hop + 4 * hop : 7])) for k in range(m)],
        dtype=np.float64,
    )
    noise = np.interp(np.arange(len(b)), np.arange(m) * hop, md).astype(np.float32)
    noise = np.maximum(noise, np.float32(1e-20))

    near = int(0.004 * f4)
    ratio = float(10.0 ** (CLICK_DB / 10.0))
    noise_sample = np.repeat(noise, BIN)
    if len(noise_sample) < len(e):
        noise_sample = np.concatenate([noise_sample, np.full(len(e) - len(noise_sample), noise[-1], np.float32)])
    else:
        noise_sample = noise_sample[: len(e)]

    cand = np.flatnonzero(e >= ratio * noise_sample)
    cand = cand[(cand >= near) & (cand < len(e) - near)]
    p_list, r_list = [], []
    last_p = -near - 1
    for idx_c in cand:
        if idx_c < last_p + near:
            continue
        seg = e[idx_c - near : idx_c + near + 1]
        val = e[idx_c]
        if np.max(seg) <= val and not np.any(seg[:near] == val):
            p_list.append(int(idx_c))
            r_list.append(float(val / noise[min(idx_c // BIN, len(noise) - 1)]))
            last_p = int(idx_c)

    p = np.array(p_list, dtype=np.int64)
    r = np.array(r_list, dtype=np.float32)
    pre = int(round(PRE_MS * 1e-3 * f4))
    long_w = int(round(LONG_MS * 1e-3 * f4))
    keep = (p > pre) & (p < len(y) - (long_w - pre))
    p, r = p[keep], r[keep]

    L = np.clip(np.round(40.0 * np.log10(np.maximum(b / noise, 1.0))), 0, 255).astype(np.uint8)
    t_sec = p / f4

    # Deterministic HARP raw-sector disk-write artifact mask
    if sector_bounds_s:
        mask_ok = np.ones(len(t_sec), dtype=bool)
        for sa, sb in sector_bounds_s:
            # Drop clicks in [sa, sa + HARP_MASK_START_S] or [sb - HARP_MASK_END_S, sb]
            mask_ok &= ~((t_sec >= sa - 0.05) & (t_sec <= sa + HARP_MASK_START_S))
            mask_ok &= ~((t_sec >= sb - HARP_MASK_END_S) & (t_sec <= sb + 0.05))
            # Zero L in [sa, sa + HARP_ZERO_L_START_S] so disk-write impulse does not enter echo stack
            la = max(0, int(round(sa * fb)))
            lb = min(len(L), int(round((sa + HARP_ZERO_L_START_S) * fb)))
            if la < lb:
                L[la:lb] = 0
        p = p[mask_ok]
        r = r[mask_ok]
        t_sec = t_sec[mask_ok]

    if len(p):
        w_mat = y[p[:, None] + np.arange(-pre, long_w - pre)].astype(np.float32)
        mx = np.maximum(np.abs(w_mat).max(axis=1, keepdims=True), 1e-20)
        w_i8 = np.round(127.0 * w_mat / mx).astype(np.int8)
        q_idx = np.clip(p * Q - 128, 0, max(0, len(x) - 512))
        freqs = np.fft.rfftfreq(512, 1.0 / fs)
        win512 = np.hanning(512).astype(np.float32)
        seg512 = x[q_idx[:, None] + np.arange(512)].astype(np.float32) * win512
        spec = np.abs(np.fft.rfft(seg512, axis=1)) ** 2
        k_bands = np.stack(
            [
                10.0 * np.log10(np.maximum(spec[:, (freqs >= a) & (freqs < c)].sum(axis=1), 1e-20))
                for a, c in zip(BANDS, BANDS[1:])
            ],
            axis=1,
        ).astype(np.float32)
    else:
        w_i8 = np.zeros((0, long_w), dtype=np.int8)
        k_bands = np.zeros((0, 6), dtype=np.float32)

    return {
        "L": L,
        "t": t_sec,
        "s": (10.0 * np.log10(np.maximum(r, 1.0))).astype(np.float32),
        "w": w_i8,
        "k": k_bands,
        "f4": f4,
        "fb": fb,
        "pre": pre,
    }


def _pulses(w: np.ndarray, pre: int) -> np.ndarray:
    n = len(w)
    P = np.zeros((n, 2), dtype=np.int64)
    hi = min(w.shape[1] - 10, pre + 352)
    for i in range(n):
        wi = np.abs(w[i])
        for q in range(2):
            v = 0.0
            b = 0
            for k in range(10, hi):
                if abs(k - pre) < 30 or (q == 1 and abs(k - pre - P[i, 0]) < 30):
                    continue
                if wi[k] > v:
                    v = wi[k]
                    b = k - pre
            if v >= 0.55 * 127.0:
                P[i, q] = b
            else:
                break
    return P


def _corr_at(wi: np.ndarray, wj: np.ndarray, d: int, hi: int) -> float:
    a = max(10, 10 - d)
    b = min(hi, hi - d)
    if b <= a:
        return -1.0
    u = wi[a:b]
    v = wj[a + d : b + d]
    denom = math.sqrt(float(np.dot(u, u) * np.dot(v, v)) + 1e-9)
    return float(np.dot(u, v) / denom)


def like_clicks(w: np.ndarray, P: np.ndarray, i: int, j: int, hi: int) -> tuple[float, int]:
    wi, wj = w[i], w[j]
    best_c = -1.0
    best_d = 0
    for d in range(-6, 7):
        c = _corr_at(wi, wj, d, hi)
        if c > best_c:
            best_c, best_d = c, d
    if best_c < 0.72:
        for x in (int(P[j, 0]), int(P[j, 1]), -int(P[i, 0]), -int(P[i, 1])):
            if x == 0:
                continue
            for y in range(x - 3, x + 4):
                c = _corr_at(wi, wj, y, hi)
                if c > best_c + 0.08:
                    best_c, best_d = c, y
    return best_c, best_d


def is_even(g: np.ndarray) -> bool:
    q = np.log(g / np.median(g))
    return bool(np.all((np.abs(q) < EVEN) | (np.abs(q - math.log(2.0)) < EVEN) | (np.abs(q - math.log(3.0)) < EVEN)))


def coda_kind(r: dict) -> str:
    g = r["g"]
    f = float(g[:4].sum())
    if not (4 <= len(g) <= 8) or r["s"] < 24.0 or r["colour"] > COLOUR or g.min() < 30.0 or g.max() > 500.0 or r["jump"] >= 0.75:
        return ""
    return "fast" if f < FAST else ("slower" if f < SLOWEST and not (float(np.median(g)) >= 150.0 and is_even(g)) else "")


def passes_train_isolation(z: dict, r: dict) -> bool:
    """Deterministic frozen rule replacing T-4386's post-hoc eye strike-out:
    reject a candidate coda if >= 3 sperm-colour clicks within +/-9 dB continue at the same
    spacing (+/-25% of med_ici or 2*med_ici) inside [T[0]-3.0, T[0]-0.6] or [T[-1]+0.6, T[-1]+3.0].
    """
    t = z["t"]
    s = z["s"].astype(np.float64)
    kb = z["k"]
    col = np.maximum(kb[:, 4], kb[:, 5]) - np.maximum(kb[:, 1], kb[:, 2]) if len(t) else np.zeros(0)
    T = r["T"]
    m_db = r["s"]
    med_s = float(np.median(r["g"])) / 1000.0
    for lo_t, hi_t in ((T[0] - ISO_WIN_S, T[0] - ALONE), (T[-1] + ALONE, T[-1] + ISO_WIN_S)):
        idx = np.flatnonzero((t >= lo_t) & (t <= hi_t) & (np.abs(s - m_db) <= STEP_DB) & (col <= COLOUR))
        if len(idx) >= ISO_MIN_CLICKS:
            dt = np.diff(t[idx])
            match = (np.abs(dt - med_s) <= ISO_TOL * med_s) | (np.abs(dt - 2.0 * med_s) <= ISO_TOL * 2.0 * med_s)
            if int(np.sum(match)) >= ISO_MIN_CLICKS - 1:
                return False
    return True


def coda_hint(r: dict) -> bool:
    """Exact T-4386 whale.py hint() rule: triggers full 300 s ON-block expansion during Stage-A."""
    g = r["g"]
    m = float(np.median(g))
    return bool(
        r["s"] >= 21.0
        and r["colour"] <= COLOUR
        and g.min() >= 30.0
        and r["jump"] < 0.75
        and m < 200.0
        and float(g[:4].sum()) <= (SLOWEST if len(g) > 3 else 640.0)
        and not (m >= 140.0 and is_even(g))
    )


def detect_groups_raw(z: dict, least: int = 4, most: int = 20) -> list[dict]:
    """Exact T-4386 whale.py groups() returning all click chains (before hint/kind filter)."""
    t = z["t"]
    s = z["s"].astype(np.float64)
    w = z["w"].astype(np.float32)
    f4 = z["f4"]
    pre = z["pre"]
    hi = min(w.shape[1] - 10, pre + 352)
    n = len(t)
    if n < least:
        return []
    P = _pulses(w, pre)
    nxt = np.full(n, -1, dtype=np.int64)
    cn = np.zeros(n, dtype=np.float64)
    dn = np.zeros(n, dtype=np.int64)
    for i in range(n):
        j = i + 1
        while j < n and t[j] - t[i] <= REACH:
            dt = t[j] - t[i]
            if dt > 0.012 and abs(s[j] - s[i]) <= STEP_DB:
                c, d = like_clicks(w, P, i, j, hi)
                if c >= LIKE and (nxt[i] < 0 or (t[j] - t[nxt[i]] < 0.04 and c > cn[i] + 0.1)):
                    nxt[i] = j
                    cn[i] = c
                    dn[i] = d
            j += 1
    prv = np.full(n, -1, dtype=np.int64)
    for i in range(n):
        j = int(nxt[i])
        if j >= 0 and (prv[j] < 0 or cn[prv[j]] < cn[i]):
            prv[j] = i

    out = []
    for i in range(n):
        if prv[i] >= 0 or nxt[i] < 0:
            continue
        chain = [i]
        shifts = [0]
        while nxt[chain[-1]] >= 0 and prv[nxt[chain[-1]]] == chain[-1]:
            shifts.append(shifts[-1] + int(dn[chain[-1]]))
            chain.append(int(nxt[chain[-1]]))
        if not (least <= len(chain) <= most):
            continue
        c_arr = np.array(chain, dtype=np.int64)
        T = t[c_arr] + np.array(shifts, dtype=np.float64) / f4
        g = 1e3 * np.diff(T)
        if np.any(g <= 0) or not (40.0 <= float(np.median(g)) <= 300.0):
            continue
        m_db = float(np.median(s[c_arr]))
        a_i = int(np.searchsorted(t, T[0] - ALONE))
        b_i = int(np.searchsorted(t, T[-1] + ALONE))
        other = [j for j in range(a_i, b_i) if (j < c_arr[0] or j > c_arr[-1]) and abs(s[j] - m_db) <= STEP_DB]
        if any(max(like_clicks(w, P, int(q), j, hi)[0] for q in (c_arr[0], c_arr[len(c_arr) // 2], c_arr[-1])) >= LIKE for j in other):
            continue
        kb = z["k"][c_arr]
        jump = np.sort(np.abs(np.diff(np.log(g))))[:-1]
        out.append({
            "i": c_arr,
            "T": T,
            "g": g,
            "s": m_db,
            "colour": float(np.median(np.maximum(kb[:, 4], kb[:, 5]) - np.maximum(kb[:, 1], kb[:, 2]))),
            "jump": float(jump.max()) if len(jump) else 9.0,
        })
    return out


def detect_codas_t4386(z: dict, least: int = 4, most: int = 20) -> list[dict]:
    """Exact T-4386 groups() + kind() + deterministic continuing-train isolation flag."""
    t = z["t"]
    s = z["s"].astype(np.float64)
    out = []
    for cand in detect_groups_raw(z, least=least, most=most):
        k_str = coda_kind(cand)
        if not k_str:
            continue
        T = cand["T"]
        m_db = cand["s"]
        cand["kind"] = k_str
        cand["isolated"] = passes_train_isolation(z, cand)
        cand["near_pre"] = int(np.sum((t >= T[0] - 3.0) & (t < T[0] - 0.02) & (s >= m_db - 10.0)))
        cand["near_post"] = int(np.sum((t > T[-1] + 0.02) & (t <= T[-1] + 3.0) & (s >= m_db - 10.0)))
        out.append(cand)
    return out


def echo_table_t4386(L: np.ndarray, t: np.ndarray, s: np.ndarray, fb: float, dur_s: float, sign: int = 1) -> tuple[np.ndarray, np.ndarray, float]:
    """Exact vectorized port of T-4386 leaving.py rows() + table() (per-300s RMS normalization) + columns()."""
    width_s = STEPS / fb
    bin_ms = width_s * 1e3
    nd = int(FAR_MS / bin_ms) + 3
    nt = int(round(dur_s / COLUMN_S))
    A = np.zeros((nt, nd), dtype=np.float64)
    N = np.zeros((nt, nd), dtype=np.float64)
    in_blk = np.flatnonzero((t >= 0.0) & (t < dur_s))
    if len(in_blk) < 8:
        return A, N, bin_ms

    Lc = np.minimum(L.astype(np.float64), CAP)
    cs = np.empty(len(Lc) + 1, dtype=np.float64)
    cs[0] = 0.0
    np.cumsum(Lc, out=cs[1:])
    L_mean = (cs[STEPS:] - cs[:-STEPS]) / float(STEPS)
    max_a = len(L_mean)

    n_ext = nd + 30
    j_arr = np.arange(n_ext, dtype=np.int64)
    lo = 0
    n_t = len(t)
    max_d = (nd + 40) * width_s
    R = np.full((len(in_blk), nd), np.nan, dtype=np.float64)
    t_sub = t[in_blk]

    for row_i, q in enumerate(in_blk):
        tq = float(t[q])
        a_idx = np.rint(tq * fb + sign * j_arr * STEPS - STEPS / 2.0).astype(np.int64)
        valid = (a_idx >= 0) & (a_idx < max_a)
        raw = np.full(n_ext, np.nan, dtype=np.float64)
        raw[valid] = L_mean[a_idx[valid]]

        while lo < n_t and t[lo] < tq - 1.0:
            lo += 1
        m = lo
        sq_thr = float(s[q]) - NEAR_ECHO_DB
        while m < n_t and t[m] < tq + 1.0:
            if s[m] >= sq_thr:
                d = (float(t[m]) - tq) * sign
                if 0.0035 <= abs(d) <= max_d:
                    kk = int(round(d / width_s))
                    u, v = (kk - 2, kk + 8) if sign > 0 else (kk - 8, kk + 2)
                    u = max(0, u)
                    v = min(n_ext, v)
                    if u < v:
                        raw[u:v] = np.nan
            m += 1

        fin = np.isfinite(raw)
        vals = np.where(fin, raw, 0.0)
        cv = np.empty(n_ext + 1, dtype=np.float64)
        cc = np.empty(n_ext + 1, dtype=np.int64)
        cv[0] = 0.0
        cc[0] = 0
        np.cumsum(vals, out=cv[1:])
        np.cumsum(fin, out=cc[1:])

        js = np.arange(2, nd)
        l1 = np.maximum(2, js - 14)
        r1 = np.maximum(2, js - 3)
        l2 = js + 6
        r2 = np.minimum(n_ext, js + 20)
        bg_sum = (cv[r1] - cv[l1]) + (cv[r2] - cv[l2])
        bg_cnt = (cc[r1] - cc[l1]) + (cc[r2] - cc[l2])
        ok = fin[2:nd] & (bg_cnt >= 8)
        if np.any(ok):
            R[row_i, js[ok]] = raw[2:nd][ok] - bg_sum[ok] / bg_cnt[ok]

    # Exact leaving.py table() normalization: divide R by RMS over bins 22..nd-1
    tail_sq = R[:, 22:] ** 2
    if not np.any(np.isfinite(tail_sq)):
        return A, N, bin_ms
    rms = float(np.sqrt(np.nanmean(tail_sq)))
    if not (math.isfinite(rms) and rms > 1e-12):
        return A, N, bin_ms
    Rn = R / rms

    # Accumulate into 5-second columns
    k_cols = np.floor(t_sub / COLUMN_S).astype(np.int64)
    for row_i in range(len(in_blk)):
        kc = int(k_cols[row_i])
        if 0 <= kc < nt:
            rv = Rn[row_i]
            fin = np.isfinite(rv)
            A[kc, fin] += rv[fin]
            N[kc, fin] += 1.0

    return A, N, bin_ms


def pieces_t4386(A: np.ndarray, N: np.ndarray, bin_ms: float) -> np.ndarray:
    """Exact vectorized port of T-4386 after.py best() + turn.py pieces()."""
    nt, nd = A.shape
    K = nt - PIECE_COLS + 1
    if K <= 0:
        return np.zeros((0, 4), dtype=np.float64)

    C = np.full((nt, nd), np.nan, dtype=np.float64)
    m3 = N[:, LOW_BIN - 1 : nd - 2] + N[:, LOW_BIN : nd - 1] + N[:, LOW_BIN + 1 : nd]
    a3 = A[:, LOW_BIN - 1 : nd - 2] + A[:, LOW_BIN : nd - 1] + A[:, LOW_BIN + 1 : nd]
    ok3 = m3 >= 3.0
    sub_c = np.full(m3.shape, np.nan, dtype=np.float64)
    sub_c[ok3] = np.clip(a3[ok3] / np.sqrt(m3[ok3]), -MOST_COL, MOST_COL)
    C[:, LOW_BIN : nd - 1] = sub_c

    B = np.full((K, nd), -9.0, dtype=np.float64)
    W = np.zeros((K, nd), dtype=np.float64)
    d_base = np.arange(2 * LOW_BIN, nd - 1, dtype=np.int64)
    i_offs = np.arange(PIECE_COLS, dtype=np.float64) - (PIECE_COLS - 1) / 2.0

    for v in WAYS:
        p_sum = np.zeros((K, len(d_base)), dtype=np.float64)
        m_cnt = np.zeros((K, len(d_base)), dtype=np.int64)
        for i in range(PIECE_COLS):
            dx = int(math.floor(v * i_offs[i] * COLUMN_S / bin_ms + 0.5))
            x = d_base + dx
            inb = (x >= LOW_BIN) & (x < nd - 1)
            x_safe = np.clip(x, 0, nd - 1)
            vals = C[i : i + K, x_safe]
            ok = inb[None, :] & np.isfinite(vals)
            p_sum += np.where(ok, vals, 0.0)
            m_cnt += ok
        valid = m_cnt >= 8
        sc = np.where(valid, p_sum / np.sqrt(np.maximum(m_cnt, 1)), -9.0)
        better = sc > B[:, d_base]
        B[:, d_base] = np.where(better, sc, B[:, d_base])
        W[:, d_base] = np.where(better, v, W[:, d_base])

    k_idx, d_idx = np.nonzero(B >= LEAST_SCORE)
    if len(k_idx) == 0:
        return np.zeros((0, 4), dtype=np.float64)
    order = np.argsort(-B[k_idx, d_idx], kind="stable")
    used = np.zeros(B.shape, dtype=bool)
    out = []
    for idx in order:
        x, y = int(k_idx[idx]), int(d_idx[idx])
        if not used[x, y]:
            out.append((x * COLUMN_S + 30.0, y * bin_ms, float(W[x, y]), float(B[x, y])))
            used[max(0, x - 5) : x + 6, max(0, y - NEXT_BINS) : y + NEXT_BINS + 1] = True
    out.sort()
    return np.array(out, dtype=np.float64).reshape(-1, 4)


def analyze_block_audio(x: np.ndarray, fs: int, sector_bounds_s: list[tuple[float, float]]) -> dict:
    """Analyze one 300 s ON block: returns whole flag, click count, forward pieces, and time-reversed pieces."""
    dur_s = len(x) / float(fs)
    if dur_s < BLOCK_S - 5.0:
        return {"whole": 0, "n_clicks": 0, "pieces": np.zeros((0, 4)), "turned": np.zeros((0, 4))}
    z = detect_clicks_t4386(x, fs, sector_bounds_s=sector_bounds_s)
    # Check 5-second column data holes (ignoring 0.25 s masked HARP sector starts)
    nt = int(BLOCK_S // COLUMN_S)
    L_use = z["L"][: int(nt * COLUMN_S * z["fb"])]
    cols = np.array_split(L_use, nt) if len(L_use) else []
    n_holes = sum(1 for c in cols if len(c) == 0 or float(np.mean(c == 0)) > 0.95)
    # Also check raw waveform dropout (> 95% exact zero samples in any 5 s column)
    x_cols = np.array_split(x[: int(nt * COLUMN_S * fs)], nt)
    n_raw_holes = sum(1 for c in x_cols if len(c) == 0 or float(np.mean(c == 0.0)) > 0.95)
    whole = int((n_holes <= 3) and (n_raw_holes == 0))  # <= 5% of 60 columns

    Af, Nf, bm = echo_table_t4386(z["L"], z["t"], z["s"], z["fb"], BLOCK_S, sign=1)
    Pf = pieces_t4386(Af, Nf, bm)
    Ab, Nb, _ = echo_table_t4386(z["L"], z["t"], z["s"], z["fb"], BLOCK_S, sign=-1)
    Pb = pieces_t4386(Ab, Nb, bm)
    return {"whole": whole, "n_clicks": int(len(z["t"])), "pieces": Pf, "turned": Pb}


# ---- Synthetic self-test (zero external data) ----

def run_selftest() -> None:
    rng = np.random.default_rng(2026)
    fs = 200000
    dur = BLOCK_S
    n_p = int(0.012 * fs)
    tp = np.arange(n_p) / float(fs)

    # Distinct waveforms: diving hunter (8 kHz, 3.6 ms IPI) vs coda caller (6.5 kHz, 2.9 ms IPI) vs dolphin (35 kHz)
    def make_click(f_hz, ipi_ms, decay_s=0.0005):
        p0 = np.sin(2 * np.pi * f_hz * tp) * np.exp(-tp / decay_s)
        p1 = np.zeros_like(p0)
        if ipi_ms > 0:
            sh = int(ipi_ms * 1e-3 * fs)
            p1[sh:] = 0.55 * p0[:-sh]
        w = p0 + p1
        return (w / np.max(np.abs(w))).astype(np.float32)

    hunter_w = make_click(8000.0, 3.6)
    coda_w = make_click(6500.0, 2.9)
    dolphin_w = make_click(35000.0, 0.0, 0.00025)
    harp_w = make_click(12000.0, 0.0, 0.0002)

    def synth_block(whales, codas=(), dolphins=(), harp_bursts=True, z_h=932.0, h_bot=20.0):
        x = rng.normal(0.0, 0.005, int(dur * fs)).astype(np.float32)
        for (x_m, z0_m, vz, ici_mean, amp, wf) in whales:
            t_c = rng.uniform(0.6, 1.2)
            while t_c < dur - 1.2:
                z = max(25.0, min(z_h - 30.0, z0_m + vz * t_c))
                i0 = int(t_c * fs)
                if i0 + n_p < len(x):
                    x[i0 : i0 + n_p] += amp * wf
                d_bot = 2.0 * h_bot * (z_h - z) / (math.hypot(x_m, z_h - z) * 1500.0)
                ib = int((t_c + d_bot) * fs)
                if ib + n_p < len(x):
                    x[ib : ib + n_p] += 0.35 * amp * wf
                d_surf = (math.hypot(x_m, z_h + z) - math.hypot(x_m, z_h - z)) / 1500.0
                ie = int((t_c + d_surf) * fs)
                if ie + n_p < len(x):
                    x[ie : ie + n_p] += 0.22 * amp * wf
                # Natural sperm-whale ICI jitter (0.50..0.85 s)
                t_c += ici_mean * rng.uniform(0.75, 1.25)
        for (t_start, gaps_ms, amp) in codas:
            tc = t_start
            for g in [0.0] + list(gaps_ms):
                tc += g / 1000.0
                i0 = int(tc * fs)
                x[i0 : i0 + n_p] += amp * coda_w
        for (t_start, gaps_ms, amp) in dolphins:
            tc = t_start
            for g in [0.0] + list(gaps_ms):
                tc += g / 1000.0
                i0 = int(tc * fs)
                x[i0 : i0 + n_p] += amp * dolphin_w
        if harp_bursts:
            # Plant synthetic HARP 75 s disk-write bursts at 0.0, 75.0, 150.0, 225.0 s!
            for sb in (0.0, 75.0, 150.0, 225.0):
                for off in (0.005, 0.045, 0.085, 0.125, 0.165, 0.205):
                    i0 = int((sb + off) * fs)
                    if i0 + n_p < len(x):
                        x[i0 : i0 + n_p] += 1.0 * harp_w
        return x

    sec_bounds = [(0.0, 75.0), (75.0, 150.0), (150.0, 225.0), (225.0, 300.0)]

    # Case 1a: Fast sperm coda + dolphin burst + HARP 75s bursts + sinking whale (realistic -16 dB surface echo, vz=+1.2 m/s, x=1200 m)
    x1 = synth_block(
        whales=[(1200.0, 100.0, +1.2, 0.65, 0.8, hunter_w)],
        codas=[(42.0, [90, 95, 100, 140], 1.2)],
        dolphins=[(118.0, [80, 85, 90, 130], 1.2)],
        harp_bursts=True,
    )
    # Scale surface echo cleanly in Case 1b (no seabed bounce) and verify Case 1a with realistic -16 dB echo
    x1_real = rng.normal(0.0, 0.005, int(dur * fs)).astype(np.float32)
    t_c = 1.0
    while t_c < dur - 1.2:
        z_m = 100.0 + 1.2 * t_c
        i0 = int(t_c * fs)
        x1_real[i0 : i0 + n_p] += 0.8 * hunter_w
        d_bot = 2.0 * 20.0 * (932.0 - z_m) / (math.hypot(1200.0, 932.0 - z_m) * 1500.0)
        ib = int((t_c + d_bot) * fs)
        if ib + n_p < len(x1_real):
            x1_real[ib : ib + n_p] += 0.35 * 0.8 * hunter_w
        d_surf = (math.hypot(1200.0, 932.0 + z_m) - math.hypot(1200.0, 932.0 - z_m)) / 1500.0
        ie = int((t_c + d_surf) * fs)
        if ie + n_p < len(x1_real):
            x1_real[ie : ie + n_p] += 0.12 * 0.8 * hunter_w
        t_c += 0.65 * rng.uniform(0.75, 1.25)
    for tc_off in [0.0, 0.090, 0.185, 0.285, 0.425]:
        i0 = int((42.0 + tc_off) * fs)
        x1_real[i0 : i0 + n_p] += 1.2 * coda_w
    for tc_off in [0.0, 0.080, 0.165, 0.255, 0.385]:
        i0 = int((118.0 + tc_off) * fs)
        x1_real[i0 : i0 + n_p] += 1.2 * dolphin_w
    for sb in (0.0, 75.0, 150.0, 225.0):
        for off in (0.005, 0.045, 0.085, 0.125, 0.165, 0.205):
            i0 = int((sb + off) * fs)
            if i0 + n_p < len(x1_real):
                x1_real[i0 : i0 + n_p] += 1.0 * harp_w
    z1 = detect_clicks_t4386(x1_real, fs, sector_bounds_s=sec_bounds)
    c1 = detect_codas_t4386(z1)
    assert len(c1) == 1 and c1[0]["kind"] == "fast" and abs(c1[0]["T"][0] - 42.0) < 0.05 and c1[0]["isolated"], f"Case 1 codas failed: {c1}"
    res1 = analyze_block_audio(x1_real, fs, sec_bounds)
    Pf1, Pb1 = res1["pieces"], res1["turned"]
    net_f1 = ((Pf1[:, 2] >= SLOPE - 1e-6).sum() - (Pf1[:, 2] <= -SLOPE + 1e-6).sum()) / (len(Pf1) + 3) if len(Pf1) else 0.0
    mir1 = np.array([bool((np.abs(Pf1[k, 1] + Pf1[k, 2] * (b[0] - Pf1[k, 0]) - b[1]) <= OFF_MS + 1.0).any()) for b in Pb1 for k in [np.abs(Pf1[:, 0] - b[0]) <= 60.0]], bool) if len(Pb1) and len(Pf1) else np.zeros(len(Pb1), bool)
    Pb1_clean = Pb1[~mir1]
    net_b1 = ((Pb1_clean[:, 2] >= SLOPE - 1e-6).sum() - (Pb1_clean[:, 2] <= -SLOPE + 1e-6).sum()) / (len(Pb1_clean) + 3) if len(Pb1_clean) else 0.0
    print(f"[PASS] Case 1 (sinking + fast coda + dolphin + HARP 75s): codas=1 fast @ {c1[0]['T'][0]:.2f}s | net_fwd={net_f1:+.3f} (n={len(Pf1)}), net_rev={net_b1:+.3f} (n={len(Pb1_clean)})")
    assert net_f1 > 0.60 and abs(net_b1) < 0.25

    # Case 2: Rising whale (vz=-1.2 m/s) + continuing regular train (180 ms spacing -> MUST be rejected!)
    x2 = synth_block(
        whales=[(1200.0, 460.0, -1.2, 0.65, 0.8, hunter_w)],
        codas=[(50.0, [180, 180, 180, 180, 180], 1.1)],  # even >= 150 ms -> rejected by coda_kind!
        harp_bursts=True,
    )
    z2 = detect_clicks_t4386(x2, fs, sector_bounds_s=sec_bounds)
    c2 = detect_codas_t4386(z2)
    assert len(c2) == 0, f"Case 2 even train should be rejected, got {c2}"
    res2 = analyze_block_audio(x2, fs, sec_bounds)
    Pf2 = res2["pieces"]
    net_f2 = ((Pf2[:, 2] >= SLOPE - 1e-6).sum() - (Pf2[:, 2] <= -SLOPE + 1e-6).sum()) / (len(Pf2) + 3) if len(Pf2) else 0.0
    print(f"[PASS] Case 2 (rising + even regular train): codas=0 (rejected) | net_fwd={net_f2:+.3f} (n={len(Pf2)})")
    assert net_f2 < -0.60

    # Case 3: Pure horizontal approach (x=1800 -> 1350 m at 1.5 m/s, constant depth z=350 m -> steep MUST reject!)
    x3 = rng.normal(0.0, 0.005, int(dur * fs)).astype(np.float32)
    t_c = 1.0
    while t_c < dur - 1.2:
        x_now = 1800.0 - 1.5 * t_c
        z_now = 350.0
        i0 = int(t_c * fs)
        x3[i0 : i0 + n_p] += 0.8 * hunter_w
        d_surf = (math.hypot(x_now, 932.0 + z_now) - math.hypot(x_now, 932.0 - z_now)) / 1500.0
        ie = int((t_c + d_surf) * fs)
        x3[ie : ie + n_p] += 0.16 * hunter_w
        t_c += 0.65 * rng.uniform(0.75, 1.25)
    res3 = analyze_block_audio(x3, fs, sec_bounds)
    Pf3 = res3["pieces"]
    net3 = ((Pf3[:, 2] >= SLOPE - 1e-6).sum() - (Pf3[:, 2] <= -SLOPE + 1e-6).sum()) / (len(Pf3) + 3) if len(Pf3) else 0.0
    least_st = np.maximum(SLOPE, NEARER * Pf3[:, 1]) - 1e-6 if len(Pf3) else np.zeros(0)
    st3 = ((Pf3[:, 2] >= least_st).sum() - (Pf3[:, 2] <= -least_st).sum()) / (len(Pf3) + 3) if len(Pf3) else 0.0
    print(f"[PASS] Case 3 (level horizontal approach 1.5 m/s at 1.8->1.35 km): n={len(Pf3)}, net={net3:+.3f}, steep={st3:+.3f} (expect <= +0.15)")
    assert st3 <= 0.15

    # Case 4: Seabed bounce ONLY (no surface echo, h_bot=20 m -> 26.7 ms < 38.4 ms floor -> 0 pieces!)
    x4 = rng.normal(0.0, 0.005, int(dur * fs)).astype(np.float32)
    t_c = 1.0
    while t_c < dur - 1.2:
        i0 = int(t_c * fs)
        x4[i0 : i0 + n_p] += 0.8 * hunter_w
        ib = int((t_c + 0.022) * fs)
        x4[ib : ib + n_p] += 0.45 * hunter_w
        t_c += 0.65 * rng.uniform(0.75, 1.25)
    res4 = analyze_block_audio(x4, fs, sec_bounds)
    print(f"[PASS] Case 4 (20 m seabed bounce only, no surface echo): pieces={len(res4['pieces'])} (expect <= 1)")
    assert len(res4["pieces"]) <= 1
    print("ALL 4 SYNTHETIC PIPELINE SELF-TESTS PASSED!")


# ---- Stage-A blind coda hunt (ZERO echo-line slopes computed!) ----

def _sector_bounds_for_window(raws: list[tuple[int, int, float, int]], samp_a: int, samp_b: int, sr: int) -> list[tuple[float, float]]:
    bounds = []
    for rs0, rs1, _ts, _rsr in raws:
        if rs1 <= samp_a or rs0 >= samp_b:
            continue
        bounds.append(((rs0 - samp_a) / float(sr), (rs1 - samp_a) / float(sr)))
    return bounds


def _sample_to_utc(raws: list[tuple[int, int, float, int]], samp: float) -> float:
    for rs0, rs1, ts, rsr in raws:
        if rs0 <= samp <= rs1:
            return ts + (samp - rs0) / float(rsr)
    if raws:
        rs0, _rs1, ts, rsr = raws[0]
        return ts + (samp - rs0) / float(rsr)
    return 0.0


def scan_file_stage_a(row: dict) -> dict:
    """Scan up to 4 evenly spaced 30 s windows of one .x.flac; expand full 300 s ON block on any coda hint."""
    obj = row["gcs_object"]
    sz = int(row["size_bytes"])
    duty = row["duty"]
    try:
        hdr = fetch_header(obj, sz)
        sr = hdr["sr"]
        raws = hdr["raws"]
        blocks = hdr["blocks"]
        if sr < 100000 or not blocks:
            return {"gcs_object": obj, "status": "bad_hdr", "codas": [], "n_slices": 0, "n_hints": 0, "n_expanded": 0}

        # Pick 4 deterministic 30 s probe windows (one per evenly spaced 300 s block)
        probe_slots = []  # (block_s0, block_s1, block_u0, probe_s0, probe_s1)
        if duty == "5on5off":
            full_blks = [b for b in blocks if (b[1] - b[0]) >= int(250 * sr)]
            if not full_blks:
                full_blks = blocks
            idxs = sorted(set(np.linspace(0, len(full_blks) - 1, min(4, len(full_blks))).round().astype(int).tolist()))
            for bi in idxs:
                bs0, bs1, bu0, _ = full_blks[bi]
                mid = (bs0 + bs1) // 2
                ps0 = max(bs0, mid - int(15 * sr))
                ps1 = min(bs1, ps0 + int(30 * sr))
                probe_slots.append((bs0, bs1, bu0, ps0, ps1))
        else:
            # Continuous file (~2250 s): 4 evenly spaced 300 s slots, probe 30 s at center of each
            b_all = blocks[0]
            dur_samp = b_all[1] - b_all[0]
            for frac in (0.125, 0.375, 0.625, 0.875):
                mid = b_all[0] + int(dur_samp * frac)
                bs0 = max(b_all[0], mid - int(150 * sr))
                bs1 = min(b_all[1], bs0 + int(300 * sr))
                bu0 = _sample_to_utc(raws, bs0)
                ps0 = max(bs0, mid - int(15 * sr))
                ps1 = min(bs1, ps0 + int(30 * sr))
                probe_slots.append((bs0, bs1, bu0, ps0, ps1))

        found_codas = []
        n_hints = 0
        n_expanded = 0
        for (bs0, bs1, bu0, ps0, ps1) in probe_slots:
            x_p, _ = fetch_sample_window(obj, sz, hdr, ps0, ps1)
            if len(x_p) < sr:
                continue
            sb_p = _sector_bounds_for_window(raws, ps0, ps1, sr)
            zp = detect_clicks_t4386(x_p, sr, sector_bounds_s=sb_p)
            grps_p = detect_groups_raw(zp)
            has_hint = any(coda_hint(g) or bool(coda_kind(g)) for g in grps_p)
            if not has_hint:
                continue
            n_hints += 1
            # Expand to full 300 s ON block (ZERO Stage-B post-coda blocks read!)
            x_b, _ = fetch_sample_window(obj, sz, hdr, bs0, bs1)
            if len(x_b) < int(60 * sr):
                continue
            n_expanded += 1
            sb_b = _sector_bounds_for_window(raws, bs0, bs1, sr)
            zb = detect_clicks_t4386(x_b, sr, sector_bounds_s=sb_b)
            for c in detect_codas_t4386(zb):
                t_rel = float(0.5 * (c["T"][0] + c["T"][-1]))
                t_utc = _sample_to_utc(raws, bs0 + t_rel * sr)
                # For 5on5off, block0 is physical ON-block start; for continuous, block0 = t_utc - 150 s
                b0_utc = bu0 if duty == "5on5off" else (t_utc - 150.0)
                u_call = (t_utc - b0_utc)
                found_codas.append({
                    "tier": row["tier"],
                    "ocean": row["ocean"],
                    "deployment": row["deployment"],
                    "duty": duty,
                    "stride_s": row.get("stride_s", str(int(STRIDE_S))),
                    "z_h_m": row["z_h_m"],
                    "gcs_object": obj,
                    "t_call_utc": round(t_utc, 3),
                    "t_block0_utc": round(b0_utc, 3),
                    "u_call_s": round(u_call, 2),
                    "date_utc": datetime.fromtimestamp(t_utc, tz=timezone.utc).strftime("%Y-%m-%d"),
                    "kind": c["kind"],
                    "isolated": int(c["isolated"]),
                    "clicks": len(c["T"]),
                    "snr_db": round(float(c["s"]), 2),
                    "colour_db": round(float(c["colour"]), 2),
                    "first4_ms": round(float(c["g"][:4].sum()), 1),
                    "med_ici_ms": round(float(np.median(c["g"])), 1),
                    "jump": round(float(c["jump"]), 3),
                    "near_pre": c["near_pre"],
                    "near_post": c["near_post"],
                    "gaps_ms": " ".join(f"{v:.1f}" for v in c["g"]),
                })
        return {"gcs_object": obj, "status": "ok", "codas": found_codas, "n_slices": len(probe_slots), "n_hints": n_hints, "n_expanded": n_expanded}
    except Exception as e:
        return {"gcs_object": obj, "status": f"err:{repr(e)[:120]}", "codas": [], "n_slices": 0, "n_hints": 0, "n_expanded": 0}


def run_stage_a(schedule_path: pathlib.Path, out_dir: pathlib.Path, tier: int, workers: int) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = [r for r in csv.DictReader(open(schedule_path), delimiter="\t") if int(r["tier"]) == tier]
    log_path = out_dir / f"stage_a_tier{tier}_files.tsv"
    coda_path = out_dir / f"stage_a_tier{tier}_codas.tsv"

    done_objs = set()
    if log_path.exists():
        for r in csv.DictReader(open(log_path), delimiter="\t"):
            if r["status"] == "ok":
                done_objs.add(r["gcs_object"])
    todo = [r for r in rows if r["gcs_object"] not in done_objs]
    print(f"Stage-A Tier {tier}: {len(rows)} total files, {len(done_objs)} done, {len(todo)} todo (workers={workers})", flush=True)

    coda_fields = [
        "tier", "ocean", "deployment", "duty", "stride_s", "z_h_m", "gcs_object",
        "t_call_utc", "t_block0_utc", "u_call_s", "date_utc", "kind", "isolated",
        "clicks", "snr_db", "colour_db", "first4_ms", "med_ici_ms", "jump",
        "near_pre", "near_post", "gaps_ms",
    ]
    write_log_hdr = not log_path.exists()
    write_coda_hdr = not coda_path.exists()
    f_log = open(log_path, "a", newline="")
    f_cod = open(coda_path, "a", newline="")
    w_log = csv.writer(f_log, delimiter="\t", lineterminator="\n")
    w_cod = csv.DictWriter(f_cod, fieldnames=coda_fields, delimiter="\t", lineterminator="\n")
    if write_log_hdr:
        w_log.writerow(["gcs_object", "status", "n_slices", "n_hints", "n_expanded", "n_codas"])
    if write_coda_hdr:
        w_cod.writeheader()

    t0 = time.time()
    n_done = 0
    tot_codas = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(scan_file_stage_a, todo):
            n_done += 1
            tot_codas += len(res["codas"])
            w_log.writerow([res["gcs_object"], res["status"], res["n_slices"], res["n_hints"], res["n_expanded"], len(res["codas"])])
            for c in res["codas"]:
                w_cod.writerow(c)
            f_log.flush()
            f_cod.flush()
            if n_done % 25 == 0 or n_done == len(todo):
                print(f"  [{n_done}/{len(todo)}] elapsed={time.time()-t0:.1f}s codas_found={tot_codas}", flush=True)
    f_log.close()
    f_cod.close()


def _utc_to_sample(raws: list[tuple[int, int, float, int]], utc_t: float) -> tuple[int, int] | None:
    """Find exact sample index and sample rate covering utc_t inside raw sectors."""
    for rs0, rs1, ts, rsr in raws:
        dur = (rs1 - rs0) / float(rsr)
        if ts - 1.0 <= utc_t <= ts + dur + 1.0:
            s = rs0 + int(round((utc_t - ts) * rsr))
            return max(rs0, min(rs1 - 1, s)), rsr
    return None


def _scan_tier3_encounter(task: dict) -> dict:
    """Blind Stage-A Tier-3 native 200 kHz verification for ONE candidate encounter (ZERO Stage-B blocks!)."""
    dep = task["deployment"]
    ocean = task.get("ocean", "Pacific")
    duty = task["duty"]
    stride_s = float(task["stride_s"])
    z_h_m = task["z_h_m"]
    cands = task["candidates"]  # list of (utc, snr10)
    dep_files = task["dep_files"]  # sorted list of (fts, name, size)

    found_codas = []
    n_probes = 0
    n_hints = 0
    n_expanded = 0
    hdr_cache: dict[str, dict] = {}
    expanded_blocks: set[tuple[str, int]] = set()

    try:
        for utc_c, _snr10 in cands:
            # Find candidate file whose nominal wall-clock span overlaps utc_c
            # (Duty-cycled files can span up to 75 min; check files with fts <= utc_c + 120 and fts + 7200 >= utc_c)
            ov = [f for f in dep_files if f[0] <= utc_c + 120.0 and f[0] + 7200.0 >= utc_c]
            ov.sort(key=lambda f: abs(f[0] - (utc_c - 1200.0)))
            hit_file = None
            hit_samp = None
            for _fts, fname, fsz in ov:
                if fname not in hdr_cache:
                    hdr_cache[fname] = fetch_header(fname, fsz)
                hdr = hdr_cache[fname]
                res = _utc_to_sample(hdr["raws"], utc_c)
                if res is not None:
                    hit_file = (fname, fsz, hdr)
                    hit_samp = res
                    break
            if hit_file is None:
                continue
            fname, fsz, hdr = hit_file
            s_center, sr = hit_samp
            raws = hdr["raws"]
            blocks = hdr["blocks"]
            # Find enclosing contiguous physical block
            enc_blk = None
            for b in blocks:
                if b[0] <= s_center <= b[1]:
                    enc_blk = b
                    break
            if enc_blk is None:
                continue
            bs0, bs1, bu0, _bu1 = enc_blk
            if duty == "continuous":
                ps0 = max(bs0, s_center - int(30 * sr))
                ps1 = min(bs1, s_center + int(30 * sr))
            else:
                if (bs1 - bs0) < int(250 * sr):
                    continue
                ps0 = max(bs0, s_center - int(30 * sr))
                ps1 = min(bs1, s_center + int(30 * sr))
            n_probes += 1
            x_p, _ = fetch_sample_window(fname, fsz, hdr, ps0, ps1)
            if len(x_p) < sr:
                continue
            sb_p = _sector_bounds_for_window(raws, ps0, ps1, sr)
            zp = detect_clicks_t4386(x_p, sr, sector_bounds_s=sb_p)
            grps_p = detect_groups_raw(zp)
            if not any(coda_hint(g) or bool(coda_kind(g)) for g in grps_p):
                continue
            n_hints += 1

            # Expand to full 300 s B_0 block (ZERO B_{+1} or control blocks touched!)
            if duty == "continuous":
                eb0 = max(bs0, s_center - int(150 * sr))
                eb1 = min(bs1, eb0 + int(300 * sr))
                blk_key = (fname, int(eb0 // (60 * sr)))
            else:
                eb0, eb1 = bs0, min(bs1, bs0 + int(300 * sr))
                blk_key = (fname, bs0)
            if blk_key in expanded_blocks:
                continue
            expanded_blocks.add(blk_key)
            x_b, _ = fetch_sample_window(fname, fsz, hdr, eb0, eb1)
            if len(x_b) < int(60 * sr):
                continue
            n_expanded += 1
            sb_b = _sector_bounds_for_window(raws, eb0, eb1, sr)
            zb = detect_clicks_t4386(x_b, sr, sector_bounds_s=sb_b)
            for c in detect_codas_t4386(zb):
                t_rel = float(0.5 * (c["T"][0] + c["T"][-1]))
                t_utc = _sample_to_utc(raws, eb0 + t_rel * sr)
                b0_utc = (t_utc - 150.0) if duty == "continuous" else bu0
                u_call = t_utc - b0_utc
                found_codas.append({
                    "tier": task.get("tier", "3"),
                    "ocean": ocean,
                    "deployment": dep,
                    "duty": duty,
                    "stride_s": str(int(stride_s)),
                    "z_h_m": z_h_m,
                    "gcs_object": fname,
                    "t_call_utc": round(t_utc, 3),
                    "t_block0_utc": round(b0_utc, 3),
                    "u_call_s": round(u_call, 2),
                    "date_utc": datetime.fromtimestamp(t_utc, tz=timezone.utc).strftime("%Y-%m-%d"),
                    "kind": c["kind"],
                    "isolated": int(c["isolated"]),
                    "clicks": len(c["T"]),
                    "snr_db": round(float(c["s"]), 2),
                    "colour_db": round(float(c["colour"]), 2),
                    "first4_ms": round(float(c["g"][:4].sum()), 1),
                    "med_ici_ms": round(float(np.median(c["g"])), 1),
                    "jump": round(float(c["jump"]), 3),
                    "near_pre": c["near_pre"],
                    "near_post": c["near_post"],
                    "gaps_ms": " ".join(f"{v:.1f}" for v in c["g"]),
                })
        return {"cand_enc_id": task["cand_enc_id"], "deployment": dep, "status": "ok", "n_probes": n_probes, "n_hints": n_hints, "n_expanded": n_expanded, "codas": found_codas}
    except Exception as e:
        return {"cand_enc_id": task["cand_enc_id"], "deployment": dep, "status": f"err:{repr(e)[:120]}", "n_probes": n_probes, "n_hints": n_hints, "n_expanded": n_expanded, "codas": found_codas}


def run_stage_a_tier3(cands_path: pathlib.Path, catalog_path: pathlib.Path, out_dir: pathlib.Path, workers: int) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    catalog = json.loads(open(catalog_path).read())
    dep_files: dict[str, list[tuple[float, str, int]]] = {}
    for dep, items in catalog.items():
        lst = []
        for it in items:
            try:
                lst.append((_file_time_from_name(it["name"]), it["name"], int(it["size"])))
            except Exception:
                continue
        lst.sort()
        dep_files[dep] = lst

    tasks_by_id: dict[str, dict] = {}
    for r in csv.DictReader(open(cands_path), delimiter="\t"):
        cid = r["cand_enc_id"]
        if cid not in tasks_by_id:
            tasks_by_id[cid] = {
                "cand_enc_id": cid,
                "tier": r.get("tier", "3"),
                "ocean": r.get("ocean", "Pacific"),
                "deployment": r["deployment"],
                "duty": r["duty"],
                "stride_s": r["stride_s"],
                "z_h_m": r["z_h_m"],
                "candidates": [],
                "dep_files": dep_files.get(r["deployment"], []),
            }
        tasks_by_id[cid]["candidates"].append((float(r["utc"]), float(r["snr10"])))

    log_path = out_dir / "stage_a_tier3_encs.tsv"
    coda_path = out_dir / "stage_a_tier3_codas.tsv"
    done_ids = set()
    if log_path.exists():
        for r in csv.DictReader(open(log_path), delimiter="\t"):
            if r["status"] == "ok":
                done_ids.add(r["cand_enc_id"])
    todo = [tasks_by_id[k] for k in sorted(tasks_by_id) if k not in done_ids]
    print(f"Stage-A Tier 3: {len(tasks_by_id)} candidate encounters, {len(done_ids)} done, {len(todo)} todo (workers={workers})", flush=True)

    coda_fields = [
        "tier", "ocean", "deployment", "duty", "stride_s", "z_h_m", "gcs_object",
        "t_call_utc", "t_block0_utc", "u_call_s", "date_utc", "kind", "isolated",
        "clicks", "snr_db", "colour_db", "first4_ms", "med_ici_ms", "jump",
        "near_pre", "near_post", "gaps_ms",
    ]
    write_log_hdr = not log_path.exists()
    write_coda_hdr = not coda_path.exists()
    f_log = open(log_path, "a", newline="")
    f_cod = open(coda_path, "a", newline="")
    w_log = csv.writer(f_log, delimiter="\t", lineterminator="\n")
    w_cod = csv.DictWriter(f_cod, fieldnames=coda_fields, delimiter="\t", lineterminator="\n")
    if write_log_hdr:
        w_log.writerow(["cand_enc_id", "deployment", "status", "n_probes", "n_hints", "n_expanded", "n_codas"])
    if write_coda_hdr:
        w_cod.writeheader()

    t0 = time.time()
    n_done = 0
    tot_codas = 0
    encs_with_coda = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(_scan_tier3_encounter, todo):
            n_done += 1
            tot_codas += len(res["codas"])
            if res["codas"]:
                encs_with_coda += 1
            w_log.writerow([res["cand_enc_id"], res["deployment"], res["status"], res["n_probes"], res["n_hints"], res["n_expanded"], len(res["codas"])])
            for c in res["codas"]:
                w_cod.writerow(c)
            f_log.flush()
            f_cod.flush()
            if n_done % 20 == 0 or n_done == len(todo):
                print(f"  [{n_done}/{len(todo)}] elapsed={time.time()-t0:.1f}s encs_with_200k_coda={encs_with_coda} total_codas={tot_codas}", flush=True)
    f_log.close()
    f_cod.close()


def _scan_fullfile_stage_a(row: dict) -> dict:
    """Blind Stage-A scan of every 300 s block of one .x.flac file (ZERO echo tables or Stage-B outcomes!)."""
    obj = row["gcs_object"]
    sz = int(row["size_bytes"])
    duty = row["duty"]
    try:
        hdr = fetch_header(obj, sz)
        sr = hdr["sr"]
        raws = hdr["raws"]
        blocks = hdr["blocks"]
        if sr < 100000 or not blocks:
            return {"gcs_object": obj, "status": "bad_hdr", "n_blocks": 0, "codas": []}
        slots = []  # (eb0, eb1, bu0)
        if duty == "continuous":
            b_all = blocks[0]
            s_cur = b_all[0]
            step_s = int(BLOCK_S * sr)
            while s_cur + int(60 * sr) <= b_all[1]:
                eb1 = min(b_all[1], s_cur + step_s)
                slots.append((s_cur, eb1, _sample_to_utc(raws, s_cur)))
                s_cur += step_s
        else:
            for bs0, bs1, bu0, _bu1 in blocks:
                if (bs1 - bs0) >= int(250 * sr):
                    slots.append((bs0, min(bs1, bs0 + int(BLOCK_S * sr)), bu0))
        found = []
        for eb0, eb1, bu0 in slots:
            x_b, _ = fetch_sample_window(obj, sz, hdr, eb0, eb1)
            if len(x_b) < int(60 * sr):
                continue
            sb_b = _sector_bounds_for_window(raws, eb0, eb1, sr)
            zb = detect_clicks_t4386(x_b, sr, sector_bounds_s=sb_b)
            for c in detect_codas_t4386(zb):
                t_rel = float(0.5 * (c["T"][0] + c["T"][-1]))
                t_utc = _sample_to_utc(raws, eb0 + t_rel * sr)
                b0_utc = (t_utc - 150.0) if duty == "continuous" else bu0
                u_call = t_utc - b0_utc
                found.append({
                    "tier": row.get("tier", "3C"),
                    "ocean": row["ocean"],
                    "deployment": row["deployment"],
                    "duty": duty,
                    "stride_s": row["stride_s"],
                    "z_h_m": row["z_h_m"],
                    "gcs_object": obj,
                    "t_call_utc": round(t_utc, 3),
                    "t_block0_utc": round(b0_utc, 3),
                    "u_call_s": round(u_call, 2),
                    "date_utc": datetime.fromtimestamp(t_utc, tz=timezone.utc).strftime("%Y-%m-%d"),
                    "kind": c["kind"],
                    "isolated": int(c["isolated"]),
                    "clicks": len(c["T"]),
                    "snr_db": round(float(c["s"]), 2),
                    "colour_db": round(float(c["colour"]), 2),
                    "first4_ms": round(float(c["g"][:4].sum()), 1),
                    "med_ici_ms": round(float(np.median(c["g"])), 1),
                    "jump": round(float(c["jump"]), 3),
                    "near_pre": c["near_pre"],
                    "near_post": c["near_post"],
                    "gaps_ms": " ".join(f"{v:.1f}" for v in c["g"]),
                })
        return {"gcs_object": obj, "status": "ok", "n_blocks": len(slots), "codas": found}
    except Exception as e:
        return {"gcs_object": obj, "status": f"err:{repr(e)[:120]}", "n_blocks": 0, "codas": []}


def run_stage_a_fullfiles(files_tsv: pathlib.Path, out_dir: pathlib.Path, workers: int) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(files_tsv), delimiter="\t"))
    log_path = out_dir / "stage_a_tier3c_files.tsv"
    coda_path = out_dir / "stage_a_tier3c_codas.tsv"
    done_objs = set()
    if log_path.exists():
        for r in csv.DictReader(open(log_path), delimiter="\t"):
            if r["status"] == "ok":
                done_objs.add(r["gcs_object"])
    todo = [r for r in rows if r["gcs_object"] not in done_objs]
    print(f"Stage-A Fullfiles: {len(rows)} files, {len(done_objs)} done, {len(todo)} todo (workers={workers})", flush=True)
    coda_fields = [
        "tier", "ocean", "deployment", "duty", "stride_s", "z_h_m", "gcs_object",
        "t_call_utc", "t_block0_utc", "u_call_s", "date_utc", "kind", "isolated",
        "clicks", "snr_db", "colour_db", "first4_ms", "med_ici_ms", "jump",
        "near_pre", "near_post", "gaps_ms",
    ]
    w_lh = not log_path.exists()
    w_ch = not coda_path.exists()
    f_log = open(log_path, "a", newline="")
    f_cod = open(coda_path, "a", newline="")
    w_log = csv.writer(f_log, delimiter="\t", lineterminator="\n")
    w_cod = csv.DictWriter(f_cod, fieldnames=coda_fields, delimiter="\t", lineterminator="\n")
    if w_lh:
        w_log.writerow(["gcs_object", "status", "n_blocks", "n_codas"])
    if w_ch:
        w_cod.writeheader()
    t0 = time.time()
    n_done = 0
    tot_c = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_scan_fullfile_stage_a, r) for r in todo]
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            n_done += 1
            tot_c += len(res["codas"])
            w_log.writerow([res["gcs_object"], res["status"], res["n_blocks"], len(res["codas"])])
            for c in res["codas"]:
                w_cod.writerow(c)
            f_log.flush()
            f_cod.flush()
            if n_done % 5 == 0 or n_done == len(todo):
                print(f"  [{n_done}/{len(todo)}] elapsed={time.time()-t0:.1f}s codas_found={tot_c}", flush=True)
    f_log.close()
    f_cod.close()


def build_roster(coda_paths: list[pathlib.Path], out_roster: pathlib.Path) -> None:
    """Cluster qualifying Stage-A codas into independent encounters (>= 6 h apart within ocean)
    and select ONE deterministic anchor coda per encounter (strictly blind to Stage-B!).
    """
    codas = []
    for p in coda_paths:
        if p.exists():
            codas.extend(list(csv.DictReader(open(p), delimiter="\t")))
    codas.sort(key=lambda r: (r["ocean"], float(r["t_call_utc"]), r["gcs_object"]))

    # Cluster into encounters >= APART_S (6 hours) apart within the same ocean
    clusters: list[list[dict]] = []
    for c in codas:
        t = float(c["t_call_utc"])
        if not clusters or clusters[-1][0]["ocean"] != c["ocean"] or (t - float(clusters[-1][-1]["t_call_utc"])) >= APART_S:
            clusters.append([c])
        else:
            clusters[-1].append(c)

    roster = []
    for eid, grp in enumerate(clusters):
        iso_grp = [c for c in grp if int(c["isolated"]) == 1]
        pool = iso_grp if iso_grp else grp
        # Deterministic anchor: prefer fast over slower, then highest SNR, then earliest UTC
        pool.sort(key=lambda c: (0 if c["kind"] == "fast" else 1, -float(c["snr_db"]), float(c["t_call_utc"])))
        best = dict(pool[0])
        best["encounter"] = str(eid)
        best["stride_s"] = best.get("stride_s", str(int(STRIDE_S)))
        best["n_codas_in_enc"] = str(len(grp))
        best["n_iso_in_enc"] = str(len(iso_grp))
        roster.append(best)

    fields = [
        "encounter", "tier", "ocean", "deployment", "duty", "stride_s", "z_h_m", "gcs_object",
        "t_call_utc", "t_block0_utc", "u_call_s", "date_utc", "kind", "isolated",
        "clicks", "snr_db", "colour_db", "first4_ms", "med_ici_ms", "jump",
        "near_pre", "near_post", "n_codas_in_enc", "n_iso_in_enc", "gaps_ms",
    ]
    with open(out_roster, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in roster:
            w.writerow({k: r[k] for k in fields})
    n_iso = sum(1 for r in roster if int(r["isolated"]) == 1)
    n_dates = len({r["date_utc"] for r in roster if int(r["isolated"]) == 1})
    print(f"Built blind roster {out_roster}: {len(roster)} total encounters ({n_iso} isolated across {n_dates} UTC dates)")


# ---- Stage-B 15-block echo-line extraction with full SHA-256 pinning ----

def _file_time_from_name(name: str) -> float:
    """Parse approximate UTC start timestamp from SIO HARP .x.flac filename (*_YYMMDD_HHMMSS.x.flac)."""
    stem = name.split("/")[-1].replace(".x.flac", "").replace(".flac", "")
    parts = stem.split("_")
    d_str, t_str = parts[-2], parts[-1]
    yy = int(d_str[:2])
    yr = 2000 + yy if yy < 80 else 1900 + yy
    dt = datetime(yr, int(d_str[2:4]), int(d_str[4:6]), int(t_str[:2]), int(t_str[2:4]), int(t_str[4:6]), tzinfo=timezone.utc)
    return dt.timestamp()


def _process_stage_b_encounter(args_tuple: tuple) -> dict:
    """Process one Stage-B encounter: download overlapping .x.flac files, pin SHA-256, extract 15 blocks, unlink raw audio."""
    e, files_e, tmp_root = args_tuple
    eid = e["encounter"]
    duty = e["duty"]
    t_b0 = float(e["t_block0_utc"])
    stride_e = float(e.get("stride_s", STRIDE_S))
    enc_tmp = pathlib.Path(tmp_root) / f"enc_{eid}"
    enc_tmp.mkdir(parents=True, exist_ok=True)

    sha_local: dict[str, dict] = {}
    local_hdrs: dict[str, dict] = {}
    local_paths: dict[str, pathlib.Path] = {}
    t_start = time.time()

    try:
        for fname, fsz, fmd5 in files_e:
            lp = enc_tmp / fname.split("/")[-1]
            url = BUCKET_URL + urllib.parse.quote(fname, safe="/")
            h = hashlib.sha256()
            n_bytes = 0
            for attempt in range(6):
                try:
                    h = hashlib.sha256()
                    n_bytes = 0
                    with urllib.request.urlopen(url, timeout=180) as r, open(lp, "wb") as out_f:
                        while True:
                            chunk = r.read(1 << 20)
                            if not chunk:
                                break
                            out_f.write(chunk)
                            h.update(chunk)
                            n_bytes += len(chunk)
                    if n_bytes == fsz:
                        break
                except Exception as ex:
                    if attempt == 5:
                        raise RuntimeError(f"Download failed {fname}: {ex}")
                    time.sleep(1.0 + 2.0 * attempt)
            sha_local[fname] = {
                "deployment": e["deployment"],
                "gcs_object": fname,
                "size_bytes": n_bytes,
                "gcs_md5": fmd5,
                "sha256": h.hexdigest(),
            }
            with open(lp, "rb") as rf:
                hdr_buf = rf.read(min(n_bytes, 131072))
            local_hdrs[fname] = parse_flac_harp_header(hdr_buf)
            local_paths[fname] = lp

        all_raws = []
        for fname, _, _ in files_e:
            hdr = local_hdrs[fname]
            for rs0, rs1, rts, rsr in hdr["raws"]:
                all_raws.append((rts, rts + (rs1 - rs0) / float(rsr), fname, rs0, rs1, rsr))
        all_raws.sort()

        phys_spans = []
        for r_u0, r_u1, *_ in all_raws:
            if phys_spans and abs(r_u0 - phys_spans[-1][1]) <= 2.0:
                phys_spans[-1] = (phys_spans[-1][0], max(phys_spans[-1][1], r_u1))
            else:
                phys_spans.append((r_u0, r_u1))

        e_row = [eid, e["ocean"], e["deployment"], e["date_utc"], e["kind"], e["isolated"], e["u_call_s"]]
        b_rows, p_rows, t_rows = [], [], []
        sr = local_hdrs[files_e[0][0]]["sr"] if files_e else 200000
        n_tot = int(BLOCK_S * sr)
        n_whole = 0
        for k in ALL_KS:
            target_u0 = t_b0 + k * stride_e
            if duty != "continuous":
                cands = [sp for sp in phys_spans if abs(sp[0] - target_u0) <= 60.0 and (sp[1] - sp[0]) >= 285.0]
                if not cands:
                    b_rows.append([eid, k, 0])
                    continue
                use_u0 = min(cands, key=lambda sp: abs(sp[0] - target_u0))[0]
            else:
                use_u0 = target_u0
            use_u1 = use_u0 + BLOCK_S

            x_blk = np.zeros(n_tot, dtype=np.float32)
            cov = 0
            sb_blk = []
            for r_u0, r_u1, fname, rs0, rs1, rsr in all_raws:
                ov0 = max(use_u0, r_u0)
                ov1 = min(use_u1, r_u1)
                if ov1 - ov0 <= 0.01:
                    continue
                sa = rs0 + int(round((ov0 - r_u0) * rsr))
                sb = rs0 + int(round((ov1 - r_u0) * rsr))
                seg, _ = decode_local_sample_window(local_paths[fname], local_hdrs[fname], sa, sb)
                dst = int(round((ov0 - use_u0) * sr))
                ln_c = min(len(seg), n_tot - dst)
                if ln_c > 0 and dst >= 0:
                    x_blk[dst : dst + ln_c] = seg[:ln_c]
                    cov += ln_c
                    sb_blk.append((r_u0 - use_u0, r_u1 - use_u0))
            if cov < int(285.0 * sr):
                b_rows.append([eid, k, 0])
                continue

            res_b = analyze_block_audio(x_blk, sr, sb_blk)
            b_rows.append([eid, k, res_b["whole"]])
            n_whole += res_b["whole"]
            if res_b["whole"]:
                for pr in res_b["pieces"]:
                    p_rows.append([eid, k, round(float(pr[0]), 1), round(float(pr[1]), 1), round(float(pr[2]), 1), round(float(pr[3]), 1)])
                for tr in res_b["turned"]:
                    t_rows.append([eid, k, round(float(tr[0]), 1), round(float(tr[1]), 1), round(float(tr[2]), 1), round(float(tr[3]), 1)])
        return {
            "eid": eid, "deployment": e["deployment"], "date_utc": e["date_utc"],
            "n_whole": n_whole, "elapsed": time.time() - t_start,
            "e_row": e_row, "b_rows": b_rows, "p_rows": p_rows, "t_rows": t_rows, "sha": sha_local,
        }
    finally:
        for lp in local_paths.values():
            try:
                lp.unlink()
            except OSError:
                pass
        try:
            enc_tmp.rmdir()
        except OSError:
            pass


def extract_stage_b(roster_path: pathlib.Path, catalog_path: pathlib.Path, out_dir: pathlib.Path, tmp_dir: pathlib.Path, workers: int = 4) -> None:
    """Download each needed Stage-B .x.flac file transiently, pin 64-char SHA-256, extract all 15
    300 s blocks B_{-8}..B_{+6} per encounter, delete raw audio, and write Stage-B tables.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir.mkdir(parents=True, exist_ok=True)
    roster = list(csv.DictReader(open(roster_path)))
    catalog = json.loads(open(catalog_path).read())  # deployment -> list of {name, size, md5}

    dep_files: dict[str, list[tuple[float, str, int, str]]] = {}
    for dep, items in catalog.items():
        lst = []
        for it in items:
            try:
                ts = _file_time_from_name(it["name"])
                lst.append((ts, it["name"], int(it["size"]), it["md5"]))
            except Exception:
                continue
        lst.sort()
        dep_files[dep] = lst

    span_by_duty = {"continuous": 2700.0, "5on1off": 3300.0, "5on2off": 3900.0, "5on1.25off": 3300.0, "5on3off": 4300.0, "5on5off": 5200.0}
    needed_files: dict[str, tuple[int, str]] = {}
    enc_file_map: dict[str, list[tuple[str, int, str]]] = {}
    for e in roster:
        dep = e["deployment"]
        t0 = float(e["t_block0_utc"])
        stride_e = float(e.get("stride_s", STRIDE_S))
        fspan = span_by_duty.get(e["duty"], 5400.0)
        lo_t, hi_t = t0 - (8.0 * stride_e + 120.0), t0 + (6.0 * stride_e + BLOCK_S + 120.0)
        matched = []
        for fts, fname, fsz, fmd5 in dep_files.get(dep, []):
            if fts <= hi_t + 120.0 and fts + fspan >= lo_t:
                matched.append((fname, fsz, fmd5))
                needed_files[fname] = (fsz, fmd5)
        enc_file_map[e["encounter"]] = matched

    tot_gb = sum(v[0] for v in needed_files.values()) / 1e9
    print(f"Stage-B: {len(roster)} encounters requiring {len(needed_files)} unique .x.flac files ({tot_gb:.2f} GB, workers={workers})", flush=True)

    # Resumable per-encounter cache in out_dir/_enc_cache (deleted once merged into final CSVs)
    cache_dir = out_dir / "_enc_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    todo_tasks = []
    done_results = {}
    for e in roster:
        eid = e["encounter"]
        cp = cache_dir / f"enc_{eid}.json"
        if cp.exists():
            done_results[eid] = json.loads(cp.read_text())
        else:
            todo_tasks.append((e, enc_file_map[eid], str(tmp_dir)))
    print(f"Stage-B: {len(done_results)} cached, {len(todo_tasks)} todo", flush=True)

    t_all = time.time()
    n_done = len(done_results)
    if todo_tasks:
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(_process_stage_b_encounter, t) for t in todo_tasks]
            for fut in concurrent.futures.as_completed(futs):
                res = fut.result()
                eid = res["eid"]
                (cache_dir / f"enc_{eid}.json").write_text(json.dumps(res))
                done_results[eid] = res
                n_done += 1
                print(
                    f"  Encounter {eid} ({n_done}/{len(roster)}, {res['deployment']} {res['date_utc']}): "
                    f"whole_blocks={res['n_whole']}/15, enc_s={res['elapsed']:.1f}s, total_s={time.time()-t_all:.1f}s",
                    flush=True,
                )

    e_rows, b_rows, p_rows, t_rows = [], [], [], []
    sha_records: dict[str, dict] = {}
    for e in roster:
        res = done_results[e["encounter"]]
        e_rows.append(res["e_row"])
        b_rows.extend(res["b_rows"])
        p_rows.extend(res["p_rows"])
        t_rows.extend(res["t_rows"])
        sha_records.update(res["sha"])

    for fn, hdr_cols, rows_out in [
        ("encounters.csv", ["encounter", "ocean", "deployment", "date_utc", "kind", "isolated", "u_call_s"], e_rows),
        ("blocks.csv", ["encounter", "k", "whole"], b_rows),
        ("pieces.csv", ["encounter", "k", "at", "ms", "way", "score"], p_rows),
        ("turned.csv", ["encounter", "k", "at", "ms", "way", "score"], t_rows),
    ]:
        with open(out_dir / fn, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(hdr_cols)
            w.writerows(rows_out)

    sha_fields = ["deployment", "gcs_object", "size_bytes", "gcs_md5", "sha256"]
    with open(out_dir / "recordings_sha256.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=sha_fields, lineterminator="\n")
        w.writeheader()
        for fn_k in sorted(sha_records):
            w.writerow(sha_records[fn_k])
    shutil.rmtree(cache_dir, ignore_errors=True)
    print(f"Stage-B complete: {len(e_rows)} encounters, {len(p_rows)} forward pieces, {len(t_rows)} reversed pieces, {len(sha_records)} SHA-256 pinned files.")


def main():
    ap = argparse.ArgumentParser(description="Frozen cross-ocean T-4386 pipeline")
    sub = ap.add_subparsers(dest="cmd")
    sub.add_parser("self-test", help="Run synthetic 200 kHz verification suite")

    p_a = sub.add_parser("stage-a", help="Run blind Stage-A coda hunt")
    p_a.add_argument("--schedule", type=pathlib.Path, required=True)
    p_a.add_argument("--out", type=pathlib.Path, required=True)
    p_a.add_argument("--tier", type=int, required=True)
    p_a.add_argument("--workers", type=int, default=8)

    p_a3 = sub.add_parser("stage-a-tier3", help="Run blind Stage-A Tier-3 native 200 kHz verification on T-2639 candidates")
    p_a3.add_argument("--candidates", type=pathlib.Path, required=True)
    p_a3.add_argument("--catalog", type=pathlib.Path, required=True)
    p_a3.add_argument("--out", type=pathlib.Path, required=True)
    p_a3.add_argument("--workers", type=int, default=10)

    p_af = sub.add_parser("stage-a-fullfiles", help="Run blind Stage-A full-file 300s-block coda scan")
    p_af.add_argument("--files", type=pathlib.Path, required=True)
    p_af.add_argument("--out", type=pathlib.Path, required=True)
    p_af.add_argument("--workers", type=int, default=10)

    p_r = sub.add_parser("build-roster", help="Build blind encounter roster from Stage-A codas")
    p_r.add_argument("--codas", type=pathlib.Path, nargs="+", required=True)
    p_r.add_argument("--out", type=pathlib.Path, required=True)

    p_b = sub.add_parser("stage-b", help="Run Stage-B 15-block echo-line extraction with SHA-256 pinning")
    p_b.add_argument("--roster", type=pathlib.Path, required=True)
    p_b.add_argument("--catalog", type=pathlib.Path, required=True)
    p_b.add_argument("--out", type=pathlib.Path, required=True)
    p_b.add_argument("--tmp", type=pathlib.Path, required=True)
    p_b.add_argument("--workers", type=int, default=4)

    ap.add_argument("--self-test", action="store_true", help="Alias for self-test")
    args = ap.parse_args()
    if args.self_test or args.cmd == "self-test":
        run_selftest()
    elif args.cmd == "stage-a":
        run_stage_a(args.schedule, args.out, args.tier, args.workers)
    elif args.cmd == "stage-a-tier3":
        run_stage_a_tier3(args.candidates, args.catalog, args.out, args.workers)
    elif args.cmd == "stage-a-fullfiles":
        run_stage_a_fullfiles(args.files, args.out, args.workers)
    elif args.cmd == "build-roster":
        build_roster(args.codas, args.out)
    elif args.cmd == "stage-b":
        extract_stage_b(args.roster, args.catalog, args.out, args.tmp, args.workers)
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
