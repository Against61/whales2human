"""Phase-2 pre-registered test of T-1842 Weber's law on grouped male slow clicks.

See experiments/slow-click-weber-phase2-plan.md for the frozen Phase-2 protocol.
Preserves Phase-1 files byte-identically and operates strictly on disjoint,
never-opened calendar dates across AEON (2022, 2023, 2024-2025) and WhaleSonic S09.

Usage:
  python3 -I experiments/slow_click_weber_phase2.py --self-test
  python3 -I experiments/slow_click_weber_phase2.py --screen --p1-manifest experiments/slow-click-weber-manifest.tsv --presence-dir "$PRES" --out-list /tmp/p2_cands.tsv
  python3 -I experiments/slow_click_weber_phase2.py --download --in-list /tmp/p2_cands.tsv --audio-dir "$D2" --manifest experiments/slow-click-weber-phase2-manifest.tsv
  python3 -I experiments/slow_click_weber_phase2.py --extract --audio-dir "$D2" --manifest experiments/slow-click-weber-phase2-manifest.tsv --out-tracks experiments/slow-click-weber-phase2-tracks.tsv --out-clicks experiments/slow-click-weber-phase2-clicks.tsv
  python3 -I experiments/slow_click_weber_phase2.py --score --tracks experiments/slow-click-weber-phase2-tracks.tsv --clicks experiments/slow-click-weber-phase2-clicks.tsv --out-json /tmp/p2_report.json
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
import time
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
from scipy import signal

# Reuse low-level audio/TDOA helpers directly without modifying Phase-1 file
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import slow_click_weber as p1  # noqa: E402

AEON_PREFIXES = {
    "AMAR370": "aeon/audio/aeon1-nec/aeon_aeon1-nec_amar370.1-2-3-4.16000/audio/",
    "AMAR700": "aeon/audio/aeon1-nec/aeon_aeon1-nec_amar700.1-2-3-4.16000/audio/",
    "AMAR511": "aeon/audio/aeon1/aeon_aeon1_amar511.1-2-3-4.16000/audio/",
}
AEON_DEV_DATES = {"2023-07-14"}
S09_DEV_DATES = {f"2023-12-{d:02d}" for d in range(16, 23)}

SCALE_2ND_DIFF = 1.4826 / math.sqrt(1.5)
SCALE_RATIO = 1.4826 / math.sqrt(2.0)
BOOT_SEED_P2 = 20261224
BOOT_REPS = 5000


# ---------------------------------------------------------------------------
# Phase-2 extraction (reuses Phase-1 TDOA tracker verbatim; only relaxes lf gate)
# ---------------------------------------------------------------------------
def reclassify_tracks_phase2(metas: list[dict[str, Any]], ocean: str) -> list[dict[str, Any]]:
    """Apply frozen Phase-2 Section 3 acoustic classification (lf >= 0.45 AEON, >= 0.25 S09)."""
    lf_thr = 0.45 if ocean == "NW_ATLANTIC" else 0.25
    out = []
    for m in metas:
        mm = dict(m)
        if mm["is_echo"]:
            mm["regime"] = "ECHO"
        elif mm["med_gap_s"] >= 2.5 and mm["med_lf"] >= lf_thr and mm["n_events"] >= 10:
            mm["regime"] = "SLOW"
        elif 0.25 <= mm["med_gap_s"] <= 2.20 and mm["n_events"] >= 20:
            mm["regime"] = "HUNT"
        else:
            mm["regime"] = "OTHER"
        out.append(mm)
    return out


# ---------------------------------------------------------------------------
# Phase-2 blind zero-scatter Stage-1 presence screen (Section 2)
# ---------------------------------------------------------------------------
def _screen_aeon_120s(remote_url: str, is_wav: bool) -> tuple[bool, int, float, float]:
    """Zero-scatter 120s TDOA isolated-pulse screen on AEON. Returns (pass, n_ev, med_g, med_lf)."""
    nbytes = 23_000_000 if is_wav else 11_500_000
    raw = p1.fetch_bytes(remote_url, byte_end=nbytes - 1, timeout=90)
    x = p1.decode_audio_bytes(raw, nch=4, is_wav_prefix=is_wav)
    if x.shape[1] < p1.AEON_FS * 40:
        return False, 0, 0.0, 0.0
    x = x[:, : 120 * p1.AEON_FS]
    clicks = p1._detect_aeon_clicks(x, min_snr=5.5, max_closure=0.06, peak_dist_ms=35)
    clicks.sort(key=lambda z: z[0])
    tracks: list[dict[str, Any]] = []
    for row in clicks:
        t = row[0]
        tau = np.array(row[5:8], dtype=np.float64)
        bi, bd = -1, 0.060
        for i, tr in enumerate(tracks):
            if t - tr["t_last"] > 45.0:
                continue
            d = float(np.linalg.norm(tau - tr["tau"]))
            if d < bd:
                bd = d
                bi = i
        if bi >= 0:
            tr = tracks[bi]
            tr["pts"].append(row)
            tr["t_last"] = t
            tr["tau"] = 0.85 * tr["tau"] + 0.15 * tau
        else:
            tracks.append({"tau": tau, "t_last": t, "pts": [row]})

    best = (False, 0, 0.0, 0.0)
    for tr in tracks:
        if len(tr["pts"]) < 5:
            continue
        pts = np.array(tr["pts"], dtype=np.float64)
        ev = []
        i = 0
        while i < len(pts):
            j = i + 1
            while j < len(pts) and pts[j, 0] - pts[i, 0] < 0.65:
                j += 1
            ev.append(pts[i])
            i = j
        ev_arr = np.array(ev, dtype=np.float64)
        if len(ev_arr) < 5:
            continue
        g = np.diff(ev_arr[:, 0])
        g_in = g[(g >= 2.2) & (g <= 15.0)]
        med_g = float(np.median(g_in)) if len(g_in) >= 4 else 0.0
        frac_slow = float((g >= 2.2).mean())
        med_lf = float(np.median(ev_arr[:, 3]))
        # STRICTLY ZERO SCATTER OR REGULARITY CHECK!
        ok = (len(g_in) >= 4) and (frac_slow >= 0.50) and (3.5 <= med_g <= 9.0) and (med_lf >= 0.45)
        if ok and len(ev_arr) > best[1]:
            best = (True, int(len(ev_arr)), med_g, med_lf)
    return best


def _screen_s09_43s(fname: str) -> tuple[bool, int, float, float]:
    """Zero-scatter 43s triangle-TDOA isolated-pulse screen on S09."""
    raw = p1.fetch_bytes(p1.S09_DAV_BASE + fname, byte_end=20_000_000 - 1, timeout=120)
    x = p1.decode_audio_bytes(raw, nch=7, target_fs=p1.S09_FS, is_wav_prefix=False)
    if x.shape[1] < p1.S09_FS * 20:
        return False, 0, 0.0, 0.0
    sos_low, sos_hi = p1._s09_filters()
    best = (False, 0, 0.0, 0.0)
    for chs, max_ms in [([0, 1, 2], 210), ([4, 5, 6], 230)]:
        sub = x[chs]
        yl = signal.sosfilt(sos_low, sub, axis=1)
        yh = signal.sosfilt(sos_hi, sub, axis=1)
        nblk = (yl.shape[1] // 20) * 20
        el = np.sqrt((yl[:, :nblk] ** 2).reshape(3, -1, 20).mean(axis=2))
        eh = np.sqrt((yh[:, :nblk] ** 2).reshape(3, -1, 20).mean(axis=2))
        ea = np.sqrt(el ** 2 + eh ** 2)
        thr_a = np.median(ea, axis=1)
        thr_l = np.median(el, axis=1)
        snr0 = np.maximum(ea[0] / max(float(thr_a[0]), 1e-12), el[0] / max(float(thr_l[0]), 1e-12))
        pks, _ = signal.find_peaks(snr0, height=5.5, distance=40)
        clicks = []
        for idx in pks:
            if idx < max_ms + 30 or idx + max_ms + 30 >= ea.shape[1]:
                continue
            e_lo = float(np.sum(el[0, idx - 15 : idx + 15] ** 2))
            e_hi = float(np.sum(eh[0, idx - 15 : idx + 15] ** 2))
            lf = e_lo / max(e_lo + e_hi, 1e-18)
            env = el if lf >= 0.55 else ea
            thr_u = thr_l if lf >= 0.55 else thr_a
            s0 = env[0, idx - 20 : idx + 21]
            c01 = signal.correlate(env[1, idx - max_ms - 20 : idx + max_ms + 21], s0, mode="valid")
            k01 = int(np.argmax(c01)) - max_ms
            c02 = signal.correlate(env[2, idx - max_ms - 20 : idx + max_ms + 21], s0, mode="valid")
            k02 = int(np.argmax(c02)) - max_ms
            i1 = idx + k01
            if i1 < max_ms + 25 or i1 + max_ms + 25 >= env.shape[1]:
                continue
            c12 = signal.correlate(env[2, i1 - max_ms - 20 : i1 + max_ms + 21], env[1, i1 - 20 : i1 + 21], mode="valid")
            k12 = int(np.argmax(c12)) - max_ms
            if abs(k01 + k12 - k02) > 2:
                continue
            i2 = idx + k02
            if float(env[1, i1 - 3 : i1 + 4].max()) / max(float(thr_u[1]), 1e-12) < 3.5:
                continue
            if float(env[2, i2 - 3 : i2 + 4].max()) / max(float(thr_u[2]), 1e-12) < 3.5:
                continue
            clicks.append((idx / 1000.0, float(snr0[idx]), lf, float(k01), float(k02)))
        clicks.sort(key=lambda z: z[0])
        tracks = []
        for row in clicks:
            t = row[0]
            lag = np.array(row[3:5], dtype=np.float64)
            bi, bd = -1, 8.0
            for i, tr in enumerate(tracks):
                if t - tr["t_last"] > 35.0:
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
        for tr in tracks:
            if len(tr["pts"]) < 4:
                continue
            pts = np.array(tr["pts"], dtype=np.float64)
            ev = []
            i = 0
            while i < len(pts):
                j = i + 1
                while j < len(pts) and pts[j, 0] - pts[i, 0] < 0.65:
                    j += 1
                ev.append(pts[i])
                i = j
            ev_arr = np.array(ev, dtype=np.float64)
            if len(ev_arr) < 4:
                continue
            g = np.diff(ev_arr[:, 0])
            g_in = g[(g >= 2.2) & (g <= 15.0)]
            med_g = float(np.median(g_in)) if len(g_in) >= 3 else 0.0
            frac_slow = float((g >= 2.2).mean())
            med_lf = float(np.median(ev_arr[:, 2]))
            ok = (len(g_in) >= 3) and (frac_slow >= 0.50) and (3.5 <= med_g <= 9.0) and (med_lf >= 0.25)
            if ok and len(ev_arr) > best[1]:
                best = (True, int(len(ev_arr)), med_g, med_lf)
    return best


def run_phase2_screen(p1_manifest: Path, presence_dir: Path, out_list: Path) -> None:
    """Run strictly disjoint Phase-2 blind zero-scatter screen across AEON and S09."""
    p1_aeon_dates = set(AEON_DEV_DATES)
    p1_s09_dates = set(S09_DEV_DATES)
    with p1_manifest.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["ocean"] == "NW_ATLANTIC":
                p1_aeon_dates.add(r["date"])
            else:
                p1_s09_dates.add(r["date"])
    print(f"Excluded dates -> AEON: {len(p1_aeon_dates)}, S09: {len(p1_s09_dates)}", flush=True)

    selected: list[dict[str, Any]] = []

    # 1. AEON from presence-only whale-active recordings (2024, 2023, 2022)
    dep_specs = [
        ("AMAR370", "2024-recordings.csv", False, 15),
        ("AMAR700", "2023-recordings.csv", False, 15),
        ("AMAR511", "2022-recordings.csv", True, 8),
    ]
    for dep, csv_name, is_wav, cap in dep_specs:
        csv_path = presence_dir / csv_name
        ext = ".wav" if is_wav else ".flac"
        prefix = AEON_PREFIXES[dep]
        by_date: dict[str, list[tuple[int, str]]] = defaultdict(list)
        with csv_path.open() as f:
            for r in csv.DictReader(f):
                rec = r["recording"].strip()
                if not rec.startswith(dep + "."):
                    continue
                if int(r["seconds"]) < 500 or int(r["whales"]) < 1:
                    continue
                ts = rec.split(".")[1]
                date = f"{ts[0:4]}-{ts[4:6]}-{ts[6:8]}"
                if date in p1_aeon_dates:
                    continue
                sec = int(ts[9:11]) * 3600 + int(ts[11:13]) * 60 + int(ts[13:15])
                by_date[date].append((sec, rec + ext))

        # Keep up to 6 recordings per date spaced >= 2 hours apart
        dates = sorted(by_date.keys())
        cands_by_date: dict[str, list[str]] = {}
        for d in dates:
            recs = sorted(by_date[d])
            picked: list[str] = []
            last_s = -99999
            for s, fn in recs:
                if s - last_s >= 7200:
                    picked.append(fn)
                    last_s = s
                if len(picked) >= 6:
                    break
            if picked:
                cands_by_date[d] = picked

        print(f"AEON {dep}: {len(cands_by_date)} untouched whale-active dates to screen (cap={cap})", flush=True)

        def _eval_date(date: str):
            for fn in cands_by_date[date]:
                url = p1.GCS_BASE + prefix + fn
                try:
                    ok, n_ev, mg, mlf = _screen_aeon_120s(url, is_wav=is_wav)
                except Exception as exc:
                    print(f"  WARN {fn}: {exc}", flush=True)
                    continue
                if ok:
                    return (date, fn, url, n_ev, mg, mlf)
            return None

        found = 0
        with ThreadPoolExecutor(max_workers=12) as ex:
            for b0 in range(0, len(dates), 16):
                if found >= cap:
                    break
                batch = [d for d in dates[b0 : b0 + 16] if d in cands_by_date]
                for res in ex.map(_eval_date, batch):
                    if res is None or found >= cap:
                        continue
                    date, fn, url, n_ev, mg, mlf = res
                    # Fetch exact size via HEAD
                    req = urllib.request.Request(url, method="HEAD")
                    with urllib.request.urlopen(req, timeout=20) as hr:
                        sz = int(hr.headers.get("Content-Length", "0"))
                    found += 1
                    p1_aeon_dates.add(date)
                    selected.append({
                        "ocean": "NW_ATLANTIC", "source": "S-AEON-WEBER", "deployment": dep,
                        "date": date, "role": "PHASE2_SLOW_SCREEN", "filename": fn,
                        "bytes": sz, "screen_ev": n_ev, "screen_med_g": f"{mg:.2f}",
                        "screen_lf": f"{mlf:.2f}", "remote_url": url,
                    })
                    print(f"  [{dep} P2 {found:2d}/{cap}] {date} {fn} ev={n_ev} g={mg:.2f}s lf={mlf:.2f}", flush=True)
                if batch:
                    print(f"  ({dep} progress up to {batch[-1]}: {found}/{cap})", flush=True)

    # 2. WhaleSonic S09 untouched dates (33 dates remaining, cap 12)
    print("Listing S09 BottomHydrophones/flac for Phase 2...", flush=True)
    req = urllib.request.Request(p1.S09_DAV_BASE, method="PROPFIND", headers={"Depth": "1"})
    with urllib.request.urlopen(req, timeout=30) as r:
        root = ET.fromstring(r.read())
    ns = {"d": "DAV:"}
    s09_sizes: dict[str, int] = {}
    s09_dates_all: set[str] = set()
    for resp in root.findall("d:response", ns):
        href = resp.findtext("d:href", default="", namespaces=ns)
        sz = int(resp.findtext(".//d:getcontentlength", default="0", namespaces=ns) or 0)
        if href.endswith(".flac"):
            fn = href.split("/")[-1]
            dt = fn[:10]
            if dt not in p1_s09_dates:
                s09_sizes[fn] = sz
                s09_dates_all.add(dt)

    rem_s09 = sorted(s09_dates_all)
    print(f"S09 untouched dates to screen: {len(rem_s09)} (cap=12)", flush=True)
    anchors = ("00-00-00", "04-00-00", "08-00-00", "12-00-00", "16-00-00", "20-00-00")

    def _eval_s09(dt: str):
        for hh in anchors:
            fn = f"{dt}--{hh}.flac"
            if fn not in s09_sizes:
                continue
            try:
                ok, n_ev, mg, mlf = _screen_s09_43s(fn)
            except Exception as exc:
                print(f"  WARN S09 {fn}: {exc}", flush=True)
                continue
            if ok:
                return (dt, fn, s09_sizes[fn], n_ev, mg, mlf)
        return None

    found_s09 = 0
    with ThreadPoolExecutor(max_workers=6) as ex:
        for b0 in range(0, len(rem_s09), 8):
            if found_s09 >= 12:
                break
            batch = rem_s09[b0 : b0 + 8]
            for res in ex.map(_eval_s09, batch):
                if res is None or found_s09 >= 12:
                    continue
                dt, fn, sz, n_ev, mg, mlf = res
                found_s09 += 1
                selected.append({
                    "ocean": "NORWEGIAN_SEA", "source": "S09", "deployment": "BMH7",
                    "date": dt, "role": "PHASE2_SLOW_SCREEN", "filename": fn,
                    "bytes": sz, "screen_ev": n_ev, "screen_med_g": f"{mg:.2f}",
                    "screen_lf": f"{mlf:.2f}", "remote_url": p1.S09_DAV_BASE + fn,
                })
                print(f"  [S09 P2 {found_s09:2d}/12] {dt} {fn} ev={n_ev} g={mg:.2f}s lf={mlf:.2f}", flush=True)
            print(f"  (S09 progress up to {batch[-1]}: {found_s09}/12)", flush=True)

    out_list.parent.mkdir(parents=True, exist_ok=True)
    cols = ["ocean", "source", "deployment", "date", "role", "filename", "bytes", "screen_ev", "screen_med_g", "screen_lf", "remote_url"]
    with out_list.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(selected)
    print(f"DONE Phase-2 screen: {len(selected)} untouched recordings written to {out_list}", flush=True)


def run_phase2_download(in_list: Path, audio_dir: Path, manifest_path: Path, workers: int = 6) -> None:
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
            with urllib.request.urlopen(row["remote_url"], timeout=360) as r, tmp.open("wb") as out:
                while True:
                    buf = r.read(1 << 20)
                    if not buf:
                        break
                    out.write(buf)
            tmp.rename(dst)
            print(f"  Downloaded {fn} ({dst.stat().st_size / 1e6:.1f} MB in {time.time() - t0:.1f}s)", flush=True)
        out_row = dict(row)
        out_row["actual_bytes"] = str(dst.stat().st_size)
        out_row["sha256"] = p1.sha256_file(dst)
        return out_row

    mrows = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(dl_one, rows):
            mrows.append(res)
    mrows.sort(key=lambda r: (r["ocean"], r["deployment"], r["date"], r["filename"]))
    cols = ["ocean", "source", "deployment", "date", "role", "filename", "actual_bytes", "sha256", "screen_ev", "screen_med_g", "screen_lf", "remote_url"]
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    with manifest_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in mrows:
            w.writerow({k: r[k] for k in cols})
    print(f"Pinned {len(mrows)} Phase-2 files in {manifest_path}", flush=True)


def run_phase2_extract(audio_dir: Path, manifest_path: Path, out_tracks: Path, out_clicks: Path) -> None:
    with manifest_path.open() as f:
        mrows = list(csv.DictReader(f, delimiter="\t"))

    track_rows: list[dict[str, Any]] = []
    click_rows: list[dict[str, Any]] = []
    gid = 0
    for idx, row in enumerate(mrows):
        fn = row["filename"]
        p = audio_dir / fn
        if not p.exists():
            raise FileNotFoundError(f"Missing pinned Phase-2 file: {p}")
        got = p1.sha256_file(p)
        if got != row["sha256"]:
            raise ValueError(f"SHA-256 mismatch on {fn}: expected {row['sha256']}, got {got}")

        t0 = time.time()
        if row["ocean"] == "NW_ATLANTIC":
            x = p1.decode_audio_file(p, nch=4, target_fs=None)
            metas_raw, evs = p1.track_aeon_recording(x)
        else:
            x = p1.decode_audio_file(p, nch=7, target_fs=p1.S09_FS)
            metas_raw, evs = p1.track_s09_recording(x)
        metas = reclassify_tracks_phase2(metas_raw, row["ocean"])

        for m, ev in zip(metas, evs):
            tid = f"P2T{gid:05d}"
            gid += 1
            track_rows.append({
                "track_id": tid, "ocean": row["ocean"], "source": row["source"],
                "deployment": row["deployment"], "date": row["date"], "role": row["role"],
                "filename": fn, "subarray": m["subarray"], "regime": m["regime"],
                "is_echo": m["is_echo"], "isolated": m["isolated"], "n_events": m["n_events"],
                "med_gap_s": f"{m['med_gap_s']:.6f}", "med_lf": f"{m['med_lf']:.4f}",
                "med_snr": f"{m['med_snr']:.3f}", "med_closure_ms": f"{m['med_closure_ms']:.5f}",
                "mad_peak_onset_ms": f"{m['mad_peak_onset_ms']:.4f}",
                "dbl_miss_rate": f"{m['dbl_miss_rate']:.5f}", "split_rate": f"{m['split_rate']:.5f}",
            })
            if m["regime"] in ("SLOW", "HUNT"):
                for k in range(len(ev)):
                    click_rows.append({
                        "track_id": tid, "event_idx": k,
                        "t_pk_s": f"{ev[k, 0]:.6f}", "t_onset25_s": f"{ev[k, 1]:.6f}",
                        "snr": f"{ev[k, 2]:.3f}", "lf": f"{ev[k, 3]:.4f}",
                        "closure_ms": f"{ev[k, 4]:.5f}",
                    })
        n_s = sum(1 for m in metas if m["regime"] == "SLOW")
        n_h = sum(1 for m in metas if m["regime"] == "HUNT")
        print(f"[{idx + 1:2d}/{len(mrows)}] {fn}: SLOW={n_s} HUNT={n_h} total={len(metas)} ({time.time() - t0:.1f}s)", flush=True)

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
    print(f"Saved {len(track_rows)} Phase-2 tracks and {len(click_rows)} clicks.", flush=True)


# ---------------------------------------------------------------------------
# Phase-2 scoring engine: W=3 leave-triplet-out + W=5/W=7/W=2 sensitivities
# ---------------------------------------------------------------------------
def extract_triplets_w3_loo(
    gaps: np.ndarray,
    regime: str,
    m_lo: float,
    m_hi: float,
    mode: str,
    g_lo: float = 0.0,
    g_hi: float = 1e9,
    rel_lo: float = 0.60,
    rel_hi: float = 1.45,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, int, int]:
    """W=3 consecutive triplet (g_{i-1}, g_i, g_{i+1}) with usual gap m_i computed
    strictly from all OTHER coarse-regime gaps in the same track (excluding i-1, i, i+1)."""
    n = len(gaps)
    if n < 7:  # need 3 triplet + >=4 other gaps
        empty = np.zeros(0, dtype=np.float64)
        return empty, empty, empty, empty, empty, 0, 0
    c_lo, c_hi = (2.5, 12.0) if regime == "SLOW" else (0.20, 2.50)

    ms, es, rats, z0s, z1s = [], [], [], [], []
    n_in_m = 0
    n_kept = 0
    for i in range(1, n - 1):
        # Strictly exclude triplet {i-1, i, i+1}
        other = np.concatenate([gaps[: i - 1], gaps[i + 2 :]])
        other_c = other[(other >= c_lo) & (other <= c_hi)]
        if len(other_c) < 4:
            continue
        m_i = float(np.median(other_c))
        if not (m_lo <= m_i <= m_hi):
            continue
        n_in_m += 1
        tri = gaps[i - 1 : i + 2]
        if mode == "fixed":
            ok = bool((tri >= g_lo).all() and (tri <= g_hi).all())
        elif mode == "1beat":
            ok = bool((tri >= rel_lo * m_i).all() and (tri <= rel_hi * m_i).all())
        else:
            raise ValueError(mode)
        if not ok:
            continue
        n_kept += 1
        e_i = float(tri[1] - 0.5 * (tri[0] + tri[2]))
        r_i = float(abs(math.log(max(float(tri[1]), 1e-9) / max(float(tri[0]), 1e-9))))
        z0 = float(np.clip(math.log(max(float(tri[0]), 1e-9) / m_i), -0.3, 0.3))
        z1 = float(np.clip(math.log(max(float(tri[1]), 1e-9) / m_i), -0.3, 0.3))
        ms.append(m_i)
        es.append(e_i)
        rats.append(r_i)
        z0s.append(z0)
        z1s.append(z1)
    return (
        np.array(ms, dtype=np.float64),
        np.array(es, dtype=np.float64),
        np.array(rats, dtype=np.float64),
        np.array(z0s, dtype=np.float64),
        np.array(z1s, dtype=np.float64),
        n_in_m,
        n_kept,
    )


def summarize_dates_p2(
    track_gaps_by_date: dict[str, list[np.ndarray]],
    regime: str,
    w_mode: str,
    m_lo: float,
    m_hi: float,
    mode: str,
    g_lo: float = 0.0,
    g_hi: float = 1e9,
    min_triplets_per_date: int = 3,
    seed: int = BOOT_SEED_P2,
) -> dict[str, Any]:
    """Date-clustered scorer supporting W=3 leave-triplet-out (primary) plus W=5 and W=7 sensitivities."""
    date_err2, date_err2_ms, date_m_med, date_rat, date_rho1, date_rho1_dt = [], [], [], [], [], []
    per_date_rows = []
    tot_in_m, tot_kept = 0, 0

    for dt in sorted(track_gaps_by_date.keys()):
        ms, es, rats, z0s, z1s, d0s, d1s = [], [], [], [], [], [], []
        d_in_m, d_kept = 0, 0
        for gaps in track_gaps_by_date[dt]:
            if w_mode == "W3_LOO":
                mk, ek, rk, z0, z1, nm, nk = extract_triplets_w3_loo(gaps, regime, m_lo, m_hi, mode, g_lo=g_lo, g_hi=g_hi)
            elif w_mode == "W5":
                mk, ek, rk, z0, z1, nm, nk = p1.extract_triplets(gaps, 5, m_lo, m_hi, mode, g_lo=g_lo, g_hi=g_hi)
            elif w_mode == "W7":
                mk, ek, rk, z0, z1, nm, nk = p1.extract_triplets(gaps, 7, m_lo, m_hi, mode, g_lo=g_lo, g_hi=g_hi)
            else:
                raise ValueError(w_mode)
            d_in_m += nm
            d_kept += nk
            if nk > 0:
                ms.append(mk)
                es.append(ek)
                rats.append(rk)
                z0s.append(z0)
                z1s.append(z1)
            r0, r1 = p1.track_detrended_rho1(gaps, m_lo, m_hi, mode, g_lo, g_hi)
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
        rho1 = float(np.corrcoef(z0_all, z1_all)[0, 1]) if (len(z0_all) >= 6 and float(np.std(z0_all)) > 1e-12 and float(np.std(z1_all)) > 1e-12) else float("nan")
        if d0s:
            da, db = np.concatenate(d0s), np.concatenate(d1s)
            rho1_dt = float(np.corrcoef(da, db)[0, 1]) if (len(da) >= 6 and float(np.std(da)) > 1e-12 and float(np.std(db)) > 1e-12) else float("nan")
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
            "date": dt, "n_triplets": d_kept, "n_in_m_band": d_in_m,
            "m_med_s": round(m_med, 4), "err2_pct": round(err2_pct, 4),
            "err2_ms": round(err2_ms, 3), "err_ratio_pct": round(err_rat, 4),
            "rho1": round(rho1, 4) if math.isfinite(rho1) else None,
            "rho1_detrend": round(rho1_dt, 4) if math.isfinite(rho1_dt) else None,
        })

    out = p1.date_bootstrap_ci(np.array(date_err2, dtype=np.float64), seed=seed)
    out["err2_ms_median"] = round(float(np.median(date_err2_ms)), 3) if date_err2_ms else None
    out["m_med_s_median"] = round(float(np.median(date_m_med)), 4) if date_m_med else None
    out["err_ratio_pct_median"] = round(float(np.median(date_rat)), 4) if date_rat else None
    out["rho1_median"] = round(float(np.median(date_rho1)), 4) if date_rho1 else None
    out["rho1_n_dates"] = int(len(date_rho1))
    out["rho1_detrend_median"] = round(float(np.median(date_rho1_dt)), 4) if date_rho1_dt else None
    out["rho1_detrend_n_dates"] = int(len(date_rho1_dt))
    out["n_triplets_total"] = int(tot_kept)
    out["n_in_m_band_total"] = int(tot_in_m)
    out["pct_excluded_by_limits"] = round(100.0 * (1.0 - tot_kept / tot_in_m), 2) if tot_in_m > 0 else None
    out["per_date"] = per_date_rows
    return out


def score_phase2(tracks_path: Path, clicks_path: Path, out_json: Path | None = None) -> dict[str, Any]:
    with tracks_path.open() as f:
        tracks = list(csv.DictReader(f, delimiter="\t"))
    clicks_pk: dict[str, list[float]] = defaultdict(list)
    clicks_on: dict[str, list[float]] = defaultdict(list)
    with clicks_path.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            clicks_pk[row["track_id"]].append(float(row["t_pk_s"]))
            clicks_on[row["track_id"]].append(float(row["t_onset25_s"]))

    def build_date_map(
        ocean: str, regime: str, deployment: str | None = None,
        hi_snr_only: bool = False, strict_lf: bool = False, use_onset: bool = False,
    ) -> tuple[dict[str, list[np.ndarray]], list[dict[str, str]]]:
        dmap: dict[str, list[np.ndarray]] = defaultdict(list)
        used = []
        snr_thr = 10.0 if ocean == "NW_ATLANTIC" else 8.0
        for tr in tracks:
            if tr["ocean"] != ocean or tr["regime"] != regime:
                continue
            if deployment is not None and tr["deployment"] != deployment:
                continue
            if hi_snr_only and not (float(tr["med_snr"]) >= snr_thr and int(tr["isolated"]) == 1):
                continue
            if strict_lf and float(tr["med_lf"]) < 0.55:
                continue
            ts = clicks_on[tr["track_id"]] if use_onset else clicks_pk[tr["track_id"]]
            if len(ts) < 7:
                continue
            dmap[tr["date"]].append(np.diff(np.sort(np.array(ts, dtype=np.float64))))
            used.append(tr)
        return dmap, used

    report: dict[str, Any] = {"phase": 2, "oceans": {}}
    for ocean in ("NW_ATLANTIC", "NORWEGIAN_SEA"):
        slow_map, slow_tr = build_date_map(ocean, "SLOW")
        slow_hi_map, slow_hi_tr = build_date_map(ocean, "SLOW", hi_snr_only=True)
        slow_lf55_map, _ = build_date_map(ocean, "SLOW", strict_lf=True)
        slow_on_map, _ = build_date_map(ocean, "SLOW", use_onset=True)
        hunt_map, hunt_tr = build_date_map(ocean, "HUNT")

        dbl_by_date: dict[str, list[float]] = defaultdict(list)
        for tr in slow_tr:
            dbl_by_date[tr["date"]].append(float(tr["dbl_miss_rate"]))
        dbl_med = float(np.median([np.median(v) for v in dbl_by_date.values()])) if dbl_by_date else 0.0

        cls_ms = [float(tr["med_closure_ms"]) for tr in slow_tr]
        po_ms = [float(tr["mad_peak_onset_ms"]) for tr in slow_tr]

        # Primary W=3 LOO in [3.5, 8.0] s
        e_fixed = summarize_dates_p2(slow_map, "SLOW", "W3_LOO", 3.5, 8.0, "fixed", g_lo=3.0, g_hi=9.0)
        e_fixed_hi = summarize_dates_p2(slow_hi_map, "SLOW", "W3_LOO", 3.5, 8.0, "fixed", g_lo=3.0, g_hi=9.0)
        e_1beat = summarize_dates_p2(slow_map, "SLOW", "W3_LOO", 3.5, 8.0, "1beat")
        e_1beat_hi = summarize_dates_p2(slow_hi_map, "SLOW", "W3_LOO", 3.5, 8.0, "1beat")
        e_lf55_1beat = summarize_dates_p2(slow_lf55_map, "SLOW", "W3_LOO", 3.5, 8.0, "1beat")
        e_onset_1beat = summarize_dates_p2(slow_on_map, "SLOW", "W3_LOO", 3.5, 8.0, "1beat")
        e_strict_45_75 = summarize_dates_p2(slow_map, "SLOW", "W3_LOO", 4.5, 7.5, "1beat")
        e_strict_45_75_fix = summarize_dates_p2(slow_map, "SLOW", "W3_LOO", 4.5, 7.5, "fixed", g_lo=3.0, g_hi=9.0)
        e_broad_3_10 = summarize_dates_p2(slow_map, "SLOW", "W3_LOO", 3.0, 10.0, "1beat")
        e_w5_1beat = summarize_dates_p2(slow_map, "SLOW", "W5", 3.5, 8.0, "1beat")
        e_w7_1beat = summarize_dates_p2(slow_map, "SLOW", "W7", 3.5, 8.0, "1beat")

        floor_sweep = {}
        for lbl, lo, hi in [
            ("all_[0,inf]", 0.0, 1e9),
            ("[2.0,15.0]s", 2.0, 15.0),
            ("[2.5,11.0]s", 2.5, 11.0),
            ("[3.0,9.0]s", 3.0, 9.0),
            ("[3.0,8.5]s", 3.0, 8.5),
            ("[3.5,8.0]s", 3.5, 8.0),
        ]:
            s = summarize_dates_p2(slow_map, "SLOW", "W3_LOO", 3.5, 8.0, "fixed", g_lo=lo, g_hi=hi)
            floor_sweep[lbl] = {k: v for k, v in s.items() if k != "per_date"}

        # Same-array hunting benchmark on exact same W=3 LOO formulation (plus W=7)
        hunt_all = summarize_dates_p2(hunt_map, "HUNT", "W3_LOO", 0.35, 1.65, "fixed", g_lo=0.0, g_hi=1e9)
        hunt_t1842 = summarize_dates_p2(hunt_map, "HUNT", "W3_LOO", 0.35, 1.65, "fixed", g_lo=0.1, g_hi=4.0)
        hunt_1beat = summarize_dates_p2(hunt_map, "HUNT", "W3_LOO", 0.35, 1.65, "1beat")
        hunt_w7_1beat = summarize_dates_p2(hunt_map, "HUNT", "W7", 0.35, 1.65, "1beat")

        beta_cross_1b = p1.compute_cross_beta(e_1beat["per_date"], hunt_1beat["per_date"], seed=BOOT_SEED_P2 + 1)
        beta_cross_fix = p1.compute_cross_beta(e_fixed["per_date"], hunt_t1842["per_date"], seed=BOOT_SEED_P2 + 2)
        beta_slow = p1.compute_within_slow_beta(e_broad_3_10["per_date"], seed=BOOT_SEED_P2 + 3)

        deployments = {}
        for dep in sorted({tr["deployment"] for tr in slow_tr}):
            dm, _ = build_date_map(ocean, "SLOW", deployment=dep)
            hm, _ = build_date_map(ocean, "HUNT", deployment=dep)
            deployments[dep] = {
                "slow_fixed": {k: v for k, v in summarize_dates_p2(dm, "SLOW", "W3_LOO", 3.5, 8.0, "fixed", g_lo=3.0, g_hi=9.0).items() if k != "per_date"},
                "slow_1beat": {k: v for k, v in summarize_dates_p2(dm, "SLOW", "W3_LOO", 3.5, 8.0, "1beat").items() if k != "per_date"},
                "hunt_1beat": {k: v for k, v in summarize_dates_p2(hm, "HUNT", "W3_LOO", 0.35, 1.65, "1beat").items() if k != "per_date"},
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
            "E_lf55_1beat": {k: v for k, v in e_lf55_1beat.items() if k != "per_date"},
            "E_onset25_1beat": {k: v for k, v in e_onset_1beat.items() if k != "per_date"},
            "E_strict_4.5_7.5_1beat": {k: v for k, v in e_strict_45_75.items() if k != "per_date"},
            "E_strict_4.5_7.5_fixed": {k: v for k, v in e_strict_45_75_fix.items() if k != "per_date"},
            "E_broad_3.0_10.0_1beat": {k: v for k, v in e_broad_3_10.items() if k != "per_date"},
            "E_W5_1beat": {k: v for k, v in e_w5_1beat.items() if k != "per_date"},
            "E_W7_1beat": {k: v for k, v in e_w7_1beat.items() if k != "per_date"},
            "floor_sweep": floor_sweep,
            "hunt_all": {k: v for k, v in hunt_all.items() if k != "per_date"},
            "hunt_t1842": {k: v for k, v in hunt_t1842.items() if k != "per_date"},
            "hunt_1beat": {k: v for k, v in hunt_1beat.items() if k != "per_date"},
            "hunt_W7_1beat": {k: v for k, v in hunt_w7_1beat.items() if k != "per_date"},
            "beta_cross_1beat": beta_cross_1b,
            "beta_cross_fixed": beta_cross_fix,
            "beta_within_slow": beta_slow,
            "deployments": deployments,
        }

    ae = report["oceans"]["NW_ATLANTIC"]
    s09 = report["oceans"]["NORWEGIAN_SEA"]
    pv = p1.evaluate_primary_verdict(ae["E_fixed"], ae["E_fixed_hiSNR"], ae["E_1beat"], ae["hunt_1beat"], ae["dbl_miss_rate_date_median"])
    sv = p1.evaluate_second_ocean_verdict(pv["verdict"], ae["E_1beat"], s09["E_1beat"])
    report["verdicts"] = {
        "primary_ocean_NW_ATLANTIC": pv,
        "independent_ocean_NORWEGIAN_SEA": sv,
    }
    if out_json is not None:
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(report, indent=2))
    print_summary_p2(report)
    return report


def print_summary_p2(report: dict[str, Any]) -> None:
    print("\n================ PHASE-2 SLOW-CLICK WEBER SUMMARY (W=3 LOO) ================")
    for ocean, d in report["oceans"].items():
        print(f"\n--- {ocean} (SLOW={d['n_slow_tracks']}, hiSNR={d['n_slow_hiSNR_tracks']}, HUNT={d['n_hunt_tracks']}, ECHO_excl={d['n_echo_tracks']}) ---")
        print(f"  Picking: closure={d['picking_audit']['med_closure_ms']} ms, peak-onset MAD={d['picking_audit']['med_peak_onset_mad_ms']} ms, dbl_miss={100*d['dbl_miss_rate_date_median']:.1f}%")
        for nm in ("E_fixed", "E_fixed_hiSNR", "E_1beat", "E_1beat_hiSNR", "E_strict_4.5_7.5_1beat", "E_strict_4.5_7.5_fixed", "E_lf55_1beat", "E_onset25_1beat", "E_W5_1beat", "E_W7_1beat", "hunt_t1842", "hunt_1beat"):
            s = d[nm]
            print(f"  {nm:22s}: med={s['median']}% (95% [{s['ci_lo']}, {s['ci_hi']}]) mean={s['mean']}% | n_dates={s['n_dates']} tri={s['n_triplets_total']} | m={s['m_med_s_median']}s | rat={s['err_ratio_pct_median']}% | rho_dt={s['rho1_detrend_median']}")
        print(f"  beta_cross (1beat): {d['beta_cross_1beat']}")
        print(f"  beta_within_slow:   {d['beta_within_slow']}")
        print("  Floor sweep (W=3 LOO, 3.5-8.0 s usual gap):")
        for lbl, s in d["floor_sweep"].items():
            print(f"    {lbl:14s}: med={s['median']}% (95% [{s['ci_lo']}, {s['ci_hi']}]) n_dates={s['n_dates']} excl={s['pct_excluded_by_limits']}%")
        for dep, dd in d["deployments"].items():
            print(f"  Deployment {dep}: slow_fix={dd['slow_fixed']['median']}% (n={dd['slow_fixed']['n_dates']}) | slow_1b={dd['slow_1beat']['median']}% (n={dd['slow_1beat']['n_dates']}) | hunt_1b={dd['hunt_1beat']['median']}% (n={dd['hunt_1beat']['n_dates']})")
    print("\nPHASE-2 VERDICTS:", json.dumps(report["verdicts"], indent=2))


# ---------------------------------------------------------------------------
# Phase-2 synthetic self-test on REALISTIC GROUPED 5-CLICK BOUTS
# ---------------------------------------------------------------------------
def _simulate_grouped_slow_bout(
    rng: np.random.Generator, n_groups: int, clicks_per_group: int, mean_ici: float, true_err_frac: float, p_miss: float, walk: float = 0.0
) -> np.ndarray:
    """Simulate realistic male slow clicks: short groups of 5 clicks separated by 18-30 s silences!"""
    all_t = []
    t_cur = 0.0
    drift = 0.0
    for _ in range(n_groups):
        all_t.append(t_cur)
        for _ in range(clicks_per_group - 1):
            if walk > 0.0:
                drift += float(rng.normal(0.0, walk * true_err_frac))
            g = mean_ici * math.exp(drift + float(rng.normal(0.0, true_err_frac)))
            t_cur += g
            all_t.append(t_cur)
        t_cur += float(rng.uniform(18.0, 32.0))
    t_arr = np.array(all_t, dtype=np.float64)
    if p_miss > 0.0:
        keep = rng.random(len(t_arr)) >= p_miss
        keep[0] = True
        keep[-1] = True
        t_arr = t_arr[keep]
    return np.diff(t_arr)


def run_phase2_self_test() -> None:
    print("=== PHASE-2 SELF-TEST 1: Unbiasedness on REALISTIC 5-CLICK GROUPED BOUTS (5 groups x 5 clicks, 18-32 s pauses) ===")
    rng = np.random.default_rng(12345)
    for walk in (0.0, 0.5):
        print(f"\n-- Grouped bouts, walk={walk} --")
        for true_pct in (0.30, 0.66, 1.05, 2.00, 4.50, 8.00):
            parts = [f"true={true_pct:4.2f}%:"]
            for p_miss in (0.0, 0.05, 0.10):
                dmap = {f"D{d:02d}": [_simulate_grouped_slow_bout(rng, 5, 5, float(rng.uniform(4.2, 6.8)), true_pct / 100.0, p_miss, walk=walk)] for d in range(30)}
                s_fix = summarize_dates_p2(dmap, "SLOW", "W3_LOO", 3.5, 8.0, "fixed", g_lo=3.0, g_hi=9.0, seed=500)
                s_1b = summarize_dates_p2(dmap, "SLOW", "W3_LOO", 3.5, 8.0, "1beat", seed=500)
                s_w7 = summarize_dates_p2(dmap, "SLOW", "W7", 3.5, 8.0, "1beat", seed=500)
                parts.append(f"miss={int(100*p_miss):2d}%[W3fix={s_fix['median']:5.2f}%,W3_1b={s_1b['median']:5.2f}%(n={s_1b['n_dates']}),W7_n={s_w7['n_dates']}]")
            print("  " + " | ".join(parts))
            if walk == 0.0:
                dmap0 = {f"D{d:02d}": [_simulate_grouped_slow_bout(rng, 6, 5, 5.5, true_pct / 100.0, 0.0, 0.0)] for d in range(40)}
                r0 = summarize_dates_p2(dmap0, "SLOW", "W3_LOO", 3.5, 8.0, "1beat", seed=501)["median"]
                assert abs(r0 - true_pct) / true_pct < 0.15, f"W3 bias failure at {true_pct}%: got {r0}%"

    print("\n=== PHASE-2 SELF-TEST 2: Grouped-bout cross-regime beta recovery ===")
    for b_true in (0.0, 0.5, 1.0):
        h_frac = 0.020
        s_frac = h_frac * (10.0 ** (b_true - 1.0))
        h_map = {f"D{d:02d}": [p1._simulate_bout_gaps(rng, 80, 0.60, h_frac, 0.08)] for d in range(25)}
        s_map = {f"D{d:02d}": [_simulate_grouped_slow_bout(rng, 5, 5, 6.00, s_frac, 0.05)] for d in range(25)}
        h_res = summarize_dates_p2(h_map, "HUNT", "W3_LOO", 0.35, 1.65, "1beat", seed=600)
        s_res = summarize_dates_p2(s_map, "SLOW", "W3_LOO", 3.5, 8.0, "1beat", seed=600)
        bc = p1.compute_cross_beta(s_res["per_date"], h_res["per_date"], seed=601)
        print(f"  planted beta={b_true:.1f} -> recovered beta_cross={bc['beta_cross']:.3f} (95% [{bc['ci_lo']:.3f}, {bc['ci_hi']:.3f}]) | hunt={h_res['median']:.2f}% slow={s_res['median']:.2f}%")
        assert abs(bc["beta_cross"] - b_true) < 0.08, f"Beta recovery failed: {bc}"

    print("\n=== PHASE-2 SELF-TEST 3: Grouped-bout Monte Carlo power (100 studies/scenario, 5 groups x 5 clicks, 5% miss) ===")
    scenarios = [
        ("STEERING_0.45%", 0.45, "TARGET_STEERING_OR_COUNTER"),
        ("COUNTER_0.60%", 0.60, "TARGET_STEERING_OR_COUNTER"),
        ("INTERMED_1.05%", 1.05, "INTERMEDIATE"),
        ("WEBER_2.00%", 2.00, "WEBER_CONSISTENT"),
        ("LOOSER_4.20%", 4.20, "LOOSER_THAN_WEBER"),
    ]
    for n_dates in (15, 25):
        print(f"\n-- N_dates = {n_dates} (100 studies, 5x5 grouped bouts, 5% miss, date log-SD 0.25) --")
        for lbl, true_pct, exp_v in scenarios:
            cnts: dict[str, int] = defaultdict(int)
            for rep in range(100):
                s_map, h_map = {}, {}
                for d in range(n_dates):
                    dt_err = true_pct * math.exp(float(rng.normal(0.0, 0.25)))
                    s_map[f"D{d:02d}"] = [_simulate_grouped_slow_bout(rng, 5, 5, float(rng.uniform(4.2, 6.8)), dt_err / 100.0, 0.05)]
                    h_map[f"D{d:02d}"] = [p1._simulate_bout_gaps(rng, 60, float(rng.uniform(0.5, 1.2)), 0.020 * math.exp(float(rng.normal(0.0, 0.2))), 0.08)]
                e_fix = summarize_dates_p2(s_map, "SLOW", "W3_LOO", 3.5, 8.0, "fixed", g_lo=3.0, g_hi=9.0, seed=700 + rep)
                e_1b = summarize_dates_p2(s_map, "SLOW", "W3_LOO", 3.5, 8.0, "1beat", seed=700 + rep)
                e_h = summarize_dates_p2(h_map, "HUNT", "W3_LOO", 0.35, 1.65, "1beat", seed=700 + rep)
                v = p1.evaluate_primary_verdict(e_fix, e_fix, e_1b, e_h, dbl_med=0.05)["verdict"]
                cnts[v] += 1
            hit = cnts[exp_v]
            wrong = sum(c for k, c in cnts.items() if k != exp_v and not k.startswith("INCONCLUSIVE"))
            inc = sum(c for k, c in cnts.items() if k.startswith("INCONCLUSIVE"))
            print(f"  {lbl:16s} -> correct({exp_v})={hit:3d}% | wrong_decisive={wrong:2d}% | inconclusive={inc:2d}%")
    print("\nALL PHASE-2 SELF-TESTS PASSED.")


def main() -> None:
    ap = argparse.ArgumentParser(description="Phase-2 T-1842 male slow-click Weber test (W=3 LOO).")
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--screen", action="store_true")
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--extract", action="store_true")
    ap.add_argument("--score", action="store_true")
    ap.add_argument("--p1-manifest", type=Path)
    ap.add_argument("--presence-dir", type=Path)
    ap.add_argument("--out-list", type=Path)
    ap.add_argument("--in-list", type=Path)
    ap.add_argument("--audio-dir", type=Path)
    ap.add_argument("--manifest", type=Path)
    ap.add_argument("--out-tracks", type=Path)
    ap.add_argument("--out-clicks", type=Path)
    ap.add_argument("--tracks", type=Path)
    ap.add_argument("--clicks", type=Path)
    ap.add_argument("--out-json", type=Path)
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()

    if args.self_test:
        run_phase2_self_test()
    elif args.screen:
        assert args.p1_manifest and args.presence_dir and args.out_list
        run_phase2_screen(args.p1_manifest, args.presence_dir, args.out_list)
    elif args.download:
        assert args.in_list and args.audio_dir and args.manifest
        run_phase2_download(args.in_list, args.audio_dir, args.manifest, workers=args.workers)
    elif args.extract:
        assert args.audio_dir and args.manifest and args.out_tracks and args.out_clicks
        run_phase2_extract(args.audio_dir, args.manifest, args.out_tracks, args.out_clicks)
    elif args.score:
        assert args.tracks and args.clicks
        score_phase2(args.tracks, args.clicks, args.out_json)
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
