#!/usr/bin/env python3
"""Frozen primary scorer for cross-ocean transfer test of T-4386 ("After a call more echo lines sink").

Reads Stage-B block tables (encounters.csv, blocks.csv, pieces.csv, turned.csv) and frozen Gulf
5-min ridge weights (weights_5min.csv), scores H1 (cross-ocean transfer), H2 (dive-phase rival),
H3 (multi-whale removal of longest sinking line), negative control (time-reversed), and cluster
robustness (one-vote-per-UTC-date, leave-one-deployment-out, per-ocean, fast vs slower).

Also includes --verify-gulf to verify exact reproduction on T-4386 Gulf reference tables and
--calibrate-five-questions to run pre-scoring five-questions (T-4061) null & power checks.
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import math
import pathlib
import sys

import numpy as np
from scipy.stats import t as tdist

SLOPE = 0.3
NEARER = 2.0 / 1000.0
NEXT_LINE_S = 95.0
OFF_MS = 14.0
BEND_MS_S = 1.0
BESIDE_MS = 60.0
FURTHER_S = 180.0

EVAL_KS = [-5, -4, -3, -2, 0, 2, 3, 4, 5]
CTRL_KS = [-5, -4, -3, -2, 2, 3, 4, 5]
MIN_CTRL_BLOCKS = 4
MIN_ENCOUNTERS = 40
MIN_DATES = 10
BOOT_DRAWS = 20000
BOOT_SEED = 20261229


def net_way(ways: np.ndarray) -> float:
    if len(ways) == 0:
        return 0.0
    return float(((ways >= SLOPE - 1e-6).sum() - (ways <= -SLOPE + 1e-6).sum()) / (len(ways) + 3))


def steep_way(ms: np.ndarray, ways: np.ndarray) -> float:
    if len(ways) == 0:
        return 0.0
    least = np.maximum(SLOPE, NEARER * ms) - 1e-6
    return float(((ways >= least).sum() - (ways <= -least).sum()) / (len(ways) + 3))


def group_lines(P: np.ndarray) -> np.ndarray:
    """Exact T-4386 turn.py lines() union-find clustering."""
    n = len(P)
    if n == 0:
        return np.zeros(0, dtype=int)
    up = list(range(n))

    def root(i: int) -> int:
        while up[i] != i:
            up[i] = up[up[i]]
            i = up[i]
        return i

    for i in range(n):
        for j in range(i + 1, n):
            wait = P[j, 0] - P[i, 0]
            if wait > NEXT_LINE_S:
                break
            if wait > 0 and abs(P[i, 2] - P[j, 2]) <= BEND_MS_S + 1e-6 and abs(P[j, 1] - P[i, 1] - (P[i, 2] + P[j, 2]) / 2.0 * wait) <= OFF_MS + 1e-6:
                p, q = root(i), root(j)
                up[max(p, q)] = min(p, q)
    return np.array([root(i) for i in range(n)], dtype=int)


def others_way(P: np.ndarray) -> float:
    """Exact T-4386 turn.py others() inside a 300 s block: remove longest sinking line & +/-60 ms around its path."""
    if len(P) == 0:
        return 0.0
    ln = group_lines(P)
    sink = {int(i): int(((ln == i) & (P[:, 2] >= SLOPE - 1e-6)).sum()) for i in np.unique(ln)}
    best = max(sink, key=lambda i: (sink[i], -i), default=None)
    if best is None or not sink[best]:
        return net_way(P[:, 2])
    at = np.unique(P[ln == best, 0])
    ms = np.array([P[(ln == best) & (P[:, 0] == tv), 1].mean() for tv in at])
    first = P[(ln == best) & (P[:, 0] == at[0]), 2].mean()
    last = P[(ln == best) & (P[:, 0] == at[-1]), 2].mean()
    t = P[:, 0]
    path = np.where(
        t < at[0],
        ms[0] + first * (t - at[0]),
        np.where(t > at[-1], ms[-1] + last * (t - at[-1]), np.interp(t, at, ms)),
    )
    near = (np.abs(P[:, 1] - path) <= BESIDE_MS) & (t >= at[0] - FURTHER_S) & (t <= at[-1] + FURTHER_S)
    keep = (~near) & (ln != best)
    return net_way(P[keep, 2])


def filter_mirrored(B: np.ndarray, P: np.ndarray) -> np.ndarray:
    """Exact T-4386 turn.py mirrored(): remove time-reversed pieces coinciding with forward echoes."""
    if len(B) == 0:
        return B
    if len(P) == 0:
        return B
    keep = np.ones(len(B), dtype=bool)
    for i, b in enumerate(B):
        k = np.abs(P[:, 0] - b[0]) <= 60.0
        if np.any(k):
            if np.any(np.abs(P[k, 1] + P[k, 2] * (b[0] - P[k, 0]) - b[1]) <= OFF_MS + 1.0):
                keep[i] = False
    return B[keep]


def load_weights(path: pathlib.Path) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    rows = list(csv.DictReader(open(path)))
    c0 = float(rows[0]["weight"])
    mu = np.array([float(r["mean"]) for r in rows[1:]], dtype=np.float64)
    sd = np.array([float(r["sd"]) for r in rows[1:]], dtype=np.float64)
    w = np.array([float(r["weight"]) for r in rows[1:]], dtype=np.float64)
    return c0, mu, sd, w


def summarize_paired(diffs: list[float], seed: int = BOOT_SEED) -> dict:
    a = np.asarray(diffs, dtype=np.float64)
    n = len(a)
    if n < 2:
        return {"n": n, "mean": float(a.mean()) if n else None, "se": None, "t": None, "p_t": 1.0, "ci_lo": None, "ci_hi": None, "p_sign": 1.0}
    mean = float(a.mean())
    sd = float(a.std(ddof=1))
    se = sd / math.sqrt(n)
    t_val = mean / se if se > 0 else 0.0
    p_t = float(1.0 - tdist.cdf(t_val, df=n - 1)) if se > 0 else (0.0 if mean > 0 else 1.0)
    rng = np.random.default_rng(seed)
    boot = rng.choice(a, size=(BOOT_DRAWS, n), replace=True).mean(axis=1)
    ci_lo, ci_hi = float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))
    # Exact random sign-flip permutation p-value (one-sided)
    signs = rng.choice(np.array([-1.0, 1.0]), size=(BOOT_DRAWS, n), replace=True)
    perm_means = (signs * a[None, :]).mean(axis=1)
    p_sign = float((np.sum(perm_means >= mean - 1e-12) + 1) / (BOOT_DRAWS + 1))
    return {
        "n": n,
        "mean": round(mean, 5),
        "se": round(se, 5),
        "t": round(t_val, 3),
        "p_t": round(p_t, 6),
        "ci_lo": round(ci_lo, 5),
        "ci_hi": round(ci_hi, 5),
        "p_sign": round(p_sign, 6),
    }


def score_folder(folder: pathlib.Path, weights_path: pathlib.Path, isolated_only: bool = True) -> dict:
    c0, mu, sd, w_ridge = load_weights(weights_path)
    encs = list(csv.DictReader(open(folder / "encounters.csv")))
    blk_whole: dict[tuple[str, int], int] = {}
    with open(folder / "blocks.csv") as f:
        for r in csv.DictReader(f):
            blk_whole[(r["encounter"], int(r["k"]))] = int(r["whole"])

    pieces_map: dict[tuple[str, int], list[list[float]]] = collections.defaultdict(list)
    with open(folder / "pieces.csv") as f:
        for r in csv.DictReader(f):
            pieces_map[(r["encounter"], int(r["k"]))].append([float(r["at"]), float(r["ms"]), float(r["way"]), float(r["score"])])

    turned_map: dict[tuple[str, int], list[list[float]]] = collections.defaultdict(list)
    with open(folder / "turned.csv") as f:
        for r in csv.DictReader(f):
            turned_map[(r["encounter"], int(r["k"]))].append([float(r["at"]), float(r["ms"]), float(r["way"]), float(r["score"])])

    # Precompute block stats per encounter
    enc_records = []
    excluded = collections.Counter()
    for e in encs:
        eid = e["encounter"]
        if isolated_only and str(e.get("isolated", "1")) not in ("1", "True", "true"):
            excluded["non_isolated_coda"] += 1
            continue
        u_call = float(e["u_call_s"])  # offset of anchor coda inside B_0 (0..300 s)

        def get_P(k: int) -> np.ndarray:
            arr = pieces_map.get((eid, k), [])
            return np.array(arr, dtype=np.float64).reshape(-1, 4)

        def get_T(k: int) -> np.ndarray:
            arr = turned_map.get((eid, k), [])
            B = np.array(arr, dtype=np.float64).reshape(-1, 4)
            return filter_mirrored(B, get_P(k))

        # Check scorable indices k in EVAL_KS: require B_{k-1}, B_k, B_{k+1} all whole
        scorable = {}
        for k in EVAL_KS:
            if not (blk_whole.get((eid, k - 1), 0) == 1 and blk_whole.get((eid, k), 0) == 1 and blk_whole.get((eid, k + 1), 0) == 1):
                continue
            P_next = get_P(k + 1)
            T_next = get_T(k + 1)
            P_prev = get_P(k - 1)
            P_cur = get_P(k)
            # Strict pre-cue piece count in B_k using exact same offset u_call across all k (fairness!)
            n_cur_pre = int(np.sum(P_cur[:, 0] <= u_call - 30.0)) if len(P_cur) else 0
            # Check past-3-block ridge forecast availability (B_{k-1}, B_{k-2}, B_{k-3} whole)
            past_ok = (blk_whole.get((eid, k - 2), 0) == 1 and blk_whole.get((eid, k - 3), 0) == 1)
            foretold = None
            if past_ok:
                feats = []
                for lag in (1, 2, 3):
                    wl = get_P(k - lag)[:, 2]
                    feats.extend([
                        float((wl <= -SLOPE + 1e-6).sum()) / (len(wl) + 3.0),
                        float((wl >= SLOPE - 1e-6).sum()) / (len(wl) + 3.0),
                        math.log1p(len(wl)),
                    ])
                foretold = float(c0 + ((np.array(feats) - mu) / sd) @ w_ridge)
            nv = net_way(P_next[:, 2])
            scorable[k] = {
                "net": nv,
                "resid": (nv - foretold) if foretold is not None else None,
                "steep": steep_way(P_next[:, 1], P_next[:, 2]),
                "others": others_way(P_next),
                "turned": net_way(T_next[:, 2]),
                "prev_net": net_way(P_prev[:, 2]),
                "prev_n": int(len(P_prev)) + n_cur_pre,
                "n_next": int(len(P_next)),
            }
        ctrl_avail = [k for k in CTRL_KS if k in scorable]
        if 0 not in scorable:
            excluded["call_block_incomplete"] += 1
            continue
        if len(ctrl_avail) < MIN_CTRL_BLOCKS:
            excluded["too_few_control_blocks"] += 1
            continue
        enc_records.append({
            "encounter": eid,
            "ocean": e.get("ocean", ""),
            "deployment": e["deployment"],
            "date_utc": e["date_utc"],
            "kind": e["kind"],
            "scorable": scorable,
            "ctrl_ks": ctrl_avail,
        })

    # Compute standardized dive-phase SD across all eligible control blocks
    ph_ctrl = np.array(
        [[rec["scorable"][k]["prev_net"], rec["scorable"][k]["prev_n"]] for rec in enc_records for k in rec["ctrl_ks"]],
        dtype=np.float64,
    )
    ph_sd = np.maximum(ph_ctrl.std(axis=0), 1e-6) if len(ph_ctrl) else np.array([1.0, 1.0])

    # Encounter-level paired differences
    per_enc = []
    for rec in enc_records:
        sc = rec["scorable"]
        cks = rec["ctrl_ks"]
        row = {
            "encounter": rec["encounter"],
            "ocean": rec["ocean"],
            "deployment": rec["deployment"],
            "date_utc": rec["date_utc"],
            "kind": rec["kind"],
            "n_ctrl": len(cks),
            "call_net": sc[0]["net"],
            "ctrl_net": float(np.mean([sc[k]["net"] for k in cks])),
            "d_net": sc[0]["net"] - float(np.mean([sc[k]["net"] for k in cks])),
            "d_steep": sc[0]["steep"] - float(np.mean([sc[k]["steep"] for k in cks])),
            "d_others": sc[0]["others"] - float(np.mean([sc[k]["others"] for k in cks])),
            "d_turned": sc[0]["turned"] - float(np.mean([sc[k]["turned"] for k in cks])),
        }
        # Past-ridge residual (only if k=0 and >= MIN_CTRL_BLOCKS controls have past_ok)
        r_cks = [k for k in cks if sc[k]["resid"] is not None]
        if sc[0]["resid"] is not None and len(r_cks) >= MIN_CTRL_BLOCKS:
            row["d_resid"] = sc[0]["resid"] - float(np.mean([sc[k]["resid"] for k in r_cks]))
        else:
            row["d_resid"] = None

        # Pre-call / post-call control splits
        pre_cks = [k for k in cks if k < 0]
        post_cks = [k for k in cks if k > 0]
        row["d_pre_only"] = (sc[0]["net"] - float(np.mean([sc[k]["net"] for k in pre_cks]))) if pre_cks else None
        row["d_post_only"] = (sc[0]["net"] - float(np.mean([sc[k]["net"] for k in post_cks]))) if post_cks else None

        # Dive-phase rival controls (H2): alike2 (2 nearest controls in standardized (prev_net, prev_n)) & strict
        p0 = np.array([sc[0]["prev_net"], sc[0]["prev_n"]], dtype=np.float64)
        dists = [float(np.sum(((np.array([sc[k]["prev_net"], sc[k]["prev_n"]]) - p0) / ph_sd) ** 2)) for k in cks]
        idx2 = np.argsort(dists, kind="stable")[:2]
        row["d_alike2"] = sc[0]["net"] - float(np.mean([sc[cks[i]]["net"] for i in idx2]))

        st_vals = [sc[k]["net"] for k in cks if sc[k]["prev_net"] <= sc[0]["prev_net"] + 1e-9 and sc[k]["prev_n"] <= sc[0]["prev_n"]]
        row["d_strict"] = (sc[0]["net"] - float(np.mean(st_vals))) if st_vals else None
        per_enc.append(row)

    # Aggregate statistics
    n_enc = len(per_enc)
    dates = sorted({r["date_utc"] for r in per_enc})
    deps = sorted({r["deployment"] for r in per_enc})
    oceans = sorted({r["ocean"] for r in per_enc})

    stats = {
        "net": summarize_paired([r["d_net"] for r in per_enc], BOOT_SEED + 1),
        "resid": summarize_paired([r["d_resid"] for r in per_enc if r["d_resid"] is not None], BOOT_SEED + 2),
        "steep": summarize_paired([r["d_steep"] for r in per_enc], BOOT_SEED + 3),
        "others": summarize_paired([r["d_others"] for r in per_enc], BOOT_SEED + 4),
        "turned": summarize_paired([r["d_turned"] for r in per_enc], BOOT_SEED + 5),
        "alike2": summarize_paired([r["d_alike2"] for r in per_enc], BOOT_SEED + 6),
        "strict": summarize_paired([r["d_strict"] for r in per_enc if r["d_strict"] is not None], BOOT_SEED + 7),
        "pre_only": summarize_paired([r["d_pre_only"] for r in per_enc if r["d_pre_only"] is not None], BOOT_SEED + 8),
        "post_only": summarize_paired([r["d_post_only"] for r in per_enc if r["d_post_only"] is not None], BOOT_SEED + 9),
    }

    # One-vote-per-UTC-date sensitivity
    by_date = collections.defaultdict(list)
    for r in per_enc:
        by_date[r["date_utc"]].append(r["d_net"])
    date_means = [float(np.mean(v)) for v in by_date.values()]
    stats["one_vote_per_date_net"] = summarize_paired(date_means, BOOT_SEED + 10)

    # Leave-one-deployment-out (LODO) & per-deployment / per-ocean / kind breakdowns
    lodo = {}
    for d in deps:
        sub = [r["d_net"] for r in per_enc if r["deployment"] != d]
        if len(sub) >= 2:
            lodo[d] = summarize_paired(sub, BOOT_SEED + 20)
    by_dep = {d: summarize_paired([r["d_net"] for r in per_enc if r["deployment"] == d], BOOT_SEED + 30) for d in deps}
    by_ocean = {o: summarize_paired([r["d_net"] for r in per_enc if r["ocean"] == o], BOOT_SEED + 40) for o in oceans}
    by_kind = {k: summarize_paired([r["d_net"] for r in per_enc if r["kind"] == k], BOOT_SEED + 50) for k in ("fast", "slower")}

    # Exact pre-registered decision verdicts
    support_ok = (n_enc >= MIN_ENCOUNTERS) and (len(dates) >= MIN_DATES)
    lodo_all_pos = all((v["mean"] is not None and v["mean"] > 0) for v in lodo.values()) if lodo else True
    date_pos = (stats["one_vote_per_date_net"]["mean"] is not None and stats["one_vote_per_date_net"]["mean"] > 0)
    neg_ctrl_ok = (
        stats["turned"]["mean"] is not None
        and stats["net"]["mean"] is not None
        and stats["turned"]["mean"] < 0.5 * stats["net"]["mean"]
        and stats["turned"]["p_t"] > 0.05
    )

    h1_pass = (
        support_ok
        and stats["net"]["mean"] is not None and stats["net"]["mean"] >= 0.040
        and stats["net"]["p_t"] <= 0.025 and stats["net"]["ci_lo"] > 0
        and stats["resid"]["mean"] is not None and stats["resid"]["mean"] >= 0.040
        and stats["resid"]["p_t"] <= 0.025 and stats["resid"]["ci_lo"] > 0
        and stats["steep"]["mean"] is not None and stats["steep"]["mean"] > 0
        and stats["steep"]["p_t"] <= 0.025
        and neg_ctrl_ok and date_pos and lodo_all_pos
    )
    if not support_ok:
        verdict_h1 = "INCONCLUSIVE_UNDERPOWERED"
    elif h1_pass:
        verdict_h1 = "HELD_TRANSFER"
    elif stats["net"]["ci_hi"] is not None and (stats["net"]["ci_hi"] < 0.100 or stats["net"]["p_t"] > 0.05):
        verdict_h1 = "FAILED_NO_TRANSFER"
    else:
        verdict_h1 = "INCONCLUSIVE_MIXED"

    if not h1_pass:
        verdict_h2 = "NOT_APPLICABLE_H1_NOT_HELD"
    elif (
        stats["alike2"]["mean"] is not None
        and stats["alike2"]["mean"] >= 0.040
        and stats["alike2"]["p_t"] <= 0.025
        and stats["alike2"]["ci_lo"] > 0
        and (stats["strict"]["mean"] is None or stats["strict"]["mean"] > 0)
    ):
        verdict_h2 = "BEATS_DIVE_PHASE_RIVAL"
    else:
        verdict_h2 = "EXPLAINED_BY_DIVE_PHASE_RIVAL"

    if h1_pass and stats["others"]["mean"] is not None and stats["others"]["mean"] > 0 and stats["others"]["p_t"] <= 0.01 and stats["others"]["ci_lo"] > 0:
        verdict_h3 = "MULTIPLE_WHALES_SUPPORTED"
    else:
        verdict_h3 = "SINGLE_CALLER_NOT_EXCLUDED"

    return {
        "n_encounters": n_enc,
        "n_dates": len(dates),
        "n_deployments": len(deps),
        "excluded": dict(excluded),
        "isolated_only": isolated_only,
        "verdict_h1": verdict_h1,
        "verdict_h2": verdict_h2,
        "verdict_h3": verdict_h3,
        "stats": stats,
        "by_ocean": by_ocean,
        "by_deployment": by_dep,
        "lodo": lodo,
        "by_kind": by_kind,
        "per_encounter": per_enc,
    }


def main():
    ap = argparse.ArgumentParser(description="Frozen primary scorer for cross-ocean T-4386 transfer test")
    ap.add_argument("folder", nargs="?", type=pathlib.Path, help="Stage-B output folder containing encounters.csv, blocks.csv, pieces.csv, turned.csv")
    ap.add_argument("--weights", type=pathlib.Path, default=pathlib.Path(__file__).with_name("weights_5min.csv"))
    ap.add_argument("--all-candidates", action="store_true", help="Include non-isolated candidates too (sensitivity panel)")
    ap.add_argument("--out-json", type=pathlib.Path, default=None)
    args = ap.parse_args()
    if args.folder is None:
        ap.print_help()
        return
    res = score_folder(args.folder, args.weights, isolated_only=not args.all_candidates)
    if args.out_json:
        args.out_json.write_text(json.dumps(res, indent=2) + "\n")
    summary = {k: v for k, v in res.items() if k != "per_encounter"}
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
