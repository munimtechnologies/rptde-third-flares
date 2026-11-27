# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Grading core for the rptde-third-flares test (pure Python, standard library only).

Question (Zhong 2025, ApJ, arXiv:2412.12549): four ZTF tidal disruption events with a
re-brightening (Yao et al. 2023: AT2019baf, AT2019ehz, AT2020acka, AT2021uqv) were left out
of the repeating-partial-disruption modelling because "we are already late for observing
their third flares". Did any of them flare a third time when a star on a fixed orbit would
have brought it back?

job.py does the network and FITS work and hands this module epoch dicts:
    {"mjd": float, "filter": "zg"|"zr", "key": "field_ccd_qid_filter",
     "flux": microJansky difference flux at the target, "err": microJansky}

Every rule and constant below was frozen on 2026-11-27, before any ZTF photometry of the
four targets was downloaded or looked at by us (PREREGISTRATION.md).
"""
import math

# ---- frozen constants -------------------------------------------------------
# Positions, redshifts and first-flare peak times: Yao et al. 2023 (ApJL 955 L6), Tables 3-4.
TARGETS = [
    {"name": "AT2019baf", "ztf": "ZTF19aaciohh", "ra": 268.0005082, "dec": 65.6266546, "z": 0.0890, "t1": 58514.16},
    {"name": "AT2019ehz", "ztf": "ZTF19aarioci", "ra": 212.4245268, "dec": 55.4911223, "z": 0.0740, "t1": 58618.69,
     "delta_expected": 300.0},
    {"name": "AT2020acka", "ztf": "ZTF20acwytxn", "ra": 238.7581288, "dec": 16.3045292, "z": 0.3380, "t1": 59217.15,
     "delta_expected": 300.0},
    {"name": "AT2021uqv", "ztf": "ZTF21abqhkjd", "ra": 8.1661654, "dec": 22.5489257, "z": 0.1060, "t1": 59446.39},
]

TAU_R, TAU_D = 20.0, 50.0        # template: Gaussian rise, exponential decay (observed days)
ZTF_START = 58194.0              # 2018-03-17, first public ZTF survey data

# flare 1 check (gate G1)
F1_HALF = 15.0                   # t0 within t1 +- 15 d
F1_FIT = (-300.0, 60.0)          # fit range relative to t1
F1_S_MIN = 10.0

# flare 2 (the re-brightening; positive control, gate G2)
F2_T0 = (40.0, 500.0)            # t0 search range relative to t1
F2_FIT = (20.0, 900.0)           # fit range relative to t1
F2_S_MIN = 5.0
TAIL_OFFSET = 30.0               # power-law tail measured from t1 - 30 d
TAIL_INDICES = (-5.0 / 3.0, -5.0 / 12.0)
TAIL_EXP_TAUS = (30.0, 60.0, 120.0)   # plus exponential declines from t1 (Yao et al.'s d5 family)

# returns under strict periodicity: centre t2 + k*D, D = t2 - t1
WIN_FRAC = 0.15                  # half-width = max(15 d, 0.15 D)
WIN_MIN = 15.0
SIDE_LEFT = (200.0, 50.0)        # side range [lo-200, lo-50)
SIDE_RIGHT = (150.0, 300.0)      # side range (hi+150, hi+300]
SIDE_MIN_KEY = 3                 # a key is used only with >= 3 side points
SIDE_MIN_EACH = 5                # >= 5 side points on each side (all used keys)
WIN_MIN_EPOCHS = 8               # >= 8 epochs in [lo, hi + 50]
SEEN_S = 5.0
SEEN_R = 0.10
ABSENT_HALF = 0.5
ABSENT_TENTH = 0.1
CLIP = 5.0                       # one-pass clip of |residual| > 5 scaled sigma
K_MAX = 40
DELTA_TOL = 100.0                # gate G3 tolerance on the flare-1 to flare-2 separation


# ---- helpers ------------------------------------------------------------------

def template(t, t0, tau_r=TAU_R, tau_d=TAU_D):
    dt = t - t0
    if dt < 0:
        return math.exp(-dt * dt / (2.0 * tau_r * tau_r))
    return math.exp(-dt / tau_d)


def tail(t, t1, index):
    x = (t - t1 + TAIL_OFFSET) / 100.0
    if x <= 0:
        return 0.0
    return x ** index


def invert(m):
    """Gauss-Jordan inverse with partial pivoting; None if singular."""
    n = len(m)
    a = [list(row) + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(m)]
    scale = max((abs(m[i][i]) for i in range(n)), default=0.0) or 1.0
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(a[r][c]))
        if abs(a[p][c]) < 1e-12 * scale:
            return None
        a[c], a[p] = a[p], a[c]
        piv = a[c][c]
        a[c] = [v / piv for v in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0.0:
                f = a[r][c]
                a[r] = [vr - f * vc for vr, vc in zip(a[r], a[c])]
    return [row[n:] for row in a]


def wls(X, y, w):
    """Weighted least squares. Returns (beta, cov_unscaled, chi2) or None."""
    p = len(X[0])
    N = [[0.0] * p for _ in range(p)]
    b = [0.0] * p
    for x, yi, wi in zip(X, y, w):
        for i in range(p):
            xi = x[i]
            if xi == 0.0:
                continue
            xw = xi * wi
            b[i] += xw * yi
            row = N[i]
            for j in range(p):
                if x[j] != 0.0:
                    row[j] += xw * x[j]
    inv = invert(N)
    if inv is None:
        return None
    beta = [sum(inv[i][j] * b[j] for j in range(p)) for i in range(p)]
    chi2 = 0.0
    for x, yi, wi in zip(X, y, w):
        r = yi - sum(xi * bi for xi, bi in zip(x, beta))
        chi2 += wi * r * r
    return beta, inv, chi2


def select(epochs, filt, lo, hi):
    return [e for e in epochs if e["filter"] == filt and lo <= e["mjd"] <= hi
            and e["err"] is not None and e["err"] > 0 and math.isfinite(e["flux"])]


def fit_at(points, t0, keys, bg, t1=None, clip=CLIP, prior_t0s=()):
    """Template amplitude at fixed t0 over `points`, with one offset per key and a
    background: 'none', 'linear', 'quad' or 'tail' (two fixed-index power laws and three
    fixed-timescale exponentials from t1, free amplitudes).

    Returns dict(A, sA, S, n, chi2r) or None. sA is scaled by sqrt(chi2_red) when > 1."""
    pts = [p for p in points if p["key"] in keys]
    if not pts:
        return None
    # earlier flares whose decay still reaches the fit range get their own free amplitude
    t_lo = min(p["mjd"] for p in pts)
    priors = [tp for tp in prior_t0s if tp < t0 - 1.0 and template(t_lo, tp) > 0.01]

    present = []

    def design(p):
        row = [template(p["mjd"], t0)]
        row += [template(p["mjd"], tp) for tp in priors]
        row += [1.0 if p["key"] == k else 0.0 for k in present]
        u = (p["mjd"] - t0) / 100.0
        if bg in ("linear", "quad"):
            row.append(u)
        if bg == "quad":
            row.append(u * u)
        if bg == "tail":
            row += [tail(p["mjd"], t1, ix) for ix in TAIL_INDICES]
            row += [math.exp(-(p["mjd"] - t1) / tau) for tau in TAIL_EXP_TAUS]
        return row

    for it in range(2):
        present[:] = sorted({p["key"] for p in pts})
        X = [design(p) for p in pts]
        y = [p["flux"] for p in pts]
        w = [1.0 / (p["err"] ** 2) for p in pts]
        npar = len(X[0])
        if len(pts) < npar + 3:
            return None
        res = wls(X, y, w)
        if res is None:
            return None
        beta, inv, chi2 = res
        dof = len(pts) - npar
        chi2r = chi2 / dof
        scale = max(1.0, math.sqrt(chi2r))
        if it == 0 and clip:
            keep = []
            for p, x, wi in zip(pts, X, w):
                r = p["flux"] - sum(xi * bi for xi, bi in zip(x, beta))
                if abs(r) * math.sqrt(wi) / scale <= clip:
                    keep.append(p)
            if len(keep) == len(pts):
                break
            pts = keep
            if not pts:
                return None
        else:
            break
    if inv[0][0] <= 0:
        return None
    sA = math.sqrt(inv[0][0]) * scale
    A = beta[0]
    return {"t0": round(t0, 3), "A": A, "sA": sA, "S": A / sA if sA > 0 else float("nan"),
            "n": len(pts), "chi2r": chi2r}


def keys_with(points, min_n):
    c = {}
    for p in points:
        c[p["key"]] = c.get(p["key"], 0) + 1
    return sorted(k for k, n in c.items() if n >= min_n)


def scan(points, keys, lo, hi, bg, t1=None, step=1.0, prior_t0s=()):
    rows = []
    t0 = lo
    while t0 <= hi + 1e-9:
        r = fit_at(points, t0, keys, bg, t1, prior_t0s=prior_t0s)
        if r is not None and math.isfinite(r["S"]):
            rows.append(r)
        t0 += step
    return rows


# ---- the frozen tests -----------------------------------------------------------

def flare1_check(epochs, filt, t1):
    pts = select(epochs, filt, t1 + F1_FIT[0], t1 + F1_FIT[1])
    pre = [p for p in pts if p["mjd"] < t1 - 60.0]
    keys = keys_with(pre, 3)
    rows = scan(pts, keys, t1 - F1_HALF, t1 + F1_HALF, "none")
    if not rows:
        return {"ok": False, "n": len(pts), "keys": keys}
    b = max(rows, key=lambda r: r["S"])
    return {"ok": b["S"] >= F1_S_MIN and b["A"] > 0, "best": b, "keys": keys}


def flare2_control(epochs, filt, t1):
    pts = select(epochs, filt, t1 + F2_FIT[0], t1 + F2_FIT[1])
    keys = keys_with(pts, 5)
    rows = scan(pts, keys, t1 + F2_T0[0], t1 + F2_T0[1], "tail", t1)
    if not rows:
        return {"ok": False, "n": len(pts), "keys": keys}
    b = max(rows, key=lambda r: r["S"])
    at_edge = (b["t0"] - (t1 + F2_T0[0]) < 2.0) or ((t1 + F2_T0[1]) - b["t0"] < 2.0)
    return {"ok": b["S"] >= F2_S_MIN and b["A"] > 0 and not at_edge, "best": b, "keys": keys,
            "t2": b["t0"], "A2": b["A"], "delta": b["t0"] - t1, "at_edge": at_edge}


def window(epochs, filt, center, half, A2, bg="linear", prior_t0s=()):
    lo, hi = center - half, center + half
    pts = select(epochs, filt, lo - SIDE_LEFT[0], hi + SIDE_RIGHT[1])
    left = [p for p in pts if p["mjd"] < lo - SIDE_LEFT[1]]
    right = [p for p in pts if p["mjd"] > hi + SIDE_RIGHT[0]]
    keys = keys_with(left + right, SIDE_MIN_KEY)
    nl = len([p for p in left if p["key"] in keys])
    nr = len([p for p in right if p["key"] in keys])
    nw = len([p for p in pts if p["key"] in keys and lo <= p["mjd"] <= hi + 50.0])
    out = {"center": round(center, 2), "lo": round(lo, 2), "hi": round(hi, 2), "bg": bg,
           "n_left": nl, "n_right": nr, "n_window": nw, "keys": keys}
    if nl < SIDE_MIN_EACH or nr < SIDE_MIN_EACH or nw < WIN_MIN_EPOCHS:
        out["outcome"] = "NOT_EVALUABLE"
        return out
    rows = scan(pts, keys, lo, hi, bg, prior_t0s=prior_t0s)
    if not rows:
        out["outcome"] = "NOT_EVALUABLE"
        return out
    b = max(rows, key=lambda r: r["S"])
    out["best"] = b
    out["best_R"] = b["A"] / A2
    out["max_R_upper3"] = max((r["A"] + 3.0 * r["sA"]) / A2 for r in rows)
    if b["S"] >= SEEN_S and out["best_R"] >= SEEN_R:
        out["outcome"] = "SEEN"
    elif out["max_R_upper3"] < ABSENT_TENTH:
        out["outcome"] = "ABSENT_TENTH"
    elif out["max_R_upper3"] < ABSENT_HALF:
        out["outcome"] = "ABSENT_HALF"
    else:
        out["outcome"] = "INCONCLUSIVE"
    out["scan"] = rows
    return out


def any_later(epochs, filt, start, end, A2, step=2.0, prior_t0s=()):
    """Secondary, not graded: a flare of any timing after `start`."""
    pts = select(epochs, filt, start - SIDE_LEFT[0], end + SIDE_RIGHT[1])
    best = None
    n5 = 0
    t0 = start
    rows = []
    while t0 <= end + 1e-9:
        w = window_pts = [p for p in pts if t0 - 200.0 <= p["mjd"] <= t0 + 300.0]
        side = [p for p in w if p["mjd"] < t0 - 50.0 or p["mjd"] > t0 + 150.0]
        keys = keys_with(side, SIDE_MIN_KEY)
        r = fit_at(window_pts, t0, keys, "linear", prior_t0s=prior_t0s)
        if r is not None and math.isfinite(r["S"]):
            r["R"] = r["A"] / A2
            rows.append(r)
            if r["S"] >= SEEN_S:
                n5 += 1
            if best is None or r["S"] > best["S"]:
                best = r
        t0 += step
    return {"start": start, "end": end, "best": best, "n_t0_S5": n5, "rows": rows}


def grade_target(epochs, target, filt="zg", data_end=None):
    t1 = target["t1"]
    res = {"name": target["name"], "filter": filt}
    if data_end is None:
        ms = [e["mjd"] for e in epochs if e["filter"] == filt]
        data_end = max(ms) if ms else t1
    res["data_end"] = data_end
    g1 = flare1_check(epochs, filt, t1)
    res["G1_flare1"] = g1
    c2 = flare2_control(epochs, filt, t1)
    res["G2_flare2"] = c2
    if not g1.get("ok") or not c2.get("ok"):
        res["outcome"] = "UNGRADABLE"
        return res
    t2, A2, D = c2["t2"], c2["A2"], c2["delta"]
    # gate G3: where TDECat (arXiv:2506.05476, Table 2) gives a separation (~300 d), the recovered
    # flare 2 must lie within DELTA_TOL of it, or we are not looking at the same bump.
    de = target.get("delta_expected")
    res["G3_timing"] = {"delta_expected": de, "delta": D,
                        "ok": de is None or abs(D - de) <= DELTA_TOL}
    if not res["G3_timing"]["ok"]:
        res["outcome"] = "UNGRADABLE"
        return res
    half = max(WIN_MIN, WIN_FRAC * D)
    wins = []
    for k in range(1, K_MAX + 1):
        c = t2 + k * D
        if c - half > data_end:
            break
        w = window(epochs, filt, c, half, A2, prior_t0s=(t2,))
        w["k"] = k
        wq = window(epochs, filt, c, half, A2, bg="quad", prior_t0s=(t2,))
        w["robust_quad"] = {kk: wq.get(kk) for kk in ("outcome", "best", "best_R", "max_R_upper3")}
        wins.append(w)
    res["windows"] = wins
    first = wins[0] if wins else {"outcome": "NOT_EVALUABLE"}
    mapping = {"SEEN": "RETURNED", "ABSENT_TENTH": "NO_RETURN_TENTH", "ABSENT_HALF": "NO_RETURN_HALF",
               "INCONCLUSIVE": "INCONCLUSIVE", "NOT_EVALUABLE": "NOT_EVALUABLE"}
    res["outcome"] = mapping[first["outcome"]]
    res["n_windows_evaluable"] = len([w for w in wins if w["outcome"] != "NOT_EVALUABLE"])
    res["n_windows_seen"] = len([w for w in wins if w["outcome"] == "SEEN"])
    res["n_windows_absent_half_or_better"] = len([w for w in wins if w["outcome"] in ("ABSENT_HALF", "ABSENT_TENTH")])
    res["any_later"] = any_later(epochs, filt, t2 + 0.5 * D, data_end - 100.0, A2, prior_t0s=(t2,))
    return res


def population(results):
    """results: graded g-band dicts for the four targets."""
    counts = {}
    for r in results:
        counts[r["outcome"]] = counts.get(r["outcome"], 0) + 1
    graded = [r for r in results if r["outcome"] not in ("UNGRADABLE", "NOT_EVALUABLE")]
    returned = [r["name"] for r in graded if r["outcome"] == "RETURNED"]
    if not graded:
        verdict = "NOT_GRADABLE"
    elif returned:
        verdict = "SOME_RETURNED"
    elif all(r["outcome"] in ("NO_RETURN_HALF", "NO_RETURN_TENTH") for r in graded):
        verdict = "NONE_RETURNED"
    else:
        verdict = "NONE_SEEN_SOME_INCONCLUSIVE"
    return {"counts": counts, "n_graded": len(graded), "returned": returned, "verdict": verdict}
