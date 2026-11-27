# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""rptde-third-flares: forced PSF photometry on public ZTF difference images for the four
re-brightening TDEs of Yao et al. (2023), then the frozen grading in rpt_grade.py.

1. Ask IRSA (IBE) for every public ZTF science exposure covering each target since 2018-03.
2. Download a 50-arcsecond cutout of each difference image and its PSF (retries with backoff).
3. Fit the PSF at the fixed catalogue position -> difference flux in microJansky.
4. Grade each target (g band primary, r band secondary) and the population.

python job.py --data-dir /data --out-dir /out
"""
import argparse
import csv
import io
import json
import math
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import rpt_grade as G

IBE_SEARCH = "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci"
IBE_DATA = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci"
UA = {"User-Agent": "mv2-research-job/1.0 (public-data science job)"}
CUTOUT_ARCSEC = 50
QUALITY_INFOBITS_MAX = 33554432
QUALITY_MAGLIM_MIN = 19.5
QUALITY_SEEING_MAX = 4.0


def get(url, tries=6, timeout=120):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            last = e
            code = getattr(e, "code", None)
            if code in (403, 404):
                break
            time.sleep(min(60.0, 3.0 * (2 ** i)))
    raise last


def query_exposures(ra, dec):
    jd_min = G.ZTF_START + 2400000.5
    cols = "obsjd,filefracday,field,ccdid,qid,filtercode,imgtypecode,infobits,maglimit,seeing"
    url = f"{IBE_SEARCH}?POS={ra},{dec}&WHERE=obsjd%3E{jd_min}&COLUMNS={cols}&ct=csv"
    text = get(url, timeout=600).decode("utf-8", "replace")
    return list(csv.DictReader(io.StringIO(text))), url


def base_url(row):
    ffd = row["filefracday"].strip()
    y, md, frac = ffd[:4], ffd[4:8], ffd[8:]
    stem = (f"ztf_{ffd}_{int(row['field']):06d}_{row['filtercode'].strip()}_c{int(row['ccdid']):02d}"
            f"_{row['imgtypecode'].strip()}_q{int(row['qid'])}")
    return f"{IBE_DATA}/{y}/{md}/{frac}/{stem}", stem


def fetch(row, cache, ra, dec):
    burl, stem = base_url(row)
    dpath = os.path.join(cache, stem + "_diff_cut.fits")
    ppath = os.path.join(cache, stem + "_psf.fits")
    st = {"stem": stem}
    try:
        if not os.path.exists(dpath):
            b = get(f"{burl}_scimrefdiffimg.fits.fz?center={ra},{dec}&size={CUTOUT_ARCSEC}arcsec&gzip=false")
            with open(dpath, "wb") as fh:
                fh.write(b)
        if not os.path.exists(ppath):
            b = get(f"{burl}_diffimgpsf.fits")
            with open(ppath, "wb") as fh:
                fh.write(b)
        st["ok"] = True
    except Exception as e:  # noqa: BLE001
        st["ok"] = False
        st["error"] = f"{type(e).__name__}: {getattr(e, 'code', '')} {e}"[:200]
    return st, dpath, ppath


def psf_photometry(dpath, ppath, ra, dec):
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import shift as ndshift

    with fits.open(dpath) as hl:
        hdu = next(h for h in hl if h.data is not None and getattr(h.data, "ndim", 0) == 2)
        D = np.array(hdu.data, dtype=float)
        hdr = hdu.header
    with fits.open(ppath) as hl:
        P = np.array(next(h for h in hl if h.data is not None).data, dtype=float)
    magzp = float(hdr["MAGZP"])
    x, y = WCS(hdr).all_world2pix([[ra, dec]], 0)[0]
    ix, iy = int(round(x)), int(round(y))
    ph, pw = P.shape
    hy, hx = ph // 2, pw // 2
    if iy - hy < 0 or ix - hx < 0 or iy + hy + 1 > D.shape[0] or ix + hx + 1 > D.shape[1]:
        raise ValueError("target too close to cutout edge")
    P = P / P.sum()
    Ps = np.clip(ndshift(P, (y - iy, x - ix), order=3, mode="constant", cval=0.0), 0, None)
    Ps = Ps / Ps.sum()
    stamp = D[iy - hy: iy + hy + 1, ix - hx: ix + hx + 1]
    yy, xx = np.indices(D.shape)
    r = np.hypot(xx - x, yy - y)
    bkg_pix = D[(r >= 10) & np.isfinite(D)]
    if bkg_pix.size < 100:
        raise ValueError("too few background pixels")
    bkg = float(np.median(bkg_pix))
    sig = float(1.4826 * np.median(np.abs(bkg_pix - bkg)))
    good = np.isfinite(stamp)
    if Ps[~good].sum() > 0.10:
        raise ValueError("masked pixels under PSF")
    S = stamp - bkg
    den = float((Ps[good] ** 2).sum())
    fdn = float((Ps[good] * S[good]).sum()) / den
    edn = sig / math.sqrt(den)
    conv = 10.0 ** (-0.4 * (magzp - 23.9))
    return fdn * conv, edn * conv, magzp


def photometer_target(t, data_dir, workers):
    cache = os.path.join(data_dir, "ztf-rptde", t["name"])
    os.makedirs(cache, exist_ok=True)
    rows, qurl = query_exposures(t["ra"], t["dec"])
    sel, rej = [], {"filter": 0, "infobits": 0, "maglimit": 0, "seeing": 0}
    for r in rows:
        f = r["filtercode"].strip()
        if f not in ("zg", "zr"):
            rej["filter"] += 1
        elif int(float(r["infobits"] or 0)) >= QUALITY_INFOBITS_MAX:
            rej["infobits"] += 1
        elif float(r["maglimit"] or 0) < QUALITY_MAGLIM_MIN:
            rej["maglimit"] += 1
        elif float(r["seeing"] or 99) > QUALITY_SEEING_MAX:
            rej["seeing"] += 1
        else:
            sel.append(r)
    print(f"[{t['name']}] IBE rows {len(rows)}, selected {len(sel)}, rejected {rej}", flush=True)
    with ThreadPoolExecutor(max_workers=workers) as ex:
        got = list(ex.map(lambda r: fetch(r, cache, t["ra"], t["dec"]), sel))
    # one more pass for transient failures (IRSA 503s)
    retry = [i for i, (st, _, _) in enumerate(got) if not st["ok"]]
    if retry:
        time.sleep(120)
        for i in retry:
            got[i] = fetch(sel[i], cache, t["ra"], t["dec"])
    log = {"query": qurl, "n_rows": len(rows), "rejected": rej, "n_selected": len(sel),
           "fetch_fail": 0, "phot_fail": 0, "errors": {}}
    epochs, out = [], []
    for r, (st, dp, pp) in zip(sel, got):
        if not st["ok"]:
            log["fetch_fail"] += 1
            m = st["error"][:60]
            log["errors"][m] = log["errors"].get(m, 0) + 1
            continue
        try:
            fl, er, zp = psf_photometry(dp, pp, t["ra"], t["dec"])
        except Exception as e:  # noqa: BLE001
            log["phot_fail"] += 1
            m = f"phot {type(e).__name__}: {e}"[:60]
            log["errors"][m] = log["errors"].get(m, 0) + 1
            continue
        if not (math.isfinite(fl) and math.isfinite(er) and er > 0):
            log["phot_fail"] += 1
            continue
        mjd = float(r["obsjd"]) - 2400000.5
        f = r["filtercode"].strip()
        key = f"{int(r['field'])}_{int(r['ccdid'])}_{int(r['qid'])}_{f}"
        epochs.append({"mjd": mjd, "filter": f, "key": key, "flux": fl, "err": er})
        out.append([f"{mjd:.5f}", f, key, f"{fl:.4f}", f"{er:.4f}", f"{zp:.4f}",
                    r["maglimit"], r["seeing"], r["infobits"], st["stem"]])
    epochs.sort(key=lambda e: e["mjd"])
    out.sort(key=lambda x: float(x[0]))
    return epochs, out, log


def strip_scans(res):
    """Copy of a graded dict without the long per-t0 scans (those go to CSV)."""
    r = json.loads(json.dumps(res, default=float))
    for w in r.get("windows", []):
        w.pop("scan", None)
    if "any_later" in r:
        r["any_later"].pop("rows", None)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="/data")
    ap.add_argument("--out-dir", default="/out")
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    allres = {"targets": {}, "logs": {}}
    graded_g = []
    for t in G.TARGETS:
        tdir = os.path.join(a.out_dir, t["name"])
        os.makedirs(tdir, exist_ok=True)
        try:
            epochs, out, log = photometer_target(t, a.data_dir, a.workers)
        except Exception as e:  # noqa: BLE001
            print(f"[{t['name']}] FAILED: {e}", flush=True)
            allres["logs"][t["name"]] = {"error": str(e)[:300]}
            graded_g.append({"name": t["name"], "outcome": "UNGRADABLE"})
            continue
        allres["logs"][t["name"]] = log
        with open(os.path.join(tdir, "epochs.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["mjd", "filter", "key", "flux_ujy", "err_ujy", "magzp", "maglimit", "seeing", "infobits", "stem"])
            w.writerows(out)
        print(f"[{t['name']}] epochs {len(epochs)}; fetch_fail {log['fetch_fail']}; phot_fail {log['phot_fail']}", flush=True)
        per = {}
        for filt in ("zg", "zr"):
            res = G.grade_target(epochs, t, filt)
            per[filt] = strip_scans(res)
            for w_ in res.get("windows", []):
                with open(os.path.join(tdir, f"window_k{w_['k']:02d}_{filt}.csv"), "w", newline="") as fh:
                    cw = csv.writer(fh)
                    cw.writerow(["t0", "A_ujy", "sigma_A", "S", "n", "chi2r"])
                    for r in w_.get("scan", []):
                        cw.writerow([r["t0"], f"{r['A']:.4f}", f"{r['sA']:.4f}", f"{r['S']:.3f}", r["n"], f"{r['chi2r']:.3f}"])
            if "any_later" in res:
                with open(os.path.join(tdir, f"any_later_{filt}.csv"), "w", newline="") as fh:
                    cw = csv.writer(fh)
                    cw.writerow(["t0", "A_ujy", "sigma_A", "S", "R_vs_flare2", "n", "chi2r"])
                    for r in res["any_later"]["rows"]:
                        cw.writerow([r["t0"], f"{r['A']:.4f}", f"{r['sA']:.4f}", f"{r['S']:.3f}",
                                     f"{r['R']:.4f}", r["n"], f"{r['chi2r']:.3f}"])
            print(f"[{t['name']}] {filt}: {res['outcome']} G1 {res['G1_flare1'].get('ok')} "
                  f"G2 {res['G2_flare2'].get('ok')} t2 {res['G2_flare2'].get('t2')} "
                  f"A2 {res['G2_flare2'].get('A2')}", flush=True)
            if filt == "zg":
                graded_g.append(res)
        allres["targets"][t["name"]] = per
    allres["population_g"] = G.population(graded_g)
    with open(os.path.join(a.out_dir, "results.json"), "w") as fh:
        json.dump(allres, fh, indent=1, default=float)
    lines = ["# rptde-third-flares v0.1.0", "", f"population (g): {allres['population_g']}", ""]
    for name, per in allres["targets"].items():
        g = per["zg"]
        c2 = g.get("G2_flare2", {})
        w1 = (g.get("windows") or [{}])[0]
        lines.append(f"- {name}: {g['outcome']} | flare2 t2 {c2.get('t2')} A2 {c2.get('A2')} S {c2.get('best', {}).get('S')} | "
                     f"k=1 best_R {w1.get('best_R')} max_R_upper3 {w1.get('max_R_upper3')} | "
                     f"evaluable {g.get('n_windows_evaluable')} seen {g.get('n_windows_seen')} | r: {per['zr']['outcome']}")
    with open(os.path.join(a.out_dir, "summary.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
