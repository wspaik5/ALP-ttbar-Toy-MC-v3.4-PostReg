#!/usr/bin/env python3
"""v3.4 pre-freeze threshold-grid scan -- run BEFORE the v3.4 pre-registration is frozen.

Purpose: choose an extended threshold grid that passes a ceiling check, using seeds that are NOT used by the
registered analysis (registered seeds i = 50-99; this scan uses i = 0-19).

For every seed, arm (T, M, M0), overlay strength x and tag (full, lambda_pos) the scan
records, for each threshold t on a dense grid, the best toy UL proxy over the registered
mass windows at that t, with its S and B. Any candidate grid's result is then the
minimum over its thresholds, so many grids are compared from one run.

The registered code is unchanged; v32.scan_with_window is replaced in memory by a
vectorised equivalent that also returns the per-threshold table. On the registered grid
it is checked against the original function (relative 1e-9).
"""
import os, sys, json, time
import numpy as np
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_v33_prereg as R
from run_v33_prereg import v32, endcap_sim

SEEDS_PF = list(range(0, 20))
REG = tuple(v32.TGRID)
DENSE = (list(REG)
         + list(range(-4, 81, 1)) + list(range(82, 151, 2)) + list(range(155, 301, 5))
         + [350, 400, 500, 750, 1000])
DENSE = [None] + sorted({float(t) for t in DENSE if t is not None})
ARMS = ('T', 'M', 'M0')
_ORIG_SCAN = v32.scan_with_window
CAPTURE = []


def table_scan(sig, bkg, lam_sig, lam_conv):
    m = v32.M_ALP
    cands = [(np.ones(len(sig['z']), bool), np.ones(len(bkg['z']), bool))]
    for lo in np.linspace(0, 1.5 * m, 31):
        for hi in (3 * m + 0.01, np.inf):
            cands.append(((sig['m'] > lo) & (sig['m'] < hi), (bkg['m'] > lo) & (bkg['m'] < hi)))
    tnum = np.array([-np.inf if t is None else t for t in DENSE])
    nC, nT = len(cands), len(DENSE)
    S = np.empty((nC, nT)); B = np.empty((nC, nT))
    ls = np.where(np.isfinite(lam_sig), lam_sig, -np.inf)
    lc = np.where(np.isfinite(lam_conv), lam_conv, -np.inf)
    for j, (ms, mb) in enumerate(cands):
        for arr, lam, w, mask, out in ((S, ls, sig['w'], sig['base'] & ms, None),
                                       (B, lc, bkg['w'], bkg['base'] & mb, None)):
            l, ww = lam[mask], w[mask]
            o = np.argsort(l, kind='stable')
            l, ww = l[o], ww[o]
            pre = np.concatenate([[0.0], np.cumsum(ww)])
            idx = np.searchsorted(l, tnum, side='left')
            arr[j] = pre[-1] - pre[idx]
            arr[j, 0] = ww.sum()            # t = None: no threshold
    nup = np.maximum(3.0, 2.0 * np.sqrt(np.maximum(B, 0.0)))
    with np.errstate(divide='ignore'):
        lim = np.where(S > 0, nup / np.where(S > 0, S, 1.0), np.inf)
    jbest = np.argmin(lim, axis=0)          # first minimum = first candidate on ties
    cols = np.arange(nT)
    tab = dict(lim=lim[jbest, cols], S=S[jbest, cols], B=B[jbest, cols])
    CAPTURE.append(tab)
    # registered-grid best, for the equivalence check
    reg_idx = [DENSE.index(None if t is None else float(t)) for t in REG]
    k = reg_idx[int(np.argmin(tab['lim'][reg_idx]))]
    return dict(limit=float(tab['lim'][k]), t=DENSE[k], B=float(tab['B'][k]), S=float(tab['S'][k]))


def run_seed(i):
    t0 = time.time()
    ctx = R.make_context(i)
    out, check = [], []
    for arm in ARMS:
        for x in R.X_GRID:
            CAPTURE.clear()
            v32.scan_with_window = table_scan
            r = R.evaluate_arm(arm, ctx, x)
            tabs = list(CAPTURE)
            if i == SEEDS_PF[0]:            # equivalence check vs the original scan
                v32.scan_with_window = _ORIG_SCAN
                r0 = R.evaluate_arm(arm, ctx, x)
                for k in ('ul_full', 'ul_pos'):
                    check.append(abs(r[k] - r0[k]) / r0[k])
            v32.scan_with_window = _ORIG_SCAN
            for tag, tab in zip(('full', 'pos'), tabs):
                out.append(dict(seed_i=i, arm=arm, x=x, tag=tag,
                                lim=tab['lim'].tolist(), S=tab['S'].tolist(), B=tab['B'].tolist()))
    return dict(seed_i=i, rows=out, check=check, time_s=round(time.time() - t0, 1))


if __name__ == '__main__':
    t0 = time.time()
    seeds = SEEDS_PF if len(sys.argv) < 2 else [int(s) for s in sys.argv[1:]]
    with Pool(2) as p:
        res = p.map(run_seed, seeds)
    chk = [c for r in res for c in r['check']]
    print(f"equivalence vs original scan on registered grid (seed {SEEDS_PF[0]}): "
          f"max rel dev = {max(chk) if chk else float('nan'):.2e}")
    json.dump(dict(dense_grid=[None if t is None else t for t in DENSE],
                   registered_grid=[None if t is None else t for t in REG],
                   seeds=seeds, rows=[row for r in res for row in r['rows']],
                   equivalence_max_rel=max(chk) if chk else None,
                   runtime_s=round(time.time() - t0, 1)),
              open('prefreeze_grid_scan_v34.json', 'w'))
    print(f"done, {round(time.time() - t0, 1)} s")
