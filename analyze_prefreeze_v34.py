#!/usr/bin/env python3
"""Analyse prefreeze_grid_scan_v34.json: best threshold on the dense grid and the
ceiling criterion for candidate grids (seeds i = 0-19, not registered seeds)."""
import json, numpy as np
d = json.load(open('prefreeze_grid_scan_v34.json'))
G = d['dense_grid']; REG = d['registered_grid']
tn = np.array([-1e9 if t is None else t for t in G])
rows = d['rows']
def best_on(row, grid_idx):
    lim = np.array(row['lim'])[grid_idx]
    k = grid_idx[int(np.argmin(lim))]
    return k, row['lim'][k], row['B'][k], row['S'][k]
idx_all = list(range(len(G)))
keys = sorted({(r['arm'], r['x'], r['tag']) for r in rows}, key=lambda k: (k[0], k[2], k[1]))
print("Dense grid (max 1000): best t per (arm, tag, x) over seeds 0-19")
print(f"{'arm':3s} {'tag':4s} {'x':>4s}  t_best min/median/max   B>0 at best   UL(dense)/UL(reg) mean")
summary = {}
for key in keys:
    rs = [r for r in rows if (r['arm'], r['x'], r['tag']) == key]
    reg_idx = [G.index(t) for t in REG]
    tb, Bb, ratio = [], [], []
    for r in rs:
        k, l, B, S = best_on(r, idx_all)
        k2, l2, _, _ = best_on(r, reg_idx)
        tb.append(tn[k]); Bb.append(B); ratio.append(l / l2)
    tb = np.array(tb)
    summary[key] = dict(tmax=float(tb.max()))
    print(f"{key[0]:3s} {key[2]:4s} {key[1]:4d}  {tb.min():6.1f} {np.median(tb):6.1f} {tb.max():6.1f}   "
          f"{sum(b > 0 for b in Bb):2d}/20        {np.mean(ratio):.4f} (min {np.min(ratio):.4f})")

print("\nCeiling criterion for grids REG + integers 26..U (step 1 to 80, then dense points <= U):")
for U in (30, 35, 40, 50, 60, 80, 100, 150, 200):
    gi = [j for j, t in enumerate(G) if t is None or t <= U]
    worst = 0.0; worst_key = None
    for key in keys:
        rs = [r for r in rows if (r['arm'], r['x'], r['tag']) == key]
        n = 0
        for r in rs:
            k, l, B, S = best_on(r, gi)
            if tn[k] == max(tn[gi]) and B > 0:
                n += 1
        if n / len(rs) > worst:
            worst, worst_key = n / len(rs), key
    print(f"U = {U:4d}: worst fraction at ceiling with B>0 = {worst:.2f} {worst_key if worst_key else ''}")
