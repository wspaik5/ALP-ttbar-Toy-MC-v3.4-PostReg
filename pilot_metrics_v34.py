#!/usr/bin/env python3
"""Pilot metrics on pre-freeze seeds i = 0-19 for the candidate v3.4 grid
(None + integers -4..100). Reported in the pre-registration as a pilot."""
import json, numpy as np
d = json.load(open('prefreeze_grid_scan_v34.json'))
G = d['dense_grid']; REG = d['registered_grid']
def grid_idx(kind):
    if kind == 'reg':
        return [G.index(t) for t in REG]
    return [j for j, t in enumerate(G) if t is None or (t <= 100 and float(t).is_integer())]
R = {}
for r in d['rows']:
    R[(r['seed_i'], r['arm'], r['x'], r['tag'])] = r
seeds = d['seeds']; X = [0, 25, 50, 100, 200, 400]
def ul(s, arm, x, tag, gi):
    lim = np.array(R[(s, arm, x, tag)]['lim'])[gi]; return float(lim.min())
for kind in ('reg', 'v34'):
    gi = grid_idx(kind)
    print(f"\n=== grid {kind} ({len(gi)} thresholds) ===")
    for arm in ('T', 'M', 'M0'):
        Df = {x: np.mean([ul(s, arm, x, 'full', gi) / ul(s, arm, 0, 'full', gi) for s in seeds]) for x in X}
        Dp = {x: np.mean([ul(s, arm, x, 'pos', gi) / ul(s, arm, 0, 'pos', gi) for s in seeds]) for x in X}
        RU = {x: np.mean([ul(s, arm, x, 'pos', gi) / ul(s, arm, x, 'full', gi) for s in seeds]) for x in X}
        print(arm, 'D_full', ' '.join(f"{Df[x]:.4f}" for x in X))
        print(arm, 'D_pos ', ' '.join(f"{Dp[x]:.4f}" for x in X))
        print(arm, 'R_UL  ', ' '.join(f"{RU[x]:.4f}" for x in X))
    for arm in ('M', 'M0'):
        for ref in (0, 50):
            gT = np.mean([ul(s, arm, 200, 'full', gi)/ul(s, arm, ref, 'full', gi) - ul(s, 'T', 200, 'full', gi)/ul(s, 'T', ref, 'full', gi) for s in seeds])
            gP = np.mean([ul(s, arm, 200, 'full', gi)/ul(s, arm, ref, 'full', gi) - ul(s, arm, 200, 'pos', gi)/ul(s, arm, ref, 'pos', gi) for s in seeds])
            gT4 = np.mean([ul(s, arm, 400, 'full', gi)/ul(s, arm, ref, 'full', gi) - ul(s, 'T', 400, 'full', gi)/ul(s, 'T', ref, 'full', gi) for s in seeds])
            print(f"{arm} ref={ref}: D_full^{arm}-D_full^T (200) = {gT:+.4f}  (400) = {gT4:+.4f};  D_full^{arm}-D_pos (200) = {gP:+.4f}")
    gP = np.mean([ul(s, 'T', 200, 'full', gi)/ul(s, 'T', 0, 'full', gi) - ul(s, 'T', 200, 'pos', gi)/ul(s, 'T', 0, 'pos', gi) for s in seeds])
    print(f"T ref=0: D_full^T-D_pos (200) = {gP:+.4f}")

print("\n=== v34 grid: per-seed spread of the candidate core quantities (seeds 0-19) ===")
gi = grid_idx('v34')
def D(s, arm, x, tag, ref): return ul(s, arm, x, tag, gi) / ul(s, arm, ref, tag, gi)
for ref in (0, 50):
    for arm in ('M', 'M0'):
        a = np.array([D(s, arm, 200, 'full', ref) - D(s, 'T', 200, 'full', ref) for s in seeds])
        b = np.array([D(s, arm, 200, 'full', ref) - D(s, arm, 200, 'pos', ref) for s in seeds])
        print(f"ref={ref} {arm}: gap_T mean {a.mean():+.4f} sd {a.std(ddof=1):.4f} max {a.max():+.4f} | "
              f"gap_pos mean {b.mean():+.4f} sd {b.std(ddof=1):.4f} max {b.max():+.4f} n(gap_pos<0)={int((b<0).sum())}")
r0 = np.array([ul(s,'M',0,'pos',gi)/ul(s,'M',0,'full',gi) for s in seeds]); print(f"R_UL^M(0): mean {r0.mean():.4f} sd {r0.std(ddof=1):.4f} min {r0.min():.4f}")
RM = [np.mean([ul(s,'M',x,'pos',gi)/ul(s,'M',x,'full',gi) for s in seeds]) for x in X]
print("R_UL^M steps:", ' '.join(f"{RM[j+1]-RM[j]:+.4f}" for j in range(5)))
for x in (0, 50):
    a = np.array([ul(s,'M',x,'full',gi)/ul(s,'T',x,'full',gi) for s in seeds]); print(f"UL_full^M/UL_full^T at x={x}: mean {a.mean():.4f} sd {a.std(ddof=1):.4f}")
