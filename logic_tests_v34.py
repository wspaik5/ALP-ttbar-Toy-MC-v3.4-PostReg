#!/usr/bin/env python3
"""Decision-logic tests for run_v34_prereg.py on synthetic inputs only (no simulation)."""
import os, sys, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_v34_prereg as V
X = V.X_GRID
res = []
def check(name, cond):
    res.append((name, bool(cond))); print(f"{'PASS' if cond else 'FAIL'}  {name}")

def agg_base(gapT=0.004, gapP=-0.016, r0=1.034, steps=0.003, r400=None, gapT50=0.003, gapP50=-0.011,
             m0T=0.004, m0P=-0.016, ulratio=1.004, rT=1.038, rTreg=1.0375):
    a = {}
    for arm in V.ARMS:
        for j, x in enumerate(X):
            a[(arm, x)] = dict(R_UL=r0 + steps * j, R_UL_reg=rTreg, UL_full_over_T=ulratio,
                               gap_T_ref0=0.0, gap_pos_ref0=0.0, gap_T_ref50=0.0, gap_pos_ref50=0.0)
    a[('M', 200)].update(gap_T_ref0=gapT, gap_pos_ref0=gapP, gap_T_ref50=gapT50, gap_pos_ref50=gapP50)
    a[('M0', 200)].update(gap_T_ref0=m0T, gap_pos_ref0=m0P)
    a[('M', 0)]['R_UL'] = r0
    if r400 is not None: a[('M', 400)]['R_UL'] = r400
    a[('T', 0)].update(R_UL=rT, R_UL_reg=rTreg)
    return a
G = dict(g0_passed=True, g1_passed=True, g2_passed=True, g3_passed=True)
st = lambda p: {q['id']: q['status'] for q in p}

p = V.evaluate_predictions(agg_base(), True, True); s = st(p)
check("pilot-like values -> all CONFIRMED, SUPPORTED", all(v == 'CONFIRMED' for v in s.values()) and V.overall_verdict(G, p) == 'SUPPORTED')
p = V.evaluate_predictions(agg_base(gapT=0.01), True, True); check("C1 tie 0.01 -> REFUTED", st(p)['C1'] == 'REFUTED')
p = V.evaluate_predictions(agg_base(gapT=0.01 - 1e-13), True, True); check("C1 0.01-1e-13 rounds to tie -> REFUTED", st(p)['C1'] == 'REFUTED')
p = V.evaluate_predictions(agg_base(gapT=0.0099), True, True); check("C1 0.0099 -> CONFIRMED", st(p)['C1'] == 'CONFIRMED')
p = V.evaluate_predictions(agg_base(gapP=-0.005), True, True); check("C2 tie -0.005 -> REFUTED, verdict NOT SUPPORTED", st(p)['C2'] == 'REFUTED' and V.overall_verdict(G, p) == 'NOT SUPPORTED')
p = V.evaluate_predictions(agg_base(r0=1.0), True, True); check("C3 R=1 -> REFUTED, verdict PARTIAL", st(p)['C3'] == 'REFUTED' and V.overall_verdict(G, p) == 'PARTIAL')
p = V.evaluate_predictions(agg_base(gapT=0.02), True, True); check("C1 refuted only -> PARTIAL", V.overall_verdict(G, p) == 'PARTIAL')
p = V.evaluate_predictions(agg_base(gapT=float('nan')), True, True); check("C1 non-finite -> NOT EVALUABLE, INDETERMINATE", st(p)['C1'] == 'NOT EVALUABLE' and V.overall_verdict(G, p) == 'INDETERMINATE')
p = V.evaluate_predictions(agg_base(steps=-0.0005), True, True); check("S2 step -0.0005 (tolerance) -> CONFIRMED", st(p)['S2'] == 'CONFIRMED')
p = V.evaluate_predictions(agg_base(steps=-0.0006), True, True); check("S2 step -0.0006 -> REFUTED", st(p)['S2'] == 'REFUTED')
p = V.evaluate_predictions(agg_base(r400=1.0), True, True); check("S3 R(400)=1 -> REFUTED", st(p)['S3'] == 'REFUTED')
p = V.evaluate_predictions(agg_base(gapP50=-0.004), True, True); check("S1 fails on gap_pos ref50", st(p)['S1'] == 'REFUTED')
p = V.evaluate_predictions(agg_base(m0T=0.011), True, True); check("S4 fails on M0 gap_T", st(p)['S4'] == 'REFUTED')
p = V.evaluate_predictions(agg_base(ulratio=1.02), True, True); check("D1 tie 1.02 -> REFUTED", st(p)['D1'] == 'REFUTED')
p = V.evaluate_predictions(agg_base(rT=1.0475, rTreg=1.0375), True, True); check("D2 |diff|=0.01 -> REFUTED", st(p)['D2'] == 'REFUTED')
p = V.evaluate_predictions(agg_base(), False, True); check("gate failed -> all NOT EVALUATED", all(v == 'NOT EVALUATED' for v in st(p).values()))
check("G0 failed -> verdict NOT EVALUATED", V.overall_verdict(dict(G, g0_passed=False), p).startswith('NOT EVALUATED'))
check("G2 failed -> verdict NOT EVALUATED", V.overall_verdict(dict(G, g2_passed=False), p).startswith('NOT EVALUATED'))
p = V.evaluate_predictions(agg_base(), True, False)
check("G3 failed -> predictions NOT EVALUABLE, verdict INDETERMINATE (G3)",
      all(v == 'NOT EVALUABLE' for v in st(p).values()) and 'G3' in V.overall_verdict(dict(G, g3_passed=False), p))

# G3 check on synthetic rows
def mk(n_at_ceiling_with_B, n_at_ceiling_B0=0):
    per = []
    for k, i in enumerate(V.SEEDS):
        rows = []
        for arm in V.ARMS:
            for x in X:
                t, B = 25.0, 0.0
                if arm == 'M' and x == 0 and k < n_at_ceiling_with_B: t, B = V.T_MAX, 1.0
                elif arm == 'M' and x == 0 and k < n_at_ceiling_with_B + n_at_ceiling_B0: t, B = V.T_MAX, 0.0
                rows.append(dict(arm=arm, x=x, t_full=t, B_full=B, t_pos=0.0, B_pos=0.0))
        per.append(dict(seed_i=i, rows=rows))
    return per
check("G3: 2 of 50 seeds (4%) at ceiling with B>0 -> PASS", V.g3_check(mk(2))[0])
check("G3: 3 of 50 seeds (6%) at ceiling with B>0 -> FAIL", not V.g3_check(mk(3))[0])
check("G3: ceiling with B=0 does not count", V.g3_check(mk(0, 10))[0])
n = sum(ok for _, ok in res); print(f"{n}/{len(res)} logic tests passed")
