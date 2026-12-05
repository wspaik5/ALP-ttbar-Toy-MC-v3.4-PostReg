#!/usr/bin/env python3
"""v3.4 Post-Registration PDF generator.

Measured-Quantity Fit Term on an Extended Threshold Grid -- results of the registered run.
Every number is read from the registered outputs (v34_prereg_results.json), the pre-freeze pilot
(prefreeze_grid_scan_v34.json, seeds 0-19), the reproduction run (reproduction/v34_prereg_results.json)
and the post-publication closure re-run (v34_postpub_closure_rerun.json).
"""

import os, sys, io, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT, TA_CENTER, TA_JUSTIFY
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle,
                                HRFlowable, KeepTogether, Image as RLImage)
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _DIR)

POST_DOI = '10.5281/zenodo.24827079'
PRE_DOI = '10.5281/zenodo.24772514'
V33_POST = '10.5281/zenodo.24750810'
V33_PRE = '10.5281/zenodo.24738080'
V32_POST = '10.5281/zenodo.24694717'
V32_PRE = '10.5281/zenodo.24650330'
DATE = '2026-12-05'
RUN_START = open(os.path.join(_DIR, 'registered_run_start_utc.txt')).read().strip()

D = json.load(open(os.path.join(_DIR, 'v34_prereg_results.json')))
AGG = D['aggregate']
GATES = D['gates']
PRED = {p['id']: p for p in D['predictions']}
VERDICT = D['overall_verdict']
XG = D['config']['x_grid']
NSEED = len(D['per_seed'])
RUNTIME = D['runtime_s']
CLR = json.load(open(os.path.join(_DIR, 'v34_postpub_closure_rerun.json')))
REPRO = json.load(open(os.path.join(_DIR, 'reproduction', 'v34_prereg_results.json')))


def A(arm, x):
    return AGG[f'arm={arm},x={x}']


ROWS = {(r['arm'], r['x'], o['seed_i']): r for o in D['per_seed'] for r in o['rows']}


def col(arm, x, key):
    return np.array([ROWS[(arm, x, s)][key] for s in range(50, 50 + NSEED)], float)


# ── reproduction check: every registered metric identical ──
def _cmp(a, b):
    ra = {(r['arm'], r['x'], o['seed_i']): r for o in a['per_seed'] for r in o['rows']}
    rb = {(r['arm'], r['x'], o['seed_i']): r for o in b['per_seed'] for r in o['rows']}
    keys = [k for k in next(iter(ra.values())) if k not in ('eq_dev',)]
    diff = 0
    for k, r in ra.items():
        for f in keys:
            u, v = r[f], rb[k][f]
            if not (u == v or (isinstance(u, float) and isinstance(v, float) and np.isnan(u) and np.isnan(v))):
                diff += 1
    same_pred = [p['status'] for p in a['predictions']] == [p['status'] for p in b['predictions']]
    return len(ra), diff, same_pred and a['overall_verdict'] == b['overall_verdict']


N_REPRO_ROWS, N_REPRO_DIFF, REPRO_SAME = _cmp(D, REPRO)

# ── pilot (pre-freeze seeds 0-19), recomputed exactly as in the pre-registration ──
PF = json.load(open(os.path.join(_DIR, 'prefreeze_grid_scan_v34.json')))
GD = PF['dense_grid']
PROWS = {(r['seed_i'], r['arm'], r['x'], r['tag']): r for r in PF['rows']}
PSEEDS = PF['seeds']
from run_v34_prereg import V34_GRID, T_MAX
IDX_V34 = [GD.index(None if t is None else float(t)) for t in V34_GRID]


def pul(s, arm, x, tag):
    lim = np.array(PROWS[(s, arm, x, tag)]['lim'])[IDX_V34]
    return float(lim.min())


def pmean(f):
    return float(np.mean([f(s) for s in PSEEDS]))


PIL = {
    'gT0': pmean(lambda s: pul(s, 'M', 200, 'full') / pul(s, 'M', 0, 'full') - pul(s, 'T', 200, 'full') / pul(s, 'T', 0, 'full')),
    'gP0': pmean(lambda s: pul(s, 'M', 200, 'full') / pul(s, 'M', 0, 'full') - pul(s, 'M', 200, 'pos') / pul(s, 'M', 0, 'pos')),
    'R0': pmean(lambda s: pul(s, 'M', 0, 'pos') / pul(s, 'M', 0, 'full')),
    'gT50': pmean(lambda s: pul(s, 'M', 200, 'full') / pul(s, 'M', 50, 'full') - pul(s, 'T', 200, 'full') / pul(s, 'T', 50, 'full')),
    'gP50': pmean(lambda s: pul(s, 'M', 200, 'full') / pul(s, 'M', 50, 'full') - pul(s, 'M', 200, 'pos') / pul(s, 'M', 50, 'pos')),
    'R400': pmean(lambda s: pul(s, 'M', 400, 'pos') / pul(s, 'M', 400, 'full')),
    'gT0M0': pmean(lambda s: pul(s, 'M0', 200, 'full') / pul(s, 'M0', 0, 'full') - pul(s, 'T', 200, 'full') / pul(s, 'T', 0, 'full')),
    'gP0M0': pmean(lambda s: pul(s, 'M0', 200, 'full') / pul(s, 'M0', 0, 'full') - pul(s, 'M0', 200, 'pos') / pul(s, 'M0', 0, 'pos')),
    'UT0': pmean(lambda s: pul(s, 'M', 0, 'full') / pul(s, 'T', 0, 'full')),
    'RT0': pmean(lambda s: pul(s, 'T', 0, 'pos') / pul(s, 'T', 0, 'full')),
}

# ── registered values used in the text ──
REG = {
    'gT0': A('M', 200)['gap_T_ref0'], 'gP0': A('M', 200)['gap_pos_ref0'], 'R0': A('M', 0)['R_UL'],
    'gT50': A('M', 200)['gap_T_ref50'], 'gP50': A('M', 200)['gap_pos_ref50'], 'R400': A('M', 400)['R_UL'],
    'gT0M0': A('M0', 200)['gap_T_ref0'], 'gP0M0': A('M0', 200)['gap_pos_ref0'],
    'UT0': A('M', 0)['UL_full_over_T'], 'RT0': A('T', 0)['R_UL'],
}
SD = {
    'gT0': A('M', 200)['gap_T_ref0_sd'], 'gP0': A('M', 200)['gap_pos_ref0_sd'], 'R0': A('M', 0)['R_UL_sd'],
    'gT50': A('M', 200)['gap_T_ref50_sd'], 'gP50': A('M', 200)['gap_pos_ref50_sd'], 'R400': A('M', 400)['R_UL_sd'],
    'gT0M0': A('M0', 200)['gap_T_ref0_sd'], 'gP0M0': A('M0', 200)['gap_pos_ref0_sd'],
    'UT0': A('M', 0)['UL_full_over_T_sd'], 'RT0': A('T', 0)['R_UL_sd'],
}
MAXDIFF = max(abs(REG[k] - PIL[k]) for k in REG)
RM_X = [A('M', x)['R_UL'] for x in XG]
RT_X = [A('T', x)['R_UL'] for x in XG]
RM0_X = [A('M0', x)['R_UL'] for x in XG]
STEPS = np.diff(RM_X)
D2 = A('T', 0)['R_UL'] - A('T', 0)['R_UL_reg']
REG_RM0 = A('M', 0)['R_UL_reg']
TMAX_SEEN = max(max(col(a, x, 't_full').max(), col(a, x, 't_pos').max()) for a in ('T', 'M', 'M0') for x in XG)
G3W = GATES['g3']['worst_fraction']


def tfull(arm, x):
    return col(arm, x, 't_full')


def nB(arm, x):
    return int((col(arm, x, 'B_full') > 0).sum())


# ── Fonts and styles (as in the pre-registration) ──
for name, path in [('DejaVu', '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'),
                   ('DejaVu-Bold', '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'),
                   ('DejaVu-Italic', '/usr/share/fonts/truetype/dejavu/DejaVuSans-Oblique.ttf')]:
    if os.path.exists(path):
        pdfmetrics.registerFont(TTFont(name, path))
FONT, FONTB, FONTI = 'DejaVu', 'DejaVu-Bold', 'DejaVu-Italic'
BLUE = HexColor('#2c5f8a'); GREY = HexColor('#888888'); LTGREY = HexColor('#dddddd')
WHITE = HexColor('#ffffff'); LTYELLOW = HexColor('#fff8e1'); LTGREEN = HexColor('#e8f5e9')

sTitle = ParagraphStyle('Title', fontName=FONTB, fontSize=16, leading=20, textColor=BLUE,
                        alignment=TA_CENTER, spaceAfter=4*mm)
sSubTitle = ParagraphStyle('SubTitle', fontName=FONT, fontSize=10, leading=13, textColor=GREY,
                           alignment=TA_CENTER, spaceAfter=6*mm)
sH1 = ParagraphStyle('H1', fontName=FONTB, fontSize=13, leading=16, textColor=BLUE,
                     spaceBefore=8*mm, spaceAfter=3*mm, keepWithNext=1)
sH2 = ParagraphStyle('H2', fontName=FONTB, fontSize=11, leading=14, textColor=BLUE,
                     spaceBefore=5*mm, spaceAfter=2*mm, keepWithNext=1)
sH3 = ParagraphStyle('H3', fontName=FONTB, fontSize=9.5, leading=12, textColor=BLUE,
                     spaceBefore=3*mm, spaceAfter=1.5*mm, keepWithNext=1)
sBody = ParagraphStyle('Body', fontName=FONT, fontSize=9, leading=12, alignment=TA_JUSTIFY,
                       spaceAfter=2*mm)
sEq = ParagraphStyle('Eq', fontName=FONT, fontSize=9, leading=13, alignment=TA_CENTER,
                     spaceBefore=1*mm, spaceAfter=2*mm)
sBullet = ParagraphStyle('Bullet', fontName=FONT, fontSize=9, leading=12, leftIndent=10*mm,
                         spaceAfter=1.5*mm, alignment=TA_JUSTIFY)
sCap = ParagraphStyle('Caption', fontName=FONTI, fontSize=8, leading=10, textColor=GREY,
                      spaceAfter=3*mm, alignment=TA_JUSTIFY)
sFooter = ParagraphStyle('Footer', fontName=FONTI, fontSize=7.5, leading=10, textColor=GREY,
                         alignment=TA_CENTER, spaceBefore=3*mm)
sBox = ParagraphStyle('Box', parent=sBody, backColor=LTYELLOW, borderPadding=4,
                      spaceBefore=2*mm, spaceAfter=4*mm)
sResult = ParagraphStyle('Result', parent=sBody, backColor=LTGREEN, borderPadding=4,
                         spaceBefore=2*mm, spaceAfter=4*mm)
sTH = ParagraphStyle('TH', fontName=FONTB, fontSize=8, leading=10, textColor=WHITE)
sTD = ParagraphStyle('TD', fontName=FONT, fontSize=8, leading=10, alignment=TA_CENTER)
sTDL = ParagraphStyle('TDL', fontName=FONT, fontSize=8, leading=10, alignment=TA_LEFT)
sTDB = ParagraphStyle('TDB', fontName=FONTB, fontSize=8, leading=10, alignment=TA_CENTER)

lp = "λ<sub>pos</sub>"
d3 = "Δχ<super>2</super><sub>3D</sub>"
dL = "Δχ<super>2</super><sub>L</sub>"
sz = "σ<sub>z</sub>"
szp = "σ<sub>z,PU</sub>"
Dp = "D<sub>pos</sub>"
RUL = "R<sub>UL</sub>"
DfM = "D<super>M</super><sub>full</sub>"
DfT = "D<super>T</super><sub>full</sub>"
DfM0 = "D<super>M0</super><sub>full</sub>"
RM = "R<super>M</super><sub>UL</sub>"
RT = "R<super>T</super><sub>UL</sub>"
f4 = lambda v: f"{v:.4f}"
s4 = lambda v: f"{v:+.4f}".replace('-', '−')


def P(t, s=sBody):
    return Paragraph(t, s)


def H(cells):
    return [P(c, sTH) for c in cells]


def table(header, rows, widths):
    t = Table([header] + rows, colWidths=widths, repeatRows=1)
    t.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), BLUE),
        ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
        ('GRID', (0, 0), (-1, -1), 0.4, LTGREY),
        ('ROWBACKGROUNDS', (0, 1), (-1, -1), [WHITE, HexColor('#f7f9fc')]),
        ('TOPPADDING', (0, 0), (-1, -1), 2), ('BOTTOMPADDING', (0, 0), (-1, -1), 2),
    ]))
    return t


# ── Figure 1 ──
def fig_results():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), dpi=200)
    cols = {'T': '#7b4fa0', 'M': '#1f6fb4', 'M0': '#d0611a'}
    xi = np.arange(len(XG))
    ax = axes[0]
    for arm in ('T', 'M', 'M0'):
        m = [A(arm, x)['R_UL'] for x in XG]; s = [A(arm, x)['R_UL_sd'] for x in XG]
        ax.errorbar(xi, m, yerr=s, marker='o', ms=3.5, lw=1.5, capsize=2, color=cols[arm],
                    label=f'arm {arm}, v3.4 grid')
    ax.plot(xi, [A('M', x)['R_UL_reg'] for x in XG], ':', marker='s', ms=3, lw=1.1, color=cols['M'],
            label='arm M, registered grid')
    ax.axhline(1.0, color='#888888', lw=0.8)
    ax.set_xticks(xi); ax.set_xticklabels([str(x) for x in XG], fontsize=6.5)
    ax.tick_params(labelsize=6.5)
    ax.set_xlabel(r'$x = s\cdot\mu_\mathrm{PU}$', fontsize=8)
    ax.set_ylabel(r'$R_\mathrm{UL} = \mathrm{UL}_\mathrm{pos}/\mathrm{UL}_\mathrm{full}$', fontsize=8)
    ax.set_title('(a) toy UL-proxy ratio, seeds 50–99', fontsize=8, loc='left')
    ax.legend(fontsize=6, frameon=False, loc='lower right')

    ax = axes[1]
    for key, lab, c, ls in (('D_full_ref0', r'$D^\mathrm{M}_\mathrm{full}$', cols['M'], '-'),
                            ('D_pos_ref0', r'$D_\mathrm{pos}$', '#2a9d5c', '--')):
        ax.plot(xi, [A('M', x)[key] for x in XG], ls, marker='o', ms=3.5, lw=1.5, color=c, label=lab)
    ax.plot(xi, [A('T', x)['D_full_ref0'] for x in XG], '-', marker='^', ms=3.5, lw=1.2, color=cols['T'],
            label=r'$D^\mathrm{T}_\mathrm{full}$')
    ax.set_xticks(xi); ax.set_xticklabels([str(x) for x in XG], fontsize=6.5)
    ax.tick_params(labelsize=6.5)
    ax.set_xlabel(r'$x = s\cdot\mu_\mathrm{PU}$', fontsize=8)
    ax.set_ylabel(r'$D(x) = \mathrm{UL}(x)/\mathrm{UL}(0)$', fontsize=8)
    ax.set_title('(b) relative degradation, reference x = 0', fontsize=8, loc='left')
    ax.legend(fontsize=6.5, frameon=False, loc='upper left')
    fig.tight_layout()
    buf = io.BytesIO(); fig.savefig(buf, format='png'); plt.close(fig); buf.seek(0)
    return buf


OUT_PDF = os.path.join(_DIR, 'ALP-ttbar_Toy-MC_v3.4_Post-Registration_Measured-Quantity-Fit-Term-'
                       f'on-an-Extended-Threshold-Grid_Results_{DATE}.pdf')
doc = SimpleDocTemplate(OUT_PDF, pagesize=A4, leftMargin=20*mm, rightMargin=20*mm,
                        topMargin=18*mm, bottomMargin=18*mm,
                        title='ALP-ttbar Toy MC v3.4 Post-Registration', author='W. S. Paik')
S = []
S.append(P("ALP → e<super>+</super>e<super>−</super> Toy MC v3.4 — Post-Registration", sTitle))
S.append(P("Measured-Quantity Fit Term on an Extended Threshold Grid — Results",
           ParagraphStyle('SubMain', parent=sSubTitle, fontSize=11, textColor=BLUE)))
S.append(P(f"W. S. Paik (Independent Researcher, Auckland, New Zealand)&nbsp;&nbsp;|&nbsp;&nbsp;"
           f"DOI: {POST_DOI}&nbsp;&nbsp;|&nbsp;&nbsp;{DATE}<br/>"
           f"Pre-registration: DOI {PRE_DOI}", sSubTitle))
S.append(HRFlowable(width="100%", thickness=0.5, color=GREY))
S.append(Spacer(1, 4*mm))

# ── 1. Abstract ──
S.append(P("1. Abstract", sH1))
S.append(P(
    f"v3.4 (pre-registration DOI {PRE_DOI}) repeated the v3.3 test of whether the v3.2 result — the "
    f"full material tag degrading less than {lp}-only trimming under a toy pile-up overlay — depended on a "
    f"truth-based longitudinal fit term {dL}. Only the threshold grid changed: λ from −4 to 80 in steps of 1 "
    f"and 82 to 100 in steps of 2, with a pre-registered ceiling check (gate G3) and a stated reference "
    f"point (x = 0, with x = 50 as a second reference). The registered run used seeds i = 50–99 and was "
    f"started about two hours after the GitHub commit of the pre-registration, from files identical to the published archive."))
S.append(P(
    f"<b>Registered verdict: {VERDICT}.</b> All four gates passed (G0 identity; G1 archived v3.2 closure; "
    f"G2 scan equivalence, maximum relative deviation {GATES['g2']['max_rel_deviation']:.1e}; G3 ceiling, "
    f"{G3W:.0%} of seeds at λ = 100 in the worst case) and all nine predictions were confirmed. With the "
    f"fit term computed from the measured, pile-up-smeared position, {DfM}(200) − {DfT}(200) = "
    f"{s4(REG['gT0'])} ± {SD['gT0']:.4f} (C1: &lt; +0.01), {DfM}(200) − {Dp}(200) = {s4(REG['gP0'])} ± "
    f"{SD['gP0']:.4f} (C2: &lt; −0.005) and {RM}(0) = {f4(REG['R0'])} ± {SD['R0']:.4f} (C3: &gt; 1); "
    f"means ± seed SD over {NSEED} seeds.", sResult))
S.append(P(
    f"The predictions were written after a pilot on pre-freeze seeds 0–19, and every registered value "
    f"lies within {MAXDIFF:.4f} of its pilot value. The result is therefore a replication on independent "
    f"seeds of the same toy, decided by fixed rules, not the confirmation of a prediction made without "
    f"data. Under the v3.4 toy protocol the v3.2 ordering was reproduced with the measured longitudinal "
    f"input, and the v3.3 grid ceiling materially affected its x = 0 comparison: on the registered grid "
    f"the same seeds give {RM}(0) = {f4(REG_RM0)}, the v3.3 value, while on the v3.4 grid the arm-M "
    f"best cut at x = 0 is λ = {tfull('M', 0).min():.0f}–{tfull('M', 0).max():.0f}. This does not show that "
    f"the v3.3 verdict was wrong under the v3.3 protocol, and nothing here is calibrated to a real "
    f"detector. A second execution from a fresh copy of the published archive gave byte-identical per-seed and scorecard CSV files, and a results JSON identical except for timing fields."))

# ── 2. Execution and integrity ──
S.append(P("2. Execution and Integrity", sH1))
S.append(P(
    f"The pre-registration was published on Zenodo (DOI {PRE_DOI}); the record lists 2026-12-03 as its "
    f"publication date, and the exact moment of publication is not separately recorded in the archive. Its PDF "
    f"and code were committed to GitHub on 2026-12-04 at 09:32:32 UTC (22:32:32 NZDT, per the commit record). "
    f"The registered run started at {RUN_START.replace('T', ' ').replace('Z', ' UTC')}, about two hours "
    f"after that commit, from a working "
    f"directory whose 24 files were MD5-identical to the files in the published archive "
    f"(ALP-ttbar_Toy-MC_v3.4_Pre-Registration_Zenodo_2026-12-03.zip, MD5 d7d548bb…). The runner verified "
    f"the MD5 of the three frozen modules (unchanged since v3.0), the v3.2 and v3.3 modules and the "
    f"archived v3.2 per-seed reference before running. Run time {RUNTIME:.0f} s on 2 cores."))
g0, g1, g2, g3 = GATES['g0'], GATES['g1'], GATES['g2'], GATES['g3']
G0N = len(g0['mismatches']) if isinstance(g0['mismatches'], (list, tuple)) else g0['mismatches']
for t in [
    f"• <b>G0 (identity).</b> PASS: arm I equalled arm T for all {g0['n_seeds']} seeds and all x "
    f"({G0N} mismatches).",
    f"• <b>G1 (archived v3.2 closure).</b> PASS: arm T reproduced all {g1['n_reference_rows']} archived "
    f"v3.2 rows (maximum relative deviation {g1['max_rel_deviation']:g}; mean {RT}(0) = "
    f"{g1['mean_r_ul0_T']:.4f} on the registered grid).",
    f"• <b>G2 (scan equivalence).</b> PASS: over {g2['n_rows']} seed × arm × x rows the vectorised scan "
    f"matched the original v3.2 scan on the registered grid to a relative {g2['max_rel_deviation']:.1e}, "
    f"with identical best-cut thresholds.",
    f"• <b>G3 (ceiling).</b> PASS: for every arm, x and tag the fraction of seeds with the best cut at "
    f"λ = {g3['t_max']:.0f} and B &gt; 0 was {G3W:.2f} (limit {g3['limit']:.2f}). The largest best cut "
    f"anywhere was λ = {TMAX_SEEN:.0f}.",
]:
    S.append(P(t, sBullet))
S.append(P(
    f"<b>Reproduction.</b> The runner was executed a second time from a fresh unzip of the published "
    f"archive. All {N_REPRO_ROWS} per-seed rows were identical field by field ({N_REPRO_DIFF} "
    f"differences, the floating-point scan-equivalence residual excluded), and the prediction statuses "
    f"and verdict were {'identical' if REPRO_SAME else 'NOT identical'}."))
S.append(P(
    f"<b>Disclosures.</b> (i) Before the registered run the closure mode (--closure, gates G0 and G1 only) "
    f"was run once to check the environment. It reproduced the pre-freeze result (G0 and G1 PASS, "
    f"{CLR['g1']['n_reference_rows']} rows, maximum deviation {CLR['g1']['max_rel_deviation']:g}). This mode "
    f"writes v34_prefreeze_closure.json; the archived file was restored from the published archive, and the "
    f"re-run output is kept as v34_postpub_closure_rerun.json (identical apart from the run time). "
    f"(ii) There were no deviations from the registered design, metrics, margins or verdict rule. "
    f"(iii) The descriptive quantities in Section 6 were not pre-registered and are marked as such."))

# ── 3. Scorecard ──
obs = {
    'G0': f"{G0N} mismatches", 'G1': f"max dev. {g1['max_rel_deviation']:g}",
    'G2': f"max dev. {g2['max_rel_deviation']:.1e}", 'G3': f"worst fraction {G3W:.2f}",
    'C1': s4(REG['gT0']), 'C2': s4(REG['gP0']), 'C3': f4(REG['R0']),
    'S1': f"{s4(REG['gT50'])}; {s4(REG['gP50'])}",
    'S2': f"smallest step {s4(STEPS.min())}",
    'S3': f4(REG['R400']),
    'S4': f"{s4(REG['gT0M0'])}; {s4(REG['gP0M0'])}",
    'D1': f4(REG['UT0']),
    'D2': f"|{s4(D2)}|",
}
crit = {
    'G0': "arm I equals arm T exactly", 'G1': "500 archived v3.2 rows, relative 10<super>−9</super>",
    'G2': "relative ≤ 10<super>−9</super>, identical thresholds",
    'G3': "best cut at λ = 100 with B &gt; 0 in ≤ 5% of seeds",
    'C1': f"mean[{DfM}(200) − {DfT}(200)] &lt; +0.01 (one-sided; ref. x = 0)",
    'C2': f"mean[{DfM}(200) − {Dp}(200)] &lt; −0.005 (ref. x = 0)",
    'C3': f"mean {RM}(0) &gt; 1",
    'S1': "C1 and C2 with ref. x = 50",
    'S2': f"{RM} steps in x ≥ −0.0005",
    'S3': f"mean {RM}(400) &gt; 1",
    'S4': "C1 and C2 in arm M0",
    'D1': "mean[UL<super>M</super><sub>full</sub>(0) / UL<super>T</super><sub>full</sub>(0)] &lt; 1.02",
    'D2': f"|{RT}(0) v3.4 grid − registered grid| &lt; 0.01",
}
tier = {'G0': 'Gate', 'G1': 'Gate', 'G2': 'Gate', 'G3': 'Gate'}
tier.update({k: PRED[k]['tier'] for k in PRED})
stat = {g: ('PASS' if GATES[f'{g.lower()}_passed'] else 'FAIL') for g in ('G0', 'G1', 'G2', 'G3')}
stat.update({k: PRED[k]['status'] for k in PRED})
sc = [[P(k, sTDB), P(tier[k], sTD), P(crit[k], sTDL), P(obs[k], sTD), P(stat[k], sTDB)]
      for k in ['G0', 'G1', 'G2', 'G3', 'C1', 'C2', 'C3', 'S1', 'S2', 'S3', 'S4', 'D1', 'D2']]
S.append(KeepTogether([
    P("3. Prediction Scorecard", sH1),
    table(H(["ID", "Tier", "Registered criterion", "Observed (mean)", "Status"]), sc,
          [11*mm, 20*mm, 71*mm, 36*mm, 26*mm]),
    P(f"Table 1. Scorecard of the registered run (seeds 50–99). Overall verdict: <b>{VERDICT}</b> "
      f"(C1, C2 and C3 confirmed). For S1 and S4 the two values are the C1 and C2 quantities; for S2 the "
      f"smallest of the five steps of {RM}(x). Margins were compared after rounding to 10 decimals; no "
      f"observed value was within 0.003 of a margin.", sCap)]))

# ── 4. Results ──
S.append(P("4. Results of the Registered Run", sH1))
S.append(P("4.1 Metrics by arm and overlay strength", sH2))
body = []
for x in XG:
    body.append([P(str(x), sTDB)] + [P(v, sTD) for v in (
        f4(A('T', x)['R_UL']), f4(A('M', x)['R_UL']), f4(A('M0', x)['R_UL']),
        f4(A('M', x)['D_full_ref0']), f4(A('T', x)['D_full_ref0']), f4(A('M', x)['D_pos_ref0']),
        s4(A('M', x)['gap_T_ref0']), s4(A('M', x)['gap_pos_ref0']))])
S.append(table(H(["x", RT, RM, "R<super>M0</super><sub>UL</sub>", DfM, DfT, Dp,
                  "gap<sub>T</sub><super>M</super>", "gap<sub>pos</sub><super>M</super>"]), body,
               [12*mm] + [18.5*mm]*8))
S.append(P(
    f"Table 2. Means over {NSEED} seeds on the v3.4 grid; degradation ratios with reference x = 0. "
    f"gap<sub>T</sub> = {DfM} − {DfT} (truth-input contrast) and gap<sub>pos</sub> = {DfM} − {Dp} "
    f"(method contrast) are per-seed differences. Seed SDs are in the results JSON; at x = 200 they are "
    f"{SD['gT0']:.4f} and {SD['gP0']:.4f}.", sCap))
S.append(P(
    f"The measured fit term costs the full tag {(REG['UT0'] - 1) * 100:.2f}% in the UL proxy at x = 0 "
    f"(D1). Under the overlay the full tag degrades almost exactly as in arm T: at x = 200 {DfM} = "
    f"{f4(A('M', 200)['D_full_ref0'])} against {DfT} = {f4(A('T', 200)['D_full_ref0'])}, while {lp} "
    f"degrades to {f4(A('M', 200)['D_pos_ref0'])}. {RM} rises at every step, from {f4(RM_X[0])} at x = 0 "
    f"to {f4(RM_X[-1])} at x = 400; {RT} rises from {f4(RT_X[0])} to {f4(RT_X[-1])}. In absolute terms "
    f"the {lp}-only tag never catches up within the overlay range."))

S.append(RLImage(fig_results(), width=165*mm, height=165*mm * 2.9 / 7.2))
S.append(P(
    f"Figure 1. Registered run, seeds 50–99. (a) {RUL}(x) on the v3.4 grid for arms T, M and M0 (error "
    f"bars: seed SD), and for arm M on the registered grid (dotted), which reproduces the v3.3 collapse at "
    f"x = 0 ({f4(REG_RM0)}). (b) Relative degradation with reference x = 0: {DfM} (solid) tracks {DfT} "
    f"(triangles), and both stay below {Dp} (dashed).", sCap))

S.append(P("4.2 What the extended grid changed", sH2))
tb = []
for arm in ('T', 'M', 'M0'):
    tb.append([P(arm, sTDB)] + [P(f"{np.median(tfull(arm, x)):.0f} ({tfull(arm, x).min():.0f}–"
                                  f"{tfull(arm, x).max():.0f})", sTD) for x in XG])
S.append(table(H(["Arm"] + [f"x = {x}" for x in XG]), tb, [16*mm] + [24*mm]*6))
S.append(P(
    f"Table 3. Best full-tag threshold on the v3.4 grid, median (range) over seeds 50–99. The best {lp} "
    f"cut was λ = 0 in every case.", sCap))
S.append(P(
    f"In arms M and M0 the best full-tag cut exceeds the v3.3 maximum of 25 in every seed at x = 0 and in some seeds at x = 25; at x = 0 "
    f"it is {tfull('M', 0).min():.0f}–{tfull('M', 0).max():.0f} in every seed, and background remains in "
    f"{nB('M', 0)} of {NSEED} seeds with mean B = {col('M', 0, 'B_full').mean():.2f} (v3.3, registered "
    f"grid: cut at 25 in 50/50 seeds, mean B = 6.21). The arm-M x = 0 UL proxy on the v3.4 grid is "
    f"{np.mean(col('M', 0, 'ul_full') / col('M', 0, 'reg_ul_full')):.4f} times its registered-grid value. "
    f"For arm T the change is small: {RT}(0) moves by {s4(D2)} (D2), so the finer grid by itself does "
    f"not alter the control. The largest effect is at the arm-M reference point x = 0, where v3.3 located "
    f"the flaw. At x = 25 the extended grid also moves the arm-M best cut above the old ceiling in "
    f"{int((tfull('M', 25) > 25).sum())} of {NSEED} seeds (arm M0: {int((tfull('M0', 25) > 25).sum())}), and the "
    f"full-tag UL proxy there is on average {np.mean(col('M', 25, 'ul_full') / col('M', 25, 'reg_ul_full')):.4f} "
    f"times its registered-grid value (about {100*(1-np.mean(col('M', 25, 'ul_full') / col('M', 25, 'reg_ul_full'))):.1f}% lower). "
    f"For x ≥ 50 and for arm T the change is under 1% on average (single seeds can differ more, up to about 1.3% in arm M at x = 200)."))

S.append(P("4.3 Replication of the pilot", sH2))
lab = {
    'gT0': f"{DfM}(200) − {DfT}(200), ref. x = 0", 'gP0': f"{DfM}(200) − {Dp}(200), ref. x = 0",
    'R0': f"{RM}(0)", 'gT50': f"{DfM}(200) − {DfT}(200), ref. x = 50",
    'gP50': f"{DfM}(200) − {Dp}(200), ref. x = 50", 'R400': f"{RM}(400)",
    'gT0M0': f"{DfM0}(200) − {DfT}(200), ref. x = 0", 'gP0M0': f"{DfM0}(200) − {Dp}(200), ref. x = 0",
    'UT0': "UL<super>M</super><sub>full</sub>(0) / UL<super>T</super><sub>full</sub>(0)", 'RT0': f"{RT}(0)",
}
fmt = {k: (f4 if k in ('R0', 'R400', 'UT0', 'RT0') else s4) for k in lab}
rp = [[P(lab[k], sTDL), P(fmt[k](PIL[k]), sTD), P(f"{fmt[k](REG[k])} ± {SD[k]:.4f}", sTD),
       P(s4(REG[k] - PIL[k]), sTD)] for k in lab]
S.append(table(H(["Quantity", "pilot (seeds 0–19)", "registered (50–99), ± seed SD", "difference"]), rp,
               [70*mm, 28*mm, 40*mm, 22*mm]))
S.append(P(
    f"Table 4. Pilot values as disclosed in the pre-registration (Table 3 there), recomputed from the archived "
    f"scan, against the registered run. The largest difference is {MAXDIFF:.4f}, below one seed SD in "
    f"every row.", sCap))

# ── 5. Interpretation ──
S.append(P("5. Interpretation", sH1))
S.append(P(
    f"The pre-registered interpretation map assigns to C1 ✓, C2 ✓, C3 ✓ the reading: <i>the v3.2 ordering "
    f"was reproduced with the measured longitudinal input under the v3.4 toy protocol; the v3.3 grid "
    f"ceiling materially affected its x = 0 comparison.</i> This is the registered conclusion. In plain "
    f"terms: in this toy, once the threshold scan can reach the cut that the measured fit term needs at "
    f"x = 0, computing {dL} from the measured position changes the full tag's relative degradation by less "
    f"than half a percent of its x = 0 value at x = 200, the full tag still degrades about "
    f"{abs(REG['gP0']) * 100:.1f}% (of the x = 0 value) less than the {lp}-only tag, and it keeps the lower UL "
    f"proxy at every overlay strength.", sBox))
S.append(P("What this does and does not establish:", sBody))
for t in [
    f"• It answers the question v3.3 could not: within the toy, the v3.2 robustness ordering did not "
    f"depend on the truth-based input to the longitudinal fit term. The truth input made a difference of "
    f"{s4(REG['gT0'])} at x = 200, against a margin of 0.01.",
    "• It does not make the v3.3 verdict wrong. v3.3 tested its registered predictions on its registered "
    "grid and reported NOT SUPPORTED correctly under that protocol; v3.4 shows why that protocol could not "
    "answer the question it was meant to answer.",
    "• It is a replication, not an independent prediction. The grid, margins and predictions were set "
    "after the pilot; the value of the registered run is that seeds which played no part in those choices "
    "reproduced the pilot under fixed decision rules.",
    "• The transverse component of the fit term still uses generated track directions, the overlay is "
    "the uncalibrated v3.2 overlay without fake vertices, and x is a toy label. No statement about LHCb, "
    "CMS or any other detector follows from the verdict.",
]:
    S.append(P(t, sBullet))

# ── 6. Descriptive observations (not pre-registered) ──
S.append(P("6. Descriptive Observations (Not Pre-Registered)", sH1))
S.append(P(
    "The quantities below were recorded by the registered runner but are not part of any prediction. They "
    "do not depend on the threshold grid and equal the v3.3 values for the same seeds.", sBox))
for t in [
    f"• <b>Removal-set overlap.</b> The share of the {lp} upper-tail removal set also removed by the full "
    f"tag is {col('M', 0, 'overlap').mean() * 100:.1f}% at x = 0 and {col('M', 400, 'overlap').mean() * 100:.1f}% "
    f"at x = 400 in arm M, against {col('T', 0, 'overlap').mean() * 100:.1f}% and "
    f"{col('T', 400, 'overlap').mean() * 100:.1f}% in arm T. With measured input the two channels remove "
    f"more of the same vertices, so the independent information suggested by the truth-based toy is "
    f"smaller.",
    f"• <b>Conversion {d3} median.</b> The median {d3} of base conversions falls with x in every arm "
    f"(arm T {col('T', 0, 'dchi2_median').mean():.2f} → {col('T', 400, 'dchi2_median').mean():.2f}; arm M "
    f"{col('M', 0, 'dchi2_median').mean():.2f} → {col('M', 400, 'dchi2_median').mean():.2f}; arm M0 "
    f"{col('M0', 0, 'dchi2_median').mean():.2f} → {col('M0', 400, 'dchi2_median').mean():.2f}), as in v3.2 and "
    f"v3.3. The normalisation explanation (pull normalised by {szp}) remains untested.",
    f"• <b>Arm M0.</b> Without the ad hoc fit noise the full tag degrades slightly less than in arm M "
    f"(gap<sub>T</sub> {s4(REG['gT0M0'])} against {s4(REG['gT0'])}), and {RUL} at x = 400 is "
    f"{f4(RM0_X[-1])} against {f4(RM_X[-1])}. The result does not rest on that noise term.",
]:
    S.append(P(t, sBullet))

# ── 7. Clarification of the pre-registration text ──
S.append(P("7. Clarification of the Pre-Registration Text", sH1))
S.append(P(
    f"The pre-registration abstract describes the pilot as having been obtained \"with the binding "
    f"removed\". The design does not guarantee this: gate G3 allows up to 2 of 50 seeds at the ceiling "
    f"with background left. The precise statement is that in the pilot the best cut never exceeded "
    f"λ = 29, and in the registered run it never exceeded λ = {TMAX_SEEN:.0f}, so no seed reached the "
    f"ceiling of 100 in either. The statement held for the data, as a property of the data rather than "
    f"of the design. The wording does not affect any prediction, margin or decision rule, and the "
    f"published pre-registration is unchanged."))

# ── 8. Future directions ──
S.append(P("8. Future Directions", sH1))
S.append(P("8.1 New Directions from v3.4", sH2))
for t in [
    "• <b>Predictions without a pilot on the same quantity.</b> v3.4 had to set its predictions after a "
    "pilot because the grid scan produced the predicted quantities. A later study should freeze its "
    "predictions before any run of the quantities they test, for example by choosing the grid from arm T "
    "alone or from a separate quantity, so that a confirmation is a test rather than a replication.",
    f"• <b>Combined discriminator with the measured fit term.</b> With measured input the removal sets "
    f"overlap {col('M', 0, 'overlap').mean() * 100:.0f}–{col('M', 400, 'overlap').mean() * 100:.0f}% "
    f"(Section 6). A union or weighted discriminator should be tested with the measured term and the v3.4 "
    f"grid, not with the truth-based toy.",
    f"• <b>Test the normalisation explanation of the falling conversion median {d3}</b> (pull normalised "
    f"by {sz} rather than {szp}; spread of conversion positions inside a disk varied).",
    "• <b>Measured transverse component.</b> The same measured-quantity treatment for "
    "Δχ<super>2</super><sub>T</sub>, which still uses generated directions.",
    "• <b>Timing-aware pile-up.</b> The prerequisite named in v3.3 and v3.4 is now met: a measured-quantity "
    "fit term that preserves the v3.2 ordering in the toy. The overlay acting on the pile-up remaining after "
    "a time window (Upgrade II: hit time-resolution target 50 ps, track time-stamp target about 20 ps, "
    "example window about 30 ps [E12, E13, E14]) can be built on it.",
    "• <b>Material-budget variation</b>, including the Upgrade II scenarios (modules 0.8% X<sub>0</sub> with "
    "a ≤75 μm cylindrical RF shield; the Low scenario 1.6% X<sub>0</sub> with a 150 μm corrugated shield) [E12].",
    "• <b>Independent strength axis</b>, <b>fake-vertex component</b>, and the <b>geometry programme</b> "
    "(LHCb VELO-like geometry v4.0; FCC-ee-like scenario v5.0; the VELO TDR is expected in the first "
    "quarter of 2027 [E14]). Each should use the measured-quantity fit term and the v3.4 grid, or a grid "
    "checked against the same ceiling criterion (G3).",
]:
    S.append(P(t, sBullet))

S.append(P("8.2 Possible Implications for LHCb (Hypotheses, Not Tested Here)", sH2))
S.append(P("Carried forward from the v3.2 and v3.3 records and the v3.4 pre-registration. Neither v3.2, "
           "v3.3 nor v3.4 is calibrated to an LHCb operating regime; these remain open questions, not "
           "results.", sBox))
S.append(P(
    f"• <b>Upgrade I.</b> Where pile-up is comparatively low, a position-only tag might be a cheap "
    f"approximation. <i>Where v3.4 leaves this.</i> The x = 0 gap with a measured fit term is now measured "
    f"in the toy: {RM}(0) = {f4(REG['R0'])}, i.e. without overlay the position-only toy UL proxy is about "
    f"{(REG['R0'] - 1) * 100:.1f}% higher than the full tag's, close to the {(RT_X[0] - 1) * 100:.1f}% of the "
    f"truth-based arm. The measured fit term itself costs {(REG['UT0'] - 1) * 100:.2f}% at x = 0 (D1). "
    f"Whether a few-percent loss is acceptable for a cheaper tag is a detector-specific question that the "
    f"toy cannot answer.", sBullet))
S.append(P(
    f"• <b>Upgrade II.</b> Per-track timing might suppress the pile-up that degrades a vertex-based fit. "
    f"<i>Where v3.4 leaves this.</i> With the measured fit term the full tag keeps its advantage over "
    f"{lp} as the overlay grows ({RM} rises to {f4(RM_X[-1])} at x = 400), so a timing window that "
    f"reduces the effective pile-up would, in the toy, act on a tag that already degrades less. The size "
    f"of any gain needs the timing-aware overlay of Section 8.1.", sBullet))
S.append(P(
    "To become testable, each hypothesis needs a pre-registered criterion, for example a bound on "
    f"{RM} − 1 at the effective pile-up of the regime in question, with an overlay calibrated to that "
    "regime and cited sources for its pile-up. Upgrade II parameters for reference [E12, E13, E14]: "
    "levelled pile-up 42 at 1.5 × 10<super>34</super> cm<super>−2</super>s<super>−1</super> and 28 at "
    "1.0 × 10<super>34</super>, about 30 in Run 5 per the 2026 status report; installation in LS4 "
    "(2034–2035), physics from 2036.", sCap))

# 8.3 carried forward
import updates_v32 as U32
UPD33 = json.load(open(os.path.join(_DIR, 'updates_v33.json')))
V31FD = json.load(open(os.path.join(_DIR, 'v31_future_directions.json')))
ov0, ov200 = col('M', 0, 'overlap').mean() * 100, col('M', 200, 'overlap').mean() * 100
UPD34 = {
    '7.4': (f"With the extended grid the overlap values are unchanged ({ov0:.1f}% at x = 0 and {ov200:.1f}% "
            f"at x = 200 in arm M), since they do not depend on the threshold grid. The full tag keeps its "
            f"robustness advantage with the measured fit term (v3.4 C1–C3), so a combined discriminator "
            f"remains worth testing, with the measured term (Section 8.1)."),
    '7.5': ("v3.4 confirms that a fit term defined from measured quantities preserves the toy ordering, "
            "provided the selection scan can reach the cut the measured term needs. A validation programme "
            "should check its own threshold ranges against a ceiling criterion of the G3 kind."),
    '7.7': ("Unchanged. v3.4 is not calibrated to either LHCb regime; Section 8.2 gives where the Upgrade I "
            "and II hypotheses stand."),
    '7.8': (f"With the measured fit term and the extended grid, the full tag degrades about "
            f"{abs(REG['gP0']) * 100:.1f}% less than {lp}-only trimming at x = 200 and keeps the lower UL proxy "
            f"at every x up to 400 (v3.4, all predictions confirmed). The suggestion that {lp}-only trimming "
            f"could become the preferred approach at the HL-LHC is therefore not supported by the toy."),
    '7.10': ("Item (ii) has a measured-fit-term toy result on an extended grid (v3.4: SUPPORTED for the v3.2 "
             "ordering). Items (i) LHCb Run 3 and (iii) FCC-ee remain untested."),
    '7.11': ("The VELO geometry module should use the measured-quantity fit term and a threshold grid "
             "checked against the v3.4 ceiling criterion from the start."),
    '7.12': (f"With the grid ceiling removed, the {lp}-only tag does not give the lower UL proxy at x = 0 in "
             f"arm M ({RM}(0) = {f4(REG['R0'])}), so the v3.3 grid-limited value is not a basis for dropping "
             f"the fit term. The cost and trigger arguments remain untested."),
}
S.append(P("8.3 Directions Carried Forward from the v3.1 Post-Registration", sH2))
S.append(P(
    "The future directions of the v3.1 post-registration (DOI 10.5281/zenodo.24627125, §7.1–§7.12) are "
    f"reproduced below without change, with the <i>Update after v3.2</i> notes (DOI {V32_POST}) and the "
    f"<i>Update after v3.3</i> notes (DOI {V33_POST}) kept in place. Where v3.4 changes the status of a "
    "direction, an <i>Update after v3.4</i> note follows. Section references inside this subsection "
    "(§5.5, §7.x) refer to the v3.1 post-registration.", sBox))
S.append(P(
    "In summary, v3.4 bears on the directions that depend on how the fit term responds to pile-up (v3.1 "
    "§7.4, §7.5, §7.8, §7.12) and on the choice of threshold grid for later studies (§7.11). It does not "
    "test the methodological directions (§7.1–§7.3, §7.6) or the FCC-ee scenario (§7.9), which are "
    "retained."))
cur = None


def flush(key):
    if key in U32.UPD:
        S.append(P("<b>Update after v3.2.</b> " + U32.UPD[key], sBox))
    if key in UPD33:
        S.append(P("<b>Update after v3.3.</b> " + UPD33[key], sBox))
    if key in UPD34:
        S.append(P("<b>Update after v3.4.</b> " + UPD34[key], sResult))


for text, style in V31FD:
    if style == 'H2':
        flush(cur)
        cur = text.split()[0]
        S.append(P("v3.1 §" + text, sH3))
    elif style == 'Bullet':
        S.append(P(text, sBullet))
    else:
        S.append(P(text))
flush(cur)

# ── 9. DOI chain ──
S.append(P("9. DOI Chain", sH1))
chain = [
    ("<b>v3.4 post-reg</b>", POST_DOI, "Measured-Quantity Fit Term on an Extended Threshold Grid — results (this document)"),
    ("v3.4 prereg", PRE_DOI, "Measured-Quantity Fit Term on an Extended Threshold Grid"),
    ("v3.3 post-reg", V33_POST, "Measured-Quantity Fit Term Under Toy Pile-Up — results (NOT SUPPORTED; grid-ceiling flaw)"),
    ("v3.3 prereg", V33_PRE, "Measured-Quantity Fit Term Under Toy Pile-Up"),
    ("v3.2 post-reg", V32_POST, f"{lp} Robustness Under Toy Pile-Up — results"),
    ("v3.2 prereg", V32_PRE, f"{lp} Robustness Under Toy Pile-Up"),
    ("v3.1 post-reg", "10.5281/zenodo.24627125", f"{lp}-Only Sensitivity &amp; C2 results"),
    ("v3.1 prereg", "10.5281/zenodo.24614000", f"{lp}-Only Sensitivity &amp; C2 prereg"),
    ("v3.0 post-reg", "10.5281/zenodo.24581149", "Δχ² Profiling results"),
    ("v3.0 prereg", "10.5281/zenodo.24554495", "Δχ² Profiling prereg"),
]
S.append(table(H(["Version", "DOI", "Description"]),
               [[P(a, sTDB if a.startswith('<b>') else sTD), P(b, sTD), P(c, sTDL)] for a, b, c in chain],
               [28*mm, 50*mm, 82*mm]))
S.append(P("Earlier versions (v2.0–v2.9) are listed in the v3.1 pre-registration DOI chain.", sCap))

# ── 10. References ──
REFS = [
    "[E1] J. Alimena et al., arXiv:2610.38932 [hep-ph] (2026).",
    "[E3] A. L. Read, J. Phys. G 28 (2002) 2693.",
    "[E5] NumPy v1.26, numpy.org. [E6] ReportLab v5.0.1, reportlab.com. [E7] SciPy v1.14, scipy.org.",
    "[E8] LHCb Collaboration, arXiv:2507.14390 [hep-ex] (2025).",
    "[E9] M. Alexander et al., JINST 13 (2018) P06008 [arXiv:1803.07466].",
    "[E10] CMS Collaboration, The Phase-2 Upgrade of the CMS Tracker, CERN-LHCC-2017-009, CMS-TDR-014 (2017).",
    "[E11] J. Nicolini, LHCb Upgrade II: What we want to do and why?, LHCb Starterkit, 16 February 2024, "
    "https://indico.cern.ch/event/1337166/ (slides).",
    "[E12] LHCb Collaboration, LHCb Upgrade II Scoping Document, CERN-LHCC-2024-010, LHCB-TDR-026 "
    "(14 March 2025), doi:10.17181/CERN.2RXP.HDK0.",
    "[E13] LHCb Collaboration, Technology developments for LHCb Upgrade II, LHCb-PUB-2025-002, "
    "arXiv:2504.03088 [hep-ex] (2025).",
    "[E14] N. Harnew for the LHCb Collaboration, LHCb Upgrade II: status and physics prospects, "
    "LHCb-PROC-2026-002, arXiv:2611.35278 [hep-ex] (2026).",
    "[E15] LHCb Collaboration, Discovery potential of LHCb Upgrade II, LHCb-PUB-2025-001, "
    "arXiv:2503.23087 [hep-ex] (2025).",
    f"[I1] W. S. Paik, v3.4 pre-registration, DOI: {PRE_DOI}.",
    f"[I2] W. S. Paik, v3.3 post-registration, DOI: {V33_POST}.",
    f"[I3] W. S. Paik, v3.3 pre-registration, DOI: {V33_PRE}.",
    f"[I4] W. S. Paik, v3.2 post-registration, DOI: {V32_POST}.",
    "[I5] W. S. Paik, v3.1 post-registration, DOI: 10.5281/zenodo.24627125.",
]
S.append(KeepTogether([P("10. References", sH1), P(REFS[0])]))
for r in REFS[1:]:
    S.append(P(r))

S.append(Spacer(1, 5*mm))
S.append(HRFlowable(width="100%", thickness=0.5, color=GREY))
S.append(P(f"Frozen simulation modules unchanged since v3.0 (MD5-verified). Post-registration: DOI {POST_DOI}. "
           f"Pre-registration: DOI {PRE_DOI}.", sFooter))
doc.build(S)
print(OUT_PDF)
