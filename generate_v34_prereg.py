#!/usr/bin/env python3
"""v3.4 Pre-Registration PDF generator.

Measured-Quantity Fit Term on a Extended Threshold Grid (from v3.3 post-registration §8.1).
All numbers are computed from v34_prefreeze_closure.json, prefreeze_grid_scan_v34.json
(pre-freeze seeds 0-19) and logic_tests_v34_output.txt.
"""

import os, sys, io, json, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT, TA_CENTER, TA_JUSTIFY
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Table,
                                TableStyle, HRFlowable, PageBreak, KeepTogether, Image as RLImage)

_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _DIR)
from run_v34_prereg import V34_GRID, T_MAX

PREREG_DOI = '10.5281/zenodo.24772514'
DATE = '2026-12-03'
V33_POST = '10.5281/zenodo.24750810'
V33_PRE = '10.5281/zenodo.24738080'

CL = json.load(open(os.path.join(_DIR, 'v34_prefreeze_closure.json')))
_lt = open(os.path.join(_DIR, 'logic_tests_v34_output.txt')).read()
_m = re.search(r'(\d+)/(\d+) logic tests passed', _lt)
assert _m and _m.group(1) == _m.group(2), "logic tests did not all pass"
LT_N = int(_m.group(2))

# ── Fonts ──
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
for name, path in [
    ('DejaVu', '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'),
    ('DejaVu-Bold', '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'),
    ('DejaVu-Italic', '/usr/share/fonts/truetype/dejavu/DejaVuSans-Oblique.ttf'),
]:
    if os.path.exists(path):
        pdfmetrics.registerFont(TTFont(name, path))
FONT, FONTB, FONTI = 'DejaVu', 'DejaVu-Bold', 'DejaVu-Italic'

BLUE = HexColor('#2c5f8a'); GREY = HexColor('#888888'); LTGREY = HexColor('#dddddd')
WHITE = HexColor('#ffffff'); LTYELLOW = HexColor('#fff8e1')

sTitle = ParagraphStyle('Title', fontName=FONTB, fontSize=16, leading=20, textColor=BLUE,
                        alignment=TA_CENTER, spaceAfter=4*mm)
sSubTitle = ParagraphStyle('SubTitle', fontName=FONT, fontSize=10, leading=13, textColor=GREY,
                           alignment=TA_CENTER, spaceAfter=6*mm)
sH1 = ParagraphStyle('H1', fontName=FONTB, fontSize=13, leading=16, textColor=BLUE,
                     spaceBefore=8*mm, spaceAfter=3*mm, keepWithNext=1)
sH2 = ParagraphStyle('H2', fontName=FONTB, fontSize=11, leading=14, textColor=BLUE,
                     spaceBefore=5*mm, spaceAfter=2*mm, keepWithNext=1)
sBody = ParagraphStyle('Body', fontName=FONT, fontSize=9, leading=12, alignment=TA_JUSTIFY,
                       spaceAfter=2*mm)
sEq = ParagraphStyle('Eq', fontName=FONT, fontSize=9, leading=13, alignment=TA_CENTER,
                     spaceBefore=1*mm, spaceAfter=2*mm)
sBullet = ParagraphStyle('Bullet', fontName=FONT, fontSize=9, leading=12, leftIndent=10*mm,
                         spaceAfter=1.5*mm, alignment=TA_JUSTIFY)
sCaption = ParagraphStyle('Caption', fontName=FONTI, fontSize=8, leading=10, textColor=GREY,
                          spaceAfter=3*mm, alignment=TA_JUSTIFY)
sFooter = ParagraphStyle('Footer', fontName=FONTI, fontSize=7.5, leading=10, textColor=GREY,
                         alignment=TA_CENTER, spaceBefore=3*mm)
sBox = ParagraphStyle('Box', parent=sBody, backColor=LTYELLOW, borderPadding=4,
                      spaceBefore=2*mm, spaceAfter=4*mm)
sTH = ParagraphStyle('TH', fontName=FONTB, fontSize=8, leading=10, textColor=WHITE)
sTD = ParagraphStyle('TD', fontName=FONT, fontSize=8, leading=10, alignment=TA_CENTER)
sTDL = ParagraphStyle('TDL', fontName=FONT, fontSize=8, leading=10, alignment=TA_LEFT)
sTDB = ParagraphStyle('TDB', fontName=FONTB, fontSize=8, leading=10, alignment=TA_CENTER)

lp = "λ<sub>pos</sub>"
d3 = "Δχ<super>2</super><sub>3D</sub>"
dL = "Δχ<super>2</super><sub>L</sub>"
dz = "Δχ<super>2</super><sub>z</sub>"
sz = "σ<sub>z</sub>"
szp = "σ<sub>z,PU</sub>"
zm = "z<sub>m</sub>"
zmp = "z<sub>m,PU</sub>"
mu = "μ<sub>PU</sub>"
Df = "D<sub>full</sub>"
Dp = "D<sub>pos</sub>"
RUL = "R<sub>UL</sub>"
DfM = "D<super>M</super><sub>full</sub>"
DfT = "D<super>T</super><sub>full</sub>"
DfM0 = "D<super>M0</super><sub>full</sub>"
RM = "R<super>M</super><sub>UL</sub>"


def P(t, s=sBody):
    return Paragraph(t, s)


def make_table(header, rows, widths):
    t = Table([header] + rows, colWidths=widths, repeatRows=1)
    t.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), BLUE),
        ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
        ('GRID', (0, 0), (-1, -1), 0.4, LTGREY),
        ('ROWBACKGROUNDS', (0, 1), (-1, -1), [WHITE, HexColor('#f7f9fc')]),
        ('TOPPADDING', (0, 0), (-1, -1), 2), ('BOTTOMPADDING', (0, 0), (-1, -1), 2),
    ]))
    return t



def H(cells):
    return [P(c, sTH) for c in cells]


# ── Pilot data (pre-freeze seeds i = 0-19; never the registered seeds) ──
PF = json.load(open(os.path.join(_DIR, 'prefreeze_grid_scan_v34.json')))
GD = PF['dense_grid']
TN = np.array([-1e9 if t is None else t for t in GD])
ROWS = {(r['seed_i'], r['arm'], r['x'], r['tag']): r for r in PF['rows']}
PSEEDS = PF['seeds']
XG = [0, 25, 50, 100, 200, 400]
IDX_REG = [GD.index(t) for t in PF['registered_grid']]
IDX_V34 = [GD.index(None if t is None else float(t)) for t in V34_GRID]
IDX_ALL = list(range(len(GD)))


def best(seed, arm, x, tag, idx):
    r = ROWS[(seed, arm, x, tag)]
    lim = np.array(r['lim'])[idx]
    k = idx[int(np.argmin(lim))]
    return dict(ul=r['lim'][k], t=TN[k], B=r['B'][k])


def ul(seed, arm, x, tag, idx):
    return best(seed, arm, x, tag, idx)['ul']


def mean_sd(v):
    v = np.asarray(v, float)
    return float(v.mean()), float(v.std(ddof=1))


def pilot(idx):
    out = {}
    for arm in ('T', 'M', 'M0'):
        for x in XG:
            out[(arm, x, 'R')] = mean_sd([ul(s, arm, x, 'pos', idx) / ul(s, arm, x, 'full', idx) for s in PSEEDS])
            out[(arm, x, 'Df')] = mean_sd([ul(s, arm, x, 'full', idx) / ul(s, arm, 0, 'full', idx) for s in PSEEDS])
            out[(arm, x, 'Dp')] = mean_sd([ul(s, arm, x, 'pos', idx) / ul(s, arm, 0, 'pos', idx) for s in PSEEDS])
            for ref in (0, 50):
                out[(arm, x, f'gT{ref}')] = mean_sd([
                    ul(s, arm, x, 'full', idx) / ul(s, arm, ref, 'full', idx)
                    - ul(s, 'T', x, 'full', idx) / ul(s, 'T', ref, 'full', idx) for s in PSEEDS])
                out[(arm, x, f'gP{ref}')] = mean_sd([
                    ul(s, arm, x, 'full', idx) / ul(s, arm, ref, 'full', idx)
                    - ul(s, arm, x, 'pos', idx) / ul(s, arm, ref, 'pos', idx) for s in PSEEDS])
            out[(arm, x, 'UT')] = mean_sd([ul(s, arm, x, 'full', idx) / ul(s, 'T', x, 'full', idx) for s in PSEEDS])
    return out


PR = pilot(IDX_REG)
PV = pilot(IDX_V34)
# best threshold on the full dense grid (to 1000), per arm and x, full tag
TB = {(arm, x): [best(s, arm, x, 'full', IDX_ALL)['t'] for s in PSEEDS] for arm in ('T', 'M', 'M0') for x in XG}
TBMAX = max(max(v) for v in TB.values())
NB_REG_CEIL = sum(1 for s in PSEEDS if best(s, 'M', 0, 'full', IDX_REG)['t'] == 25.0
                  and best(s, 'M', 0, 'full', IDX_REG)['B'] > 0)
CEIL_V34 = max(sum(1 for s in PSEEDS if best(s, a, x, tg, IDX_V34)['t'] == T_MAX
                   and best(s, a, x, tg, IDX_V34)['B'] > 0) / len(PSEEDS)
               for a in ('T', 'M', 'M0') for x in XG for tg in ('full', 'pos'))
UL_RATIO_M0 = mean_sd([ul(s, 'M', 0, 'full', IDX_V34) / ul(s, 'M', 0, 'full', IDX_REG) for s in PSEEDS])
f4 = lambda v: f"{v:.4f}"
s4 = lambda v: f"{v:+.4f}".replace('-', '−')


# ── Figure 1: pilot (seeds 0-19) ──
def fig_pilot():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8), dpi=200)
    cols = {'T': '#7b4fa0', 'M': '#1f6fb4', 'M0': '#d0611a'}
    xi = np.arange(len(XG))
    ax = axes[0]
    for k, arm in enumerate(('T', 'M', 'M0')):
        med = [np.median(TB[(arm, x)]) for x in XG]
        lo = [min(TB[(arm, x)]) for x in XG]; hi = [max(TB[(arm, x)]) for x in XG]
        off = (k - 1) * 0.12
        ax.errorbar(xi + off, med, yerr=[np.subtract(med, lo), np.subtract(hi, med)], fmt='o',
                    color=cols[arm], ms=4, capsize=2, lw=1.2, label=f'arm {arm}')
    ax.axhline(25, color='#888888', ls='--', lw=1)
    ax.text(5.45, 25.6, 'v3.3 grid max (25)', fontsize=6.5, ha='right', color='#555555')
    ax.set_xticks(xi); ax.set_xticklabels([str(x) for x in XG], fontsize=6.5)
    ax.set_ylim(0, 36); ax.tick_params(labelsize=6.5)
    ax.set_xlabel(r'$x = s\cdot\mu_\mathrm{PU}$', fontsize=8)
    ax.set_ylabel('best full-tag threshold λ', fontsize=8)
    ax.set_title('(a) best cut on a grid to λ = 1000 (median, range)', fontsize=8, loc='left')
    ax.legend(fontsize=6.5, frameon=False, loc='lower left')

    ax = axes[1]
    for arm, ls in (('T', '-'), ('M', '-')):
        ax.plot(xi, [PV[(arm, x, 'R')][0] for x in XG], ls, marker='o', ms=4, color=cols[arm], lw=1.6,
                label=f'arm {arm}, v3.4 grid')
    ax.plot(xi, [PR[('M', x, 'R')][0] for x in XG], ':', marker='s', ms=3.5, color=cols['M'], lw=1.2,
            label='arm M, v3.3 grid')
    ax.axhline(1.0, color='#888888', lw=0.8)
    ax.set_xticks(xi); ax.set_xticklabels([str(x) for x in XG], fontsize=6.5)
    ax.tick_params(labelsize=6.5)
    ax.set_xlabel(r'$x = s\cdot\mu_\mathrm{PU}$', fontsize=8)
    ax.set_ylabel(r'$R_\mathrm{UL} = \mathrm{UL}_\mathrm{pos}/\mathrm{UL}_\mathrm{full}$', fontsize=8)
    ax.set_title('(b) toy UL-proxy ratio, pilot seeds', fontsize=8, loc='left')
    ax.legend(fontsize=6.5, frameon=False, loc='lower right')
    fig.tight_layout()
    buf = io.BytesIO(); fig.savefig(buf, format='png'); plt.close(fig); buf.seek(0)
    return buf


OUT_PDF = os.path.join(_DIR, 'ALP-ttbar_Toy-MC_v3.4_Pre-Registration_Measured-Quantity-Fit-Term-'
                       'on-an-Extended-Threshold-Grid_2026-12-03.pdf')
doc = SimpleDocTemplate(OUT_PDF, pagesize=A4, leftMargin=20*mm, rightMargin=20*mm,
                        topMargin=18*mm, bottomMargin=18*mm,
                        title='ALP-ttbar Toy MC v3.4 Pre-Registration', author='W. S. Paik')
S = []
S.append(P("ALP → e<super>+</super>e<super>−</super> Toy MC v3.4 — Pre-Registration", sTitle))
S.append(P("Measured-Quantity Fit Term on an Extended Threshold Grid",
           ParagraphStyle('SubMain', parent=sSubTitle, fontSize=11, textColor=BLUE)))
S.append(P(f"W. S. Paik (Independent Researcher, Auckland, New Zealand)&nbsp;&nbsp;|&nbsp;&nbsp;"
           f"DOI: {PREREG_DOI}&nbsp;&nbsp;|&nbsp;&nbsp;{DATE}<br/>"
           f"Predecessor: v3.3 post-registration, DOI {V33_POST}", sSubTitle))
S.append(HRFlowable(width="100%", thickness=0.5, color=GREY))
S.append(Spacer(1, 4*mm))

# ── 1. Abstract ──
S.append(P("1. Abstract", sH1))
S.append(P(
    f"v3.3 (post-registration DOI {V33_POST}) recomputed the longitudinal fit term {dL} from the "
    f"measured, pile-up-smeared vertex position and asked whether the v3.2 result — the full material "
    f"tag degrading less than {lp}-only trimming under a toy pile-up overlay — had depended on the "
    f"truth-based input. Its registered verdict was NOT SUPPORTED, but it disclosed a design flaw: the "
    f"registered threshold grid ends at λ = 25, and with the measured fit term the best full-tag cut at "
    f"x = 0 sat on that ceiling in all 50 seeds and left background. The x = 0 reference of the "
    f"full-tag degradation ratios in arms M and M0 was therefore inflated, and the Core predictions did not test the hypothesis "
    f"as intended."))
S.append(P(
    f"v3.4 repeats the test on an extended threshold grid with a pre-registered ceiling check: λ from −4 to 80 in steps of 1 and "
    f"82 to 100 in steps of 2, which contains every registered threshold. The grid was chosen before "
    f"freezing on pre-freeze seeds i = 0–19, which the registered analysis does not use. On those "
    f"seeds the best cut never exceeded λ = {TBMAX:.0f} for any arm or overlay strength. The pilot "
    f"outcomes are disclosed in full (Section 3.5): with the binding removed, the measured fit term "
    f"changed the full tag's degradation by only {s4(PV[('M', 200, 'gT0')][0])} at x = 200, the full "
    f"tag still degraded less than {lp} ({s4(PV[('M', 200, 'gP0')][0])}), and R<super>M</super>"
    f"<sub>UL</sub>(0) = {f4(PV[('M', 0, 'R')][0])}."))
S.append(P(
    f"The predictions are therefore written after the pilot and ask whether it replicates on the "
    f"registered seeds i = 50–99. Four gates (identity, archived v3.2 closure, scan equivalence and a "
    f"ceiling criterion) and nine predictions (3 Core, 4 Secondary, 2 Diagnostic) are fixed below, "
    f"including a stated reference point and a check at a second reference (x = 50). Before freezing, "
    f"gates G0 and G1 were re-run on the registered seeds (no new outcome); no v3.4-grid output for "
    f"seeds 50–99 exists at the time of freezing. One registered seed (i = 50, x = 0) was examined in v3.3 on "
    f"a different extended grid; this is disclosed in Section 3.6."))

# ── 2. Motivation ──
S.append(P("2. Motivation and Context", sH1))
S.append(P("2.1 The v3.3 Result and Its Design Flaw", sH2))
v33 = [
    ["Verdict", "NOT SUPPORTED; P1–P8 all refuted; gates G0, G1 passed"],
    [f"{DfM}(200) − {DfT}(200)", "−0.4822 (P1 required &gt; 0.01)"],
    [f"{DfM}(200) − {Dp}(200)", "−0.5027 (P2 required &gt; 0.01)"],
    [f"{RM}(0)", "0.5305 (P3 required &gt; 1)"],
    ["Arm-M best cut at x = 0", "λ = 25 (grid maximum) in 50/50 seeds; mean B = 6.21 left"],
    ["UL<sub>full</sub><super>M</super>(0) / UL<sub>full</sub><super>T</super>(0)", "1.96 on the registered grid"],
    ["Single-seed grid check (i = 50)", "extended grid: cut 25 → 30, UL 4.008×10<super>−4</super> → "
     "2.143×10<super>−4</super>, R<sub>UL</sub> 0.5527 → 1.0334"],
]
S.append(make_table(H(["Quantity (v3.3, seeds 50–99)", "Value"]), [[P(a, sTDL), P(b, sTDL)] for a, b in v33],
                    [62*mm, 98*mm]))
S.append(P("Table 1. v3.3 registered values and the disclosed single-seed check (v3.3 post-registration, "
           "Sections 3–5).", sCaption))
S.append(P(
    f"The flaw sits at the starting point. With the measured fit term, conversions produced at a disk "
    f"no longer have a near-zero longitudinal pull, so more of them pass a given λ cut and the best "
    f"cut at x = 0 needs to be higher than in arm T. The registered grid could not go above 25, so the "
    f"x = 0 full-tag UL proxy was inflated. Each D is normalised to its own x = 0 value, so the "
    f"inflated reference pushed {DfM} to 0.51–0.54 for x &gt; 0 and decided P1–P4 and P8. v3.3 "
    f"therefore could not say whether the truth-based fit term caused the v3.2 result."))
S.append(KeepTogether([P("2.2 What v3.4 Changes", sH2), P(
    f"Only the threshold grid of the UL-proxy scan changes, together with two rules that v3.3 lacked: a "
    f"ceiling criterion that is checked in the registered run (gate G3), and an explicitly stated "
    f"reference point with a second reference as a robustness check (v3.3 post-registration, Section "
    f"8.1, first and second new directions). Samples, seeds, pile-up overlay, arms, trimming, mass "
    f"windows and the UL formula are those of v3.3, which are those of v3.2.", sBox)]))

# ── 3. Design ──
S.append(P("3. Experimental Design", sH1))
S.append(P("3.1 Configuration (unchanged from v3.2 and v3.3)", sH2))
cfg = [
    ["Configuration", "E3: f = 0.25, η<sub>ref</sub> = 2.0, B = 3.8 T, 17-band endcap geometry"],
    ["Signal mass", "m<sub>a</sub> = 17 MeV"],
    ["Registered seeds", "i = 50–99 (50 seeds), data and pile-up seeds as in v3.2/v3.3"],
    ["Pre-freeze seeds", "i = 0–19 (grid choice and pilot only; never used in the registered run)"],
    ["Overlay axis", "x = s·μ<sub>PU</sub> ∈ {0, 25, 50, 100, 200, 400}, v3.2 overlay unchanged"],
    ["Trimming", "k = 1% from each tail of the tag distribution over base conversions"],
    ["UL proxy", "max(3, 2√B)/S, minimised over thresholds × 63 registered mass windows"],
    ["Frozen modules", "endcap_sim.py (7daa81b2…), mtag_v24.py (39451a21…), mtag_v22.py (a687701e…)"],
    ["Unchanged code", "run_v32_prereg.py (c6b7c539…), pileup_v32.py (86c676c5…), run_v33_prereg.py "
     "(67444f73…), fitterm_v33.py (c80d86b3…); reference v32_prereg_per_seed.csv (79950bec…)"],
    ["New code", "run_v34_prereg.py (runner), prefreeze_grid_scan_v34.py (pre-freeze scan)"],
]
S.append(make_table(H(["Item", "Value"]), [[P(a, sTDL), P(b, sTDL)] for a, b in cfg], [34*mm, 126*mm]))

S.append(P("3.2 Arms", sH2))
arms = [
    ["T", "true z", "v3.2 overlay", "Control; the unchanged v3.2 function"],
    ["I", "true z", "v3.2 overlay", "Phase 1 only: v3.3 code path with the truth input; must equal T (G0)"],
    ["M", "measured z<sub>m,PU</sub>", "v3.2 overlay incl. fit noise", "<b>Primary</b>"],
    ["M0", "measured z<sub>m,PU</sub>", "no fit noise", "Sensitivity to the ad hoc fit noise"],
]
S.append(make_table(H(["Arm", f"{dL} input", "Overlay", "Role"]),
                    [[P(a, sTDB), P(b, sTD), P(c, sTDL), P(d, sTDL)] for a, b, c, d in arms],
                    [12*mm, 30*mm, 45*mm, 73*mm]))
S.append(Spacer(1, 2*mm))
S.append(P(f"The fit term of arms M and M0 is computed by fitterm_v33.py exactly as in v3.3. {lp} does "
           f"not use the fit term, so UL<sub>pos</sub> and {Dp} are identical in every arm."))

S.append(P("3.3 Threshold Grid", sH2))
S.append(P(
    "registered (v3.2, v3.3): None, −4, −2, −1, 0, 1, 2, 3, 4, 6, 8, 12, 16, 25 &nbsp;(14 values)<br/>"
    "v3.4: None, −4, −3, …, 80 (step 1), 82, 84, …, 100 (step 2) &nbsp;(96 values; maximum λ<sub>max</sub> = 100)",
    sEq))
S.append(P(
    f"The v3.4 grid contains every registered threshold, so on any sample its best UL proxy is never "
    f"worse than on the registered grid. Step 1 between −4 and 80 also removes the coarse steps between "
    f"16 and 25 that produced the step structure noted in v3.2. The maximum is about 3.4 times the "
    f"largest best cut seen on the pre-freeze seeds ({TBMAX:.0f}). The same grid is used for both tags "
    f"and all arms. The registered grid is still evaluated, from the same scan, for gate G2 and "
    f"Diagnostic D2. Because the 96-point scan is slow with the original loop, the runner uses a "
    f"vectorised scan (cumulative sums over sorted λ) with the same mass windows, the same order and "
    f"the same tie rule (first minimum). Gate G2 checks it against the original v3.2 function on the "
    f"registered grid for every seed, arm, x and tag."))

S.append(P("3.4 Pre-Freeze Grid Scan (Seeds 0–19)", sH2))
S.append(P(
    f"prefreeze_grid_scan_v34.py ran arms T, M and M0 at all six x on seeds i = 0–19 and recorded, "
    f"for each tag and each threshold of a dense grid (156 values up to λ = 1000), the best UL proxy over "
    f"the mass windows with its S and B. Any candidate grid's result is the minimum over its thresholds. "
    f"On seed 0 the vectorised scan reproduced the original function on the registered grid to a relative "
    f"10<super>{int(np.floor(np.log10(PF['equivalence_max_rel'])))}</super> (runtime {PF['runtime_s']:.0f} s on two cores)."))
tb_rows = []
for arm in ('T', 'M', 'M0'):
    tb_rows.append([P(arm, sTDB)] + [P(f"{np.median(TB[(arm, x)]):.0f} ({min(TB[(arm, x)]):.0f}–"
                                       f"{max(TB[(arm, x)]):.0f})", sTD) for x in XG])
S.append(make_table(H(["Arm"] + [f"x = {x}" for x in XG]), tb_rows, [16*mm] + [24*mm]*6))
S.append(P(
    f"Table 2. Best full-tag threshold on the dense grid (to λ = 1000), median and range over seeds "
    f"0–19. On the registered grid the arm-M best cut at x = 0 sat at 25 with B &gt; 0 in "
    f"{NB_REG_CEIL}/20 pilot seeds (v3.3: 50/50 registered seeds with the cut at 25). The best "
    f"{lp} cut was λ = 0 in every case.", sCaption))
S.append(P(
    f"Ceiling check: for the v3.4 grid the largest fraction of seeds, over all arms, x and tags, with "
    f"the best cut at λ<sub>max</sub> = 100 and B &gt; 0 was {CEIL_V34:.2f}. Every candidate maximum "
    f"from 30 to 200 also gave 0.00. The registered maximum of 100 was chosen for margin, not to the "
    f"edge of the pilot."))

S.append(RLImage(fig_pilot(), width=165*mm, height=165*mm * 2.8 / 7.2))
S.append(P(
    f"Figure 1. Pilot on pre-freeze seeds 0–19 (not registered seeds). (a) Best full-tag threshold "
    f"per arm on the dense grid; only arm M (and M0) at x = 0 and 25 needs a cut above the v3.3 "
    f"maximum. (b) R<sub>UL</sub>(x) for arm T and arm M on the v3.4 grid, and arm M on the v3.3 "
    f"grid (dotted), which reproduces the v3.3 collapse at x = 0.", sCaption))

S.append(P("3.5 Pilot Outcomes (Disclosed)", sH2))
S.append(P(
    "The grid scan necessarily produced the quantities that the predictions use. They are reported "
    "here in full, for the pilot seeds only, so that the reader can see what the predictions were "
    "written against.", sBox))
pil = [
    [f"{RM}(0)", f4(PR[('M', 0, 'R')][0]), f"{f4(PV[('M', 0, 'R')][0])} ± {PV[('M', 0, 'R')][1]:.4f}"],
    [f"{RM}(400)", f4(PR[('M', 400, 'R')][0]), f"{f4(PV[('M', 400, 'R')][0])} ± {PV[('M', 400, 'R')][1]:.4f}"],
    [f"{DfM}(200) − {DfT}(200), ref. x = 0", s4(PR[('M', 200, 'gT0')][0]),
     f"{s4(PV[('M', 200, 'gT0')][0])} ± {PV[('M', 200, 'gT0')][1]:.4f}"],
    [f"{DfM}(200) − {Dp}(200), ref. x = 0", s4(PR[('M', 200, 'gP0')][0]),
     f"{s4(PV[('M', 200, 'gP0')][0])} ± {PV[('M', 200, 'gP0')][1]:.4f}"],
    [f"{DfM}(200) − {DfT}(200), ref. x = 50", s4(PR[('M', 200, 'gT50')][0]),
     f"{s4(PV[('M', 200, 'gT50')][0])} ± {PV[('M', 200, 'gT50')][1]:.4f}"],
    [f"{DfM}(200) − {Dp}(200), ref. x = 50", s4(PR[('M', 200, 'gP50')][0]),
     f"{s4(PV[('M', 200, 'gP50')][0])} ± {PV[('M', 200, 'gP50')][1]:.4f}"],
    [f"{DfM0}(200) − {DfT}(200), ref. x = 0", s4(PR[('M0', 200, 'gT0')][0]),
     f"{s4(PV[('M0', 200, 'gT0')][0])} ± {PV[('M0', 200, 'gT0')][1]:.4f}"],
    [f"{DfM0}(200) − {Dp}(200), ref. x = 0", s4(PR[('M0', 200, 'gP0')][0]),
     f"{s4(PV[('M0', 200, 'gP0')][0])} ± {PV[('M0', 200, 'gP0')][1]:.4f}"],
    ["UL<super>M</super><sub>full</sub>(0) / UL<super>T</super><sub>full</sub>(0)", f4(PR[('M', 0, 'UT')][0]),
     f"{f4(PV[('M', 0, 'UT')][0])} ± {PV[('M', 0, 'UT')][1]:.4f}"],
    [f"R<super>T</super><sub>UL</sub>(0)", f4(PR[('T', 0, 'R')][0]), f"{f4(PV[('T', 0, 'R')][0])} ± {PV[('T', 0, 'R')][1]:.4f}"],
]
S.append(make_table(H(["Quantity (pilot seeds 0–19)", "registered grid", "v3.4 grid (mean ± seed SD)"]),
                    [[P(a, sTDL), P(b, sTD), P(c, sTD)] for a, b, c in pil], [78*mm, 32*mm, 50*mm]))
S.append(P(
    f"Table 3. Pilot means over 20 seeds. The registered-grid column reproduces the v3.3 pattern on "
    f"independent seeds; the v3.4-grid column is the pilot that the predictions in Section 5 are set "
    f"against. On the v3.4 grid the arm-M x = 0 UL proxy is {f4(UL_RATIO_M0[0])} times its "
    f"registered-grid value. R<super>M</super><sub>UL</sub> rises at every step in x in the pilot.",
    sCaption))
S.append(P(
    f"Reading of the pilot. Once the grid is extended, the measured fit term costs the full tag about "
    f"{(PV[('M', 0, 'UT')][0] - 1) * 100:.1f}% in the UL proxy at x = 0, and its relative degradation "
    f"under the overlay exceeds that of arm T by only {PV[('M', 200, 'gT0')][0]:+.3f} at x = 200. The full tag "
    f"still degrades less than {lp} and keeps the better toy UL proxy at every x. If this replicates, "
    f"the v3.2 ordering was reproduced with the measured longitudinal input under the v3.4 toy protocol, "
    f"and the v3.3 grid ceiling materially affected its x = 0 comparison. It would not show that the "
    f"v3.3 verdict was wrong under the v3.3 protocol."))

S.append(P("3.6 Other Pre-Freeze Checks (Disclosed)", sH2))
g0, g1 = CL['g0'], CL['g1']
for t in [
    "• <b>Registered seed 50 at x = 0 was examined in v3.3.</b> The v3.3 post-registration (Section 5.1) "
    "ran a single-seed exploratory check of seed i = 50, x = 0 (arms T and M) with the registered grid "
    "extended by 30, 35, 40, 50, 60, 80 and 100: the arm-M cut moved from 25 to 30 (Table 1). That seed "
    "is inside the registered range 50–99. The registered v3.4 run is performed after publication, "
    "on the v3.4 grid, which differs from that grid; no v3.4-grid output for any registered seed exists "
    "at the time of freezing.",
    f"• <b>Phase 1 on the registered seeds (arms T and I, registered grid).</b> G0: arm I equalled arm T "
    f"exactly for all {g0['n_seeds']} seeds and all x ({len(g0['mismatches'])} mismatches). G1: arm T "
    f"reproduced all {g1['n_reference_rows']} archived v3.2 rows (maximum relative deviation "
    f"{g1['max_rel_deviation']:.0f}; mean {RUL}(0) = {g1['mean_r_ul0_T']:.4f}). Runtime "
    f"{CL['runtime_s']:.0f} s. These are the v3.3 gates and reveal no new outcome.",
    "• <b>Smoke test (pre-freeze seed i = 0).</b> Arms T, M and M0 at all x on the v3.4 grid: finite "
    "values, scan equivalence on the registered grid (relative ≤ 10<super>−9</super>, identical best-cut "
    "thresholds), and UL on the v3.4 grid never above the registered-grid value. Pass/fail only. The "
    "runner's v3.4-grid values on seed 0 equalled those of the pre-freeze scan exactly.",
    f"• <b>Decision-logic tests (synthetic inputs only, {LT_N} cases, all passed).</b> Margin ties are "
    f"REFUTED after rounding to 10 decimals; non-finite metrics give NOT EVALUABLE and an INDETERMINATE "
    f"verdict; a failed G0–G2 gives NOT EVALUATED; a failed G3 gives INDETERMINATE; G3 passes at 2/50 "
    f"seeds at the ceiling with B &gt; 0 and fails at 3/50; cuts at the ceiling with B = 0 do not count.",
]:
    S.append(P(t, sBullet))

# ── 4. Metrics ──
S.append(P("4. Metrics and Reference Point", sH1))
S.append(P(
    f"For each seed, arm A and x, UL<super>A</super><sub>full</sub>(x) and UL<sub>pos</sub>(x) are the "
    f"UL proxies after full-tag and {lp}-only trimming, optimised on the v3.4 grid. With reference "
    f"point x<sub>ref</sub>:"))
S.append(P(f"D<super>A</super><sub>full</sub>(x) = UL<super>A</super><sub>full</sub>(x) / "
           f"UL<super>A</super><sub>full</sub>(x<sub>ref</sub>);&nbsp;&nbsp; {Dp}(x) = UL<sub>pos</sub>(x) / "
           f"UL<sub>pos</sub>(x<sub>ref</sub>);&nbsp;&nbsp; R<super>A</super><sub>UL</sub>(x) = "
           f"UL<sub>pos</sub>(x) / UL<super>A</super><sub>full</sub>(x)", sEq))
S.append(P(
    f"<b>Primary reference: x<sub>ref</sub> = 0.</b> v3.3 could not use it because the grid bound "
    f"there; with gate G3 passed it is a valid reference and is the natural one (no pile-up). "
    f"<b>Secondary reference: x<sub>ref</sub> = 50</b>, the point used in the v3.3 exploratory "
    f"analysis, to check that the conclusion does not depend on the choice (S1). The truth-input "
    f"contrast is gap<sub>T</sub> = {DfM}(x) − {DfT}(x); the method contrast is gap<sub>pos</sub> = "
    f"{DfM}(x) − {Dp}(x); both are per-seed differences, averaged over the 50 seeds. Seed SDs, best-cut "
    f"thresholds, S and B are recorded for every point, and every quantity is also recorded on the "
    f"registered grid."))

# ── 5. Predictions ──
S.append(P("5. Hypothesis and Predictions", sH1))
S.append(P(
    f"<b>Hypothesis H<sub>3.4</sub>.</b> On an extended threshold grid (with the ceiling check G3), the v3.2 result does not "
    f"depend on the truth-based input to the fit term: with {dL} computed from the measured position, "
    f"the measured fit term does not make the full tag's relative degradation at x = 200 exceed that of the "
    f"truth-based arm by 0.01 or more (C1; one-sided: a negative difference also satisfies C1), the full tag still degrades less than the {lp}-only proxy (C2), and it still gives the "
    f"better toy UL proxy at x = 0 (C3).", sBox))
pr = [
    ["G0", "Gate", "Identity: v3.3 code path with true z equals the v3.2 function", "exact, all seeds, all x, all fields (registered grid)"],
    ["G1", "Gate", "Arm T reproduces archived v3.2 per-seed values", f"500 rows; relative 10<super>−9</super>; thresholds identical; mean {RUL}(0) = 1.0374"],
    ["G2", "Gate", "Vectorised scan equals the original scan on the registered grid", "all seeds, arms, x, tags: relative ≤ 10<super>−9</super>; best-cut thresholds identical"],
    ["G3", "Gate", "Ceiling criterion on the v3.4 grid", "for every arm, x and tag: best cut at λ = 100 with B &gt; 0 in ≤ 5% of seeds (≤ 2 of 50)"],
    ["C1", "Core", "Truth-input effect on the full tag is small", f"mean[{DfM}(200) − {DfT}(200)] &lt; 0.01, ref. x = 0"],
    ["C2", "Core", f"Full tag still degrades less than {lp}", f"mean[{DfM}(200) − {Dp}(200)] &lt; −0.005, ref. x = 0"],
    ["C3", "Core", "Full tag still better at x = 0", f"mean {RM}(0) &gt; 1"],
    ["S1", "Secondary", "C1 and C2 at the second reference", "both criteria with ref. x = 50"],
    ["S2", "Secondary", f"{RM} does not decrease with x", f"{RM}(x<sub>k+1</sub>) ≥ {RM}(x<sub>k</sub>) − 0.0005, all five steps"],
    ["S3", "Secondary", "Full tag preferred at the strongest overlay", f"mean {RM}(400) &gt; 1"],
    ["S4", "Secondary", "C1 and C2 without the ad hoc fit noise", f"both criteria in arm M0, ref. x = 0"],
    ["D1", "Diagnostic", "Cost of the measured fit term at x = 0", "mean[UL<super>M</super><sub>full</sub>(0) / UL<super>T</super><sub>full</sub>(0)] &lt; 1.02"],
    ["D2", "Diagnostic", "Arm T insensitive to the grid change", f"|mean R<super>T</super><sub>UL</sub>(0) on v3.4 grid − on registered grid| &lt; 0.01"],
]
S.append(make_table(H(["ID", "Tier", "Prediction", "Criterion"]),
                    [[P(r[0], sTDB), P(r[1], sTD), P(r[2], sTDL), P(r[3], sTDL)] for r in pr],
                    [11*mm, 22*mm, 57*mm, 70*mm]))
S.append(Spacer(1, 2*mm))

S.append(P("5.1 Rationale and Margins", sH2))
S.append(P(
    f"C1 is one-sided: it requires mean[D<super>M</super><sub>full</sub>(200) − D<super>T</super><sub>full</sub>(200)] &lt; +0.01, so a difference of −0.25 would also pass; only an increase of 0.01 or more refutes it. It keeps the 0.01 margin of v3.3 P1 but reverses its direction: v3.3 predicted that the measured "
    f"input would degrade the full tag by <i>more</i> than 0.01 beyond arm T; v3.4 predicts it does not. "
    f"The pilot value {s4(PV[('M', 200, 'gT0')][0])} (seed SD {PV[('M', 200, 'gT0')][1]:.4f}) lies "
    f"well inside the margin. C2 requires the full tag to degrade at least 0.005 less than {lp}, about "
    f"half of the smallest pilot gap at either reference ({s4(PV[('M', 200, 'gP50')][0])} at x = 50); a "
    f"gap closer to zero would not support the v3.2 ordering. C3 is v3.3 P3 unchanged. The margins "
    f"were set after the pilot; they are fixed here, before any v3.4-grid output on the registered "
    f"seeds exists."))
S.append(P(
    f"Because the predictions follow the pilot, a confirmation is a replication on 50 independent seeds "
    f"of the same toy, not a test of a prediction made without data. Its value is that it is decided by "
    f"fixed rules on seeds that played no part in choosing the grid or the margins. A refutation would "
    f"show that the pilot was not representative. S1 checks the reference dependence that the v3.3 "
    f"exploratory analysis found; S2 and S3 ask whether {lp} catches up as the overlay grows; S4 checks "
    f"that the result does not rest on the ad hoc fit noise. D1 quantifies the x = 0 cost relevant to "
    f"the Upgrade I hypothesis (Section 8.2); D2 checks that the finer grid does not by itself change "
    f"arm T materially. Secondary and Diagnostic predictions do not enter the verdict."))

S.append(P("5.2 Interpretation Map", sH2))
imap = [
    ["C1 ✓, C2 ✓, C3 ✓", "SUPPORTED", "The v3.2 ordering was reproduced with the measured longitudinal input under the v3.4 toy protocol. "
     "The v3.3 grid ceiling materially affected its x = 0 comparison."],
    ["C2 ✓, C1 or C3 ✗", "PARTIAL", "The full tag still degrades less than λ<sub>pos</sub>, but either the "
     "measured input increases its degradation by 0.01 or more beyond arm T (C1 ✗), or it no longer gives the better toy UL "
     "proxy at x = 0 (C3 ✗)."],
    ["C2 ✗", "NOT SUPPORTED", "With the measured fit term and the extended grid, the full tag does not "
     "degrade at least 0.005 less than λ<sub>pos</sub>; the v3.2 ordering is not shown to survive."],
]
S.append(make_table(H(["Core outcome", "Verdict", "Reading"]),
                    [[P(a, sTD), P(b, sTDB), P(c, sTDL)] for a, b, c in imap], [32*mm, 28*mm, 100*mm]))

S.append(P("5.3 Decision Rules", sH2))
for t in [
    "• <b>Order.</b> Phase 1 computes arms T and I on the registered grid and evaluates G0 and G1. Phase 2 "
    "runs only if both pass: arms T, M and M0 on the v3.4 grid, with the original scan re-run on the "
    "registered grid for G2. G3 is then evaluated on the Phase 2 output.",
    "• <b>Gate failures.</b> If G0, G1 or G2 fails, every prediction is NOT EVALUATED and the run is "
    "reported as a code failure. If G3 fails, every prediction is NOT EVALUABLE and the verdict is "
    "INDETERMINATE (grid ceiling); all values are still reported, and a re-run with a larger grid would "
    "be a declared deviation.",
    "• <b>Thresholds.</b> Differences are rounded to 10 decimals before comparison; a value equal to a "
    "margin counts as REFUTED (C1: 0.01; C2: −0.005; C3, S3: 1; D1: 1.02; D2: 0.01). S2 is the exception: "
    "a step of exactly −0.0005 passes, because S2 is a tolerance (≥ −0.0005), not a margin.",
    "• <b>Non-finite values</b> give NOT EVALUABLE (null in the JSON), distinct from REFUTED.",
    "• <b>Overall verdict.</b> NOT EVALUATED if G0–G2 fail; INDETERMINATE if G3 fails or any of C1–C3 is "
    "NOT EVALUABLE; NOT SUPPORTED if C2 is refuted; SUPPORTED if C1–C3 are all confirmed; PARTIAL "
    "otherwise. The runner writes the verdict to the scorecard CSV and the results JSON.",
    "• <b>Reporting.</b> All predictions and all registered-grid values are reported. Any deviation is "
    "listed in the post-registration.",
]:
    S.append(P(t, sBullet))

# ── 6. Limits ──
S.append(P("6. Interpretive Limits", sH1))
for t in [
    "• The predictions were written after a pilot on 20 seeds of the same toy (Section 3.5). The registered "
    "seeds are statistically independent of the pilot seeds, but not of the model; a confirmation shows "
    "that the pilot replicates, not that the model is right.",
    f"• Only the longitudinal fit-term input is measured; the transverse component Δχ<super>2</super><sub>T"
    f"</sub> still uses generated track directions. The overlay is the nominal, uncalibrated v3.2 overlay "
    f"without fake vertices. x is a toy label.",
    "• A grid of step 1 still discretises λ; G3 guards against the ceiling, not against residual step "
    "effects, which the pilot shows to be at the 0.1% level for arm T (D2).",
    f"• C1–C3 compare relative degradation and the x = 0 ordering. The absolute ordering at x &gt; 0 is "
    f"given by {RM}(x) (S2, S3). No statement about a real experiment follows from the verdict.",
]:
    S.append(P(t, sBullet))

# ── 7. Outputs ──
S.append(P("7. Archived Code and Outputs", sH1))
S.append(P(
    "run_v34_prereg.py (runner, with --closure and --smoke modes); prefreeze_grid_scan_v34.py and its "
    "output prefreeze_grid_scan_v34.json (seeds 0–19); analyze_prefreeze_v34.py and pilot_metrics_v34.py "
    "with their text outputs; logic_tests_v34.py with its output; v34_prefreeze_closure.json (Phase 1 "
    "gates); generate_v34_prereg.py (this document); the unchanged v3.3 modules run_v33_prereg.py and "
    "fitterm_v33.py, the v3.2 modules run_v32_prereg.py and pileup_v32.py, the archived v3.2 per-seed "
    "reference, and the three frozen modules. The runner verifies MD5s before running. The registered "
    "run writes v34_prereg_results.json, v34_prereg_per_seed.csv and v34_prereg_prediction_scorecard.csv."))

# ── 8. Future directions ──
S.append(P("8. Future Directions", sH1))
S.append(P("8.1 Programme after v3.4", sH2))
for t in [
    f"• <b>Test the normalisation explanation of the falling conversion median {d3}</b> (pull normalised "
    f"by {sz} rather than {szp}; spread of conversion positions inside a disk varied).",
    "• <b>Measured transverse component.</b> The same measured-quantity treatment for "
    "Δχ<super>2</super><sub>T</sub>.",
    "• <b>Timing-aware pile-up.</b> The overlay acting on the pile-up remaining after a time window "
    "(Upgrade II: hit time-resolution target 50 ps, track time-stamp target about 20 ps, example window "
    "about 30 ps [E12, E13, E14]), built on the measured-quantity fit term.",
    "• <b>Material-budget variation</b>, including the Upgrade II scenarios (modules 0.8% X<sub>0</sub> with "
    "a ≤75 μm cylindrical RF shield; the Low scenario 1.6% X<sub>0</sub> with a 150 μm corrugated shield) [E12].",
    "• <b>Independent strength axis</b>, <b>fake-vertex component</b>, and the <b>geometry programme</b> "
    "(LHCb VELO-like geometry v4.0; FCC-ee-like scenario v5.0; the VELO TDR is expected in the first "
    "quarter of 2027 [E14]). Each should use the measured-quantity fit term and the v3.4 grid, or a grid "
    "checked against the same ceiling criterion.",
    "• <b>Retained directions.</b> All v3.1 and v3.2 future directions carried forward in the v3.3 "
    "post-registration (Section 8.3) stay in force; v3.4 does not test them.",
]:
    S.append(P(t, sBullet))

S.append(P("8.2 Possible Implications for LHCb (Hypotheses, Not Tested Here)", sH2))
S.append(P("Carried forward from the v3.2 and v3.3 records. Neither v3.2, v3.3 nor v3.4 is calibrated to "
           "an LHCb operating regime; these are open questions, not results.", sBox))
S.append(P(
    f"• <b>Upgrade I.</b> Where pile-up is comparatively low, a position-only tag might be a cheap "
    f"approximation. v3.3 could not measure the x = 0 gap with a measured fit term because of the grid "
    f"ceiling. v3.4 measures it ({RM}(0), C3; pilot {f4(PV[('M', 0, 'R')][0])}, i.e. in the pilot, at x = 0 without overlay, the "
    f"position-only toy UL proxy was about {(PV[('M', 0, 'R')][0] - 1) * 100:.1f}% higher than the full tag's) and the x = 0 cost of the measured "
    f"fit term itself (D1).", sBullet))
S.append(P(
    "• <b>Upgrade II.</b> Per-track timing might suppress the pile-up that degrades a vertex-based fit. "
    "If v3.4 confirms that the measured fit term preserves the v3.2 ordering, the timing-aware overlay "
    "can be built on it directly.", sBullet))
S.append(P(
    "LHCb Upgrade II parameters for reference [E12, E13, E14]: levelled pile-up 42 at 1.5 × "
    "10<super>34</super> cm<super>−2</super>s<super>−1</super> and 28 at 1.0 × 10<super>34</super>, about "
    "30 in Run 5 per the 2026 status report; installation in LS4 (2034–2035), physics from 2036.",
    sCaption))

# ── 9. DOI chain ──
S.append(P("9. DOI Chain", sH1))
chain = [
    ("<b>v3.4 prereg</b>", PREREG_DOI, "Measured-Quantity Fit Term on an Extended Threshold Grid (this document)"),
    ("v3.3 post-reg", V33_POST, "Measured-Quantity Fit Term Under Toy Pile-Up — results (NOT SUPPORTED; grid-ceiling flaw)"),
    ("v3.3 prereg", V33_PRE, "Measured-Quantity Fit Term Under Toy Pile-Up"),
    ("v3.2 post-reg", "10.5281/zenodo.24694717", f"{lp} Robustness Under Toy Pile-Up — results"),
    ("v3.2 prereg", "10.5281/zenodo.24650330", f"{lp} Robustness Under Toy Pile-Up"),
    ("v3.1 post-reg", "10.5281/zenodo.24627125", f"{lp}-Only Sensitivity &amp; C2 results"),
    ("v3.1 prereg", "10.5281/zenodo.24614000", f"{lp}-Only Sensitivity &amp; C2 prereg"),
    ("v3.0 post-reg", "10.5281/zenodo.24581149", "Δχ² Profiling results"),
    ("v3.0 prereg", "10.5281/zenodo.24554495", "Δχ² Profiling prereg"),
]
S.append(make_table(H(["Version", "DOI", "Description"]),
                    [[P(a, sTDB if a.startswith('<b>') else sTD), P(b, sTD), P(c, sTDL)] for a, b, c in chain],
                    [28*mm, 50*mm, 82*mm]))
S.append(P("Earlier versions (v2.0–v2.9) are listed in the v3.1 pre-registration DOI chain.", sCaption))

# ── 10. References ──
REFS = [
    "[E1] J. Alimena et al., arXiv:2610.38932 [hep-ph] (2026).",
    "[E3] A. L. Read, J. Phys. G 28 (2002) 2693.",
    "[E5] NumPy v1.26, numpy.org. [E6] ReportLab v5.0.1, reportlab.com. [E7] SciPy v1.14, scipy.org.",
    "[E12] LHCb Collaboration, LHCb Upgrade II Scoping Document, CERN-LHCC-2024-010, LHCB-TDR-026 "
    "(14 March 2025), doi:10.17181/CERN.2RXP.HDK0.",
    "[E13] LHCb Collaboration, Technology developments for LHCb Upgrade II, LHCb-PUB-2025-002, "
    "arXiv:2504.03088 [hep-ex] (2025).",
    "[E14] N. Harnew for the LHCb Collaboration, LHCb Upgrade II: status and physics prospects, "
    "LHCb-PROC-2026-002, arXiv:2611.35278 [hep-ex] (2026).",
    f"[I1] W. S. Paik, v3.3 post-registration, DOI: {V33_POST} (Section 5.1 grid ceiling; Section 8.1 "
    "first and second new directions — motivate this study).",
    f"[I2] W. S. Paik, v3.3 pre-registration, DOI: {V33_PRE}.",
    "[I3] W. S. Paik, v3.2 post-registration, DOI: 10.5281/zenodo.24694717.",
]
S.append(KeepTogether([P("10. References", sH1), P(REFS[0])]))
for r in REFS[1:]:
    S.append(P(r))

S.append(Spacer(1, 5*mm))
S.append(HRFlowable(width="100%", thickness=0.5, color=GREY))
S.append(P(f"Frozen simulation modules unchanged since v3.0 (MD5-verified). Pre-registration: DOI "
           f"{PREREG_DOI}. Predecessor: DOI {V33_POST} (v3.3 post-registration).", sFooter))
doc.build(S)
print(OUT_PDF)
