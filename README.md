# ALP-ttbar Toy MC v3.4 — Post-Registration

**Measured-Quantity Fit Term on an Extended Threshold Grid — Results**

- DOI: [10.5281/zenodo.24827079](https://doi.org/10.5281/zenodo.24827079)
- Pre-registration: [10.5281/zenodo.24772514](https://doi.org/10.5281/zenodo.24772514)
- Predecessor: v3.3 post-registration, [10.5281/zenodo.24750810](https://doi.org/10.5281/zenodo.24750810)
- Date: 2026-12-05
- Author: W. S. Paik (Independent Researcher, Auckland, New Zealand)

A toy Monte Carlo study (displaced ALP → e⁺e⁻ in tt̄), not a detector simulation.

## Result

**Registered verdict: SUPPORTED.** All four gates passed and all nine predictions were confirmed.
The registered run (seeds i = 50–99) started at 2026-12-04 11:32:15 UTC, about two hours after the GitHub
commit of the pre-registration (2026-12-04 09:32:32 UTC); the Zenodo record lists 2026-12-03 as its publication
date. It used files MD5-identical to the published archive. A second execution from a fresh copy of that archive
gave byte-identical per-seed and scorecard CSV files and a results JSON identical except for timing fields.

| ID | Registered criterion | Observed (mean ± seed SD, 50 seeds) | Status |
|---|---|---|---|
| G0 | arm I equals arm T exactly | 0 mismatches | PASS |
| G1 | 500 archived v3.2 rows reproduced (relative 1e-9) | max deviation 0 | PASS |
| G2 | vectorised scan = original scan on the registered grid | max relative deviation 1.1e-12 | PASS |
| G3 | best cut at λ = 100 with B > 0 in ≤ 5% of seeds | 0% (largest best cut λ = 29) | PASS |
| C1 | D_full^M(200) − D_full^T(200) < +0.01 (one-sided) | +0.0042 ± 0.0011 | CONFIRMED |
| C2 | D_full^M(200) − D_pos(200) < −0.005 | −0.0156 ± 0.0012 | CONFIRMED |
| C3 | R_UL^M(0) > 1 | 1.0338 ± 0.0012 | CONFIRMED |
| S1 | C1 and C2 with reference x = 50 | +0.0034; −0.0105 | CONFIRMED |
| S2 | R_UL^M steps in x ≥ −0.0005 | smallest step +0.0025 | CONFIRMED |
| S3 | R_UL^M(400) > 1 | 1.0577 | CONFIRMED |
| S4 | C1 and C2 in arm M0 | +0.0036; −0.0163 | CONFIRMED |
| D1 | UL_full^M(0) / UL_full^T(0) < 1.02 | 1.0043 | CONFIRMED |
| D2 | \|R_UL^T(0) v3.4 grid − registered grid\| < 0.01 | 0.0008 | CONFIRMED |

## Interpretation

Under the v3.4 toy protocol, the v3.2 ordering was reproduced with the measured longitudinal input, and
the v3.3 grid ceiling materially affected its x = 0 comparison. On the registered grid the same seeds
give R_UL^M(0) = 0.5305 (the v3.3 value); on the v3.4 grid the arm-M best cut at x = 0 is λ = 28–29. At x = 25 the arm-M
best cut also exceeds the old ceiling in 35/50 seeds (M0: 29/50), lowering the full-tag UL proxy by about 4.2%.

- The predictions were written after a pilot on pre-freeze seeds 0–19. Every registered value lies
  within 0.0006 of its pilot value, so the result is a replication on independent seeds of the same toy,
  decided by fixed rules, not the confirmation of a prediction made without data.
- This does not show that the v3.3 verdict was wrong under the v3.3 protocol.
- The transverse fit-term component still uses generated directions, and the overlay is the uncalibrated
  v3.2 overlay. No statement about a real detector follows.
- Clarification: the pre-registration abstract says "with the binding removed". The design guarantees
  only G3; in the pilot and in the registered run no seed reached the ceiling (best cut ≤ 29), so the
  statement held for the data, not by design (PDF §7).

## Possible implications for LHCb (hypotheses, not tested here)

Upgrade I: without overlay the position-only toy UL proxy is about 3.4% higher than the full tag's with
the measured fit term (3.8% with the truth-based term). Upgrade II: the full tag keeps its advantage as
the overlay grows (R_UL^M = 1.0577 at x = 400), so a timing-aware overlay can now be built on the
measured fit term. Neither v3.3 nor v3.4 is calibrated to any LHCb operating regime.

## Contents

```
├── ALP-ttbar_Toy-MC_v3.4_Post-Registration_Measured-Quantity-Fit-Term-on-an-Extended-Threshold-Grid_Results_2026-12-05.pdf
├── README.md
├── v34_prereg_results.json              (registered run: gates, aggregates, predictions, per-seed rows)
├── v34_prereg_per_seed.csv              (registered run: per-seed rows, arms T, M, M0)
├── v34_prereg_prediction_scorecard.csv  (registered run: scorecard and verdict)
├── registered_run.log                   (registered run log)
├── registered_run_start_utc.txt         (start time of the registered run)
├── reproduction/                        (second execution from a fresh unzip of the published archive)
├── closure_run_registered.log, v34_postpub_closure_rerun.json
│                                        (--closure re-run before the registered run; PDF §2)
├── generate_v34_postreg.py              (this report; reads the files above)
├── updates_v32.py, updates_v33.json, v31_future_directions.json
│                                        (carried-forward future directions and update notes, verbatim)
├── run_v34_prereg.py, prefreeze_grid_scan_v34.py, prefreeze_grid_scan_v34.json, prefreeze_run.log,
│   analyze_prefreeze_v34.py, prefreeze_analysis_output.txt, pilot_metrics_v34.py,
│   pilot_metrics_output.txt, logic_tests_v34.py, logic_tests_v34_output.txt,
│   v34_prefreeze_closure.json, closure_run.log, smoke_run.log, generate_v34_prereg.py
│                                        (pre-registration archive, unchanged)
├── run_v33_prereg.py, fitterm_v33.py    (unchanged v3.3 modules)
├── run_v32_prereg.py, pileup_v32.py, v32_prereg_per_seed.csv   (unchanged v3.2 files)
└── frozen/                              (MD5-verified, unchanged since v3.0)
    ├── endcap_sim.py   (MD5: 7daa81b2723a1c13df68ee69b428c2d0)
    ├── mtag_v24.py     (MD5: 39451a2189d71ec4a9d5990eacb54c6e)
    └── mtag_v22.py     (MD5: a687701efe4476a999e27b32341c8c39)
```

## Reproducing

```bash
pip install numpy scipy matplotlib reportlab
python run_v34_prereg.py            # registered run (~23 min on 2 cores); overwrites the result files
python generate_v34_postreg.py      # rebuild the PDF from the result files
```

PDF generation requires the DejaVu Sans fonts. Regenerating the PDF locally may give a different hash
(embedded timestamps, font paths).

## PDF SHA-256

```
0f8db46ac59e4f3ff6061d4bef46ce152bfa135d923ce6d2ed58498047fd2f94
```

## License

Text and figures: CC BY 4.0. Code: MIT.

## Reproduction & Frozen Modules Note
- Reproduction outputs in `reproduction/` (`reproduction_run.log`, `v34_prereg_per_seed.csv`, `v34_prereg_prediction_scorecard.csv`, `v34_prereg_results.json`): the per-seed and scorecard CSV files are byte-identical to the root reference outputs, and the results JSON is identical except for timing fields.
- Frozen modules in `frozen/` (`endcap_sim.py`, `mtag_v22.py`, `mtag_v24.py`) originate from prior fixed versions (`v2.2`/`v2.4`) and remain unchanged; MD5 checks pass in `reproduction/reproduction_run.log`.
- Reproduction run: all gates G0–G3 PASS (G2 max rel. dev. 1.1e-12), same overall verdict as the registered run.
