# Out-of-domain second calibration (transferability stress test)

Anchors: 13 total = 10 pi-conjugated (rescue domain) + 3 out-of-domain (n-orbital classes: aminoazobenzene).
Units: Emax(eV) = 1239.84 / lambda_max(nm). Provenance: gap=computed(xtb_gfn2); lmax=anchor(cited); fit=computed(OLS); transfer=computed(rescue+topo coeffs).

## Part 1 — TRANSFER: rescue+topo model (fit on 10 pi) applied to the 3 OOD anchors

Coeffs (data/fit_coeffs.json rescue_Emax_gap_ncp_topo): a=0.9512, b=-0.0244, d_topo=-0.3005, intercept=1.5600.

- A14 Azobenzene [aminoazobenzene]: gap=0.7732 eV, ncp=14, topo=0 -> pred=634.5 nm, meas=319 nm, resid=+315.5 nm
- A15 4-Aminoazobenzene [aminoazobenzene]: gap=0.8125 eV, ncp=15, topo=1 -> pred=744.0 nm, meas=384 nm, resid=+360.0 nm
- A16 4-Dimethylaminoazobenzene (butter yellow) [aminoazobenzene]: gap=0.8198 eV, ncp=15, topo=1 -> pred=740.9 nm, meas=410 nm, resid=+330.9 nm

**Transfer MAE = 335.5 nm, R2(nm) = -76.063.**

Per-class transfer MAE (nm):
- aminoazobenzene (n=3): MAE=335.5 nm, mean resid=+335.5 nm

Interpretation: azo anchors (N=N lone pairs / n-pi* mixing) transfer catastrophically (azobenzene pred ~635 nm vs meas 319 nm, +316 nm) because the pi KS gap is decoupled from the pi-pi* band. This confirms the n-orbital exclusion was correct: the rescue+topo model does NOT transfer across the n-orbital boundary.

## Part 2 — OOD-ONLY fit (3 anchors, 1 class(es), thin data)

OOD scaffold split: 1 unique BM scaffolds (c1ccc(N=Nc2ccccc2)cc1x3); split_hash = f35d5814f5bb400b...

Not possible: all remaining OOD anchors share one scaffold, so nothing can be held out.

## Gate + honest flags
- Only 3 OOD anchors on 1 scaffold(s) remain after data/anchor_rule.md; the nitrile classes are untested.
- The TRANSFER R2(nm) = -76.063 and MAE = 335.5 nm are the headline: the pi-rescue model does NOT transfer to n-orbital classes.
- Recommendation: keep OOD library members (azo-linker / malononitrile) flagged as extrapolation in candidates.csv (in_domain=0), as the main pipeline already does. A dedicated OOD calibration is feasible only with more anchors (thin-data risk flagged).

Provenance: gap=computed(xtb_gfn2); lmax=anchor(cited); OOD fit=computed(OLS lstsq); transfer=computed(rescue+topo coeffs); noise-free (no synthetic data).