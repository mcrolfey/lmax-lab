# Out-of-domain second calibration (transferability stress test)

Anchors: 21 total = 13 pi-conjugated (rescue domain) + 8 out-of-domain (n-orbital classes: aminoazobenzene, malononitrile, arylidenemalononitrile).
Units: Emax(eV) = 1239.84 / lambda_max(nm). Provenance: gap=computed(xtb_gfn2); lmax=anchor(cited); fit=computed(OLS); transfer=computed(rescue+topo coeffs).

## Part 1 — TRANSFER: rescue+topo model (fit on 13 pi) applied to the 8 OOD anchors

Coeffs (data/fit_coeffs.json rescue_Emax_gap_ncp_topo): a=0.4566, b=-0.0362, d_topo=-0.2283, intercept=2.8615.

- A14 Azobenzene [aminoazobenzene]: gap=0.7732 eV, ncp=14, topo=0 -> pred=457.8 nm, meas=319 nm, resid=+138.8 nm
- A15 4-Aminoazobenzene [aminoazobenzene]: gap=0.8125 eV, ncp=15, topo=1 -> pred=503.6 nm, meas=384 nm, resid=+119.6 nm
- A16 4-Dimethylaminoazobenzene (butter yellow) [aminoazobenzene]: gap=0.8198 eV, ncp=15, topo=1 -> pred=502.9 nm, meas=450 nm, resid=+52.9 nm
- A17 Methyl red [aminoazobenzene]: gap=0.9849 eV, ncp=18, topo=1 -> pred=509.8 nm, meas=430 nm, resid=+79.8 nm
- A18 Malononitrile [malononitrile]: gap=5.4668 eV, ncp=2, topo=0 -> pred=234.6 nm, meas=267 nm, resid=-32.4 nm
- A19 Benzylidenemalononitrile [arylidenemalononitrile]: gap=2.6071 eV, ncp=12, topo=0 -> pred=342.7 nm, meas=305 nm, resid=+37.7 nm
- A20 4-Nitrobenzylidenemalononitrile [arylidenemalononitrile]: gap=2.4773 eV, ncp=15, topo=1 -> pred=384.8 nm, meas=310 nm, resid=+74.8 nm
- A21 4-(Dimethylamino)benzylidenemalononitrile [arylidenemalononitrile]: gap=1.9518 eV, ncp=13, topo=1 -> pred=405.9 nm, meas=440 nm, resid=-34.1 nm

**Transfer MAE = 71.3 nm, R2(nm) = -0.453.**

Per-class transfer MAE (nm):
- aminoazobenzene (n=4): MAE=97.8 nm, mean resid=+97.8 nm
- malononitrile (n=1): MAE=32.4 nm, mean resid=-32.4 nm
- arylidenemalononitrile (n=3): MAE=48.8 nm, mean resid=+26.1 nm

Interpretation: azo anchors (N=N lone pairs / n-pi* mixing) transfer catastrophically (azobenzene pred ~458 nm vs meas 319 nm, +139 nm) because the pi KS gap is decoupled from the pi-pi* band. Malononitrile (C#N n-orbitals push HOMO up) transfers moderately. This confirms the n-orbital exclusion was correct: the rescue+topo model does NOT transfer across the n-orbital boundary.

## Part 2 — OOD-ONLY fit (8 anchors, 3 classes, thin data)

OOD scaffold split: 3 unique BM scaffolds (x1, c1ccc(N=Nc2ccccc2)cc1x4, c1ccccc1x3); split_hash = 15ec886c4e7c5899...

### Emax = a*gap + b*ncp + c
- coeffs [a, b, (d_topo), intercept] = [0.2573, -0.0269, 3.3741] (intercept fitted; matches rescue structure)
- in-sample R2(Emax) = 0.568, MAE = 40.7 nm
- LOSO-class R2(Emax) = -1.153 (MAE 114.1 nm)
- LOSO-scaffold R2(Emax) = -1.153 (MAE 114.1 nm)

### Emax = a*gap + b*ncp + d_topo*topo + c
- coeffs [a, b, (d_topo), intercept] = [0.397, 0.0782, -0.9088, 2.2982] (intercept fitted; matches rescue structure)
- in-sample R2(Emax) = 0.815, MAE = 28.7 nm
- LOSO-class R2(Emax) = -0.430 (MAE 93.1 nm)
- LOSO-scaffold R2(Emax) = -0.430 (MAE 93.1 nm)

## Gate + honest flags
- OOD-only fit has 8 anchors / 3 classes (4 aminoazobenzene share 1 azobenzene scaffold; 3 arylidenemalononitrile share 1 benzene scaffold). LOSO folds are thin -> unstable estimates.
- The TRANSFER R2(nm) = -0.453 and MAE = 71.3 nm are the headline: the pi-rescue model does NOT transfer to n-orbital classes.
- Recommendation: keep OOD library members (azo-linker / malononitrile) flagged as extrapolation in candidates.csv (in_domain=0), as the main pipeline already does. A dedicated OOD calibration is feasible only with more anchors (thin-data risk flagged).

Provenance: gap=computed(xtb_gfn2); lmax=anchor(cited); OOD fit=computed(OLS lstsq); transfer=computed(rescue+topo coeffs); noise-free (no synthetic data).