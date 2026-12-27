# Falsifier dry-run (synthetic measurements)

Falsifier threshold: FALSIFIER_NM = 24 nm (2 x rescue+topo MAE = 23.8 nm).
Synthetic protocol: 3 replicates, measured = pred + N(0, 2.0 nm), seed = 7.
In-domain molecules: 625; donor-free controls found: 600 (25 have no H-donor analog).

## Baseline (clean synthetic measurements, no injection)
- F1 (measured < pred - 24 nm) fires: 0 / 625  (expect 0 -> no false positives)
- F2 (D+A red-shift vs C1 <= 0 nm) fires: 108 / 600  (expect ~0, but NOT 0 -- see decomposition)
- F2 shift distribution: mean = +33.0 nm, min = -23.9 nm, max = +125.5 nm.
- F2 decomposition: donor==H (acceptor-only reference) 49/100 fire; real donors 59/500 fire.

### Why F2 is not a clean baseline check (honest finding)
1. **donor==H molecules** are themselves the donor-free analog -> the D+A red-shift is 0 by construction, so F2 fires ~50% from measurement noise alone. These are reference molecules, not D+A tests.
2. **Real donors on some cores** (diazine/para-like dominated): the rescue+topo model, driven by the xtb gap, predicts the donor-FREE analog REDDER than the D+A molecule (the amine donor raised the computed gap, e.g. diazine NMe2 2.37 eV vs H 1.86 eV). A correct measurement then gives a negative shift -> F2 fires -> the model is falsely falsified on these.
=> F2 has a built-in false-falsification risk. Recommendation: treat F1 as the primary falsifier (clean: 0 false positives) and F2 as secondary, OR widen the F2 threshold / exclude diazine para-like.

## Injected caseA (measured = pred - 30 nm): F1 must fire
- fired: 10 / 10  (expect 10/10)
  - L0991: pred = 383.4 nm, measured = 352.6 nm, F1 = FIRE
  - L0561: pred = 408.5 nm, measured = 378.6 nm, F1 = FIRE
  - L0616: pred = 408.5 nm, measured = 378.3 nm, F1 = FIRE
  - L0675: pred = 442.8 nm, measured = 412.8 nm, F1 = FIRE
  - L0863: pred = 363.2 nm, measured = 333.5 nm, F1 = FIRE

## Injected caseB (no donor red-shift, shift = -5 nm): F2 must fire
- fired: 10 / 10  (expect 10/10)
  - L0747: ctrl_pred = 376.1 nm, measured_DA = 371.1 nm, shift = -5.0 nm, F2 = FIRE
  - L0455: ctrl_pred = 315.2 nm, measured_DA = 310.2 nm, shift = -5.0 nm, F2 = FIRE
  - L0793: ctrl_pred = 375.5 nm, measured_DA = 370.5 nm, shift = -5.0 nm, F2 = FIRE
  - L0152: ctrl_pred = 324.1 nm, measured_DA = 319.1 nm, shift = -5.0 nm, F2 = FIRE
  - L0520: ctrl_pred = 329.9 nm, measured_DA = 324.9 nm, shift = -5.0 nm, F2 = FIRE

## Template-column validation
- measurements_template.csv carries: id, canonical_smiles, pred_lmax_nm, measured_lmax_nm, measured_emax_eV, measured_blank_nm, solvent, method, ... (fixed columns).
- dry-run consumes exactly these columns -> end-to-end link verified.

## Verdict
- caseA F1 detection: 10/10; caseB F2 detection: 10/10; baseline F1 false-positives: 0.
- F1 is clean: 0 false positives on 625 clean synthetic measurements, 10/10 detection on injected bad cases.
- F2 detects injected cases (10/10) but fires on 108/600 clean baseline molecules (donor==H references + model-inverted donor effect on diazine) -> F2 is a SECONDARY falsifier, flagged honestly above.
- PASS: injected-bad detection + clean-F1; F2 caveat documented.

Provenance: pred=computed(rescue+topo, fit_coeffs.json); synthetic measurements=estimated(noise, seed 7); F1/F2 logic=computed(bench_handoff.py).