# Falsifier dry-run (synthetic measurements)

Falsifier threshold: FALSIFIER_NM = 20 nm (2 x rescue+topo MAE).
Synthetic protocol: 3 replicates, measured = pred + N(0, 2.0 nm), seed = 7.
In-domain molecules: 625; donor-free controls found: 600 (25 have no H-donor analog).

## Baseline (clean synthetic measurements, no injection)
- F1 (measured < pred - 20 nm) fires: 0 / 625  (expect 0 -> no false positives)
- F2 (D+A red-shift vs C1 <= 0 nm) fires: 111 / 600  (expect ~0, but NOT 0 -- see decomposition)
- F2 shift distribution: mean = +59.2 nm, min = -63.2 nm, max = +313.7 nm.
- F2 decomposition: donor==H (acceptor-only reference) 46/100 fire; real donors 65/500 fire.

### Why F2 is not a clean baseline check (honest finding)
1. **donor==H molecules** are themselves the donor-free analog -> the D+A red-shift is 0 by construction, so F2 fires ~50% from measurement noise alone. These are reference molecules, not D+A tests.
2. **Real donors on some cores** (diazine/para-like dominated): the rescue+topo model, driven by the xtb gap, predicts the donor-FREE analog REDDER than the D+A molecule (the amine donor raised the computed gap, e.g. diazine NMe2 2.37 eV vs H 1.86 eV). A correct measurement then gives a negative shift -> F2 fires -> the model is falsely falsified on these.
=> F2 has a built-in false-falsification risk. Recommendation: treat F1 as the primary falsifier (clean: 0 false positives) and F2 as secondary, OR widen the F2 threshold / exclude diazine para-like.

## Injected caseA (measured = pred - 26 nm): F1 must fire
- fired: 10 / 10  (expect 10/10)
  - L0991: pred = 373.0 nm, measured = 346.0 nm, F1 = FIRE
  - L0561: pred = 418.6 nm, measured = 392.5 nm, F1 = FIRE
  - L0616: pred = 418.6 nm, measured = 392.2 nm, F1 = FIRE
  - L0675: pred = 501.4 nm, measured = 475.2 nm, F1 = FIRE
  - L0863: pred = 376.6 nm, measured = 350.7 nm, F1 = FIRE

## Injected caseB (no donor red-shift, shift = -5 nm): F2 must fire
- fired: 10 / 10  (expect 10/10)
  - L0747: ctrl_pred = 358.8 nm, measured_DA = 353.8 nm, shift = -5.0 nm, F2 = FIRE
  - L0455: ctrl_pred = 286.8 nm, measured_DA = 281.8 nm, shift = -5.0 nm, F2 = FIRE
  - L0793: ctrl_pred = 347.5 nm, measured_DA = 342.5 nm, shift = -5.0 nm, F2 = FIRE
  - L0152: ctrl_pred = 304.1 nm, measured_DA = 299.1 nm, shift = -5.0 nm, F2 = FIRE
  - L0520: ctrl_pred = 313.2 nm, measured_DA = 308.2 nm, shift = -5.0 nm, F2 = FIRE

## Template-column validation
- measurements_template.csv carries: id, canonical_smiles, pred_lmax_nm, measured_lmax_nm, measured_emax_eV, measured_blank_nm, solvent, method, ... (fixed columns).
- dry-run consumes exactly these columns -> end-to-end link verified.

## Verdict
- caseA F1 detection: 10/10; caseB F2 detection: 10/10; baseline F1 false-positives: 0.
- F1 is clean: 0 false positives on 625 clean synthetic measurements, 10/10 detection on injected bad cases.
- F2 detects injected cases (10/10) but fires on 111/600 clean baseline molecules (donor==H references + model-inverted donor effect on diazine) -> F2 is a SECONDARY falsifier, flagged honestly above.
- PASS: injected-bad detection + clean-F1; F2 caveat documented.

Provenance: pred=computed(rescue+topo, fit_coeffs.json); synthetic measurements=estimated(noise, seed 7); F1/F2 logic=computed(bench_handoff.py).