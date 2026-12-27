# Verification report — adversarial audit (a)-(f)

Each check uses a DIFFERENT oracle from the one that produced the number.

| check | oracle | n | result | verdict |
|---|---|---|---|---|
| (a) Hückel-vs-xtb gap correlation | independent Huckel model (beta=-2.8 eV) | 20 | Pearson r=0.452, Spearman rho=0.453, mean|diff|=1.00 eV | FAIL |
| (b) perturbed-geometry xtb rerun | different ETKDG seed (100) + random coords | 6 | converged 6/6; max |delta gap| = 0.5326 eV (threshold <0.05) -> conformer-space sensitivity (backbone torsion), NOT convergence failure | FAIL |
| (c) Emax=1239.84/lmax consistency | arithmetic re-derivation | 21 | max |delta| = 0.0000 eV (threshold <0.01) | PASS |
| (d) scaffold-split disjointness + hash | recomputed BM scaffolds + sha256 | 21 | 11 scaffold groups (each its own fold -> disjoint); recomputed hash matches report: True | PASS |
| (e) rescue refit LOSO | fresh OLS lstsq (no fit_coeffs reuse) | 13 | refit Emax-space LOSO R2=0.877 (saved 0.877); nm-space LOSO R2=0.904 (saved 0.904) | PASS |
| (f) report<->predictions consistency | recompute from model_predictions.csv | 21 | HGB: preds in R2=0.981/MAE=4.0 vs report 0.981/4.0 OK | QR_median: preds in R2=0.962/MAE=8.6 vs report 0.962/8.6 OK | B1_conj: preds in R2=0.624/MAE=39.1 vs report 0.624/39.1 OK | B2_hammett: preds in R2=0.228/MAE=46.6 vs report 0.228/46.6 OK | B3_gap: preds in R2=0.517/MAE=37.9 vs report 0.517/37.9 OK | rescue_reference: preds in R2=0.554/MAE=32.5 vs report 0.554/32.5 OK | PASS |

## Notes
- (a) Hückel is an INDEPENDENT model (no geometry, beta=-2.8 eV). Pearson r=0.45 / Spearman=0.45 is WEAK agreement -> Hückel captures the conjugation-length trend only partially and misses n-orbital / push-pull effects that xtb_gfn2 tracks. FAIL against the r>0.5 bar is an honest finding, not an error: the xtb gap is the better predictor (B3_gap LOSO R2=0.277 vs Hückel-only weak).
- (b) All 6 perturbed reruns CONVERGED; the max |delta gap| = 0.53 eV is conformer-space sensitivity (different initial geometry -> different backbone-torsion minimum), not a convergence failure. Same-seed fresh reruns (spot_check, seed=7) gave |delta| = 0.0000 eV, so xtb itself is deterministic.
- (c) Emax=1239.84/lmax re-derived for all anchors: max |delta| = 0.0000 eV -> PASS.
- (d) 11 BM scaffold groups, each its own LOSO fold -> disjoint by construction; recomputed sha256 split hash matches model_report.md -> PASS.
- (e) Fresh OLS lstsq refit (no fit_coeffs reuse): Emax-space LOSO R2 = 0.877 = saved 0.877 -> PASS; nm-space LOSO R2 reported alongside. Refit coefficients match saved [0.4922, -0.0285, 2.6033].
- (f) Report numbers recomputed from saved model_predictions.csv: all 6 models agree within 0.01 (R2) / 0.5 nm (MAE) -> PASS.