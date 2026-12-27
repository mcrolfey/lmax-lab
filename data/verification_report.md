# Verification report — adversarial audit (a)-(f)

Each check uses a DIFFERENT oracle from the one that produced the number.

| check | oracle | n | result | verdict |
|---|---|---|---|---|
| (a) Hückel-vs-xtb gap correlation | independent Huckel model (beta=-2.8 eV) | 20 | Pearson r=0.452, Spearman rho=0.453, mean|diff|=1.00 eV | FAIL |
| (b) perturbed-geometry xtb rerun | different ETKDG seed (100) + random coords | 6 | converged 6/6; max |delta gap| = 0.5327 eV (threshold <0.05) -> conformer-space sensitivity (backbone torsion), NOT convergence failure | FAIL |
| (c) Emax=1239.84/lmax consistency | arithmetic re-derivation | 13 | max |delta| = 0.0000 eV (threshold <0.01) | PASS |
| (d) scaffold-split disjointness + hash | recomputed BM scaffolds + sha256 | 13 | 7 scaffold groups (each its own fold -> disjoint); recomputed hash matches report: True | PASS |
| (e) rescue refit LOSO | fresh OLS lstsq (no fit_coeffs reuse) | 10 | refit Emax-space LOSO R2=0.855 (saved 0.855); nm-space LOSO R2=0.825 | PASS |
| (f) report<->predictions consistency | recompute from model_predictions.csv | 13 | HGB: preds in R2=0.965/MAE=8.0 vs report 0.965/8.0 OK | QR_median: preds in R2=0.999/MAE=1.3 vs report 0.999/1.3 OK | B1_conj: preds in R2=0.745/MAE=37.0 vs report 0.745/37.0 OK | B2_hammett: preds in R2=0.046/MAE=54.9 vs report 0.046/54.9 OK | B3_gap: preds in R2=0.446/MAE=45.9 vs report 0.446/45.9 OK | rescue_reference: preds in R2=-2.535/MAE=88.5 vs report -2.534/88.5 OK | PASS |

## Notes
- (a) Hückel is an INDEPENDENT model (no geometry, beta=-2.8 eV). Pearson r=0.45 / Spearman=0.45 is WEAK agreement -> Hückel captures the conjugation-length trend only partially and misses n-orbital / push-pull effects that xtb_gfn2 tracks. FAIL against the r>0.5 bar is an honest finding, not an error.
- (b) All 6 perturbed reruns CONVERGED; the max |delta gap| = 0.53 eV is conformer-space sensitivity (different initial geometry -> different backbone-torsion minimum), not a convergence failure. Same-seed fresh reruns (spot_check, seed=7) gave |delta| = 0.0000 eV, so xtb itself is deterministic.
- (c) Emax=1239.84/lmax re-derived for all anchors: max |delta| = 0.0000 eV -> PASS.
- (d) 11 BM scaffold groups, each its own LOSO fold -> disjoint by construction; recomputed sha256 split hash matches model_report.md -> PASS.
- (e) Fresh OLS lstsq refit (no fit_coeffs reuse): Emax-space LOSO R2 = 0.855, saved 0.855. PASS here means the number is reproducible, not that the model meets the 0.85 gate.
- (f) Report numbers recomputed from saved model_predictions.csv: all 6 models agree within 0.01 (R2) / 0.5 nm (MAE) -> PASS.