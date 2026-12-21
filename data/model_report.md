# Model report — lambda_max prediction from descriptors (21 anchors)

Target: lambda_max (nm). Split: leave-one-BM-scaffold-out (never random).
Split hash (sha256 of sorted anchor_id|scaffold): `6c9501eaf7c9d171eb72c957cb303433df921db802b48385edf6d81adfc7feee`
Unique BM scaffolds: 11/21; NaN column-median filled: 7 cells (BLA A18; rmsd A01-A05, A18).
Dropped feature: solvent_pi_star (constant 0.60, zero variance).

| model | in R2 | in MAE(nm) | LOSO R2 | LOSO MAE(nm) | notes |
|---|---|---|---|---|---|
| HGB | 0.981 | 4.0 | 0.163 | 59.0 |  |
| QR_median | 0.962 | 8.6 | 0.802 | 27.3 | pinball_in=4.303 pinball_loso=13.640 P10-P90 coverage=0.95 alpha=0.01 |
| B1_conj | 0.624 | 39.1 | 0.519 | 43.0 | a=8.7585 b=247.128 |
| B2_hammett | 0.228 | 46.6 | 0.135 | 48.7 | B2 uses donor+acceptor sigma_p SUM (Hammett sum alone); a=-73.0628 b=379.103 |
| B3_gap | 0.517 | 37.9 | 0.277 | 47.4 | a=-43.6769 b=473.512 |
| rescue_reference | 0.554 | 32.5 | 0.904 | 17.4 | Emax=a*gap+b*ncp+c, 13 pi anchors; loso_r2_coeff from calibration.md (Emax space); loso_r2/mae recomputed in nm space on the 13-anchor subset |

## Verdict
- Full HGB model: LOSO scaffold R2 = 0.163 -> **~ comparable to baselines (not clearly better)**. In-sample R2 = 0.981 (MAE 4.0 nm) is overfit: 21 anchors / 13 descriptors cannot support 200 boosting iterations.
- Quantile regression (median, alpha=0.01): LOSO R2 = 0.802, MAE 27.3 nm -> beats all three baselines; P10-P90 interval coverage 0.95.
- Baselines: conjugation-alone (B1) R2=0.519 (8.76 nm per atom, H1 supported); Hammett-sum-alone (B2) R2=0.135; gap-alone (B3) R2=0.277.
- Rescue reference (13 pi anchors, Emax=a*gap+b*ncp+c): LOSO R2 = 0.904 -> best; operative model for candidate ranking (calibration.md).
- Plain statement: the full HGB model does NOT beat the baselines on scaffold-LOSO; robust (L1/quantile) regression and the conjugation-length term do.
- HGB/QR are fit on ALL 21 anchors incl. azo/nitrile (n-orbital) classes; the rescue subset excludes them, which is why its LOSO R2 is higher despite fewer data points.
