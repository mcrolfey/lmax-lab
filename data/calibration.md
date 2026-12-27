# Calibration: gap -> lambda_max

n_anchors = 21 (all xtb_gfn2 converged; 0 estimated lmax rows; every lmax cited).
Units: Emax(eV) = 1239.84 / lambda_max(nm).
Provenance: gap=computed(xtb_gfn2); lmax=anchor(cited); fit=computed(OLS).

## MAIN gate (task spec): lambda_max = a*gap + b, all 21 anchors
- a = -42.6528 nm/eV, b = 468.5141 nm
- in-sample R2 = 0.4692, MAE = 38.39 nm
- leave-one-class-out R2 = 0.2329 (MAE 47.2 nm)
- leave-one-BM-scaffold-out R2 = 0.2727 (MAE 46.0 nm)
- GATE (LOSO >= 0.85): FAIL

## Supplementary: Emax = a*gap + b (eV units), all 21
- a = 0.4347 eV/eV, b = 2.4784 eV; in-sample R2 = 0.6061
- LOSO class R2 = 0.3987, LOSO scaffold R2 = 0.4286

## Diagnosis (gate FAIL)
- GFN2-xTB gaps are Kohn-Sham-like orbital gaps, not vertical excitation energies.
- The KS-gap -> optical-gap offset is NOT constant across compound classes:
  * oligoacenes/oligothiophenes: smooth pi-system convergence, offset ~ +1.2-1.5 eV;
  * azo compounds: N=N lone pairs / n-pi* mixing decouple the pi KS gap from the pi-pi* band;
  * malononitriles: C#N n-orbitals push HOMO up -> gap inflated (5.47 eV vs 4.64 eV optical).
- Per-class mean residuals (main fit):
  * oligoacene: mean residual +44.0 nm (n=5)
  * oligothiophene: mean residual -12.9 nm (n=4)
  * nitroaniline: mean residual +7.2 nm (n=3)
  * nitrophenol: mean residual -24.6 nm (n=1)
  * aminoazobenzene: mean residual -36.6 nm (n=4)
  * malononitrile: mean residual +31.7 nm (n=1)
  * arylidenemalononitrile: mean residual -16.8 nm (n=3)
- Single straight line cannot absorb class-dependent offsets -> LOSO collapses when a class
  is held out (benzene-family group spans 254-440 nm).

## Documented rescue (subset selection, flagged)
Excluded the 3 n-orbital classes (aminoazobenzene n=4, malononitrile n=1, arylidenemalononitrile n=3)
because their lowest transitions have n-pi*/lone-pair character that the pi KS gap does not track.
Remaining: 13 pi-conjugated anchors (oligoacenes, oligothiophenes, nitroanilines/nitrophenol).

## RESCUE fit: Emax = a*gap + b*n_conj + c, 13 pi anchors
- a = 0.6171 eV/eV, b = -0.0093 eV/atom, c = 2.0526 eV
- in-sample R2 = 0.8517
- leave-one-class-out R2 = 0.5453 (MAE 0.388 eV)
- leave-one-BM-scaffold-out R2 = 0.6237 (MAE 0.333 eV)
- MAE in nm (via 1239.84/Emax) = 27.7 nm
- GATE (scaffold LOSO >= 0.85): FAIL

## Worst 3 residuals (rescue fit, nm)
- Pentacene: lmax=570 nm, pred=475.6 nm, resid=+94.4 nm, gap=1.230 eV
- Tetracene: lmax=475 nm, pred=427.4 nm, resid=+47.6 nm, gap=1.646 eV
- 2,2'-Bithiophene: lmax=303 nm, pred=344.1 nm, resid=-41.1 nm, gap=2.664 eV

## Note on gate interpretation
- Task gate = leave-one-SCAFFOLD-out (Bemis-Murcko). Rescue: 0.624 vs 0.85 -> FAIL.
- Leave-one-CLASS-out on the same rescue is 0.545.
- All-21 numbers are reported above so the subset choice is not hidden.
- No model passes the gate, so candidate rankings are illustrative only; azo/nitrile library members
  are flagged as outside the calibration domain (predicted lmax = extrapolation).

## Topology term (13 pi anchors)
Source: scripts/topology_h3.py -> data/topology_h3_report.md.
- +topo does NOT improve scaffold-LOSO (0.624 -> 0.572 Emax).
- +topo FLIPS H3 ordering (para-meta -9.5 -> +8.1 nm).
- topology coefficient t = -0.78 (NOT significant at |t|>2).
- Gate (scaffold-LOSO >= 0.85): gap+ncp 0.624 FAIL; gap+ncp+topo 0.572 FAIL. Class-LOSO: 0.545 -> -0.077.
