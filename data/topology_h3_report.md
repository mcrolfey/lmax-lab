# H3 topology-term test

Rescue (operative): Emax = a*gap + b*ncp + c, pi anchors.
Test:              Emax = a*gap + b*ncp + d*topo + e,  topo = para_flag (through-conjugation).

## Coefficients (OLS, pi anchors)

| model | a (gap) | b (ncp) | d (topo) | intercept | in R2 |
|---|---|---|---|---|---|
| current (gap+ncp) | 1.0543 | 0.0049 | n/a | 0.8427 | 0.973 |
| +topo | 0.9512 | -0.0244 | -0.3005 | 1.5600 | 0.986 |

topology coefficient t-stat = -2.29 (df=6); current-model residual MAE = 14.9 nm, +topo = 10.1 nm.

## LOSO comparison

| model | scaffold-LOSO R2 (Emax) | scaffold-LOSO R2 (nm) | MAE (nm) | class-LOSO R2 |
|---|---|---|---|---|
| current (gap+ncp) | 0.855 | 0.825 | 14.9 | 0.716 |
| +topo | 0.862 | 0.856 | 10.1 | 0.876 |

Gate (scaffold-LOSO >= 0.85): current PASS; +topo PASS.

## H3 matched-pair test (library in-domain, 85 pairs)

- current model: mean (para - meta) = -18.0 nm; positive in 30/85
- +topo model:   mean (para - meta) = +14.8 nm; positive in 64/85

## Verdict

+topo IMPROVES scaffold-LOSO (0.855 -> 0.862 Emax; 0.825 -> 0.856 nm).
+topo FLIPS H3 ordering (para-meta -18.0 -> +14.8 nm).
topology coefficient t = -2.29 (NOT significant at |t|>2.45, df=6).