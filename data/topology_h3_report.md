# H3 topology-term test

Rescue (operative): Emax = a*gap + b*ncp + c, 13 pi anchors.
Test:              Emax = a*gap + b*ncp + d*topo + e,  topo = para_flag (through-conjugation).

## Coefficients (OLS, 13 pi anchors)

| model | a (gap) | b (ncp) | d (topo) | intercept | in R2 |
|---|---|---|---|---|---|
| current (gap+ncp) | 0.4922 | -0.0285 | n/a | 2.6033 | 0.930 |
| +topo | 0.4566 | -0.0362 | -0.2283 | 2.8615 | 0.946 |

topology coefficient t-stat = -1.68 (df=9); current-model residual MAE = 12.4 nm, +topo = 11.9 nm.

## LOSO comparison

| model | scaffold-LOSO R2 (Emax) | scaffold-LOSO R2 (nm) | MAE (nm) | class-LOSO R2 |
|---|---|---|---|---|
| current (gap+ncp) | 0.877 | 0.904 | 12.4 | 0.742 |
| +topo | 0.882 | 0.908 | 11.9 | 0.532 |

Gate (scaffold-LOSO >= 0.85): current PASS; +topo PASS.

## H3 matched-pair test (library in-domain, 85 pairs)

- current model: mean (para - meta) = -7.3 nm; positive in 30/85
- +topo model:   mean (para - meta) = +16.4 nm; positive in 80/85

## Verdict

+topo IMPROVES scaffold-LOSO (0.877 -> 0.882 Emax; 0.904 -> 0.908 nm).
+topo FLIPS H3 ordering (para-meta -7.3 -> +16.4 nm).
topology coefficient t = -1.68 (NOT significant at |t|>2).