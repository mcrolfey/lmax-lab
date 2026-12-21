# Descriptor dictionary — data/descriptors.csv (1002 rows)

Each descriptor: definition, one-line physical reason, provenance.

| descriptor | definition | physical reason | provenance |
|---|---|---|---|
| `n_conj_path` | atoms in the largest component of the conjugated-bond graph (sp2/sp single bonds count) | Longer conjugation path narrows the HOMO–LUMO gap -> bathochromic (red) shift; the primary driver of lambda_max (H1) | library.csv (computed, RDKit) |
| `gap_eV` | GFN2-xTB Kohn-Sham LUMO-HOMO gap of the MMFF-optimized geometry | Direct proxy for the excitation energy; calibrated to lambda_max via anchors (data/calibration.md) | computed (xtb_gfn2, 1002/1002 converged) |
| `BLA_A` | mean(R_single) - mean(R_double) over backbone bonds of the largest conjugated component | Bond-length alternation measures pi-electron delocalization/planarity; lower BLA = more quinoid-free delocalization -> red shift | computed (xtb_gfn2 geometry) |
| `ct_dist_A` | distance between HOMO and LUMO heavy-atom density centroids (CT index), from xtb --molden MO coefficients | Large HOMO/LUMO centroid separation = charge-transfer character; ICT bands are red-shifted and solvatochromic | computed (xtb_molden; heavy-atom approx — xtb 6.8.0 molden writer omits H) |
| `donor_present` | 1 if donor group (MeO/NH2/NMe2/NEt2/PhNH) on core, 0 for H | Donor raises HOMO -> narrows gap -> red shift (H2: donor alone red-shifts) | library.csv (computed) |
| `sum_sigma_p_donor` | Hammett sigma_p of the donor group (sum over donor substituents; one group here) | Stronger pi-donor (more negative sigma_p) -> higher HOMO -> red shift | assumed (standard Hammett table) |
| `acceptor_present` | 1 if acceptor group (NO2/CN/CHO/COOMe/malononitrile/CF3) on core | Acceptor lowers LUMO -> narrows gap -> red shift | library.csv (computed) |
| `sum_sigma_p_acceptor` | Hammett sigma_p of the acceptor group | Stronger pi-acceptor (more positive sigma_p) -> lower LUMO -> red shift | assumed (standard Hammett table) |
| `n_backbone_tors` | count of ring-sp2 and ring-ring (biaryl) backbone bonds that can twist | Each rotatable backbone bond can twist out of plane, breaking conjugation -> blue shift; count = number of twist degrees of freedom | computed (geometry filter) |
| `backbone_dihedral_rmsd` | RMS twist-from-planarity (deg) of those backbone dihedrals, max over ortho choices | Twisted backbone = reduced pi overlap = wider gap = blue shift; NaN when no backbone bond exists (H-donor+CF3, n=3) | computed (xyz geometry) |
| `solvent_pi_star` | Kamlet-Taft pi* of measurement solvent (EtOH = 0.60) | ICT band is solvatochromic: polar solvents stabilize the charge-separated excited state -> red shift; constant here because all anchors/measurements are in the same solvent class | assumed (EtOH, documented) |
| `para_flag` | 1 if substitution is 1,4 (or 2,5 alpha,alpha / para-like diazine) | Para topology keeps donor and acceptor on the same conjugation path -> full ICT red shift (H3) | library.csv pattern (computed) |
| `meta_flag` | 1 if substitution is 1,3 (benzene meta pattern) | Meta topology cross-conjugates: no direct ICT path -> smaller red shift than para (H3) | library.csv pattern (computed) |
| `ortho_flag` | 1 if donor/acceptor ortho to each other | Ortho substitution sterically twists the backbone -> blue shift. **All 0: no ortho pattern was enumerated** (library limitation; ortho control built separately in bench handoff) | library.csv (computed, limitation documented) |

## Assumed Hammett sigma_p values (standard table, documented)

| group | sigma_p | group | sigma_p |
|---|---|---|---|
| H | 0.00 | NO2 | +0.78 |
| OMe | -0.27 | CN | +0.66 |
| NH2 | -0.66 | CHO | +0.42 |
| NMe2 | -0.83 | COOMe | +0.45 |
| NEt2 | -0.83 | malononitrile (dicyanovinyl) | +0.70 |
| PhNH | -0.70 | CF3 | +0.43 |

## Known limitations
- `ortho_flag` all-zero (no ortho pattern in enumeration).
- `ct_dist_A` heavy-atom approximation (xtb molden omits H); H density is ~spherical on C so bias is small.
- `backbone_dihedral_rmsd` NaN for 3 molecules (H-donor + CF3, no backbone bond) — physically correct.
- `sum_sigma_p_*` are single-group sums (one donor + one acceptor per molecule).
- `solvent_pi_star` constant (0.60, EtOH) — solvatochromic variation not modeled.