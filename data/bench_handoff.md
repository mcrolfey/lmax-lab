# Bench handoff — top 5 candidates

> **NOT READY FOR THE BENCH.** The ranking model fails its validation gate (scaffold-LOSO R2 = 0.572, needs 0.85; MAE 27.1 nm). Do not synthesise or order anything from this list.

Ranking model: rescue + topology Emax = 0.5907*gap + -0.0161*ncp + -0.1688*topo + 2.2523 (data/fit_coeffs.json; t_topo=-0.78 NOT significant, class-LOSO R2 -0.077; data/topology_h3_report.md).
Falsifier threshold: 2 x rescue+topo MAE = 54 nm.
NOTE: top-5 span 3 scaffolds (L0789/L0788/L0811 share a scaffold); diversity is covered by the Butina-25 subset (data/candidates.csv).

## 1. L0789 — phenylene_ethynylene/para donor=NMe2 acceptor=NO2 linker=ethynylene
- SMILES: `CN(C)C#Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1`
- MW = 290.3 g/mol; Crippen logP = 2.87; SA_Score = 2.67; air_sensitive = 1; low_solubility = 0
- n_conj_path = 20; gap = 0.8744 eV; BLA = 0.0155 A; ct_dist = 8.406 A
- PREDICTED lambda_max = 544.4 nm (Emax = 2.2774 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW/100 mg = 2.90 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> 1.0 mM stock. Dilute 100 uL of stock to 10.0 mL with EtOH -> 10 uM working solution; adjust the dilution if peak absorbance is outside 0.1-1.0.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C#Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 420 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 490 nm (pred - 54 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.
  F1 (pred margin) is the primary falsifier; F2 (D+A shift) is secondary -- dry-run (data/falsifier_dryrun_report.md) shows F2 false-fires on donor==H references and on diazine/para-like where the model inverts the donor red-shift.

## 2. L0836 — phenylene_ethynylene/para donor=PhNH acceptor=NO2 linker=vinylene
- SMILES: `O=[N+]([O-])c1ccc(C#Cc2ccc(C=CNc3ccccc3)cc2)cc1`
- MW = 340.4 g/mol; Crippen logP = 5.08; SA_Score = 2.26; air_sensitive = 1; low_solubility = 1
- n_conj_path = 26; gap = 1.2037 eV; BLA = 0.0141 A; ct_dist = 10.7607 A
- PREDICTED lambda_max = 522.0 nm (Emax = 2.3751 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW/100 mg = 3.40 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> 1.0 mM stock. Dilute 100 uL of stock to 10.0 mL with EtOH -> 10 uM working solution; adjust the dilution if peak absorbance is outside 0.1-1.0.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C=Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 427 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 468 nm (pred - 54 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.
  F1 (pred margin) is the primary falsifier; F2 (D+A shift) is secondary -- dry-run (data/falsifier_dryrun_report.md) shows F2 false-fires on donor==H references and on diazine/para-like where the model inverts the donor red-shift.

## 3. L0668 — phenylene_vinylene/para donor=NEt2 acceptor=NO2 linker=vinylene
- SMILES: `CCN(C=Cc1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1)CC`
- MW = 322.4 g/mol; Crippen logP = 5.08; SA_Score = 2.45; air_sensitive = 1; low_solubility = 1
- n_conj_path = 20; gap = 1.0706 eV; BLA = 0.0275 A; ct_dist = 9.4736 A
- PREDICTED lambda_max = 518.1 nm (Emax = 2.3933 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW/100 mg = 3.22 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> 1.0 mM stock. Dilute 100 uL of stock to 10.0 mL with EtOH -> 10 uM working solution; adjust the dilution if peak absorbance is outside 0.1-1.0.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C=Cc1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 432 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 464 nm (pred - 54 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.
  F1 (pred margin) is the primary falsifier; F2 (D+A shift) is secondary -- dry-run (data/falsifier_dryrun_report.md) shows F2 false-fires on donor==H references and on diazine/para-like where the model inverts the donor red-shift.

## 4. L0788 — phenylene_ethynylene/para donor=NMe2 acceptor=NO2 linker=vinylene
- SMILES: `CN(C)C=Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1`
- MW = 292.3 g/mol; Crippen logP = 3.53; SA_Score = 2.37; air_sensitive = 1; low_solubility = 0
- n_conj_path = 20; gap = 1.0919 eV; BLA = 0.0203 A; ct_dist = 10.2718 A
- PREDICTED lambda_max = 515.3 nm (Emax = 2.4058 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW/100 mg = 2.92 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> 1.0 mM stock. Dilute 100 uL of stock to 10.0 mL with EtOH -> 10 uM working solution; adjust the dilution if peak absorbance is outside 0.1-1.0.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C=Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 427 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 461 nm (pred - 54 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.
  F1 (pred margin) is the primary falsifier; F2 (D+A shift) is secondary -- dry-run (data/falsifier_dryrun_report.md) shows F2 false-fires on donor==H references and on diazine/para-like where the model inverts the donor red-shift.

## 5. L0811 — phenylene_ethynylene/para donor=NEt2 acceptor=NO2 linker=direct
- SMILES: `CCN(CC)c1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1`
- MW = 294.4 g/mol; Crippen logP = 3.84; SA_Score = 2.16; air_sensitive = 1; low_solubility = 0
- n_conj_path = 18; gap = 1.0558 eV; BLA = 0.0150 A; ct_dist = 9.7786 A
- PREDICTED lambda_max = 513.0 nm (Emax = 2.4168 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW/100 mg = 2.94 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> 1.0 mM stock. Dilute 100 uL of stock to 10.0 mL with EtOH -> 10 uM working solution; adjust the dilution if peak absorbance is outside 0.1-1.0.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `O=[N+]([O-])c1ccc(C#Cc2ccccc2)cc1` (pred lmax = 396 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 459 nm (pred - 54 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.
  F1 (pred margin) is the primary falsifier; F2 (D+A shift) is secondary -- dry-run (data/falsifier_dryrun_report.md) shows F2 false-fires on donor==H references and on diazine/para-like where the model inverts the donor red-shift.
