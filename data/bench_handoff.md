# Bench handoff — top 5 candidates

Ranking model (promoted 2026-12-21): rescue + topology Emax = 0.4566*gap + -0.0362*ncp + -0.2283*topo + 2.8615 (data/fit_coeffs.json; t_topo=-1.68 NOT significant, class-LOSO 0.742->0.532 caveat; data/topology_h3_report.md).
Falsifier threshold: 2 x rescue+topo MAE = 24 nm.
NOTE: top-5 span 5 scaffolds; diversity is covered by the Butina-25 subset (data/candidates.csv).

## 1. L0836 — phenylene_ethynylene/para donor=PhNH acceptor=NO2 linker=vinylene
- SMILES: `O=[N+]([O-])c1ccc(C#Cc2ccc(C=CNc3ccccc3)cc2)cc1`
- MW = 340.4 g/mol; Crippen logP = 5.08; SA_Score = 2.26; air_sensitive = 1; low_solubility = 1
- n_conj_path = 26; gap = 1.2037 eV; BLA = 0.0141 A; ct_dist = 10.7607 A
- PREDICTED lambda_max = 552.8 nm (Emax = 2.2429 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW/100 mg = 3.40 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> 1.0 mM stock. Dilute 100 uL of stock to 10.0 mL with EtOH -> 10 uM working solution; adjust the dilution if peak absorbance is outside 0.1-1.0.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C=Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 440 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 529 nm (pred - 24 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.
  F1 (pred margin) is the primary falsifier; F2 (D+A shift) is secondary -- dry-run (data/falsifier_dryrun_report.md) shows F2 false-fires on donor==H references and on diazine/para-like where the model inverts the donor red-shift.

## 2. L0692 — phenylene_vinylene/para donor=PhNH acceptor=NO2 linker=vinylene
- SMILES: `O=[N+]([O-])c1ccc(/C=C/c2ccc(C=CNc3ccccc3)cc2)cc1`
- MW = 342.4 g/mol; Crippen logP = 5.85; SA_Score = 2.15; air_sensitive = 1; low_solubility = 1
- n_conj_path = 26; gap = 1.2884 eV; BLA = 0.0232 A; ct_dist = 9.3867 A
- PREDICTED lambda_max = 543.4 nm (Emax = 2.2816 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW/100 mg = 3.42 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> 1.0 mM stock. Dilute 100 uL of stock to 10.0 mL with EtOH -> 10 uM working solution; adjust the dilution if peak absorbance is outside 0.1-1.0.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C=Cc1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 444 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 520 nm (pred - 24 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.
  F1 (pred margin) is the primary falsifier; F2 (D+A shift) is secondary -- dry-run (data/falsifier_dryrun_report.md) shows F2 false-fires on donor==H references and on diazine/para-like where the model inverts the donor red-shift.

## 3. L0837 — phenylene_ethynylene/para donor=PhNH acceptor=NO2 linker=ethynylene
- SMILES: `O=[N+]([O-])c1ccc(C#Cc2ccc(C#CNc3ccccc3)cc2)cc1`
- MW = 338.4 g/mol; Crippen logP = 4.42; SA_Score = 2.53; air_sensitive = 1; low_solubility = 0
- n_conj_path = 26; gap = 1.3006 eV; BLA = 0.0076 A; ct_dist = 11.2814 A
- PREDICTED lambda_max = 542.1 nm (Emax = 2.2872 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW/100 mg = 3.38 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> 1.0 mM stock. Dilute 100 uL of stock to 10.0 mL with EtOH -> 10 uM working solution; adjust the dilution if peak absorbance is outside 0.1-1.0.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C#Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 434 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 518 nm (pred - 24 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.
  F1 (pred margin) is the primary falsifier; F2 (D+A shift) is secondary -- dry-run (data/falsifier_dryrun_report.md) shows F2 false-fires on donor==H references and on diazine/para-like where the model inverts the donor red-shift.

## 4. L0693 — phenylene_vinylene/para donor=PhNH acceptor=NO2 linker=ethynylene
- SMILES: `O=[N+]([O-])c1ccc(/C=C/c2ccc(C#CNc3ccccc3)cc2)cc1`
- MW = 340.4 g/mol; Crippen logP = 5.19; SA_Score = 2.41; air_sensitive = 1; low_solubility = 1
- n_conj_path = 26; gap = 1.3182 eV; BLA = 0.0143 A; ct_dist = 10.2237 A
- PREDICTED lambda_max = 540.2 nm (Emax = 2.2952 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW/100 mg = 3.40 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> 1.0 mM stock. Dilute 100 uL of stock to 10.0 mL with EtOH -> 10 uM working solution; adjust the dilution if peak absorbance is outside 0.1-1.0.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C#Cc1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 440 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 516 nm (pred - 24 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.
  F1 (pred margin) is the primary falsifier; F2 (D+A shift) is secondary -- dry-run (data/falsifier_dryrun_report.md) shows F2 false-fires on donor==H references and on diazine/para-like where the model inverts the donor red-shift.

## 5. L0789 — phenylene_ethynylene/para donor=NMe2 acceptor=NO2 linker=ethynylene
- SMILES: `CN(C)C#Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1`
- MW = 290.3 g/mol; Crippen logP = 2.87; SA_Score = 2.67; air_sensitive = 1; low_solubility = 0
- n_conj_path = 20; gap = 0.8744 eV; BLA = 0.0155 A; ct_dist = 8.406 A
- PREDICTED lambda_max = 536.8 nm (Emax = 2.3095 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW/100 mg = 2.90 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> 1.0 mM stock. Dilute 100 uL of stock to 10.0 mL with EtOH -> 10 uM working solution; adjust the dilution if peak absorbance is outside 0.1-1.0.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C#Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 434 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 513 nm (pred - 24 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.
  F1 (pred margin) is the primary falsifier; F2 (D+A shift) is secondary -- dry-run (data/falsifier_dryrun_report.md) shows F2 false-fires on donor==H references and on diazine/para-like where the model inverts the donor red-shift.
