# Bench handoff — top 5 candidates

Ranking model: rescue calibration Emax = 0.4922*gap - 0.0285*ncp + 2.6033 (data/fit_coeffs.json).
Falsifier threshold: 2 x rescue MAE = 25 nm.
NOTE: top-5 are near-duplicates (L0837/L0836 and L0692/L0693 share scaffolds); diversity is covered by the Butina-25 subset (data/candidates.csv).

## 1. L0789 — phenylene_ethynylene/para donor=NMe2 acceptor=NO2 linker=ethynylene
- SMILES: `CN(C)C#Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1`
- MW = 290.3 g/mol; Crippen logP = 2.87; SA_Score = 2.67; air_sensitive = 1; low_solubility = 0
- n_conj_path = 20; gap = 0.8744 eV; BLA = 0.0155 A; ct_dist = 8.406 A
- PREDICTED lambda_max = 503.1 nm (Emax = 2.4643 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW x 1 mg = 290 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> exactly 1.0 mM.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C#Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 407 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 478 nm (pred - 25 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.

## 2. L0837 — phenylene_ethynylene/para donor=PhNH acceptor=NO2 linker=ethynylene
- SMILES: `Nc1ccccc1C#Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1`
- MW = 338.4 g/mol; Crippen logP = 3.98; SA_Score = 2.38; air_sensitive = 1; low_solubility = 0
- n_conj_path = 26; gap = 1.2429 eV; BLA = 0.0113 A; ct_dist = 12.8303 A
- PREDICTED lambda_max = 501.0 nm (Emax = 2.4749 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW x 1 mg = 338 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> exactly 1.0 mM.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C#Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 407 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 476 nm (pred - 25 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.

## 3. L0836 — phenylene_ethynylene/para donor=PhNH acceptor=NO2 linker=vinylene
- SMILES: `Nc1ccccc1C=Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1`
- MW = 340.4 g/mol; Crippen logP = 4.75; SA_Score = 2.28; air_sensitive = 1; low_solubility = 1
- n_conj_path = 26; gap = 1.2438 eV; BLA = 0.0197 A; ct_dist = 12.5508 A
- PREDICTED lambda_max = 500.9 nm (Emax = 2.4753 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW x 1 mg = 340 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> exactly 1.0 mM.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C=Cc1ccc(C#Cc2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 413 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 476 nm (pred - 25 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.

## 4. L0692 — phenylene_vinylene/para donor=PhNH acceptor=NO2 linker=vinylene
- SMILES: `Nc1ccccc1C=Cc1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1`
- MW = 342.4 g/mol; Crippen logP = 5.52; SA_Score = 2.17; air_sensitive = 1; low_solubility = 1
- n_conj_path = 26; gap = 1.2585 eV; BLA = 0.0266 A; ct_dist = 11.678 A
- PREDICTED lambda_max = 499.4 nm (Emax = 2.4826 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW x 1 mg = 342 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> exactly 1.0 mM.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C=Cc1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 417 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 475 nm (pred - 25 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.

## 5. L0693 — phenylene_vinylene/para donor=PhNH acceptor=NO2 linker=ethynylene
- SMILES: `Nc1ccccc1C#Cc1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1`
- MW = 340.4 g/mol; Crippen logP = 4.75; SA_Score = 2.27; air_sensitive = 1; low_solubility = 1
- n_conj_path = 26; gap = 1.2609 eV; BLA = 0.0185 A; ct_dist = 11.9178 A
- PREDICTED lambda_max = 499.2 nm (Emax = 2.4837 eV); in_domain = 1
- H2 flag (core,pattern monotonic): 1

**Exact recipe (UV-Vis, EtOH):**
  1. Weigh MW x 1 mg = 340 mg of the compound into a 10 mL volumetric flask.
  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> exactly 1.0 mM.
  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.
  4. Blank with pure EtOH (C3). Reference = air.
  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.
  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).

**Controls (4):**
  C1 donor-free acceptor analog (donor=H): `C#Cc1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1` (pred lmax = 413 nm nm) -> isolates the donor red-shift (H2).
  C2 known standard: 4-nitroaniline, lambda_max = 380 nm (EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.
  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).

**Falsifier:** model falsified for this molecule if measured lmax < 474 nm (pred - 25 nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.
