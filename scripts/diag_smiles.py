"""Quick diagnostic: which fragment combos fail to parse."""
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

tests = [
    ("mal_direct", "c1ccc(=C(C#N)C#N)cc1"),
    ("mal_vinyl", "C=Cc1ccc(=C(C#N)C#N)cc1"),
    ("mal_thio", "c1cc(=C(C#N)C#N)ccs1"),
    ("linker_chain", "C=C(C#N)C#Nc1ccccc1"),
    ("linker_fix", "C=C(C#N)C#N-c1ccccc1"),
    ("mal_on_biphenyl", "c1ccc(-c2ccc(=C(C#N)C#N)cc2)cc1"),
]
for name, smi in tests:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        print(f"{name}: FAIL  {smi}")
    else:
        print(f"{name}: OK    -> {Chem.MolToSmiles(m)}")
