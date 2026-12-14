# Lone ion labels: a lone label written as a formula round one atom (NO3-, HSO4-, HCO3-, ClO4-, SO4^{2-}, BF4-, PF6-,
# NO2+, HNO3, SO3, CO2) is read with its O's and halides on that atom, H's typed before it on O's, as many O's charged
# as the charge takes, the rest oxo, and an atom past its valence an onium (nitrate [O-][N+](=O)[O-]; was the peroxide
# O=NO[O-]); a lone ion typed leftwards (H3O+, TfO-, AcO-, MeO-, Me4N+) reads anchor-first (they exported as a charged
# *); a sign stored mid-label (Et3NH+ is stored NH^{+}Et3) counts in formula(), to_rdkit() and save_cdxml(); a bonded
# CO3H stays a peracid. Each export is checked against RDKit's own reading of the expected SMILES: canonical SMILES,
# net charge and formula, formula() as well; the labels draw as before.
from bondline import *
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from collections import Counter

EXP = (("NO3-", "[O-][N+](=O)[O-]"), ("HSO4-", "OS(=O)(=O)[O-]"), ("HCO3-", "OC(=O)[O-]"), ("H3O+", "[OH3+]"),
       ("BF4-", "F[B-](F)(F)F"), ("PF6-", "F[P-](F)(F)(F)(F)F"), ("ClO4-", "[O-]Cl(=O)(=O)=O"), ("SO42-", "[O-]S(=O)(=O)[O-]"),
       ("CO3^{2-}", "[O-]C(=O)[O-]"), ("TfO-", "[O-]S(=O)(=O)C(F)(F)F"), ("AcO-", "CC(=O)[O-]"), ("Et3NH+", "CC[NH+](CC)CC"),
       ("H2PO4-", "OP(=O)(O)[O-]"), ("PO4^{3-}", "[O-]P(=O)([O-])[O-]"), ("NO2+", "O=[N+]=O"), ("NO2-", "O=N[O-]"),
       ("MeO-", "C[O-]"), ("Me4N+", "C[N+](C)(C)C"), ("HNO3", "O[N+](=O)[O-]"), ("SO3", "O=S(=O)=O"), ("CO2", "O=C=O"),
       ("HCO2-", "O=C[O-]"))
print("== lone labels: to_rdkit SMILES, charge, formula; agreement with RDKit (smiles/charge/formula, formula(), molfile)")
for lab, smi in EXP:
    m = Mol(); m.atom(lab, (0, 0)); r = Chem.RemoveHs(to_rdkit(m)[0]); ref = Chem.MolFromSmiles(smi)
    fc, fq = formula(m); rc = Counter()
    for x in ref.GetAtoms(): rc.update({x.GetSymbol(): 1, "H": x.GetTotalNumHs()})
    mf = Chem.RemoveHs(Chem.MolFromMolBlock(to_molfile(m), removeHs=False))
    ok = [Chem.MolToSmiles(r) == Chem.MolToSmiles(ref), Chem.GetFormalCharge(r) == Chem.GetFormalCharge(ref),
          CalcMolFormula(r) == CalcMolFormula(ref), +fc == +rc and fq == Chem.GetFormalCharge(ref),
          Chem.MolToSmiles(mf) == Chem.MolToSmiles(ref)]
    print(f"  {lab:9} {Chem.MolToSmiles(r):28} {Chem.GetFormalCharge(r):+d} {CalcMolFormula(r):9} {''.join('yn'[not o] for o in ok)}")

print("== bonded labels keep their reading: peracid, percarboxylate, sulfonate, borate")
for lab in ("CO3H", "CO3^{-}", "SO3-", "BF3-", "NO2"):
    m = Mol(); m.attach(m.atom("C", (0, 0)), 0, lab); r = to_rdkit(m)[0]
    print(f"  Me-{lab:8} {Chem.MolToSmiles(r):22} formula {hill(formula(m)[0])} {formula(m)[1]:+d}")

print("== a mid-label sign: formula(), to_rdkit() and save_cdxml() agree")
S = Scene(Style()); ms = []
for lab in ("NO3-", "HSO4-", "H3O+", "BF4-", "SO42-", "TfO-", "Et3NH+", "NO2+"):
    m = Mol(); m.atom(lab, (0, 0)); ms.append(m)
S.row(ms, gap=1.0); print(S.save("ions.png", dpi=300)); S.check()
x = S.save_cdxml(); import re
print("  stored", [m.atoms[0].label for m in ms][6], "formula", formula(ms[6])[1], "to_rdkit",
      Chem.GetFormalCharge(to_rdkit(ms[6])[0]), "cdxml node charges",
      re.findall(r'NodeType="Fragment" BondOrdering="" Charge="(-?\d+)"', x))
