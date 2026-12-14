# "Draw paclitaxel, imipenem and cocaine, with paclitaxel's esters written as OAc and OBz."
# Taxane, carbapenem and tropane templates give the textbook drawings. SMILES from PubChem (CIDs 36314, 104838 and
# 446220); every stereocentre is read back from the drawing and compared with RDKit's CIP labels.
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
pac = ("CC1=C2[C@H](C(=O)[C@@]3([C@H](C[C@@H]4[C@]([C@H]3[C@@H]([C@@](C2(C)C)(C[C@@H]1OC(=O)[C@@H]([C@H](C5=CC=CC=C5)"
       "NC(=O)C6=CC=CC=C6)O)O)OC(=O)C7=CC=CC=C7)(CO4)OC(=O)C)O)C)OC(=O)C")
mols = [("paclitaxel", pac, True),
        ("imipenem", "C[C@H]([C@@H]1[C@H]2CC(=C(N2C1=O)C(=O)O)SCCN=CN)O", False),
        ("cocaine", "CN1[C@H]2CC[C@@H]1[C@H]([C@H](C2)OC(=O)C3=CC=CC=C3)C(=O)OC", False)]
S = Scene(Style()); ms = []
for name, smi, ab in mols:
    m = from_smiles(smi, abbrev=ab)
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    ref = {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
    got = {int(a.name): v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
    print(name, "stereocentres", len(got), "match CIP:", got == ref)
    S.caption(m, name); ms.append(m)
S.row(ms, gap=1.5)
print(S.save("named.png", dpi=260)); S.check()
