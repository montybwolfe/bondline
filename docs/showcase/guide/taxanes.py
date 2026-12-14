# "Draw paclitaxel, with the esters written as OAc and OBz."
# The taxane template lays out the core as textbooks draw it; the SMILES is PubChem's (CID 36314), and every
# stereocentre is read back from the drawing and compared with RDKit's CIP labels.
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
smi = ("CC1=C2[C@H](C(=O)[C@@]3([C@H](C[C@@H]4[C@]([C@H]3[C@@H]([C@@](C2(C)C)(C[C@@H]1OC(=O)[C@@H]([C@H](C5=CC=CC=C5)"
       "NC(=O)C6=CC=CC=C6)O)O)OC(=O)C7=CC=CC=C7)(CO4)OC(=O)C)O)C)OC(=O)C")
S = Scene(Style())
m = from_smiles(smi, abbrev=True)
r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
ref = {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
got = {int(a.name): v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
print("stereocentres", len(got), "match CIP:", got == ref)
S.caption(m, "paclitaxel"); S.row([m])
print(S.save("taxanes.png", dpi=260)); S.check()
