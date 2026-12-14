# "Draw buprenorphine, LSD and betulin."
# Each skeleton has its own template: orvinol, ergoline and lupane. SMILES from PubChem (CIDs 644073, 5761 and 72326);
# every stereocentre is read back from the drawing and compared with RDKit's CIP labels.
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
mols = [("buprenorphine", "C[C@]([C@H]1C[C@@]23CC[C@@]1([C@H]4[C@@]25CCN([C@@H]3CC6=C5C(=C(C=C6)O)O4)CC7CC7)OC)(C(C)(C)C)O"),
        ("LSD", "CCN(CC)C(=O)[C@H]1CN([C@@H]2CC3=CNC4=CC=CC(=C34)C2=C1)C"),
        ("betulin", "CC(=C)[C@@H]1CC[C@]2([C@H]1[C@H]3CC[C@@H]4[C@]5(CC[C@@H](C([C@@H]5CC[C@]4([C@@]3(CC2)C)C)(C)C)O)C)CO")]
S = Scene(Style()); ms = []
for name, smi in mols:
    m = from_smiles(smi)
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    ref = {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
    got = {int(a.name): v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
    print(name, "stereocentres", len(got), "match CIP:", got == ref)
    S.caption(m, name); ms.append(m)
S.row(ms, gap=1.5)
print(S.save("templates.png", dpi=260)); S.check()
