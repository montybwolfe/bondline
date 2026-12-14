# Orvinols (6,14-ethenomorphinans, the Bentley compounds) on curated templates (TEMPLATES "orvinol", "orvinol_k",
# matched before the 14-hydroxymorphinans and the epoxymorphinan): rings A/B/C, the 4,5-ether and N as morphine has
# them; the 6,14-bridge (C19-C18) behind ring C, right of the C14-C6 axis, its two bridgehead marks hashes on the
# bridge; C15 inside ring C on the left, so C15-C16 crosses in front of the bridge (broken there) and of C7-C8; 6-OMe
# down, the C7 side chain down right with its O up right and its larger group (tBu, nPr) down right.
# 1. buprenorphine (PubChem CID 644073), etorphine (CID 644209, OMe contracted) and thevinone (CID 84879, the ketone
#    entry): check() OK, R/S read back = RDKit's CIP at every centre, the bridge marks and gap, the C20 group's angle
# 2. morphine (no 6,14-bridge) still takes the epoxymorphinan's drawing
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
def cip(smi):
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
def got(m):
    return {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
p = Chem.AdjustQueryParameters(); p.makeBondsGeneric = True; p.aromatizeIfPossible = False
p.adjustDegree = False; p.adjustRingCount = False
Q = Chem.AdjustQueryProperties(Chem.MolFromSmiles("N1CCC23C4(CC6)C1CC5=C2C(=CC=C5)OC3C6(O)C(C(O)*)C4"), p)
def cage(m, smi):                                         # C14-C19 and C6-C18 marks, the bridge's gap, C20's group (deg)
    r = Chem.MolFromSmiles(smi)
    h = max(r.GetSubstructMatches(Q, uniquify=False), key=lambda h: r.GetAtomWithIdx(h[22]).GetDegree())
    c14, c19, c18, c6, c20, g = (m[h[k]] for k in (4, 5, 6, 17, 20, 22))
    mk = [m.find(c, x).style for c, x in ((c14, c19), (c6, c18))]
    return f"bridge marks {mk}, bridge broken {bool(m.find(c19, c18)._gaps)}, C20 group {round(float(ang(g.xy - c20.xy)))}"

bup = "C[C@]([C@H]1C[C@@]23CC[C@@]1([C@H]4[C@@]25CCN([C@@H]3CC6=C5C(=C(C=C6)O)O4)CC7CC7)OC)(C(C)(C)C)O"
eto = "CCC[C@](C)([C@H]1C[C@@]23C=C[C@@]1([C@H]4[C@@]25CCN([C@@H]3CC6=C5C(=C(C=C6)O)O4)C)OC)O"
thv = "CC(=O)[C@H]1C[C@@]23C=C[C@@]1([C@H]4[C@@]25CCN([C@@H]3CC6=C5C(=C(C=C6)OC)O4)C)OC"
for name, smi, kw in (("buprenorphine", bup, {}), ("etorphine", eto, {"abbrev": True}), ("thevinone", thv, {})):
    m = from_smiles(smi, **kw)
    S = Scene(Style()); S.row([m]); print(S.save(name + ".png", dpi=300)); S.check()
    print(name, "stereo = CIP:", got(m) == cip(smi), "|", cage(m, smi))
mo = from_smiles("CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O")
c, n = mo[5], mo[1]
print("morphine C14->N deg", round(float(ang(n.xy - c.xy))), "bond C9-N", round(float(norm(mo[6].xy - n.xy)), 2))
