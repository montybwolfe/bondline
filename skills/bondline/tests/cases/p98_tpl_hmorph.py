# 14-Hydroxymorphinans on a curated template (TEMPLATES "hydroxymorphinan", matched before the epoxymorphinan): rings
# A/B/C and the 4,5-ether as morphine has them, the 14-O out to the right between C9 and C8 on a wedge, the N-bridge
# drawn wider round it in perspective (N up right, its group leaving clear above the OH, C15 inside ring C as morphine's).
# 1. oxycodone (PubChem CID 5284603), OMe contracted: check() OK, R/S read back = RDKit's CIP at all 4 centres
# 2. naloxone (CID 5284596, N-allyl) and nalbuphine (CID 5311304, N-cyclobutylmethyl, 6-OH): the same, and the 14-OH
#    clear of the N-bridge and the 6-substituent
# 3. morphine (no 14-O) still takes the epoxymorphinan's drawing: its N where that template puts it
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
def cip(smi):
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
def got(m):
    return {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
def c14(m, smi):                                           # the 14-O: its mark, its room (nearest atom but C14's own)
    r = Chem.MolFromSmiles(smi); c, o = r.GetSubstructMatch(Chem.MolFromSmarts("[CX4]([OX2H1])[CX4][NX3]"))[:2]
    o, c = m[o], m[c]; n = next(a for a in m.atoms if a.label == "N")
    near = min(norm(o.xy - x.xy) for x in m.atoms if x is not o and x is not c and x not in m.nbrs(c))
    return m.find(c, o).style, round(float(near), 2), round(float(ang(n.xy - c.xy)))

oxy = "CN1CC[C@]23[C@@H]4C(=O)CC[C@]2([C@H]1CC5=C3C(=C(C=C5)OC)O4)O"
nlx = "C=CCN1CC[C@]23[C@@H]4C(=O)CC[C@]2([C@H]1CC5=C3C(=C(C=C5)O)O4)O"
nlb = "C1CC(C1)CN2CC[C@]34[C@@H]5[C@H](CC[C@]3([C@H]2CC6=C4C(=C(C=C6)O)O5)O)O"
for name, smi, kw in (("oxycodone", oxy, {"abbrev": True}), ("naloxone", nlx, {}), ("nalbuphine", nlb, {})):
    m = from_smiles(smi, **kw)
    print(name, "stereo = CIP:", got(m) == cip(smi), "| C14-O mark, nearest other atom, C14->N deg:", c14(m, smi))
    S = Scene(Style()); S.row([m]); print(S.save(name + ".png", dpi=300)); S.check()
mo = from_smiles("CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O")
c, n = mo[5], mo[1]
print("morphine C14->N deg", round(float(ang(n.xy - c.xy))), "bond C9-N", round(float(norm(mo[6].xy - n.xy)), 2))
