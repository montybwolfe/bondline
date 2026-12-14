# Taxanes on curated templates (TEMPLATES "baccatin" and "taxane"), drawn as textbooks draw taxol: ring A a hexagon
# on the left with C11=C12 on top and C15 its right-hand corner, ring C on the right with the oxetane a square below
# it, ring B round C15 on longer (perspective) bonds so that C15's two methyls stand inside it, as a wedge and a hash
# (plain, the pair read as a cross of ring bonds); HO, BzO and AcO under ring B step down clear of one another.
# 1. paclitaxel (PubChem CID 36314) with OAc/OBz contracted: check() OK, R/S read back = RDKit's CIP at all 11 centres
# 2. baccatin III (CID 65366) with its esters drawn out: the 4-acetate goes down beside the oxetane (RDKit's own
#    layout folded it back over C2 on a 0.53 BU bond)
# 3. taxa-4(5),11(12)-diene (CID 443484) on the skeleton template; C1's mark, which RDKit put on C1-C15, moves to a
#    ring bond of C1 (C15's methyls carry the wedge and hash)
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
def cip(smi):
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
def got(m):
    return {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
def c15(m, smi):                                           # C15: the ring atom carrying two methyls
    r = Chem.MolFromSmiles(smi); k = r.GetSubstructMatch(Chem.MolFromSmarts("[CH3][CX4;R]([CH3])"))[1]
    c = m[k]; me = [x for x in m.nbrs(c) if len(m.nbrs(x)) == 1]
    near = min(norm(x.xy - y.xy) for x in me for y in m.atoms if y is not c and y not in me and y not in m.nbrs(x))
    marks = sorted(m.find(c, x).style for x in me)
    into = sorted(b.style for b in m.bonds if b.b is c and b.style != "plain")
    return marks, round(float(near), 2), into
def ringb(m):
    L = [norm(b.a.xy - b.b.xy) for b in m.bonds if b.free and norm(b.a.xy - b.b.xy) > 1.05]   # (its perspective bonds)
    return f"{min(L):.2f}-{max(L):.2f} BU"

pac = ("CC1=C2[C@H](C(=O)[C@@]3([C@H](C[C@@H]4[C@]([C@H]3[C@@H]([C@@](C2(C)C)(C[C@@H]1OC(=O)[C@@H]([C@H](C5=CC=CC=C5)"
       "NC(=O)C6=CC=CC=C6)O)O)OC(=O)C7=CC=CC=C7)(CO4)OC(=O)C)O)C)OC(=O)C")
bac = ("CC1=C2[C@H](C(=O)[C@@]3([C@H](C[C@@H]4[C@]([C@H]3[C@@H]([C@@](C2(C)C)(C[C@@H]1O)O)OC(=O)C5=CC=CC=C5)(CO4)"
       "OC(=O)C)O)C)OC(=O)C")
txd = "CC1=C2CC[C@@]3(CCC=C([C@H]3C[C@@H](C2(C)C)CC1)C)C"
for name, smi, kw, fn in (("paclitaxel", pac, {"abbrev": True}, "paclitaxel.png"), ("baccatin III", bac, {}, "baccatin.png"),
                          ("taxadiene", txd, {}, "taxadiene.png")):
    m = from_smiles(smi, **kw)
    print(name, "stereo = CIP:", got(m) == cip(smi), "| C15 methyls, nearest other atom, marks into C15:", c15(m, smi),
          "| ring B bonds", ringb(m))
    S = Scene(Style()); S.row([m]); print(S.save(fn, dpi=300)); S.check()
