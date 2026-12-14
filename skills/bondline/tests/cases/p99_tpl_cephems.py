# Cephems and carbapenems on curated templates (TEMPLATES "cephem" and "carbapenem"), in the penam's drawing so the
# three classes read alike: the beta-lactam square upright, its C=O down-left, the other ring on its right-hand edge
# with the hetero atom (S1 of a cephem, C1 of a carbapenem) on top; a cephem's ring a regular hexagon, its 3-group
# leaving down-right and its 4-CO2H straight down; the 7-acylamino (cephem) or 6-hydroxyethyl (carbapenem) up-left on
# its wedge or hash, the bridgehead's H standing straight up on the other (the fusion-H drawing).
# 1. cefalexin (PubChem CID 27447), ceftriaxone (CID 5479530) and meropenem (CID 441130): check() OK, R/S read back =
#    RDKit's CIP at every centre, the template where it should be
# 2. ertapenem (CID 150610): RDKit handed the template atoms back mirrored (the drawing upside down, C1 under N); they
#    are turned back onto the template now
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
def cip(smi):
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
def got(m):
    return {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
Q = Chem.MolFromSmarts("O=C1[#6][#6]([#6,#16])N1")         # O, C=O, the 6/7-C, the bridgehead, ring atom 1, N
def core(m, smi):                                          # the square and ring atom 1 from N, and the bridgehead's marks
    h = Chem.MolFromSmiles(smi).GetSubstructMatch(Q); n = m[h[5]]
    xy = lambda k: tuple(round(float(v), 2) for v in m[h[k]].xy - n.xy)
    bh = sorted(b.style + ("-H" if (b.b if b.a is m[h[3]] else b.a).label == "H" else "")
                for b in m.bonds if m[h[3]] in (b.a, b.b) and b.style != "plain")
    return f"C=O {xy(1)} bridgehead {xy(3)} ring atom 1 {xy(4)} | bridgehead mark {bh}"

cfx = "CC1=C(N2[C@@H]([C@@H](C2=O)NC(=O)[C@@H](C3=CC=CC=C3)N)SC1)C(=O)O"
ctx = "CN1C(=NC(=O)C(=O)N1)SCC2=C(N3[C@@H]([C@@H](C3=O)NC(=O)/C(=N\\OC)/C4=CSC(=N4)N)SC2)C(=O)O"
mer = "C[C@@H]1[C@@H]2[C@H](C(=O)N2C(=C1S[C@H]3C[C@H](NC3)C(=O)N(C)C)C(=O)O)[C@@H](C)O"
ert = "C[C@@H]1[C@@H]2[C@H](C(=O)N2C(=C1S[C@H]3C[C@H](NC3)C(=O)NC4=CC=CC(=C4)C(=O)O)C(=O)O)[C@@H](C)O"
ms = []
for name, smi in (("cefalexin", cfx), ("ceftriaxone", ctx), ("meropenem", mer), ("ertapenem", ert)):
    m = from_smiles(smi, abbrev=True); ms.append(m)
    print(name, "stereo = CIP:", got(m) == cip(smi), "|", core(m, smi))
S = Scene(Style()); S.row(ms[:2], gap=1.5); print(S.save("cephems.png", dpi=300)); S.check()
S = Scene(Style()); S.row(ms[2:], gap=1.5); print(S.save("carbapenems.png", dpi=300)); S.check()
