# Tropanes on curated templates (TEMPLATES "scopine" and "tropane"), drawn as textbooks draw cocaine and atropine: the
# piperidine ring the outline (C3 at the bottom, C2/C4 a chair-like zigzag), the N-bridge in front on longer
# (perspective) bonds with N-Me straight up, the C6-C7 bridge behind it inside the ring on short ones. The bridgeheads'
# marks go on the N-bridge, both wedged (the drawing is turned over if RDKit's choice comes out hashed); the ester side
# chains (benzoate, tropate) leave C2/C3 downwards, clear of the cage.
# 1. cocaine (PubChem CID 446220), scopolamine (CID 3000322, its 6,7-epoxide O inside the cage under N8) and ecgonine
#    methyl ester (CID 104904, esters contracted): check() OK, R/S read back = RDKit's CIP at every centre
# 2. tropinone (CID 446337) -> tropine (CID 449293) -> hyoscyamine (CID 154417) with like=: each product keeps the
#    N-bridge wedges (a like= cage bond the drawing leaves plain used to drop a bridgehead's only mark)
# 3. anisodamine (6-OH on the C6-C7 bridge, which has no room inside the ring) keeps RDKit's own layout
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
def cip(smi):
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
def got(m):
    return {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
Q = Chem.MolFromSmarts("[#6]N1[#6]2[#6][#6][#6][#6]1[#6][#6]2")   # N-Me, N8, C1, C2, C3, C4, C5, C6, C7
def cage(m, smi):                                         # N8 over C3, the N-bridge's marks, the C6-C7 bridge's bonds
    h = Chem.MolFromSmiles(smi).GetSubstructMatch(Q); n8, c3 = m[h[1]], m[h[4]]
    nb = sorted(m.find(m[h[k]], n8).style for k in (2, 6))
    L = sorted(round(float(norm(m[h[i]].xy - m[h[j]].xy)), 2) for i, j in ((2, 8), (8, 7), (7, 6), (2, 1), (6, 1)))
    return f"N8-C3 {tuple(round(float(v), 2) for v in n8.xy - c3.xy)}, N-bridge {nb}, bridge bonds {L}"

coc = "CN1[C@H]2CC[C@@H]1[C@H]([C@H](C2)OC(=O)C3=CC=CC=C3)C(=O)OC"
sco = "CN1[C@@H]2CC(C[C@H]1[C@H]3[C@@H]2O3)OC(=O)[C@H](CO)C4=CC=CC=C4"
eme = "CN1[C@H]2CC[C@@H]1[C@H]([C@H](C2)O)C(=O)OC"
ms = []
for name, smi, kw in (("cocaine", coc, {}), ("scopolamine", sco, {}), ("ecgonine methyl ester", eme, {"abbrev": True})):
    m = from_smiles(smi, **kw); ms.append(m)
    print(name, "stereo = CIP:", got(m) == cip(smi), "|", cage(m, smi))
S = Scene(Style()); S.row(ms, gap=1.5); print(S.save("tropanes.png", dpi=300)); S.check()

one = "CN1[C@@H]2CC[C@H]1CC(=O)C2"
ol = "CN1[C@@H]2CC[C@H]1CC(C2)O"
hy = "CN1[C@@H]2CC[C@H]1CC(C2)OC(=O)[C@H](CO)C3=CC=CC=C3"
a = from_smiles(one); b = from_smiles(ol, like=a); c = from_smiles(hy, like=b)
for name, m, smi in (("tropinone", a, one), ("tropine", b, ol), ("hyoscyamine", c, hy)):
    print(name, "stereo = CIP:", got(m) == cip(smi), "|", cage(m, smi))
S = Scene(Style()); S.row([a, S.arrow(), b, S.arrow(), c]); print(S.save("tropinone_atropine.png", dpi=300)); S.check()

ani = "CN1[C@@H]2CC(C[C@H]1[C@@H](C2)O)OC(=O)[C@H](CO)C3=CC=CC=C3"
m = from_smiles(ani); h = Chem.MolFromSmiles(ani).GetSubstructMatch(Q)
print("anisodamine on the template:", bool(abs(norm(m[h[1]].xy - m[h[4]].xy) - 2.5) < 0.05), "| stereo = CIP:", got(m) == cip(ani))
