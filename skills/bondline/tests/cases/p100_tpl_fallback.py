# Templates and the like= safety net, nortropanes, butorphanol, a like= product on a template.
# 1. from_smiles's fallback to RDKit's own layout (meant for like=) judged a templated layout by its bond-length ratio,
#    so any template with perspective bonds fell back wherever RDKit's own layout was in shape: nortropinone (CID
#    11309512) was drawn flat. A template's own bonds now count as drawn; nortropinone and noratropine (CID 12442859)
#    take the tropane drawing without the N-Me ("nortropane"), trospium (CID 5284632) with its spiro pyrrolidine standing
#    on N8 ("spirotropane"): N8 2.5 BU above C3, the N-bridge wedged, check() OK, R/S read back = RDKit's CIP
# 2. butorphanol (CID 5361092: a 14-hydroxymorphinan without the 4,5-ether) takes the 14-hydroxymorphinans' drawing on
#    the morphinan's rings: the 14-OH out to the right, the N-bridge wider round it (its OH ran into C10's bond)
# 3. scopolamine like= hyoscyamine: the scopine template fitted onto the shared atoms, its epoxide O inside the cage
#    (it stood 2.6-3.4 BU off on crossing bonds), the N-bridge wedged as in hyoscyamine, the C6/C7 marks hashes on C-O
# 4. the same for like=: nortropinone like= tropinone kept the cage only where RDKit's own layout was bad (the 40 deg at
#    C1 between ring and bridge is the drawing's, now counted as drawn); hyoscyamine like= scopolamine (drawn turned
#    over) keeps its N-bridge wedged (the like= map turned by the molecule's symmetry, C1 and C5 swapped)
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
def cip(smi):
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
def got(m):
    return {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
Q = Chem.MolFromSmarts("N1[#6]2[#6][#6][#6][#6]1[#6][#6]2")   # N8, C1, C2, C3, C4, C5, C6, C7
def cage(m, smi):
    h = Chem.MolFromSmiles(smi).GetSubstructMatch(Q); n8, c3 = m[h[0]], m[h[3]]
    return f"N8-C3 {tuple(round(float(v), 2) for v in n8.xy - c3.xy)}, N-bridge {sorted(m.find(m[h[k]], n8).style for k in (1, 5))}"

nor = {"nortropinone": "C1C[C@H]2CC(=O)C[C@@H]1N2", "noratropine": "C1C[C@H]2CC(C[C@@H]1N2)OC(=O)C(CO)C3=CC=CC=C3",
       "trospium": "C1CC[N+]2(C1)[C@@H]3CC[C@H]2CC(C3)OC(=O)C(C4=CC=CC=C4)(C5=CC=CC=C5)O"}
ms = []
for name, smi in nor.items():
    m = from_smiles(smi); ms.append(m); print(name, "stereo = CIP:", got(m) == cip(smi), "|", cage(m, smi))
S = Scene(Style()); S.row(ms, gap=1.5); print(S.save("nortropanes.png", dpi=300)); S.check()

but = "C1CC[C@]2([C@H]3CC4=C([C@]2(C1)CCN3CC5CCC5)C=C(C=C4)O)O"
m = from_smiles(but); c14, o14, n = m[3], m[23], m[12]
print("butorphanol stereo = CIP:", got(m) == cip(but), "| 14-O from C14", tuple(round(float(v), 2) for v in o14.xy - c14.xy),
      "N from C14", tuple(round(float(v), 2) for v in n.xy - c14.xy))
S = Scene(Style()); S.row([m]); print(S.save("butorphanol.png", dpi=300)); S.check()

hy = "CN1[C@@H]2CC[C@H]1CC(C2)OC(=O)[C@H](CO)C3=CC=CC=C3"
sco = "CN1[C@@H]2CC(C[C@H]1[C@H]3[C@@H]2O3)OC(=O)[C@H](CO)C4=CC=CC=C4"
a = from_smiles(hy); b = from_smiles(sco, like=a)
print("scopolamine like= hyoscyamine stereo = CIP:", got(b) == cip(sco), "|", cage(b, sco), "| O from N8",
      tuple(round(float(v), 2) for v in b[9].xy - b[1].xy), "| C-O marks", sorted(b.find(b[k], b[9]).style for k in (7, 8)))
S = Scene(Style()); S.row([a, S.arrow(), b]); print(S.save("scopolamine_like.png", dpi=300)); S.check()

one, nor1 = "CN1[C@@H]2CC[C@H]1CC(=O)C2", "C1C[C@H]2CC(=O)C[C@@H]1N2"
a = from_smiles(one); b = from_smiles(nor1, like=a); c = from_smiles(sco); d = from_smiles(hy, like=c)
print("nortropinone like= tropinone stereo = CIP:", got(b) == cip(nor1), "|", cage(b, nor1))
print("hyoscyamine like= scopolamine stereo = CIP:", got(d) == cip(hy), "|", cage(d, hy))
S = Scene(Style()); S.row([a, S.arrow(), b, c, S.arrow(), d]); print(S.save("like_tropanes.png", dpi=300)); S.check()
