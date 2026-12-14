# Labels between two bonds that read as one word or sit on a ring corner (1.2.0, labels2): turning the label cannot
# help, a whole branch has to move.
# 1. sofosbuvir: a stereocentre's mark straight on from another bond is opened by turning a branch; the turn that put
#    the NH's H on one line with the phenoxy O ("HN O") is refused, so the mark goes onto P-OPh instead (P-N plain).
# 2. NAD+: a P-O-P link between two phosphates laid as crosses is set straight on, so the two P's groups stand side by
#    side (the O- and =O were turned into one another); ATP's triphosphate (every link would have to move) is left.
# 3. Ala-Phe-Gly: an NH's stacked H 1 BU under a ring corner counts against the layout, so RDKit's second opinion is
#    taken (the benzyl turned away).
from bondline import *

def P_groups(m):
    return [sorted(round(ang(n.xy - a.xy)) % 360 for n in m.nbrs(a)) for a in m.atoms if a.label == "P"]
row = []
for name, smi in [("sofosbuvir", "C[C@@H](C(=O)OC(C)C)N[P@](=O)(OC[C@@H]1[C@H]([C@@]([C@@H](O1)N2C=CC(=O)NC2=O)(C)F)O)OC3=CC=CC=C3"),
                  ("NAD+", "C1=CC(=C[N+](=C1)[C@H]2[C@@H]([C@@H]([C@H](O2)COP(=O)([O-])OP(=O)(O)OC[C@@H]3[C@H]([C@H]([C@@H](O3)N4C=NC5=C(N=CN=C54)N)O)O)O)O)C(=O)N"),
                  ("Ala-Phe-Gly", "C[C@@H](C(=O)N[C@@H](CC1=CC=CC=C1)C(=O)NCC(=O)O)N"),
                  ("ATP", "C1=NC(=C2C(=N1)N(C=N2)[C@H]3[C@@H]([C@@H]([C@H](O3)COP(=O)(O)OP(=O)(O)OP(=O)(O)O)O)O)N")]:
    m = from_smiles(smi); row.append(m); S = Scene(); S.add(m); iss = S.check(quiet=True)
    marks = sorted(f"{b.a.label or 'C'}-{b.b.label or 'C'}" for b in m.bonds if b.style in ("wedge", "hash") and "P" in (b.a.label, b.b.label))
    print(f"{name:12} P groups {P_groups(m)} P marks {marks} check() issues {len(iss)}")
    for i in iss: print("    ", str(i)[:110])
for k, (a, b) in enumerate([(0, 2), (1, 3)]):
    S = Scene(); S.row([row[a], row[b]]); S.save(f"p138_labels_{k + 1}.png", dpi=200)
