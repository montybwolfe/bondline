# Layout items (1.2.0, layout2).
# 1. a bond in no ring that RDKit stretched (XPhos's biaryl, 1.60 BU) and that cannot be set back because an alkyl
#    branch on a ring atom sits in the way whichever face it shows (the ortho iPr is symmetric about its bond: one
#    methyl lands on the PCy2) is set back with that branch turned 30 deg off its bisector (the gem position); the
#    turn is marked deliberate, so check() prints it as a note. A branch with a label (an ester, an OH) is not turned.
from bondline import *

def blen(m): L = [norm(b.a.xy - b.b.xy) for b in m.bonds]; return f"{min(L):.2f}-{max(L):.2f}"
print("== 1. a stretched bond set back with an alkyl branch turned")
row = []
for name, smi in [("XPhos", "CC(C)C1=CC(=C(C(=C1)C(C)C)C2=CC=CC=C2P(C3CCCCC3)C4CCCCC4)C(C)C"),
                  ("cannabidiol", "CCCCCC1=CC(=C(C(=C1)O)[C@@H]2C=C(CC[C@H]2C(=C)C)C)O"),
                  ("amlodipine", "CCOC(=O)C1=C(NC(=C(C1C2=CC=CC=C2Cl)C(=O)OC)C)COCCN")]:
    m = from_smiles(smi); row.append(m); S = Scene(); S.add(m); iss = S.check(quiet=True)
    turned = sorted(a.name for a in m.atoms if getattr(a, "deliberate", False))
    print(f"  {name:12} bonds {blen(m)} BU, turned {turned}, check() issues {len(iss)}")
    for i in iss: print("    ", str(i)[:110])
S = Scene(); S.row(row[:2]); S.save("p137_xphos.png", dpi=300)
