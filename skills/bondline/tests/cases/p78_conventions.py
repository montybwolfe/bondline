# Conventions as ChemDraw, the lecture slides and Clayden draw them. (1) An equilibrium arrow's halves: each barb as
# far from its shaft's centre as a full head's (ChemDraw's half head; it was 1.6 times that), the shafts 0.23 bond apart
# (ChemDraw's 300 % of the line width; was 0.18) and staggered 0.115 bond, each half starting that far in from the
# other's head; save_cdxml() exports that spacing. (2) A lone ion typed anchor first (OMe, OR, CN, OAc) carries its
# charge by the anchor, ⊖OMe, not after the last letter (OMe⊖ read as a charge on the methyl); a whole-ion formula
# (NMe4, BF4), a metal-centred one (MgBr), a label typed leftwards (MeO) and a one-word label (Base) keep the charge
# after the last letter.
from bondline import *
import re
import numpy as np

S = Scene(Style())
a = from_smiles("CC(C)=O"); b = from_smiles("CC(O)=C")
eq = S.arrow(kind="<=>"); S.row([a, eq, b])
print(S.save("equilibrium.png", dpi=300)); S.check()
st = S.st; B = st.bond
P = [np.asarray(p[1], float) for p in S._item_geo(eq)["prims"] if p[0] == "poly"]
print("== equilibrium halves (BU): tail, tip, barb from the shaft centre; centres apart; a full head's half-width")
for q in P:
    xs = q[:, 0]
    sc = (q[0, 1] + q[-1, 1]) / 2                                   # (first and last points: the tail's two corners)
    barb = max(abs(q[:, 1] - sc))
    print(f"  tail x {q[0, 0] / B:.3f} tip x {xs[1] / B:.3f} barb {barb / B:.3f}")
c0 = [(q[0, 1] + q[-1, 1]) / 2 for q in P]
print(f"  centres apart {abs(c0[0] - c0[1]) / B:.3f}, head half-width {st.head_w / B:.3f}")
x = S.save_cdxml(); print("  cdxml", re.findall(r'ArrowShaftSpacing="(\d+)"', x))

S = Scene(Style()); ms = []
for lab, q in (("OMe", -1), ("OR", -1), ("CN", -1), ("OAc", -1), ("MeO", -1), ("NMe4", 1), ("BF4", -1), ("MgBr", 1),
               ("Base", -1)):
    m = Mol(); m.atom(lab, (0, 0)).charge = q; ms.append(m)
S.row(ms, gap=1.0); print(S.save("lone_ions.png", dpi=300)); S.check()
print("== lone ion labels: charge before (left of) or after the anchor letter")
side = lambda a: "before" if a._chg[0][0] < S.P(a)[0] else "after"
print(" ", ", ".join(f"{m.atoms[0]._typed} {side(m.atoms[0])}" for m in ms))
