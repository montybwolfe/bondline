# Joins the geometry check (tests/geomcheck.py) found open, now clean: a centred C=O nearly in line with a ring bond
# (its near line meets that bond, which stops there: no nub, no stub in the gap); a terminal double bond whose two
# substituents stand on one side (offset to that side: a centred pair could meet only one); a bold C=C beside a wedge's
# tip and a hash (the bold line's corners mitred or bevelled into the wedge); a perspective ring's Kekule double bonds
# meeting its tapering and back edges (a join fill at each corner). Each prints geomcheck's findings and its numbers.
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), ".."))   # tests/geomcheck.py
from bondline import *
import numpy as np
import geomcheck

def show(name, S, m):
    fs = [f for f in geomcheck.check(S) if f["rule"] != "template"]
    print(name + ":", "OK" if not fs else "")
    for f in fs: print(f"  {f['rule']} | {f['where']} | {f['msg']}")
    print("  double bonds (side):", [S._dside(b) for b in m.bonds if b.order == 2], " join fills:", len(m._jprims))

# a cage ketone pinned in perspective: C1's C=O 165 deg from the bond to C6
pins = {6: (0, 0), 1: (0.78, 0.2), 0: (1.65, 0.69), 2: (0.46, -0.58), 3: (-0.5, -0.3), 4: (-1.48, -0.59), 5: (-0.94, 0.29),
        7: (0, -0.96), 10: (-0.54, -1.85), 11: (0.43, -1.54), 8: (-0.94, -1.22), 9: (0.89, -1.41)}
m = from_smiles("O=C1C2CCCC1C(C)(O)CC2", xy=pins); m.find(m[6], m[7]).behind = True; m.find(m[7], m[9]).behind = True
S = Scene(Style()); S.add(m); show("C=O nearly in line with a ring bond", S, m)
b = m.find(m[1], m[6]); L = [np.asarray(p[1], float) for p in m.find(m[0], m[1])._prims]
print("  C6-C1 stops", round(float(np.hypot(*(b._prims[0][1][1] - S.P(m[1])))), 2), "pt short of C1, on the C=O's near line:",
      min(round(float(np.hypot(*(P[1] - b._prims[0][1][1]))), 3) for P in L) == 0.0)

# terminal double bonds whose other two bonds both stand on one side
for name, lab in (("C=O, both bonds on one side", "O"), ("C=CH2, both bonds on one side", None)):
    m = Mol(); c = m.atom("C", (0, 0)); m.attach(c, 165); m.attach(c, 245); m.attach(c, 90, lab, 2)
    S = Scene(Style()); S.add(m); show(name, S, m)

# a bold C=C, a hash and a wedge at each end (as an alkene drawn in perspective)
m = Mol(); ca = m.atom("C", (-0.5, 0)); cb = m.atom("C", (0.5, 0)); m.bond(ca, cb, 2, style="bold")
m.attach(ca, 150, "H", style="hash"); m.attach(ca, 210, "Me", style="wedge")
m.attach(cb, 30, "Me", style="hash"); m.attach(cb, -30, "H", style="wedge")
S = Scene(Style()); S.add(m); show("bold C=C between a hash and a wedge", S, m)

# a perspective benzene (bold front edge) drawn Kekule
m = Mol(); p = m.atom("Pd", (0, 0)); r = m.persp_ring(6, center=(0.0, 2.0), toward=p)
for i, j in ((0, 1), (2, 3), (4, 5)): m.find(r[i], r[j]).order = 2
S = Scene(Style()); S.add(m); show("perspective benzene, Kekule", S, m)
