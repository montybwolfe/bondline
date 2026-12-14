# 1.2.0: 1,2-shifts. Textbooks draw the arrow of a 1,2-shift (hydride, methyl, a ring bond in a ring expansion) as a
# short, gently curved arrow from the middle of the migrating bond to the cationic neighbour, on the open side, never
# a loop round an atom. An arrow written into the bond the group forms (X-Y into Mid(Y, Z), Z bonded to X) is drawn
# onto Z, as one written onto Z is (the forming bond's middle sits against Y's own label and bonds); a clean candidate
# that turns less than Scene.LOOP_TURN is preferred to a loop; a head into a bond may come as close to the bond's own
# end labels as a head onto an atom. Printed per arrow: its family, turn, the tail's place along its bond (0.5 the
# middle), how far the head's tip is from Z and from the group (BU), and check()'s arrow lines.
import numpy as np
from bondline import *

def t_on(b, X):
    p, q = b._vis; v = q - p; return round(float((np.asarray(X) - p) @ v / (v @ v)), 2)

def report(S, name, c, y, z):
    S.save(name + ".png")
    bu = S.st.bond; d = lambda a: norm(c._P - S.P(a)) / bu
    print(f"== {name}: {S._aclass(c)} {c._sweep:.0f} deg, tail {t_on(c.src[0].mol.find(*c.src), c._T)}, "
          f"head {d(z):.2f} BU from Z, {d(y):.2f} from the group, loop {c._sweep > S.LOOP_TURN}")
    for x in S._arrow_issues(): print("  ", x)

# The group is drawn beside Z (60 deg round X from it, 1 BU away), as slides draw a shift about to happen: there the
# forming bond's middle is hemmed in, and the old solver looped round the group or round X.
# a 1,2-hydride shift (3-methylbutan-2-yl cation), written into the forming H-C bond and onto the cation
XY = {0: (-1.73, 0), 1: (-0.87, 0.5), 2: (0, 0), 3: (0.87, -0.5), 4: (0, 1), 5: (0, -1)}
for to_mid in (True, False):
    S = Scene(Style()); m = from_smiles("C[CH+]C(C)([H])C", explicit_h=True, xy=XY)
    z, x, y = m[1], m[2], m[4]
    c = S.curly((x, y), Mid(y, z) if to_mid else z); S.add(m)
    report(S, "hydride_mid" if to_mid else "hydride", c, y, z)

# a 1,2-methyl shift (3,3-dimethylbutan-2-yl cation, the Wagner-Meerwein / pinacol-type step)
S = Scene(Style()); m = from_smiles("C[CH+]C(C)(C)C", labels={4: "Me"}, xy=XY)
z, x, y = m[1], m[2], m[4]
c = S.curly((x, y), Mid(y, z)); S.add(m)
report(S, "methyl", c, y, z)

# a ring expansion: a ring bond of the (1-hydroxycyclohexyl)methyl cation migrates to the CH2+ (semipinacol)
S = Scene(Style())
m = from_smiles("[CH2+]C1(O)CCCCC1", xy={0: (0.5, -0.87), 1: (0, 0), 2: (0.5, 0.87), 3: (-0.5, 0.87), 4: (-1.5, 0.87),
                                         5: (-2, 0), 6: (-1.5, -0.87), 7: (-0.5, -0.87)})
z, x, y = m[0], m[1], m[7]
c = S.curly((x, y), Mid(y, z)); S.add(m)
report(S, "ring", c, y, z)
