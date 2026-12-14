# Homolysis: the two fishhooks from one bond are mirror-image arches on one side of it (Clayden), above a level bond
# and on the clearer side otherwise; check() flags a pair drawn on opposite sides (or unlike, more than 40 deg apart in
# turn, which side= and bend= do not reach: the pair is matched), and any curly arrow that loops back on itself (more
# than 225 deg of turn).
from bondline import *
import numpy as np

def side(S, c):
    A, B = S.P(c.src[0]), S.P(c.src[1]); M = (A + B) / 2; v = c._arc[len(c._arc) // 2] - M
    return "above" if v[1] > 0 else "below"

def report(S, name):
    S.save(name + ".png")
    print(f"== {name}:", "; ".join(f"#{i} {side(S, c)} {c._sweep:.0f} deg {'ccw' if c._ccw else 'cw'}" for i, c in enumerate(S.curlies)))
    for x in S._arrow_issues(): print("  ", x)

def bromine(L=1.3):
    m = Mol(); a = m.atom("Br", (0, 0), name="Br1"); m.attach(a, 0, "Br", name="Br2", length=L, free=True); return m

S = Scene(Style()); m = bromine()
S.fish((m["Br1"], m["Br2"]), m["Br1"]); S.fish((m["Br1"], m["Br2"]), m["Br2"]); S.add(m)
report(S, "br2")

S = Scene(Style()); m = from_smiles("CC(C)(C)OOC(C)(C)C")
o1, o2 = [a for a in m.atoms if a.label == "O"]
S.fish((o1, o2), o1); S.fish((o1, o2), o2); S.add(m)
report(S, "peroxide")

S = Scene(Style()); m = bromine()                          # forced onto opposite sides: check() says so
S.fish((m["Br1"], m["Br2"]), m["Br1"], side="left"); S.fish((m["Br1"], m["Br2"]), m["Br2"], side="left"); S.add(m)
report(S, "opposite")

S = Scene(Style()); m = from_smiles("CC(C)=O")             # asked to loop: check() flags it
c, o = [a for a in m.atoms if a.label == "O"][0].mol.nbrs([a for a in m.atoms if a.label == "O"][0])[0], [a for a in m.atoms if a.label == "O"][0]
S.curly((c, o), o, bend=270); S.add(m)
report(S, "loop")
