# Sweep 4 of chairs and chair-like transition states:
# 1. chair() gives its ring atoms depth (the upper long edge is the back one), so an axial bond that crosses a ring edge
#    in projection breaks the bond behind it: a front axial breaks the back edge, a back axial goes behind the front
#    edge (up to its label, when the label stands just past it); check() no longer calls either a crossing.
# 2. A dotted bond between two ring labels 1 BU apart holds three dots, not two (which read as a lone pair).
# 3. A double bond between chair atoms (in the ring or an open chair TS) puts its second line outside where a ring label across the ring is in its way; two
#    groups on neighbouring chair atoms whose labels meet get check() advice naming which bond to lengthen.
import numpy as np
from bondline import *

def issues(S):
    S._build(); return S.check(quiet=True) or []
def gaps(m):
    return sorted((str(b.a.name), str(b.b.name)) for b in m.bonds if getattr(b, "_gaps", None))

print("== 1. all six axial bonds, both chairs: the crossings are drawn with depth")
for flip in (False, True):
    S = Scene(Style()); m = Mol(); at, ax, eq = m.chair(flip=flip)
    for i, a in enumerate(at): a.name = f"C{i}"; m.attach(a, ax[i], "C").name = f"X{i}"
    S.row([m]); print(flip, issues(S), "broken:", gaps(m), "z:", [x.z for x in at])
    if not flip: S.save("axial.png", dpi=300)
print("== 1b. a labelled axial group on a back atom goes behind the front edge, up to its label")
S = Scene(Style()); m = Mol(); at, ax, eq = m.chair()
for i, a in enumerate(at): a.name = f"C{i}"
m.attach(at[2], ax[2], "H").name = "Hax"; m.attach(at[1], ax[1], "Cl").name = "Cl"; m.attach(at[4], eq[4], "Me").name = "Me"
S.row([m]); print(issues(S), "broken:", gaps(m)); S.save("axialH.png", dpi=300)

print("== 2. B...O dotted bonds on a chair hold three dots")
S = Scene(Style()); m = Mol(); at, ax, eq = m.chair()
for a, k, lab in zip(at, ("b", "o1", "c1", "c2", "c3", "o2"), ("B", "O", "C", "C", "C", "O")): a.name = k; a.label = lab
m.find(m["o2"], m["b"]).style = "dot"; m.find(m["b"], m["o1"]).style = "dot"
S.row([m]); S._build()
for b in m.bonds:
    if b.style == "dot": print(b.a.name, b.b.name, "dots", S._dot_layout(b)[2])

print("== 3. a chair aldolate: C=O second line outside, clear of the ring O; converging labels get advice")
def aldolate(et=1.0, me=1.0):
    S = Scene(Style()); m = Mol(); at, ax, eq = m.chair()
    for a, k, lab in zip(at, ("b", "o1", "c1", "c2", "c3", "o2"), ("B", "O", "C", "C", "C", "O")): a.name = k; a.label = lab
    m.attach(m["b"], ax[0], "R"); m.attach(m["b"], eq[0], "R"); m.attach(m["c1"], eq[2], "Et", length=et)
    m.attach(m["c2"], ax[3], "Me", length=me); m.attach(m["c3"], eq[4], "Ph"); m.attach(m["c3"], ax[4], "H")
    m.find(m["c1"], m["o1"]).order = 2; m.find(m["o1"], m["b"]).style = "dot"
    S.row([m]); return S, m
S, m = aldolate(); iss = issues(S)
print([x for x in iss if "converge" in x][:1])
print("C=O side:", S._dside(m.find(m["c1"], m["o1"])), "runs into O:", any("runs into label Atom(O:o2)" in x for x in iss))
S, m = aldolate(0.85, 1.2); print("advice taken:", issues(S)); S.save("aldolate.png", dpi=300)
print("== 3b. an open chair TS (Claisen): the C=C across from the ring O takes its second line outside")
S = Scene(Style()); m = Mol(); at, ax, eq = m.chair()
for a, n, l in zip(at, ("c1", "c2", "o3", "c4", "c5", "c6"), ("C", "C", "O", "C", "C", "C")): a.name = n; a.label = l
m.unbond(m["c1"], m["c6"]); m.find(m["c1"], m["c2"]).order = 2; m.find(m["c5"], m["c6"]).order = 2
m.attach(m["c2"], eq[1], "OR"); m.attach(m["c4"], eq[3], "Pr")
S.row([m]); print(issues(S), "c5=c6 side:", S._dside(m.find(m["c5"], m["c6"])), "c1=c2 side:", S._dside(m.find(m["c1"], m["c2"])))
