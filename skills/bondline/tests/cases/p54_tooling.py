# Coverage for the calls REFERENCE.md documents that no other case made: m.chain (labels from a list, None meaning C,
# or a dict; orders from a list or a dict; automatic angles after a triple bond), m.move, m.center, m.rotate and m.flip
# on (S)-carvone (atom positions, its hash, a lone pair placed by hand, the stereo descriptor, and each double bond's
# drawn side, one of them set by hand; flipped off the origin, with a depth z set by hand) and a pinned charge, S.plus
# between two structures, and S.review / S.zoom (the close-up sheets of SKILL.md's quality gate). Positions, angles
# and sides are printed rather than save()'s sizes, so the case checks them even where PNG hashes aren't compared.
import math
import numpy as np
from PIL import Image
from bondline import *

def f(v): return "(%.3f, %.3f)" % tuple(np.round(np.asarray(v, float), 3) + 0.0)
def xy(m): return np.array([a.xy for a in m.atoms])
def angle_at(m, x):
    p, q = [n.xy - x.xy for n in m.nbrs(x)]
    return round(math.degrees(math.acos(max(-1.0, min(1.0, float(p @ q / np.linalg.norm(p) / np.linalg.norm(q)))))), 1)

print("== chain: atoms at the angles given, labels from a list (None: C) or a dict, orders from a list or a dict")
m = Mol(); a = m.atom("C", (0, 0))
run = m.chain(a, [30, -30, 30, -30, 30], ["C", None, "C", "O", "C"], [1, 2, 1, 1, 1])
br = m.chain(a, [150, 210], {1: "NH2"})
print("run:", " ".join(x.label + f(x.xy) for x in run))
print("branch:", " ".join(x.label + f(x.xy) for x in br))
t = Mol(); [t.atom("C", q) for q in ((0, 0), (1, 0), (5, 3))]
print("centre of atoms at (0, 0), (1, 0), (5, 3) (their mean):", f(t.center()))
print("orders along the run:", [m.find(p, q).order for p, q in zip([a] + run, run)])
y = Mol(); y0 = y.atom("C", (0, 0))
yn = y.chain(y0, [0, None, None, None], ["C", "C", "C", "OH"], [1, 3, 1, 1])     # angles left to attach()
print("automatic angles: at the two C≡C carbons", [angle_at(y, x) for x in yn[:2]], "deg, at the next", angle_at(y, yn[2]))
try:
    z = Mol(); z0 = z.atom("C", (0, 0)); zn = z.chain(z0, [30, -30], None, {1: 2})
    print("orders from a dict:", [z.find(p, q).order for p, q in zip([z0] + zn, zn)])
except Exception as x: print("orders from a dict:", type(x).__name__)
S = Scene(Style()); S.row([m, y], gap=1.5); S.save("chain.png", dpi=600); S.check()

print("== move, center, rotate: the whole molecule; rotate turns it about its centroid")
cv = from_smiles("CC1=CC[C@@H](CC1=O)C(=C)C")              # (S)-carvone: a ring C=C, a C=O, a C=CH2 and a hash
lp = cv[7].lp(30)                                           # a lone pair on the O, placed by hand
P0 = xy(cv); print("centre:", f(cv.center()))
print("move(2, -1) returns the Mol:", cv.move(2, -1) is cv, "| centre now", f(cv.center()),
      "| every atom moved (2, -1):", bool(np.allclose(xy(cv) - P0, (2, -1))))
c1 = cv.center(); P1 = xy(cv); cv.rotate(90)
print("rotate(90): centre kept:", bool(np.allclose(cv.center(), c1)), "| every atom turned 90 about it:",
      bool(np.allclose(xy(cv) - c1, (P1 - c1) @ np.array([[0, 1], [-1, 0]]))), "| the lone pair placed at 30:", lp.angle)
cv.rotate(-90); cv.move(-2, 1); print("turned and moved back:", bool(np.allclose(xy(cv), P0)))

print("== flip: a left-right mirror about the centroid that swaps wedge and hash and keeps the configuration")
cv.find(cv[8], cv[9]).side = "left"                         # the C=CH2's second line set by hand
cv.move(3, 2); cv[0].z = 0.5                                # off the origin, so the centroid matters; a depth set by hand
fl = cv.copy(keep_lps=True); fl.flip()
print("mirrored about the centroid", f(cv.center()), bool(np.allclose(xy(fl), xy(cv) * (-1, 1) + (2 * cv.center()[0], 0))),
      "| styles:", [b.style for b in cv.bonds if b.style != "plain"], "->", [b.style for b in fl.bonds if b.style != "plain"],
      "| lone pair:", cv[7].lps[0].angle, "->", fl[7].lps[0].angle, "| depth z:", cv[0].z, "->", fl[0].z)
nm = from_smiles("C[N+](=O)[O-]", abbrev=False); nm[1].charge_at = 30   # nitromethane, its N+ charge pinned at 30
nf = nm.copy(); nf.flip(); print("pinned charge:", nm[1].label, nm[1].charge, nm[1].charge_at, "->", nf[1].charge_at)
print("configuration kept:", stereo_report(cv)["atoms"].get(cv[4]) == stereo_report(fl)["atoms"].get(fl[4]))
S = Scene(Style()); S.row([cv, fl, nm, nf], gap=1.5); S.save("flip.png", dpi=600); S.check()
sides = [(b, S._dside(b), S._dside(fl.find(fl[b.a.name], fl[b.b.name]))) for b in cv.bonds if b.order == 2]
for b, s0, s1 in sides: print(f"  {b.a}={b.b}{' (side set by hand)' if b.side else ''}: drawn side {s0} -> {s1}")
print("every double bond's side mirrored:", all(s1 == -s0 for _, s0, s1 in sides))

print("== plus: centred in the gap between two structures, on the row's axis")
S = Scene(Style()); k = from_smiles("CC(=O)C"); e = from_smiles("OCC"); p = S.plus()
S.row([k, p, e]); S.save("plus.png", dpi=600); S.check()
bk, be = S._mol_box(k, curlies=False, prep=False), S._mol_box(e, curlies=False, prep=False)
print("+ to the left structure %.1f pt, to the right one %.1f pt, %.1f pt off the axis" % (p.x - bk[2], be[0] - p.x, p.y))

print("== review and zoom: a sheet of close-ups of every molecule and arrow (review) or of every arrow (zoom)")
S = Scene(Style())
s1 = Mol(); c = s1.atom("C", (0, 0), name="C"); s1.attach(c, 210, "Me"); s1.attach(c, 90, "O", 2, name="Oc")
Or = s1.attach(c, 330, "O", name="Or"); s1.attach(Or, 30, "Me")
oh = hydroxide(); oh.key.name = "Ob"
s1.attack(oh, c); S.curly(s1["Ob"].lp(), c); S.curly((c, s1["Oc"]), s1["Oc"])
s2 = s1.copy(); s2.join(s2["C"], s2["Ob"]); s2["Ob"].charge = 0; s2.find(s2["C"], s2["Oc"]).order = 1; s2["Oc"].charge = -1
S.row([s1, S.arrow(), s2]); S.save("step.png", dpi=600); S.check()
for fn, n in ((S.review("review.png", dpi=300), len(S.mols) + len(S.curlies)), (S.zoom("zoom.png", dpi=300), len(S.curlies))):
    size = Image.open(fn).size
    print(fn, size, f"= {n} close-ups, three a row:", size == (540 * 3, 560 * -(-n // 3)))
S = Scene(Style()); S.row([from_smiles("CCO")]); print("zoom with no arrows returns the full render:", S.zoom("bare.png", dpi=300))
