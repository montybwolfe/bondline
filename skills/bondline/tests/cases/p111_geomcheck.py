# tests/geomcheck.py, the geometry check of what the engine drew (its primitives after layout, read only): known-good
# figures come out OK, and each rule finds the fault it is for, in hand-made figures or in primitives broken on purpose
# (lines cut short, a join's fill taken out). Nothing here is saved: check() reads the built drawing.
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), ".."))   # tests/geomcheck.py
from bondline import *
import numpy as np
import geomcheck
from matplotlib.patches import Polygon

def show(name, S, **kw):
    fs = geomcheck.check(S, **kw)
    print(name + ":", "OK" if not [f for f in fs if f["rule"] != "template"] else "")
    for f in fs: print(f"  {f['rule']} | {f['where']} | {f['msg']}")

def swap(S, old, new):
    """Replace primitive old (a bond's or a join's) with the list new, in the bond and in the built drawing."""
    S._build(); P = S._built[1]; i = next(k for k, p in enumerate(P) if p is old); P[i:i + 1] = new
    for m in S.mols:
        for b in m.bonds:
            if any(p is old for p in b._prims): b._prims = [q for p in b._prims for q in (new if p is old else [p])]

def cut(S, b, at, by):
    """b's line pulled back by `by` pt at atom `at`."""
    pr = b._prims[0]; P = [np.asarray(p, float) for p in pr[1]]; k = 0 if np.hypot(*(P[0] - S.P(at))) < np.hypot(*(P[-1] - S.P(at))) else -1
    u = (P[-1 - k] - P[k]) / np.hypot(*(P[-1 - k] - P[k])); P[k] = P[k] + u * by; swap(S, pr, [(pr[0], P) + tuple(pr[2:])])

# known-good figures: nothing found; the template each from_smiles skeleton used. (Ethinylestradiol's C17 is a cross of
# four bonds turned 24 deg, which reads as an X, not a Fischer projection; the norbornene adduct's wedges run from
# bridgeheads, which the cage fixes.)
for name, smi in (("aspirin", "CC(=O)Oc1ccccc1C(=O)O"), ("menthol", "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O"),
                  ("testosterone", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C"),
                  ("ethinylestradiol", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@]2(C#C)O)CCC4=C3C=CC(=C4)O"),
                  ("strychnine", "C1CN2CC3=CCO[C@H]4CC(=O)N5[C@H]6[C@H]4[C@H]3C[C@H]2[C@@]61C7=CC=CC=C75"),
                  ("camphor", "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2"),
                  ("cocaine", "CN1[C@H]2CC[C@@H]1[C@H]([C@H](C2)OC(=O)C3=CC=CC=C3)C(=O)OC"),
                  ("morphine", "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O"),
                  ("hydroxydicyclopentadiene", "C1[C@H]2C=C[C@@H]1C3C2C=CC3O")):
    S = Scene(); S.add(from_smiles(smi)); show(name, S, smiles={0: smi})

# a floating substituent built by hand (its bond from a bare atom just inside the ring, across the edge's middle)
m = from_smiles("c1ccccc1"); c_ = np.mean([a.xy for a in m.atoms], axis=0); mid = (m[0].xy + m[1].xy) / 2; u = (mid - c_) / np.hypot(*(mid - c_))
i_ = m.atom("C", tuple(mid - 0.25 * u)); m.bond(i_, m.atom("R", tuple(mid + 0.75 * u))); S = Scene(); S.add(m); show("floating R", S)

# empty vertex: both lines at propane's middle carbon pulled back 2 lw; short end: one of isobutane's three
lw = Style().lw
S = Scene(); m = from_smiles("CCC"); S.add(m); S._build()
for b in m.bonds: cut(S, b, m[1], 2 * lw)
swap(S, next(p for p in S._built[1] if p[0] == "poly"), [])        # (and the join's fill, which would mark the vertex)
show("both lines short", S)
S = Scene(); m = from_smiles("CC(C)C"); S.add(m); S._build(); cut(S, m.find(m[1], m[3]), m[1], 1.0 * lw)
show("one line short", S)

# butt shows: propane's join without its fill (a notch), and with one line run on 1 lw past the vertex (a nub)
S = Scene(); m = from_smiles("CCC"); S.add(m); S._build()
j = next(p for p in S._built[1] if p[0] == "poly"); swap(S, j, [])
show("join without its fill", S)
S = Scene(); m = from_smiles("CCC"); S.add(m); S._build(); cut(S, m.find(m[0], m[1]), m[1], -1.0 * lw)
show("line past the vertex", S)

# stub: a wedge alone; collinear wedge: the one wedge of a four-bond centre in a cross; ambiguous wedge
S = Scene(); m = Mol(); a = m.atom("C", (0, 0)); m.attach(a, 30, style="wedge"); S.add(m); show("wedge alone", S)
S = Scene(); m = Mol(); c = m.atom("C", (0, 0))
for t, lab in ((0, "C"), (90, "OH"), (180, "C"), (272, "F")): m.attach(c, t, label=lab)
m.bonds[-1].style = "wedge"; S.add(m); show("cross", S)
S = Scene(); m = Mol(); c = m.atom("C", (0, 0))
for t, lab in ((24, "C"), (114, "OH"), (204, "C"), (296, "F")): m.attach(c, t, label=lab)
m.bonds[-1].style = "wedge"; S.add(m); show("cross turned 24 deg", S)
S = Scene(); m = from_smiles("C[C@H](O)[C@@H](C)O"); S.add(m)
for b in m.bonds: b.style = "plain"
b = m.find(m[1], m[3]); b.style = "wedge"; b.a, b.b = m[1], m[3]; show("wedge between two centres", S)

# labels: an OH set on another bond and on another label (close atoms too); crossing: two molecules' bonds
S = Scene(); m = from_smiles("OCCCC"); S.add(m); m[0].xy = (m[2].xy + m[3].xy) / 2 + (0.0, 0.05); show("O on a bond", S)
S = Scene(); m1, m2 = from_smiles("CC(C)O"), from_smiles("CC(C)O"); S.add(m1, m2); m2.move(*(m1[3].xy + (0.3, 0.1) - m2[3].xy))
show("O on O", S)
S = Scene(); w = Mol(); c = w.atom("C", (0, 0)); w.attach(c, 90, "CH3"); w.attach(c, 210); w.attach(c, -30)
w.attach(c, 72, style="wedge", length=1.25); S.add(w); show("wedge through CH3", S)
S = Scene(); m1, m2 = from_smiles("CC"), from_smiles("CC"); S.add(m1, m2)
m1[0].xy, m1[1].xy = np.array([0.0, 0.0]), np.array([1.0, 0.0]); m2[0].xy, m2[1].xy = np.array([0.5, -0.5]), np.array([0.5, 0.5])
show("two bonds crossing", S)

# pixel step: the joins as the renderer draws them, against their outline's own coverage. Here a renderer that draws
# the join fills on their own, snapped to the pixel grid (matplotlib's default for a path of only level and upright
# edges; a square ring's corners), and the lines unsnapped: a step at each corner
class Snapping(Scene):
    def _draw(self, ax, prims, texts, grid=None):
        J = {id(p) for m in self.mols for p in m._jprims}
        super()._draw(ax, [p for p in prims if id(p) not in J], texts, grid)
        for p in prims:
            if id(p) in J: ax.add_patch(Polygon(np.array(p[1]), closed=True, fc=p[2], ec="none", lw=0, snap=True))
m = Mol(); r = [m.atom("C", xy) for xy in ((0, 0), (1, 0), (1, 1), (0, 1))]
for x, y in zip(r, r[1:] + r[:1]): m.bond(x, y)
S = Snapping(); S.add(m); S._build()
sq = [p for p in S._built[1] if p[0] == "poly"]
print("square ring: corner fills", len(sq), "of only level and upright edges:",
      sum(all(min(abs(q[0] - p[0]), abs(q[1] - p[1])) < 1e-4 for p, q in zip(f[1][:-1], f[1][1:])) for f in sq))
show("square ring, fills snapped", S)
S = Scene(); S.add(m); show("square ring, as the engine draws it", S)
