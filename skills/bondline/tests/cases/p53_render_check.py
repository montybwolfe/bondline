# Rendering, output and check() geometry (the 1.1.x audit's render-check group): an eclipsed Newman projection and
# the C-C bond arrows use on one, check()'s metal list, trigonal spread, a vertex on another structure's bond, a label
# crowding a bond of its own molecule, review()/zoom() close-ups and names, s-orbital electrons, an empty scene, what
# save() returns and the PNG canvas size. One line per fix, which changes if the fix is undone.
from bondline import *

print("== eclipsed Newman: both sets of groups show")
S = Scene(Style())
n = Mol(); f, bk, fs, bs = n.newman(["Me", "H", "H"], ["Me", "H", "H"], back_rot=90)
S.row([n]); S.save("newman_eclipsed.png")
print("back bonds turned off their front partners (deg):",
      [round(abs(adiff(ang(b.xy - bk.xy), ang(a.xy - f.xy)))) for a, b in zip(fs, bs)])
S.check()
S = Scene(Style()); ms = []                                   # (labels that crowd: Br by Br and Ph by Ph get room by
for fl, bl, fr in ((["Br", "Me", "H"],) * 2 + (90,), (["Ph", "H", "H"],) * 2 + (270,), (["Cl", "H", "H"], ["H", "H", "H"], 0)):
    m = Mol(); m.newman(fl, bl, front_rot=fr, back_rot=fr); ms.append(m)                                  # longer bonds)
S.row(ms, gap=1.5); S.save("newman_eclipsed_labels.png"); print("eclipsed Br/Me/H, Ph, and Cl by H (no 'H points into'):", S.check(quiet=True))

print("== E2 on a Newman projection: its C-C bond, seen end on, takes the arrow from the C-H bond anti to Br")
S = Scene(Style())
nw = Mol(); f, bk, fs, bs = nw.newman(["Br", "Me", "H"], ["Me", "H", "H"], front_rot=90, back_rot=30)
br, h = fs[0], bs[2]                                          # Br up in front; the H anti to it, down behind
e2 = S.curly((bk, h), (f, bk)); S.curly((f, br), br)
S.row([nw]); S.save("newman_e2.png", dpi=600); S.check()
cc = nw.find(f, bk); d = e2._P - S.P(f)
print("C-C bond there:", cc is not None, "| lines drawn:", len(cc._prims), "| neighbours of the front C:", len(nw.nbrs(f)),
      "| head inside the circle:", bool(norm(d) < bk._newman_r * S.st.bond), "| aimed within 30 deg of its centre:",
      abs(adiff(ang(e2._d), ang(-d))) <= 30)
S2 = Scene(Style()); nm = Mol(); f2, bk2, fs2, bs2 = nm.newman(["Br", "Me", "H"], ["Me", "H", "H"], front_rot=90, back_rot=30)
S2.curly((bk2, bs2[2]), Mid(f2, bk2)); S2.curly((f2, fs2[0]), fs2[0]); S2.row([nm])        # (the same E2 aimed at Mid(f, bk))
print("E2 into Mid(front C, back C):", S2.check(quiet=True))
nx = nw.copy(); u = {a.uid: a for a in nx.atoms}; F, B, H, X = (u[a.uid] for a in (f, bk, h, br))
nx.unbond(B, H); H.charge = 1; nx.bond(F, B, order=2); nx.unbond(F, X); X.charge = -1
S.validate(nw, nx)
bu = Mol(); bu.newman(["Me", "H", "H"], ["Me", "H", "H"], back_rot=270)
print("butane drawn as a Newman projection:", hill(formula(bu)[0]))
S = Scene(Style())                                            # (the C-C bond gives the front carbon no direction: a
ca = Mol(); f, bk, fs, bs = ca.newman(["H", "Me", "H"], ["H", "H", "Me"], front_rot=0, back_rot=60)   # carbanion's pair
ca.remove(fs[0]); f.charge = -1; f.lp(); S.row([ca]); S.save("newman_carbanion.png", dpi=600)       # where its H was)
print("lone pair of a Newman carbanion at (deg):", round(f.lps[0].angle) % 360)

print("== an empty scene: save() and check() say so")
S = Scene(Style())
try: S.save("empty.png")
except ValueError as e: print("save:", e)
print("check:", S.check(quiet=True))

print("== save() returns plain floats; review() and zoom(): no black bands where a close-up reaches past the figure's edge, the names asked for")
import os
from PIL import Image
S = Scene(Style()); S.row([from_smiles("CC(=O)O")])
w, h = S.save("acid.png", dpi=150)
print("save() returns plain floats to 0.1 pt:", (w, h), type(w).__name__)
S.review("rev.png", dpi=300)
print("corner of a lone structure's close-up (white: no black band):", Image.open("rev.png").convert("RGB").getpixel((12, 32)))
print("zoom('zoom.jpg') returns", repr(S.zoom("zoom.jpg", dpi=300)), "and writes", sorted(f for f in os.listdir() if f.startswith("zoom")))
for f in ("rev.png", "rev_full.png", "zoom.jpg", "zoom_full.png"):
    if os.path.exists(f): os.remove(f)

print("== check() takes the engine's metal list: a tetrahedral ZrCl4 and a cis ScCl2 are metal centres, as on Ti or Pd")
for M, geo, kw in (("Zr", "tet", dict(up="Cl", left="Cl", fr="Cl", br="Cl")), ("Sc", "sqpl", dict(E="Cl", N="Cl"))):
    S = Scene(Style()); m = Mol(); m.ligate(m.atom(M), geo, **kw); S.row([m])
    print(f"{M} ({geo}):", S.check(quiet=True))

print("== s orbitals: the electrons sit inside the sphere (beside a bare atom's nucleus, past a label's letter)")
import numpy as np
S = Scene(Style())
c1 = Mol(); c = c1.atom(xy=(0, 0)); c1.attach(c, 210); c1.attach(c, 330); S.orbital(c, "s", electrons=2, shade="up")
o1 = Mol(); o = o1.atom(label="O", xy=(0, 0)); o1.attach(o, 210); o1.attach(o, 330); S.orbital(o, "s", electrons=2)
S.row([c1, o1], gap=1.5); S.save("s_electrons.png", dpi=600)
for e in [e for e in S.extras if e[0] == "orbital"]:
    pr = S._orbital_prims(e); A = S.P(e[1]); R = norm(np.asarray(next(p for p in pr if p[0] == "orb")[1][0]) - A)
    el = [p for p in pr if p[0] == "dot" and norm(np.asarray(p[1]) - A) > 1e-6]
    print(f"{e[1]!r}: {len(el)} electrons, reaching {max(norm(np.asarray(p[1]) - A) + p[2] for p in el):.1f} pt out; sphere "
          f"{R:.1f} pt; its bonds start {min(norm(np.asarray(q) - A) for b in e[1].mol.bonds for q in b._prims[0][1]):.1f} pt out")

S = Scene(Style()); ms = []                                   # (on a group label: past the O or N, not past its H's)
for lab, t in (("OH", 0), ("NHMe", 0), ("NHMe", 90)):
    m = Mol(); x = m.atom(label=lab, xy=(0, 0)); m.attach(x, 210); S.orbital(x, "s", t, electrons=2); ms.append(m)
S.row(ms, gap=1.5); S.save("s_labels.png", dpi=600)
for m, e in zip(ms, [e for e in S.extras if e[0] == "orbital"]):
    A = S.P(e[1]); R = norm(np.asarray(next(p for p in S._orbital_prims(e) if p[0] == "orb")[1][0]) - A)
    p, q = (np.asarray(x, float) for x in m.bonds[0]._prims[0][1]); u = unit(S.P(m.atoms[1]) - A)
    print(f"{e[1]!r} at {e[3]}: sphere {R:.1f} pt; its bond shows {float((q - p) @ u):.1f} pt")
print("check:", S.check(quiet=True))

print("== check(): a three-bond centre spread unevenly (a C=O with a group square to it); one structure's vertex on another's bond")
S = Scene(Style()); k = Mol(); c = k.atom(xy=(0, 0)); k.bond(c, k.atom("O", (0, 1)), order=2)
k.bond(c, k.atom(xy=(1, 0))); k.bond(c, k.atom(xy=tuple(dirv(225)))); S.add(k); print("C=O at 90/135/135:", S.check(quiet=True))
S = Scene(Style()); a = Mol(); a.bond(a.atom(xy=(-0.5, 0)), a.atom(xy=(0.5, 0))); b = Mol(); b.bond(b.atom(xy=(0, 0)), b.atom(xy=(0, -1)))
S.add(a, b); print("a vertex on another structure's bond:", S.check(quiet=True))

print("== ligate(): a benzyl's ring turned off the PPh3 it would sit on (Heck); where it cannot turn, check() says so")
for smi in ("COC(=O)C(Cc1ccccc1)[Pd]", "C(Cc1ccccc1)(Cc1ccccc1)[Pd]"):
    m = from_smiles(smi); M = m.atoms[-1]; m = from_smiles(smi, align=(m.atoms.index(m.nbrs(M)[0]), len(m.atoms) - 1, 0))
    st = m.ligate(m.atoms[-1], "sqpl", N="PPh_3", S="PPh_3", E="I"); S = Scene(Style()); S.row([m])
    if smi.startswith("CO"): S.save("ligate_heck.png", dpi=300)
    print(smi, "| nearest carbon to a PPh3 (BU):", round(min(norm(a.xy - st[s].xy) for s in "NS" for a in m.atoms if a.label == "C"), 2),
          "| check:", S.check(quiet=True))

m = from_smiles("[Pd]C1CCCCCCCCCCC1", align=(1, 0, 180)); M = m.atoms[0]          # (a macrocycle beside a site is never
st = m.ligate(M, "sqpl", N="PPh_3", S="PPh_3", W="Cl"); S = Scene(Style()); S.row([m])   # turned: no rigid swing of the
print("cyclododecyl-Pd sites (deg):", {k: round(ang(v.xy - M.xy)) % 360 for k, v in st.items()}, "| check:", S.check(quiet=True))   # complex)

print("== a PNG is whole pixels, rounded up: no part-pixel row or column cut off its edge")
S = Scene(Style()); S.row([from_smiles("CC(=O)O")]); S.save("acid333.png", dpi=333); (x0, y0, x1, y1), _, _ = S.bbox()
print(Image.open("acid333.png").size, "px for", (round(float(x1 - x0 + 8) * 333 / 72, 2), round(float(y1 - y0 + 8) * 333 / 72, 2)))
os.remove("acid333.png")
