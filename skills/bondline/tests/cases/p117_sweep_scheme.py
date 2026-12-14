# Sweep of schemes, cycles, profiles and scope tables (1.2.0): a lone hydride of O, S or a halogen reads H first (H2O,
# H3O+, HCl), as ChemDraw sets it, unless its own molecule's atoms stand on its left (C.O); a row centres a lone atom on
# its label's capitals and text on its full-size glyphs, so H2O, H3O+, Br2 and 2 Br• sit level with the '+' signs and the
# arrow whatever their subscripts and charges; check() takes hypervalent iodine (a benziodoxolone, Dess-Martin
# periodinane) and reads a cycle station drawn as a structure for its oxidation state when the step is named.
from bondline import *

def caps(S, a):                                  # y (pt) of the middle of a lone atom's capitals
    return S.P(a)[1]

def text_mid(S, t):                              # y (pt) of the middle of a text's full-size letters (no sub/superscripts)
    g = S._item_geo(t); top = max(r[3] for r in g["runs"] if r[0].strip())
    e = [S.F.path(*r).get_extents() for r in g["runs"] if r[0].strip() and r[3] >= top - 1e-6 and r[0] not in "•"]
    return (min(x.y0 for x in e) + max(x.y1 for x in e)) / 2

print("== lone hydrides read H first; hydroxide and a molecule's own neighbour keep the typed side")
S = Scene(Style())
ms = [from_smiles(s) for s in ("O", "[OH3+]", "Cl", "S", "[OH-]", "N", "C.O")]
ar = S.arrow(kind="<=>")
S.row([ms[0], "+", ms[1], ar, ms[2], "+", ms[3], "+", ms[4], "+", ms[5], "+", ms[6]]); S.save("lone_hydrides.png", dpi=300); S.check()
print("reading directions:", [S._ldir(m.atoms[-1]) for m in ms])
print("capitals on the arrow line (pt):", [round(float(caps(S, m.atoms[0]) - ar.y), 2) for m in ms[:6]])

print("== text with subscripts and radicals in a row: full-size letters on the arrow line")
S = Scene(Style())
r = S.row(["Br2", S.arrow(above="hν"), "2 Br•"]); S.save("text_level.png", dpi=300); S.check()
print("letters - arrow line (pt):", [round(float(text_mid(S, t) - r[1].y), 2) for t in (r[0], r[2])])
S = Scene(Style())
r = S.row(["H+", S.arrow(), "Na+", "+", from_smiles("[Br-]")]); S.save("text_charges.png", dpi=300); S.check()
print("H+, Na+ letters and Br- capitals - arrow line (pt):", round(float(text_mid(S, r[0]) - r[1].y), 2),
      round(float(text_mid(S, r[2]) - r[1].y), 2), round(float(caps(S, r[4].mols[0].atoms[0]) - r[1].y), 2))

print("== hypervalent iodine passes check(); a two-bond neutral iodine does not")
S = Scene(Style())
iba = from_smiles("O=C1OI(O)c2ccccc12"); dmp = from_smiles("O=C1OI(OC(C)=O)(OC(C)=O)(OC(C)=O)c2ccccc12")
S.row([iba, S.arrow(above="Ac2O, AcOH"), dmp]); S.save("iodanes.png", dpi=300); S.check()
S = Scene(Style()); bad = Mol()
i = bad.atom("I", (0, 0)); bad.attach(i, 30); bad.attach(i, 150); S.row([bad]); S.check()

print("== a cycle's step names against structure stations' oxidation states")
def pd(E, W):
    m = Mol(); P = m.atom("Pd", (0, 0)); m.ligate(P, "sqpl", N="PPh3", S="PPh3", E=E, W=W); return m
for names in (("oxidative addition", "reductive elimination"), ("reductive elimination", "oxidative addition")):
    S = Scene(Style())
    p0 = Mol(); P = p0.atom("Pd^0", (0, 0)); p0.ligate(P, "lin", E="PPh3", W="PPh3")
    c = S.cycle([(p0, 90), (pd("Br", "Ph"), -30), (pd("Ar", "Ph"), 210)])
    S.branch(c, 0, names[0], kind="step"); S.branch(c, 2, names[1], kind="step")
    S.branch(c, 1, "transmetallation", kind="step"); print(names[0], "first:"); S.check()
S.save("cycle_steps.png", dpi=150)
