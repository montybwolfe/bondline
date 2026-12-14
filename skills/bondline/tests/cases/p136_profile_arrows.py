# Profile ΔG arrows in columns. What this pins: a ΔG arrow that the spacing could not make clean (growth gave up on
# it) stands in its own column past another arrow and its label, with its guides drawn out to it, as textbooks draw it;
# the arrows already placed clean keep their places. REFERENCE's SN1/SN2 example with a second pathway's ΔG‡ and a
# barrier on the cation drew the grey arrow through the 7.9 label (more height= did not help). A column whose long
# guides would pass a label closer than the profile's gap is not taken (the arrow stays where it was, and check() still
# names it), so a guide never skims a label's superscript.
from bondline import *

pts = [("R", 0), ("TS1", 92.5), ("C^{+} + Br^{−}", 60.1), ("TS2", 68.0), ("P", -15.3)]
p2 = [None, "skip", ("S_N2 TS", 105.0), "skip", None]


def show(pf):
    for g in pf["dgeo"]:
        print(f"  arrow {g['i']}-{g['j']} path {g['path']}: x {g['x']:.1f}, label x {g['box'][0]:.1f}..{g['box'][2]:.1f},"
              f" guides end on it {all(abs(b - g['x']) < 1e-6 for a, b, y in g['guides'])}, clean {g['clean']}")


for nm, kw in [("one", dict(deltas=[(0, 1)])), ("two", dict(deltas=[(0, 1), (2, 3)])),
               ("tall", dict(deltas=[(0, 1), (2, 3)], height=9))]:
    print(f"== SN1/SN2, ΔG‡ of SN2 on path2, {nm}")
    S = Scene(Style())
    pf = S.profile(pts, path2=p2, deltas2=[(0, 2)], **kw)
    S.save(f"p136_{nm}.png", dpi=200); show(pf); S.check()
    g2 = [g for g in pf["dgeo"] if g["path"]][0]
    print(f"  grey arrow past every other arrow's label: {all(g2['x'] > g['box'][2] for g in pf['dgeo'] if g is not g2)}")

print("== a column that would skim a label is refused (catalysed path: the arrow stays, check() names it)")
S = Scene(Style())
pf = S.profile(pts, deltas=[(0, 1), (1, 2)], path2=[None, ("TS_{cat}", 55), None, None, None], deltas2=[(0, 1)])
S.save("p136_refused.png", dpi=100); show(pf); S.check()
