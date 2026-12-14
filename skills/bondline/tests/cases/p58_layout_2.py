# Scene guards and layout leftovers: importing bondline leaves the caller's matplotlib backend and rcParams alone
# (determinism-6); a curly arrow to a molecule that is not in the Scene is a plain error at build (determinism-5); a Mol
# already laid out in one Scene is refused by another, which takes a copy (determinism-3); a crowded cycle grows until
# its inside branches (lead-25) and step names (lead-26, not one put with at=) have a clean place, starting again from
# its fit at the next build, a step name no longer standing level with the branch labels beside it, and check() names
# text touching an arrowhead or inside one; a via= arrow's text keeps clear of the frames round the rows it joins
# (lead-27).
import os, sys, subprocess
import numpy as np
import matplotlib
import bondline
from bondline import *

# determinism-6: no backend switch and no global rcParams change, at import or after a save
eng = os.path.dirname(os.path.dirname(os.path.abspath(bondline.__file__)))
out = subprocess.run([sys.executable, "-c", "import matplotlib; matplotlib.use('svg'); import bondline; "
                      "print(matplotlib.get_backend(), matplotlib.rcParams['lines.scale_dashes'])"],
                     capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=eng, MPLBACKEND="")).stdout.split()
S = Scene(Style()); m = from_smiles("CC(=O)OC"); m.bonds[0].style = "dash"; S.row([m]); S.save("dashed.png", dpi=200)
print("determinism-6: backend after import:", out[0], "| lines.scale_dashes after import and after a save:", out[1],
      matplotlib.rcParams["lines.scale_dashes"])

# determinism-5: an arrow from a hydroxide that was never laid out
S = Scene(Style()); m = from_smiles("CC=O"); n = from_smiles("[OH-]"); S.row([m]); S.curly(n.atoms[0].lp(), m.atoms[1])
try: S.save("foreign.png", dpi=100); print("determinism-5: saved")
except ValueError as e: print("determinism-5:", e)

# determinism-3: the second Scene is told to take a copy, and the first draws what it drew
a, b = from_smiles("CC(=O)Oc1ccccc1C(=O)O"), from_smiles("OCC")
S1 = Scene(Style()); S1.row([a, S1.arrow(above="H2O"), b]); w1 = S1.save("first.png", dpi=150)
S2 = Scene(Style())
try: S2.row([b, S2.plus(), a]); print("determinism-3: accepted")
except ValueError as e: print("determinism-3:", e)
S2 = Scene(Style()); S2.row([b.copy(), S2.plus(), a.copy()]); S2.save("second.png", dpi=150)
print("determinism-3: the first scene after the second:", S1.save("first.png", dpi=150) == w1, S1.check(quiet=True))

# lead-25: three reagent and by-product branches inside a four-station cycle
def text_box(S, s): return next(t["box"] for t in S._build()[1] if "".join(r[0] for r in t["runs"]) == s)
def suzuki():
    S = Scene(Style())
    cy = S.cycle([("L_{n}Pd^{0}", 90), ("L_{n}Pd^{II}(Ar)X", 0), ("L_{n}Pd^{II}(Ar)(OR)", 270), ("L_{n}Pd^{II}(Ar)R", 180)], radius=3)
    S.branch(cy, 0, "ArX", kind="in", side="in"); S.branch(cy, 1, "NaOR", kind="in", side="in"); S.branch(cy, 2, "R–B(OH)2", kind="in", side="in")
    return S, cy
S, cy = suzuki(); S.save("cycle_inside_branches.png", dpi=150)
print(f"lead-25: radius {cy['rfit']:.2f} BU fitted, {cy['r']:.2f} drawn | check:", S.check(quiet=True))
#    the next build starts again from the fit: with smaller text the grown cycle shrinks to what a fresh Scene draws
S.st.tsize = 7; S.check(quiet=True); F, fy = suzuki(); F.st.tsize = 7; F.check(quiet=True)
print(f"lead-25: rebuilt with 7 pt text: radius {cy['r']:.2f} BU, a fresh Scene {fy['r']:.2f}")

# lead-26: 'transmetalation' between 'MX' and 'R–M' moves inside the cycle; names forced inside a small cycle fit
S = Scene(Style())
cy = S.cycle([("L_{n}Pd^{0}", 90), ("L_{n}Pd^{II}(Ar)X", -30), ("L_{n}Pd^{II}(Ar)R", 210)], radius=3)
S.branch(cy, 0, "ArX", kind="in"); S.branch(cy, 1, "R–M", kind="in"); S.branch(cy, 1, "MX", kind="out"); S.branch(cy, 2, "Ar–R", kind="out")
for k, t in enumerate(("oxidative addition", "transmetalation", "reductive elimination")): S.branch(cy, k, t, kind="step")
S.save("cycle_step_names.png", dpi=150); tb = text_box(S, "transmetalation"); C = cy["c"] * S.st.bond
inside = all(np.hypot(x - C[0], y - C[1]) < cy["r"] * S.st.bond for x in tb[0::2] for y in tb[1::2])
print(f"lead-26: radius {cy['rfit']:.2f} -> {cy['r']:.2f} BU | 'transmetalation' inside the cycle:", inside, "| check:", S.check(quiet=True))
# a branch added after a grown build: the cycle is fitted again and draws as it does in a fresh Scene
S.branch(cy, 2, "Ar'X", kind="in", side="in"); S.save("cycle_regrown.png", dpi=150); r_again = cy["r"]
S = Scene(Style())
cy = S.cycle([("L_{n}Pd^{0}", 90), ("L_{n}Pd^{II}(Ar)X", -30), ("L_{n}Pd^{II}(Ar)R", 210)], radius=3)
S.branch(cy, 0, "ArX", kind="in"); S.branch(cy, 1, "R–M", kind="in"); S.branch(cy, 1, "MX", kind="out"); S.branch(cy, 2, "Ar–R", kind="out")
for k, t in enumerate(("oxidative addition", "transmetalation", "reductive elimination")): S.branch(cy, k, t, kind="step")
S.branch(cy, 2, "Ar'X", kind="in", side="in"); S.save("cycle_fresh.png", dpi=150)
print(f"lead-26: a branch added after a grown build: radius {r_again:.2f} BU, as in a fresh Scene ({cy['r']:.2f}):",
      open("cycle_regrown.png", "rb").read() == open("cycle_fresh.png", "rb").read())
S = Scene(Style())
cy = S.cycle([("L_{n}Pd^{0}", 90), ("L_{n}Pd^{II}(Ar)X", -30), ("L_{n}Pd^{II}(Ar)R", 210)], radius=3)
S.branch(cy, 0, "ArX", kind="in"); S.branch(cy, 1, "R–M", kind="in"); S.branch(cy, 1, "MX", kind="out"); S.branch(cy, 2, "Ar–R", kind="out")
for k, t in enumerate(("oxidative addition", "transmetalation", "reductive elimination")): S.branch(cy, k, t, kind="step", side="in")
S.save("cycle_names_inside.png", dpi=150)
print(f"lead-26: names forced inside: radius {cy['rfit']:.2f} -> {cy['r']:.2f} BU | check:", S.check(quiet=True))
tip = next(A["tip"] for A in S._arrow_log if "tip" in A) / S.st.bond
S.text("SET", at=(tip[0] + 0.3, tip[1])); print("lead-26: text on an arc's head:", [x for x in S.check(quiet=True) if "touches" in x])
# 'OA' put with at= beside the ArX branch: the cycle stays at 4 BU (it grew to 7), and check() runs its test for text
# inside an arrowhead (a merge had left that test calling a name no longer imported)
S = Scene(Style())
cy = S.cycle([("L_{n}Pd^{0}", 90), ("L_{n}Pd^{II}(Ar)X", -30), ("L_{n}Pd^{II}(Ar)R", 210)], radius=4)
S.branch(cy, 1, "R–M", kind="in", side="out", at=0.2); S.branch(cy, 1, "MX", kind="out", side="out", at=0.35)
S.branch(cy, 0, "ArX", kind="out", side="out", at=0.2); S.branch(cy, 1, "transmetalation", kind="step", side="out")
S.branch(cy, 0, "OA", kind="step", side="out", at=0.2); S.save("cycle_name_at.png", dpi=150)
print(f"lead-26: 'OA' put with at=0.2: radius {cy['rfit']:.2f} -> {cy['r']:.2f} BU | check:", S.check(quiet=True))
# a step name keeps clear of a branch's arrowhead, not only of its line ('oxidative addition' stood 0.7 pt from HX's head)
S = Scene(Style()); cy = S.cycle([("A", 90), ("B", -30), ("C", 210)], radius=2)
for k, lab in enumerate(("HX", "NaOR", "R–B(OH)2")): S.branch(cy, k, lab, kind="out", side="out", at=0.3)
for k, t in enumerate(("oxidative addition", "ligand exchange", "transmetalation")): S.branch(cy, k, t, kind="step")
S.save("cycle_name_head.png", dpi=150); tb = text_box(S, "oxidative addition")
heads = [np.asarray(p[1], float) for p in S._build()[0] if p[0] == "poly"]
gap = min(max(tb[0] - H[:, 0].max(), H[:, 0].min() - tb[2], tb[1] - H[:, 1].max(), H[:, 1].min() - tb[3]) for H in heads)
print(f"lead-26: 'oxidative addition' clear of the arrowheads' boxes by {gap:.1f} pt | check:", S.check(quiet=True))

# lead-27: the via arrow's '−H2O' between the frames, not across frame B's top line
S = Scene(Style())
a, b, c, d = from_smiles("CC=O"), from_smiles("CC(O)CC=O"), from_smiles("CC=CC=O"), from_smiles("CCCC=O")
r1 = [a, S.arrow(above="NaOH"), b]; S.frame(r1, label="A"); r1 = S.row(r1)
r2 = [d, S.arrow(kind="<-", above="H2, Pd"), c]; S.frame(r2, label="B")
S.row(r2, under=r1, via=S.arrow(vertical=True, above="−H2O")); S.save("via_frames.png", dpi=150)
fr = [np.array(p[1]) for p in S._build()[0] if p[0] == "line" and len(p[1]) == 6]
print("lead-27: white (pt) from '−H2O' down to frame B's top line:", round(float(text_box(S, "−H2O")[1] - min(f[:, 1].max() for f in fr)), 1),
      "| check:", S.check(quiet=True))
