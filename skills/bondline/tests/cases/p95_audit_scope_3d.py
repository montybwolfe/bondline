# 1.2.0 audit of scope tables, 3D models and the layout map. like= a drawing with a floating R (the general scheme's
# product) read the R's ring as bare, so cells came out mirrored; a 3-substituted entry against a 4-substituted drawing
# tied either way; a core-only table pinned the core's bare phenyl on the product's substituted ring. sdf() on a
# stereoisomer no 3D shape has tried every conformer (minutes on a cage); a salt's pieces were written on one spot;
# a dihedral held about C=C turned E into Z. The layout map left out marks, notes, brackets, cycles and profile axes.
# BrMg on a zigzag chain met its bond with the g's tail (a stub). A pasted Excel range (tabs), a semicolon CSV and
# a CSV's blank rows were refused.
import json, time
import numpy as np
from PIL import Image
from bondline import *

def run(name, f):
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, e)

def sides(rows):                                           # where each cell's varying group sits: R(ight) or L(eft)
    out = ""
    for it in [x for r in rows for x in r if hasattr(x, "mols")]:
        m = it.mols[0]; xs = [a.xy[0] for a in m.atoms]; cx = (min(xs) + max(xs)) / 2
        sub = [a for a in m.atoms if a.label != "C" or len(m.nbrs(a)) == 1]
        out += "R" if all(a.xy[0] > cx for a in sub) else "L" if all(a.xy[0] < cx for a in sub) else "?"
    return out

print("== scope() like= a drawing")
csv = 'no,Ar,yield\n1,4-MeOC6H4,92\n2,3-BrC6H4,85\n3,2-MeC6H4,78'
for side in (1, -1):
    ref = from_smiles("c1ccc(cc1)-c1ccccc1", align=(3, 6, 0)); ring = [a for a in ref.atoms if a.xy[0] * side > 0.1]
    ref.floating(*max(((x, y) for x in ring for y in ring if ref.find(x, y) and x.uid < y.uid),
                      key=lambda e: side * (e[0].xy[0] + e[1].xy[0]) + 0.01 * (e[0].xy[1] + e[1].xy[1])), "R")
    run(f"floating R on the {'right' if side > 0 else 'left'}", lambda: sides(Scene().scope(csv, core="[*:1]c1ccccc1", like=ref)))
run("a 4-MeO-biphenyl drawing: 3-Br, 2-Me on its ring too",
    lambda: sides(Scene().scope(csv, core="[*:1]c1ccccc1", like=from_smiles("c1ccc(cc1)-c1ccc(OC)cc1", align=(3, 6, 0)))))
def core_only():                                           # the core's phenyl where the core has it in every cell
    S = Scene(); rows = S.scope(csv, core="[*:1]c1ccccc1"); out = []
    for it in [x for r in rows for x in r if hasattr(x, "mols")]:
        m = it.mols[0]
        P = np.array([a.xy for a in m.atoms]); rings = [r for r in (m.ring_of(m.find(a, n), 6) for a in m.atoms for n in m.nbrs(a)) if r]
        ph = [r for r in rings if all(len(m.nbrs(a)) == 2 or any(len(m.nbrs(n)) == 3 and n not in r for n in m.nbrs(a)) for a in r)
              and sum(len(m.nbrs(a)) == 3 for a in r) == 1]
        c = np.mean([a.xy for a in ph[0]], 0) - P.mean(0) if ph else None
        out.append("up-right" if c is not None and c[0] > 0 and c[1] > 0 else "elsewhere")
    return out
run("core only: the phenyl", core_only)

from bondline._chem import _scope_entries
for tag, t in (("tabs (cells pasted from Excel)", "no\tAr\tyield\n1\t4-MeOC6H4\t92"),
               ("semicolons, decimal commas", "no;R;Yield (%);ee (%)\n1;3,5-(CF3)2C6H3;85,5;90,2"),
               ("blank rows", "no,Ar,yield,,\n1,4-MeOC6H4,92,,\n,,,,\n")):
    run(tag, lambda: [(e.get("no"), e.get("Ar", e.get("R")), scope_values(e)) for e in _scope_entries(t)])

print("== sdf()")
nb = from_smiles("O=C1C[C@H]2CC[C@H]1C2")                  # norbornan-2-one with a bridgehead no 3D shape allows
t = time.time(); r = nb.sdf("x.sdf"); dt = time.time() - t
run("impossible bridgehead: None, quickly", lambda: (r, dt < 2))
run("the real one", lambda: from_smiles("O=C1C[C@@H]2CC[C@H]1C2").sdf("norbornanone.sdf", conformers=3))
run("a salt (pieces)", lambda: from_smiles("C[NH3+].[Cl-]").sdf("x.sdf"))
run("Cp anions and Fe2+", lambda: from_smiles("[CH-]1C=CC=C1.[CH-]1C=CC=C1.[Fe+2]").sdf("x.sdf"))
run("a Grignard", lambda: from_smiles("CCCC[Mg]Br").sdf("x.sdf"))
eb = from_smiles("C/C=C/C")
run("a dihedral about C=C", lambda: eb.sdf("x.sdf", dihedral=((eb.atoms[1], eb.atoms[2]), "syn")))
bd = from_smiles("C=CC=C")
run("s-cis butadiene (a single bond)", lambda: bd.sdf("bd.sdf", dihedral=((bd.atoms[1], bd.atoms[2]), "syn"), conformers=3))

print("== layout map: every element has a box, every inked pixel lies in one")
def audit(S, tag):
    S.save(tag + ".png", dpi=300, layout=tag + ".json"); d = json.load(open(tag + ".json"))
    im = np.asarray(Image.open(tag + ".png").convert("L")) < 200; H, W = im.shape; cov = np.zeros_like(im); empty = 0
    for e in d["elements"]:
        l, r_, t_, b = int(e["left"][0] * W), int(np.ceil(e["left"][1] * W)), int(e["top"][0] * H), int(np.ceil(e["top"][1] * H))
        empty += not im[t_:b, l:r_].any(); cov[max(0, t_ - 2):b + 2, max(0, l - 2):r_ + 2] = True
    k = sorted({e["kind"] for e in d["elements"]} - {"atom", "bond"})
    return k, "empty boxes", empty, "uncovered px", int((im & ~cov).sum())
S = Scene(); m = from_smiles("CC(=O)C"); S.row([m]); S.dot(m.atoms[1], label="E"); S.pointer(m.atoms[2], "carbonyl O", side="right")
S.dipole((m.atoms[1], m.atoms[2])); S.wiggle((m.atoms[0], m.atoms[1])); S.brackets(m, charge="‡"); S.orbital(m.atoms[3], "p")
run("marks", lambda: audit(S, "marks"))
S = Scene(); cy = S.cycle([(S.text("Pd(0)"), 90), (S.text("ArPdX"), -30), (S.text("ArPdAr'"), 210)])
S.branch(cy, 0, "ArX", kind="in"); S.branch(cy, 1, "transmetalation", kind="step")
run("cycle", lambda: audit(S, "cycle"))
S = Scene(); S.profile([("A", 0), ("TS", 20), ("B", -5)])
run("profile", lambda: audit(S, "profile"))
d = json.load(open("marks.json"))
run("the pointer and the site dot", lambda: [(e["kind"], e.get("on"), e.get("text")) for e in d["elements"] if e["kind"] in ("pointer", "site dot")])

print("== a Grignard reagent's bond clear of the g")
for smi in ("CCCC[Mg]Br", "c1ccc(C)cc1[Mg]Br"):
    S = Scene(); g = from_smiles(smi); S.row([g]); a = [x for x in g.atoms if x.label.startswith("Mg")][0]
    run(smi, lambda: (round(ang(g.nbrs(a)[0].xy - a.xy) % 360), S.check(quiet=True)))
S.save("grignard.png", dpi=300)
