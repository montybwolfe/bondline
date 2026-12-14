# Reaction energy profiles (S.profile, 1.2.0): the textbook curve through short level bars and the computational
# diagram of bold levels joined by dashed lines; transition states labelled above their level (a drawn one in brackets
# with ‡), minima below; ΔG‡ and ΔG° as double-headed arrows whose heads touch dashed guides from the two levels, with the
# value in kJ mol⁻¹, pointing in from outside where the levels are too close for heads between them. The spacing grows
# until no label meets a line or another label and every arrow has a clean place. Lines meet cleanly: the curve is one
# stroke, guides start once the curve or link has left the level and break round a line they cross, dashes end whole.
# A second pathway (path2) is drawn in grey; where its levels stack on the main path's, its labels take the outer side
# and the main path's the inner (TS1 below its level, kinetic above: the ? marks below); scale= numbers the energy axis.
import numpy as np
from bondline import *

def run(name, f):
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, e)

def facts(S, pf):
    """What the layout promises, measured: TS labels above their level, minima below, arrow tips on the levels."""
    B = S.st.bond; out = []
    for (lab, G, kind), L, x, y in zip(pf["pts"], pf["labs"], pf["xs"], pf["ys"]):
        if L is None: continue
        b = S._pf_box(L); up = b[1] > y + 0.3 * B; down = b[3] < y - 0.3 * B
        out.append(kind + ("^" if up and kind == "ts" else "v" if down and kind == "min" else "?"))
    Y = lambda k, p: pf["ys2"][k] if p else pf["ys"][k]
    tips = all(abs(g["lo"] - min(Y(*g["lv"][0]), Y(*g["lv"][1]))) < 1e-6 and
               abs(g["hi"] - max(Y(*g["lv"][0]), Y(*g["lv"][1]))) < 1e-6 and
               all(abs(g1 - g["x"]) < 1e-6 for _, g1, _ in g["guides"]) for g in pf["dgeo"])
    inside = sum(g["a0"] == g["lo"] for g in pf["dgeo"])
    return f"{' '.join(out)}; arrows {len(pf['dgeo'])} ({inside} with heads inside), tips on the levels {tips}"

def sn1():
    tbubr = from_smiles("CC(C)(C)Br")
    t1 = from_smiles("CC(C)(C)Br"); br = t1[4]; t1.bond(t1[1], br, style="dash"); t1[1].partial = "+"; br.partial = "-"
    cat = from_smiles("C[C+](C)C")
    t2 = from_smiles("CC(C)(C)OCC"); o = t2[4]; t2.bond(t2[1], o, style="dash"); t2[1].partial = "+"; o.partial = "+"; t2.attach(o, label="H")
    return [(tbubr, 0), (t1, 95), (cat, 60), (t2, 70), (from_smiles("CC(C)(C)OCC"), -15)]

print("== SN1 of tert-butyl bromide in ethanol, drawn structures (curve and levels)")
for style in ("curve", "levels"):
    def f(style=style):
        S = Scene(Style()); pf = S.profile(sn1(), style=style, deltas=[(0, 1), (2, 3), (0, 4)])
        S.save(f"sn1_{style}.png", dpi=200); return f"{facts(S, pf)}; check {S.check(quiet=True)}"
    run(style, f)

print("== one step, text labels, the lecture-handout layout")
def one():
    S = Scene(Style()); pf = S.profile([("A", 0), ("TS", 90), ("B", -35)], deltas=[(0, 1), (0, 2)])
    S.save("one_step.png", dpi=200); return f"{facts(S, pf)}; labels {[S._pf_box(d['text']) is not None and d['text'].s for d in pf['deltas']]}; check {S.check(quiet=True)}"
run("A -> B", one)

print("== a computed profile: decimals kept, kcal, a TS at the end, a delta written by hand")
def dft():
    S = Scene(Style())
    pf = S.profile([("<b>1</b>", 0.0), ("TS1", 21.4), ("<b>2</b>", -3.25), ("TS2", 14.0, "ts"), ("<b>3</b>", 8.6), ("TS3", 12, "ts")],
                   style="levels", unit="kcal mol^{−1}", deltas=[(0, 1), (2, 3), (4, 5, "Δ<i>G</i>^‡_{rds}")])
    S.save("dft_levels.png", dpi=200)
    return f"{facts(S, pf)}; values {[v.s for v in pf['vals']]}; deltas {[d['text'].s for d in pf['deltas']]}; check {S.check(quiet=True)}"
run("levels", dft)

print("== close levels: the ΔG‡ arrow's heads point in from outside")
def close():
    S = Scene(Style()); pf = S.profile([("A", 0), ("TS", 80), ("I", 76), ("TS", 82), ("B", -10)], deltas=[(2, 3)], height=4)
    S.save("close.png", dpi=200); return f"{facts(S, pf)}; check {S.check(quiet=True)}"
run("I -> TS2 (6 kJ/mol over 92)", close)

print("== two pathways on one diagram (the second in grey), and a numbered energy axis")
def cat():
    S = Scene(Style()); pf = S.profile([("A", 0), ("TS", 100), ("B", -30)], path2=[None, ("TS_{cat}", 55), None],
                                       deltas=[(0, 1)], deltas2=[(0, 1)])
    S.save("catalysed.png", dpi=200); return f"{facts(S, pf)}; check {S.check(quiet=True)}"
run("catalysed vs uncatalysed", cat)
def kt():
    S = Scene(Style()); pf = S.profile([("SM", 0), ("TS1", 60), ("kinetic", -20)], path2=[None, ("TS2", 80), ("thermodynamic", -45)],
                                       deltas=[(0, 1)], deltas2=[(0, 1)], scale=True)
    S.save("kinetic_thermodynamic.png", dpi=200)
    return f"{facts(S, pf)}; ticks {[t.s for _, t in pf['ticks']]}; ylabel {pf['ylabel'].s!r}; deltas {[d['text'].s for d in pf['deltas']]}; check {S.check(quiet=True)}"
run("kinetic vs thermodynamic, scale=True", kt)
def lv2():
    S = Scene(Style())
    pf = S.profile([("<b>1</b>", 0.0), ("TS1", 21.4), ("<b>2</b>", -3.25), ("TS2", 14.0), ("<b>3</b>", -8.6)], style="levels",
                   unit="kcal mol^{−1}", path2=[None, ("TS1'", 15.1), ("<b>2'</b>", -6.0), ("TS2'", 9.5), None], scale=5,
                   deltas=[(0, 1)], deltas2=[(0, 1)])
    S.save("levels_two_paths.png", dpi=200); return f"{facts(S, pf)}; ticks {[t.s for _, t in pf['ticks']]}; check {S.check(quiet=True)}"
run("levels, scale=5", lv2)

print("== check() and errors")
def flat():
    S = Scene(Style()); S.profile([("A", 0), ("TS", 50), ("B", 0)], deltas=[(0, 2)]); S.save("flat.png", dpi=60)
    return S.check(quiet=True)
run("a delta between equal levels", flat)
for nm, kw in (("one point", dict(points=[("A", 0)])), ("one energy", dict(points=[("A", 1), ("B", 1)])),
               ("style", dict(points=[("A", 0), ("B", 1)], style="bars")), ("kind", dict(points=[("A", 0), ("B", 1, "max")])),
               ("delta", dict(points=[("A", 0), ("B", 1)], deltas=[(0, 0)])), ("energy", dict(points=[("A", "0"), ("B", 1)])),
               ("path2 length", dict(points=[("A", 0), ("B", 1)], path2=[None])), ("path2 empty", dict(points=[("A", 0), ("B", 1)], path2=[None, None])),
               ("scale", dict(points=[("A", 0), ("B", 1)], scale=-5))):
    run(nm, lambda kw=kw: Scene(Style()).profile(**kw))
