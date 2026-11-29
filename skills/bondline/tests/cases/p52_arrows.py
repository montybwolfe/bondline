# Curly arrows and mechanism checking: an arrow with no placement falls back to a straight arrow that check() flags (it
# used to crash the row); an arrow from an atom (a radical's fishhook, a carbanion's arrow) starts at its mark, which
# faces the target with none of the atom's bonds in between (it sat across the vertex); bend= picks a clean placement
# within 30 deg of it when one exists, and check() notes it only when none does (it was dropped silently); validate() reports steps it could not compare (no shared atoms, none of the
# arrows' atoms in the next step, or a by-product made afresh) instead of passing them, books a Mid(a, b) source as the
# bond's electrons, and reports each of a set of mechanisms drawn wrong on purpose; curly() and dipole() refuse unknown
# options and arrows onto themselves; the dead arrow helpers stay gone.
import contextlib, io
import numpy as np
from bondline import *

def run(name, f):
    """One line per check; an exception prints as its own line, so one regression cannot hide the others."""
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, e)

print("== E2 on a Newman projection: from the side of the anti C-H bond into its C-C bond, seen end on (the circle's")
print("   centre), Mid(f, bk) and (f, bk) alike (the bond form looped beside the C-H bond, curling as into a corner)")
def newman_end_on(mid):
    S = Scene(Style())
    nw = Mol(); f, bk, fs, bs = nw.newman(["Br", "Me", "H"], ["Me", "H", "H"], front_rot=90, back_rot=30)
    nw.bond(f, bk); hb = bs[2]                             # the C-C bond seen end-on: no direction to aim along
    c = S.curly((bk, hb), Mid(f, bk) if mid else (f, bk)); S.row([nw])
    if mid: S.save("newman_e2_mid.png", dpi=600)
    iss = S.check(quiet=True); inside = norm(c._P - S.P(f)) < bk._newman_r * S.st.bond
    return f"turns {c._sweep:.0f} deg, head inside the circle {inside}, check {iss or 'OK'}"
run("into Mid(front, back)", lambda: newman_end_on(True))
run("into (front, back)", lambda: newman_end_on(False))

print("== an arrow with no placement: a straight arrow, flagged by check()")
def crowded():
    S = Scene(Style())                                     # six bonds round the target: no tip direction clear of them
    m = Mol(); c0 = m.atom("C", (0, 0))
    for k in range(6): m.bond(c0, m.atom("C", tuple(dirv(60 * k))))
    nu = Mol(); o = nu.atom("O", (3, 0.5), show=True); o.charge = -1
    S.curly(o.lp(), c0); S.row([m, nu]); S.save("nowhere_crowded.png")
    iss = S.check(quiet=True)
    return "drawn, flagged " + str(any("nearly straight" in i for i in iss)) + ", aim reported wrong " + str(any("points" in i for i in iss))
run("onto an atom with bonds all round", crowded)

print("== an arrow from an atom starts at its mark, which faces the arrow's target with none of the atom's bonds in")
print("   between (it sat across the vertex, and the arrow started over it); a lone Br* keeps its dot beside it")
def marked(name, smi, at, angle=None, fish=True):
    """A radical's fishhook (fish=True) or a carbanion's arrow from the atom itself, into Br2 (attack(), or docked at
    angle): how far its mark sits from the way to its target, and whether a bond of its atom lies in between."""
    S = Scene(Style()); q = from_smiles(smi); b = Mol(); b1 = b.atom("Br", (0, 0), name="B1")
    b.bond(b1, b.atom("Br", tuple(dirv(angle or 0)), name="B2"))   # docked at angle: B2 beyond B1, B1 the near Br
    if angle is None: q.attack(b1, q[at])
    else: q.merge(b); q.dock(q["B1"], q[at], angle, 2.2)
    a, b1, b2 = q[at], q["B1"], q["B2"]
    if fish: S.fish(a, Mid(a, b1)); S.fish((b1, b2), Mid(a, b1)); S.fish((b1, b2), b2)
    else: S.curly(a, b1); S.curly((b1, b2), b2)
    S.row([q]); S.save(f"from_atom_{name}.png")
    mk = a._rad or a._chg; t = ang(b1.xy - a.xy)
    between = any(abs(adiff(mk[2], o)) + abs(adiff(o, t)) <= abs(adiff(mk[2], t)) + 1e-6 for o in (ang(n.xy - a.xy) for n in q.nbrs(a)))
    return f"mark {abs(adiff(mk[2], t)):.0f} deg off its target, a bond in between {between}, check {S.check(quiet=True) or 'OK'}"
run("tBu* + Br2 (attack)", lambda: marked("tBu_attack", "C[C](C)C", 1))
run("tBu* + Br2 docked 30 deg from a C-C bond", lambda: marked("tBu_dock", "C[C](C)C", 1, angle=0))
run("tBu- + Br2 docked 30 deg from a C-C bond", lambda: marked("tBu_anion", "C[C-](C)C", 1, angle=120, fish=False))
run("iPr- + Br2 docked where the nearest free place is across a C-C bond", lambda: marked("iPr_anion", "C[CH-]C", 1, angle=210, fish=False))
run("Br* + Br2 (attack)", lambda: marked("Br", "[Br]", 0))

print("== bend= wins whenever a clean placement turns within 30 deg of it (it was outweighed by the other costs); check()")
print("   notes it only when none does (HO- below a ketone C: no clean arc turns 60-120 deg, so bend=90 is noted; bend=120")
print("   finds a 137 deg arc from the pair moved to the O's side), judging the arrow as drawn (a cyclic array's are placed together)")
def bent(bend, hook=False):
    S = Scene(Style()); m = from_smiles("CC(=O)C", align=(1, 2, 90))
    if hook: c = S.curly((m[1], m[2]), m[2], bend=bend)
    else: ho = hydroxide(); ho.key.name = "O"; m.attack(ho, m[1]); c = S.curly(m["O"].lp(), m[1], bend=bend)
    S.row([m]); out = io.StringIO()
    if bend == 60: S.save("bend_60.png")
    with contextlib.redirect_stdout(out): iss = S.check()
    return f"turns {c._sweep:.0f} deg, noted {'bend=' in out.getvalue()}, check {iss or 'OK'}"
run("HO- onto C=O, bend=60", lambda: bent(60))
run("HO- onto C=O, bend=90", lambda: bent(90))
run("HO- onto C=O, bend=120", lambda: bent(120))
run("HO- onto C=O, no bend=", lambda: bent(None))
run("C=O onto its O, bend=90", lambda: bent(90, hook=True))

print("== validate() and continuity(): steps they could not compare are reported (they used to pass as OK)")
def sn2(nu=True, lg=True):
    """MeBr + HO- -> MeOH + Br-, the next step built with copy(); nu/lg: draw the attack and the leaving-group arrows."""
    S = Scene(Style()); s1 = from_smiles("CBr"); s1[0].name, s1[1].name = "C", "Br"
    ho = hydroxide(); ho.key.name = "O"; s1.attack(ho, s1["C"])
    if nu: S.curly(s1["O"].lp(), s1["C"])
    if lg: S.curly((s1["C"], s1["Br"]), s1["Br"])
    s2 = s1.copy(); s2.join(s2["C"], s2["O"]); s2["O"].charge = 0; br = s2.release(s2["Br"], s2["C"]); br["Br"].charge = -1
    return S, s1, s2, br
S, s1, s2, br = sn2()
print("built with copy():"); S.validate(s1, [s2, br])
print("against an unrelated molecule:"); S.validate(s1, from_smiles("CCCC"))
print("against the products made afresh:"); S.validate(s1, [from_smiles("CO"), halide("Br")])
cl = halide("Cl")                                          # a spectator ion carried over, the products made afresh
print("against a copied spectator and the products made afresh:"); S.validate([s1, cl], [cl.copy(), from_smiles("CO"), halide("Br")])
print("continuity to a structure made afresh:"); Scene.continuity(s1, from_smiles("CO"))
def acetate(water):
    """AcOH + HO- -> AcO- + H2O, the acetate built with copy(); water: the by-product split off the copy, made afresh
    (its atoms then go unchecked, so a wrong H3O+ passed) or left out (balance() weighs that)."""
    S = Scene(Style()); m = from_smiles("CC(=O)O", align=(1, 3, 0)); m.unfold(m[3])[0].name = "H"
    ho = hydroxide(); ho.key.name = "B"; m.deprotonate(ho, m["H"]); S.curly(m["B"].lp(), m["H"]); S.curly((m["H"], m[3]), m[3])
    n = m.copy(); n.unbond(n["H"], n[3]); n[3].charge = -1
    if water == "split": n.join(n["B"], n["H"]); n["B"].charge = 0; S.validate(m, [n, n.split(n["B"])]); return
    n.remove_frag(n["B"]); n.remove_frag(n["H"]); S.validate(m, [n] + ([from_smiles(water)] if water else []))
for w, say in (("split", "split off the copy"), ("O", "made afresh as H2O"), ("[OH3+]", "made afresh as H3O+"), (None, "left out")):
    print(f"AcOH + HO-, the water {say}:"); acetate(w)

print("== validate(): a Mid(a, b) source is the bond's electrons, as curly() says (propene + HCl)")
S = Scene(Style()); m = from_smiles("C=CC"); hc = acid("Cl"); hc.key.name = "H"; hc.a.name = "Cl"; m.protonate(hc, m[0])
S.curly(Mid(m[0], m[1]), m["H"]); S.curly((m["H"], m["Cl"]), m["Cl"])
n = m.copy(); n.unbond(n["H"], n["Cl"]); n.join(n[0], n["H"]); n.find(n[0], n[1]).order = 1; n[1].charge = 1; n["Cl"].charge = -1
S.validate(m, n)

print("== validate() on mechanisms drawn wrong on purpose: each is reported")
S, s1, s2, br = sn2(lg=False); print("SN2 without the leaving group's arrow:"); S.validate(s1, [s2, br])
S, s1, s2, br = sn2(nu=False); print("SN2 without the nucleophile's arrow:"); S.validate(s1, [s2, br])
def homolysis(arrows, radicals=True):
    S = Scene(Style()); b = Mol(); x = b.atom("Br", (0, 0), name="x"); y = b.atom("Br", (1, 0), name="y"); b.bond(x, y)
    for t in arrows: S.fish((x, y), b[t])
    n = b.copy(); n.unbond(n["x"], n["y"]); n["x"].radical = n["y"].radical = radicals; ny = n.split(n["y"])
    return S, b, [n, ny]
S, b, aft = homolysis(["x", "y"]); print("Br-Br homolysis, two fishhooks:"); S.validate(b, aft)
S, b, aft = homolysis(["y"]); print("Br-Br homolysis with one fishhook of the pair:"); S.validate(b, aft)
S, b, aft = homolysis(["x", "y"], radicals=False); print("Br-Br homolysis, the radicals left off the next step:"); S.validate(b, aft)
def e1(base_arrow):
    """tBu cation -> isobutene: the C-H electrons make the C=C when a base takes the H; without the base's arrow the
    same arrow is a 1,2-hydride shift."""
    S = Scene(Style()); m = from_smiles("C[C+](C)C"); m[0].name, m[1].name = "Ca", "Cb"; m.attach(m["Ca"], None, "H", name="H")
    w = water(); w.key.name = "Ow"; m.deprotonate(w, m["H"])
    if base_arrow: S.curly(m["Ow"].lp(), m["H"])
    S.curly((m["Ca"], m["H"]), m["Cb"])
    n = m.copy(); n.unbond(n["Ca"], n["H"]); n.join(n["Ow"], n["H"]); n["Ow"].charge = 1; n["Cb"].charge = 0
    n.find(n["Ca"], n["Cb"]).order = 2; ow = n.split(n["Ow"])
    return S, m, [n, ow]
S, m, aft = e1(True); print("E1 with the base's arrow:"); S.validate(m, aft)
S, m, aft = e1(False); print("E1 drawn without the base's arrow (read as a 1,2-shift):"); S.validate(m, aft)
S = Scene(Style()); r = from_smiles("[CH3]"); r[0].name = "C"; c2 = Mol(); a1 = c2.atom("Cl", (0, 0), name="a")
c2.bond(a1, c2.atom("Cl", (1, 0), name="b")); r.attack(a1, r["C"])
S.curly(r["C"], Mid(r["C"], r["a"])); S.fish((r["a"], r["b"]), Mid(r["C"], r["a"])); S.fish((r["a"], r["b"]), r["b"])
n = r.copy(); n.unbond(n["a"], n["b"]); n.join(n["C"], n["a"]); n["C"].radical = False; n["b"].radical = True; cb = n.split(n["b"])
print("a full arrow from a radical (methyl + Cl2):"); S.validate(r, [n, cb])
S = Scene(Style()); m = from_smiles("CO"); S.fish(m[1].lp(), m[0]); print("a fishhook from a lone pair:"); S.validate(m, m.copy())
S = Scene(Style()); m = from_smiles("CCO"); S.curly((m[0], m[2]), m[2]); print("an arrow from two atoms with no bond:"); S.validate(m, m.copy())

print("== curly() and dipole(): unknown options and arrows onto themselves are refused (they were drawn as something else)")
def tried(f):
    S = Scene(Style()); m = from_smiles("CC(=O)Cl"); nu = from_smiles("C[O-]")
    try: f(S, m, nu); return "accepted"
    except ValueError as e: return "ValueError: " + str(e)
for name, f in (("kind='half'", lambda S, m, nu: S.curly(nu[1].lp(), m[1], kind="half")),
                ("side='up'", lambda S, m, nu: S.curly((m[1], m[2]), m[2], side="up")),
                ("dst=None", lambda S, m, nu: S.curly(nu[1].lp(), None)),
                ("src a Bond object", lambda S, m, nu: S.curly(m.find(m[1], m[2]), m[2])),
                ("a lone pair onto its own atom", lambda S, m, nu: S.curly(nu[1].lp(), nu[1])),
                ("a bond onto itself", lambda S, m, nu: S.curly((m[1], m[2]), (m[2], m[1]))),
                ("a bond onto its own middle", lambda S, m, nu: S.curly((m[1], m[2]), Mid(m[1], m[2]))),
                ("dipole side='up'", lambda S, m, nu: S.dipole((m[1], m[3]), side="up")),
                ("fish(), side='left', a lone pair into its own bond, Mid source, points as ends",
                 lambda S, m, nu: (S.fish(nu[1].lp(), m[1]), S.curly((m[1], m[2]), m[2], side="left"), S.curly(nu[1].lp(), (nu[1], nu[0])),
                                   S.curly(Mid(m[1], m[2]), m[2]), S.curly(m[2].lp(), (3.0, 2.0)), S.curly((1.0, 1.0), np.array([2.0, 1.0])),
                                   S.dipole((m[1], m[3]), side="right")))):
    print(name + ":", tried(f))
def free_tail():
    S = Scene(Style()); m = from_smiles("CBr"); S.curly((0.5, 1.0), m[0]); S.row([m]); return f"check {S.check(quiet=True) or 'OK'}"
run("a point (x, y) as src, then check()", free_tail)

print("== dead arrow helpers stay gone")
S = Scene(Style()); m = from_smiles("CC(=O)Cl"); c = S.curly((m[1], m[2]), m[2]); S.row([m]); S.check(quiet=True)
left = [n for n in ("_arc_par", "_biarc_par", "_par_shift", "_cap_geo", "_icy") if hasattr(Scene, n)]
left += ["curly._V"] * hasattr(c, "_V") + ["Scene._notes"] * hasattr(S, "_notes")
print("left over:", left or "none")
