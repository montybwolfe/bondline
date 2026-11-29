# Curly arrows and mechanism helpers, second pass: check()'s bend= note judges the arrow as drawn (a cyclic array's
# arrows placed together could leave one far from its bend= unremarked); pointer(side=), wiggle(at=) and curly(bend=)
# refuse bad values at call time (they failed at save(), or drew past the bond, or asked for a turn never met);
# validate() does not take a spectator made afresh in both steps for a by-product (one for one: a second copy is),
# says an arrow with a free end was not checked (a mechanism drawn only with such arrows read as OK), and hints copy()
# for steps with the same atoms; an E2 arrow into a Newman projection's C-C bond is a short arc into the centre in every
# orientation (with the anti C-H bond across the page it looped over a front bond); attack() keeps a wide nucleophile
# label off another label's text line, measuring each label by its letters (a narrow Cl beside an OH is left there);
# join() on two atoms of one molecule says it closes a ring and how to build that step product first (it said the
# atoms were already connected, and pointed to bond()).
# a lone pair whose arrow goes into its own bond, with both sides of that bond equally near (the aminal N of the
# Vilsmeier-Haack step), takes the side where the bond's far atom leaves the arrow room to come in, and with the same
# room on both, the upper side, in every orientation (rounding noise in the angle to the bond picked a side, so a turn
# of the drawing could put the pair under the bond, its arrow curling into the angle by the next bond); an enolate O-'s
# pair goes on the side away from the C=C unless its charge is there.
import contextlib, io
from bondline import *

def run(name, f):
    """One line per check; an exception prints as its own line, so one regression cannot hide the others."""
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, e)

print("== check()'s bend= note follows the arrow as drawn: benzene's Kekule arrows are placed alike, overriding bend=")
def kekule(bend):
    S = Scene(Style()); m = from_smiles("c1ccccc1"); r = m.atoms[:6]
    cs = [S.curly((r[2 * i], r[2 * i + 1]), (r[2 * i + 1], r[(2 * i + 2) % 6]), bend=bend if i == 0 else None) for i in range(3)]
    S.row([m]); out = io.StringIO()
    with contextlib.redirect_stdout(out): S.check()
    return f"turns {' '.join(f'{c._sweep:.0f}' for c in cs)} deg, noted {'bend=' in out.getvalue()}"
run("bend=150 on one of three", lambda: kekule(150))
run("bend=100 on one of three", lambda: kekule(100))

print("== bad arguments are refused when given")
def tried(f):
    S = Scene(Style()); m = from_smiles("CC(=O)C")
    try: f(S, m); S.row([m]); S.save("args.png"); return "accepted"
    except ValueError as e: return "ValueError: " + str(e)
for name, f in (("pointer side='up'", lambda S, m: S.pointer(m[1], "x", side="up")),
                ("pointer side=None", lambda S, m: S.pointer(m[1], "x", side=None)),
                ("wiggle at=1.4", lambda S, m: S.wiggle((m[0], m[1]), at=1.4)),
                ("wiggle at=-0.2", lambda S, m: S.wiggle((m[0], m[1]), at=-0.2)),
                ("curly bend=-30", lambda S, m: S.curly((m[1], m[2]), m[2], bend=-30)),
                ("curly bend=400", lambda S, m: S.curly((m[1], m[2]), m[2], bend=400)),
                ("curly bend=inf", lambda S, m: S.curly((m[1], m[2]), m[2], bend=float("inf"))),
                ("pointer side=nan", lambda S, m: S.pointer(m[1], "x", side=float("nan"))),
                ("join two bonded atoms", lambda S, m: m.join(m[0], m[1])),
                ("join two atoms of one molecule (a ring closure)", lambda S, m: m.join(m[0], m[3])),
                ("pointer side=45 bend=-60, side='left', wiggle at=0 and at=1, curly bend=0",
                 lambda S, m: (S.pointer(m[1], "x", side=45, bend=-60), S.pointer(m[3], "y", side="left"),
                               S.wiggle((m[0], m[1]), at=0), S.wiggle((m[1], m[3]), at=1), S.curly((m[1], m[2]), m[2], bend=0)))):
    print(name + ":", tried(f))

print("== validate(): spectators made afresh, arrows with a free end, steps with the same atoms built afresh")
def acetate(spect, byproduct=0):
    """AcOH + HO- -> AcO-, the water by-product left out (or drawn afresh), with a spectator made afresh in both steps."""
    S = Scene(Style()); m = from_smiles("CC(=O)O", align=(1, 3, 0)); m.unfold(m[3])[0].name = "H"
    ho = hydroxide(); ho.key.name = "B"; m.deprotonate(ho, m["H"]); S.curly(m["B"].lp(), m["H"]); S.curly((m["H"], m[3]), m[3])
    n = m.copy(); n.unbond(n["H"], n[3]); n[3].charge = -1; n.remove_frag(n["B"]); n.remove_frag(n["H"])
    S.validate([m, from_smiles(spect)], [n, from_smiles(spect)] + [from_smiles(spect)] * byproduct)
print("water left out, H3O+ spectator made afresh in both:"); acetate("[OH3+]")
print("water left out, H2O spectator made afresh in both:"); acetate("O")
print("H2O spectator made afresh in both, and the water by-product drawn afresh:"); acetate("O", 1)
S = Scene(Style()); m = from_smiles("CBr"); S.curly((0.5, 1.0), m[0]); S.curly((m[0], m[1]), (3.0, 0.0))
print("only arrows with a free end:"); S.validate(m, m.copy())
def ring(doubles, plus=None):
    m = Mol(); r = m.ring(6, (0, 0), rot=90, labels={3: "N"})
    for i, a in enumerate(r): a.name = f"v{i}"
    for i, j in doubles: m.find(r[i], r[j]).order = 2
    if plus is not None: r[3].charge, r[plus].charge = -1, 1
    return m
S = Scene(Style()); p1 = ring(((3, 4), (5, 0), (1, 2))); S.curly((p1["v3"], p1["v4"]), p1["v3"])
print("pyridine's resonance forms built afresh:"); S.validate(p1, ring(((5, 0), (1, 2)), 4))
print("against an unrelated molecule:"); S.validate(p1, from_smiles("CCCC"))

print("== an arrow from a mark with no room facing its target starts on the mark's free side and goes round the outside")
def behind(smi, at, src, off, dist):
    """The electrophile (CH3-I) docked off degrees from the atom's free side, beyond its bonds."""
    S = Scene(Style()); q = from_smiles(smi); a = q[at]; out = ang(-sum(unit(n.xy - a.xy) for n in q.nbrs(a)))
    b = Mol(); e = b.atom("CH3", (0, 0), name="E"); b.bond(e, b.atom("I", tuple(dirv(out + off)), name="I"))
    q.merge(b); q.dock(q["E"], a, out + off, dist)
    c = S.curly(a.lp() if src == "lp" else a, q["E"]); S.row([q]); iss = S.check(quiet=True)
    if src == "lp": t = c._lpc[1]
    else: mk = a._rad or a._chg; t = mk[2]
    return f"mark {abs(adiff(t, out)):.0f} deg off the free side, check {iss or 'OK'}"
run("pyridine N's pair, CH3I 170 deg round", lambda: behind("c1ccncc1", 3, "lp", 170, 3.2))
run("tBu-, CH3I 160 deg round", lambda: behind("C[C-](C)C", 1, "atom", 160, 2.4))

print("== E2 into a Newman projection's C-C bond when the anti C-H bond lies across the page: a short arc into the centre")
def newman_across(fr, br, h):
    """The end-on spots sit every 10 deg, so one lies just off the C-H bond's line whatever the orientation (on a 20 deg
    grid an anti C-H bond at 0 or 180 deg had none: the head sat on the bond, and the arrow looped over a front bond)."""
    S = Scene(Style()); nw = Mol(); f, bk, fs, bs = nw.newman(["Br", "Me", "H"], ["Me", "H", "H"], front_rot=fr, back_rot=br)
    nw.bond(f, bk); c = S.curly((bk, bs[h]), (f, bk)); S.row([nw])
    if fr == 0: S.save("newman_across.png", dpi=400)
    iss = S.check(quiet=True); inside = norm(c._P - S.P(f)) < bk._newman_r * S.st.bond
    return f"C-H at {round(ang(bs[h].xy - bk.xy)) % 360} deg, turns {c._sweep:.0f} deg, head inside the circle {inside}, check {iss or 'OK'}"
run("front_rot=0, back_rot=60", lambda: newman_across(0, 60, 1))
run("front_rot=180, back_rot=120", lambda: newman_across(180, 120, 2))

print("== attack() keeps a wide nucleophile label off the text line of the C=O's O (it read as 'OiPr2NH')")
def bulky(nn):
    S = Scene(Style()); m = from_smiles("CC(C)(C)C(=O)C(C)(C)C"); C, O = m[4], m[5]
    nu = m.attack(amine(nn), C); S.curly(nu, C); S.curly((C, O), O); S.row([m])
    if nn == "iPr2NH": S.save("attack_ipr2nh.png", dpi=300)
    return f"N {ang(nu.xy - C.xy):.0f} deg from C, {norm(nu.xy - C.xy):.1f} BU; check {S.check(quiet=True) or 'OK'}"
for nn in ("iPr2NH", "Et2NH", "Me2NH", "Et3N"): run(f"di-tert-butyl ketone + {nn}", lambda: bulky(nn))

print("== ... and a narrow label as narrow: SOCl2 on an acid's OH stays beside it, with one Cl on the OH's line")
def socl2():
    m = Mol(); c = m.atom("C", (0, 0)); m.attach(c, 90, "O", 2); m.attach(c, 210, "R"); x = m.attach(c, -30, "OH")
    so = Mol(); s = so.atom("S", (0, 0)); so.attach(s, 90, "O", 2); cl = [so.attach(s, t, "Cl") for t in (-30, 210)]
    so.key = s; m.merge(so); m.attack(x, s); at = lambda a: "(" + ", ".join(f"{round(v, 2) + 0.0:.2f}" for v in a.xy - x.xy) + ")"
    out = f"S at {at(s)} from the O, Cl at {at(cl[0])} and {at(cl[1])}"
    S = Scene(Style()); S.curly(x.lp(), s); S.row([m]); return f"{out}; check {S.check(quiet=True) or 'OK'}"
run("acid OH + SOCl2", socl2)

print("== validate(): a lone pair given to an acceptor drawn as a dative bond (join(donor, acceptor, style='dative')) moves no")
print("   charge, and the adduct falling apart neither; a covalent join still asks for + and -")
def dative():
    m = Mol(); N = m.atom("NEt3", (0, 0)); B = m.atom("BF3", (2.5, 0)); lp, = N.add_lps(1)
    S = Scene(Style()); S.row([m]); S.curly(lp, B); x = m.copy(); x.join(x.atoms[0], x.atoms[1], style="dative")
    S2 = Scene(Style()); S2.row([x]); S2.curly((x.atoms[0], x.atoms[1]), x.atoms[0]); y = x.copy(); y.unbond(y.atoms[0], y.atoms[1])
    z = m.copy(); z.join(z.atoms[0], z.atoms[1])
    return (f"Et3N + BF3 -> Et3N->BF3 {S.validate(m, x, quiet=True) or 'OK'}; back {S2.validate(x, y, quiet=True) or 'OK'}; "
            f"plain bond {S.validate(m, z, quiet=True) or 'OK'}")
run("dative join", dative)

print("== validate(): a pi bond attacking an atom of its own Mol bonds the end the next step bonds (not the nearer end)")
def pi_end():
    m = Mol(); a = m.atom("C", (0, 0)); b = m.atom("C", (1.3, 0)); m.bond(a, b, 2)
    c = m.atom("C", (2.6, 1.0)); o = m.atom("O", (3.6, 1.6)); m.bond(c, o, 2)
    S = Scene(Style()); S.row([m]); S.curly((a, b), c); S.curly((c, o), o)
    x = m.copy(); x.bond(x.atoms[0], x.atoms[2]); x.find(x.atoms[0], x.atoms[1]).order = 1; x.find(x.atoms[2], x.atoms[3]).order = 1
    x.atoms[1].charge = 1; x.atoms[3].charge = -1
    return S.validate(m, x, quiet=True) or "OK"
run("far end of C=C onto C=O, one Mol", pi_end)

print("== check(): a centre left as a T by a proton taken to a partner (transfer(), unbond()+join()) is told the recipe")
print("   that redraws it (merge(release()) then join()), not release() alone; with no earlier step the release() hint stays")
def lost_h(how, both=True):
    m = Mol(); c = m.atom("C", (0, 0)); m.attach(c, 180, "Me"); m.attach(c, 90, "Ph"); m.attach(c, 270, "CO2Et"); h = m.attach(c, 0, "H")
    o = m.atom("OH", (2.1, 0)); o.charge = -1
    x = m.copy(); X = {a.uid: a for a in x.atoms}; H, C, O = X[h.uid], X[c.uid], X[o.uid]
    if how == "transfer": x.transfer(H, O)
    elif how == "unbond": x.unbond(H, C); x.join(O, H)
    else: x.merge(x.release(H, C)); x.join(O, H)
    S = Scene(Style()); S.row([m, x] if both else [x])
    return [l.split("deg apart")[1] for l in S.check(quiet=True) if "make a T" in l] or "no T"
for how in ("transfer", "unbond", "recipe"): run(how, lambda: lost_h(how))
run("unbond, the step alone", lambda: lost_h("unbond", False))

print("== a lone pair into its own bond, both sides equally near: the side with room at the far atom, else the upper one")
def aminal(deg):
    S = Scene(Style()); m = Mol(); c = m.atom("C", (0, 0)); m.attach(c, 210, "H"); m.attach(c, 90, "Cl")
    n = m.attach(c, -30, "N"); m.attach(n, 30); m.attach(n, 270); m.rotate(deg)
    lp = n.lp(); S.curly(lp, (n, c)); S.row([m]); S.save("aminal_lp.png", dpi=100)
    up = min((ang(c.xy - n.xy) + 60, ang(c.xy - n.xy) - 60), key=lambda t: abs(adiff(t, 90)))
    return abs(adiff(lp.angle, up)) < 30, not S.check(quiet=True)
def aminals():
    r = [aminal(d) for d in range(0, 360, 15)]
    return f"pair on the upper side {sum(u for u, k in r)}/24, check() OK {sum(k for u, k in r)}/24"
run("Me2N-CH(Cl)R, N's pair into N-C, turned 0-345 deg in 15 deg steps", aminals)
def enol(deg):
    S = Scene(Style()); m = from_smiles("C=C[O-]"); m.rotate(deg); o, c, c2 = m[2], m[1], m[0]
    lp = o.lp(); S.curly(lp, (o, c)); S.row([m]); S.save("enolate_lp.png", dpi=100)
    u = ang(c.xy - o.xy); side = lambda t: (t - u) % 360 < 180; cc = side(ang(c2.xy - o.xy))
    return side(lp.angle) != cc, side(o._chg[2]) != cc, not S.check(quiet=True)
def enols():
    r = [enol(d) for d in range(0, 360, 15)]
    return f"pair away from the C=C {sum(p for p, q, k in r)}/24, else the charge there {sum(q for p, q, k in r if not p)}/" \
           f"{sum(not p for p, q, k in r)}, check() OK {sum(k for p, q, k in r)}/24"
run("C=C[O-], O's pair into O-C, turned 0-345 deg in 15 deg steps", enols)
