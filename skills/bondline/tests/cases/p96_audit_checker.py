# Audit of check()'s mechanism chemistry (1.2.0): silent on correct steps (a lithium enolate written OLi, a Suzuki
# cycle written ArPd^{II}X), and catching what is wrong: a cycle step whose stations are written with
# the metal after a group (ArPd(II)X, LPd^{0}), SN2 by an enolate's C=C shown with retention, and an energy profile
# entered by hand with a transition state below a neighbour.
from bondline import *

def report(S, name):
    S._build(); S.check(quiet=True)
    print(f"== {name}: {len(S.findings)} finding(s)")
    for f in S.findings: print("  ", f["severity"], f["text"])

def enolate(li):                                   # LDA takes the alpha H; the enolate written OLi or as O- + Li+
    S = Scene(Style()); k = from_smiles("CC(C)=O"); ca, kc, ko = k.atoms[0], k.atoms[1], k.atoms[3]
    h = k.attach(ca, None, "H"); nm = Mol(); N = nm.atom("N", (0, 0)); N.charge = -1
    nm.attach(N, 150, "iPr"); nm.attach(N, 30, "iPr"); N = k.deprotonate(nm, h)
    S.curly(N.lp(), h); S.curly((ca, h), (ca, kc)); S.curly((kc, ko), ko)
    e = k.copy(); e.unbond(e[h], e[ca]); e.join(e[N], e[h]); e[N].charge = 0
    e.find(e[ca], e[kc]).order = 2; e.find(e[kc], e[ko]).order = 1
    if li: e[ko].label = "OLi"
    else: e[ko].charge = -1
    a = e.split(e[N]); S.row([k, S.arrow(above="LDA"), e, "+", a]); return S
report(enolate(True), "lithium enolate written OLi (the Li in the label, not a charge change)")

def cycle(st, names):
    S = Scene(Style()); c = S.cycle([(st[0], 90), (st[1], -30), (st[2], 210)])
    for i, nm in enumerate(names): S.branch(c, i, nm, kind="step")
    return S
good = ("oxidative addition", "transmetalation", "reductive elimination")
for st in (("LPd^{0}", "ArPd^{II}X", "ArPd^{II}R"), ("LnPd(0)", "ArPd(II)X", "ArPd(II)R")):
    report(cycle(st, good), f"Suzuki cycle {st[1]}")
    report(cycle(st, good[::-1]), f"Suzuki cycle {st[1]}, steps named the wrong way round")
S = Scene(Style())
print("stations read:", [S._oxstate(S._wrap(t)) for t in ("ArPd^{II}X", "PhNi^{II}Br", "LPd^{0}", "Ni(cod)_{2}", "CuI")])

def sn2(retain):                                   # an enolate's C=C on a secondary bromide: inversion
    S = Scene(Style()); m = from_smiles("C[C@H](Br)CC"); C, Br = m.atoms[1], m.atoms[2]
    en = from_smiles("C=C([O-])C"); c2, c1, o = en.atoms[0], en.atoms[1], en.atoms[2]
    m.merge(en); m.attack(c2, C); S.curly(o.lp(), (o, c1)); S.curly((c1, c2), C); S.curly((C, Br), Br)
    m2 = m.copy(); br = m2.release(m2[Br], m2[C]); br[Br].charge = -1; m2.join(m2[C], m2[c2])
    m2.find(m2[c1], m2[c2]).order = 1; m2.find(m2[o], m2[c1]).order = 2; m2[o].charge = 0
    if retain:
        for b in m2.bonds:
            if b.style in ("wedge", "hash") and b.a is m2[C]: b.style = {"wedge": "hash", "hash": "wedge"}[b.style]
    S.row([m, S.arrow(), m2, "+", br]); return S
report(sn2(True), "SN2 by an enolate, drawn with retention")

S = Scene(Style()); S.profile([("A", 0), ("TS1", 60, "ts"), ("I", 70), ("TS2", 90), ("B", -10)]); report(S, "profile: TS1 below I")
S = Scene(Style()); S.profile([("A", 0), ("TS1", 60), ("I", 20), ("TS2", 90), ("B", -10)]); report(S, "profile: sound")
S = Scene(Style()); S.profile([("A", 0), ("TS", 100), ("B", -30)], path2=[None, ("TS_{cat}", -5, "ts"), None])
report(S, "profile: second pathway's TS below A")
S.override(); report(S, "the same, overridden")
