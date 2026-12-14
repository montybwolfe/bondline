# 1.2.0: where curly arrows start and end (REFERENCE.md, "Where curly arrows start and end"): a tail on a bond leaves the
# middle of the drawn line, a head into a bond ends at its middle, a head onto an atom ends at the atom; each end is
# printed as t along the bond's drawn line (0.5 the middle) for a set of textbook steps, so a change that slides them
# off the middle shows. Also: join() after release() lays an SN2 product out inverted, as the Walden picture has it
# ((R) in, (S) out); from_smiles(explicit_h="CHO") draws an aldehyde's H on its own bond and leaves everything else as
# before; SMILES atom-map numbers are handles (m.map(k)) that change nothing in the drawing; m.highlight(SMARTS)
# colours what the pattern matches.
import numpy as np
from bondline import *

def run(name, f):
    """One line per check; an exception prints as its own line, so one regression cannot hide the others."""
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, e)

def t_on(b, X):
    p, q = b._vis; v = q - p; return round(float((np.asarray(X) - p) @ v / (v @ v)), 2)
def ends(S):
    out = []
    for c in S.curlies:
        r = S._aclass(c); d = S._edst(c)
        if isinstance(c.src, tuple): r += f" tail {t_on(c.src[0].mol.find(*c.src), c._T)}"
        if isinstance(d, tuple) and S._endon(d) is None: r += f" head {t_on(d[0].mol.find(*d), c._P)}"
        out.append(r)
    return "; ".join(out)

print("== arrow ends on textbook steps")
def addition():                       # hydroxide onto acetone: lp -> C, C=O -> O
    S = Scene(Style()); m = from_smiles("C[C:1](=[O:2])C"); m.attack(hydroxide(), m.map(1))
    nu = [a for a in m.atoms if a.charge == -1][0]
    S.curly(nu.lp(), m.map(1)); S.curly((m.map(1), m.map(2)), m.map(2)); S.row([m]); S.save("addition.png", dpi=150)
    return ends(S) + f" | check {len(S.check(quiet=True))}"
def enolisation():                    # hydroxide takes the alpha H: C-H -> C-C, C=O -> O
    S = Scene(Style()); m = from_smiles("[H:3][CH2:1][C:4](=[O:2])C", explicit_h=True); oh = m.deprotonate(hydroxide(), m.map(3))
    S.curly(oh.lp(), m.map(3)); S.curly((m.map(1), m.map(3)), (m.map(1), m.map(4))); S.curly((m.map(4), m.map(2)), m.map(2))
    S.row([m]); S.save("enolisation.png", dpi=150); return ends(S) + f" | check {len(S.check(quiet=True))}"
def collapse():                       # tetrahedral intermediate collapses: O- lp -> C-O, C-Cl -> Cl
    S = Scene(Style()); m = from_smiles("C[C:1]([O-:2])([Cl:3])OC")
    S.curly(m.map(2).lp(), (m.map(2), m.map(1))); S.curly((m.map(1), m.map(3)), m.map(3))
    S.row([m]); S.save("collapse.png", dpi=150); return ends(S) + f" | check {len(S.check(quiet=True))}"
def allyl():                          # allyl cation: C=C -> C-C+
    S = Scene(Style()); m = from_smiles("[CH2:1]=[CH:2][CH2+:3]")
    S.curly((m.map(1), m.map(2)), (m.map(2), m.map(3))); S.row([m]); S.save("allyl.png", dpi=150)
    return ends(S) + f" | check {len(S.check(quiet=True))}"
def homolysis():                      # Br-Br homolysis: two fishhooks from the bond's middle
    S = Scene(Style()); m = from_smiles("[Br:1][Br:2]")
    S.curly((m.map(1), m.map(2)), m.map(1), kind="fish"); S.curly((m.map(1), m.map(2)), m.map(2), kind="fish")
    S.row([m]); S.save("homolysis.png", dpi=150); return ends(S) + f" | check {len(S.check(quiet=True))}"
def kekule():                         # benzene's Kekule arrows, inside the ring, heads at the single bonds' middles
    S = Scene(Style()); m = from_smiles("c1ccccc1"); r = m.atoms[:6]
    cs = [S.curly((r[2 * i], r[2 * i + 1]), (r[2 * i + 1], r[(2 * i + 2) % 6])) for i in range(3)]
    S.row([m]); S.save("kekule.png", dpi=150); cen = np.mean([S.P(a) for a in r], 0)
    inside = all(np.linalg.norm(c._pts[len(c._pts) // 2] - cen) < np.linalg.norm(c._T - cen) for c in cs)
    return ends(S) + f" | inside {inside} | check {len(S.check(quiet=True))}"
def resonance():                      # phenoxide: lp O -> C-O, then ring C=C -> next ring bond, drawn inside the ring
    S = Scene(Style()); m = from_smiles("[O-:1][C:2]1=[CH:3][CH:4]=CC=C1"); r = m.ring_of(m.find(m.map(2), m.map(3)))
    S.curly(m.map(1).lp(), (m.map(1), m.map(2))); c = S.curly((m.map(2), m.map(3)), (m.map(3), m.map(4)))
    S.row([m]); S.save("resonance.png", dpi=150); cen = np.mean([S.P(a) for a in r], 0)
    inside = bool(np.linalg.norm(c._pts[len(c._pts) // 2] - cen) < np.linalg.norm(c._T - cen))
    return ends(S) + f" | ring arrow inside {inside} | check {len(S.check(quiet=True))}"
def beta_h():                         # a 4-centre array (beta-hydride elimination): too tight for a strong pull to the
    S = Scene(Style())                # middles, so the C-H tail may stand off its middle (0.5 with the 6-ring pull)
    be = from_smiles("[H]CC[*]", explicit_h=True, labels={3: "PdL_{3}"}, xy={1: (0, 0), 2: (1, 0), 0: (0.5, 0.87), 3: (1.5, 0.87)})
    S.curly((be[1], be[0]), be[3]); S.curly((be[2], be[3]), (be[1], be[2])); S.row([be]); S.check(quiet=True)
    return ends(S) + f" | turns {[round(c._sweep) for c in S.curlies]}"
def mid_order():                      # into the bond it forms with another molecule, Mid(a, b) written either way round:
    out = []                          # the head goes to the other molecule's atom
    for flip in (False, True):
        S = Scene(Style()); m = from_smiles("[O-:1][C:2](C)=[CH2:3]"); e = from_smiles("[CH3:4]Br"); a, b = m.map(3), e.map(4)
        c = S.curly(m.map(1).lp(), Mid(b, a) if flip else Mid(a, b)); S.row([m, e]); S.check(quiet=True); out.append(S._edst(c) is b)
    return f"head onto the CH3 {out}"
for name, f in (("addition", addition), ("enolisation", enolisation), ("tetrahedral collapse", collapse),
                ("allyl cation", allyl), ("Br2 homolysis", homolysis), ("benzene Kekule", kekule),
                ("phenoxide resonance", resonance), ("beta-hydride elimination", beta_h), ("enolate C onto MeBr", mid_order)):
    run(name, f)

print("== SN2 by release() and join(): the product inverted")
def sn2():
    S = Scene(Style()); m = from_smiles("C[C@@H:2]([Br:3])CC")
    st = m.copy(); st.attack(from_smiles("[OH-:1]").map(1), st.map(2))
    S.curly(st.map(1).lp(), st.map(2)); S.curly((st.map(2), st.map(3)), st.map(3))
    p = st.copy(); br = p.release(p.map(3), p.map(2)); br.map(3).charge = -1
    p.join(p.map(1), p.map(2)); p.map(1).charge = 0
    S.row([st, S.arrow(), p, br]); S.save("sn2.png", dpi=150)
    a = (p.map(1).xy - p.map(2).xy); was = (st.map(3).xy - st.map(2).xy)
    cip = lambda x: stereo_report(x, quiet=True)["atoms"].get(x.map(2))
    return f"C-O at {ang(a) % 360:.0f} deg, C-Br was at {ang(was) % 360:.0f} deg; {cip(m)} -> {cip(p)}; " \
           f"tail {ends(S).split('; ')[1]}; check {len(S.check(quiet=True))}"
run("(R)-2-bromobutane + HO-", sn2)

print("== explicit_h='CHO'")
def cho(smi):
    m = from_smiles(smi, explicit_h="CHO"); n = from_smiles(smi)
    hs = [a for a in m.atoms if a.label == "H"]; return f"{len(hs)} H drawn, {len(m.atoms) - len(n.atoms)} atoms added"
for smi in ("O=Cc1ccccc1", "CC(C)C=O", "C=O", "O=C/C=C/c1ccccc1", "CC(C)=O", "OC(=O)C=O"):
    run(smi, lambda: cho(smi))
def cho_scene():
    S = Scene(Style()); ms = [from_smiles(s, explicit_h="CHO") for s in ("O=Cc1ccccc1", "CC(C)C=O", "O=C/C=C/c1ccccc1")]
    S.row(ms); S.save("cho.png", dpi=150); return S.check(quiet=True)
run("drawn, check()", cho_scene)
run("explicit_h='yes'", lambda: from_smiles("CC=O", explicit_h="yes"))

print("== atom-map handles")
run("labels and map numbers", lambda: [(a.label, a.mapno) for a in from_smiles("[OH-:1].[CH3:2][Br:3]").atoms])
run("same layout as unmapped", lambda: all(np.allclose(a.xy, b.xy) for a, b in zip(
    from_smiles("CC(=O)Oc1ccccc1C(=O)O").atoms, from_smiles("[CH3:1][C:2](=[O:3])Oc1ccccc1C(=O)[OH:9]").atoms)))
run("kept through copy() and attack()", lambda: (lambda st: [st.map(k).label for k in (1, 2, 3)])(
    (lambda s: (s.attack(from_smiles("[OH-:1]").map(1), s.map(2)), s)[1])(from_smiles("[CH3:2][Br:3]"))))
run("kept with xy= pins", lambda: [a.mapno for a in from_smiles("[CH3:2][Br:3]", xy={0: (0, 0)}).atoms])   # (were lost)
run("no such number", lambda: from_smiles("CC").map(1))
run("on two atoms", lambda: (lambda m: (m.merge(from_smiles("[CH3:1]Cl")), m.map(1))[1])(from_smiles("[CH3:1]Br")))

print("== highlight(SMARTS)")
def hl(smi, pat, **k):
    m = from_smiles(smi, **k); r = m.highlight(pat)
    return f"{[a.label for a in r]}, bonds coloured {sum(b.color is not None for b in m.bonds)}"
run("C=O in methyl acetoacetate", lambda: hl("CC(=O)CC(=O)OC", "C=O"))
run("[OX2H] in a diol", lambda: hl("OCC(O)c1ccccc1", "[OX2H]"))
run("ester in a CO2Me label", lambda: hl("CC(=O)OC", "C(=O)O", abbrev=True))
run("C=C beside a ring", lambda: hl("c1ccccc1CC=CC", "C=C"))
run("benzene ring, aromatic", lambda: hl("c1ccccc1CC=CC", "c1ccccc1"))
run("no match", lambda: hl("CCC", "C=O"))
run("unreadable", lambda: hl("CCC", "C=("))
def hl_scene():
    S = Scene(Style()); ms = []
    for smi, pat in (("CC(=O)CC(=O)OC", "C=O"), ("OCC(O)c1ccccc1", "[OX2H]"), ("c1ccccc1CC=CC", "C=C")):
        m = from_smiles(smi); m.highlight(pat); ms.append(m)
    S.row(ms); S.save("highlight.png", dpi=150); return S.check(quiet=True)
run("drawn, check()", hl_scene)
