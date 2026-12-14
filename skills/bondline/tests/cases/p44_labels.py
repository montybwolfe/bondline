# Atom labels (the labels group of the 1.1.0 audit): isotope labels (13CH3, 2H, 18OH, H2^{18}O) draw with the mass
# number as a superscript before its element; a halide written before a metal (BrPd, ClRh, Cl2B) is anchored on the metal;
# an NCS label is the isothiocyanate group (N-bonded, SCN leftwards, counted N, C, S), not the reagent acronym;
# abbreviations text knows are label units too (Cp*, IMes, SIMes, IPr, SIPr, Ns): Cp*Rh bonds at Rh, NsO and PhthN at O, N;
# a label typed the way it reads leftwards with more than one group before its bonded atom (R1R2N, (MeO)2P, MeOCH2,
# H2NOC, tBuMe2SiO, MeCO, H2^{18}O) is stored anchor-first and bonded at that atom; a lone one reads as typed;
# a numbered group with a prime is a number (OR1' R¹′), the count of a primed group a count (NR'2 R′₂);
# Unicode scripts typed in a label (CO₂Me, H₂N, R¹, NR¹R²) read as the plain label (CO2Me, H2N, R^{1}) in both directions;
# an alkyl prefix written with a hyphen (t-Bu, Ot-Bu, N(i-Pr)2, i-Pr2N) is one unit, its prefix italic on the baseline;
# a sign typed at the end of a label (NMe3+, CO2-) is a raised charge on its group, and check() asks for .charge;
# a label stacked upwards (ldir='up', a ring's top vertex) lifts its upper line clear of the anchor by its subscripts;
# a charge keeps clear of its own label's other letters (the stacked Me of N-methylpyridinium), and check() says when not;
# a charge set as text (Ca 2+, Fe 3+, O 2−) is placed by its text box, clear of the ion's last letter;
# a label's box reaches down to its descenders: brackets, Q, @ as well as g, j, p, q, y;
# a label typed round its atom (BocNH, (EtO)2P(O), Cp2ZrCl) reads away from a bond from one side, as typed alone;
# from_smiles writes a lone methyl left by a contraction into the label (C[Mg]Br is MeMgBr, not BrMg on a stub), unless the
# user labels it or the label would not read back as the molecule (C[Si](C)(C)C, MeNO2 keep their bond).
from bondline import *
from bondline import _anchor, _ucore, label_units, label_formula

def printed(S, a):
    """The label as drawn, left to right: _x a subscript, ^x a superscript, `x an italic prefix, /x full-size italic."""
    out = []
    for g in a._g:
        for t, x, y, sz, it, bd in g["runs"]:
            mark = ("/" if it else "") if sz >= S.st.size - 1e-6 else ("`" if it else "^" if y > g["y"] + 0.01 else "_")
            out.append((round(x, 2), mark + t))
    return " ".join(t for x, t in sorted(out))

def meets(S, a):
    """The run of a's label (an element, a group, a count) nearest the end of its first bond: what the bond meets."""
    n = a.mol.nbrs(a)[0]; P = [np.asarray(q, float) for q in a.mol.find(a, n)._prims[0][1]]
    e = min((P[0], P[-1]), key=lambda q: norm(q - S.P(a))); best = None
    for g in a._g:
        for t, x, y, sz, it, bd in g["runs"]:
            for k, ch in enumerate(t):
                x0 = x + S.F.adv(t[:k], sz, it, bd); x1 = x0 + S.F.adv(ch, sz, it, bd)
                d = norm((max(x0 - e[0], 0, e[0] - x1), max(y - e[1], 0, e[1] - y - S.F.cap * sz)))
                if best is None or d < best[0] - 1e-9: best = (d, t)
    return best[1]

def acyl(lab):
    """lab on the left end of a propanoyl group (lab-C(=O)-CH2-CH3): its bond comes from the right."""
    m = Mol(); x = m.atom(lab, (0, 0)); c = m.atom("C", (0.866, 0.5)); m.bond(x, c); o = m.atom("O", (0.866, 1.5)); m.bond(c, o, 2)
    d = m.atom("C", (1.732, 0)); m.bond(c, d); e = m.atom("C", (2.598, 0.5)); m.bond(d, e); return m, x

def ends(lab):
    """lab at both ends of a propane chain: bonded from the left (right end) and from the right (left end)."""
    m = Mol(); a = m.atom("C", (0, 0)); b = m.atom("C", (0.866, 0.5)); m.bond(a, b)
    r = m.atom(lab, (1.732, 0)); m.bond(b, r); l_ = m.atom(lab, (-0.866, 0.5)); m.bond(a, l_)
    return m, l_, r

print("== isotopes: a mass number is a superscript before its element, typed bare or as markup; a number too small to be")
print("   its mass number (2NaCl, 2Li, but not 3H, tritium) is a coefficient")
for l in ("13CH3", "2H", "18OH", "15NH2", "H2^{18}O", "CH2^{13}CH3", "Pd^{0}L2", "R^{1}O", "2-Py", "2NaCl", "2LiCl", "2Na+", "3HCl"):
    print(f"  {l:12} units {label_units(l)}")
S = Scene(Style()); got = []
for l in ("13CH3", "18OH", "2H"):
    m, lft, rgt = ends(l); got.append((l, lft, rgt))
w = Mol(); ow = w.atom("H2^{18}O", (0, 0)); dl = Mol(); q = dl.atom("C", (0, 0)); dl.attach(q, 0, "CD3"); dl.attach(q, 180, "2")
S.row([g[1].mol for g in got] + [w, dl], gap=1.0); print(S.save("isotopes.png", dpi=300)); S.check()
for l, lft, rgt in got: print(f"  {l:6} left end: {printed(S, lft):14} right end: {printed(S, rgt)}")
print(f"  H2^{{18}}O: {printed(S, ow)}   a lone number label: {printed(S, dl.atoms[2])}")
print("  a superscript that leaves under 4 pt of bond is a stub (an issue); R^{2}'s 4.3 pt is house style (a note):")
S = Scene(Style()); ms = []
for lab in ("Pd^{II}", "Ni^{III}", "R^{2}"):
    m = Mol(); c = m.atom("C", (0, 0)); m.attach(c, 330); m.attach(c, 90); m.attach(c, 210, lab); ms.append(m)
S.row(ms, gap=1.0); S.check()
print("  a mass number before a one-letter label in a chain (18O, ^{15}N) is no house-style superscript either:")
S = Scene(Style()); ms = []
for lab in ("18O", "^{15}N"):
    m = Mol(); a = m.atom("C", (0, 0)); x = m.atom(lab, (0.866, -0.5)); m.bond(a, x); m.bond(x, m.atom("C", (1.732, 0))); ms.append(m)
S.row(ms, gap=1.0); S.check()

print("== a halide written before a metal: anchored on the metal, which the bond meets")
for l in ("BrPd", "ClRh", "Cl2B", "Cl3Sn", "BrPd(PPh3)2", "BrMg", "XPd"): print(f"  {l:12} stored {_anchor(l)}")
S = Scene(Style()); got = [acyl(l) for l in ("BrPd", "ClRh", "IPt", "Cl2B")]
S.row([g[0] for g in got], gap=1.2); print(S.save("halide_metal.png", dpi=300)); S.check()
print("  bond meets:", ", ".join(f"{x._typed} -> {meets(S, x)}" for _, x in got))
print("  a halide-metal chain is bonded at its far end:", ", ".join(f"{l} {_anchor(l)[0]}" for l in ("BrMgO", "XMgO", "ClZnO", "Cl3SnO", "IZnCH2")))

print("== NCS on an atom is the isothiocyanate N=C=S: bonded at N, read SCN leftwards, counted N, C, S")
S = Scene(Style()); got = [ends(l) for l in ("NCS", "NCO", "SCN")]
S.row([g[0] for g in got], gap=1.2); print(S.save("pseudohalides.png", dpi=300)); S.check()
for m, lft, rgt in got: print(f"  {rgt._typed}: right end {printed(S, rgt)!r} meets {meets(S, rgt)}, left end {printed(S, lft)!r} meets {meets(S, lft)}")
mi = Mol(); mi.attach(mi.atom("C", (0, 0)), 0, "NCS")
print("  label_formula('NCS'):", dict(label_formula("NCS")), " CH3-NCS:", hill(formula(mi)[0]), "  CN=C=S:", hill(formula(from_smiles("CN=C=S"))[0]))

print("== abbreviations text knows are label units: Cp* reads Cp* both ways, Cp*Rh, NsO and PhthN bond at Rh, O, N")
for l in ("Cp*", "Cp*Rh", "Cp*IrCl", "IMes", "SIMes", "IPr", "SIPr", "NsO", "PhthN"): print(f"  {l:8} units {label_units(l)}  stored {_anchor(l)}")
S = Scene(Style(hetero=True)); cp = ends("Cp*"); v = Mol(); q = v.atom("C", (0, 0)); rh = v.atom("Cp*Rh", (0.866, 0.5)); v.bond(q, rh)
v.bond(rh, v.atom("Cl", (1.732, 0))); ru = Mol(); im = ru.atom("IMes", (0, 1)); ru.bond(ru.atom("Ru", (0, 0)), im)
got = [acyl(l) for l in ("NsO", "PhthN")]
S.row([cp[0], v, ru] + [g[0] for g in got], gap=1.2); print(S.save("abbreviations.png", dpi=300)); S.check()
print(f"  Cp* left end {printed(S, cp[1])!r} right end {printed(S, cp[2])!r}; Cp*Rh at a vertex: bonds meet {meets(S, rh)}")
print(f"  IMes on Ru coloured as {_ucore(label_units(im.label)[0])!r}; bond meets:", ", ".join(f"{x._typed} -> {meets(S, x)}" for _, x in got))

print("== typed leftwards, bonded at the last atom: stored anchor-first, the bond meets that atom, a lone one reads as typed")
L5 = ("R1R2N", "BnMeN", "(MeO)2P", "tBuMe2SiO", "PhCH2O", "MeOCH2", "H2NOC", "MeOOC", "MeCO", "H3^{13}C", "H2^{18}O")
print("  stored:", ", ".join(f"{l} {_anchor(l)[0]}" for l in L5))
S = Scene(Style()); got = [ends(l) for l in L5[:9]]; lone = [Mol() for _ in L5]
lat = [mm.atom(l, (0, 0)) for mm, l in zip(lone, L5)]
S.row([g[0] for g in got], gap=0.8); print(S.save("leftwards.png", dpi=300)); S.check()
for m, lft, rgt in got: print(f"  {lft._typed:10} left end {printed(S, lft):26} meets {meets(S, lft):3}  right end {printed(S, rgt)}")
S = Scene(Style()); S.row(lone, gap=0.6); S.save("leftwards_lone.png", dpi=200)
print("  lone:", ", ".join(f"{a._typed} '{printed(S, a)}'" for a in lat))
from rdkit import Chem
def rd(lab, bonded):
    m = Mol(); x = m.atom(lab, (0, 0))
    if bonded: m.bond(x, m.atom("C", (0.866, 0.5)))
    return Chem.MolToSmiles(to_rdkit(m)[0])
print("  a C mid-chain with bonds to give: lone, read as the molecule (sweep 2):", ", ".join(f"{l} {rd(l, False)}" for l in ("MeCN", "PhCHO", "Me2CO", "PhCH2CN")))
print("  nor an N mid-chain, or a bare C after N, S or an OH (isocyanide, isocyanate):",
      ", ".join(f"{l} {rd(l, False)}" for l in ("tBuNC", "MeNC", "TsCH2NC", "PhNCO", "TMSNCO", "MeSC", "HOC")), "; bonded MeNCO", rd("MeNCO", True),
      "HOC", rd("HOC", True), "| HO2C still reads:", rd("HO2C", True))
print("  read ones export as drawn:", ", ".join(f"{l} {rd(l, True)}" for l in ("MeOCH2", "MeCOCH2", "BrMgO", "IZnCH2")))

print("== a numbered group with a prime is a number, a superscript (R1' R^1'); the count of R' stays a count (NR'2)")
S = Scene(Style()); got = [ends(l) for l in ("OR1'", "CO2R2'", "NR1'R2", "NR'2")]
S.row([g[0] for g in got], gap=0.8); S.save("primes.png", dpi=300); S.check()
for m, lft, rgt in got: print(f"  {rgt._typed:8} right end {printed(S, rgt):22} left end {printed(S, lft)}")
print("  a Unicode prime is a prime:", ", ".join(f"{l} {Atom(None, l).label} {label_units(Atom(None, l).label)}" for l in ("OR′", "NR′2", "R¹′O")))

print("== Unicode scripts in a label read as typed plainly: a subscript figure is a count, a superscript is markup")
U = ("CO₂Me", "CH₂OH", "H₂N", "SO₂Ph", "R¹", "NR¹R²")
S = Scene(Style()); got = [ends(l) for l in U]
S.row([g[0] for g in got], gap=0.8); S.save("unicode.png", dpi=300); S.check()
for l, (m, lft, rgt) in zip(U, got): print(f"  {l:7} stored {rgt.label:12} right end {printed(S, rgt):16} left end {printed(S, lft)}")

print("== a hyphenated alkyl prefix (ACS: t-Bu) stays with its alkyl, italic on the baseline, in both directions")
H = ("t-Bu", "n-Bu", "Ot-Bu", "CO2t-Bu", "N(i-Pr)2", "i-Pr2N", "Pt-Bu2")
print("  units:", "; ".join(f"{l} {label_units(l)}" for l in H))
S = Scene(Style()); got = [ends(l) for l in H]
S.row([g[0] for g in got], gap=0.8); S.save("hyphen_prefix.png", dpi=300); S.check()
for l, (m, lft, rgt) in zip(H, got): print(f"  {l:9} right end {printed(S, rgt):22} left end {printed(S, lft)}")

print("== a sign at the end of a label is a superscript charge that stays with its group; check() asks for .charge")
C = ("NMe3+", "CO2-")
S = Scene(Style()); got = [ends(l) for l in C]; na = Mol(); ion = na.atom("Na+", (0, 0))
S.row([g[0] for g in got] + [na], gap=0.8); S.save("label_signs.png", dpi=300); S.check()
for l, (m, lft, rgt) in zip(C, got): print(f"  {l:6} stored {rgt.label:9} right end {printed(S, rgt):14} left end {printed(S, lft)}")
print(f"  a lone Na+: {printed(S, ion)}")
print("  an ion's charge of more than one keeps its figure (not a count):",
      ", ".join(f"{l} {Atom(None, l).label}" for l in ("Ca2+", "Fe3+", "O2-", "SO42-", "CO32-", "NH4+", "N3-")))

print("== a label stacked upwards keeps its upper line's subscripts clear of the anchor letter (pt above its cap)")
S = Scene(Style()); ms = []; xs = []
for lab in ("CO2H", "SiMe3", "CH2OH"):
    m = Mol(); c = m.atom("C", (0, 0)); m.attach(c, 210); m.attach(c, 330); x = m.attach(c, 90, lab); x.ldir = "up"; ms.append(m); xs.append(x)
m = Mol(); r = m.ring(5, labels={0: "SiMe2"}); ms.append(m); xs.append(r[0])
S.row(ms, gap=0.8); S.save("stack_up.png", dpi=300); S.check()
for x in xs:
    top = x._g[0]["y"] + S.F.cap * S.st.size
    low = min(y for g in x._g[1:] for t, _, y, sz, it, bd in g["runs"] if sz < S.st.size)
    print(f"  {x._typed:6} upper line's subscripts {low - top:+.1f} pt above the anchor's cap")

print("== a charge keeps clear of its own label's other letters; check() reports one put on them")
from bondline._core import _hull_dist
S = Scene(Style()); ms = []; xs = []
for lab, kek in (("NMe", True), ("NMe2", False)):
    m = Mol(); r = m.ring(6, labels={0: lab}, kekule=kek); r[0].charge = 1; ms.append(m); xs.append(r[0])
m = Mol(); r = m.ring(6, labels={0: "NMe"}, kekule=True); r[0].charge = 1; r[0].charge_at = 45; ms.append(m); xs.append(r[0])
for lab, rot in (("NMe", 0), ("NMe", 270), ("NTs", 90), ("NTs", 270), ("PPh2", 90), ("PPh2", 270)):
    m = Mol(); r = m.ring(6, rot=rot, labels={0: lab}, kekule=lab != "PPh2" and lab != "NMe2"); r[0].charge = 1; ms.append(m); xs.append(r[0])
S.row(ms, gap=0.8); S.save("own_letters.png", dpi=300); S.check()
for x in xs:                                       # and stays by its atom: white to the anchor's own letter (N, P) under 3.2 pt
    c, rr, at = x._chg; d = min(_hull_dist(c, h) for g in x._g[1:] for h in g["hulls"]) - rr
    da = min(_hull_dist(c, h) for h in x._g[0]["hulls"]) - rr
    print(f"  {x._typed:5} {x._dir:5} charge at {at:3}{' (given)' if x.charge_at is not None else '        '} white to its own other letters {d:+.1f} pt, to its anchor letter {da:+.1f} pt")

print("  check() measures the charges as drawn (settled round the arrows), not a fresh placement made without them:")
enol = from_smiles("C=C(C)O", align=(1, 3, 90)); eo, ec0, ec1 = enol[3], enol[0], enol[1]; eo.lp(); enol.key = ec0
imn = from_smiles("[H]/C(c1ccccc1)=[NH+]\\c1ccccc1", explicit_h=True, align=(1, 8, 60)); ic, inn = imn[1], imn[8]
imn.attack(enol, ic); S = Scene(Style()); et = from_smiles("CCO"); S.pointer([et[1]], "ethanol", side="below")
S.curly(eo.lps[0], (ec1, eo)); S.curly((ec1, ec0), ic); S.curly((ic, inn), inn); S.row([imn, S.arrow(), et])
S.save("iminium_arrows.png", dpi=200); d0 = inn._chg[2]; iss = S.check(quiet=True)
print(f"    iminium N-H charge drawn at {d0} deg, after check() at {inn._chg[2]}; charge issues: {[i for i in iss if 'charge' in i]}")

print("== a charge set as text (2+, 3+, 2−) keeps clear of its ion's letters by its text box (pt of white, ink to ink)")
from bondline._core import _polys_dist
def white(S, a):
    t, sz = S._textmark(a, "chg"); g = S._rich_geo(t, a._chg[0][0], a._chg[0][1], sz)
    A = [H * r[3] + (x0 + S.F.adv(r[0][:k], r[3]), r[2]) for r in g["runs"] for x0 in [r[1]] for k, ch in enumerate(r[0])
         for H in [S.F.hull(ch, False, False)] if H is not None and len(H) >= 3]
    B = [h for gg in a._g for h in gg["hulls"]]
    E = lambda P: (np.vstack([np.hstack([h, np.roll(h, -1, axis=0)]) for h in P]), np.cumsum([0] + [len(h) for h in P[:-1]]).astype(int))
    return min(_polys_dist(np.vstack(A), *E(B)).min(), _polys_dist(np.vstack(B), *E(A)).min())
S = Scene(Style()); ms = []; xs = []
for lab, q in (("Ca", 2), ("Mg", 2), ("Fe", 3), ("O", -2)):
    m = Mol(); x = m.atom(lab, (0, 0)); x.charge = q; ms.append(m); xs.append(x)
mg = from_smiles("[Mg+2].[Cl-].[Cl-]"); ms.append(mg); xs.append(mg.atoms[0])
S.row(ms, gap=1.0); S.save("ion_text.png", dpi=300); S.check()
print("  " + ", ".join(f"{x.label}{S._textmark(x, 'chg')[0]} {white(S, x):.1f}" for x in xs))

print("== a label's box reaches its descenders: ink below the box bottom (pt)")
S = Scene(Style())
for lab in ("[M]", "(M)", "Q", "Py", "B(OH)2"):
    m = Mol(); a = m.atom("C", (0, 0)); x = m.atom(lab, (1, 0)); m.bond(a, x); S._prep_mol(m)
    lo = min(S.F.path(t, gx, gy, sz, it, bd).get_extents().y0 for g in x._g for t, gx, gy, sz, it, bd in g["runs"] if t.strip())
    print(f"  {lab:7} {min(g['box'][1] for g in x._g) - lo:+.1f}")

print("== a label typed round its atom reads away from a bond from one side; alone or on a bond up or down, as typed")
P = ("BocNH", "(EtO)2P(O)", "Cp2ZrCl", "MeNH")
S = Scene(Style()); got = [ends(l) for l in P]; lone = Mol(); et = lone.atom("EtOH", (0, 0))
up = Mol(); c = up.atom("C", (0, 0)); bn = up.attach(c, 90, "BocNH"); up.attach(c, 210); up.attach(c, 330)
S.row([g[0] for g in got] + [lone, up], gap=0.8); S.save("pivot_ends.png", dpi=300); S.check()
for l, (m, lft, rgt) in zip(P, got): print(f"  {l:11} left end {printed(S, lft):22} right end {printed(S, rgt)}")
print(f"  lone EtOH '{printed(S, et)}', BocNH on a bond down '{printed(S, bn)}'")

print("== from_smiles: a lone methyl left by a contraction goes into the label")
S = Scene(Style()); got = [from_smiles(x) for x in ("C[Mg]Br", "C[N+](=O)[O-]", "CC[Mg]Br")]
S.row(got, gap=0.8); S.save("smiles_methyl.png", dpi=300); S.check()
print("  " + "; ".join(f"{x}: {[a.label for a in m.atoms]} {len(m.bonds)} bonds" for x, m in zip(("C[Mg]Br", "C[N+](=O)[O-]", "CC[Mg]Br"), got)))
print("  a methyl the user labels stays:", [a.label for a in from_smiles("C[Mg]Br", labels={0: "CD3"}).atoms])
print("  only where the label reads back as the molecule (to_rdkit round trip):")
for x, kw in (("C[Mg]Br", {}), ("COS(=O)(=O)C(F)(F)F", {}), ("C[Si](C)(C)C", {}), ("C[N+](=O)[O-]", {}), ("CC#N", {"abbrev": True}), ("CC(=O)OC", {"abbrev": True}),
              ("CN(C)C", {"abbrev": True}), ("C[Sn](C)(C)C", {}), ("COC", {"abbrev": True})):
    m = from_smiles(x, **kw); print(f"    {x:20} {[a.label for a in m.atoms]} {len(m.bonds)} bonds, same: {Chem.MolToSmiles(to_rdkit(m)[0]) == Chem.MolToSmiles(Chem.MolFromSmiles(x))}")
