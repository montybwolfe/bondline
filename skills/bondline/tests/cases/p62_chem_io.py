# Chemistry in and out (the 1.1.1 audit's chem-io group): a carbene's or nitrene's non-bonding electrons through
# from_smiles, from_molfile (2D), to_rdkit, to_molfile (expand True and False), copy() and bond(); add()'s advice;
# deloc() rings in the export and in stereo_report(); typed isotope and ion labels in formula() and to_rdkit(); the
# crossed double bond of a 2D molfile; group labels that exported as *; an unbonded SUP group in a 3D or 0D molfile.
# One line per fix, which changes if the fix is undone.
import io, contextlib
from bondline import *
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")
smi = lambda m: Chem.MolToSmiles(to_rdkit(m)[0])
back = lambda mb: (lambda r: Chem.MolToSmiles(r) if r is not None else None)(Chem.MolFromMolBlock(mb))
def quiet(f, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()): return f(*a, **k)
CB = ["[CH2]", "ClC(Cl)=[C]", "c1ccccc1[N]", "CN1C=CN(C)[C]1", "[CH-]"]

print("== a carbene's or nitrene's pairs: to_molfile(expand=False) writes them, RDKit reads the file back as written")
print("  ", [back(to_molfile(from_smiles(s), expand=False)) for s in CB])
print("== from_molfile (2D) reads them as from_smiles does: drawn pairs, formula and export unchanged by the round trip")
print("  ", [(hill(formula(m)[0]), smi(m), sum(len(a.lps) for a in m.atoms))
             for m in (quiet(from_molfile, to_molfile(from_smiles(s))) for s in CB)])
c13 = quiet(from_molfile, to_molfile(from_smiles("Cl[13C]Cl")))
print("   a 13C carbene too:", smi(c13), sum(len(a.lps) for a in c13.atoms))
print("== copy() keeps a carbene's own pairs (the next step's carbene is still one); a pair drawn with lp() is the step's")
ac = from_smiles("CC(=O)[O-]"); [a for a in ac.atoms if a.charge][0].add_lps(3)
print("   copies:", [(hill(formula(m)[0]), smi(m)) for m in (from_smiles(s).copy() for s in CB)],
      "| acetate's drawn pairs after copy():", sum(len(a.lps) for a in ac.copy().atoms))
print("== bond() trims them when a bond uses them: cyclopropanation, aziridination, an NHC adding to C=O")
out = []
for s, p in (("Cl[C]Cl", "C=C"), ("c1ccccc1[N]", "C=C"), ("CN1C=CN(C)[C]1", "C=O"), ("C[CH]", "C=C")):
    m = from_smiles(s); m.merge(from_smiles(p, at=(5, 0))); x = m.copy(); c = next(a for a in x.atoms if a.lps)
    A, B = [a for a in x.atoms if a.xy[0] > 3.5][:2]
    if p == "C=C": x.find(A, B).order = 1; x.bond(c, A); x.bond(c, B)
    else: x.bond(c, A)
    out.append((s, len(c.lps), smi(x)))
print("  ", out)
S1 = Scene(Style()); cc = from_smiles("Cl[C]Cl"); S1.row([cc]); S2 = Scene(Style())
try: S2.row([cc])
except ValueError as e: print("== add() of a Mol another Scene holds advises a copy that keeps its pairs:", "keep_lps=True" in str(e))

print("== deloc() rings export their pi system (a Kekule form; the charge on an atom without a double bond)")
bz = Mol(); bz.deloc(bz.ring(6)); cp = Mol(); cp.deloc(cp.ring(5), -1); tr = Mol(); tr.deloc(tr.ring(7), 1)
nap = Mol(); r1 = nap.ring(6); r2 = nap.ring_fuse(r1[0], r1[1]); nap.deloc(r1); nap.deloc([r1[1]] + r2 + [r1[0]])
an = Mol(); ra = an.ring(6, kekule=True); an.attach(ra[0], label="OMe"); an.deloc(ra)
print("   to_rdkit:", [smi(m) for m in (bz, cp, tr, nap, an)], "| to_molfile:", back(to_molfile(nap)),
      "| expand=False:", back(to_molfile(cp, expand=False)))
ph = from_smiles("O[C@@H](c1ccccc1)C(C)(C)C"); ring = [a for a in ph.atoms if a.name in (2, 3, 4, 5, 6, 7)]
cip = lambda m: list(quiet(stereo_report, m)["atoms"].values())
r0 = cip(ph); ph.deloc(ring); print("   stereo_report, (R)-alcohol before and after its phenyl gets the circle:", r0, cip(ph))
def ring(n, labels={}, q=0, start=0, me=()):
    m = Mol(); r = m.ring(n)
    for i, l in labels.items(): r[i].label = l
    for i in me: m.attach(r[i], label="Me")
    m.deloc(r[start:] + r[:start], q); return m
def indenyl(six_first):
    m = Mol(); r1 = m.ring(6); r2 = m.ring_fuse(r1[0], r1[1], 5); five = [r1[1]] + r2 + [r1[0]]
    for s_, q_ in ([(r1, 0), (five, -1)] if six_first else [(five, -1), (r1, 0)]): m.deloc(s_, q_)
    return m
cr = [("indenyl-, 6-ring first", indenyl(True)), ("5-ring first", indenyl(False)),
      ("pyrylium from O", ring(6, {0: "O"}, 1)), ("from C4", ring(6, {0: "O"}, 1, 3)),
      ("imidazolium", ring(5, {0: "N", 2: "N"}, 1, 0, (0, 2))), ("pyrrolide from C3", ring(5, {0: "N"}, -1, 3)),
      ("COT2-", ring(8, {}, -2))]
print("   charged rings (charge sites chosen with the Kekule form, after every ring):",
      " | ".join(f"{t} {smi(m)} {back(to_molfile(m))}" for t, m in cr))

print("== typed isotope and ion labels: formula() and to_rdkit() read what the label draws")
print("   2H, 3H:", [dict(label_formula(l)) for l in ("2H", "3H")], "| arrow text 2H2O:", formulas_in("-2H2O"),
      "| Ca2+, SO42-:", [dict(formula(Mol().atom(l).mol)[0]) for l in ("Ca2+", "SO42-")])
print("   lone radicals:", [smi(from_smiles(s)) for s in ("[O]", "[S]", "[N]")],
      "| ions typed with their sign:", [smi(Mol().atom(l).mol) for l in ("OH-", "SH-", "NH2-", "BH4-", "OMe-", "Cl-")])
print("   a sign typed in markup with an ASCII hyphen:", [smi(Mol().atom(l).mol) for l in ("OH^{-}", "Cl^{-}")])

print("== group labels exported, not *: t-Bu, Ot-Bu, i-Pr, SiH3, SiH2, (CF3CH2O)2P(O), Me2PO (stored P(O)Me2)")
out = []
for lab in ("t-Bu", "Ot-Bu", "i-Pr", "SiH3", "SiH2", "(CF3CH2O)2P(O)", "Me2PO"):
    m = Mol(); a = m.attach(m.atom("C", (0, 0)), 0, lab)
    if lab == "SiH2": m.attach(a, 0, "Me")
    out.append(f"{a.label} {smi(m)} {back(to_molfile(m))}")
print("  ", " | ".join(out))

print("== a 2D molfile's crossed double bond: the wavy bond made in place, the file's layout kept (gem pair not swung)")
def either(s):
    rm = Chem.MolFromSmiles(s); AllChem.Compute2DCoords(rm); mb = Chem.MolToMolBlock(rm, kekulize=True).splitlines()
    na, nb = int(mb[3][:3]), int(mb[3][3:6])
    for k in range(4 + na, 4 + na + nb):
        if int(mb[k][6:9]) == 2: mb[k] = mb[k][:9] + "  3" + mb[k][12:]; break
    return from_molfile("\n".join(mb) + "\n")
S = Scene(Style()); ms = [either(s) for s in ("C1CCCCC1(C)C=CC", "C1CCCCC1(OC)C=CC(=O)OC")]
for m in ms:
    c = next(a for a in m.atoms if len(m.nbrs(a)) == 4); ts = sorted(ang(n.xy - c.xy) % 360 for n in m.nbrs(c))
    print("   bonds at the ring carbon:", sorted(round((ts[(k + 1) % 4] - ts[k]) % 360) for k in range(4)), "deg apart | wavy:",
          [(b.a.name, b.b.name) for b in m.bonds if b.style == "wavy"])
S.row(ms, gap=1.5); S.save("either_gem.png"); S.check()

print("== a 3D or 0D molfile: an unbonded SUP group (TfOH) set beside the structure, not 4 BU out")
S = Scene(Style()); got = []
for mode in ("3D", "0D"):
    with rdBase.BlockLogs():
        rm = Chem.MolFromSmiles("c1ccccc1.OS(=O)(=O)C(F)(F)F"); AllChem.Compute2DCoords(rm)
        sg = Chem.CreateMolSubstanceGroup(rm, "SUP"); sg.SetProp("LABEL", "TfOH")
        for k in range(6, rm.GetNumAtoms()): sg.AddAtomWithIdx(k)
        cf = rm.GetConformer()
        for k in range(rm.GetNumAtoms()):
            p = cf.GetAtomPosition(k); cf.SetAtomPosition(k, (0, 0, 0) if mode == "0D" else (p.x, p.y, 0.3 * (k % 3)))
        tf = quiet(from_molfile, Chem.MolToMolBlock(rm))
    got.append(round(float(norm(tf[6].xy - np.mean([a.xy for a in tf.atoms if a.name < 6], 0))), 2))
    if mode == "3D": S.row([tf])
print("   TfOH label from the benzene centre (BU):", got); S.save("tfoh_3d.png"); S.check()

print("== an isotope-labelled nitrene keeps both its pairs when its bond is made; a ring charge from SMILES (on an atom)")
print("   is kept by the Kekule form; an N+ is chosen before S+ or O+, from any start atom")
print("   c1ccccc1[15N]:", [(sum(len(a.lps) for a in m.atoms), smi(m)) for m in (from_smiles("c1ccccc1[15N]"),)])
def deloc_all(m):
    rings = []
    for b in m.bonds:
        rr = m.ring_of(b)
        if rr and set(rr) not in [set(x) for x in rings]: rings.append(list(rr))
    for rr in rings:
        seq = [rr[0]]
        while len(seq) < len(rr): seq.append([n for n in m.nbrs(seq[-1]) if n in rr and n not in seq][0])
        m.deloc(seq)
    return m
print("   from SMILES, then deloc():", [smi(deloc_all(quiet(from_smiles, s))) for s in ("C[n+]1ccsc1", "[cH+]1cccccc1", "c1cc[n-]c1")])
print("   thiazolium, deloc(ring, +1) from each start:", sorted({smi(ring(5, {0: "N", 3: "S"}, 1, k, (0,))) for k in range(5)}))

print("== a carbene's pair given to a dative bond (join(donor, acceptor, style='dative')): drawn as the arrow, not beside it")
pdof = lambda m: next(a for a in m.atoms if a.label == "Pd")
def nhc_pd(style):
    m = from_smiles("CN1C=CN(C)[C]1"); pd = Mol(); P = pd.atom("Pd", (4, 0))
    for t in (0, 90, -90): pd.attach(P, t, "Cl")
    P.charge = -1; m.merge(pd); m.dock(P, m[6], 0); x = m.copy(); x.join(x[6], pdof(x), style=style); return x
for st in ("dative", "plain"):
    x = nhc_pd(st); print(f"   NHC->PdCl3- {st}: pairs on C2", len(x[6].lps), smi(x), hill(formula(x)[0]))
x = nhc_pd("plain"); x.bond(x[6], pdof(x), style="dative"); print("   a plain bond restyled dative:", smi(x), hill(formula(x)[0]))
n = from_smiles("C[N]"); M = n.atom("Rh", (3, 0)); n.join(n[1], M, style="dative"); print("   nitrene->Rh:", len(n[1].lps), smi(n))

print("== hypervalent P and S labels and a label's own charge exported, not *: P and S take valence 5 and 4 or 6 where the")
print("   bonds fill it exactly; a negative charge on an end O (CO2, SO3) or on B (BF3); P(OEt)2=O (its H unwritten) stays *")
out = []
for lab, o in (("PPh3", 2), ("Ph3P", 2), ("SMe2", 2), ("SF5", 1), ("P(OEt)2", 2), ("SMe2", 1)):
    m = Mol(); P = m.atom(lab, (0, 0)); m.attach(P, 0, "O" if o == 2 else "C", o); out.append(f"{lab} {smi(m)}")
for lab in ("CO2", "SO3", "BF3", "B(OH)3"):
    m = Mol(); a = m.atom(lab, (1, 0)); a.charge = -1; m.attach(a, 180, "C"); out.append(f"{lab}- {smi(m)} {back(to_molfile(m))}")
ox = Mol(); r = ox.ring(4, (0, 0), rot=45, labels={0: "PPh3"}); r[3].label = "O"; ox.attach(r[2], None, "Ph")
print("  ", " | ".join(out), "| oxaphosphetane:", smi(ox), hill(formula(ox)[0]))

print("== a neutral odd deloc() ring's left-out carbon exports as a radical: a sandwich's Cp is C5H5, as formula() counts")
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
fc = Mol(); fc.sandwich("Fe", n=5); mc = Mol(); r = mc.ring(5); mc.attach(r[0], label="Me"); mc.deloc(r)
print("   ferrocene:", hill(formula(fc)[0]), smi(fc), CalcMolFormula(to_rdkit(fc)[0]), back(to_molfile(fc, expand=False)),
      "| MeCp:", hill(formula(mc)[0]), smi(mc), "| indenyl- unchanged:", smi(indenyl(True)))

print("== a 2D molfile's crossed exocyclic double bond: the wavy bond on the chain side, not on a ring bond")
m = either("C1CCC(=CC)CC1C"); print("   C1CCC(=CC)CC1C wavy:", [(b.a.name, b.b.name) for b in m.bonds if b.style == "wavy"])
