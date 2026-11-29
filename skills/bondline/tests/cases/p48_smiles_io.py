# SMILES and molfile chemistry read in and written back: isotopes (D, T, 13C, 15N, 18O) drawn as labels from SMILES
# and molfiles and read back by to_rdkit / to_molfile (an alias keeps its isotope); R# groups; a charged SUP group or
# alias (a sign its label writes is its charge), a SUP group's net charge (NO2, CO2-, SO3-); from_molfile's align= (a list too) and its 3D and 0D files, their
# atoms named by file index in any order; V3000 wedge, hash and either flags; a crossed (either) double bond; an N3
# label read as an azide, N2+ as a diazonium, a count on a label's own atom (C2H3) no single atom; no E/Z through a
# cumulated centre; hydrogen alone (H+, H-, H2); abbreviations (Boc and Cbz on N or O, a group before any smaller one
# inside it across the tables, MOM and THP by name, a name no table has a note); a zero-length wedge or hash.
import io, contextlib, math
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdDepictor, AllChem

def iso(smi):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smi))
def rd(m):                                  # to_rdkit's molecule with its wedges read as configurations
    r = to_rdkit(m)[0]; Chem.AssignChiralTypesFromBondDirs(r); Chem.AssignStereochemistry(r, cleanIt=True, force=True)
    return Chem.MolToSmiles(r)
def mblock(smi, v3=False):
    r = Chem.MolFromSmiles(smi); rdDepictor.Compute2DCoords(r); return Chem.MolToMolBlock(r, forceV3000=v3)
def sup(smi, inside, label):                # a molfile whose atoms `inside` are a contracted SUP group, as ChemDraw writes it
    r = Chem.MolFromSmiles(smi); rdDepictor.Compute2DCoords(r); g = Chem.CreateMolSubstanceGroup(r, "SUP"); g.SetProp("LABEL", label)
    for i in inside: g.AddAtomWithIdx(i)
    for b in r.GetBonds():
        if (b.GetBeginAtomIdx() in inside) != (b.GetEndAtomIdx() in inside): g.AddBondWithIdx(b.GetIdx())
    return Chem.MolToMolBlock(r)
def show(ms, name):                         # (a crash is printed, so the lines after it still run)
    S = Scene(Style())
    try: S.row(ms); print(S.save(name, dpi=200)); S.check()
    except Exception as e: print("drawing raised", type(e).__name__, e)
def cip(m):
    return sorted((a.name, v) for a, v in stereo_report(m, quiet=True)["atoms"].items())
def ez(m):
    return sorted((a.name, b.name, v) for (a, b), v in stereo_report(m, quiet=True)["bonds"].items())

print("== isotopes from SMILES: drawn as labels, read back by to_rdkit and to_molfile")
for smi in ("[2H][C@@H](O)C", "C[13C](=O)O", "[13CH3]C(=O)O", "CC[15NH2]", "[18OH2]", "[3H]C", "c1ccccc1O[13CH3]",
            "c1ccccc1[15N+](=O)[O-]", "[2H][C@@H](O)[13CH2][15NH2]"):
    m = from_smiles(smi, abbrev=True)
    print(f"  {smi}: {[a.label for a in m.atoms if a.drawn]} {hill(formula(m)[0])}, to_rdkit same {rd(m) == iso(smi)},"
          f" to_molfile same {Chem.MolToSmiles(Chem.MolFromMolBlock(to_molfile(m))) == iso(smi)}, R/S {cip(m)}")
print("  to_molfile(expand=False) same:", Chem.MolToSmiles(Chem.MolFromMolBlock(to_molfile(m, expand=False))) == iso(smi))
m = Mol(); c = m.atom("C", (0, 0)); m.attach(m.attach(c, 30), -30, "^{13}CO2H")
print("  a ^{13}CO2H label: to_molfile", Chem.MolToSmiles(Chem.MolFromMolBlock(to_molfile(m))), "and expand=False read back",
      [a.label for a in from_molfile(to_molfile(m, expand=False)).atoms if a.drawn])
show([from_smiles("[2H][C@@H](O)C"), from_smiles("C[13C](=O)O")], "iso_smiles.png")
print("== an isotope label from SMILES leads with its superscript (up and to the left of the atom): no bond leaves through it,"
      " no wedge or hash runs into it, and a ring atom's stands outside the ring")
ms = []
for smi in ("[13CH3][C@H](O)CC", "[13CH3][C@@H](O)CC", "C[C@H](N)[13C](=O)O", "c1cc[13cH]cc1", "Cc1cc[13cH]cc1", "C[18OH]"):
    m = from_smiles(smi); ms.append(m); ups = [a for a in m.atoms if a.drawn and a.label.startswith("^")]
    hid = [round(ang(n.xy - a.xy)) % 360 for a in ups for n in m.nbrs(a) if 110 < ang(n.xy - a.xy) % 360 < 190]
    ring = [m.ring_of(m.find(a, m.nbrs(a)[0])) for a in ups if len(m.nbrs(a)) == 2]
    out = [bool(dirv(150) @ (sum(x.xy for x in r) / len(r) - a.xy) < 0) for a, r in zip(ups, ring) if r]
    print(f"  {smi}: bonds leaving through a superscript {hid}, marks {[(b.a.name, b.b.name, b.style) for b in m.bonds if b.style != 'plain']},"
          f" R/S {cip(m)}" + (f", superscript outside the ring {out}" if out else ""))
show(ms, "iso_bonds.png")
print("  a quaternary 13C, two isotope labels side by side, a bond past a superscript: turned until each bond shows, labels apart")
ms = [from_smiles(s) for s in ("C[13C](C)(C)O", "C[13C](C)(C)C", "CC[13C](C)(O)CC", "[13CH3][13CH2]O", "[13CH3][13C](=O)O")]
show(ms, "iso_bonds2.png")
for m in ms:                                # (the drawn length of each bond at a superscript-led label, pt)
    print("  ", [a.label for a in m.atoms if a.drawn], "bonds at a superscript (pt):", sorted(round(math.dist(*b._prims[0][1][:2]), 1)
          for b in m.bonds if b.a.label.startswith("^") or b.b.label.startswith("^")))

print("== isotopes and R# groups from a molfile (M  ISO, M  RGP)")
m = from_molfile(mblock("[2H]C[13CH]=O"))
print("  labels", [a.label for a in m.atoms if a.drawn], "to_molfile back", Chem.MolToSmiles(Chem.MolFromMolBlock(to_molfile(m))))
show([m], "iso_molfile.png")
rg = ("\n  hand\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n"
      "   -0.7145    0.4125    0.0000 R#  0  0  0  0  0  0  0  0  0  0  0  0\n"
      "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
      "    0.0000   -0.8250    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
      "    0.7145    0.4125    0.0000 R#  0  0  0  0  0  0  0  0  0  0  0  0\n"
      "  1  2  1  0\n  2  3  2  0\n  2  4  1  0\nM  RGP  2   1   1   4   2\nM  END\n")
print("  R# atoms:", [a.label for a in from_molfile(rg).atoms if a.drawn])

print("== D and T in labels: label_formula, label_mol, and a centre made chiral by CD3 against CH3")
print("  ", {lab: hill(label_formula(lab)) for lab in ("CD3", "T", "CDCl3", "Tol")},
      {lab: label_mol(lab) and Chem.MolToSmiles(label_mol(lab)) for lab in ("CD3", "OD", "CO2D")})
m = Mol(); c = m.atom("C", (0, 0)); o = m.attach(c, 90, "OH"); m.attach(c, 210, "CD3"); m.attach(c, 330); m.stereo(c, o, "wedge")
print("  CD3/CH3/OH centre:", list(stereo_report(m, quiet=True)["atoms"].values()), "(S)")

print("== V3000 stereo flags: CFG=1 wedge, CFG=3 hash, CFG=2 either")
for v3 in (False, True):
    m = from_molfile(mblock("C[C@H](O)CC[C@@H](C)O", v3))
    print("  V3000" if v3 else "  V2000", sorted((b.a.name, b.b.name, b.style) for b in m.bonds if b.style != "plain"), cip(m))
m = from_molfile(mblock("CC=CC", True))
print("  V3000 CFG=2 double bond:", [(b.a.name, b.b.name, b.style) for b in m.bonds if b.style != "plain"], "E/Z", ez(m))

print("== a crossed (either) V2000 double bond: a wavy bond, no E/Z, written back as unknown")
m = from_molfile(mblock("CC=CC"))
print("  ", [(b.a.name, b.b.name, b.style) for b in m.bonds if b.style != "plain"], "E/Z", ez(m),
      "to_molfile back", Chem.MolToSmiles(Chem.MolFromMolBlock(to_molfile(m))))

print("== an N3 label is an azide, N2 with + a diazonium")
for labs in (("N3", "NHBoc", "Me"), ("N3", "NHMe", "Me")):
    m = Mol(); c = m.atom("C", (0, 0)); xs = [m.attach(c, a_, l) for a_, l in zip((90, 210, 330), labs)]; m.stereo(c, xs[0], "wedge")
    print("  ", labs, list(stereo_report(m, quiet=True)["atoms"].values()), "(S)")
for lab, q in (("N3", 0), ("N2", 1)):
    m = Mol(); c = m.atom("C", (0, 0)); r = m.attach(c, 30); x = m.attach(r, -30, lab); x.charge = q
    print(f"   {lab} {q:+d}: to_rdkit {Chem.MolToSmiles(to_rdkit(m)[0])}, to_molfile {Chem.MolToSmiles(Chem.MolFromMolBlock(to_molfile(m)))},"
          f" expand=False and back {[(a.label, a.charge) for a in from_molfile(to_molfile(m, expand=False)).atoms if a.drawn]}")
tr = {}                                     # a count on the label's own atom: no single atom (1.1.0: CH3, NH2, OH)
for lab in ("C2H3", "N2H3", "O2H"):
    m = Mol(); c = m.atom("C", (0, 0)); m.attach(m.attach(c, 30), -30, lab); tr[lab] = Chem.MolToSmiles(to_rdkit(m)[0])
print("   to_rdkit of C2H3, N2H3, O2H on a chain:", tr)

print("== stereo_report: no E/Z through a cumulated centre, or from the atoms a label stands for")
for smi in ("CC=C=CC", "O=C=Cc1ccccc1", "O=C=Nc1ccccc1", "C1CCC(CC1)N=C=NC1CCCCC1", "CC=C=C=CC", "CCN=[N+]=[N-]", "C/C=C/C=C=O",
            "CCC=S=O"):                 # (a sulfine drawn with its S straight: nothing to read)
    print(f"  {smi}: {ez(from_smiles(smi))}")
m = Mol(); a = m.atom("C", (0, 0), name=0); b = m.attach(a, 30, name=1); c = m.attach(b, None, order=2, name=2)
m.attach(m.attach(c, None, order=2, name=3), None, name=4)
print("  an allene drawn bent:", ez(m))
for lab in ("NOH", "CHMe"):
    m = Mol(); c = m.atom("C", (0, 0), name=0); m.attach(c, 210, name=1); m.attach(c, 330, "Ph", name=2); m.attach(c, 90, lab, order=2, name=3)
    print(f"  C={lab} as a label:", ez(m))
for oa in (-30, 90):                         # a sulfine's S is bent: its E/Z stands
    m = Mol(); c1 = m.atom("C", (0, 0), name=1); c3 = m.attach(m.attach(c1, 30, name=2), -30, name=3)
    s = m.atom("S", c3.xy + dirv(30), name=4); m.bond(c3, s, 2); m.bond(s, m.atom("O", s.xy + dirv(oa), name=5), 2)
    print(f"  CH3CH2CH=S=O, O at {oa} deg:", ez(m))

print("== hydrogen alone (H+, H-, H2): laid out at finite coordinates and drawn")
hs = [from_smiles(s) for s in ("[H+]", "[H-]", "[H][H]")]
print("  ", [[tuple(round(float(v), 2) for v in a.xy) for a in m.atoms] for m in hs])
show(hs, "hydrogen.png")

print("== abbrev: NHBoc, Boc, NHCbz on N or O (CO2tBu, CO2Bn on C); a group before a smaller one inside it (Bn before Ph, and"
      " a listed MOM, PMB or PMP before OMe), CO2Me before OBz (the ring stays drawn); MOM, THP by name; unknown names")
for smi, ab in (("CC(C)(C)OC(=O)N1CCCC1", True), ("CC(C)(C)OC(=O)NCCO", True), ("O=C(OCc1ccccc1)N1CCCC1C(=O)O", True),
                ("CCC(=O)OCc1ccccc1", True), ("CCC(=O)OC(C)(C)C", True),
                ("CC(C)(C)OC(=O)CC(=O)C", ["Boc"]), ("C=CCOC(=O)OC(C)(C)C", ["Boc"]), ("OC(c1ccccc1)Cc1ccccc1", ["Ph", "Bn"]),
                ("COC(=O)c1ccccc1", True), ("COCn1ccnc1", ["MOM"]), ("C1CCOC(C1)n1cccn1", ["THP"]), ("COCOc1ccccc1", ["OMe", "MOM"]),
                ("COc1ccc(COC2CCCCC2)cc1", ["OMe", "PMB"]), ("COc1ccc(cc1)C(=O)O", ["OMe", "PMP"])):
    print(f"  {smi} {ab}: {sorted(a.label for a in from_smiles(smi, abbrev=ab).atoms if a.drawn)}")
for ab in (["OMe", "CHO"], "OMe"):          # a name no table has: a note (its list of names cut here), the rest as asked
    out = io.StringIO()
    try:
        with contextlib.redirect_stdout(out): m = from_smiles("COc1ccc(C=O)cc1", abbrev=ab)
        print("  ", ab, out.getvalue().split(";")[0], "->", sorted(a.label for a in m.atoms if a.drawn))
    except ValueError as e: print("  ", ab, "ValueError:", str(e).split(";")[0])

print("== a radical keeps its H's in to_rdkit and to_molfile: C[CH2] is no [C]C, a CH2 label with a radical no bare C")
for smi in ("C[CH2]", "c1ccccc1[CH2]", "[CH3]", "C[C@H](O)[CH2]"):
    m = from_smiles(smi)
    print(f"   {smi}: to_rdkit {Chem.MolToSmiles(to_rdkit(m)[0])}, to_molfile {Chem.MolToSmiles(Chem.MolFromMolBlock(to_molfile(m)))}, R/S {cip(m)}")
m = Mol(); c = m.atom("C", (0, 0)); x = m.attach(m.attach(c, 30), -30, "CH2"); x.radical = True
print("   a CH2 label with a radical:", Chem.MolToSmiles(to_rdkit(m)[0]))

print("== a charged label written to a molfile (a SUP group, or an alias) comes back with its charge: NMe3+, PPh3+; a SUP"
      " group's net charge, wherever its atoms hold it; a sign the label writes (NMe3+, SO3-) read as its charge")
for lab in ("NMe3", "PPh3"):
    m = Mol(); c = m.atom("C", (0, 0)); x = m.attach(m.attach(c, 30), -30, lab); x.charge = 1
    print(f"   {lab}+:", [[(a.label, a.charge) for a in from_molfile(to_molfile(m, expand=ex)).atoms if a.drawn] for ex in (True, False)])
for smi, inside, lab in (("c1ccccc1[N+](=O)[O-]", (6, 7, 8), "NO2"), ("c1ccccc1C(=O)[O-]", (6, 7, 8), "CO2"),
                         ("c1ccccc1S(=O)(=O)[O-]", (6, 7, 8, 9), "SO3")):
    print(f"   SUP {lab} over {smi}:", [(a.label, a.charge) for a in from_molfile(sup(smi, inside, lab)).atoms if a.drawn])
r = Chem.MolFromSmiles("CC[N+](C)(C)C"); rdDepictor.Compute2DCoords(r); r.GetAtomWithIdx(2).SetProp("molFileAlias", "NMe3+")
r = Chem.RWMol(r); [r.RemoveAtom(i) for i in (5, 4, 3)]   # a label that writes its sign: the sign is its charge, once
for nm, mb in (("alias NMe3+ on N+", Chem.MolToMolBlock(r)), ("SUP SO3- over a sulfonate", sup("c1ccccc1S(=O)(=O)[O-]", (6, 7, 8, 9), "SO3-"))):
    m = from_molfile(mb); print(f"   {nm}:", [(a.label, a.charge) for a in m.atoms if a.drawn], "formula charge", formula(m)[1])
m = from_molfile(Chem.MolToMolBlock(r), labels={2: "NMe3+"})   # the user's own label keeps its sign as text, no charge mark too
print("   labels={2: 'NMe3+'} on N+:", [(a.label, a.charge) for a in m.atoms if a.drawn])
for smi, text in (("[Fe+2]", "Fe2+"), ("[Mg+2].[Cl-].[Cl-]", "Mg2+")):   # a count before the sign: the file's own charge stands
    f = Chem.MolFromSmiles(smi); rdDepictor.Compute2DCoords(f); f.GetAtomWithIdx(0).SetProp("molFileAlias", text)
    m = from_molfile(Chem.MolToMolBlock(f)); print(f"   alias {text} on {smi}:", [(a.label, a.charge) for a in m.atoms if a.drawn], "formula charge", formula(m)[1])

print("== from_molfile align=(i, j, deg, k), as from_smiles: atom k on the left of i->j; a list as a tuple; an atom it lacks is named")
mb = mblock("CC(=O)CC[C@H](C)O")
for f, al in [(from_molfile, al) for al in ((1, 3, 0, 2), (1, 3, 0, 4), (3, 1, 90, 2), [3, 1, 90, 2], (0, 99, 0))] + [(from_smiles, [3, 1, 90, 2])]:
    try: m = f(mb if f is from_molfile else "CC(=O)CC[C@H](C)O", align=al); P = {a.name: a.xy for a in m.atoms}
    except Exception as e: print("  ", f.__name__, al, type(e).__name__ + ":", e); continue
    print("  ", f.__name__, al, "i->j at", round(float(ang(P[al[1]] - P[al[0]]))) % 360, "k on the left",
          bool(cross(dirv(al[2]), P[al[3]] - P[al[0]]) > 0), cip(m))

print("== a 3D molfile (an SDF conformer, H's and all) and a 0D one (every atom at 0, a hash flag, parity 1): laid out afresh")
r = Chem.AddHs(Chem.MolFromSmiles("CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O")); AllChem.EmbedMolecule(r, randomSeed=7)
z = ("\n  hand\n\n  5  4  0  0  0  0  0  0  0  0999 V2000\n" + "".join(f"    0.0000    0.0000    0.0000 {e}   0  0  {p}  0  0  0  0  0  0  0"
     "  0  0\n" for e, p in zip("CCOCC", (0, 1, 0, 0, 0))) + "  2  1  1  6\n  2  3  1  0\n  2  4  1  0\n  4  5  1  0\nM  END\n")
ms = [from_molfile(Chem.MolToMolBlock(r)), from_molfile(z)]
print("  ", [(len(m.atoms), cip(m)) for m in ms])
show(ms, "molfile_3d_0d.png")
hs = [a.GetIdx() for a in r.GetAtoms() if a.GetAtomicNum() == 1]   # the same files listed out of SMILES order: each drawn
r3 = Chem.RenumberAtoms(r, hs + [a.GetIdx() for a in r.GetAtoms() if a.GetAtomicNum() > 1][::-1])   # atom is named by
z2 = ("\n  hand\n\n  5  4  0  0  0  0  0  0  0  0999 V2000\n" + "".join(f"    0.0000    0.0000    0.0000 {e}   0  0  {p}  0  0  0  0  0  0  0"
      "  0  0\n" for e, p in zip("COCCC", (0, 0, 0, 1, 0))) + "  4  5  1  0\n  4  2  1  0\n  4  3  1  0\n  3  1  1  0\nM  END\n")   # its file
for nm, mb in (("3D, its H's first and the rest reversed", Chem.MolToMolBlock(r3)), ("0D, CH3 O CH2 CH CH3", z2)):   # index
    f = Chem.MolFromMolBlock(mb, removeHs=False); Chem.AssignAtomChiralTagsFromMolParity(f) if "0D" in nm else None
    from rdkit.Chem import rdCIPLabeler; rdCIPLabeler.AssignCIPLabels(f)
    with contextlib.redirect_stdout(io.StringIO()): m = from_molfile(mb)
    print(f"   {nm}: drawn labels {[(a.name, a.label) for a in m.atoms if a.drawn]}, R/S {cip(m)}, the file's own R/S",
          sorted((a.GetIdx(), a.GetProp("_CIPCode")) for a in f.GetAtoms() if a.HasProp("_CIPCode")))
for sty in ("hash", "wedge"):               # two atoms at one point (a file's unplaced atom): drawn, and check() names it
    m = Mol(); c = m.atom("C", (0, 0)); m.attach(c, 30); m.bond(c, m.atom("O", (0, 0)), 1, sty); S = Scene(Style())
    try: S.row([m]); S.save(f"zero_{sty}.png", dpi=100); print(f"   a zero-length {sty}: saved; check() names it",
                                                                 any("length 0.00 BU" in l for l in S.check(quiet=True)))
    except Exception as e: print(f"   a zero-length {sty}: drawing raised", type(e).__name__, e)
