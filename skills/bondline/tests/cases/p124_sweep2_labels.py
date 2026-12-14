# Sweep 2, s2-labels (labels a chemist types). Each label is exported three ways (to_rdkit, to_molfile, save_cdxml read
# back with RDKit's ChemDraw reader) and checked with formula() against the intended SMILES. New readings: protecting
# groups (NHZ, N(Cbz)2, OTroc, CH2OSEM), reagents (iPr2NLi, P(o-tol)3, PtBu3, 9-BBN, Pd(OAc)2, Ag2O), lone carbonyls and
# condensed molecules (Me2CO, PhCHO, Ph3PO, Me2SO, H2O2, N2H4, Et3SiH, TMSN3), functional groups typed either way
# (NO, ONO, BF3K, C2F5, C(O)H, S(O)2Me, CF3CO, HF2C, HMe2Si, H5C2), substituted aryls with locants (4-MeOC6H4,
# 3,5-(CF3)2C6H3, 2-Py, 2-Th), a sulfinate SO2-, a sign typed first (-O2C, +H3N), mass numbers inside a label (CO^{18}OH,
# 13CO2H, N^{13}C typed leftwards), HO and H2N radicals in the CDXML, a halenium Br+. Drawn: CH=CH2 on the left reads
# H2C=CH (was H2C=HC), CH3CONH typed leftwards keeps its NH (was H3COCHN), locant names stay as typed (2-Py was read as
# a 2- charge, 3,5-(CF3)2C6H3 had a subscript 5 and was reversed), a salt's HCl sits on the line after the cation.
from bondline import *
from rdkit import Chem, RDLogger
from rdkit.Chem import rdChemDraw
from collections import Counter
import io, contextlib
RDLogger.DisableLog("rdApp.*")

def can(x):
    return ".".join(sorted(Chem.MolToSmiles(Chem.RemoveHs(x)).split("."))) if x is not None else "NONE"
def cdx(m):
    S = Scene(Style()); S.row([m])
    with contextlib.redirect_stderr(io.StringIO()): ms = rdChemDraw.MolsFromChemDrawBlock(S.save_cdxml())
    return ".".join(sorted(can(x) for x in ms)) if ms else "EMPTY"
def flags(m, smi):
    ref = can(Chem.MolFromSmiles(smi)); fc, fq = formula(m); rm = Chem.AddHs(Chem.MolFromSmiles(smi))
    rc = Counter({(1, 2): "D", (1, 3): "T"}.get((a.GetAtomicNum(), a.GetIsotope()), a.GetSymbol()) for a in rm.GetAtoms())
    ok = [can(to_rdkit(m)[0]) == ref, can(Chem.MolFromMolBlock(to_molfile(m))) == ref, cdx(m) == ref,
          +fc == +rc and fq == Chem.GetFormalCharge(rm)]
    return "".join("yn"[not o] for o in ok)
def run(title, items, make):
    bad = []
    for lab, smi in items:
        m, a = make(lab); f = flags(m, smi)
        if f != "yyyy": bad.append(f"{lab}:{f}:{can(to_rdkit(m)[0])}")
    print(f"== {title}: {len(items)} labels, rdkit/molfile/cdxml/formula() off for {len(bad)}", *bad)
def right(lab):
    m = Mol(); a = m.attach(m.atom("C", (0, 0)), 0, lab); return m, a
def left(lab):
    m = Mol(); a = m.attach(m.atom("C", (0, 0)), 180, lab); return m, a
def lone(lab):
    m = Mol(); a = m.atom(lab, (0, 0)); return m, a

TS, CBZ = "S(=O)(=O)c1ccc(C)cc1", "C(=O)OCc1ccccc1"
run("bonded, typed rightwards", [
    ("NHZ", "CN" + CBZ), ("N(Cbz)2", "CN(" + CBZ + ")" + CBZ), ("OTroc", "COC(=O)OCC(Cl)(Cl)Cl"), ("CH2OSEM", "CCOCOCC[Si](C)(C)C"),
    ("NHFmoc", "CNC(=O)OCC1c2ccccc2-c2ccccc21"), ("CH2OTBDPS", "CCO[Si](c1ccccc1)(c1ccccc1)C(C)(C)C"), ("NMeTs", "CN(C)" + TS),
    ("NO", "CN=O"), ("ONO", "CON=O"), ("BF3K", "C[B-](F)(F)F.[K+]"), ("C2F5", "CC(F)(F)C(F)(F)F"), ("C(O)H", "CC=O"),
    ("C(=O)H", "CC=O"), ("S(O)2Me", "CS(C)(=O)=O"), ("BPin", "CB1OC(C)(C)C(C)(C)O1"), ("B(MIDA)", "C[B-]12OC(=O)C[N+]1(C)CC(=O)O2"),
    ("9-BBN", "CB1C2CCCC1CCC2"), ("PtBu2", "CP(C(C)(C)C)C(C)(C)C"), ("P(o-tol)2", "Cc1ccccc1P(C)c1ccccc1C"), ("SO2-", "CS(=O)[O-]"),
    ("13CO2H", "C[13C](=O)O"), ("15NO2", "C[15N+](=O)[O-]"), ("^{13}CN", "C[13C]#N"), ("C^{15}N", "CC#[15N]"),
    ("CO^{18}OH", "CC(=O)[18OH]"), ("13CO2Me", "CO[13C](C)=O")], right)
print("== a label's chain double bond lies trans in both files, as written (the CDXML had CH=CHCO2Me cis)")
for lab in ("CH=CHPh", "CH=NOMe", "CH=CHCO2Me", "CH=NNHTs"):
    m, a = right(lab); print(f"  {lab}: {can(to_rdkit(m)[0])} | {can(Chem.MolFromMolBlock(to_molfile(m)))} | {cdx(m)}")
run("bonded, typed leftwards", [
    ("H2NC(O)", "CC(N)=O"), ("Me2NC(O)", "CC(=O)N(C)C"), ("O=C=N", "CN=C=O"), ("S=C=N", "CN=C=S"), ("ON", "CN=O"),
    ("O2NO", "CO[N+](=O)[O-]"), ("HC(O)", "CC=O"), ("MeC(O)", "CC(C)=O"), ("CH3CO", "CC(C)=O"), ("CF3CO", "CC(=O)C(F)(F)F"),
    ("C2H5", "CCC"), ("H5C2", "CCC"), ("CF3CH2", "CCC(F)(F)F"), ("HF2C", "CC(F)F"), ("HF2CO", "COC(F)F"), ("KF3B", "C[B-](F)(F)F.[K+]"),
    ("HMe2Si", "C[SiH](C)C"), ("tBu2P", "CP(C(C)(C)C)C(C)(C)C"), ("(o-tol)2P", "Cc1ccccc1P(C)c1ccccc1C"), ("iPr2N", "CC(C)N(C)C(C)C"),
    ("−O3S", "CS(=O)(=O)[O-]"), ("−O", "C[O-]"), ("+H3N", "C[NH3+]"), ("2−O3PO", "COP(=O)([O-])[O-]"), ("T3C", "[3H]C([3H])([3H])C"),
    ("(D3C)2N", "[2H]C([2H])([2H])N(C)C([2H])([2H])[2H]"), ("O2^{15}N", "C[15N+](=O)[O-]"), ("N^{13}C", "C[13C]#N"),
    ("H2C=HC", "C=CC"), ("CH3CONH", "CNC(C)=O")], left)
AR = [("4-MeOC6H4", "COc1ccc(C)cc1"), ("p-ClC6H4", "Cc1ccc(Cl)cc1"), ("3,5-(CF3)2C6H3", "Cc1cc(C(F)(F)F)cc(C(F)(F)F)c1"),
      ("2,4,6-Me3C6H2", "Cc1cc(C)c(C)c(C)c1"), ("2,6-iPr2C6H3", "CC(C)c1cccc(C(C)C)c1C"), ("4-O2NC6H4", "Cc1ccc([N+](=O)[O-])cc1"),
      ("4-NCC6H4", "Cc1ccc(C#N)cc1"), ("4-tBuC6H4", "Cc1ccc(C(C)(C)C)cc1"), ("4-MeO2CC6H4", "COC(=O)c1ccc(C)cc1"),
      ("2-Py", "Cc1ccccn1"), ("3-Py", "Cc1cccnc1"), ("2-Th", "Cc1cccs1"), ("2-Fur", "Cc1ccco1"), ("1-Naph", "Cc1cccc2ccccc12")]
run("aryls with locants, rightwards", AR, right)
run("aryls with locants, leftwards", AR, left)
run("lone", [
    ("iPr2NLi", "CC(C)N([Li])C(C)C"), ("LiN(SiMe3)2", "C[Si](C)(C)N([Li])[Si](C)(C)C"), ("P(o-tol)3", "Cc1ccccc1P(c1ccccc1C)c1ccccc1C"),
    ("PtBu3", "CC(C)(C)P(C(C)(C)C)C(C)(C)C"), ("Pd(OAc)2", "CC(=O)O[Pd]OC(C)=O"), ("Ag2O", "[Ag]O[Ag]"), ("Ti(OiPr)4", "CC(C)O[Ti](OC(C)C)(OC(C)C)OC(C)C"),
    ("Zn(OTf)2", "O=S(=O)(O[Zn]OS(=O)(=O)C(F)(F)F)C(F)(F)F"), ("Me2CO", "CC(C)=O"), ("PhCHO", "O=Cc1ccccc1"), ("MeCHO", "CC=O"),
    ("Ph2CO", "O=C(c1ccccc1)c1ccccc1"), ("Me2SO", "CS(C)=O"), ("Ph3PO", "O=P(c1ccccc1)(c1ccccc1)c1ccccc1"), ("H2O2", "OO"),
    ("N2H4", "NN"), ("Et3SiH", "CC[SiH](CC)CC"), ("O3", "[O-][O+]=O"), ("PhCOCl", "O=C(Cl)c1ccccc1"), ("MeCO2Et", "CCOC(C)=O"),
    ("PhCN", "N#Cc1ccccc1"), ("PhNO2", "O=[N+]([O-])c1ccccc1"), ("PhNCO", "O=C=Nc1ccccc1"), ("TMSN3", "C[Si](C)(C)N=[N+]=[N-]"),
    ("TMSCN", "C[Si](C)(C)C#N"), ("TsN3", "Cc1ccc(S(=O)(=O)N=[N+]=[N-])cc1"), ("T2O", "[3H]O[3H]"), ("CD3OD", "[2H]OC([2H])([2H])[2H]")], lone)

print("== radicals and charges set on the atom (HO and H2N radicals: the CDXML gave them H2O's and NH3's H count)")
for lab, q, smi in (("OH", 0, "[OH]"), ("NH2", 0, "[NH2]"), ("SH", 0, "[SH]"), ("tBuO", 0, "CC(C)(C)[O]"), ("NO", 0, "[N]=O"),
                    ("CH3", 0, "[CH3]"), ("Br", 0, "[Br]"), ("Br", 1, "[Br+]"), ("I", 1, "[I+]")):
    m, a = lone(lab); a.charge = q; a.radical = not q; print(f"  {lab}{'+' if q else '•'} {flags(m, smi)}", end="")
print()
m = Mol(); m.atom("Br•", (0, 0)); S = Scene(Style()); S.row([m]); S.check()   # a dot typed into the label: check() says so

print("== label text: a locant is not a charge or a count; a bare CH3 is not read leftwards")
m = Mol(); print("  stored:", [m.atom(l, (0, 0)).label for l in ("2-Py", "4-ClC6H4", "4-O2NC6H4", "−O2C", "2-O3PO", "+H3N")],
                 "| units:", label_units("3,5-(CF3)2C6H3"), label_units("CH3"))

S = Scene(Style()); ms = []
for lab in ("CH=CH2", "CH=CHCO2Me", "CH3CONH", "MeOCH2", "4-MeOC6H4", "3,5-(CF3)2C6H3", "2-Py", "N^{13}C", "SO2-", "NHZ"):
    for ang, pick in ((0, max), (180, min)):
        m = from_smiles("c1ccccc1", align=(0, 1, 0)); m.attach(pick(m.atoms, key=lambda a: a.xy[0]), ang, lab); ms.append(m)
for i in range(0, len(ms), 4): S.row(ms[i:i + 4], y=-3.2 * (i // 4), gap=1.6)
print(S.save("labels.png", dpi=200)); S.check()
salt = from_smiles("CC(C)NCC(O)c1ccc(O)c(O)c1.Cl"); hcl = next(a for a in salt.atoms if a.label == "ClH")
heavy = [a for a in salt.atoms if a is not hcl]; ys = [a.xy[1] for a in heavy]
print("  isoproterenol HCl: HCl right of the cation", hcl.xy[0] > max(a.xy[0] for a in heavy),
      "on its line", min(ys) <= hcl.xy[1] <= max(ys))
S = Scene(Style()); S.row([salt]); print(S.save("salt.png", dpi=200)); S.check()
