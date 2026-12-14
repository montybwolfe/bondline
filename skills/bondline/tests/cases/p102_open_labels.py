# Open label items (clean-up open-a). Chain labels with a bracketed repeat ((CH2)3OH, (CH2)2CO2Me, CH2(CH2)2OH),
# C6F5, OC6F5, ONO2 and CO2-t-Bu export as themselves (they were *); a lone CO2-, SO3-, NO, CF3 is a radical (they took
# an H), CO is [C-]#[O+], NO+ N#[O+]; metal-centred ions (MnO4-, CrO4^{2-}, OsO4, TiCl4) and one-label salts (LiAlH4,
# NaBH4) export as themselves; label_formula("SMe2") is C2H6S; a main-group acceptor (R3N->BF3) exports as the borate
# R3N+-B-F3. Each export is checked against RDKit's reading of the expected SMILES: canonical SMILES, net charge and
# formula (to_rdkit, to_molfile and save_cdxml), formula() as well.
from bondline import *
from bondline._chem import label_formula
from rdkit import Chem, RDLogger
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from collections import Counter
RDLogger.DisableLog("rdApp.*")

def same(r, ref):
    return Chem.MolToSmiles(r) == Chem.MolToSmiles(ref) and Chem.GetFormalCharge(r) == Chem.GetFormalCharge(ref) and \
        CalcMolFormula(r) == CalcMolFormula(ref)
def cdx(m):
    S = Scene(Style()); S.row([m]); ms = Chem.MolsFromCDXML(S.save_cdxml())
    return Chem.MolFromSmiles(".".join(Chem.MolToSmiles(x) for x in ms)) if ms else None
def report(m, lab, smi):
    ref = Chem.MolFromSmiles(smi); r = Chem.RemoveHs(to_rdkit(m)[0])
    mf = Chem.MolFromMolBlock(to_molfile(m)); cx = cdx(m)
    fc, fq = formula(m); rc = Counter()
    for x in Chem.AddHs(ref).GetAtoms(): rc[x.GetSymbol()] += 1
    ok = [same(r, ref), mf is not None and same(mf, ref), cx is not None and same(cx, ref),
          +fc == +rc and fq == Chem.GetFormalCharge(ref)]
    print(f"  {lab:12} {Chem.MolToSmiles(r):34} {CalcMolFormula(r):10} {''.join('yn'[not o] for o in ok)}")

print("== bonded labels (Me-label): to_rdkit; agreement rdkit/molfile/cdxml/formula()")
for lab, smi in (("(CH2)3OH", "CCCCO"), ("(CH2)2CO2Me", "CCCC(=O)OC"), ("CH2(CH2)2OH", "CCCCO"), ("(CH2)4CH3", "CCCCCC"),
                 ("C6F5", "Cc1c(F)c(F)c(F)c(F)c1F"), ("OC6F5", "COc1c(F)c(F)c(F)c(F)c1F"), ("ONO2", "CO[N+](=O)[O-]"),
                 ("CH2NO2", "CC[N+](=O)[O-]"), ("CO2-t-Bu", "CC(=O)OC(C)(C)C"), ("(CF2)2CF3", "CC(F)(F)C(F)(F)C(F)(F)F")):
    m = Mol(); m.attach(m.atom("C", (0, 0)), 0, lab); report(m, lab, smi)

print("== lone labels")
for lab, smi in (("CO2-", "[O-][C]=O"), ("SO3-", "[O-][S](=O)=O"), ("NO", "[N]=O"), ("CF3", "F[C](F)F"), ("CO", "[C-]#[O+]"),
                 ("NO+", "N#[O+]"), ("MnO4-", "[O-][Mn](=O)(=O)=O"), ("CrO4^{2-}", "[O-][Cr](=O)(=O)[O-]"),
                 ("OsO4", "O=[Os](=O)(=O)=O"), ("TiCl4", "Cl[Ti](Cl)(Cl)Cl"), ("LiAlH4", "[Li+].[AlH4-]"),
                 ("NaBH4", "[Na+].[BH4-]"), ("Na2CO3", "[Na+].[Na+].[O-]C([O-])=O"), ("HCO2-", "O=C[O-]"), ("SO3", "O=S(=O)=O")):
    m = Mol(); m.atom(lab, (0, 0)); report(m, lab, smi)

print("== label_formula: a count after OMe, SMe, NHMe is its group's")
print("  " + ", ".join(f"{l} {hill(label_formula(l))}" for l in ("SMe2", "OMe2", "NHMe2", "OEt2", "iPr2NEt", "SMe")))

print("== dative acceptors: the borate (to_rdkit, to_molfile); the CDXML keeps the dative bond, B and its F's inside")
import re
for d_smi, acc, smi in (("C[N](C)C", "BF3", "C[N+](C)(C)[B-](F)(F)F"), ("CCOCC", "BF3", "CC[O+](CC)[B-](F)(F)F"),
                        ("CSC", "BH3", "C[S+](C)[BH3-]")):
    m = from_smiles(d_smi); d = next(a for a in m.atoms if a.label in ("N", "O", "S"))
    m.bond(d, m.atom(acc, d.xy + (1, 0)), 1, "dative"); ref = Chem.MolFromSmiles(smi)
    r = Chem.RemoveHs(to_rdkit(m)[0]); mf = Chem.MolFromMolBlock(to_molfile(m))
    S = Scene(Style()); S.row([m]); x = S.save_cdxml()
    print(f"  {acc:4} {Chem.MolToSmiles(r):26} rdkit {'yn'[not same(r, ref)]} molfile {'yn'[not same(mf, ref)]} "
          f"formula {hill(formula(m)[0])} {formula(m)[1]:+d} cdxml dative {'Order=\"dative\"' in x} "
          f"nickname {re.findall(r'GenericNickname=\"(\w+)\"', x)}")

print("== the chain labels as drawn, both sides")
S = Scene(Style()); ms = []
for lab in ("(CH2)3OH", "(CH2)2CO2Me", "OC6F5", "ONO2"):
    m = from_smiles("c1ccccc1", align=(0, 1, 0)); m.attach(max(m.atoms, key=lambda a: a.xy[0]), 0, lab); ms.append(m)
    m = from_smiles("c1ccccc1", align=(0, 1, 0)); m.attach(min(m.atoms, key=lambda a: a.xy[0]), 180, lab); ms.append(m)
S.row(ms, gap=1.0)
print(S.save("chains.png", dpi=300)); S.check()
print("  stored", [m.atoms[-1].label for m in ms[::2]])

print("== text: S_RN1, Ad_E2, an italic o/m/p inside a formula, a counter-anion's charge before it")
from bondline._text import _chemtext
for t in ("SRN1", "AdE2", "Ad", "C6H4-p-OMe", "p-TsOH", "Na+ −OEt", "Bu4N+ -F", "H+ −H2O", "-H2O"):
    print(f"  {t!r} -> {_chemtext(t)}")
S = Scene(Style())
for k, t in enumerate(("SRN1 and SN2", "AdE2 addition", "Ar = C6H4-p-OMe", "Na+ −OEt")): S.text(t, (0, -1.0 * k))
print(S.save("text.png", dpi=300)); S.check()

print("== check(): a wedge left on a planar carbocation (SN1 in steps) is noted; an orbital picture's is not")
m0 = from_smiles("C[C@@](Br)(CC)c1ccccc1"); s1 = m0.copy(); br = s1.release(s1[2], s1[1]); s1[1].charge = 1
br.atoms[0].charge = -1
S = Scene(Style()); S.row([m0, s1, br]); S.check()
k = Mol(); x = k.atom("C", (0, 0)); x.charge = 1; k.attach(x, 0, "R"); k.attach(x, 150, "R", style="hash")
k.attach(x, 210, "R", style="wedge"); S = Scene(Style()); S.row([k]); S.orbital(x, "p", 90, shade="down"); S.check()

print("== a Newman projection exports its back carbon (butane, not ethane + methane)")
m = Mol(); m.newman(["Me", "H", "H"], ["Me", "H", "H"], 90, 30); r = to_rdkit(m)[0]; mf = Chem.MolFromMolBlock(to_molfile(m))
print("  to_rdkit", Chem.MolToSmiles(Chem.RemoveHs(r)), CalcMolFormula(r), "to_molfile", Chem.MolToSmiles(mf),
      "formula()", hill(formula(m)[0]))
m = Mol(); m.newman(["Br", "H", "Me"], [None, "H", "Me"], 90, 90); print("  eclipsed", Chem.MolToSmiles(Chem.RemoveHs(to_rdkit(m)[0])))

print("== argument guards")
for f in (lambda: alkoxide(5), lambda: halide("Xx"), lambda: (lambda g: g.attach(g.atom("C", (0, 0)), "up", "Me"))(Mol())):
    try: f(); print("  accepted")
    except (TypeError, ValueError) as e: print(f"  {type(e).__name__}: {e}")
print("  halide('A'), halide('Cl'):", halide("A").atoms, halide("Cl").atoms)
