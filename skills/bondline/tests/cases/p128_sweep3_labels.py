# Sweep 3, s3-labels (lone reagents and condition text). Each lone reagent is exported three ways (to_rdkit, to_molfile,
# save_cdxml read back with RDKit's ChemDraw reader) and checked with formula() against the intended SMILES. New readings:
# a lone label reads as typed (PhIO is iodosylbenzene PhI=O, not the stored OIPh), diazo carbons (CH2N2, TMSCHN2,
# COCHN2), iodine(III) (PhI(OAc)2, PhIO), a diazonium PhN2+, onium salts (Bu4NF, NH4Cl, Me3OBF4, HCO2NH4), a metal and
# an oxo-anion (NaNO2 is the nitrite, was a nitro on Na; AgNO3, MgSO4), hydrates and adducts (LiOH·H2O, CeCl3·7H2O
# counted seven waters), D2, DCl, C6D6, C6H6, C2H4, CS2, N2O, a bracketed group first ((Me3Si)3SiH, (CD3)2SO) or a
# bracketed pair ((Bu3Sn)2, (COCl)2). Acronyms read as no structure (T3P was a tritiated phosphine), Pd/C as unread (was
# methylpalladium), a lone Li, Na, Mg in the CDXML has no H (read back as LiH, NaH, MgH2). check() takes a lone salt as
# read (Bu4NF had a valence issue). Drawn: CeCl3·7H2O's 7 on the line, DMSO-d6 with an italic d (labels and text),
# Ti(OiPr)4 with an italic i; in text (DHQ)2PHAL with its 2 lowered. Onium salts are
# no carbanion pairs (BnNEt3Cl) and no sulfonylium (TsOH, MeOTf stay covalent); Ph3PCH3Br is the phosphonium bromide
# (was a pentavalent P-Br).
from bondline import *
from bondline._chem import formulas_in
from bondline._text import label_units, unit_runs, _chemtext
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
def lone(lab):
    m = Mol(); m.atom(lab, (0, 0)); return m

L = [("PhIO", "O=Ic1ccccc1"), ("PhI(OAc)2", "CC(=O)OI(OC(C)=O)c1ccccc1"), ("PhI(OCOCF3)2", "O=C(OI(OC(=O)C(F)(F)F)c1ccccc1)C(F)(F)F"),
     ("CH2N2", "C=[N+]=[N-]"), ("TMSCHN2", "C[Si](C)(C)C=[N+]=[N-]"), ("Me3SiCHN2", "C[Si](C)(C)C=[N+]=[N-]"), ("PhN2+", "N#[N+]c1ccccc1"),
     ("Bu4NF", "CCCC[N+](CCCC)(CCCC)CCCC.[F-]"), ("NH4Cl", "[Cl-].[NH4+]"), ("NH4OAc", "CC(=O)[O-].[NH4+]"), ("HCO2NH4", "O=C[O-].[NH4+]"),
     ("Me3OBF4", "C[O+](C)C.F[B-](F)(F)F"), ("NaNO2", "O=N[O-].[Na+]"), ("AgNO3", "[Ag+].[O-][N+](=O)[O-]"), ("Ag2CO3", "[Ag+].[Ag+].[O-]C([O-])=O"),
     ("MgSO4", "[O-]S([O-])(=O)=O.[Mg+2]"), ("LiOH·H2O", "O.[Li]O"), ("TsOH·H2O", "Cc1ccc(S(=O)(=O)O)cc1.O"), ("p-TsOH", "Cc1ccc(S(=O)(=O)O)cc1"),
     ("D2", "[2H][2H]"), ("DCl", "[2H]Cl"), ("C6D6", "[2H]c1c([2H])c([2H])c([2H])c([2H])c1[2H]"), ("C6H6", "c1ccccc1"), ("C2H4", "C=C"),
     ("CS2", "S=C=S"), ("N2O", "[N-]=[N+]=O"), ("(Me3Si)3SiH", "C[Si](C)(C)[SiH]([Si](C)(C)C)[Si](C)(C)C"),
     ("(CD3)2SO", "[2H]C([2H])([2H])S(=O)C([2H])([2H])[2H]"), ("(Bu3Sn)2", "CCCC[Sn](CCCC)(CCCC)[Sn](CCCC)(CCCC)CCCC"),
     ("(COCl)2", "O=C(Cl)C(=O)Cl"), ("HBpin", "B1OC(C)(C)C(C)(C)O1"), ("Mg", "[Mg]"), ("Li", "[Li]"), ("Na", "[Na]"), ("H2^{18}O", "[18OH2]"),
     ("Ph3PCH3Br", "C[P+](c1ccccc1)(c1ccccc1)c1ccccc1.[Br-]"), ("BnNEt3Cl", "CC[N+](CC)(CC)Cc1ccccc1.[Cl-]"),
     ("Et3NHCl", "CC[NH+](CC)CC.[Cl-]"), ("LiEt3BH", "CC[BH-](CC)CC.[Li+]"), ("N2CHCO2Et", "CCOC(=O)C=[N+]=[N-]"),
     ("TsOH", "Cc1ccc(S(=O)(=O)O)cc1"), ("MeOTf", "COS(=O)(=O)C(F)(F)F"), ("Me2SO", "CS(C)=O")]
bad = [f"{lab}:{f}:{can(to_rdkit(lone(lab))[0])}" for lab, smi in L for f in [flags(lone(lab), smi)] if f != "yyyy"]
print(f"== lone reagents: {len(L)}, rdkit/molfile/cdxml/formula() off for {len(bad)}", *bad)
print("== bonded: Ar-I(OAc)2, Ar-IO2, COCHN2", end=" ")
for lab, smi in (("I(OAc)2", "CC(=O)OI(OC(C)=O)C"), ("IO2", "CI(=O)=O"), ("COCHN2", "CC(=O)C=[N+]=[N-]"), ("CHN2", "CC=[N+]=[N-]")):
    m = Mol(); m.attach(m.atom("C", (0, 0)), 0, lab); print(lab, flags(m, smi), end=" ")
print("\n== read as no structure (unread, '*'):", [can(to_rdkit(lone(l))[0]) for l in ("T3P", "TBHP", "Pd/C", "Pd(OH)2/C", "DIPEA")])
print("== formula():", [hill(formula(lone(l))[0]) for l in ("CeCl3·7H2O", "CuSO4·5H2O", "BH3·THF", "T3P")])
print("== formulas_in:", [hill(f) for f in formulas_in("Grubbs II, H2, Pd/C; CeCl3·7H2O, D2O")])
S = Scene(Style()); S.row([lone("Bu4NF"), lone("NH4Cl"), lone("Ph3PCH3Br")]); S.check()
print("== runs:", [(r[0], r[3]) for u in label_units("DMSO-d6")[-1:] for r in unit_runs(u)],
      [(r[0], r[1]) for u in label_units("CeCl3·7H2O") for r in unit_runs(u) if r[0] == "7"],
      [(r[0], r[3]) for u in label_units("Ti(OiPr)4")[1:] for r in unit_runs(u)][:3], _chemtext("DMSO-d6, toluene-d8"),
      _chemtext("(DHQ)2PHAL"))

S = Scene(Style()); ms = [lone(l) for l in ("CeCl3·7H2O", "DMSO-d6", "Ti(OiPr)4", "PhI(OAc)2", "TMSCHN2", "PhN2+")]
S.row(ms[:3], gap=2.0); S.row(ms[3:], y=-2.0, gap=2.0)
S.row([from_smiles("O=C(O)c1ccccc1"), S.arrow(above="TMSCHN2, MeOH", below="C6D6; DMSO-d6"), from_smiles("COC(=O)c1ccccc1")], y=-6.0)
print(S.save("reagents.png", dpi=300)); S.check()
