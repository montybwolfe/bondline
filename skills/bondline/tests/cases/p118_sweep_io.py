# Sweep s-io (labels and exports). The ChemDraw export writes no radical on a group's own atom where the group is bonded
# (NO2, SiMe3, TMS, NC were read back as radicals, and RDKit's reader dropped the molecule), keeps the isotope of 18OH
# and 15NH2, and gives a lone OH-, HS-, NH2- the H's its charge leaves; labels with a chain double or triple bond
# (CH=CH2, C≡CH, H2C=CH, CH2CH=CH2), CH2N3, OPO3H2, p-Tol, the leftwards NaO, NaO3S and an onium typed leftwards with
# its sign (Ph3P+, Me3N+) export as their atoms (they were *, or bonded at the wrong atom); a lone diatomic or group
# halide (Br2, O2, MeI, TsCl) is read, and a lone label is never given an H it does not write (HCHO was methanol, now
# formaldehyde); a salt's HCl from from_smiles is drawn HCl (was ClH). Each export is checked against RDKit's
# reading of the intended SMILES (to_rdkit, to_molfile, save_cdxml read back with RDKit's ChemDraw reader), formula() too.
from bondline import *
from rdkit import Chem, RDLogger
from rdkit.Chem import rdChemDraw
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from collections import Counter
import io, contextlib
RDLogger.DisableLog("rdApp.*")

def can(x):
    return ".".join(sorted(Chem.MolToSmiles(Chem.RemoveHs(x)).split("."))) if x is not None else "NONE"
def cdx(m):
    S = Scene(Style()); S.row([m])
    with contextlib.redirect_stderr(io.StringIO()): ms = rdChemDraw.MolsFromChemDrawBlock(S.save_cdxml())
    return ".".join(sorted(can(x) for x in ms)) if ms else "EMPTY"
def report(m, lab, smi):
    ref = can(Chem.MolFromSmiles(smi)); fc, fq = formula(m)
    rc = Counter(a.GetSymbol() for a in Chem.AddHs(Chem.MolFromSmiles(smi)).GetAtoms())
    ok = [can(to_rdkit(m)[0]) == ref, can(Chem.MolFromMolBlock(to_molfile(m))) == ref, cdx(m) == ref,
          +fc == +rc and fq == Chem.GetFormalCharge(Chem.MolFromSmiles(smi))]
    print(f"  {lab:10} {can(to_rdkit(m)[0]):32} {''.join('yn'[not o] for o in ok)}")

print("== bonded labels (Me-label, then label-Me typed leftwards): rdkit/molfile/cdxml/formula() agree with the SMILES")
for lab, smi in (("NO2", "C[N+](=O)[O-]"), ("SiMe3", "C[Si](C)(C)C"), ("TBS", "C[Si](C)(C)C(C)(C)C"), ("NC", "C[N+]#[C-]"),
                 ("18OH", "C[18OH]"), ("15NH2", "C[15NH2]"), ("CH=CH2", "CC=C"), ("C≡CH", "CC#C"), ("CH2CH=CH2", "CCC=C"),
                 ("CH2N3", "CCN=[N+]=[N-]"), ("OPO3H2", "COP(=O)(O)O"), ("p-Tol", "Cc1ccc(C)cc1")):
    m = Mol(); m.attach(m.atom("C", (0, 0)), 0, lab); report(m, lab, smi)
for lab, smi in (("H2C=CH", "CC=C"), ("HC≡C", "CC#C"), ("NaO", "CO[Na]"), ("NaO3S", "CS(=O)(=O)O[Na]"),
                 ("Ph3P+", "C[P+](c1ccccc1)(c1ccccc1)c1ccccc1"), ("Me3N+", "C[N+](C)(C)C")):
    m = Mol(); a = m.attach(m.atom("C", (0, 0)), 180, lab); report(m, lab, smi); print("    stored", a.label)

print("== lone labels")
for lab, smi in (("OH-", "[OH-]"), ("HS-", "[SH-]"), ("NH2-", "[NH2-]"), ("CO2-", "[O-][C]=O"), ("Br2", "BrBr"), ("O2", "O=O"),
                 ("N2", "N#N"), ("MeI", "CI"), ("TsCl", "Cc1ccc(S(=O)(=O)Cl)cc1"), ("TMSCl", "C[Si](C)(C)Cl")):
    m = Mol(); m.atom(lab, (0, 0)); report(m, lab, smi)
m = Mol(); m.atom("HCHO", (0, 0)); print("  HCHO (formaldehyde, not methanol):", can(to_rdkit(m)[0]))

print("== drawn: onium signs typed at the end on either side, chain multiple bonds, HCl of a salt")
S = Scene(Style()); ms = []
for lab in ("Ph3P+", "NMe3+", "CH=CH2", "H2C=CH", "C≡CH", "CO2-"):
    for ang, pick in ((0, max), (180, min)):
        m = from_smiles("c1ccccc1", align=(0, 1, 0)); m.attach(pick(m.atoms, key=lambda a: a.xy[0]), ang, lab); ms.append(m)
for i in range(0, len(ms), 4): S.row(ms[i:i + 4], y=-3.2 * (i // 4), gap=1.0)
print(S.save("labels.png", dpi=300)); S.check()
salt = from_smiles("CN[C@@H](C)[C@H](O)c1ccccc1.Cl"); print("  ephedrine.HCl labels", sorted(a._typed for a in salt.atoms if a.drawn))
S = Scene(Style()); S.row([salt]); print(S.save("salt.png", dpi=300)); S.check()
