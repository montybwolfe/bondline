# Chemistry in and out, clean-up round: a CAS suffix alkyl (Bu-t, OBu-t, Pr-i, SiMe2Bu-t, P(Bu-t)2) is one unit, read
# by to_rdkit() as its prefix spelling (it exported as *), drawn with its prefix italic on the line, and prefix-first
# when read leftwards (t-BuO); POMe2 is P, O, Me2 (an acronym never takes the capital of a following symbol: the POM
# of POMe2), so it exports P(=O)Me2 and formula() counts one O (an O after P, S or Se is its oxo there too), while POM
# and OPOM stay pivaloyloxymethyl; an oxo after a P, S or Se stays with it when the label reads leftwards (Me2P(O),
# (EtO)2PO, PhS(O), PhS(O)2: was Me2(O)P), the bond meeting its closing bracket; formula()'s net charge counts a sign
# typed on a label as to_rdkit() does (OH-, Ca2+), unless the atom has a .charge.
from bondline import *
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

def out(lab):
    m = Mol(); m.attach(m.atom("C", (0, 0)), 0, lab); r = to_rdkit(m)[0]
    return f"{lab} {Chem.MolToSmiles(r)} {hill(formula(m)[0])}/{CalcMolFormula(r)}"
print("== CAS suffix alkyls and POMe2: to_rdkit SMILES, formula()/RDKit formula of CH3-label")
print(" | ".join(out(l) for l in ("OBu-t", "Bu-t", "OPr-i", "Bu-s", "SiMe2Bu-t", "P(Bu-t)2")))
print(" | ".join(out(l) for l in ("POMe2", "POEt2", "SOMe", "SeOMe", "P(OMe)2", "POM", "OPOM")))
print("units:", label_units("OSiMe2Bu-t"), label_units("POMe2"), label_units("OPOM"))

print("== read leftwards (bond from the right) and rightwards")
def side(S, lab, ang):
    m = Mol(); c = m.atom("C", (0, 0)); a = m.attach(c, ang, lab); S._prep_mol(m)
    return "".join(("`" if it else "") + t for x, t, it in sorted((x, t, it) for g in a._g for t, x, y, sz, it, bd in g["runs"]))
S = Scene(Style())
print(" | ".join(f"{l} {side(S, l, 210)} {side(S, l, 30)}" for l in
                 ("Me2PO", "POMe2", "(EtO)2P(O)", "PO(OEt)2", "PhS(O)", "PhS(O)2", "MeSO2", "OBu-t", "P(Bu-t)2")))
S = Scene(Style()); ms = []
for lab in ("Me2PO", "(EtO)2P(O)", "PhS(O)", "OBu-t"):
    m = Mol(); c = m.atom("C", (0, 0)); m.attach(c, 60); a = m.attach(c, 180, lab); ms.append(m)
S.row(ms, gap=1.0); print(S.save("left_oxo.png", dpi=300)); S.check()

print("== a sign typed on a label: formula() and to_rdkit() agree")
for lab, q in (("OH-", None), ("Ca2+", None), ("NH4+", None), ("Cl-", None), ("OH-", -1), ("NMe3+", 0)):
    m = Mol(); a = m.atom(lab, (0, 0))
    if q is not None: a.charge = q
    print(f"  {lab:6} .charge {a.charge:+d}: formula {formula(m)[1]:+d}, to_rdkit {Chem.GetFormalCharge(to_rdkit(m)[0]):+d}")
