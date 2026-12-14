# check()'s valence and lone-pair rules cover Si, Ge, Sn, As, Se and Te as well (one table with label chemistry's):
# Se and Te read as S (onium, hypervalent), As as P, Si, Ge and Sn as C, with their ate complexes (R4SiF-, SiF6 2-)
# and Ge(II), Sn(II) (SnCl2) allowed; wrong counts are reported.
from bondline import *

def valence(S):
    return [x for x in S.check(quiet=True) if x.startswith("valence") or "lone pair" in x]

def one(smi, lps=None, **kw):
    m = from_smiles(smi)
    a = [a for a in m.atoms if a.label[:2] in ("Si", "Ge", "Sn", "As", "Se", "Te")][0]
    for k in range(lps or 0): a.lp()
    for k, v in kw.items(): setattr(a, k, v)              # (RDKit refuses a wrong valence: it is made by hand)
    S = Scene(Style()); S.add(m)
    return valence(S)

print("== right:")
for smi in ("C[Si](C)(C)C", "F[Si-](C)(C)(C)C", "F[Si-2](F)(F)(F)(F)F", "C[Ge](C)(C)C", "Cl[Sn]Cl", "Cl[Sn-](Cl)Cl",
            "C[Se]C", "C[Se+](C)C", "C[Se](=O)C", "C[Te](Cl)(Cl)C", "C[As](C)C", "C[As+](C)(C)C", "F[As-](F)(F)(F)(F)F"):
    print(f"  {smi:22}", one(smi) or "ok")
print("  with pairs:", one("C[Se]C", 2) or "ok", one("C[As](C)C", 1) or "ok", one("C[Sn]C", 1, radical=False) or "ok")
for lab in ("SnCl2", "SnCl4", "SiCl4", "GeCl2", "AsPh3", "TeCl4"):
    m = Mol(); m.atom(lab, (0, 0)); S = Scene(Style()); S.add(m); print(f"  {lab:22}", valence(S) or "ok")

print("== wrong:")
print("  ", one("C[Si](C)C", radical=False), one("C[Sn](C)C", radical=False), one("C[As]C", radical=False))
print("  ", one("C[Si](C)(C)C", charge=-1), one("C[Se]C", charge=1), one("C[Ge](C)(C)C", charge=1))
print("  with pairs:", one("C[Se]C", 3), one("C[As](C)C", 2), one("C[Si](C)(C)C", 1))
m = Mol(); a = m.atom("C", (0, 0)); m.attach(a, 0, "SiMe2"); S = Scene(Style()); S.add(m); print("  C-SiMe2:", valence(S))

S = Scene(Style()); S.add(from_smiles("F[Si-](C)(C)(C)C")); S.save("siliconate.png")
print("siliconate:", S.check(quiet=True))
