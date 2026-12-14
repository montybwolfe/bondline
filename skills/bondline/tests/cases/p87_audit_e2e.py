# End-to-end audit (1.2.0): like= (from_smiles, and so scope() tables) matched a drawing's symmetric skeleton either way
# round: a 4-substituted biphenyl laid out like 4-methylbiphenyl put its group on the unsubstituted ring about half the
# time (the ways the shared part fits tied, and the first won). Of tied ways, the one whose groups sit where the
# drawing has groups now wins. A CH3 in the drawing that becomes CF3 (an end atom gaining groups) unpinned the whole
# molecule (its branch walk ran back through the rings): like= was then ignored. An end atom has no old group to free.
from bondline import *

ref = from_smiles("c1ccc(cc1)-c1ccc(C)cc1", align=(3, 6, 0))         # the 4-Me ring on the right
print("== like= a 4-methylbiphenyl: the group's side (x > 0: on the right, as the drawing's methyl)")
for smi in ("COc1ccc(cc1)-c1ccccc1", "Fc1ccc(cc1)-c1ccccc1", "FC(F)(F)c1ccc(cc1)-c1ccccc1", "Clc1ccc(cc1)-c1ccccc1",
            "c1ccccc1-c1ccc(N)cc1"):
    m = from_smiles(smi, like=ref)
    g = [a for a in m.atoms if a.label not in ("C",)]
    print(f"  {smi:30} " + ", ".join(f"{a.label} x={a.xy[0]:+.1f}" for a in g))

print("== scope() like= the first product: every entry's phenyl on the left")
S = Scene()
rows = S.scope("no,Ar,yield\n1,4-MeOC6H4,92\n2,4-FC6H4,85\n3,4-CF3C6H4,78\n4,4-(MeO2C)C6H4,81", core="[*:1]c1ccccc1",
               like=from_smiles("c1ccc(cc1)-c1ccc(OC)cc1", align=(3, 6, 0)))
for it in [x for r in rows for x in r]:
    m = it.mols[0] if hasattr(it, "mols") else it
    xs = sorted(a.xy[0] for a in m.atoms); cx = (xs[0] + xs[-1]) / 2
    sub = [a for a in m.atoms if a.label != "C" or len(m.nbrs(a)) == 1]
    print("  substituent right of centre:", all(a.xy[0] > cx for a in sub))
print(S.save("scope.png", dpi=300)); S.check()
