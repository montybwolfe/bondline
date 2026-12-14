# Sweep 4 single-structure layout (1.2.0, s4-layout).
# 1. like= keeps a cyclic allene or alkyne in its ring's regular polygon: the sp centre rule (a bent sp centre is out of
#    shape) does not count an sp centre whose two bonds are ring bonds (a 1,2-cyclononadiene like= cyclononane was
#    drawn with CoordGen's uneven ring, bonds 0.95-1.09 BU, the allene carbon labelled straight)
# 2. like= a core whose group is a label read as atoms (Ar as phenyl) matches on what is drawn: a benzyl or
#    2-phenylethyl product keeps the core's CH(OH)Me where the core has it (the benzyl's ring went on the core's Ar)
# 3. a single bond off a ring atom laid 12-40 deg off the ring's exterior bisector (a gem-diphenyl's phenyl, 15 deg) is
#    turned onto it, and a chain atom's 105/120/135 spread set to 120, where that crowds nothing (check() named them)
import numpy as np
from bondline import *

def blen(m): L = [norm(b.a.xy - b.b.xy) for b in m.bonds]; return f"{min(L):.2f}-{max(L):.2f}"
def angles(m):
    return sorted({round(abs(adiff(ang(m.nbrs(a)[0].xy - a.xy), ang(m.nbrs(a)[1].xy - a.xy)))) for a in m.atoms if len(m.nbrs(a)) == 2})
print("== 1. like= and a cyclic allene or alkyne")
row = []
for smi, ref in [("C1=C=CCCCCCC1", "C1CCCCCCCC1"), ("CC1=C=CCCCCCC1", "CC1CCCCCCCC1"), ("OC1C#CCCCCC1", "OC1CCCCCCC1")]:
    r = from_smiles(ref); m = from_smiles(smi, like=r); row += [r, m]
    S = Scene(); S.add(m); print(f"  {smi:16} like {ref:14} bonds {blen(m)} BU, ring-free angles {angles(m)}, check() {S.check(quiet=True)}")
S = Scene(); S.row(row); S.save("p133_allene.png", dpi=300)

print("== 2. scope: products like= a core with Ar")
core = "C[C@H](O)[*:1]"; gen = from_smiles(core, labels={3: "Ar"})
def frame(m):                                               # the stereocentre's bonds to O and to CH3, as drawn
    c = next(a for a in m.atoms if a.name == 1); o = next(a for a in m.atoms if a.name == 2); me = next(a for a in m.atoms if a.name == 0)
    return round(ang(o.xy - c.xy)) % 360, round(ang(me.xy - c.xy)) % 360
print("  core", frame(gen))
for smi in ["C[C@H](O)c1ccccc1", "C[C@H](O)Cc1ccccc1", "C[C@H](O)CCc1ccccc1", "C[C@H](O)CC=C", "C[C@H](O)C1CCCCC1"]:
    print(f"  {smi:22}", frame(from_smiles(smi, like=gen)))
S = Scene(); S.scope("no;Ar;yield\n2a;Ph;90\n2b;Bn;60\n2c;CH2CH2Ph;40\n2d;*CC=C;30", core=core, like=gen)
print("  scope check()", S.check(quiet=True)); S.save("p133_scope.png", dpi=200)

print("== 3. a ring's bond on its bisector, a chain centre at 120 deg")
for smi in ["CCC(=O)C(CC(C)N(C)C)(c1ccccc1)c1ccccc1", "CC1=C(C(C(=C(N1)C)C(=O)OC)c1ccccc1[N+](=O)[O-])C(=O)OC"]:
    m = from_smiles(smi); S = Scene(); S.add(m); iss = S.check(quiet=True)
    print(f"  {smi[:40]:40} check() issues {len(iss)}")
    for i in iss: print("    ", str(i)[:110])
S.save("p133_square.png", dpi=300)
