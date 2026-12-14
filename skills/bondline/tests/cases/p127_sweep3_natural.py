# Sweep 3 natural products (1.2.0, s3-natural: bondline/tests/data/named/drugs.tsv, 40 natural products added).
# 1. two terminal labels crowding each other, neither clear when turned alone, are turned together (ingenol's two OH on
#    neighbouring carbons; tetracyclines' 12-OH and 12a-OH): a way from_smiles chose may change, the user's ldir not
# 2. a terminal label that a bond runs into is turned too (histrionicotoxin's OH beside its enyne's C#C, anisatin's
#    OH on a lactone C-O), stacked with its H away from its own bond when no side is free
# 3. two terminal labels reading as one word on one line (amphotericin B's 1,3-diol, HO OH 3 pt apart) are set apart;
#    with the user's ldir the labels stay as set and check() still names them
from bondline import *

def ways(m, ids): return {i: next(a for a in m.atoms if a.name == i).ldir for i in ids}
cases = [("ingenol", r"C[C@@H]1C[C@@H]2[C@@H](C2(C)C)[C@@H]3C=C([C@H]([C@]4([C@@]1(C3=O)C=C([C@@H]4O)C)O)O)CO", (21, 22)),
         ("histrionicotoxin", r"C#C/C=C\C[C@@H]1CCC[C@@]2(N1)CCC[C@@H]([C@H]2/C=C\C#C)O", (20,)),
         ("anisatin", r"C[C@@H]1C[C@H]([C@]2([C@@]13C[C@H]([C@]([C@@]24COC4=O)(C)O)OC(=O)[C@@H]3O)O)O", (21,)),
         ("amphotericin B", r"C[C@H]1/C=C/C=C/C=C/C=C/C=C/C=C/C=C/[C@@H](C[C@H]2[C@@H]([C@H](C[C@](O2)(C[C@H](C[C@H]([C@@H](CC[C@H](C[C@H](CC(=O)O[C@H]([C@@H]([C@@H]1O)C)C)O)O)O)O)O)O)O)C(=O)O)O[C@H]3[C@H]([C@H]([C@@H]([C@H](O3)C)O)N)O", (46, 47))]
mols = []
for name, smi, ids in cases:
    S = Scene(); m = from_smiles(smi); S.add(m); iss = S.check(quiet=True)
    print(f"{name}: label ways {ways(m, ids)}, check() issues {len(iss)}")
    for i in iss: print("   ", str(i)[:110])
    mols.append(m)
m = from_smiles(cases[0][1])
for a in m.atoms:
    if a.name in (21, 22): a.ldir = "right"                 # the user's choice is kept, crowded or not
S = Scene(); S.add(m); print("ingenol, ldir='right' set by the user:", ways(m, (21, 22)), "check() issues", len(S.check(quiet=True)))
for d in (None, "right"):
    m = from_smiles("OCCCCl", xy={0: (0, 1), 1: (0, 0), 2: (0.6, -0.5), 3: (1.15, 0), 4: (1.15, 1)}); m.atoms[0].ldir = d
    S = Scene(); S.add(m); iss = S.check(quiet=True); print(f"pinned HO/Cl, ldir {d}: way {m.atoms[0].ldir},", iss)
S = Scene(); S.row(mols[:3], gap=1.5); S.save("natural.png", dpi=300)
print("row: check() issues", len(S.check(quiet=True)))
