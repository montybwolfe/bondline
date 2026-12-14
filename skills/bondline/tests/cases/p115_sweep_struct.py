# Structures sweep (1.2.0 audit, s-struct): faults found drawing ordinary compounds from SMILES and by hand
# 1. triptycene: RDKit's own layout stacks the third benzo ring exactly on another (it reads as 9,10-dihydroanthracene)
#    and, all its bonds 1 BU, from_smiles's second opinion took it over CoordGen's; two atoms on one spot now count as
#    crossed, so CoordGen's drawing (the third ring across the bridge, the crossing broken) stays
# 2. bicyclo[3.2.1]octan-8-one: RDKit's ring template draws the ethano bridge on 0.58 BU perspective bonds, just under
#    the 0.6 a cage needed, so check() refused the drawing's own perspective (short bonds, 54 deg angles)
# 3. ring_fuse() into a bay (phenalene, pyrene by hand): the new ring's vertex landed on an atom already there and made
#    a second atom on the same spot (a five-bond carbon); that vertex is now the atom there
# 4. a salt with a counter-ion of more than three atoms (Et3O+ BF4-, ArN2+ BF4-, PCC) kept RDKit's packing, the ion
#    0.7-0.9 BU from the cation; such parts are now set side by side
# 5. the 1-adamantyl cation: no 3D conformer embeds a bridgehead C+, so the cage's crossing was drawn unbroken; its
#    depth is now read from the same cage with that carbon as a CH
from bondline import *
import io, contextlib, itertools
def issues(S):
    with contextlib.redirect_stdout(io.StringIO()): return len(S.check(quiet=True))
def near(m):                                               # closest two atoms not bonded, and closest across fragments
    nb = {frozenset((b.a.uid, b.b.uid)) for b in m.bonds}
    return round(min(norm(a.xy - b.xy) for a, b in itertools.combinations(m.atoms, 2) if frozenset((a.uid, b.uid)) not in nb), 2)
def gap(m):
    fr = []; seen = set()
    for a in m.atoms:
        if a.uid not in seen: f = m.frag(a); seen.update(x.uid for x in f); fr.append(f)
    return round(min(norm(a.xy - b.xy) for f, g in itertools.combinations(fr, 2) for a in f for b in g), 2)

ms = []
for name, smi in [("triptycene", "C1=CC=C2C3C4=CC=CC=C4C(C2=C1)C5=CC=CC=C35"), ("bicyclo[3.2.1]octan-8-one", "O=C1C2CCCC1CC2"),
                  ("1-adamantyl cation", "C1C2CC3CC1C[C+](C2)C3")]:
    m = from_smiles(smi); ms.append(m); S = Scene(Style()); S.add(m)
    L = [norm(b.a.xy - b.b.xy) for b in m.bonds]
    print(f"{name}: nearest unbonded atoms {near(m)} BU, bonds {min(L):.2f}-{max(L):.2f} BU, check() {issues(S)}")
m = Mol(); r = m.ring(6, (0, 0), kekule=True); m.ring_fuse(r[0], r[1], 6, kekule=True); m.ring_fuse(r[1], r[2], 6)
m.ring_fuse(r[5], r[0], 6); S = Scene(Style()); S.add(m); ms.append(m)
print(f"pyrene skeleton by ring_fuse: {len(m.atoms)} atoms, {len(m.bonds)} bonds, nearest unbonded {near(m)} BU, check() {issues(S)}")
for name, smi in [("Meerwein's salt", "CC[O+](CC)CC.F[B-](F)(F)F"), ("ArN2+ BF4-", "COc1ccc(cc1)[N+]#N.F[B-](F)(F)F"),
                  ("PCC", "[O-][Cr](=O)(=O)Cl.c1cc[nH+]cc1")]:
    m = from_smiles(smi); S = Scene(Style()); S.add(m)
    if name == "PCC": ms.append(m)
    print(f"{name}: parts {gap(m)} BU apart, check() {issues(S)}")
S = Scene(Style()); S.row(ms, gap=1.5); print(S.save("sweep_struct.png", dpi=300)); S.check()
