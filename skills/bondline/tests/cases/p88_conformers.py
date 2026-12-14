# 1.2.0: Mol.sdf() picks the lowest-energy of several fixed-seed conformers, and holds a chosen conformation: a dihedral
# by name or angle (an eclipsed form stays eclipsed), a chair or a boat, a substituent axial or equatorial. Each model
# is checked in 3D: the held torsion, the MMFF94 energy against the textbook order, stereo kept, the same bytes twice.
from rdkit import Chem
from rdkit.Chem import rdMolTransforms as T
from bondline import *

def run(name, f):
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, e)

def read(p):
    m = Chem.MolFromMolFile(p, removeHs=False); t = open(p).read().split("\n")
    return m, float(t[[i for i, l in enumerate(t) if "MMFF94_energy" in l][0] + 1])
def tors(m, q): return abs(round(T.GetDihedralDeg(m.GetConformer(), *q)))
def axial(m, ring, i, j):                                  # is bond i-j along the ring's mean-plane normal?
    import numpy as np
    p = np.array([list(m.GetConformer().GetAtomPosition(k)) for k in ring]); n = np.linalg.svd(p - p.mean(0))[2][2]
    v = np.array(list(m.GetConformer().GetAtomPosition(j))) - np.array(list(m.GetConformer().GetAtomPosition(i)))
    return bool(abs(v @ n) / np.linalg.norm(v) > 0.7)

print("== butane about C2-C3 (energies relative to anti, kcal/mol)")
b = from_smiles("CCCC"); c = b.atoms; E = {}
for ang in ("anti", "gauche", "eclipsed", "fully eclipsed"):
    b.sdf("butane-" + ang.replace(" ", "-") + ".sdf", dihedral=((c[1], c[2]), ang), name="butane, " + ang)
    m, E[ang] = read("butane-" + ang.replace(" ", "-") + ".sdf")
    print(f"{ang}: C-C-C-C {tors(m, (0, 1, 2, 3))}, {E[ang] - E['anti']:+.1f}")
run("anti < gauche < eclipsed < fully eclipsed", lambda: E["anti"] < E["gauche"] < E["eclipsed"] < E["fully eclipsed"])
run("no request is anti", lambda: (b.sdf("butane.sdf"), tors(read("butane.sdf")[0], (0, 1, 2, 3)))[1])
run("four atoms and degrees", lambda: (b.sdf("b90.sdf", dihedral=(c, 90)), tors(read("b90.sdf")[0], (0, 1, 2, 3)))[1])

print("== ethane: the ends of a bond with no heavy neighbours are hydrogens")
e = from_smiles("CC")
for ang in ("staggered", "eclipsed"):
    e.sdf("ethane-" + ang + ".sdf", dihedral=((e.atoms[0], e.atoms[1]), ang)); m, E[ang] = read("ethane-" + ang + ".sdf")
    print(f"{ang}: H-C-C-H {sorted(tors(m, (h1, 0, 1, h2)) for h1 in (2, 3, 4) for h2 in (5, 6, 7))}")
run("eclipsing barrier 2-4 kcal/mol", lambda: 2 < E["eclipsed"] - E["staggered"] < 4)

print("== lowest energy kept")
mt = from_smiles("CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O")
mt.sdf("menthol-1.sdf", conformers=1); mt.sdf("menthol.sdf", name="(-)-menthol")
run("menthol: 30 conformers beat 1 by > 1 kcal/mol", lambda: read("menthol-1.sdf")[1] - read("menthol.sdf")[1] > 1)
run("stereo kept", lambda: Chem.FindMolChiralCenters(Chem.MolFromMolFile("menthol.sdf")) ==
                           Chem.FindMolChiralCenters(Chem.MolFromSmiles("CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O")))
run("isopropyl, methyl, OH axial", lambda: [axial(read("menthol.sdf")[0], (3, 4, 5, 6, 8, 9), i, j) for i, j in ((3, 1), (6, 7), (9, 10))])
first = open("menthol.sdf").read(); mt.sdf("menthol.sdf", name="(-)-menthol")
run("same bytes twice", lambda: first == open("menthol.sdf").read())
run("hydrogens=False keeps the energy", lambda: (mt.sdf("menthol-noH.sdf", hydrogens=False),
                                                read("menthol-noH.sdf")[0].GetNumAtoms(), read("menthol-noH.sdf")[1] == read("menthol.sdf")[1])[1:])

print("== methylcyclohexane chairs and boat (relative to the equatorial chair)")
mc = from_smiles("CC1CCCCC1"); ring = (1, 2, 3, 4, 5, 6)
for tag, kw in (("equatorial", {"equatorial": [mc.atoms[1]]}), ("axial", {"axial": [mc.atoms[1]]}), ("boat", {"ring": "boat"})):
    mc.sdf(f"mch-{tag}.sdf", **kw); m, E[tag] = read(f"mch-{tag}.sdf")
    t = [round(T.GetDihedralDeg(m.GetConformer(), *(ring[i - 1], ring[i], ring[(i + 1) % 6], ring[(i + 2) % 6]))) for i in range(6)]
    print(f"{tag}: methyl axial {axial(m, ring, 1, 0)}, ring torsions near 0: {sum(abs(x) < 10 for x in t)}, "
          f"alternate: {all(x * y < 0 for x, y in zip(t, t[1:] + t[:1]))}, {E[tag] - E['equatorial']:+.1f}")
run("chair (ring='chair') is the equatorial one", lambda: (mc.sdf("mch-chair.sdf", ring="chair"), read("mch-chair.sdf")[1] == E["equatorial"])[1])

print("== anti-periplanar Br-C-C-Br (meso-2,3-dibromobutane, as for E2)")
d = from_smiles("C[C@@H](Br)[C@@H](Br)C")
run("anti", lambda: (d.sdf("dbb.sdf", dihedral=((d.atoms[1], d.atoms[3]), "anti")),
                     tors(read("dbb.sdf")[0], (2, 1, 3, 4)), Chem.FindMolChiralCenters(Chem.MolFromMolFile("dbb.sdf")))[1:])

print("== what cannot be had")
dec = from_smiles("C1CCC2CCCCC2C1")
run("ring='chair' with two rings", lambda: dec.sdf("x.sdf", ring="chair"))
run("ring=(atom, 'chair') names one", lambda: dec.sdf("x.sdf", ring=(dec.atoms[0], "chair")) == "x.sdf")
cis = from_smiles("C[C@H]1CCCC[C@H]1C")
run("cis-1,2-dimethyl, both equatorial", lambda: cis.sdf("x.sdf", equatorial=[cis.atoms[1], cis.atoms[6]]))
run("cis-1,2-dimethyl, one each", lambda: (cis.sdf("cis.sdf", axial=[cis.atoms[1]], equatorial=[cis.atoms[6]]),
                                          Chem.MolToSmiles(Chem.MolFromMolFile("cis.sdf")))[1])
run("a ring bond held anti", lambda: mc.sdf("x.sdf", dihedral=((mc.atoms[2], mc.atoms[3]), "anti")))
run("unknown name", lambda: b.sdf("x.sdf", dihedral=((c[1], c[2]), "skew")))
run("not bonded in a row", lambda: b.sdf("x.sdf", dihedral=((c[0], c[2]), 60)))
run("another structure's atom", lambda: b.sdf("x.sdf", dihedral=((c[1], e.atoms[0]), 60)))
tol = from_smiles("Cc1ccccc1")
run("axial on a benzene", lambda: tol.sdf("x.sdf", axial=[tol.atoms[1]]))
