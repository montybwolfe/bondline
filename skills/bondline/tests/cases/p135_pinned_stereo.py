# A perspective drawing pinned with from_smiles(xy=) draws its ring bonds plain (the picture carries the depth), so
# the wedges no longer say the configuration. from_smiles keeps the SMILES's own chiral tag on each such centre and
# to_rdkit (so sdf(), stereo_report()) uses it while the drawing marks nothing there and the centre's neighbours, H
# count and label are as from_smiles made them; a step that changes a bond at the centre drops it.
import os, tempfile
from rdkit import Chem
from bondline import *
from bondline._chem import to_rdkit, _stereo_2d

def can(smi): return Chem.MolToSmiles(Chem.MolFromSmiles(smi))
def drawn(m):                                         # the stereo to_rdkit hands on, as sdf() and stereo_report() read it
    rd, idx = to_rdkit(m); rd = Chem.Mol(rd); _stereo_2d(rd, set(idx.values())); return Chem.MolToSmiles(Chem.RemoveHs(rd))
def model(m):                                         # the stereo of the 3D model sdf() writes
    p = os.path.join(tempfile.mkdtemp(), "m.sdf"); m.sdf(p)
    r = Chem.MolFromMolFile(p, removeHs=False); Chem.AssignStereochemistryFrom3D(r); return Chem.MolToSmiles(Chem.RemoveHs(r))
def rep(m):
    r = stereo_report(m, quiet=True); return sorted((a.name, c) for a, c in r["atoms"].items()), [a.name for a in r.get("unspecified", [])]

m0 = Mol(); at, ax, eq = m0.chair(); P = [a.xy for a in at]; sh = P[4] - P[0]
c = {1: P[3], 2: P[2], 3: P[1], 4: P[0], 5: P[5], 6: P[4], 8: P[5] + sh, 9: P[4] + sh, 10: P[3] + sh, 11: P[2] + sh,
     0: P[3] + (0, 1), 7: P[4] + (0, -1)}             # a twin chair, the fusion H's pinned axial up and down
XY = {k: tuple(map(float, v)) for k, v in c.items()}

print("== 1. decalin pinned to a twin chair: sdf() and to_rdkit keep the SMILES's isomer")
for smi, nm in (("[H][C@@]12CCCC[C@@]1([H])CCCC2", "trans"), ("[H][C@@]12CCCC[C@]1([H])CCCC2", "cis")):
    m = from_smiles(smi, xy=XY, explicit_h=True)
    print(nm, "plain bonds:", all(b.style == "plain" for b in m.bonds), "| to_rdkit:", drawn(m) == can(smi),
          "| sdf:", model(m) == can(smi), "| report:", rep(m))

print("== 2. cis-1,2-dimethylcyclohexane pinned to a chair; wedges=True as before")
P2 = {1: P[0], 2: P[1], 3: P[2], 4: P[3], 5: P[4], 6: P[5]}
P2 = {k: tuple(map(float, v)) for k, v in P2.items()}
P2[0] = tuple(map(float, P[0] + (-0.966, 0.259))); P2[7] = tuple(map(float, P[5] + (0, 1)))
smi = "C[C@H]1CCCC[C@@H]1C"
m = from_smiles(smi, xy=P2); print("pinned:", drawn(m) == can(smi), model(m) == can(smi), rep(m))
mw = from_smiles(smi, xy=P2, wedges=True)
print("wedges=True:", [b.style for b in mw.bonds if b.style != "plain"], drawn(mw) == can(smi), rep(mw))
print("copy (a later step, nothing changed at the centres):", drawn(m.copy()) == can(smi))

print("== 3. a step that changes a bond at a centre drops its kept configuration")
s = m.copy(); a1 = next(a for a in s.atoms if a.name == 1)
me = next(a for a in s.atoms if a.name == 0)
s.unbond(a1, me); s.bond(a1, me)                      # broken and made again (the face could have changed)
print("unbond+bond:", rep(s))
s = m.copy(); a6 = next(a for a in s.atoms if a.name == 6); me = next(a for a in s.atoms if a.name == 7)
s.atoms.remove(me); s.bonds.remove(s.find(a6, me)); n = s.attach(a6, 90, "OH")   # its methyl swapped for an OH by hand
print("neighbour swapped:", rep(s))
s = m.copy(); a6 = next(a for a in s.atoms if a.name == 6); s.bond(a6, next(a for a in s.atoms if a.name == 7), 1, "hash")
print("hash drawn at the centre wins:", rep(s), drawn(s) == can(smi))
