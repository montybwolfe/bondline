# Ergolines on a curated template (TEMPLATES "ergoline"), drawn as textbooks draw LSD: the flat tetracycle with the
# benzene ring on the left, the pyrrole below it (NH at the bottom), ring C in the middle and ring D up on the right,
# N6 its lower right-hand corner and C8 its top, so the C8 group stands straight up; the C5 (and a saturated C10) H on
# a short mark into the ring, as a steroid's fusion H.
# 1. lysergic acid (PubChem CID 6717) -> LSD (CID 5761) with like=, ergometrine (CID 443884), ergotamine (CID 8223, its
#    cyclic peptide on RDKit's layout beside the core) and pergolide (CID 47811, C10 saturated): check() OK, R/S read
#    back = RDKit's CIP at every centre
# Pinanes on a curated template (TEMPLATES "pinane"), as textbooks draw alpha-pinene: the six-ring with C6 a hexagon
# (C1 left, C5 right, C6 its top corner with the gem-dimethyl a V standing up), the CH2 bridge (C7) a plain corner near
# the middle (the four-ring a rhombus); the bridgeheads' marks wedges to C6 (the drawing turned over where they come
# out hashed).
# 2. (+)- and (-)-alpha-pinene (CID 82227, 440968: mirror-image drawings), (-)-beta-pinene (440967), (-)-myrtenol
#    (88301), verbenone (92874), nopinone (10313167), pinocarvone (12314319): check() OK, R/S = CIP, the marks wedges to C6
# 3. an alpha-pinene oxide (its O outside the hexagon, the 2-Me in the widest gap: RDKit laid it inside the ring for
#    some writings) and a pinanediol phenylboronate (the dioxaborolane a regular pentagon on C2-C3: it was bent)
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
def cip(smi):
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
def got(m):
    return {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
def hit(smi, core):
    p = Chem.AdjustQueryParameters(); p.makeBondsGeneric = True; p.aromatizeIfPossible = False; p.adjustDegree = False
    p.adjustRingCount = False
    return Chem.MolFromSmiles(smi).GetSubstructMatch(Chem.AdjustQueryProperties(Chem.MolFromSmiles(core), p))

ERG = "N1CC2CC3NCCCC3C4CCCC1C24"                           # N1, C2-C16
def ergo(m, smi):                                         # N1 and C8 from C16 (BU), C5's and C8's marks
    h = hit(smi, ERG); c16 = m[h[15]].xy
    mk = lambda k: sorted(b.style for b in m.bonds if m[h[k]] in (b.a, b.b) and b.style != "plain")
    return (f"N1 {tuple(round(float(v), 2) for v in m[h[0]].xy - c16)}, C8 {tuple(round(float(v), 2) for v in m[h[7]].xy - c16)}, "
            f"C5 {mk(4)}, C8 {mk(7)}")

lys = "CN1C[C@@H](C=C2[C@H]1CC3=CNC4=CC=CC2=C34)C(=O)O"
lsd = "CCN(CC)C(=O)[C@H]1CN([C@@H]2CC3=CNC4=CC=CC(=C34)C2=C1)C"
erm = "C[C@@H](CO)NC(=O)[C@H]1CN([C@@H]2CC3=CNC4=CC=CC(=C34)C2=C1)C"
a = from_smiles(lys); b = from_smiles(lsd, like=a); c = from_smiles(erm)
for name, m, smi in (("lysergic acid", a, lys), ("LSD", b, lsd), ("ergometrine", c, erm)):
    print(name, "stereo = CIP:", got(m) == cip(smi), "|", ergo(m, smi))
S = Scene(Style()); S.row([a, S.arrow(), b, c], gap=1.2); print(S.save("ergolines.png", dpi=300)); S.check()

ert = ("C[C@@]1(C(=O)N2[C@H](C(=O)N3CCC[C@H]3[C@@]2(O1)O)CC4=CC=CC=C4)NC(=O)[C@H]5CN([C@@H]6CC7=CNC8=CC=CC(=C78)C6=C5)"
       "C")
per = "CCCN1C[C@@H](C[C@H]2[C@H]1CC3=CNC4=CC=CC2=C34)CSC"
ms = []
for name, smi in (("ergotamine", ert), ("pergolide", per)):
    m = from_smiles(smi); ms.append(m)
    print(name, "stereo = CIP:", got(m) == cip(smi), "|", ergo(m, smi))
S = Scene(Style()); S.row(ms, gap=1.5); print(S.save("ergotamine_pergolide.png", dpi=300)); S.check()

PIN = "CC1(C)C2CCCC1C2"                                    # the methyls, C6, C1-C5, C7
def pin(m, smi):                                          # C6 and C7 from C3 (BU), the bridgeheads' marks
    h = hit(smi, PIN); c3 = m[h[5]].xy
    mk = sorted(b.style + ("-C6" if m[h[1]] in (b.a, b.b) else "") for b in m.bonds
                if b.style != "plain" and {b.a, b.b} & {m[h[3]], m[h[7]]})
    return (f"C6 {tuple(round(float(v), 2) for v in m[h[1]].xy - c3)}, C7 {tuple(round(float(v), 2) for v in m[h[8]].xy - c3)}, "
            f"bridgeheads {mk}")
P = (("(+)-alpha-pinene", "CC1=CC[C@@H]2C[C@H]1C2(C)C"), ("(-)-alpha-pinene", "CC1=CC[C@H]2C[C@@H]1C2(C)C"),
     ("(-)-beta-pinene", "CC1([C@H]2CCC(=C)[C@@H]1C2)C"), ("(-)-myrtenol", "CC1([C@H]2CC=C([C@@H]1C2)CO)C"),
     ("verbenone", "CC1=CC(=O)[C@H]2C[C@@H]1C2(C)C"), ("nopinone", "CC1([C@H]2CCC(=O)[C@@H]1C2)C"),
     ("pinocarvone", "CC1([C@H]2C[C@@H]1C(=C)C(=O)C2)C"), ("alpha-pinene oxide", "C[C@@]12[C@@H](O1)C[C@@H]3C[C@H]2C3(C)C"),
     ("pinanediol phenylboronate", "C[C@]12[C@@H]3C[C@@H](C3(C)C)C[C@@H]1OB(c4ccccc4)O2"))
ms = []
for name, smi in P:
    m = from_smiles(smi); ms.append(m)
    print(name, "stereo = CIP:", got(m) == cip(smi), "|", pin(m, smi))
S = Scene(Style()); S.row(ms[:5], gap=1.2); print(S.save("pinanes.png", dpi=300)); S.check()
S = Scene(Style()); S.row(ms[5:], gap=1.2); print(S.save("pinanes_2.png", dpi=300)); S.check()
w = "CC1(C)C2CC1C1(C)C(C2)O1"                               # the oxide written so RDKit laid its 2-Me inside the ring
m = from_smiles(w); print("alpha-pinene oxide (no stereo), C2-Me at", round(float(ang(m[7].xy - m[6].xy)) % 360), "deg |", pin(m, w))
S = Scene(Style()); S.row([m]); S.check()
