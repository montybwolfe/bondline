# Template fixtures, round 2 (morphinans, orvinols, ergolines): the geomcheck findings and check() faults fixed at
# their cause, each in a compound from the PubChem fixtures (bondline/tests/data/templates):
# 1. a group on a perspective template's atom brought in to 1 BU onto another atom is turned clear in its gap
#    (16-methylcyprenorphine CID 162443: the 16-Me off the C20 OH)
# 2. a one-atom group on a perspective template's atom with three template bonds goes in the middle of its widest
#    gap (metopon CID 5359353: the 5-Me down, as morphine's 5-H, not inside ring C)
# 3. a ring spiro on a perspective template's atom is regular, centred on its exterior bisector (oxymorphone-6-
#    spirohydantoin CID 129868: was stretched across the cage)
# 4. a counter-ion whose free direction runs into the molecule goes in the middle of its partner's widest gap
#    (buprenorphine hydrochloride CID 45265653: Cl- on the aromatic ring)
# 5. a stereocentre hanging off a template by one branch turns the rest round it to open a mark straight on from
#    another bond (ergocristine CID 31116, C2': the NH wedge 165 deg from the ring O, a Fischer cross)
# Each: geomcheck findings, check() faults, stereo = RDKit CIP; one row saved.
import os, sys, io, contextlib
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), ".."))   # tests/geomcheck.py
from bondline import *
import geomcheck
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

def cip(smi):
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}

C = [("16-methylcyprenorphine", "C[C@H]1C[C@]23[C@@H]4[C@]5(C=C[C@@]2(C[C@@H]5C(C)(C)O)C(N1CC6CC6)CC7=C3C(=C(C=C7)O)O4)OC"),
     ("metopon", "C[C@]12C(=O)CC[C@@H]3[C@]14CCN([C@@H]3CC5=C4C(=C(C=C5)O)O2)C"),
     ("oxymorphone-6-spirohydantoin", "CN1CCC23[C@@H]4C5(CCC2(C1CC6=C3C(=C(C=C6)O)O4)O)C(=O)NC(=O)N5"),
     ("buprenorphine HCl", "C[C@]([C@H]1C[C@@]23CC[C@@]1([C@H]4[C@@]25CC[NH+]([C@@H]3CC6=C5C(=C(C=C6)O)O4)CC7CC7)OC)"
                           "(C(C)(C)C)O.[Cl-]"),
     ("ergocristine", "CC(C)[C@@]1(C(=O)N2[C@H](C(=O)N3CCC[C@H]3[C@@]2(O1)O)CC4=CC=CC=C4)NC(=O)[C@H]5CN([C@@H]6CC7=CNC8=CC=CC(=C78)C6=C5)C")]
ms = []
for name, smi in C:
    m = from_smiles(smi); S = Scene(Style()); S.add(m); ms.append(m)
    with contextlib.redirect_stdout(io.StringIO()): iss = S.check(quiet=True)
    fs = [f for f in geomcheck.check(S, smiles={0: smi}) if f["rule"] != "template"]
    got = {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
    print(f"{name}: geomcheck {[f['rule'] for f in fs] or 'OK'}, check() {len(iss)} "
          f"({'; '.join(sorted({str(i).split(' length')[0][:40] for i in iss}))}), stereo = CIP {got == cip(smi)}")
m = ms[1]; print("metopon 5-Me deg", round(float(ang(m[0].xy - m[1].xy))))
m = ms[3]; cl = next(a for a in m.atoms if a.label.startswith("Cl")); n = next(a for a in m.atoms if a.charge > 0)
print("Cl- from N+ BU", round(float(norm(cl.xy - n.xy)), 1), "nearest atom BU",
      round(float(min(norm(cl.xy - a.xy) for a in m.atoms if a is not cl)), 1))
S = Scene(Style()); S.row(ms[:3]); print(S.save("p113_morphinans.png", dpi=300)); S.check()
