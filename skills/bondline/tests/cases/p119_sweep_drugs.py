# Named-compound sweep (1.2.0, s-drugs: bondline/tests/data/named/drugs.tsv, tools/geomcheck_templates.py --set named).
# 1. a salt laid out by CoordGen (no template) kept its parts where CoordGen set them, as close as 0.9 BU: amlodipine
#    besylate's acid on its ethyl ester, HATU's PF6- on an NMe2, Selectfluor's two BF4- stacked on the cation, Pd(OAc)2's
#    acetates on one another (check(): "sits 0.9-1.2 BU from ... but no bond joins them"). Parts that touch are now set
#    side by side, 2 BU apart, as a templated salt's are; a 2:1 salt's second copy is no longer 3 BU off (one slide
#    brings the nearest pair to the gap); lone atoms with no bond (C.O) are left as they were
# 2. check() called a hypervalent halogen a valence fault (DMP, IBX: "I uses 5, expected 1"); a halogen using 3, 5 or 7
#    is allowed, an iodine with two bonds is still named
# 3. an end atom's label on a bond at a trigonal centre (kainic acid, CID 10255: the acid's HO on the isopropenyl's =CH2)
#    trades places with the centre's other end atom (its C=O) when that clears it
from bondline import *
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

def frags(m):
    seen, out = set(), []
    for a in m.atoms:
        if a.uid not in seen: f = m.frag(a); seen.update(x.uid for x in f); out.append(f)
    return out
def nearest(m):
    fr = frags(m)
    return min(float(np.hypot(*(x.xy - y.xy))) for i, f in enumerate(fr) for g in fr[i + 1:] for x in f for y in g)

salts = {"amlodipine besylate": "CCOC(=O)C1=C(NC(=C(C1C2=CC=CC=C2Cl)C(=O)OC)C)COCCN.C1=CC=C(C=C1)S(=O)(=O)O",
         "HATU": "CN(C)C(=[N+](C)C)N1C2=C(N=CC=C2)[N+](=N1)[O-].F[P-](F)(F)(F)(F)F",
         "Selectfluor": "[B-](F)(F)(F)F.[B-](F)(F)(F)F.C1C[N+]2(CC[N+]1(CC2)CCl)F",
         "Pd(OAc)2": "CC(=O)[O-].CC(=O)[O-].[Pd+2]",
         "metformin HCl": "CN(C)C(=N)N=C(N)N.Cl",
         "methane, water": "C.O"}
ms = []
for name, smi in salts.items():
    m = from_smiles(smi); ms.append(m); S = Scene(); S.add(m)
    print(f"{name}: {len(frags(m))} parts, nearest {nearest(m):.2f} BU, check() issues {len(S.check(quiet=True))}")
S = Scene(Style()); S.row(ms[:4], gap=1.5); print(S.save("salts.png", dpi=300)); S.check()

hv = {"DMP": "CC(=O)OI1(C2=CC=CC=C2C(=O)O1)(OC(=O)C)OC(=O)C", "IBX": "C1=CC=C(C(=C1)C(=O)O)I(=O)=O",
      "PhI(OAc)2": "CC(=O)OI(OC(C)=O)c1ccccc1"}
ms = [from_smiles(s) for s in hv.values()]
for name, m in zip(hv, ms):
    S = Scene(); S.add(m); print(name, "check:", S.check(quiet=True) or "OK")
S = Scene(); m = Mol(); a = m.atom("C", (0, 0)); i = m.atom("I", (1, 0)); c = m.atom("C", (2, 0)); m.bond(a, i); m.bond(i, c)
S.add(m); print("C-I-C (no charge):", [x[:40] for x in S.check(quiet=True) if "valence" in x])

ka = "CC(=C)[C@H]1CN[C@@H]([C@H]1CC(=O)O)C(=O)O"
m = from_smiles(ka); S = Scene(Style()); S.add(m)
print("kainic acid: labels on bonds", [x for x in S.check(quiet=True) if "runs into label" in x],
      "| stereo = CIP:", {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()} ==
      {a.GetIdx(): a.GetProp("_CIPCode") for a in (lambda r: (rdCIPLabeler.AssignCIPLabels(r), r)[1])(Chem.MolFromSmiles(ka)).GetAtoms()
       if a.HasProp("_CIPCode")})
print(S.save("kainic.png", dpi=300)); S.check()
