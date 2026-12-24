# Audit of the ChemDraw export (1.2.0). A bond to a hidden atom (a Newman projection's back bonds, a floating
# substituent's bond) is kept as drawn (it was left out of the file); a label's superscript (R1, 13C, Pd^II, tBu's t) is
# set as a superscript (ChemDraw's formula face made it a subscript: R1, 13CH3); a long smooth curve (an energy profile)
# keeps its shape (it was cut to a dozen points, losing the flat levels); an aminium radical cation's radical goes on its
# N (a reader added an H instead); Style(charge="plain") writes each charge once (a symbol and the same text before);
# an unequal equilibrium's halves are where the PNG has them (staggered; <<=> also a bit short).
import re
import numpy as np
import xml.etree.ElementTree as ET
from bondline import *
from rdkit import Chem, RDLogger
from rdkit.Chem import rdChemDraw
RDLogger.DisableLog("rdApp.*")

def page(S):
    (x0, y0, x1, y1), prims, texts = S.bbox()
    return (lambda p: (p[0] - x0 + 4 + 36, y1 + 4 - p[1] + 36)), prims, texts

def curves(x): return [np.array([float(v) for v in c.split()]).reshape(-1, 2) for c in re.findall(r'CurvePoints="([^"]*)"', x)]

print("== Newman projection and a floating substituent: every drawn bond is in the file")
S = Scene(Style()); n = Mol(); n.newman(["Me", "H", "H"], ["Me", "H", "H"])
f = Mol(); r = f.ring(6, (0, 0), kekule=True); f.floating(r[0], r[1], "R^1")
S.row([n, f]); S.save("hidden.png"); x = S.save_cdxml(); T, prims, _ = page(S)
for m, what in ((n, "Newman back bonds"), (f, "floating bond")):
    hid = [b for b in m.bonds if (b.a.hidden or b.b.hidden) and not getattr(b.a, "_eta", None) and not b._endon]
    ends = [np.array([T(q) for q in (pr[1][0], pr[1][-1])]) for b in hid for pr in b._prims if pr[0] == "line"]
    found = sum(any(len(c) >= 2 and np.allclose(c[[1, -2]], e, atol=0.01) for c in curves(x)) for e in ends)
    print(f"   {what}: {len(hid)} drawn, {found} in the file")

print("== label superscripts: (text, ChemDraw face) of each label run")
S = Scene(Style()); m = Mol(); c = m.atom("C", (0, 0))
for i, lab in enumerate(["R^1", "^{13}CH3", "tBu", "CO2Me"]): m.attach(c, 45 + 90 * i, lab)
m2 = Mol(); p = m2.atom("Pd^{II}", (0, 0)); m2.attach(p, 0, "Cl")
S.row([m, m2]); S.save("labels.png"); root = ET.fromstring(S.save_cdxml().encode())
for t in root.iter("t"):
    if t.get("LabelJustification"): print("  ", [(s.text, s.get("face")) for s in t.iter("s")])

print("== energy profile: the exported curve against the drawn one")
S = Scene(Style()); S.profile([("A", 0), ("TS1", 80), ("I", 20), ("TS2", 60), ("P", -40)], scale=20)
S.save("profile.png"); x = S.save_cdxml(); T, prims, _ = page(S)
P = np.array([T(q) for q in max((pr[1] for pr in prims if pr[0] == "line"), key=len)])
C = max(curves(x), key=len); tt = np.linspace(0, 1, 200)[:, None]
Q = np.vstack([(1 - tt) ** 3 * C[3 * k + 1] + 3 * (1 - tt) ** 2 * tt * C[3 * k + 2] + 3 * (1 - tt) * tt ** 2 * C[3 * k + 3] + tt ** 3 * C[3 * k + 4]
               for k in range(len(C) // 3 - 1)])
dev = max(float(np.min(np.hypot(*(Q - q).T))) for q in P)
print(f"   drawn points {len(P)}, anchors {len(C) // 3}, largest gap {dev:.2f} pt (< 0.15: {dev < 0.15})")

print("== an aminium radical cation and Style(charge='plain'): read back, charge marks")
S = Scene(Style(charge="plain")); rc = Mol(); a = rc.atom("NMe2", (0, 0)); a.charge = 1; a.radical = True; rc.attach(a, 0, "Ph")
S.row([rc, from_smiles("C[N+](C)(C)C"), from_smiles("CC(=O)[O-]")]); S.save("plain.png"); x = S.save_cdxml()
for mm in rdChemDraw.MolsFromChemDrawBlock(x):
    print("  ", Chem.MolToSmiles(mm), "radical electrons", sum(at.GetNumRadicalElectrons() for at in mm.GetAtoms()))
print("   charge symbols", len(re.findall(r'SymbolType="(?:Plus|Minus)"', x)), "| charge texts", len(re.findall(r">[+−]</s>", x)))

print("== equilibrium arrows: each half's tail and head as drawn (pt)")
for k in ("<=>>", "<<=>"):
    for v in (False, True):
        S = Scene(Style()); S.row([from_smiles("CC"), S.arrow(kind=k, vertical=v), from_smiles("CO")]); x = S.save_cdxml()
        T, prims, _ = page(S); ax = 1 if v else 0
        drawn = sorted((round(min(T(q)[ax] for q in pr[1]), 2), round(max(T(q)[ax] for q in pr[1]), 2)) for pr in prims if pr[0] == "poly")
        out = sorted(tuple(sorted(round(float(e.get(h).split()[ax]), 2) for h in ("Tail3D", "Head3D"))) for e in ET.fromstring(x.encode()).iter("arrow"))
        print(f"   {k} {'vertical' if v else 'level'}: same {drawn == out}", out)
try: S.save("m.cdxml", layout="m.json")
except ValueError as e: print("a layout map of a .cdxml:", e)
