# A pinane's CH2 bridge (C7) drawn. First both its bonds were the bridgeheads' hashes, meeting at a shallow apex just
# under C6: zoomed, a letter "V" in a row of hash bars. Now drawn as textbooks draw alpha-pinene: the six-ring with C6 a
# hexagon, its gem-dimethyl a V on top, C7 a plain corner near the middle (the four-ring a rhombus), and the
# bridgeheads' marks wedges to C6 (in front; the drawing turned over where they would be hashes, so the enantiomers are
# mirror images).
# 1. (+)- and (-)-alpha-pinene (PubChem CID 82227, 440968), (-)-beta-pinene (440967), verbenone (92874),
#    (+)-2,10-epoxypinane (87749: its spiro oxirane an equilateral triangle outside C2; RDKit squashed it): check() OK,
#    R/S = CIP, C7's two bonds plain and meeting at a real angle, the bridgeheads' marks wedges to C6, and every atom of
#    the pinane within half a double bond's spacing (1.4 pt) of a stroke of its own bonds
# 2. camphor: its back bridge (a plain C5-C6 bond between the hashes) keeps the hashes' clearance at C5 and C6
from bondline import *
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
def cip(smi):
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
def got(m):
    return {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
def reach(S, m):                                          # each bare vertex's distance (pt) to its bonds' nearest stroke
    out = {}
    for a in (a for a in m.atoms if not a.drawn):
        P = np.asarray(S.P(a), float); best = 1e9
        for b in (b for b in m.bonds if a in (b.a, b.b)):
            for pr in b._prims:
                pts = [np.asarray(x, float) for x in pr[1]]
                for p, q in list(zip(pts, pts[1:])) + ([(pts[-1], pts[0])] if pr[0] == "poly" else []):
                    d = q - p; t = min(1.0, max(0.0, float((P - p) @ d / (d @ d)))) if d @ d > 1e-12 else 0.0
                    best = min(best, float(np.linalg.norm(P - p - d * t)))
        out[a.name] = best
    return out

P = (("(+)-alpha-pinene", "CC1=CC[C@@H]2C[C@H]1C2(C)C", 5), ("(-)-alpha-pinene", "CC1=CC[C@H]2C[C@@H]1C2(C)C", 5),
     ("(-)-beta-pinene", "CC1([C@H]2CCC(=C)[C@@H]1C2)C", 8), ("verbenone", "CC1=CC(=O)[C@H]2C[C@@H]1C2(C)C", 6),
     ("2,10-epoxypinane", "CC1([C@@H]2CC[C@]3([C@H]1C2)CO3)C", 7))
ms = [from_smiles(smi) for _, smi, _ in P]
S = Scene(Style()); S.row(ms, gap=1.2); print(S.save("pinane_bridge.png", dpi=300)); S.check()
for (name, smi, c7), m in zip(P, ms):
    h = Chem.MolFromSmiles(smi).GetSubstructMatch(Chem.MolFromSmarts("C~C1(~C)~C2~C~C~C~C1~C2")); assert h[8] == c7
    r = reach(S, m); far = max(h, key=r.get)
    u, v = (m[k].xy - m[c7].xy for k in (h[3], h[7]))
    a7 = np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))
    mk = sorted(f"{b.style} {'C6' if m[h[1]] in (b.a, b.b) else 'C7' if m[c7] in (b.a, b.b) else 'ring'}"
                for b in m.bonds if b.style != "plain" and {b.a, b.b} & {m[h[3]], m[h[7]]})
    ep = [round(float(np.linalg.norm(b.a.xy - b.b.xy)), 2) for b in m.bonds if m.ring_of(b, 3)]
    print(f"{name}: stereo = CIP {got(m) == cip(smi)}, C7 bonds {sorted(b.style for b in m.bonds if m[c7] in (b.a, b.b))} "
          f"at {a7:.0f} deg, bridgehead marks {mk}, farthest pinane atom {r[far]:.2f} pt from a stroke"
          + (f", oxirane bonds {sorted(ep)}" if ep else ""))
    assert all(r[k] <= S.st.dbl / 2 + 0.05 for k in h), (name, r)
    assert a7 > 100 and mk == ["wedge C6", "wedge C6"], (name, a7, mk)

m = from_smiles("CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2")       # camphor: C5 and C6 have the plain bond between them
S = Scene(Style()); S.row([m]); S.save("camphor.png", dpi=300); S.check()
r = reach(S, m)
print("camphor: back bridge", {k: round(r[k], 2) for k in (4, 5)}, "| hashes end",
      [round(float(np.linalg.norm(np.asarray(b._prims[-1][1], float).mean(0) - S.P(b.b))), 2)
       for b in m.bonds if b.style == "hash"], "pt short of the back bridge")
