# Sweep 3, s3-export (whole figures exported every way). Every kind of figure was saved as PNG, SVG, PDF, CDXML and a
# layout map and compared; what this pins: the layout map's box of an orbital lobe and of a stroked circle (a Newman
# projection) holds its outline (half a line was outside), a ring letter and a frame carry their text, and a second
# pathway's ΔG arrow says path 2 (it read as the main path's arrow between the same points). A molecule laid out like=
# another keeps its sp centres straight (a nitrile like= its aldehyde, an aryl alkyne like= a scope core, an ynoic
# acid: they were bent to 120 deg onto the reference's chain). And energies from ORCA 6.1 output: a profile from an
# OptTS+Freq job (its last frequency block, one imaginary mode) and a minimum.
import os, gzip, json
import numpy as np
from bondline import *

print("== layout map: a lobe's box holds its outline; ring text, frame label, path2 arrow")
S = Scene(Style())
al = from_smiles("C=C[CH2+]")
for k, a in enumerate(al.atoms): S.orbital(a, "p", 90, shade="up" if k != 1 else "down")
nw = Mol(); nw.newman(["Me", "H", "H"], ["Me", "H", "H"], back_rot=270)
bz = from_smiles("c1ccccc1", abbrev=False); S.ring_text(bz.atoms, "A")
S.row([al, nw, bz]); S.frame([bz], label="B")
S.save("p129_map.png", dpi=300, layout="p129_map.json")
L = json.load(open("p129_map.json")); W, H = L["size_px"]
from PIL import Image
ink = np.asarray(Image.open("p129_map.png").convert("L")) < 200
for e in L["elements"]:
    if e["kind"] == "orbital":                     # (the rows just above and below its box: the bonds pass level)
        x0, x1 = int(e["left"][0] * W), int(np.ceil(e["left"][1] * W)); y0, y1 = int(e["top"][0] * H), int(np.ceil(e["top"][1] * H))
        print(f"  orbital lobe ink just above or below its box: {int(ink[y0 - 6:y0, x0:x1].sum() + ink[y1 + 1:y1 + 7, x0:x1].sum())} px")
    if e["kind"] in ("ring text", "frame"): print(f"  {e['kind']:14} text {e.get('text')!r}")
S.check()
S = Scene(Style())
S.profile([("A", 0), ("TS1", 95), ("I", 60), ("TS2", 70), ("P", -15)], deltas=[(0, 1)],
          path2=[None, "skip", ("TS'", 120), "skip", None], deltas2=[(0, 2)], height=8)
S.save("p129_profile.png", dpi=200, layout="p129_profile.json")
for e in json.load(open("p129_profile.json"))["elements"]:
    if e["kind"] == "energy arrow": print("  energy arrow", e["points"], "path", e.get("path", 1))

print("== like=: sp centres stay straight (check() was naming each bent one)")
gen = from_smiles("C[C@H](O)[*:1]", labels={3: "Ar"}); ald = from_smiles("CC(C)CC=O")
S = Scene(Style()); row = [ald]
for smi, ref in [("CC(C)CC#N", ald), ("CC(C)CC#CC", ald), ("CC(C)CC=C=C", ald), ("C[C@H](O)C#Cc1ccccc1", gen),
                 ("OC(=O)C#CC(C)(C)O", gen)]:
    m = from_smiles(smi, like=ref); row.append(m)
    sp = [a for a in m.atoms if len(m.nbrs(a)) == 2 and any(b.order == 3 for b in m.bonds if a in (b.a, b.b))
          or len(m.nbrs(a)) == 2 and all(b.order == 2 for b in m.bonds if a in (b.a, b.b))]
    angs = [abs(adiff(ang(m.nbrs(a)[0].xy - a.xy), ang(m.nbrs(a)[1].xy - a.xy))) for a in sp]
    print(f"  {smi:24} sp angles {[round(x) for x in angs]}")
S.row(row); S.check(); S.save("p129_like.png", dpi=300)

print("== ORCA 6.1: OptTS+Freq (Calc_Hess first: the last block is read) and a minimum with that file's format")
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "qm")
ts = read_calc(os.path.join(D, "orca_sn2_identity_ts.out.gz")); print(" ", ts, ts.imag, ts.T, ts.charge, ts.atoms)
s = gzip.open(os.path.join(D, "orca_sn2_identity_ts.out.gz"), "rt").read()
s = s.replace("-343.71 cm**-1  ***imaginary mode***", " 343.71 cm**-1").replace("-463.21 cm**-1  ***imaginary mode***", " 463.21 cm**-1")
s = s.replace("Final Gibbs free energy         ...   -960.28182960 Eh", "Final Gibbs free energy         ...   -960.30000000 Eh")
open("p129_min.out", "w").write(s)
S = Scene(Style())
pf = S.profile_calc([("Cl^{−} + CH_3Cl", "p129_min.out"), (None, os.path.join(D, "orca_sn2_identity_ts.out.gz")), ("ClCH_3 + Cl^{−}", "p129_min.out")],
                    deltas=[(0, 1)])
print(" ", pf["calc"]); S.check(); S.save("p129_orca.png", dpi=200)
