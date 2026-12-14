# Sweep 2 s2-api (the documented API followed literally). An energy profile's guide that crosses another ΔG arrow is
# broken there with the margin it keeps from the profile's own lines (it ran through the arrow's head); scope_values()
# takes an entry as scope() does (numbers as numbers, headers matched; it raised TypeError on an int) and
# scope_product() reads a one-site core's value given as R, Ar or X as scope() does (it raised "no value for R1");
# ring_fuse(side=) towards the inside of the ring a-b is in is a ValueError (it returned the ring's own atoms, adding
# nothing, with check() OK).
from bondline import *
import numpy as np, io, contextlib

print("== profile: guides broken where they cross another ΔG arrow")
S = Scene(Style())
pf = S.profile([("R", 0), ("TS", 90.5), ("P", -12.25)], style="levels", deltas=[(0, 1), (0, 2), (1, 2, "custom")],
               scale=True, quantity="H")
S.save("profile_guides.png", dpi=300); S.check()
B = S.st.bond
for g in pf["dgeo"]:
    for h in pf["dgeo"]:
        if h is g: continue
        ink = [(h["lo"], h["hi"])] if h["a0"] >= h["lo"] else [(h["a0"], h["lo"]), (h["hi"], h["a1"])]
        for g0, g1, y in g["guides"]:
            if min(g0, g1) < h["x"] < max(g0, g1) and any(u + 1e-6 < y < v - 1e-6 for u, v in ink):
                prims = [p for p in S._profile_prims(pf) if p[0] == "line" and len(p[1]) == 2 and abs(p[1][0][1] - y) < 1e-6
                         and abs(p[1][1][1] - y) < 1e-6 and p[4] is not None]
                gap = min(min(abs(q[0] - h["x"]) for q in p[1]) for p in prims)
                hit = any(min(p[1][0][0], p[1][1][0]) < h["x"] < max(p[1][0][0], p[1][1][0]) for p in prims)
                print(f"  guide of ({g['i']}, {g['j']}) at y {y / B:+.2f} BU crosses arrow ({h['i']}, {h['j']}): "
                      f"drawn across it {hit}, nearest dash end {gap / B:.2f} BU from it")

print("== scope_values() and scope_product() take entries as scope() does")
print(" ", scope_values({"no": 3, "yield": 76, "ee": 92}))
print(" ", scope_values({"Yield (%)": "76^{b}", "er": "95:5", "dr": ">20:1"}))
print(" ", scope_product("O[C@@H]([*:1])C", {"R": "4-FC6H4"}), scope_product("O[C@@H]([*:1])C", {"Ar": "Ph"}))

print("== ring_fuse(side=) into the ring a-b is already in")
for side in (None, -1, 1):
    m = Mol(); r = m.ring(6, (0, 0))
    try: new = m.ring_fuse(r[0], r[1], 6, **({} if side is None else {"side": side})); print(f"  side={side}: {len(m.atoms)} atoms")
    except ValueError as e: print(f"  side={side}: ValueError: {e}")

print("== SN2 drawn join() then release(): the other groups turn over as with release() then join()")
for smi in ("C[C@H](Br)CC", "F[C@H](Cl)Br"):
    out = {}
    for order in ("join first", "release first"):
        s1 = from_smiles(smi); s1.merge(from_smiles("[OH-:1]")); C = s1[1]; L = s1[2] if smi[0] == "C" else s1[3]
        s1.attack(s1.map(1), C); s2 = s1.copy()
        if order == "join first": s2.join(s2.map(1), s2[C]); s2.release(s2[L], s2[C])
        else: s2.release(s2[L], s2[C]); s2.join(s2.map(1), s2[C])
        s2.map(1).charge = 0
        c = s2[C]; ang_ = sorted(round(float(np.degrees(np.arctan2(*(n.xy - c.xy)[::-1]))) % 360) for n in s2.nbrs(c))
        out[order] = (ang_, stereo_report(s2, quiet=True)["atoms"][c])
    print(f"  {smi:14} {out}")
