# Sweep 3 s3-steps (the mechanism step helpers in every order a user might write them):
# 1. An SN2 at a ring stereocentre drawn join() then release() keeps the inversion (the wedge was dropped), and a
#    nucleophile docked by hand anti into the ring no longer turns the ring over (the other centre kept its configuration).
# 2. An SN2 drawn with unbond() (and split(), join() in either order) inverts as release() then join() does; join()'s
#    umbrella counts as a deliberate move for continuity(). An attack()ed centre join()ed before release() keeps its place.
# 3. A three-membered ring opened with unbond() (bromonium, epoxide) inverts the attacked centre and leaves no 60 deg
#    angle: trans-1,2-dibromocyclohexane and the anti diol, check() clean; a fused epoxide's wedged H is not "ambiguous".
# 4. attack() turns a fresh electrophile up to 60 deg off a crowded spot (an enolate's carbon): no group on the O-.
# 5. check() notes an SN2 whose product drops the stereocentre's wedge (bond() by hand).
# (check() is run only where a line says so, to keep the case fast.)
from bondline import *

def run(S, *steps, val=None):
    S._build(); iss = S.check(quiet=True); notes = [f["text"][:90] for f in S.findings if f["severity"] == "note"]
    v = S.validate(*val, quiet=True) if val else []
    return "OK" if not (iss or v) else iss + v, notes

def cip(m, a): return stereo_report(m, quiet=True)["atoms"].get(m[a], "-")

def sn2(smi, c, lg, order):
    S = Scene(Style()); s1 = from_smiles(smi); C, L = s1[c], s1[lg]
    if order == "dock": k = hydroxide().key; s1.merge(k.mol); s1.dock(k, C, ang(C.xy - L.xy))
    else: k = s1.attack(hydroxide(), C)
    S.curly(k.lp(), C); S.curly((C, L), L); s2 = s1.copy()
    if order == "jr": s2.join(s2[k], s2[C]); out = s2.release(s2[L], s2[C])
    elif order == "unbond": s2.unbond(s2[L], s2[C]); out = s2.split(s2[L]); s2.join(s2[k], s2[C])
    else: out = s2.release(s2[L], s2[C]); s2.join(s2[k], s2[C])
    s2[k].charge = 0; out[L].charge = -1; S.row([s1, S.arrow(), s2, "+", out])
    return S, s1, s2, out

print("== 1-2. SN2 orders: the centre inverts (R->S here), a ring's other centre (Me-C) stays")
for smi, c, lg, orders in (("C[C@@H]1CCCC[C@H]1Br", 6, 7, ("jr", "dock")), ("C[C@@H](Br)CC", 1, 2, ("unbond",))):
    row = []
    for order in orders:
        S, s1, s2, out = sn2(smi, c, lg, order); r = "OK"
        row.append(f"{order} {cip(s1, c)}->{cip(s2, c)}" + (f" Me-C {cip(s1, 1)}->{cip(s2, 1)}" if "1CCCC" in smi else "")
                   + ("" if r == "OK" else f" {r}"))
    print(f"  {smi:22}", "; ".join(row))
S, s1, s2, out = sn2("C[C@@H](Br)CC", 1, 2, "rj"); print("  continuity after the umbrella:", Scene.continuity(s1, s2, quiet=True) or "OK")

print("== 3. three-membered rings opened with unbond()")
for smi, nuf, name, orders in (("C1CC[C@@H]2[C@H](C1)[Br+]2", lambda: halide("Br"), "bromonium", ("unbond, join", "join, unbond")),
                               ("C[C@@H]1O[C@@H]1C", hydroxide, "cis-2,3-dimethyloxirane", ("unbond, join",))):
    for order in orders:
        S = Scene(Style()); s1 = from_smiles(smi); X = next(a for a in s1.atoms if a.label in ("O", "Br")); C1 = s1.nbrs(X)[0]
        k = s1.attack(nuf(), C1); S.curly(k.lp(), C1); S.curly((C1, X), X); s2 = s1.copy()
        if order[0] == "u": s2.unbond(s2[C1], s2[X]); s2.join(s2[k], s2[C1])
        else: s2.join(s2[k], s2[C1]); s2.unbond(s2[C1], s2[X])
        s2[k].charge = 0; s2[X].charge = 0 if X.label == "Br" else -1
        S.row([s1, S.arrow(), s2]); r = run(S, val=(s1, s2))[0] if order[0] == "u" and X.label == "Br" else "-"
        cs = sorted(v for v in stereo_report(s2, quiet=True)["atoms"].values())
        print(f"  {name:24} {order}: {cs} check {r}")
        if name == "bromonium" and order[0] == "u": S.save("bromonium.png", dpi=300)
for smi in ("C1CC[C@@H]2O[C@@H]2C1",):
    S = Scene(Style()); S.row([from_smiles(smi)]); print(f"  {smi} alone: check {run(S)[0]}")

print("== 4. enolate + (R)-2-iodobutane: attack() places the halide clear of the O-")
e = from_smiles("CC1=C([O-])CCCC1"); ca = e[1]; rx = from_smiles("CC[C@@H](C)I"); hal = list(rx.atoms); cI, I = rx[2], rx[4]
e.merge(rx); e.attack(ca, cI)
gap = min(norm(p.xy - q.xy) for p in hal for q in (e[0], e[2], e[3]))
print(f"  nearest halide atom to the enolate's O, C2, Me: {gap:.2f} BU")
for order in ("rj", "jr"):
    s2 = e.copy(); s3 = s2.copy()
    if order == "rj": lg = s3.release(s3[I], s3[cI]); s3.join(s3[ca], s3[cI])
    else: s3.join(s3[ca], s3[cI]); lg = s3.release(s3[I], s3[cI])
    s3.find(s3[ca], s3[2]).order = 1; s3.find(s3[2], s3[3]).order = 2; s3[3].charge = 0
    print(f"  alkylation {order}: C2' {stereo_report(s2, quiet=True)['atoms'].get(s2[cI], '-')} -> "
          f"{stereo_report(s3, quiet=True)['atoms'].get(s3[cI], '-')}")

print("== 5. SN2 product drawn with bond() by hand, the wedge lost")
S = Scene(Style()); s1 = from_smiles("C[C@@H]1CCCC[C@H]1Br"); C, L = s1[6], s1[7]; k = s1.attack(hydroxide(), C)
S.curly(k.lp(), C); S.curly((C, L), L); s2 = s1.copy(); s2.unbond(s2[L], s2[C]); out = s2.split(s2[L]); s2.bond(s2[k], s2[C])
s2[k].charge = 0; out[L].charge = -1; S.row([s1, S.arrow(), s2, "+", out]); print(" ", run(S)[1])
