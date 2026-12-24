# Sweep 4 s4-steps (the step helpers on shapes sweep 3 did not try):
# 1. An enolate alkylated join() before release(): join() judges room against the halide carbon's groups as release()
#    will turn them over (the leaving group gone), and release()'s umbrella goes ahead when it leaves the groups clearer
#    than they stand: no ring methyl on the alkyl group, no 60 deg angle; the centre still inverts.
# 2. check() reads which end of a pi bond an attack bonds from the next step (not from distance): an enolate's C=C onto
#    EtI is not called a 10-electron carbon.
# 3. A fused bicycle's fusion bond broken (a ring closure drawn product first): the ring left is redrawn regular.
# 4. A ring-closing SN2 drawn product first (copy, unbond(), attach() the leaving group): the reactant is drawn as the
#    one that inverts (an epoxide from a halohydrin, a 5-exo-tet THF, a thioether's episulfonium), check() clean of the
#    "retained" issue; the episulfonium's S, left with two bonds, opens to 120 deg (not the ring's 150).
# 5. A four-membered ring opened with unbond() (azetidinium, oxetanium) leaves no 90 deg angle and no T; a partner
#    docked for the next bond does not stop the spread (aziridinium + Cl- no longer strikes the N-methyl).
from bondline import *

def run(S):
    S._build(); return S.check(quiet=True) or []

def _S(m):
    S = Scene(Style()); S.row([m]); return S

def short(iss): return "OK" if not iss else [x[:70] for x in iss]

def angles(m, c):
    v = sorted(ang(n.xy - c.xy) % 360 for n in m.nbrs(c))
    return sorted(round((v[(k + 1) % len(v)] - v[k]) % 360) for k in range(len(v)))

print("== 1-2. enolate + alkyl iodide, join() then release() and release() then join()")
for rx, orders in (("CCI", ("jr",)), ("CC(C)CI", ("jr",)), ("CC[C@@H](C)I", ("jr", "rj"))):
    for order in orders:
        S = Scene(Style()); s = from_smiles("CC1=C([O-])CCCC1"); ca, cc, o = s[1], s[2], s[3]
        r = from_smiles(rx); I = [a for a in r.atoms if a.label == "I"][0]; cI = r.nbrs(I)[0]
        s.merge(r); s.attack(ca, cI)
        if rx == "CCI": S.curly(o.lp(), (o, cc)); S.curly((ca, cc), cI); S.curly((cI, I), I)   # (arrows: slow)
        p = s.copy()
        if order == "jr": p.join(p[ca], p[cI]); lg = p.release(p[I], p[cI])
        else: lg = p.release(p[I], p[cI]); p.join(p[ca], p[cI])
        p.find(p[ca], p[cc]).order = 1; p.find(p[cc], p[o]).order = 2; p[o].charge = 0; lg[I].charge = -1
        S.row([s, S.arrow(), p, "+", lg])
        gap = min(norm(x.xy - y.xy) for x in p.atoms for y in p.atoms if x is not y and not p.find(x, y))
        cfg = stereo_report(s, quiet=True)["atoms"].get(cI, "-") + "->" + stereo_report(p, quiet=True)["atoms"].get(p[cI], "-")
        print(f"  {rx:13} {order}: {cfg:4} closest non-bonded {gap:.2f} BU, angles at C-I carbon {angles(p, p[cI])},",
              "check", short(run(S)))

print("== 3. bicyclo[3.1.0]hexan-6-one's fusion bond broken: the six-ring is regular")
P = from_smiles("O=C1C2CCCC12"); R = P.copy(); R.unbond(R[2], R[6])
ring = R.ring_of(R.find(R[1], R[2])); n = len(ring)
print("  ring size", n, "inner angles", [round(abs(adiff(ang(ring[k - 1].xy - a.xy), ang(ring[(k + 1) % n].xy - a.xy))))
                                         for k, a in enumerate(ring)])
print("  C=O on the exterior bisector:", round(abs(adiff(ang(R[0].xy - R[1].xy), ang(2 * R[1].xy - R[2].xy - R[6].xy)))),
      "deg off; continuity", Scene.continuity(P, R, quiet=True) or "OK")

B = from_smiles("O[C@@H]1C[C@H](C)C[C@H]2C[C@H]21"); B2 = B.copy(); B2.unbond(B2[6], B2[8])   # (norcarane: a 7-ring left)
st = lambda m: [m.find(m[1], m[0]).style, m.find(m[3], m[4]).style]   # (C1's CIP label changes as C8 loses its branch)
print("  a norcarane opened: OH, Me bonds", st(B), "->", st(B2), "OH off the bisector",
      round(abs(adiff(ang(B2[0].xy - B2[1].xy), ang(2 * B2[1].xy - B2[2].xy - B2[8].xy)))), "check", short(run(_S(B2))))

print("== 4. ring-closing SN2 drawn product first: the reactant drawn inverts")
for prod, nu_at, c_at, X in (("C[C@H]1O[C@@H]1C", 2, 3, "Br"), ("C[C@H]1CCCO1", 5, 1, "Br"), ("CC[S+]1[C@@H](C)[C@@H]1C", 2, 5, "Cl")):
    S = Scene(Style()); P = from_smiles(prod); N, C = P[nu_at], P[c_at]
    R = P.copy(); R.unbond(R[N], R[C])
    if len(P.atoms) == 6: R.swing(R[N], R.nbrs(R[N])[0], -120)        # (open the chain out, as SKILL.md says)
    R.attach(R[C], None, X, name="x"); R[N].charge = -1 if N.label == "O" else 0
    S.curly(R[N].lp(), R[C]); S.curly((R[C], R["x"]), R["x"]); S.row([R, S.arrow(), P])
    print(f"  {prod:26} reactant {stereo_report(R, quiet=True)['atoms'].get(R[C], '-')} -> product",
          stereo_report(P, quiet=True)["atoms"].get(C, "-"), "angles at the nucleophile", angles(R, R[N]), "check", short(run(S)))

print("== 5. small rings opened by Cl- (attack, copy, unbond, join)")
for smi in ("C[C@@H]1CC[N+]1(C)C", "C[C@@H]1CC[OH+]1", "C[C@@H]1[C@@H](C)[N+]1(C)C"):
    S = Scene(Style()); m = from_smiles(smi); X = [a for a in m.atoms if a.charge > 0][0]; C = m[1]
    cl = m.attack(halide("Cl"), C)
    p = m.copy(); p.unbond(p[C], p[X]); p.join(p[cl], p[C]); p[cl].charge = 0; p[X].charge = 0
    S.row([p]); S.save(f"ring_open_{len(p.atoms)}.png", dpi=300) if "OH" in smi else None
    print(f"  {smi:26}", stereo_report(m, quiet=True)["atoms"].get(C, "-"), "->", stereo_report(p, quiet=True)["atoms"].get(p[C], "-"),
          "angles", [angles(p, a) for a in p.atoms if len(p.nbrs(a)) > 1][:4], "check", short(run(S)))
