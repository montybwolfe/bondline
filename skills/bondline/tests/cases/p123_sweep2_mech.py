# Sweep 2 of curly-arrow mechanisms (Mitsunobu, pericyclic TSs, 1,3-dipolar, Grignard on an ester, epoxide opening):
# 1. SN2 on an alkoxyphosphonium (Mitsunobu, Appel): attack() reads O-P+ as the leaving group and comes in anti to it,
#    and join() keeps the centre's fragment in place when the nucleophile is the larger one, so the centre inverts.
# 2. R -> [TS]‡ -> P: check() compares the reactant's arrows with the product past a bracketed transition state, not
#    with the TS (whose dotted bonds read as none); a wrong arrow is still caught there.
# 3. A 1,3-dipole drawn bent for its cycloaddition (an azide) is not an sp centre to straighten; one not reacting is.
# 4. A diatomic split off (methoxide from a methyl ester) shows its carbon with its H: H3C-O-, never C-O-.
# 5. A charge keeps 1 pt clear of a lone pair turned to its arrow (the azide's terminal N-).
# 6. An epoxide opened with unbond() leaves its ring angle: check() names swing() with the turn, not release().
#    (Since sweep 3 unbond() spreads an opened three-membered ring itself, so this one needs no hint: [] below.)
from bondline import *

def issues(S):
    S._build(); return S.check(quiet=True)

# 1. Mitsunobu SN2 with benzoate: inversion
S = Scene(Style())
m = from_smiles("CC[C@@H](C)O[P+](C)(C)C"); c, o = m.atoms[2], m.atoms[4]
nu = from_smiles("[O-]C(=O)c1ccccc1"); k = nu.atoms[0]; m.merge(nu); m.attack(k, c)
S.curly(k.lp(), c); S.curly((c, o), o)
q = m.copy(); lg = q.release(q[o], q[c]); q.join(q[k], q[c]); q[k].charge = 0; lg[o].charge = -1
S.validate(m, [q, lg]); S.row([m, S.arrow(), q, "+", lg])
print("Mitsunobu:", stereo_report(m, quiet=True)["atoms"][c] if False else list(stereo_report(m)["atoms"].values()),
      "->", list(stereo_report(q)["atoms"].values()), issues(S) or "OK"); S.save("mitsunobu.png")

# 2. Diels-Alder through a drawn TS (forming bonds dotted)
def da(wrong=False):
    S = Scene(Style())
    P = Mol(); ring = P.ring(6, rot=30)
    for i, a in enumerate(ring): a.name = f"c{i}"
    P.find(P["c1"], P["c2"]).order = 2
    R = P.copy(); R.unbond(R["c3"], R["c4"]); R.unbond(R["c5"], R["c0"])
    for i, j, o_ in ((0, 1, 2), (1, 2, 1), (2, 3, 2), (4, 5, 2)): R.find(R[f"c{i}"], R[f"c{j}"]).order = o_
    S.curly((R["c0"], R["c1"]), (R["c1"], R["c2"])); S.curly((R["c2"], R["c3"]), Mid(R["c3"], R["c4"]))
    S.curly((R["c4"], R["c5"]), Mid(R["c5"], R["c0"]) if not wrong else R["c5"])
    T = P.copy(); T.find(T["c1"], T["c2"]).order = 1
    for i, j in (("c3", "c4"), ("c5", "c0")): T.find(T[i], T[j]).style = "dot"
    S.row([R, S.arrow(), T, S.arrow(), P]); S.brackets([T], charge="‡"); return S
S = da(); print("Diels-Alder via its TS:", issues(S) or "OK")
print("  a wrong arrow, compared past the TS:", [x[:60] for x in issues(da(True)) if "next step" in x][:2])

# 3. methyl azide + ethyne, the azide bent in the triazole's frame
def dipolar(arrows=True):
    S = Scene(Style()); Z = Mol(); rg = Z.ring(5, rot=90, labels={0: "N", 1: "N", 2: "N"})
    for i, a in enumerate(rg): a.name = f"t{i}"
    Z.attach(Z["t0"], None, "Me")
    R = Z.copy(); R.unbond(R["t2"], R["t3"]); R.unbond(R["t4"], R["t0"])
    R.find(R["t0"], R["t1"]).order = 2; R.find(R["t1"], R["t2"]).order = 2; R.find(R["t3"], R["t4"]).order = 3
    R["t1"].charge = 1; R["t2"].charge = -1
    if arrows:
        S.curly(R["t2"].lp(), Mid(R["t2"], R["t3"])); S.curly((R["t3"], R["t4"]), Mid(R["t4"], R["t0"])); S.curly((R["t0"], R["t1"]), R["t1"])
    P = Z.copy(); P.find(P["t1"], P["t2"]).order = 2; P.find(P["t3"], P["t4"]).order = 2
    S.row([R, S.arrow(above="Δ"), P]); return S, R
S, R = dipolar(); print("azide-alkyne cycloaddition:", issues(S) or "OK"); S.save("dipolar.png")
a = R["t2"]; c_, r_, _ = a._chg; d = min(norm(x - c_) for x in S._lp_geom(a, a.lps[0].angle)[1:]) - r_ - S.st.lp_r
print(f"  terminal N: white between its charge and lone pair {d:.2f} pt")
print("  the same azide bent with no arrows:", [x[:50] for x in issues(dipolar(False)[0]) if "sp centre" in x])

# 4. MeMgBr + methyl benzoate: the tetrahedral intermediate loses methoxide
S = Scene(Style())
t = from_smiles("COC([O-])(C)c1ccccc1"); oc, c, om = t.atoms[3], t.atoms[2], t.atoms[1]
S.curly(oc.lp(), Mid(oc, c)); S.curly((c, om), om)
k2 = t.copy(); k2.find(k2[c], k2[oc]).order = 2; k2[oc].charge = 0; meo = k2.release(k2[om], k2[c]); meo[om].charge = -1
S.validate(t, [k2, meo]); S.row([t, S.arrow(), k2, "+", meo])
print("methoxide leaving:", [x.label for x in meo.atoms], issues(S) or "OK")

# 6. methoxide opening an epoxide, the ring left as unbond() leaves it
S = Scene(Style())
m = from_smiles("CC1CO1"); ch, ch2, o = m.atoms[1], m.atoms[2], m.atoms[3]
meo = alkoxide("Me"); m.attack(meo, ch2); S.curly(meo.key.lp(), ch2); S.curly((ch2, o), o)
m2 = m.copy(); m2.unbond(m2[ch2], m2[o]); m2.join(m2[ch2], m2[meo.key]); m2[meo.key].charge = 0; m2[o].charge = -1
S.row([m, S.arrow(), m2]); print("epoxide opened, hint:", [x[x.index("(a ring"):][:80] for x in issues(S) if "unevenly" in x])
