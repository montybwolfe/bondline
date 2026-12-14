# Sweep of curly-arrow mechanisms (Friedel-Crafts, radical H abstraction, a 1,3-dipolar cycloaddition):
# 1. join() at a linear centre on the moving (smaller) fragment: CO2, an acylium, an isocyanate or a ketene taking a
#    third bond opens its two bonds to 120 deg (it was left a T, 90/90/180), as the larger fragment's linear centre did.
# 2. An H drawn onto a from_smiles carbon is one of its SMILES H: once a radical abstracts it, check() no longer says the
#    carbon radical has no room (NBS / allylic bromination), and still flags a radical written on a saturated carbon.
# 3. check() on textbook mechanisms: ozone's pi bond sent onto the wrong O (over its octet) is caught; a correct
#    Wheland intermediate is clean.
from bondline import *

def issues(S):
    S._build(); return S.check(quiet=True)

# 1. linear centres joined as the smaller fragment
for name, big, i, small in (("CO2", "[CH2-]CCCC", 0, "O=C=O"), ("acylium", "c1ccccc1", 0, "CC#[O+]"),
                            ("isocyanate", "CCCC[O-]", 4, "CN=C=O"), ("ketene", "CCCCCO", 5, "C=C=O")):
    m = from_smiles(big); e = from_smiles(small); nu = m.atoms[i]
    c = [a for a in e.atoms if len(e.nbrs(a)) == 2 and max(e.find(a, n).order for n in e.nbrs(a)) >= 2][0]
    m.merge(e); m.dock(c, nu, m.free_angle(nu), 1.9); m.join(nu, c)
    d = sorted(round(ang(n.xy - c.xy)) % 360 for n in m.nbrs(c))
    print(f"join onto {name}: angles at its centre", [round((d[(k + 1) % 3] - d[k]) % 360) for k in range(3)])

# Friedel-Crafts acylation: the acylium places the arene (attack()), the Wheland intermediate is drawn with join()
S = Scene(Style())
ac = Mol(); c = ac.atom("C", (0, 0), name="ca"); ac.attach(c, 180, "Me"); ac.attach(c, 0, "O", 3, name="oa"); ac["oa"].charge = 1
bz = from_smiles("C1=CC=CC=C1"); a0 = bz.atoms[0]; a1 = [n for n in bz.nbrs(a0) if bz.find(a0, n).order == 2][0]
ac.attack(a0, ac["ca"]); S.curly((a0, a1), ac["ca"]); S.curly((ac["ca"], ac["oa"]), ac["oa"])
w = ac.copy(); w.join(w[a0], w["ca"]); w.find(w[a0], w[a1]).order = 1; w.find(w["ca"], w["oa"]).order = 2
w["oa"].charge = 0; w[a1].charge = 1; w.attach(w[a0], None, "H")
S.validate(ac, w); S.row([ac, S.arrow(), w]); print("Friedel-Crafts:", issues(S) or "OK"); S.save("friedel_crafts.png")

# 2. radical H abstraction from a from_smiles carbon (allylic, as NBS does)
S = Scene(Style())
r = from_smiles("C1=CCCCC1"); ca = r.atoms[2]; h = r.attach(ca, None, "H")
br = Mol(); b = br.atom("Br", (0, 0), radical=True); r.merge(br); r.dock(b, h, ang(h.xy - ca.xy))
S.fish(b, Mid(h, b)); S.fish((ca, h), Mid(h, b)); S.fish((ca, h), ca)
q = r.copy(); q.unbond(q[ca], q[h]); q.join(q[b], q[h]); q[b].radical = False; q[ca].radical = True; hb = q.split(q[b]); hb.tidy()
S.validate(r, [q, hb]); S.row([r, S.arrow(), q, "+", hb]); print("allylic H abstraction:", issues(S) or "OK"); S.save("allylic_h.png")
S = Scene(Style()); m = from_smiles("CCC"); m.atoms[1].radical = True; S.row([m]); print("radical on a CH2:", issues(S))

# 3. ozone's pi bond sent onto the wrong O is caught
S = Scene(Style()); T = Mol(); ring = T.ring(5, rot=90)
for a, k, lab in zip(ring, ("oa", "ob", "oc", "c1", "c2"), "OOOCC"): a.name = k; a.label = lab
R = T.copy(); R.unbond(R["oc"], R["c1"]); R.unbond(R["c2"], R["oa"]); R.find(R["ob"], R["oc"]).order = 2; R.find(R["c1"], R["c2"]).order = 2
R["oa"].charge = -1; R["ob"].charge = 1
S.curly(R["oa"].lp(), Mid(R["oa"], R["c2"])); S.curly((R["c2"], R["c1"]), Mid(R["c1"], R["oc"])); S.curly((R["ob"], R["oc"]), R["oc"])
S.row([R, S.arrow(), T]); print("ozone, pi bond onto the far O:", [x[:70] for x in issues(S) if "electrons" in x])
