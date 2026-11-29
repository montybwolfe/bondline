# Mol state and editing: join(style="dative") and bond() restyles keep the caller's a->b (donor, narrow end);
# deloc(), persp_ring() and newman() drawings follow their atoms through merge(), split() and remove(); merge()
# gives a merged copy of a molecule already in the Mol new uids; deloc() on a Kekulé ring makes its bonds single;
# rotate() and flip() take pinned marks, perspective-ring frames, bond sides and label sides with the atoms;
# swing() and release() refuse a ring bond's branch (before any change), a swing two bonds out still works; transfer()
# and dock() record their moves; a salt's counter-ion (also one merged by hand) moves with the ion that deprotonate(),
# attack(), protonate() and dock() place, and those refuse two partners in one molecule; a reagent Mol already merged
# into another molecule is refused (attack(), deprotonate(), protonate()), not taken from it;
# bridge() without away= bulges to the side with more room; a.charge, a.partial and bond styles are checked as set.
from bondline import *

print("== dative and wedge bonds keep the caller's direction")
S = Scene(Style())
m = Mol(); n = m.atom("NH3", (0, 0)); b = m.atom("B", (3, 0)); [m.attach(b, t, "F") for t in (90, 210, 330)]
bd = m.join(n, b, style="dative")
k = Mol(); pd = k.atom("Pd", (0, 0)); k.ligate(pd, "sqpl", E="Cl", W="Cl", N="PPh3"); p = k.atom("PPh3", (0, -3))
bd2 = k.join(p, pd, style="dative")
q = Mol(); x = q.atom("OH", (0, -1)); c = q.attach(x, 90); q.attach(c, 150); q.attach(c, 30); w = q.bond(c, x, style="wedge")
v = Mol(); y = v.atom("Br", (0, -1)); wv = v.bond(v.attach(y, 90), y, style="wavy")
hq = Mol(); y = hq.atom("OH", (0, -1)); c = hq.attach(y, 90); hq.attach(c, 150); hq.attach(c, 30); hs = hq.bond(c, y, style="hash")
r = Mol(); bn = r.atom("BF3", (0, 0)); nn = r.attach(bn, 0, "NMe3"); rd = r.bond(nn, bn, style="dative")
print("join(N, B, dative):", bd.a, "->", bd.b, "| join(P, Pd, dative):", bd2.a, "->", bd2.b)
print("restyled, on a bond stored the other way: bond(C, O, wedge) narrow end", w.a, "| bond(C, O, hash)", hs.a,
      "| bond(C, Br, wavy)", wv.a, "| bond(N, B, dative) donor", rd.a)
S.row([m, k, q, r]); print(S.save("dative.png", dpi=300)); S.check()

print("== deloc(), persp_ring() and newman() drawings follow their atoms through merge(), split() and remove()")
S = Scene(Style())
cp = Mol(); r = cp.ring(5); cp.deloc(r, charge=-1)
host = Mol(); c = host.atom("C", (4, 0)); host.attach(c, 0, "Br"); host.merge(cp)
fe = Mol(); fe.sandwich("Fe"); h2 = Mol(); h2.merge(fe)
nw = Mol(); nw.newman(["H", "Me", "H"], ["Me", "H", "H"]); h3 = Mol(); h3.merge(nw)
salt = Mol(); r2 = salt.ring(5); salt.deloc(r2, charge=-1); na = salt.atom("Na", (3, 0)); na.charge = 1; cp2 = salt.split(r2[0])
gone = Mol(); gone.attach(gone.atom("C", (0, 0)), 0, "Br"); r3 = gone.ring(5, center=(3, 0)); gone.deloc(r3, -1); gone.remove_frag(r3[0])
f = lambda m: "".join(f"{k}{v}" for k, v in sorted(formula(m)[0].items())) + f" {formula(m)[1]:+d}"
print("merged Cp-:", f(host), "| merged ferrocene rings, ellipses:", len(getattr(h2, "_persp", [])), len(getattr(h2, "_deloc", [])), "| merged Newman circles:",
      len(getattr(h3, "_newman", [])), "| split Cp-:", f(cp2), "and", f(salt), "| Cp- removed:", f(gone))
S.row([h2, h3, cp2, "+", salt]); print(S.save("hybrids.png", dpi=200)); S.check()

print("== merge() gives a merged copy of a molecule already here new uids (a self-aldol)")
S = Scene(Style())
ald = from_smiles("CC=O"); s2 = ald.copy()                    # the enolate, made from a copy of the same aldehyde
s2.find(s2[0], s2[1]).order = 2; s2.find(s2[1], s2[2]).order = 1; s2[2].charge = -1
s2.merge(ald); E = s2["1'"]; s2.attack(s2[0], E)
S.curly(s2[2].lp(), (s2[2], s2[1])); S.curly((s2[0], s2[1]), E); S.curly((E, s2["2'"]), s2["2'"])
s3 = s2.copy(); s3.find(s3[0], s3[1]).order = 1; s3.find(s3[1], s3[2]).order = 2; s3[2].charge = 0
s3.join(s3[0], s3["1'"]); s3.find(s3["1'"], s3["2'"]).order = 1; s3["2'"].charge = -1
print("uids unique:", len({a.uid for a in s2.atoms}) == len(s2.atoms), "| s3[E] is", s3[E],
      "| atoms in the aldolate:", len(s3.frag(s3[0])))
S.validate(s2, s3)

print("== deloc() on a Kekulé ring: the circle replaces its double bonds")
S = Scene(Style())
kb = Mol(); kb.deloc(kb.ring(6, kekule=True)); sb = from_smiles("c1ccccc1"); sb.deloc(sb.atoms)
print("Kekulé ring + deloc:", f(kb), "orders", sorted(b.order for b in kb.bonds), "| SMILES benzene + deloc:", f(sb))
S.row([kb, sb]); print(S.save("deloc.png", dpi=200)); S.check()

print("== rotate() turns pinned marks, lone pairs and perspective-ring frames with the atoms")
S = Scene(Style())
ro = Mol(); c = ro.atom("C", (0, 0)); o = ro.attach(c, 30, "O"); ro.attach(c, 150); o.charge = -1; o.charge_at = 90; o.lp(-30)
ro.rotate(120)
fr = Mol(); _, (ft, _b) = fr.sandwich("Fe"); fr.rotate(90); fs = fr.attach(ft[2], None, "COMe")   # straight out of the ring
tb = Mol(); ti, _ = tb.sandwich("Ti", bend=130); tb.rotate(90); cl = tb.ligate(ti, "bent", up="Cl", down="Cl")
print("C-O at", round(ang(o.xy - c.xy)) % 360, "charge_at", o.charge_at % 360, "lone pair", o.lps[0].angle % 360,
      "| ferrocene ring tilts", [round(r["tilt"]) % 360 for r in getattr(fr, "_persp", [])], "COMe at", round(ang(fs.xy - ft[2].xy)) % 360,
      "| bent Cl at", sorted(round(ang(x.xy - ti.xy)) % 360 for x in cl.values()))
S.row([ro, fr, tb]); print(S.save("rotate.png", dpi=200)); S.check()

print("== flip() mirrors bond sides and label sides, and keeps a perspective ring's depth wedges")
S = Scene(Style())
al = Mol(); a0 = al.atom("C", (0, 0)); a1 = al.attach(a0, 30); a2 = al.attach(a1, -30); al.deloc([a0, a1, a2], charge=1)
s0 = [b.side for b in al.bonds]; al.flip(vertical=True)
lm = Mol(); c = lm.atom("C", (0, 0)); lm.attach(c, 30); nm = lm.attach(c, 150, "NMe2"); nm.ldir = "left"; lm.flip()
af = Mol(); M, (top, bot) = af.sandwich("Fe"); af.attach(top[4], None, "COMe"); af.flip()
print("allyl partial sides", s0, "->", [b.side for b in al.bonds], "| ldir left ->", nm.ldir,
      "| flipped ring edges:", sorted(b.style for b in af.bonds if b.a in top and b.b in top))
sd = Mol(); d0 = sd.atom("C", (0, 0)); d1 = sd.attach(d0, 30); d2 = sd.attach(d1, -30, order=2, side="right"); sd.attach(d2, 30); sd.flip()
vf = Mol(); c = vf.atom("C", (0, 0)); vx = vf.attach(c, 90, "NMe2"); vf.attach(c, 210); vf.attach(c, 330); vx.ldir = "up"; vf.flip(vertical=True)
lf = Mol(); ln = lf.atom("NEt3", (0, 0)); ln._face = "left"; lf.flip()
rf = Mol(); _, (rt, _b) = rf.sandwich("Fe"); rf.rotate(30); rf.flip(); rs = rf.attach(rt[2], None, "COMe")
bf = Mol(); tf, _ = bf.sandwich("Ti", bend=130); bf.flip(); bc = bf.ligate(tf, "bent", up="Cl", down="Cl")
print("C=C side 'right' ->", sd.find(d1, d2).side, "| vertical flip: ldir up ->", vx.ldir, "| a lone NEt3 facing left ->", ln._face)
print("ferrocene turned 30 deg, flipped: tilts", [round(r["tilt"]) % 360 for r in rf._persp], "COMe at", round(ang(rs.xy - rt[2].xy))
      % 360, "| flipped bent metallocene: open", round(tf._open) % 360, "Cl at", sorted(round(ang(x.xy - tf.xy)) % 360 for x in bc.values()))
S.row([al, lm, af, sd, rf, bf]); print(S.save("flip.png", dpi=200)); S.check()

print("== swing() and release() refuse a ring through the pivot or bond (unbond() it first); a macrocycle is not turned")
moved = lambda m, xy0: sum(norm(x.xy - q) > 1e-9 for x, q in zip(m.atoms, xy0))
sw = Mol(); r = sw.ring(6); sw.attach(r[0], None, "Me"); xy0 = [x.xy.copy() for x in sw.atoms]
try: sw.swing(r[1], r[0], 40); res = "no error"
except ValueError as e: res = f"ValueError ({e})"
op = sw.copy(); op.unbond(op[r[0]], op[r[1]]); op.swing(op[r[1]], op[r[2]], 40)
print("swing on a ring:", res, "| atoms moved:", moved(sw, xy0), "| opened ring swings:", norm(op[r[1]].xy - sw[r[1]].xy) > 0.1)
op2 = sw.copy(); op2.unbond(op2[r[0]], op2[r[5]]); ch = Mol(); A = ch.atom("C", (0, 0)); P = ch.attach(A, 30); B = ch.attach(P, -30)
C = ch.attach(B, 30); res = []
for f in (lambda: op2.swing(op2[r[5]], op2[r[3]], 30), lambda: ch.swing(C, P, 40)):    # atom two bonds out from the pivot
    try: f(); res.append("ok")
    except ValueError as e: res.append(f"ValueError ({e})")
print("swing of an atom two bonds from the pivot (opened ring, chain):", res, op2[r[5]].xy.round(2), C.xy.round(2))
nine = Mol(); r9 = nine.ring(9); nine.attach(r9[0], None, "O", 2); cn = nine.atom("CN", (0, -4)); cn.charge = -1
nine.join(cn, r9[0])                                 # a 9-ring is beyond ring_of(): no cross drawn by turning the ring
def bridged():                                       # a ring vertex whose chain closes a 10-membered ring onto the ring
    m = Mol(); r = m.ring(6); c = [m.attach(r[0], None)]
    for _ in range(5): c.append(m.attach(c[-1], None))
    return m, r, c
b1, r1, c1 = bridged(); b1.bond(c1[-1], r1[3], free=True); xy1 = [x.xy.copy() for x in b1.atoms]; b1.attach(r1[0], None, "H")
b2, r2, c2 = bridged(); h2 = b2.attach(r2[0], None, "H"); b2.bond(c2[-1], r2[3], free=True); xy2 = [x.xy.copy() for x in b2.atoms]
b2.unbond(r2[0], h2)
print("join() at a cyclononanone C=O draws a cross:", getattr(r9[0], "_cross", False), "| attach() at a bridged ring vertex"
      " moves", moved(b1, xy1), "atoms | unbond() there moves", moved(b2, xy2))
th = from_smiles("C1CCOC1"); nb0 = len(th.bonds)
try: th.release(th[3], th[4]); res = "no error"
except ValueError as e: res = str(e)
print("release() of a ring bond:", res, "| bonds", nb0, "->", len(th.bonds))

print("== transfer() and dock() record their moves, so continuity() does not report them")
t1 = Mol(); c1 = t1.atom("C", (0, 0)); c2 = t1.attach(c1, 30); o = t1.attach(c2, 90, "O", 2); t1.attach(c2, -30); h = t1.attach(c1, 270, "H")
t2 = t1.copy(); t2.transfer(t2[h], t2[o]); t2.find(t2[c2], t2[o]).order = 1; t2.find(t2[c1], t2[c2]).order = 2
d1 = Mol(); c = d1.atom("C", (0, 0)); d1.attach(c, 150); d1.attach(c, 30, "Br"); i = d1.atom("I", (0, -3)); i.charge = -1
d2 = d1.copy(); d2.dock(d2[i], d2[c], 210)
print("transfer():", Scene.continuity(t1, t2, quiet=True) or "OK", "| dock():", Scene.continuity(d1, d2, quiet=True) or "OK")

print("== a salt's counter-ion comes with the ion a helper places; partners in one molecule are refused")
S = Scene(Style())
near = lambda m, a: round(min(norm(a.xy - y.xy) for y in m.atoms if y is not a), 2)
es = from_smiles("CC(=O)OCC"); h = es.attach(es[0], None, "H"); naoet = from_smiles("CC[O-].[Na+]"); na = naoet.atoms[-1]
b = es.deprotonate(naoet, h); S.curly(b.lp(), h)
kt = from_smiles("CC(=O)C(C)C"); h2 = kt.attach(kt[3], None, "H"); lda = from_smiles("CC(C)[N-]C(C)C.[Li+]"); li = lda.atoms[-1]
n = kt.deprotonate(lda, h2); S.curly(n.lp(), h2)
print(na, "nearest atom", near(es, na), "BU |", li, "nearest atom", near(kt, li), "BU")
em = from_smiles("CC(=O)OCC"); hm = em.attach(em[0], None, "H"); s3 = from_smiles("CC[O-].[Na+]"); o3, na3 = s3[2], s3[3]
s3.move(*(hm.xy + unit(hm.xy - em[0].xy) * 2.0 - na3.xy))     # merged by hand first, its Na+ where the ethoxide will go
em.merge(s3); em.deprotonate(o3, hm); S.curly(o3.lp(), hm)
ac = from_smiles("CC(=O)C"); nacn = from_smiles("[C-]#N.[Na+]"); na4 = nacn[2]; nacn.move(*(ac[1].xy + (-0.45, -0.3) - na4.xy))
cn = ac.attack(nacn, ac[1]); S.curly(cn.lp(), ac[1])           # (its Na+ left on the line of attack, by a methyl)
k5 = from_smiles("CC(=O)C"); py = from_smiles("c1ccncc1.[Cl-]"); py[3].charge = 1; py.key = py.attach(py[3], None, "H"); cl = py[6]
hp = k5.protonate(py, k5[2]); S.curly(k5[2].lp(), hp)
kb = from_smiles("CC(=O)C"); kot = from_smiles("CC(C)(C)[O-].[K+]"); kk = kot[5]; kb.dock(kot[4], kb[1], 270)
mi = from_smiles("CI"); cpn = Mol(); rc = cpn.ring(5); cpn.deloc(rc, -1); nac = cpn.atom("Na", (2.5, 0)); nac.charge = 1
mi.attack(cpn, mi[0])                                          # (a deloc() Cp- with its Na+)
print("merge() then deprotonate():", na3, "nearest atom", near(em, na3), "BU, ethoxide O", round(norm(o3.xy - hm.xy), 2), "BU from"
      " the H at", round(ang(o3.xy - hm.xy)) % 360, "deg | attack(NaCN):", na4, near(ac, na4), "BU, CN- at", round(ang(cn.xy - ac[1].xy))
      % 360, "deg")
print("protonate(pyH+ Cl-):", cl, near(k5, cl), "BU | dock(KOtBu):", kk, near(kb, kk), "BU | attack(NaCp):", nac, near(mi, nac), "BU")
S.row([ac, k5, kb, mi], under=S.row([es, kt, em])); print(S.save("salt.png", dpi=200)); S.check()
s1 = from_smiles("CC(=O)OCC"); s1.attach(s1[0], None, "H", name="H"); s1.merge(from_smiles("CC[O-].[Na+]")); s2 = s1.copy()
s2.deprotonate(s2["2'"], s2["H"]); n8 = near(s2, s2["3'"]); xy8 = [x.xy.copy() for x in s2.atoms]; s2.dock(s2["3'"], s2[2], 90)
xy9 = [x.xy.copy() for x in kb.atoms]; kb.dock(kk, kb[2], 90)
print("merged, then placed in the next step's copy:", s2["3'"], "nearest atom", n8, "BU")
print("placed once, a counter-ion docked afterwards moves alone: after deprotonate()", moved(s2, xy8), "atom, after dock()",
      moved(kb, xy9), "atom")
ia = from_smiles("OCCCCC=O"); ih = ia.attach(ia[0], None, "H"); xy0 = [x.xy.copy() for x in ia.atoms]; res = []
for f in (lambda: ia.attack(ia[0], ia[5]), lambda: ia.dock(ia[0], ia[5], 0), lambda: ia.deprotonate(ia[6], ih)):
    try: f(); res.append("no error")
    except ValueError: res.append("ValueError")
ip = Mol(); ip.merge(from_smiles("CC(C)(C)[CH2+].[Br-]")); xy6 = [x.xy.copy() for x in ip.atoms]; ip.attack(ip[5], ip[4])
nd = Mol(); nd.merge(from_smiles("CC[O-].[Na+]")); xy7 = [x.xy.copy() for x in nd.atoms]; nd.dock(nd[3], nd[2], 0)
print("intramolecular attack(), dock(), deprotonate():", res, "| atoms moved:", moved(ia, xy0))
print("against its own counter-ion an ion moves alone: attack() moves", moved(ip, xy6), "(Br- at", round(ang(ip[5].xy - ip[4].xy))
      % 360, "deg), dock() moves", moved(nd, xy7))
st = from_smiles("CC(=O)C"); st.merge(from_smiles("CC[O-].[Na+]")); sn = st.copy(); st.remove_frag(st["2'"]); st.merge(sn.split(sn["2'"]))
na0 = st["3'"].xy.copy(); st.attack(st["2'"], st[1])
print("an ethoxide removed and merged back (same uids) is placed without the Na+ of the old record:", norm(st["3'"].xy - na0) < 1e-9)
tj = from_smiles("CC(=O)OC"); tj.merge(from_smiles("CC[O-].[Na+]")); tj.join(tj["2'"], tj[1]); tj.dock(tj["3'"], tj[2], 0)
cc = from_smiles("CC(=O)C"); cc.merge(from_smiles("[Ca+2].[Cl-].[Cl-]")); cc.dock(cc["1'"], cc[2], 90); cc.dock(cc["2'"], cc[0], 270)
print("ethoxide joined, then its Na+ docked: longest bond", round(max(norm(b.a.xy - b.b.xy) for b in tj.bonds), 2), "BU | CaCl2,"
      " both Cl- docked: Ca-Cl", round(norm(cc["0'"].xy - cc["1'"].xy), 2), "and", round(norm(cc["0'"].xy - cc["2'"].xy), 2), "BU")
for how in ("attack", "dock"):                      # the second Cl- placed after the first went through _settle / _apart
    k = from_smiles("CC(=O)C"); c = from_smiles("[Ca+2].[Cl-].[Cl-]"); ca, c1, c2 = c.atoms; k.merge(c)
    k.attack(c1, k[1]) if how == "attack" else k.dock(c1, ca, 0)
    pc = ca.xy.copy(); k.dock(c2, k[0] if how == "attack" else k[2], 270 if how == "attack" else 90)
    print(f"CaCl2, {how}(Cl1) then dock(Cl2): Ca moved", round(float(norm(ca.xy - pc)), 2), "BU, Ca-Cl1", round(float(norm(ca.xy - c1.xy)), 2), "BU")

print("== a stock reagent goes into one molecule: passing it to a second one is refused")
oh = hydroxide(); k1 = from_smiles("CC(=O)C"); k2 = from_smiles("CC(=O)C"); o1 = k1.attack(oh, k1[1])
try: k2.attack(oh, k2[1]); res = "no error"
except ValueError: res = "ValueError"
w = water(); k3 = from_smiles("CC(=O)C"); h3 = k3.attach(k3[0], None, "H"); o3 = k3.deprotonate(w, h3)
try: k3.copy().deprotonate(w, h3); res2 = "no error"
except ValueError as e: res2 = "ValueError" + (", which says to pass that step's own atom" if "that step's own atom" in str(e) else "")
ha = acid("Cl"); p1 = from_smiles("CC(=O)C"); p2 = from_smiles("CC(=O)C"); p1.protonate(ha, p1[2])
try: p2.protonate(ha, p2[2]); res3 = "no error"
except ValueError: res3 = "ValueError"
print("second attack() with one hydroxide():", res, "| atoms in the second ketone:", len(k2.atoms), "| second protonate() with one"
      " acid('Cl'):", res3)
print("one water() twice in one molecule gives its O again:", k3.deprotonate(w, h3) is o3, "| then in the next step's copy:", res2)

print("== bridge() without away= bulges to the side with more room, not through a chelate's metal")
S = Scene(Style())
ch = Mol(); pd = ch.atom("Pd", (0, 0)); s = ch.ligate(pd, "sqpl", N="PPh2", W="PPh2", E="Cl", S="Cl"); bb = ch.bridge(s["N"], s["W"], 2)
print("dppe backbone atoms from Pd:", [round(norm(x.xy - pd.xy), 2) for x in bb])
S.row([ch]); print(S.save("bridge.png", dpi=200)); S.check()

print("== a.partial and a.charge are checked as set; a bond style that cannot be drawn is refused")
S = Scene(Style())
pk = Mol(); c = pk.atom("C", (0, 0)); o = pk.attach(c, 30, "O", 2); pk.attach(c, 150); pk.attach(c, 270)
c.partial = "δ+"; o.partial = -1
t = Mol(); x = t.atom("C", (0, 0)); y = t.attach(x, 0, "OH"); errs = []
for f in (lambda: setattr(x, "charge", "+"), lambda: setattr(x, "partial", "+1"), lambda: t.stereo(x, y, "hashed"),
          lambda: t.stereo(x, y, "dash"), lambda: t.bond(x, y, 1, "Wedge"), lambda: t.bond(y, t.atom("H", (2, 1)), 1, "dashed")):
    try: f(); errs.append("accepted")
    except ValueError: errs.append("ValueError")
    except Exception as e: errs.append(type(e).__name__)
x.partial = "+"; x.partial = 0
print("partial 'δ+' ->", repr(c.partial), "| -1 ->", repr(o.partial), "| 0 ->", repr(x.partial), "| charge '+', partial '+1':", errs[:2])
print("stereo 'hashed', stereo 'dash', bond 'Wedge', new bond 'dashed':", errs[2:], "| styles", [b.style for b in t.bonds])
S.row([pk]); print(S.save("partial.png", dpi=200)); S.check()
