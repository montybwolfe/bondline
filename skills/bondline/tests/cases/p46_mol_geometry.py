# Mol geometry fixes: attach() at a ring-fusion atom and join() at a ring carbonyl never point into a ring; join() at a
# ring vertex with one exocyclic group makes a symmetric gem pair, and a trigonal centre taking a fourth bond is a cross,
# on whichever fragment moves, and transfer() does the same; losing one of a chain gem pair (unbond, release,
# tidy(carbon=True)) or of a from_smiles() ring gem pair puts the other back on the bisector (where it has room, a
# floating R going with an aryl), tidy() folds an N-H the same way, and re-pointing a wedge leaves a gem pair alone; sp
# centres from attach(), chain() and join() are straight (not N#O+ or ArN#N+ made double); ring_fuse() goes outside the
# ring it is fused to; kekule=True gives proper double bonds in odd rings and fused rings; numbered() skips hidden atoms;
# chain() takes a dict or short lists for labels and orders.
import numpy as np
import bondline
from bondline import *

def centre(r): return np.mean([x.xy for x in r], axis=0)
def gaps(m, x):                                  # the angles between neighbouring bonds at x, smallest first
    d = sorted(round(ang(n.xy - x.xy)) % 360 for n in m.nbrs(x)); n = len(d)
    return sorted((d[(i + 1) % n] - d[i]) % 360 for i in range(n))

print("== attach() at a fusion atom points outside both rings (24 orientations, both fusion atoms)")
for n1, n2 in ((6, 6), (7, 5), (8, 6), (9, 4), (10, 6), (12, 6)):     # rings of up to 12 atoms
    ok = True
    for rot in range(0, 360, 15):
        m = Mol(); r = m.ring(n1, rot=rot); new = m.ring_fuse(r[0], r[1], n2)
        for a in (r[0], r[1]):
            h = m.attach(a, None, "H")
            ok &= all(np.linalg.norm(h.xy - centre(R)) > 1.0 for R in (r, [r[0], r[1]] + new))
    print(f"{n1}/{n2}: fusion H outside both rings: {ok}")
S = Scene(Style()); ms = []
for n1, n2 in ((6, 6), (7, 5)):
    m = Mol(); r = m.ring(n1); m.ring_fuse(r[0], r[1], n2); m.attach(r[0], None, "H"); m.attach(r[1], None)
    ms.append(m)

print("== join() at a ring carbonyl carbon: a gem pair about the exterior bisector, outside the ring")
for rot in (0, 30, 90):
    k = Mol(); r = k.ring(6, rot=rot); o = k.attach(r[0], None, "O", order=2)
    nu = Mol(); cn = nu.atom("C", (4, 4)); nu.attach(cn, 0, "N", order=3)
    o.charge = -1; k.bond(r[0], o, 1); k.merge(nu); k.join(r[0], cn)
    bis = ang(-(unit(r[1].xy - r[0].xy) + unit(r[5].xy - r[0].xy)))
    offs = sorted(round(adiff(ang(x.xy - r[0].xy), bis)) for x in (o, cn))
    print(f"rot {rot}: O and CN off the bisector {offs}, CN outside the ring: {np.linalg.norm(cn.xy - centre(r)) > 1.5}")
ms.append(k)
k = Mol(); r = k.ring(6); o = k.attach(r[0], None, "O", order=2); o.charge = -1; k.bond(r[0], o, 1)
nu = from_smiles("c1ccc2ccccc2c1"); c = nu.atoms[1]; nu.move(6, 0); k.merge(nu); k.join(r[0], c)
bis = ang(-(unit(r[1].xy - r[0].xy) + unit(r[5].xy - r[0].xy)))
print("the ring ketone moving (its partner is bigger): O and aryl off the bisector",
      sorted(round(adiff(ang(x.xy - r[0].xy), bis)) for x in (o, c)))
ms.append(k)
k = from_smiles("CC(C)=O"); C = k.atoms[1]; k.find(C, k.atoms[3]).order = 1; k.atoms[3].charge = -1
nu = from_smiles("c1ccc2ccccc2c1"); c = nu.atoms[1]; nu.move(6, 0); k.merge(nu); k.join(C, c)
print("acetone moving onto naphthyl: a cross at its carbon as when it stays, gaps", gaps(k, C)); ms.append(k)
for rot in (0, 90):                              # transfer() of a hydride from boron lays the carbon out as join() does
    k = Mol(); r = k.ring(6, rot=rot); o = k.attach(r[0], None, "O", order=2); o.charge = -1; k.bond(r[0], o, 1)
    d = Mol(); bh = d.atom("B", (4, 4)); h = d.attach(bh, 0, "H"); k.merge(d); k.transfer(h, r[0]); k.remove(bh)
    bis = ang(-(unit(r[1].xy - r[0].xy) + unit(r[5].xy - r[0].xy)))
    print(f"transfer() of H to a ring ketone carbon, rot {rot}: O and H off the bisector",
          sorted(round(adiff(ang(x.xy - r[0].xy), bis)) for x in (o, h)))
ms.append(k)
k = from_smiles("CC(C)=O"); C = k.atoms[1]; k.find(C, k.atoms[3]).order = 1; k.atoms[3].charge = -1
d = Mol(); bh = d.atom("B", (4, 4)); h = d.attach(bh, 0, "H"); k.merge(d); k.transfer(h, C); k.remove(bh)
print("transfer() of H to acetone's carbon: a cross, gaps", gaps(k, C)); ms.append(k)
S.row(ms, gap=1.5); print(S.save("fusion_gem.png", dpi=200)); S.check()

print("== losing one of a chain gem pair puts the other back on the bisector (120 deg apart)")
s1 = from_smiles("CC(C)(C)Br"); s2 = s1.copy(); s2.release(s2[s1[4]], s2[s1[1]]); s2[s1[1]].charge = 1
print("tBu cation after release():", gaps(s2, s2[s1[1]]))
k = Mol(); p = k.atom("C", (0, 0)); q = k.attach(p, 30); k.attach(q, -30); k.attach(q, None, "Me"); h = k.attach(q, None, "H")
u = k.copy(); u.unbond(u[q], u[h]); u.remove(u[h]); print("chain gem pair after unbond():", gaps(u, u[q]))
t = k.copy(); t.tidy(carbon=True); print("chain gem pair after tidy(carbon=True):", gaps(t, t[q]))
m = Mol(); r = m.ring(6); m.attach(r[0], None, "O", 2); me = m.attach(r[1], None, "Me"); m.attach(r[1], None, "H")
m.tidy(carbon=True); bis = ang(-(unit(r[0].xy - r[1].xy) + unit(r[2].xy - r[1].xy)))
print("ring gem pair after tidy(carbon=True): Me off the bisector", round(abs(adiff(ang(me.xy - r[1].xy), bis))))
sm = [from_smiles("CC1(Br)" + "C" * (n - 1) + "1") for n in (3, 6, 8)]       # laid 50, 40 and 38 deg off the bisector
for s in sm: s.release(s.atoms[2], s.atoms[1])
print("from_smiles() ring gem pair (3-, 6-, 8-ring) after release(): Me off the bisector", [round(abs(adiff(ang(
      s.atoms[0].xy - s.atoms[1].xy), ang(-sum(unit(x.xy - s.atoms[1].xy) for x in s.nbrs(s.atoms[1])[1:]))))) for s in sm])
sr = from_smiles("[H]C1(C)CCCC1", explicit_h=True); c1, me = sr.atoms[1], sr.atoms[2]; sr.atom("Cl", c1.xy + dirv(ang(
      -sum(unit(x.xy - c1.xy) for x in sr.nbrs(c1)[2:]))) * 1.3); h0 = sr.atoms[0]; sr.unbond(c1, h0); sr.remove(h0)
print("the same with an atom in the way on the bisector: Me stays off it", round(abs(adiff(ang(me.xy - c1.xy),
      ang(-sum(unit(x.xy - c1.xy) for x in sr.nbrs(c1)[1:]))))))
fa = from_smiles("C1CCCCC1c1ccccc1"); pa = fa.atoms[6:12]; ra = fa.floating(pa[2], pa[3], "R"); fa.attach(fa.atoms[5], None, "Me")
fu = from_smiles("[H]C1(c2ccccc2)CCCC1", explicit_h=True); pu = fu.atoms[2:8]; ru = fu.floating(pu[3], pu[4], "R")
h0 = fu.atoms[0]; fu.unbond(fu.atoms[1], h0); fu.remove(h0)   # the aryl, 42 deg off, swings onto the bisector
print("a floating R on an aryl that attach() swings into a gem pair, or unbond() onto the bisector, stays on its ring:",
      [round(float(np.linalg.norm(x.xy - centre(p))), 2) for x, p in ((ra, pa), (ru, pu))])
S = Scene(Style()); S.row([fa, fu], gap=1.2); print(S.save("float.png", dpi=200)); S.check()
n = Mol(); r = n.ring(6, labels={0: "N"}); me = n.attach(r[0], None, "Me"); n.attach(r[0], None, "H"); r[0].charge = 1
n.tidy(); bis = ang(-(unit(r[1].xy - r[0].xy) + unit(r[5].xy - r[0].xy)))
print("ring N-H folded by tidy():", r[0].label, "Me off the bisector", round(abs(adiff(ang(me.xy - r[0].xy), bis))))
e = Mol(); n3 = e.atom("N", (0, 0)); [e.attach(n3, t, "Et") for t in (90, 210, 330)]; e.join(n3, e.atom("H", (3, 0)))
e.tidy(); print("Et3N-H drawn as a cross by join(), folded by tidy():", e[n3].label, gaps(e, n3))
w = Mol(); c = w.atom("C", (0, 0)); w.attach(c, 210); w.attach(c, 330); g1 = w.attach(c, 60, "OH"); g2 = w.attach(c, 120, "Me")
v = w.copy(); w.stereo(c, g1, "wedge"); v.stereo(v[c], v[g2], "wedge"); bondline._smiles._like_marks(w, v)
print("a wedge moved within a chain gem pair (from_smiles like=) leaves the pair:", sorted(round(ang(x.xy - c.xy)) % 360 for x in w.nbrs(c)))
ref = Mol(); r = ref.ring(3, rot=270); ref.attach(r[0], None, "Me"); f = ref.attach(r[0], None, "F"); ref.attach(r[1], None, "Me")
ref.stereo(r[0], f, "wedge"); lk = from_smiles("C[C@]1(F)C[C@H]1C", like=ref); q = [x for x in lk.atoms if len(lk.nbrs(x)) == 4][0]
print("from_smiles(like=) of a hand-built cyclopropane gem pair, its marks re-pointed, keeps the pair:",
      sorted(round(ang(x.xy - q.xy)) % 360 for x in lk.nbrs(q)), sorted(lk.find(q, x).style for x in lk.nbrs(q)))

print("== sp centres from attach(), chain() and join() are straight")
def sp(m):
    out = []
    for a in m.atoms:
        nb = m.nbrs(a); bo = sorted(m.find(a, n).order for n in nb)
        if len(nb) == 2 and (bo[-1] == 3 or bo == [2, 2]): out.append(round(abs(adiff(ang(nb[0].xy - a.xy), ang(nb[1].xy - a.xy)))))
    return out
n1 = Mol(); a = n1.atom("C", (0, 0)); n1.attach(n1.attach(a), None, "N", 3)
n2 = Mol(); a = n2.atom("C", (0, 0)); b = n2.attach(a); c = n2.attach(b, order=3); n2.attach(n2.attach(c))
n3 = Mol(); a = n3.atom("C", (0, 0)); n3.attach(n3.attach(n3.attach(a, order=2), order=2))
n4 = Mol(); n4.chain(n4.atom("C", (0, 0)), [None] * 4, orders=[1, 3, 1, 1])
n5 = Mol(); c0 = n5.atom("C", (0, 0)); n5.attach(c0, 150); n5.attach(c0, 270, "Br")
cn = Mol(); cc = cn.atom("C", (3, 0)); cn.attach(cc, 0, "N", 3); n5.merge(cn); n5.join(c0, cc)
n6 = Mol(); c1 = n6.attach(n6.atom("C", (0, 0)), 30); m6 = Mol(); c2 = m6.atom("C", (5, 3)); m6.attach(c2, 0); n6.merge(m6)
n6.join(c1, c2, order=3)
for nm, m in (("nitrile", n1), ("alkyne", n2), ("allene", n3), ("chain() alkyne", n4), ("join() of cyanide", n5),
              ("join(order=3)", n6)):
    print(f"{nm}: angles at sp centres {sp(m)}")
so = Mol(); s_ = so.atom("S", (0, 0)); so.attach(s_, 30, "O", 2); o2 = so.attach(s_, None, "O", 2)
print("O=S=O stays bent:", round(abs(adiff(ang(so.atoms[1].xy - s_.xy), ang(o2.xy - s_.xy)))))
def bend(m, x): nb = m.nbrs(x); return round(abs(adiff(ang(nb[0].xy - x.xy), ang(nb[1].xy - x.xy))))
nz = from_smiles("Nc1ccccc1"); no = Mol(); n7 = no.atom("N", (4, 0)); o7 = no.attach(n7, 90, "O", 3); o7.charge = 1
nz.merge(no); nz.join(nz[0], n7); nz.find(n7, o7).order = 2; o7.charge = 0; nz[0].charge = 1
az = from_smiles("N#[N+]c1ccccc1"); dm = Mol(); n8 = dm.atom("C", (6, -3)); dm.attach(n8, 90); dm.attach(n8, 210)
n8.charge = -1; az.merge(dm); az.join(az[0], n8); az.find(az[0], az[1]).order = 2; az[1].charge = 0; n8.charge = 0
print("join() onto N#O+ and ArN#N+ (the step makes them N=O, N=N) stays bent at that N:", bend(nz, n7), bend(az, az[0]))
ug = from_smiles("C=[N+](C)C"); iso = Mol(); ic = iso.atom("C", (6, 4)); i_n = iso.attach(ic, 0, "N", order=3)
iso.attach(i_n); ic.charge = -1; i_n.charge = 1; ug.merge(iso); ug.join(ic, ug[0])     # Ugi: isocyanide C- + iminium
gk = from_smiles("c1ccccc1"); fc = from_smiles("[CH]#[O+]"); fc.move(5, 0); hc, fo = fc.atoms; gk.merge(fc)
gk.join(gk[0], hc); gk.find(hc, fo).order = 2; fo.charge = 0                 # Gattermann-Koch: benzene + H-C#O+
io = Mol(); ip = io.atom("I", (0, 0)); ip.charge = 1; ic1 = io.attach(ip, 30); io.attach(ic1, None, "C", order=3)
cu = Mol(); cp = cu.atom("Cu", (0, 0)); cp.charge = 1; cn_ = cu.attach(cp, 30, "N"); cu.attach(cn_, None, "C", order=3)
rt = Mol(); rn = rt.attach(rt.attach(rt.atom("C", (0, 0)), 30), None, "N", 3); rt.attach(rn)        # Ritter: C-N at C#N
print("still straight: isocyanide C- joined, I+-C#C, Cu+-N#C, Ritter N:", bend(ug, ic), bend(io, ic1), bend(cu, cn_),
      bend(rt, rn), "| benzene joined to H-C#O+ bends at the C:", bend(gk, hc))
S = Scene(Style()); S.row([n1, n2, n3, n4, n5, n6, nz, az], gap=1.2); print(S.save("sp.png", dpi=200)); S.check()

print("== ring_fuse() on a ring bond whose atoms both carry a substituent goes outside that ring")
ep = None
for n in (3, 4, 5, 6):
    m = Mol(); r = m.ring(6); m.attach(r[0], None, "Me"); m.attach(r[1], None, "Me"); new = m.ring_fuse(r[0], r[1], n, labels={0: "O"})
    print(f"{n}-ring: new atoms outside the old ring: {all(np.linalg.norm(x.xy - centre(r)) > 1.2 for x in new)}")
    ep = ep or m
def fused_out(n):                                # an epoxide on ring(n), both its atoms substituted
    m = Mol(); r = m.ring(n); m.attach(r[0], None, "Me"); m.attach(r[1], None, "Me")
    new = m.ring_fuse(r[0], r[1], 3, labels={0: "O"}); c = centre(r)
    return all(np.linalg.norm(x.xy - c) > np.linalg.norm(r[0].xy - c) for x in new)
print("epoxide on a 9-, 10- and 12-ring: outside the ring:", [fused_out(n) for n in (9, 10, 12)])
S = Scene(Style()); S.row([ep]); print(S.save("fuse_side.png", dpi=200)); S.check()

print("== kekule=True: an odd ring leaves one atom (its heteroatom) without a double bond; no atom gets two")
def dbl(m, x): return sum(1 for b in m.bonds if x in (b.a, b.b) and b.order == 2)
def most(m): return max(dbl(m, x) for x in m.atoms)
def kek_ring(n, labs=None):
    m = Mol(); return m, m.ring(n, labels=labs, kekule=True)
print("ring(3), ring(5), ring(7): most double bonds at one atom:", [most(kek_ring(n)[0]) for n in (3, 5, 7)])
for lab in ("O", "NH", "S"):
    print(f"ring(5) with {lab} at i = 0..4: double bonds on it", [dbl(m, r[i]) for i in range(5) for m, r in [kek_ring(5, {i: lab})]])
def pattern(m, seq):
    return "".join(x.label + ("=" if m.find(x, seq[(i + 1) % len(seq)]).order == 2 else "-") for i, x in enumerate(seq))
im = Mol(); r = im.ring(5, labels={0: "N", 2: "NH"}, kekule=True); print("imidazole:", pattern(im, r))
fz = []
for nm, kek, ab, n, labs in (("tetralin", False, (0, 1), 6, {}), ("indene", True, (4, 5), 5, {}), ("indole", True, (4, 5), 5, {0: "NH"}),
                             ("benzofuran", True, (0, 1), 5, {2: "O"}), ("tetrahydrobenzofuran", False, (0, 1), 5, {0: "O"})):
    m = Mol(); r = m.ring(6, kekule=kek); new = m.ring_fuse(r[ab[0]], r[ab[1]], n, labels=labs, kekule=True)
    print(f"ring_fuse {nm}: new ring {pattern(m, [r[ab[1]]] + new + [r[ab[0]]])}, most double bonds at one atom {most(m)}"); fz.append(m)
ro = Mol(); ro.ring_out(ro.atom("C", (0, 0)), 0, 5, kekule=True, labels={0: "N"})
ra = Mol(); ra.ring_at(ra.ring(6)[0], 90, 5, kekule=True)
print("ring_out(5) N-linked:", pattern(ro, ro.atoms[1:]), " ring_at(5) spiro:", pattern(ra, [ra.atoms[0]] + ra.atoms[6:]))
S = Scene(Style()); S.row([im] + fz + [ro, ra], gap=1.2); print(S.save("kekule.png", dpi=200)); S.check()
def bonds(m, x): return sum(b.order for b in m.bonds if x in (b.a, b.b))
k1 = Mol(); r = k1.ring(6); new = k1.ring_at(r[0], 90, 6, kekule=True)
print("ring_at(6) at a cyclohexane carbon (no room at the spiro centre):", pattern(k1, new), "bonds at the spiro C", bonds(k1, r[0]))
k2 = Mol(); at = k2.ring_out(k2.atom("C", (0, 0)), 0, 5, kekule=True, labels={0: "N", 2: "O"})
print("ring_out(5) N-linked with O at 2 (its outside bond counted):", pattern(k2, at), "bonds at N", bonds(k2, at[0]))
k3 = Mol(); r = k3.ring(5, labels={2: "N"}, kekule=True); k3.attach(r[2], None, "Me")
print("ring(5) with N at 2, then N-Me (the N left out of the double bonds):", pattern(k3, r), "bonds at N", bonds(k3, r[2]))
k4 = Mol(); r = k4.ring(6); new = k4.ring_fuse(r[0], r[1], 5, labels={0: "N"}, kekule=True)
print("ring_fuse(5) with N on cyclohexane (an odd ring keeps a single shared bond single):", pattern(k4, [r[1]] + new + [r[0]]))
k5 = Mol(); r = k5.ring(6); new = k5.ring_fuse(r[0], r[1], 6, kekule=True); k5.find(r[0], r[1]).order = 2
print("ring_fuse(6) on cyclohexane, then the shared bond made double by hand (1.1.0's way): most double bonds at one atom",
      most(k5))
S = Scene(Style()); S.row([k1, k2, k3, k4, k5], gap=1.2); print(S.save("kekule2.png", dpi=200)); S.check()

print("== numbered(): hidden atoms (a floating bond's anchor, an eta centroid, the Newman back carbon) get no number")
fl = Mol(); r = fl.ring(6, kekule=True); fl.attach(r[0], None, "OMe"); fl.floating(r[2], r[3], "R1")
et = Mol(); r = et.ring(6, kekule=True); et.eta(et.atom("Cr", (0, -2.2)), r)
nw = Mol(); nw.newman(["Me", "H", "H"], ["Me", "H", "H"])
for nm, m in (("floating R1", fl), ("eta6-arene", et), ("Newman", nw)):
    k = m.numbered(); print(f"{nm}: numbers {[a.number for a in k.atoms if not a.hidden]}, on hidden atoms {[a.number for a in k.atoms if a.hidden]}")
print("num(8) of the floating case:", fl.copy().num(8))
rn = Mol(); a = rn.atom("C", (0, 0)); b = rn.attach(a, 0); c = rn.attach(b, -60, "O"); rn.numbered(); b.hidden = True
k = rn.numbered(); print("numbered again after an atom is hidden: numbers", [x.number for x in k.atoms], "num(2) is the O:", rn.num(2) is c)
S = Scene(Style()); S.row([fl.numbered(), et.numbered()], gap=1.5); print(S.save("numbered.png", dpi=200)); S.check()

print("== chain(): labels and orders as lists or dicts, short ones filled with C and 1")
for kw in ({"orders": {1: 2}}, {"orders": [1, 2]}, {"labels": ["C", "O"]}, {"labels": {2: "OH"}, "orders": [2]}):
    m = Mol(); a0 = m.atom("C", (0, 0)); out = m.chain(a0, [30, -30, 30], **kw)
    print(f"chain({kw}): labels {[x.label for x in out]}, orders {[m.find(x, y).order for x, y in zip([a0] + out, out)]}")
