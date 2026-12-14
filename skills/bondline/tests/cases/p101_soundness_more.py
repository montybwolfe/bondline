# check()'s second set of chemistry rules (the ones parked from p94): a catalytic-cycle station drawn as a structure
# with more than 18 electrons round its metal, or written with an oxidation state its ligands don't give; a cycle
# whose products hold an element no reagent going in brings; a scheme step whose product holds an element neither its
# starting material nor the reagents on its arrow bring (skipped when a reagent is a name it can't read, or generic);
# an E2 whose H and leaving group aren't anti-periplanar (Newman projection, chair, wedges on a ring; a syn drawing
# on a chain is a note), or giving the wrong alkene isomer for the stereoisomer drawn; a concerted addition of one reagent across a ring C=C drawn trans. Only chemistry findings
# are printed (these hand-built figures are not laid out with care).
from bondline import *
import numpy as np

def report(S, name):
    S.save("x.png"); S.check(quiet=True)
    print(f"== {name}: " + (", ".join(f"{f['severity']}" for f in S.findings) or "none"))
    for f in S.findings: print("  ", f["text"])

def station(extra=0, label="Pd^{II}", br=True):
    m = Mol(); p = m.atom(label, (0, 0)); kw = dict(N="PPh3", S="PPh3", W="Ph")
    if br: kw["E"] = "Br"
    m.ligate(p, "sqpl", **kw)
    for k in range(extra): m.attach(p, 45 + 90 * k, "PPh3")
    return m
for nm, kw in (("16 electrons, Pd(II)", {}), ("two more phosphines: 20 electrons", {"extra": 2}),
               ("written Pd(0) with Ph and Br", {"label": "Pd^0"}), ("Pd(II) with one X ligand", {"br": False})):
    S = Scene(Style()); p0 = Mol(); p0.atom("Pd^0", (0, 0))
    S.cycle([(p0, 90), (station(**kw), -30)]); report(S, "station: " + nm)
S = Scene(Style()); p0 = Mol(); p0.atom("Pd^0", (0, 0)); S.cycle([(p0, 90), (station(label="L_nPd^{II}"), -30)])
report(S, "station with L_n in the metal's label: not counted")

for outs in (["PhPh"], ["PhCl"]):
    S = Scene(Style()); c = S.cycle([("L_{2}Pd^{0}", 90), ("L_{2}Pd^{II}(Ph)Br", -30), ("L_{2}Pd^{II}Ph_{2}", 210)])
    S.branch(c, 0, "PhBr", kind="in"); S.branch(c, 1, "PhB(OH)_2", kind="in"); S.branch(c, 1, "K_2CO_3", kind="in")
    for o in outs: S.branch(c, 2, o, kind="out")
    report(S, f"cycle giving {outs[0]}")
S = Scene(Style()); c = S.cycle([("L_{2}Pd^{0}", 90), ("L_{2}Pd^{II}(Ar)X", -30)])
S.branch(c, 0, "ArX", kind="in"); S.branch(c, 1, "ArCl", kind="out"); report(S, "cycle with generic groups: not read")

for rg in ("Br_2, FeBr_3", "Cl_2, AlCl_3", "NBS, CCl_4, hν", "Grubbs II", None):
    S = Scene(Style()); S.row([from_smiles("c1ccccc1"), S.arrow(above=rg), from_smiles("Brc1ccccc1")])
    report(S, f"benzene to bromobenzene with {rg}")

def ethoxide(m, h):
    e = Mol(); o = e.atom("O", (0, 0)); o.charge = -1; e.attach(o, 0, "Et"); m.merge(e)
    m.dock(o, h, ang(h.xy - m.nbrs(h)[0].xy), 2.0); return o
for back in (["Br", "Me", "H"], ["Me", "Br", "H"]):
    S = Scene(Style()); m = Mol(); f, bk, fs, bs = m.newman(["H", "Me", "H"], back, front_rot=90, back_rot=270)
    H = fs[0]; LG = next(x for x in bs if x.label == "Br"); o = ethoxide(m, H)
    S.curly(o.lp(), H); S.curly((f, H), (f, bk)); S.curly((bk, LG), LG); S.row([m])
    report(S, f"E2 in a Newman projection, back {back}")
for st2 in ("hash", "wedge"):
    S = Scene(Style()); m = from_smiles("C1CCCCC1"); c1, c2 = m.atoms[0], m.atoms[1]
    h = m.attach(c1, None, "H"); br = m.attach(c2, None, "Br"); m.stereo(c1, h, "wedge"); m.stereo(c2, br, st2)
    o = ethoxide(m, h); S.curly(o.lp(), h); S.curly((c1, h), (c1, c2)); S.curly((c2, br), br); S.row([m])
    report(S, f"E2 on a ring, H wedged, Br {st2}")
for ax in (True, False):
    S = Scene(Style()); m = Mol(); at, axd, eqd = m.chair()
    h = m.attach(at[1], axd[1], "H"); br = m.attach(at[2], axd[2] if ax else eqd[2], "Br"); o = ethoxide(m, h)
    S.curly(o.lp(), h); S.curly((at[1], h), (at[1], at[2])); S.curly((at[2], br), br); S.row([m])
    report(S, f"E2 on a chair, Br {'axial' if ax else 'equatorial'}")
S = Scene(Style()); m = from_smiles("CCC(Br)C"); c2, c3 = m.atoms[1], m.atoms[2]; br = m.atoms[3]
h = m.attach(c2, ang(br.xy - c3.xy), "H"); m.stereo(c2, h, "wedge"); m.stereo(c3, br, "wedge")
o = ethoxide(m, h); S.curly(o.lp(), h); S.curly((c2, h), (c2, c3)); S.curly((c3, br), br); S.row([m])
report(S, "E2 on a chain drawn syn: a note")

for cis in (True, False):                     # both centres wedged: anti-periplanar loss puts the two methyls cis
    S = Scene(Style()); m = from_smiles("CC(Cl)C(Br)C"); c4, c3, cl, c2, br, c1 = m.atoms[:6]
    h = m.attach(c3, None, "H"); m.stereo(c3, h, "wedge"); m.stereo(c2, br, "wedge")
    o = ethoxide(m, h); S.curly(o.lp(), h); S.curly((c3, h), (c3, c2)); S.curly((c2, br), br)
    m2 = m.copy(); a = {x.uid: x for x in m2.atoms}
    for x in (h, br, o, m.nbrs(o)[0]): m2.remove(a[x.uid])
    m2.find(a[c3.uid], a[c2.uid]).order = 2
    for b in m2.bonds: b.style = None if b.style in ("wedge", "hash") else b.style
    for u, xy in ((c3, (0, 0)), (c2, (1, 0)), (c4, (-0.5, 0.866)), (cl, (-0.5, -0.866)), (c1, (1.5, 0.866 if cis else -0.866))):
        a[u.uid].xy = np.array(xy, float)
    S.row([m, S.arrow(), m2]); report(S, f"E2 on a chain giving the {'right' if cis else 'wrong'} alkene isomer")

for st2 in ("wedge", "hash"):
    S = Scene(Style()); m = from_smiles("C1=CCCCC1"); c1, c2 = m.atoms[0], m.atoms[1]
    r = Mol(); b = r.atom("BH2", (0, 0)); h = r.attach(b, 0, "H"); m.merge(r); m.dock(b, c1, 90, 1.8)
    S.curly((c1, c2), Mid(c1, b)); S.curly((b, h), Mid(h, c2))
    m2 = m.copy(); m2.join(m2[c1], m2[b]); m2.unbond(m2[b], m2[h]); m2.join(m2[c2], m2[h]); m2.find(m2[c1], m2[c2]).order = 1
    m2.stereo(m2[c1], m2[b], "wedge"); m2.stereo(m2[c2], m2[h], st2)
    S.row([m, S.arrow(), m2]); report(S, f"hydroboration of cyclohexene, H {st2}")

S = Scene(Style()); S.row([from_smiles("c1ccccc1"), S.arrow(above="Cl_2, AlCl_3"), from_smiles("Brc1ccccc1")]); S.override()
report(S, "the wrong halogen, overridden")
