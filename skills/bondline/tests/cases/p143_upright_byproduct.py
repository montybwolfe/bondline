# geomcheck rule "upright species": a lone by-product of two or three labelled atoms, no curly arrow on it, is written left
# to right. 1.2.1's first build drew the H-B of a mechanism stood on end (split() kept the H's mid-transfer angle; fixed in
# Mol.split); this rule finds that class: a species carried over from a structure before it (its atoms' uids) whose ends
# stand off level. A reagent an arrow touches keeps the angle its arrows need; a species built on its own is the script's
# layout; bent triatomics, metal complexes, skeletal pieces and one-label species ("HCl") are left alone.
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), ".."))   # tests/geomcheck.py
from bondline import *
import geomcheck

def show(name, S):
    fs = geomcheck.upright(S)
    print(name + ":", "OK" if not fs else "")
    for f in fs: print(f"  {f['rule']} | {f['where']} | {f['msg']}")

def carried(m):
    """m, and a bigger structure m came from (a copy with two more atoms: the same uids), as split() leaves a by-product."""
    big = m.copy(); a0 = big.atoms[0]; big.attach(a0, None, "R"); big.attach(a0, None, "R"); big.move(0, 4); return [big, m]

def lone(*labs, turn=0.0, bent=False, order=1):
    m = Mol(); p = m.atom(labs[0], (0, 0)); q = m.attach(p, 0, labs[1], order)
    if len(labs) == 3: m.attach(p if bent else q, 120 if bent else 0, labs[2], order)
    if turn: m.rotate(turn, about=tuple(p.xy))
    return m

# the 1.2.1 enolisation (p24): split() lays the H-B flat
S = Scene(); k = Mol(); ca = k.atom("C", (0, 0), name="ca"); cc = k.attach(ca, 30, name="cc"); k.attach(cc, 90, "O", 2, name="o")
k.attach(cc, -30, "R"); k.attach(ca, 150); k.attach(ca, None, "H", name="h"); k.attach(ca, None, name="me")
b = base(); k.merge(b); k.deprotonate(b.key, k["h"])
S.curly(b.key.lps[0], k["h"]); S.curly((k["ca"], k["h"]), (k["ca"], k["cc"])); S.curly((k["cc"], k["o"]), k["o"])
e = k.copy(); e.unbond(e["ca"], e["h"]); e.join(e[b.key], e["h"]); e[b.key].charge = 0
e.find(e["ca"], e["cc"]).order = 2; e.find(e["cc"], e["o"]).order = 1; e["o"].charge = -1
bh = e.split(e[b.key]); S.row([k, S.arrow(kind="<=>"), e, "+", bh]); show("enolisation, H-B from split()", S)
bh.rotate(90, about=tuple(bh.atoms[0].xy)); show("the same H-B stood on end (as 1.2.1's first build drew it)", S)

# by hand: flat, 25 and 30 deg pass; 40 deg and upright are found; so is a linear triatomic (O=N=O+) on end
for name, m in (("H-Cl flat", lone("H", "Cl")), ("H-Cl at 25 deg", lone("H", "Cl", turn=25)),
                ("H-Cl at 30 deg", lone("H", "Cl", turn=30)), ("H-Cl at 40 deg", lone("H", "Cl", turn=40)),
                ("H-Br upright", lone("H", "Br", turn=-90)),
                ("O=N=O flat", lone("O", "N", "O", order=2)), ("O=N=O upright", lone("O", "N", "O", turn=90, order=2))):
    S = Scene(); S.add(*carried(m)); show(name, S)

# left alone: a bent triatomic in any turn (water, a carbene), a metal with its ligands (Pd(PPh3)2 on end), an O=C=O
# whose C is a bare vertex, H-Br upright with an arrow from its bond (a reagent), skeletal ethene upright, "HCl" as one
# label
for name, m in (("H2O bent, on end", lone("O", "H", "H", bent=True, turn=-60)),
                ("Pd(PPh3)2 upright", lone("PPh3", "Pd", "PPh3", turn=90)),
                ("O=C=O upright, C bare", lone("O", "C", "O", turn=90, order=2))):
    S = Scene(); S.add(*carried(m)); show(name, S)
S = Scene(); S.add(lone("N", "O", turn=90, order=3)); show("N#O upright, built on its own", S)
S = Scene(); al = from_smiles("C=C"); hb = lone("H", "Br", turn=90); S.row([al, hb]); S.add(carried(hb)[0])
S.curly((al[0], al[1]), hb.atoms[0]); S.curly((hb.atoms[0], hb.atoms[1]), hb.atoms[1]); show("H-Br upright, arrows on it", S)
S = Scene(); m = Mol(); c = m.atom("C", (0, 0)); m.attach(c, 90, order=2); S.add(*carried(m)); show("ethene upright, skeletal", S)
S = Scene(); m = Mol(); m.atom("HCl", (0, 0)); S.add(m); show("HCl as one label", S)

# split() levels a piece of two heavy atoms with Hs too (1.2.2): methanol leaving at 60 deg reads HO-Me (examples/02)
m = Mol(); c = m.atom("C", (0, 0)); o = m.attach(c, 60, "O", name="o"); m.attach(o, 150, "H"); me = m.attach(o, 60, "Me", name="me")
m.attach(c, 180, "Me"); before = m.copy(); m.unbond(c, o); meoh = m.split(o); meoh.tidy(); S = Scene(); S.add(before, m, meoh)
print("methanol O-Me at", round(ang(meoh["me"].xy - meoh["o"].xy)) % 360, "deg, O labelled", meoh["o"].label)
show("methanol split off", S)
