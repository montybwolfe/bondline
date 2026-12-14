# Sweep 3 of curly-arrow mechanisms (Favorskii ring contraction, epoxide opening):
# 1. A centre left uneven by a ring opened with unbond(): check()'s hint names the swing() (one branch, the smallest
#    that will do, or two) that brings all three bonds within 105-135 deg; the turn it named before could leave the
#    centre still uneven (the Favorskii ring opening, methoxide opening an epoxide). Each hint is applied and the
#    centre's three bond angles measured. Since sweep 3's unbond() spreads a three-membered ring's bonds itself, the
#    Favorskii and epoxide centres come out even with no hint at all; since sweep 4's, the oxetane (four-ring) opening too.
import re
from bondline import *

def issues(S):
    S._build(); return S.check(quiet=True) or []

# 1. hint -> swing() -> even
def favorskii():
    P = from_smiles("O=C1C2CCCC12"); o, c1, c2 = P.atoms[0], P.atoms[1], P.atoms[2]
    T = P.copy(); meo = alkoxide("Me"); T.attack(meo, T[c1]); T.join(T[meo.key], T[c1]); T[meo.key].charge = 0
    T.find(T[c1], T[o]).order = 1; T[o].charge = -1
    S = Scene(Style()); S.curly(T[o].lp(), (T[o], T[c1])); S.curly((T[c1], T[c2]), T[c2])
    U = T.copy(); U.unbond(U[c1], U[c2]); U.find(U[c1], U[o]).order = 2; U[o].charge = 0; U[c2].charge = -1
    S.row([T, S.arrow(), U]); return S, U
def epoxide():
    S = Scene(Style()); m = from_smiles("CC1CO1"); ch2, o = m.atoms[2], m.atoms[3]
    meo = alkoxide("Me"); m.attack(meo, ch2); S.curly(meo.key.lp(), ch2); S.curly((ch2, o), o)
    m2 = m.copy(); m2.unbond(m2[ch2], m2[o]); m2.join(m2[ch2], m2[meo.key]); m2[meo.key].charge = 0; m2[o].charge = -1
    S.row([m, S.arrow(), m2]); return S, m2
def oxetane():
    S = Scene(Style()); m = from_smiles("CC1CCO1"); ch2, o = m.atoms[3], m.atoms[4]
    meo = alkoxide("Me"); m.attack(meo, ch2); S.curly(meo.key.lp(), ch2); S.curly((ch2, o), o)
    m2 = m.copy(); m2.unbond(m2[ch2], m2[o]); m2.join(m2[ch2], m2[meo.key]); m2[meo.key].charge = 0; m2[o].charge = -1
    S.row([m, S.arrow(), m2]); return S, m2
key = lambda s: int(s) if s.isdigit() else s
for f, ctr in ((favorskii, 1), (epoxide, 1), (oxetane, 1)):
    S, M = f(); hs = [x[x.index("(a ring"):] for x in issues(S) if "(a ring" in x]
    calls = re.findall(r"swing\(Atom\([^:]+:([^)]+)\), Atom\([^:]+:([^)]+)\), (-?\d+)\)", " ".join(hs))
    S2, M2 = f()
    for a, p, d in calls: M2.swing(M2[key(a)], M2[key(p)], float(d))
    c = M2[key(calls[0][1]) if calls else ctr]; v = sorted(ang(n.xy - c.xy) % 360 for n in M2.nbrs(c))
    print(f"{f.__name__}: hint", [(a, p, int(d)) for a, p, d in calls], "-> angles at the centre after it:",
          sorted(round((v[(k + 1) % 3] - v[k]) % 360) for k in range(3)))

