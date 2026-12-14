# Sweep 4, s4-figures (whole figures as a chemist asks for them: schemes, cycles, profiles, scope tables, combined
# figures). What this pins: a grey ΔG arrow's guide from a level both pathways share is not drawn a second time along
# the black guide there (two dash patterns, one on the other); check() names an energy profile drawn over a structure
# placed by hand (it said OK); aq., conc. and a molarity on a scheme arrow bring water to check()'s element rule (6 M
# HCl hydrolysing a nitrile was a note); an o-, m-, p- locant opening a bracket is italic in text ((p-cymene) after
# a descriptor); a scope R value with a ring position (4-OMe) says what to give instead; and check() names a bare
# vertex lost in a straight line of single bonds (an SN2 transition state's carbon read as one long bond).
import numpy as np
from bondline import *
from bondline._text import _chemtext

print("== profile: one guide on a level both pathways share")
S = Scene(Style())
pf = S.profile([("R", 0), ("TS1", 92.5), ("I", 60.1), ("TS2", 68.0), ("P", -15.3)], deltas=[(0, 1), (0, 4)],
               path2=[None, "skip", ("TS'", 105.0), "skip", None], deltas2=[(0, 2)], height=9)
S.save("p134_guides.png", dpi=200)
y0 = pf["ys"][0]; grey, black = [], []
for pr in S._profile_prims(pf):
    P = np.asarray(pr[1], float)
    if pr[0] == "line" and pr[4] is not None and len(P) == 2 and abs(P[0][1] - y0) < 1e-6 and abs(P[1][1] - y0) < 1e-6:
        (grey if pr[3] != S.st.ink else black).append(sorted(P[:, 0]))
over = sum(max(0.0, min(g[1], b[1]) - max(g[0], b[0])) for g in grey for b in black)
print(f"  dashed guides on R's level: black {len(black)}, grey {len(grey)}, grey over black {over:.1f} pt")
S.check()

print("== check(): a profile drawn over a structure")
S = Scene(Style())
S.profile([("A", 0), ("TS", 60), ("B", -20)])
S.row([from_smiles("C1=CCC=C1"), S.arrow(above="Δ"), from_smiles("C1CC2C=CC1C2")])
S.save("p134_over.png", dpi=100); S.check()
S = Scene(Style())
S.profile([("A", 0), ("TS", 60), ("B", -20)])
S.row([from_smiles("C1=CCC=C1"), S.arrow(above="Δ"), from_smiles("C1CC2C=CC1C2")], y=-5)
S.save("p134_clear.png", dpi=100); S.check()

print("== check(): water in aq., conc. and molar conditions")
for cond in ["6 M HCl, Δ", "aq. HCl, reflux", "conc. HCl", "HCl, Δ", "1 M HCl in Et2O"]:
    S = Scene(Style())
    a = from_smiles("N#CCc1ccccc1"); b = from_smiles("OC(=O)Cc1ccccc1", like=a)
    S.row([a, S.arrow(above=cond), b]); S.save("p134_aq.png", dpi=100); S.check(quiet=True)
    print(f"  {cond:16} notes {len([f for f in S.findings if f['severity'] == 'note'])}")

print("== text: o-, m-, p- italic after a bracket")
for s in ["RuCl[(S,S)-TsDPEN](p-cymene)", "(p-cymene)RuCl", "Ru(p-cymene)Cl2", "(m-CPBA)", "(p)"]:
    print(f"  {s:30} {_chemtext(s)}")

print("== scope: a ring position as an R value")
try: scope_product("C[C@@H](O)c1ccc(cc1)[*:1]", {"R1": "4-OMe"})
except ValueError as e: print("  ValueError:", str(e)[:120])

print("== check(): a bare vertex in a straight line of single bonds")
def sn2(lab):
    S = Scene(Style())
    m = from_smiles("[CH3:2][Br:3]"); oh = hydroxide(); m.attack(oh, m.map(2)); oh.key.name = "O"
    S.curly(m["O"].lp(), m.map(2)); S.curly((m.map(2), m.map(3)), m.map(3))
    ts = m.copy(); ts.bond(ts["O"], ts.map(2), style="dash"); ts.bond(ts.map(2), ts.map(3), style="dash")
    if lab: ts.map(2).label = lab; ts.map(2).show = True
    p = m.copy(); p.join(p["O"], p.map(2)); br = p.release(p.map(3), p.map(2)); br.map(3).charge = -1; p["O"].charge = 0
    S.brackets([ts], charge="‡"); S.row([m, S.arrow(), ts, S.arrow(), p, S.plus(), br])
    S.save("p134_ts.png", dpi=200); S.check()
sn2(None); sn2("CH3")
S = Scene(Style()); S.row([from_smiles("CC#CC"), from_smiles("C=C=C")]); S.save("p134_sp.png", dpi=100); S.check()

print("== like=: a centre that loses a group from a cross is spread to 120 deg (an alcohol dehydrated)")
alc = from_smiles("OC(C)(C)c1ccc(OC)cc1"); ene = from_smiles("C(C)(=C)c1ccc(OC)cc1", like=alc)
c0 = ene[0]; t = sorted(round(np.degrees(np.arctan2(*(n.xy - c0.xy)[::-1]))) % 360 for n in ene.nbrs(c0))
print("  bonds at the alkene carbon (deg):", [(t[(k + 1) % 3] - t[k]) % 360 for k in range(3)])
S = Scene(Style()); S.row([alc, S.arrow(above="TsOH", below="PhMe, Δ"), ene]); S.save("p134_like.png", dpi=150); S.check()
