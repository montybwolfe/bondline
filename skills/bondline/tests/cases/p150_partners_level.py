# Partners in a mechanism stand side by side and level, each in its own pose, their reacting ends facing (1.2.12, from the
# Wieland-Miescher figure whose enone sat below the enolate); a species is written one way in every step, its H drawn out
# only where an arrow uses it (hydroxide was O-H in one step and OH in the next); and check() notes an O-H drawn out in a
# step that doesn't use it, also where another step does. The chain two partners make runs on as a level zigzag; HO and NHMe
# on one ring carbon stand clear of each other; ethoxide's end lies over instead of hanging down.
from bondline import *
T = {"michael": ("[CH3:1][C:2](=[O:3])C1CCCC1=O.[CH2:4]=[CH:5][C:6](=[O:7])C.[OH-:8]", "8>H1; H1-1>1-2; 2=3>3", "3>3-2; 2=1>4; 4=5>5-6; 6=7>7", "7>7-6; 6=5>H8; H8-8>8"),
     "aldol": ("[CH3:1][C:2](=[O:3])C.[CH:4](=[O:5])c1ccccc1.[OH-:6]", "6>H1; H1-1>1-2; 2=3>3", "3>3-2; 2=1>4; 4=5>5", "5>H6; H6-6>6"),
     "claisen": ("[CH3:1][C:2](=[O:3])OCC.C[C:4](=[O:5])[O:6]CC.[O-:7]CC", "7>H1; H1-1>1-2; 2=3>3", "3>3-2; 2=1>4; 4=5>5", "5>5-4; 4-6>6"),
     "enolate_alkylation": ("[CH2:1]=[C:2]([O-:3])c1ccccc1.[CH2:4]([Br:5])c1ccccc1", "3>3-2; 2=1>4; 4-5>5"),
     "enolate_mvk": ("CC(=O)[CH2-:1].[CH2:5]=[CH:6][C:7](=[O:8])C.[OH2:9]", "1>5; 5=6>6-7; 7=8>8", "8>8-7; 7=6>H9; H9-9>9"),
     "imine": ("[O:2]=[C:1]1CCCCC1.[NH2:3]C.[OH3+:4]", "3>1; 1=2>2", "2>H4; H4-4>4", "4>H3; H3-3>3", "2>H4; H4-4>4", "3>3-1; 1-2>2", "4>H3; H3-3>3"),
     "malonate": ("CCOC(=O)[CH2:1][C:2](=[O:3])OCC.[O-:4]CC", "4>H1; H1-1>1-2; 2=3>3"),
     "ester_hydrolysis": ("CC[C:1](=[O:2])[O:3]C.[OH-:4]", "4>1; 1=2>2", "2>2-1; 1-3>3", "3>H4; H4-4>4")}
for nm, (sp, *st) in T.items():
    print("==", nm); S = Scene(Style()); its = S.mechanism(sp, *st); print(S.save(nm + ".png", dpi=170)); S.check()
    mid = lambda atoms: (min(a.xy[1] for a in atoms) + max(a.xy[1] for a in atoms)) / 2
    for m in (x for x in its if isinstance(x, Mol)):
        for a in dict.fromkeys(c.dst for c in S.curlies if isinstance(c.dst, Atom) and c.dst.label == "C" and c.dst in m.atoms):
            f = m.frag(a); o = [x for x in m.atoms if x not in f]
            if sum(x.label != "H" for x in o) > 2: print(f"   the partners' middles differ by {abs(mid(f) - mid(o)):.1f} BU in height")
print("== an O-H drawn out where no arrow uses it, used in the next step"); S = Scene(Style())
a = from_smiles("C[C:2]([O-:3])(C)C"); w = water(); a.protonate(w, a.map(3))
b = a.copy(); S.curly(a.map(3).lp(), a[w.h]); S.curly((a[w.h], a[w.key]), a[w.key])
S.row([b, S.arrow(), a]); S.check()
