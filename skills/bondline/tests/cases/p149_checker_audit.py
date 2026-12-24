# check()'s rules for one-step additions and SN2, from the 1.2.11 audit. Both new bonds to a C=C formed in one step go onto
# one face: on an open chain (E and Z), on a ring and where the added H is left undrawn, the right diastereomer passes and
# the wrong one is reported; Br2 drawn as one attack with an anti product is not a one-step addition. SN2 at a vinyl or aryl
# carbon, at a tertiary carbon, and with hydroxide leaving are reported; the same groups leaving by routes that work, not.
# And mechanisms the audit found drawn wrong: a chain that closes a ring with two groups on each end, one that closes at a
# carbon with a leaving group and two methyls, a tertiary amine closing a ring, a lone H+ or H- keeping its charge, an H
# passed between two molecules' carbons clear of the other's methyl, and the steps given as one list.
import re
from bondline import *
from bondline._mol import Bond

# (the additions are read without solving the arrows' paths, which is most of a check's time)
def found(S): return [f["text"] for f in S.findings] or ["none"]
def addition(name, alkene, reagent, arrows, make, brk, sty):
    S = Scene(Style()); m = from_smiles(alkene); r = from_smiles(reagent)
    i, j = next((b.a, b.b) for b in m.bonds if b.order == 2)
    if reagent == "B": r.attach(r.atoms[0], 0, "H")
    n = dict(i=i, j=j, **{f"r{k}": a for k, a in enumerate(r.atoms)}); m.merge(r); m.dock(n["r0"], i, 90, 1.8)
    pair = lambda e: tuple(n[x] for x in e.split("-"))
    for s, d in arrows: S.curly(pair(s), n[d] if d in n else pair(d) if m.find(*pair(d)) else Mid(*pair(d)))
    p = m.copy()
    for e in brk: p.unbond(*(p[x] for x in pair(e)))
    for e in make:
        a, b = (p[x] for x in pair(e))
        if b in p.frag(a): p.bonds.append(Bond(a, b, 1))
        else: p.join(a, b)
    p.find(p[i], p[j]).order = 1
    for b in p.bonds:
        if "Si" in (b.a.label, b.b.label): b.order = 1
    for e, s in zip(make, sty): p.stereo(*(p[x] for x in pair(e)), s)
    S.row([m, S.arrow(), p]); S._mechanism()
    print(f"== {name}, {' and '.join(sty)}:", *found(S), sep="\n   ")
for nm, alk in (("E", "C/C=C/C"), ("Z", "C/C=C\\C"), ("ring", "C1=CCCCC1"), ("three groups", "CC/C(C)=C/C")):
    for sty in (("wedge", "wedge"), ("wedge", "hash")):
        if nm in "EZ": addition(f"two O's on one reagent, {nm}", alk, "O=[Si]=O", [("i-j", "r0"), ("r0-r1", "r1"), ("r1-r2", "r2-j")], ["i-r0", "j-r2"], [], sty)
        addition(f"hydroboration, {nm}", alk, "B", [("i-j", "i-r0"), ("r0-r1", "r1-j")], ["i-r0", "j-r1"], ["r0-r1"], sty)
S = Scene(Style()); m = from_smiles("C1=CCCCC1"); r = from_smiles("BrBr"); b1, b2 = r.atoms; m.merge(r); m.dock(b1, m.atoms[0], 90, 1.8)
i, j = m.atoms[:2]; S.curly((i, j), b1); S.curly((b1, b2), b2); p = m.copy(); p.unbond(p[b1], p[b2]); p.join(p[i], p[b1]); p.join(p[j], p[b2])
p.find(p[i], p[j]).order = 1; p.stereo(p[i], p[b1], "wedge"); p.stereo(p[j], p[b2], "hash"); S.row([m, S.arrow(), p]); S._mechanism(); print("== bromine in one attack, trans product:", any("same face" in t for t in found(S)))

M = {
    "SN2 at a vinyl carbon": ("C=[CH:1][Br:2].[OH-:3]", "3>1; 1-2>2"),
    "SN2 at an aryl carbon": ("c1cc[c:1](cc1)[Br:2].[OH-:3]", "3>1; 1-2>2"),
    "SN2 at a tertiary carbon": ("C[C:1](C)(C)[Br:2].[OH-:3]", "3>1; 1-2>2"),
    "hydroxide leaving": ("C[CH2:1][OH:2].[Br-:3]", "3>1; 1-2>2"),
    "methoxide leaving, nothing to drive it": ("C[C:1](C)(C)[O:2]C", "1-2>2"),
    "water leaving": ("C[CH2:1][OH2+:2].[Br-:3]", "3>1; 1-2>2"),
    "a tertiary bromide ionising": ("C[C:1](C)(C)[Br:2]", "1-2>2"),
    "an epoxide opening": ("C[C:1]1(C)C[O:2]1.[OH-:3]", "3>1; 1-2>2"),
    "a tosylate-like group leaving": ("C[CH2:1][O:2]S(=O)(=O)C.[I-:3]", "3>1; 1-2>2"),
    "E1cB": ("C[CH:1]([OH:2])[CH-:3]C=O", "3>3-1; 1-2>2"),
    "a hydride lost": ("C[CH:1](C)O", "1-H1>H1"),
    "polyene closing": ("C[C+:1](C)CCC[C:3](C)=[CH:2]CC[C:5](C)=[CH:4]C", ["3=2>1", "5=4>3"]),
    "a tertiary amine closing": ("C[N:1](C)CCC[CH2:2][Br:3]", "1>2; 2-3>3"),
    "closing at CMe2Br": ("[NH2:1]CCC[C:2](C)(C)[Br:3]", "1>2; 2-3>3"),
}
for k, (sp, st) in M.items():
    S = Scene(Style())
    try: S.mechanism(sp, st)
    except ValueError as e: print(f"== {k}: refused:", e); continue
    S.save(re.sub(r"\W+", "_", k) + ".png", dpi=110); S.check(quiet=True); print(f"== {k}:", *found(S), sep="\n   ")
for bad in (("3>1", "x", 2), 7):
    try: Scene(Style()).mechanism("[CH3:1][Br:2].[OH-:3]", bad)
    except ValueError as e: print("refused:", e)
