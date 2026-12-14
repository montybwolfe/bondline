# Audit of curly arrows (1.2.0). Homolysis: the two fishhooks of one bond are placed as a pair, not one after the
# other: from the middle of the bond, parting as a V where they share it (Clayden's seagull), as near mirror images as
# the room allows and no more unlike in turn than check() allows, and on the other side of the bond when no clean pair
# fits on the side first chosen (tBuO-OtBu drawn upright looped round an O; a hook onto an unlabelled CH3 looped 240
# deg; benzyl bromide's pair was unlike). The same figure whichever fishhook is written first. side= or bend= on one
# of the two sets the other's to match (side= on one put the pair on opposite sides). branch() on a reaction
# arrow already laid out in a row moves what follows it in that row along as the arrow grows (it ran the arrow into
# the product), and check() reports a reaction arrow or its text within 1 pt of a structure's bond. from_smiles(abbrev=)
# keeps an atom with a map number drawn (CO2Me swallowed [O:2] and [CH3:3]; MeMgBr swallowed the mapped methyl).
import numpy as np
from bondline import *

def t_on(b, X):
    p, q = b._vis; v = q - p; return round(float((np.asarray(X) - p) @ v / (v @ v)), 2)

def homolysis(name, smi, rot=0, first=1):
    S = Scene(Style()); m = from_smiles(smi, rotate=rot); a, b = m.map(1), m.map(2)
    if first == 1: S.fish((a, b), a); S.fish((a, b), b)
    else: S.fish((a, b), b); S.fish((a, b), a)
    S.row([m]); S.save(name + ".png")
    cs = sorted(S.curlies, key=lambda c: c.dst is b); bd = m.find(a, b)
    print(f"== {name}: " + "; ".join(f"to {c.dst!r} {c._sweep:.0f} deg, tail {t_on(bd, c._T)}" for c in cs))
    for x in S._arrow_issues(): print("  ", x)
    return [np.round(c._pts - S.P(a), 2) for c in cs]

homolysis("br2", "[Br:1][Br:2]")
homolysis("peroxide_upright", "CC(C)(C)[O:1][O:2]C(C)(C)C", rot=90)
homolysis("ethyl_ch3", "[CH3:1][CH2:2]C")
homolysis("benzyl_bromide", "c1ccccc1[CH2:1][Br:2]")
p, q = homolysis("order_12", "CC(=O)[O:1][O:2]C(C)=O"), homolysis("order_21", "CC(=O)[O:1][O:2]C(C)=O", first=2)
print("== same whichever is written first:", all(np.array_equal(x, y) for x, y in zip(p, q)))
for which in (0, 1):                     # side= on one of the two sets the other's: the same side of the bond (they
    S = Scene(Style()); m = from_smiles("CC(C)(C)[O:1][O:2]C(C)(C)C"); a, b = m.map(1), m.map(2)   # sat on opposite sides)
    S.fish((a, b), a, **({"side": "left"} if which == 0 else {})); S.fish((a, b), b, **({"side": "left"} if which == 1 else {}))
    S.row([m]); S.save(f"side_on_{which}.png")
    print(f"== side='left' on fishhook #{which} only: {[round(c._sweep) for c in S.curlies]} deg;", S._arrow_issues() or "check OK")

print("== branch() after row(): the product moves along")
xs = []
for before in (True, False):
    S = Scene(Style()); a = from_smiles("CC(=O)Cl"); b = from_smiles("CC(=O)OC"); ar = S.arrow(above="MeOH", below="pyridine")
    if before: S.branch(ar, "HCl", kind="out")
    S.row([a, ar, b])
    if not before: S.branch(ar, "HCl", kind="out")
    S.save(f"branch_{'before' if before else 'after'}.png"); xs.append(round(min(x.xy[0] for x in b.atoms), 3))
    print(f"   branch {'before' if before else 'after'} row: product from x = {xs[-1]} BU; check {S.check(quiet=True)}")
S = Scene(Style()); a = from_smiles("CC(=O)Cl"); b = from_smiles("CC(=O)OC")
ar = S.arrow(above="MeOH", below="pyridine"); S.row([a, ar, b]); b.move(-1.8, 0); S.save("arrow_into_product.png")
print("   product moved onto the arrow by hand:", [x for x in S.check(quiet=True) if "reaction arrow" in x])

print("== abbrev= keeps mapped atoms")
for smi in ("C[C:1](=O)[O:2][CH3:3]", "[CH3:3][Mg]Br", "c1ccccc1[C:1](=O)[O:2]C"):
    m = from_smiles(smi, abbrev=True); got = []
    for k in (1, 2, 3):
        try: got.append(f"{k}:{m.map(k).label or m.map(k).el}")
        except KeyError: pass
    print(f"   {smi:26} {len(m.atoms)} atoms, maps {got}")
