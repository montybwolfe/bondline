# Audit of scene layout and the 1.2.0 figure types (schemes, profiles, scope tables): balance() reads a reagent taken
# in and a by-product given off together (an esterification with "MeOH" above and "−H2O" below gained CH2, which no
# single formula matched, so it was flagged), and the labels of branch() co-reagents and by-products on an arrow or a
# cycle count as arrow text; scope tables read a spreadsheet's footnote markers (76b, 76 b, 76ᵇ, 76^b, 76[b], 5:1b,
# which printed as written, without the unit) and take the compound number from a Product column over an Entry
# column, whatever their order (Product before Entry numbered the compounds 1, 2, 3); two ΔG arrows that meet at one
# level (ΔG‡ from 1 up to TS2, ΔG° from 1 down to 3) stand apart, not with their heads 5 pt apart on the shared guide.
from bondline import *
from bondline._chem import _scope_entries

print("== balance(): a reagent in and a by-product out together")
def esterify(above, below):
    S = Scene(); a = from_smiles("CC(=O)O"); e = from_smiles("CC(=O)OC")
    S.row([a, S.arrow(above=above, below=below), e]); S.balance(a, e)
esterify("MeOH, H2SO4 (cat.)", "−H2O")          # MeOH in, water out: OK
esterify("MeOH, H2SO4 (cat.)", "reflux")        # water not said: flagged
esterify("EtOH, H2SO4", "−H2O")                 # the wrong alcohol for a methyl ester: flagged
S = Scene(); a = from_smiles("CC(=O)Cl"); p = from_smiles("CC(=O)NC")
S.row([a, S.arrow(above=from_smiles("CN"), below="−HCl"), p]); S.balance(a, p)   # a reagent drawn as a structure

print("== balance(): branch() labels on a reaction arrow and on a cycle")
S = Scene(); a = from_smiles("CC(=O)Cl"); p = from_smiles("CC(=O)NC")
ar = S.arrow(above="Et3N", below="CH2Cl2"); S.branch(ar, "MeNH2", kind="in"); S.branch(ar, "HCl", kind="out")
S.row([a, ar, p]); S.balance(a, p)
S = Scene(); x = from_smiles("CC(=O)O"); y = from_smiles("CC(=O)OC")
c = S.cycle([(x, 90), (y, -90)]); S.branch(c, 0, "MeOH", kind="in"); S.branch(c, 0, "H2O", kind="out")
S.branch(c, 0, "esterification", kind="step"); S.balance(x, y)

print("== scope_values(): footnote markers as a spreadsheet keeps them")
for v in ("76^{b}", "76b", "76 b", "76ᵇ", "76^b", "76[b]", "76b,c", ">99", "n.d.", "95 (88)"):
    print(f"  {v!r:10} -> {scope_values({'yield': v, 'ee': '90'})}")
for d in ("5:1b", ">20:1 c", "95:5ᵇ", "5:1"): print(f"  dr {d!r:9} -> {scope_values({'yield': '70', 'dr': d})}")

print("== scope entries: the compound number from Product, not Entry")
for csv in ("Entry,Product,Ar,Yield (%)\n1,2a,Ph,95\n", "Product,Entry,Ar,Yield (%)\n2a,1,Ph,95\n",
            "Entry,Ar,Yield (%)\n1,Ph,95\n", "﻿ID,Ar,Yield (%)\r\n7,Ph,95\r\n"):
    print(f"  {csv.splitlines()[0].lstrip(chr(0xfeff)):28} -> no {_scope_entries(csv)[0]['no']}")
S = Scene(Style()); S.scope("Product,Entry,R,Yield (%),ee (%)\n2a,1,OMe,92,96\n2b,2,F,76b,93\n", core="O[C@H](C)c1ccc([*:1])cc1",
                            footnote="^{b} 48 h.")
S.save("scope_markers.png", dpi=300); S.check()
print("  captions", [c[1] for c in S.captions])

print("== profile(): two ΔG arrows meeting at one level stand apart")
S = Scene(Style())
pf = S.profile([("<b>1</b>", 0.0), ("TS1", 18.2), ("<b>2</b>", -5.4), ("TS2", 24.7), ("<b>3</b>", -12.9)], style="levels",
               unit="kcal mol^{−1}", scale=True, deltas=[(0, 3), (0, 4)])
g = sorted(pf["dgeo"], key=lambda g: g["x"]); B = S.st.bond
print(f"  arrows at x {[round(q['x'] / B, 2) for q in g]} BU, {abs(g[1]['x'] - g[0]['x']) / B:.2f} BU apart, points {[(q['i'], q['j']) for q in g]}")
S.save("dft_two_arrows.png", dpi=300); S.check()
