# A substrate-scope table: asymmetric transfer hydrogenation of aryl ketones with Noyori's Ru-TsDPEN catalyst, the
# general scheme above a grid of products grouped by ketone type. The yields and ee values are illustrative.
from bondline import *

core = "C[C@H](O)[*:1]"                                  # (S)-1-arylethanols, from the (S,S) catalyst
S = Scene(Style())
gen = from_smiles(core, labels={3: "Ar"}); sm = from_smiles("CC(=O)[*:1]", labels={3: "Ar"}, like=gen)
S.caption(sm, "<b>1</b>"); S.caption(gen, "<b>2</b>")
r1 = S.row([sm, S.arrow(above=["RuCl[(<i>S</i>,<i>S</i>)-TsDPEN]", "(<i>p</i>-cymene) (1 mol%)"],
                        below="HCO_2H/Et_3N (5:2), 28 °C"), gen])
rows = S.scope("""group,no,Ar,yield,ee
Aryl ketones,2a,Ph,95,97
Aryl ketones,2b,4-MeOC6H4,92,96
Aryl ketones,2c,4-ClC6H4,96,95
Aryl ketones,2d,3-BrC6H4,94,96^{b}
Aryl ketones,2e,2-naphthyl,90,97
Heteroaryl ketones,2f,2-furyl,88,93
Heteroaryl ketones,2g,2-thienyl,91,95
Heteroaryl ketones,2h,3-pyridyl,85,94^{c}
""", core=core, like=gen, color="#1F4FD1", under=r1, cols=5,
    footnote="Conditions: <b>1</b> (1.0 mmol), catalyst (1 mol%), HCO_2H/Et_3N (5:2, 1.0 mL), 28 °C, 20 h. Isolated "
             "yields; ee by chiral HPLC. ^{b}36 h. ^{c}2 mol% catalyst.")
for r in rows:
    for it in r:
        if isinstance(it, Group): print(stereo_report(it.mols[0], quiet=True)["atoms"])
print(S.save("scope.png", dpi=260)); S.check()
