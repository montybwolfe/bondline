# Substrate-scope tables (S.scope, 1.2.0): a grid of products from a core with R sites and a CSV or a list, each with
# its bold compound number and a results line, the shared part laid out alike and level across each row, the varying
# part coloured; under a general scheme, with a footnote wrapped to the table's width. Also: whole-product SMILES with
# the shared part found by MCS, a CSV file with a quoted scope-table aryl, and the errors for bad input.
from bondline import *

# R groups as scope tables write them, put on a core with its stereocentre kept
for core, vals in [("O=C([*:1])C[C@H](O)[*:2]", {"R1": "4-MeOC6H4", "R2": "Ph"}),
                   ("O=C([*:1])C[C@H](O)[*:2]", {"R1": "3,5-(CF3)2C6H3", "R2": "cyclohexyl"}),
                   ("[*][C@@H](O)C#N", {"R": "2-thienyl"}), ("[*][C@@H](O)C#N", {"R": "H"}),
                   ("[*:1]/C=C/[*:2]", {"R1": "4-(MeO2C)C6H4", "R2": "CO2Et"}), ("Cc1ccc([*:1])cc1", {"R1": "Bpin"})]:
    smi = scope_product(core, vals); print(core, vals, "->", smi, list(stereo_report(from_smiles(smi), quiet=True)["atoms"].values()))
print(scope_values({"yield": "85", "ee": "94"}), "|", scope_values({"yield": "72%", "dr": ">20:1", "note": "gram scale"}),
      "|", scope_values({"yield": "n.r."}), "|", scope_values({"er": "97:3", "ee": "94% ee"}),
      "|", scope_values({"yield": "76^{b}", "ee": "88^{c}"}), "|", scope_values({"yield": "72%^{b}", "dr": ">20:1^{d}"}))

# an asymmetric aldol: the general scheme, then the table under it, R groups in blue
S = Scene(Style())
core = "O=C([*:1])C[C@H](O)[*:2]"
sm = from_smiles("O=C([*:1])C", labels={2: "R1"}); gen = from_smiles(core, labels={2: "R1", 6: "R2"})
S.caption(sm, "<b>1</b>"); S.caption(gen, "<b>3</b>")
r1 = S.row([sm, S.arrow(above="R^{2}CHO (1.5 equiv.)\ncat. (10 mol%)", below="THF, −20 °C, 24 h"), gen])
rows = S.scope("""no,R1,R2,Yield (%),ee (%)
3a,Ph,Ph,92,96
3b,4-MeOC6H4,Ph,88,95
3c,4-FC6H4,Ph,90,97
3d,4-CF3C6H4,Ph,85,93
3e,2-naphthyl,Ph,81,96
3f,2-thienyl,Ph,76,91
3g,Me,Ph,70,88
3h,Ph,cyclohexyl,83,>99
3i,Ph,2-furyl,79,90
""", core=core, like=gen, color="#1F4FD1", under=r1,
    footnote="Conditions: <b>1</b> (0.20 mmol), aldehyde (0.30 mmol), cat. (10 mol%), THF (1.0 mL), −20 °C, 24 h. "
             "Isolated yields; ee by chiral HPLC.")
print("aldol: rows of", [len(r) for r in rows]); S.check(); S.save("aldol_scope.png")
for r in rows: print([list(stereo_report(it.mols[0], quiet=True)["atoms"].values()) for it in r])

# groups: a heading over each group's first row; footnote markers after the unit; a number keeps its unit in the
# footnote's wrapping
S = Scene(Style())
S.caption(sm2 := from_smiles("O=C([*:1])C", labels={2: "R1"}), "<b>1</b>")
S.caption(gen2 := from_smiles(core, labels={2: "R1", 6: "R2"}), "<b>3</b>")
r1 = S.row([sm2, S.arrow(above="R^{2}CHO (1.5 equiv.)\ncat. (10 mol%)", below="THF, −20 °C, 24 h"), gen2])
rows = S.scope("""group,no,R1,R2,yield,ee
Aryl ketones,3a,Ph,Ph,92,96
Aryl ketones,3b,4-MeOC6H4,Ph,88,95
Aryl ketones,3c,4-FC6H4,Ph,90,97
Aryl ketones,3d,4-CF3C6H4,Ph,85,93
Heteroaryl and alkyl ketones,3e,2-thienyl,Ph,76^{b},91
Heteroaryl and alkyl ketones,3f,Me,Ph,70,88^{c}
Aldehydes,3g,Ph,cyclohexyl,83,>99
Aldehydes,3h,Ph,2-furyl,79,90
""", core=core, like=gen2, color="#1F4FD1", under=r1,
    footnote="Conditions: <b>1</b> (0.20 mmol), aldehyde (0.30 mmol), cat. (10 mol%), THF (1.0 mL). Isolated yields; "
             "ee by chiral HPLC. ^{b}At 0 °C. ^{c}48 h.")
print("groups: rows of", [len(r) for r in rows], "headed", [r[0].s for r in rows if isinstance(r[0], Text)])
S.check(); S.save("grouped_scope.png")

# whole products given as SMILES (no core): the shared part found among them, coloured parts beyond it
S = Scene(Style())
S.scope([{"no": "5a", "smiles": "O=C1N(C)C(=O)[C@@H]2[C@H]1[C@@H](c1ccccc1)C=C2", "yield": 91, "dr": ">20:1"},
         {"no": "5b", "smiles": "O=C1N(C)C(=O)[C@@H]2[C@H]1[C@@H](c1ccc(Br)cc1)C=C2", "yield": "84", "dr": "15:1"},
         {"no": "5c", "smiles": "O=C1N(C)C(=O)[C@@H]2[C@H]1[C@@H](C)C=C2", "yield": "n.r."},
         {"no": "5d", "smiles": "O=C1N(C)C(=O)[C@@H]2[C@H]1[C@@H](CCCC)C=C2", "yield": 66, "dr": "8:1", "note": "gram scale"},
         {"no": "5e", "smiles": "O=C1N(Cc2ccccc2)C(=O)[C@@H]2[C@H]1[C@@H](c1ccccc1)C=C2", "yield": 88, "dr": ">20:1"}],
        cols=3, color="#2E7D32", footnote="Isolated yields; dr by ^{1}H NMR of the crude mixture.")
S.check(); S.save("smiles_scope.png")

# a CSV file, one unnumbered R site, er
open("scope.csv", "w").write('Entry,Ar,Yield (%),er\n7a,Ph,95,97:3\n7b,4-BrC6H4,90,96:4\n7c,3-pyridyl,71,93:7\n'
                             '7d,"3,5-(CF3)2C6H3",88,98:2\n')
S = Scene(Style()); S.scope("scope.csv", core="C[C@H](N)[*]", color="#E8261A"); S.check(); S.save("csv_scope.png")

for bad in [dict(entries=[{"no": "1", "R2": "Me"}], core="C[*:1]"), dict(entries=[{"no": "1", "Rx": "Me"}], core="C[*:1]"),
            dict(entries=[{"no": "1", "R1": "Me"}]), dict(entries=[{"no": "1", "R1": "Qq"}], core="C[*:1]"),
            dict(entries=[{"no": "1", "R": "Me"}], core="C[*]C[*]"), dict(entries=[{"no": "1", "R1": "4-MeC6H3"}], core="C[*:1]"),
            dict(entries=[]), dict(entries="no,R1")]:
    try: Scene(Style()).scope(**bad); print("accepted", bad)
    except ValueError as e: print("refused:", e)

# the core's methyl is not matched onto a ring carbon of the aryl put on it (4-MeOC6H4: the OH sits level across the row)
S = Scene(Style()); rows = S.scope("no,Ar,yield\na,Ph,95\nb,4-MeOC6H4,92\nc,3-BrC6H4,94\n", core="C[C@H](O)[*:1]", color="#1F4FD1")
print("OH heights:", [round(float(next(a for a in it.mols[0].atoms if a.label == "OH").xy[1]), 2) for it in rows[0]],
      "| coloured atoms:", [sum(1 for a in it.mols[0].atoms if a.color) for it in rows[0]])

# a CSV saved from Excel: byte-order mark, CRLF line ends, a "No." header, a blank ee cell
open("excel.csv", "w", encoding="utf-8-sig", newline="").write("No.,Ar,Yield (%),ee (%)\r\n2a,Ph,95,97\r\n2b,H,80,\r\n")
S = Scene(Style()); rows = S.scope("excel.csv", core="C[C@H](O)[*]")
print("Excel CSV:", [[c[1] for c in S.captions if c[0] is it.mols[0]] for it in rows[0]], S.check(quiet=True))
