# 1.2.0 clean-up (open items). row(align="arrow"): rows set one under another (the steps of a radical chain) start
# their reaction arrows at one x, rows only moving right. profile(path2=[..., "skip", ...]): the second pathway leaves
# out a point and runs on to its next one, so SN1 and SN2 share axes; a TS of one path over a well of the other is
# labelled on its own side; a delta arrow with no clean place is drawn where its guides and text run through the fewest
# labels.
import numpy as np
from bondline import *

# --- arrows of stacked rows in one column: reactants of different widths, the widest row last
S = Scene(Style())
rows = []
for k, (a_, b_) in enumerate((("C=C", "CC"), ("CCCC=C", "CCCCC"), ("CCCCCCCC=C", "CCCCCCCCC"))):
    r = S.row([from_smiles(a_), S.arrow(above="H_{2}"), from_smiles(b_)], y=-2.5 * k, align="arrow"); rows.append(r)
S.text("step", at=(-1.0, 0), ha="right")
S.save("arrow_column.png"); S.check()
ax = [r[1].x / S.st.bond for r in rows]
print("arrow tails (BU):", [round(float(v), 2) for v in ax], "first structure's left (BU):",
      [round(float(S._ibox(r[0])[0] / S.st.bond), 2) for r in rows])
try: S.row([from_smiles("C")], under=rows[-1], align="arrow", via=S.arrow(vertical=True))
except ValueError as e: print("ValueError:", e)

# --- SN1 against SN2 on one set of axes: path2 skips the intermediate's neighbours
for style in ("curve", "levels"):
    S = Scene(Style())
    pf = S.profile([("R–X", 0), ("TS1", 85), ("R^{+} + X^{−}", 55), ("TS2", 62), ("R–Nu", -30)], style=style,
                   path2=[None, "skip", ("S_N2 TS", 95), "skip", None], deltas=[(0, 1)], deltas2=[(0, 2)] if style == "curve" else ())
    S.save(f"sn1_sn2_{style}.png"); S.check()
    print(style, "path2 kinds:", [p[2] if p else None for p in pf["pts2"]], "path2 pieces:",
          [(k, kd) for P, k, kd in pf["lines"] if kd.endswith("2")])
for bad, kw in (([None, "skip", "skip", "skip", None], {}), (["skip", None, ("T", 3), None, None], {}),
                ([None, "skip", ("T", 95), "skip", None], {"deltas2": [(0, 1)]})):
    try: Scene(Style()).profile([("A", 0), ("TS1", 70), ("I", 30), ("TS2", 60), ("B", -20)], path2=bad, **kw)
    except ValueError as e: print("ValueError:", e)
# a TS given as one but lying below its neighbour across a skip is still named
S = Scene(Style())
S.profile([("A", 0), ("TS1", 70), ("I", 30), ("TS2", 60), ("B", -20)], path2=[None, "skip", ("T", -5, "ts"), "skip", None])
S.save("skip_ts_low.png"); S.check()
