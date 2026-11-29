# Scene registration, the build cache and row layout: edits made after a build are drawn; a Mol emptied by merge()
# is left out of the figure; rows, flow() rows, via= arrows and frames are measured with their captions as drawn, and
# with brackets round several items and the frames declared round them; late captions join their row's line and are
# named by check(); a list laid out again leaves no '+' behind; arrows grow for captioned reagents; flow() never ends
# a row with an arrow.
from bondline import *

def drawn(S):                                              # (box, texts) of the build as save() and check() see it
    b, prims, texts = S.bbox(); return b, ["".join(r[0] for r in t["runs"]) for t in texts], prims

# scene-build-1: a build is reused only while nothing the user can set has changed, atoms included
S = Scene(Style())
m, n = from_smiles("CC(=O)[O-]"), from_smiles("CCO"); S.row([m, S.arrow(), n])
b0, t0, p0 = drawn(S)
n.move(0, 3); b1, _, _ = drawn(S)                          # a structure moved by hand
n[2].label = "NH2"; _, t2, _ = drawn(S)                    # an atom relabelled
m[3].lp(); m[3].lp(); _, _, p3 = drawn(S)                  # lone pairs added
a, c = from_smiles("CCO"), from_smiles("CC=O"); S2 = Scene(Style())
S2.row([a, c]); w0 = S2.bbox()[0]; S2.row([a, c], gap=4); w1 = S2.bbox()[0]
print("scene-build-1: after a build, moved structure drawn higher:", b1[3] > b0[3] + 30, "| relabel drawn:", "N" in t2 and "O" not in t2[2:],
      "| lone-pair dots", sum(p[0] == "dot" for p in p0), "->", sum(p[0] == "dot" for p in p3),
      "| row again with gap=4, width (pt):", round(w0[2] - w0[0], 1), "->", round(w1[2] - w1[0], 1))
def written(S): return "".join(r[0] for t in sorted(S.bbox()[2], key=lambda t: t["runs"][0][1]) for r in t["runs"])
S = Scene(Style()); lone = Mol(); o = lone.atom("OH"); o.charge = -1; S.row([lone]); w0 = written(S); o.label = "HO"
S3 = Scene(Style()); bz = from_smiles("C1=CC=CC=C1"); S3.row([bz]); n0 = len(S3.bbox()[1]); bz.deloc(bz.atoms[:6])
S5 = Scene(Style()); hx = from_smiles("C1CCCCC1"); S5.row([hx]); n5 = len(S5.bbox()[1]); hx.deloc(hx.atoms)   # no bond changes: only _deloc
print("scene-build-1: a lone species relabelled after a build is drawn as written:", w0, "->", written(S),
      "| deloc() after a build, prims:", n0, "->", len(S3.bbox()[1]), "| on a ring of single bonds:", n5, "->", len(S5.bbox()[1]))

# lead-1: S.dot() on an atom of a Mol later merged into another leaves an empty Mol behind; the figure ignores it
S = Scene(Style())
m = Mol(); c0 = m.atom("C", (0, 0)); o = m.attach(c0, 90, "O"); o.charge = -1; m.attach(c0, 210, "R"); ca = m.attach(c0, -30, order=2)
en = Mol(); c1 = en.atom("C", (4, 0)); en.attach(c1, 90, "O", 2); en.attach(c1, -30, "R'"); c3 = en.attach(en.attach(c1, 210), 150, order=2)
S.dot(ca, "#E8261A", "Nu"); S.dot(c3, "#1F4FD1", "E")
m.merge(en); S.curly((c0, ca), c3); S.row([m]); print(S.save("merged_dot.png", dpi=200)); S.check()
print("lead-1: structures in the figure after merge():", len(S.mols), "| the emptied Mol left out:", en not in S.mols)

# a frame measured during the build keeps the curly arrows as drawn (check() reads them afterwards)
S = Scene(Style())
m = from_smiles("CC(=O)CC(=O)OC"); nu = from_smiles("[OH-]")
S.curly(m[2].lp(), (m[1], m[2])); S.curly((m[1], m[3]), (m[3], m[4])); S.curly((m[4], m[5]), m[5]); S.curly(nu[0].lp(), m[1])
S.frame(S.row([nu, m], gap=1.2)); prims = S._build()[0]
shafts = [np.asarray(p[1]) for p in prims if p[0] == "line" and len(p[1]) > 20]
print("frame round a mechanism: arrows after the build are the ones drawn:",
      all(np.allclose(sh, c._pts) for sh, c in zip(shafts, S.curlies)))

def caps(S):                                               # drawn captions and headings: {text: box}
    return {"".join(r[0] for r in t["runs"]): t["box"] for t in S._build()[1] if t.get("cap")}
def inkbox(S, items):                                      # ink of items: structures, arrows and their text, no captions
    bs = [S._mol_box(m, curlies=False) for i in items if isinstance(i, Group) for m in i.mols]
    bs += [S._item_geo(i)["box"] for i in items if not isinstance(i, Group)]
    return np.array(bs)[:, 1].min(), np.array(bs)[:, 3].max()

# scene-build-3: rows are spaced from their captions as drawn (a row's first captions on one line: a stack under a
# short structure drops with it, headings rise), with under=, flow() and via=
S = Scene(Style())
a, b = from_smiles("CC#CC", align=(0, 3, 0)), from_smiles("OC1CCC(CC1)C(C)(C)C", align=(1, 4, 90))
S.caption(a, "<b>1</b>"); S.caption(a, "85% yield"); S.caption(a, "dr > 20:1"); S.caption(b, "<b>2</b>")
r1 = S.row([a, S.arrow(above="H2, Lindlar"), b])
c, d = from_smiles("OC(=O)c1ccccc1", align=(1, 3, 90)), from_smiles("CCO")
S.caption(c, "alkyne", side="above"); S.caption(d, "alcohol", side="above"); S.caption(d, "substrate", side="above")
r2 = S.row([c, S.arrow(above="LiAlH4"), d], under=r1); print(S.save("stack_under.png", dpi=200)); S.check()
C = caps(S)
w_under = C["dr > 20:1"][1] - max(C["alkyne"][3], C["substrate"][3], inkbox(S, r2)[1])
S = Scene(Style())
a, b, c = from_smiles("CC#CC", align=(0, 3, 0)), from_smiles("OC1CCC(CC1)C(C)(C)C", align=(1, 4, 90)), from_smiles("OC(=O)c1ccccc1", align=(1, 3, 90))
S.caption(a, "<b>1</b>"); S.caption(a, "85% yield"); S.caption(b, "<b>2</b>")
rows = S.flow([a, S.arrow(above="H2, Lindlar"), b, S.arrow(above="LiAlH4"), c], width_cm=7); C = caps(S)
w_flow = C["85% yield"][1] - inkbox(S, rows[1])[1]
S = Scene(Style())
b, a = from_smiles("OC1CCC(CC1)C(C)(C)C", align=(1, 4, 90)), from_smiles("CC#CC", align=(0, 3, 0))
S.caption(b, "<b>1</b>"); S.caption(a, "<b>2</b>"); S.caption(a, "85% yield")
r1 = S.row([b, S.arrow(above="H2, Lindlar"), a]); v = S.arrow(vertical=True, above="PCC")
S.row([from_smiles("CCO"), S.arrow(kind="<-", above="NaBH4"), from_smiles("CC=O")], under=r1, via=v); C = caps(S)
w_via = C["85% yield"][1] - max(float(np.asarray(q, float).reshape(-1, 2)[:, 1].max()) for p in S._item_geo(v)["prims"] for q in [p[1]])
S = Scene(Style())                                         # a row-mate's own curly arrow sets the corner caption's line
a, b = from_smiles("[O-]C=C"), from_smiles("CC#CC", align=(0, 3, 0)); S.curly(a[0].lp(), (a[0], a[1]), side="right")
S.caption(a, "<b>1</b>"); S.caption(b, "<b>2</b>"); r1 = S.row([a, S.arrow(above="base"), b]); v = S.arrow(vertical=True, above="heat")
S.row([from_smiles("CCO"), S.arrow(kind="<-", above="NaBH4"), from_smiles("CC(C)=O")], under=r1, via=v)
print(S.save("via_curly.png", dpi=200)); S.check(); C = caps(S)
w_via2 = C["2"][1] - max(float(np.asarray(q, float).reshape(-1, 2)[:, 1].max()) for p in S._item_geo(v)["prims"] for q in [p[1]])
print("scene-build-3: white under a dropped caption stack (row_gap 18.7 pt): under=", round(float(w_under), 1),
      "| flow()", round(float(w_flow), 1), "| above a via= arrow (0.3 BU = 4.3 pt):", round(w_via, 1),
      "| the same, a row-mate's curly arrow setting the line:", round(w_via2, 1))

# scene-build-4: a caption under several structures counts in flow() row spacing and in a frame round them
S = Scene(Style())
a, b, c, d = from_smiles("CCCC"), from_smiles("CCCCC"), from_smiles("CCCCCC"), from_smiles("CCCCCCC")
S.caption([a, b], "joint caption under a and b, longer than both"); S.caption([a, b], "second joint line")
rows = S.flow([a, "+", b, S.arrow(above="heat"), c, S.arrow(above="hv"), d], width_cm=7); C = caps(S)
w_flow = C["second joint line"][1] - inkbox(S, rows[1])[1]
S = Scene(Style())
a, b, c, d = from_smiles("CC(=O)Cl"), from_smiles("[O-]C"), from_smiles("CC(=O)OC"), from_smiles("[Cl-]")
S.caption([a, b], "starting materials"); S.caption([c, d], "products")
r = S.row([a, "+", b, S.arrow(), c, "+", d]); S.frame(r, label="A"); print(S.save("frame_joint.png", dpi=200)); S.check()
fr = [np.asarray(p[1]) for p in S._build()[0] if p[0] == "line" and len(p[1]) == 6][0]; C = caps(S)
print("scene-build-4: flow() white under a joint caption (pt):", round(float(w_flow), 1), "| frame pad below the joint captions (pt):",
      round(float(min(C["starting materials"][1], C["products"][1]) - fr[:, 1].min()), 1), "| left of them:",
      round(float(C["starting materials"][0] - fr[:, 0].min()), 1))

# scene-build-11: a heading over several structures goes above their own headings
S = Scene(Style())
a, b, c = from_smiles("CC(=O)c1ccccc1"), from_smiles("CCO"), from_smiles("OC(C)(CC)c1ccccc1")
S.caption(a, "ketone", side="above"); S.caption(a, "electrophile", side="above"); S.caption(b, "alcohol", side="above")
S.caption([a, b], "starting materials", side="above"); S.caption(c, "product", side="above")
S.row([a, "+", b, S.arrow(above="EtMgBr", below="THF"), c]); print(S.save("joint_heading.png", dpi=200)); S.check(); C = caps(S)
print("scene-build-11: joint heading's white above its members' headings (pt):",
      round(float(C["starting materials"][1] - max(C["electrophile"][3], C["alcohol"][3])), 1))

# scene-build-12: a caption under several structures goes under whatever stands between them (and its captions)
S = Scene(Style())
est, acid, et = from_smiles("CCCCC(=O)OC", align=(0, 4, 0)), from_smiles("OC(=O)c1ccccc1"), from_smiles("CCO")
S.caption([est, et], "an ester from a carboxylic acid and an alcohol"); S.caption(acid, "<b>2</b>")
S.row([est, S.arrow(kind="=>"), acid, "+", et]); print(S.save("joint_span.png", dpi=200)); S.check(); C = caps(S)
j, n2 = C["an ester from a carboxylic acid and an alcohol"], C["2"]
S = Scene(Style())
a, b, c = from_smiles("CCCC"), from_smiles("OC1CCC(CC1)C(C)(C)C", align=(1, 4, 90)), from_smiles("CCCCC")
S.caption([a, c], "a heading over the ends", side="above"); S.row([a, S.arrow(), b, S.arrow(), c]); S.check()
h = caps(S)["a heading over the ends"]
print("scene-build-12: joint caption under the acid between its structures, white below the acid's caption (pt):",
      round(float(n2[1] - j[3]), 1), "| heading over the ends, white above the tall middle (pt):",
      round(float(h[1] - S._mol_box(b, curlies=False)[3]), 1))
wh = []                                                    # and under (over) an arrow's conditions between them, and the
for side in ("below", "above"):                            # curly arrow of a structure between them
    S = Scene(Style()); a, c = from_smiles("CCCC"), from_smiles("CCC=O")
    S.caption([a, c], "a caption over the two ends of the row", side=side); ar = S.arrow(**{side: ["1. LDA, THF, −78 °C", "2. MeI, then H3O+"]})
    S.row([a, ar, c]); cap = caps(S)["a caption over the two ends of the row"]; g = S._item_geo(ar)["box"]
    wh.append(round(float(g[1] - cap[3] if side == "below" else cap[1] - g[3]), 1))
S = Scene(Style()); x, y, z = from_smiles("CCCC"), from_smiles("[O-]C=C"), from_smiles("CCC")
S.curly(y[0].lp(), (y[0], y[1]), side="right"); S.caption([x, z], "a caption under the two ends of the row, long")
S.row([x, S.arrow(), y, S.arrow(), z]); print(S.save("joint_mid_curly.png", dpi=200)); S.check()
cap = caps(S)["a caption under the two ends of the row, long"]; P = np.vstack([S.curlies[0]._pts, S.curlies[0]._head])
print("scene-build-12: white between a joint caption and the conditions between its members (pt): below", wh[0], "| above", wh[1],
      "| under the curly arrow of the structure between them:", round(float(P[:, 1].min() - cap[3]), 1))

# scene-build-21: a caption declared after row() stands on the row's line; check() names it where the row would have spaced it
S = Scene(Style())
a, b, c = from_smiles("CCCCO"), from_smiles("CCCC=O"), from_smiles("CCCC(=O)O")
S.caption(c, "<b>3</b>"); S.row([a, S.arrow(above="PCC"), b, S.arrow(above="KMnO4"), c]); S.caption(a, "<b>1</b>")
C = caps(S); quiet = not S.check(quiet=True)
S.caption(b, "butanal, a much longer caption than the structure"); print(S.save("late_caption.png", dpi=200))
named = [i for i in S.check(quiet=True) if "declared after the row()" in i]
print("scene-build-21: a late '1' on the row's line (tops apart, pt):", round(float(C["1"][3] - C["3"][3]), 1), "| check() OK before the long one:", quiet,
      "| late captions named once crowded:", len(named))
S = Scene(Style())                                         # a late caption under a taller structure keeps its own line:
a, c = from_smiles("CC#CC", align=(0, 3, 0)), from_smiles("OC1CCC(CC1)C(C)(C)C", align=(1, 4, 90))   # the captions
S.caption(a, "<b>1</b>"); S.caption(a, "85% yield"); r1 = S.row([a, S.arrow(above="H2"), c])        # the row spaced
d, e = from_smiles("OC(=O)c1ccccc1", align=(1, 3, -90)), from_smiles("CCO")                        # stay put
r2 = S.row([d, S.arrow(above="LiAlH4"), e], under=r1, align="left"); S.caption(c, "<b>2</b>"); C = caps(S)
print("scene-build-21: a late caption on a taller structure, white between the row's own captions and the row below (pt):",
      round(float(C["85% yield"][1] - inkbox(S, r2)[1]), 1), "| check() OK:", not S.check(quiet=True))
S = Scene(Style())                                         # and a late heading over a taller one: the headings the row
p, q = from_smiles("OC(=O)c1ccccc1", align=(1, 3, -90)), from_smiles("CCO")                        # spaced stay put
S.caption(p, "<b>3</b>"); S.caption(p, "92% yield"); r1 = S.row([p, S.arrow(above="LiAlH4"), q])
a, c = from_smiles("CC#CC", align=(0, 3, 0)), from_smiles("OC1CCC(CC1)C(C)(C)C", align=(1, 4, 90))
S.caption(a, "Alkyne", side="above"); S.caption(a, "starting material", side="above")
S.row([a, S.arrow(above="H2"), c], under=r1, align="left"); S.caption(c, "Alcohol", side="above"); C = caps(S)
print("scene-build-21: a late heading over a taller structure, white between the row's own headings and the row above (pt):",
      round(float(C["92% yield"][1] - C["starting material"][3]), 1), "| check() OK:", not S.check(quiet=True))

# scene-build-22: a list laid out again (to change gap=) leaves no '+' behind from the first layout
S = Scene(Style())
a, b = from_smiles("CCO"), from_smiles("CC=O"); its = [a, "+", b]; S.row(its); S.row(its, gap=4); S.row([a, "+", b], gap=3)
n_plus = sum(isinstance(i, Text) for i in S.items)
S = Scene(Style())                                         # a frame round the first layout lets go of the '+'s it dropped
L = [from_smiles("CCO"), "+", from_smiles("CC=O"), S.arrow(above="H+"), from_smiles("CC(O)OCC"), "+", from_smiles("O")]
r = S.row(L, gap=3.0); S.frame(r, label="A"); r = S.row(L, gap=0.8); print(S.save("frame_relaid.png", dpi=200)); S.check()
fr = [np.asarray(p[1]) for p in S._build()[0] if p[0] == "line" and len(p[1]) == 6][0]
print("scene-build-22: '+' signs in the scene after laying [a, '+', b] out three times:", n_plus,
      "| a frame round a row laid out again narrower, white right of the row (pad 5.8 pt):", round(float(fr[:, 0].max() - max(S._ibox(i)[2] for i in r)), 1))
S = Scene(Style()); L = [from_smiles("CCO"), "+", from_smiles("CC=O")]   # a frame round nothing but a dropped '+' goes
r = S.row(L, gap=3.0); S.frame([r[1]]); S.row(L, gap=0.8); S.bbox()
print("scene-build-22: a frame round only a '+' of a row laid out again: frames left", sum(ex[0] == "frame" for ex in S.extras))
S = Scene(Style()); L = [from_smiles("CCO"), "+", from_smiles("CC=O")]   # a size= answer box declared before a later row() stays
S.row(L, gap=3.0); S.frame(size=(2, 1), at=(0, -5)); S.row(L, gap=0.8); S.bbox()
print("scene-build-22: a size= answer box declared before the row is laid out again: frames left", sum(ex[0] == "frame" for ex in S.extras))

# scene-build-18: an arrow carrying a captioned reagent is longer than the reagent with its caption
S = Scene(Style())
rg = from_smiles("O=C1CCC(=O)N1Br"); S.caption(rg, "N-bromosuccinimide (1.1 equiv.)"); ar = S.arrow(above=rg, below="CCl4, hν")
S.row([from_smiles("Cc1ccccc1"), ar, from_smiles("BrCc1ccccc1")]); print(S.save("reagent_caption.png", dpi=200)); S.check()
P = np.vstack([np.asarray(p[1], float).reshape(-1, 2) for p in S._item_geo(ar)["prims"] if p[0] in ("line", "poly")]); f = S._reagent_ext(rg)[1]
print("scene-build-18: arrow beyond its reagent's caption, left and right (pt):", round(float(f[0] - P[:, 0].min()), 1), round(float(P[:, 0].max() - f[2]), 1))

# scene-build-7: flow() never ends a row with an arrow: one wider than the width keeps its product beside it
S = Scene(Style())
a, c, d = from_smiles("O=C1CCCCC1"), from_smiles("O=C1CCCCC1CC=C"), from_smiles("OC1CCCCC1CC=C")
rows = S.flow([a, S.arrow(above=["1. LDA, THF, −78 °C", "2. allyl bromide, HMPA, −78 °C → rt"]), c, S.arrow(above="NaBH4", below="MeOH"), d],
              width_cm=6); S.check()
print("scene-build-7: flow() rows at 6 cm (s structure, a arrow):", " | ".join("".join("a" if isinstance(i, RArrow) else "s" for i in r) for r in rows))

# scene-build-5: brackets round several items of a row keep their neighbours as far as brackets round one structure
S = Scene(Style())
ts1, ts2 = from_smiles("CC(=O)OC"), from_smiles("[Cl-]"); S.brackets([ts1, ts2], charge="‡"); ar1, ar2 = S.arrow(), S.arrow()
S.frame(S.row([from_smiles("CC(=O)Cl"), "+", from_smiles("[O-]C"), ar1, ts1, "+", ts2, ar2, from_smiles("CC(=O)OC")]))
print(S.save("brackets_multi.png", dpi=200)); S.check()
bg = S._bracket_geo([e for e in S.extras if e[0] == "brackets"][0])["box"]
fr = [np.asarray(p[1]) for p in S._build()[0] if p[0] == "line" and len(p[1]) == 6][0]
print("scene-build-5: white arrow -> bracket, bracket's dagger -> arrow (pt):", round(float(bg[0] - S._item_geo(ar1)["box"][2]), 1),
      round(float(S._item_geo(ar2)["box"][0] - bg[2]), 1), "| frame below the brackets (pt):", round(float(bg[1] - fr[:, 1].min()), 1))
fl = []                                                    # flow() counts them when it splits the rows
for w in (10.0, 10.5):
    S = Scene(Style()); ts1, ts2 = from_smiles("CC(=O)OC"), from_smiles("[Cl-]"); S.brackets([ts1, ts2], charge="‡")
    rows = S.flow([from_smiles("CC(=O)Cl"), "+", from_smiles("[O-]C"), S.arrow(), ts1, "+", ts2, S.arrow(), from_smiles("CC(=O)OC")], width_cm=w)
    b = S.bbox()[0]; fl.append(f"{w} cm: rows {[len(r) for r in rows]}, within: {(b[2] - b[0]) / 72 * 2.54 <= w}")
print("scene-build-5: flow() with brackets round several items,", " | ".join(fl))

# scene-build-6: a row laid out under a framed one keeps clear of the frames declared by then; check() names frames that meet
def frames_gap(S):
    fr = sorted((np.asarray(p[1]) for p in S._build()[0] if p[0] == "line" and len(p[1]) == 6), key=lambda f: -f[:, 1].max())
    return round(float(fr[0][:, 1].min() - fr[1][:, 1].max()), 1)
S = Scene(Style())
r1 = S.row([from_smiles("CCO"), S.arrow(above="PCC"), from_smiles("CC=O")]); S.frame(r1, label="A")
it2 = [from_smiles("CC(=O)O"), S.arrow(above="MeOH, H+"), from_smiles("CC(=O)OC")]; S.frame(it2, label="B"); S.row(it2, under=r1)
print(S.save("frames_stacked.png", dpi=200)); S.check(); before = frames_gap(S)
S = Scene(Style())
r1 = S.row([from_smiles("CCO"), S.arrow(above="PCC"), from_smiles("CC=O")]); S.frame(r1, label="A")
S.frame(S.row([from_smiles("CC(=O)O"), S.arrow(above="MeOH, H+"), from_smiles("CC(=O)OC")], under=r1), label="B")
named = [i for i in S.check(quiet=True) if "frame A and frame B" in i and "row(items, under=" in i]
S2 = Scene(Style()); r = S2.row([from_smiles("CCO"), S2.arrow(), from_smiles("CC=O"), from_smiles("CC(=O)O"), S2.arrow(), from_smiles("CC(=O)OC")])
S2.frame(r[:3], label="A"); S2.frame(r[3:], label="B"); side = [i for i in S2.check(quiet=True) if "wider gap=" in i]
S3 = Scene(Style()); L = [from_smiles("CCO"), S3.arrow(above="PCC"), from_smiles("CC=O"), S3.arrow(above="NaClO2"), from_smiles("CC(=O)O")]
for k, r in enumerate(S3.flow(L, width_cm=7)): S3.frame(r, label="AB"[k])
fl = [i for i in S3.check(quiet=True) if "call flow() again" in i]; S3.flow(L, width_cm=7)
print("scene-build-6: white between stacked frames declared before their rows (pt):", before, "| frame B declared after its row:",
      frames_gap(S), "pt, named by check():", len(named), "| frames side by side in one row named:", len(side),
      "| flow() rows framed: named", len(fl), "then, flow() again:", frames_gap(S3), "pt")
