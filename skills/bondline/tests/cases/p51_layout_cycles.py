# Catalytic cycles, branches and reaction-arrow options: cycle arcs keep clear of everything a station draws (its
# captions, brackets, charges, pointers) and a structure label's caption keeps clear of its branch (scene-build-2);
# arrow branches join clear of the arrow's own text and of a no-reaction arrow's cross (scene-build-8), spread labels
# of one kind CAP_SEP apart (scene-build-9) and join a drawn line of an equilibrium arrow, even when they cannot fit (scene-build-15); a
# cycle's step name goes where no line runs through it (scene-build-10) and a feed's note clear of the station
# (scene-build-14); step= draws its circled number on a vertical arrow too (scene-build-13), the circle as wide as the
# number (scene-build-16); dashed=True dashes every kind of arrow (scene-build-17); row(via=) without under= is an
# error, as is a via= that is not a vertical arrow (scene-build-19), and so is other plausible misuse, at the call and in plain words (scene-build-20).
import numpy as np
from matplotlib.path import Path as MPath
from bondline import *
from bondline import box_dist, box_gap, seg_box_gap

def clear(P, b):                                           # least distance (pt) from the points of prims P to box b
    return round(min(box_dist(q, b) for pr in P for q in np.asarray(pr[1], float).reshape(-1, 2)), 1)
def caps(S):                                               # drawn captions: {text: box}
    return {"".join(r[0] for r in t["runs"]): t["box"] for t in S._build()[1] if t.get("cap")}

# scene-build-2: arcs stop short of a station's captions, brackets, pointer notes and charges, and a branch whose label
# is a structure leaves room for that structure's caption
S = Scene(Style())
a, b, c = from_smiles("CC(=O)O"), from_smiles("CC(=O)OC"), from_smiles("CC(O)(O)OC")
S.caption(a, "<b>1</b>"); S.caption(b, "ester <b>2</b>"); S.caption(c, "tetrahedral intermediate")
cy = S.cycle([(a, 90), (b, -30), (c, 210)], radius=4); print(S.save("cycle_captions.png", dpi=200)); S.check()
arcs = S._cycle_prims(cy, [])[:6]; C = caps(S)
print("scene-build-2: arcs clear (pt) of 'ester 2':", clear(arcs, C["ester 2"]), "| of 'tetrahedral intermediate':",
      clear(arcs, C["tetrahedral intermediate"]))
S = Scene(Style())
a, b, c = from_smiles("CC(=O)O"), from_smiles("CC(=O)OC"), from_smiles("CC(O)(O)OC"); S.brackets([c], charge="‡")
S.pointer(b[1], "carbonyl carbon", side="below")
cy = S.cycle([(a, 90), (b, -30), (c, 210)], radius=4); print(S.save("cycle_brackets.png", dpi=200)); S.check()
arcs = S._cycle_prims(cy, [])[:6]
print("scene-build-2: arcs clear (pt) of the brackets:", clear(arcs, S._bracket_geo(S.extras[0])["box"]),
      "| of the pointer's note:", clear(arcs, S._ptr_geo(S.pointers[0])["texts"][0]["box"]))
S = Scene(Style())
h3o = from_smiles("[OH3+]"); pa = from_smiles("CCC(O)=[O+][H]", explicit_h=True, align=(2, 4, 90), flip=True)
ox = from_smiles("CCC(O)(O)[O+](C)[H]", explicit_h=True)
cy = S.cycle([(h3o, 90), (pa, -30), (ox, 210)], radius=4); print(S.save("cycle_charges.png", dpi=200)); S.check()
arcs = S._cycle_prims(cy, [])[:6]
print("scene-build-2: arcs clear (pt) of the charges:", min(clear(arcs, S._mark_box(x, "_chg")) for m in (h3o, pa, ox) for x in m.atoms if x.charge))
S = Scene(Style()); ms = [from_smiles(s) for s in ("[OH-]", "O", "[OH3+]")]          # ... its lone pairs and its own
for m, n in zip(ms, (3, 2, 1)):                                                       # curly arrows
    for x in m.atoms:
        if "O" in x.label: x.add_lps(n)
cy = S.cycle([(m, a) for m, a in zip(ms, (90, -30, 210))], radius=2.5); S.save("cycle_lone_pairs.png", dpi=200); S.check()
arcs = S._cycle_prims(cy, [])[:6]; lp = [d for m in ms for x in m.atoms for _, _, d1, d2 in x._lp for d in (d1, d2)]
g_lp = round(min(box_dist(q, (*d, *d)) for pr in arcs for q in np.asarray(pr[1], float).reshape(-1, 2) for d in lp) - S.st.lp_r, 1)
S = Scene(Style()); e = from_smiles("CC(=O)OC"); o = next(x for x in e.atoms if x.label == "O"); S.curly((e.atoms[1], o), o)
cy = S.cycle([(e, 90), (from_smiles("CC(=O)O"), -30), (from_smiles("CC(O)(O)OC"), 210)], radius=3); S.save("cycle_curly.png", dpi=200)
k = S.curlies[0]; K = np.vstack([k._pts, k._head])
print("scene-build-2: arcs clear (pt) of the lone pairs:", g_lp, "| of the station's own curly arrow:", clear(S._cycle_prims(cy, [])[:6], (*K.min(0), *K.max(0))))
S = Scene(Style())
cy = S.cycle([("L_{n}Pd^{0}", 90), ("<b>A</b>", -30), ("<b>B</b>", 210)], radius=3)
sub = from_smiles("Brc1ccc(C)cc1"); S.caption(sub, "aryl bromide <b>4</b>"); S.branch(cy, 0, sub, kind="in")
print(S.save("cycle_mol_label.png", dpi=200)); S.check()
print("scene-build-2: the branch clear (pt) of its structure's caption:", clear(S._cycle_prims(cy, [])[6:7], caps(S)["aryl bromide 4"]))

def curves(g):                                             # the branch curves of an arrow's geometry (polylines)
    return [np.asarray(p[1], float) for p in g["prims"] if p[0] == "line" and len(p[1]) > 10]

# scene-build-8: a branch on a side that carries text joins beyond it (a reagent before it, a by-product after it),
# however long the text, the arrow growing to make room
out = []
for above, below, kind, at in (("NH3", "Δ", "out", None), ("NH3", "Δ", "out", 0.9), ("NH3", "Δ", "in", None),
                               ("NH3, MeOH", "sealed tube, 100 °C", "out", None), ("NH3\nMeOH, 25 °C", "Δ", "out", None)):
    S = Scene(Style()); ar = S.arrow(above=above, below=below); S.branch(ar, "EtOH", kind=kind, at=at)
    S.row([from_smiles("CC(=O)OC"), ar, from_smiles("CC(=O)N")]); S.check(quiet=True)
    g = S._item_geo(ar); tb = g["texts"][0]["box"]                # (the text above it)
    out.append(round(min(box_dist(q, tb) for c in curves(g) for q in c), 1))
print(S.save("branch_text.png", dpi=200)); S.check()
print("scene-build-8: branch clear (pt) of the text on its side: out", out[0], "| out at=0.9", out[1], "| in", out[2],
      "| long text", out[3], "| two lines (label level with them)", out[4])
S = Scene(Style()); ars = [S.arrow(kind="-/->") for _ in range(2)]               # ... and of a no-reaction arrow's cross
S.branch(ars[0], "EtOH", kind="out"); S.branch(ars[1], "MeOH", kind="in")
S.row([from_smiles("CC(=O)OC"), ars[0], from_smiles("CC(=O)N"), ars[1], from_smiles("CC(=O)O")]); print(S.save("branch_cross.png", dpi=200)); S.check()
out = []
for ar in ars:
    g = S._item_geo(ar); X = np.vstack([p[1] for p in g["prims"] if p[0] == "line" and len(p[1]) == 2 and abs(p[1][0][1] - p[1][1][1]) > 1])
    out.append(round(min(box_dist(q, (*X.min(0), *X.max(0))) for c in curves(g) for q in c if abs(q[1] - ar.y) > S.st.lw), 1))
print("scene-build-8: branch clear (pt) of a no-reaction arrow's cross (off the shaft): out", out[0], "| in", out[1])

# ... on ->> a reagent joins the first arrow and a by-product leaves the second, and beside an unequal equilibrium's
# short half a branch may join the long one past it: the arrow grows about as much as '->' would (it grew to ~480 pt),
# and every junction is on a drawn line (it could start in the air past the upper arrow's head)
def ink(g):                                                # the arrow's own lines and heads (not its branches)
    out, prev = [], None
    for p in g["prims"]:
        if p[0] == "line" and len(p[1]) > 10: prev = "c"; continue
        if p[0] == "poly" and prev == "c": prev = None; continue
        prev = None
        if p[0] in ("line", "poly"): out.append(np.asarray(p[1], float).reshape(-1, 2))
    return out
def off_ink(q, P):                                         # distance (pt) from q to the nearest drawn line
    return min(float(np.hypot(*(a + np.clip(np.dot(q - a, b - a) / max(np.dot(b - a, b - a), 1e-12), 0, 1) * (b - a) - q)))
               for X in P for a, b in zip(X, X[1:]))
S = Scene(Style()); ars, res = [], []
for k, mix in (("->", "io"), ("->>", "io"), ("->>", "o"), ("<<=>", "io"), ("<<=>", "oo")):
    ar = S.arrow(kind=k, above="H2SO4", below="Δ"); ars.append(ar)
    for lab, kd in zip(("EtOH", "H2O") if mix != "oo" else ("H2O", "CO2"), ("in", "out") if mix == "io" else ("out", "out")) if len(mix) == 2 else [("H2O", "out")]:
        S.branch(ar, lab, kind=kd)
for j, ar in enumerate(ars): S.row([from_smiles("CC(=O)O"), ar, from_smiles("CC(=O)OCC")], y=-4.5 * j)
print(S.save("branch_two_line.png", dpi=200)); S.check()
for ar in ars:
    g = S._item_geo(ar); P = ink(g); X = np.vstack(P)
    off = max(off_ink(min((c[0], c[-1]), key=lambda q: abs(q[1] - ar.y)), P) - S.st.lw / 2 for c in curves(g))
    res.append(f"{ar.kind} {round(float(X[:, 0].max() - X[:, 0].min()))} pt, {max(0.0, round(off, 1))} off")
print("scene-build-8/15: H2SO4/Δ arrows with branches, length and junctions off the ink (pt):", " | ".join(res))
for kd, what in (("out", "by-products"), ("in", "reagents")):        # ... even when they cannot fit (each stays on its line,
    S = Scene(Style()); ar = S.arrow(above="H2SO4", below="Δ")         # the clamp's upper bound for by-products, its lower one
    for i in range(6): S.branch(ar, "diisopropylammonium chloride %d" % i, kind=kd)   # for reagents, and check() reports it)
    S.row([from_smiles("CC(=O)OC"), ar, from_smiles("CC(=O)N")]); g = S._item_geo(ar); P = ink(g)
    inside = lambda q: any(len(X) > 2 and MPath(X).contains_point(q) for X in P)   # (a junction within a filled head is on it)
    off = max(0.0 if inside(q) else off_ink(q, P) - S.st.lw / 2 for q in (min((c[0], c[-1]), key=lambda q: abs(q[1] - ar.y)) for c in curves(g)))
    print(f"scene-build-15: six long {what} that cannot fit on '->': junctions off the ink (pt):", max(0.0, round(off, 1)),
          "| check() reports problems:", bool(S.check(quiet=True)))

# scene-build-9: branches of one kind on one side stand side by side, their labels CAP_SEP apart, the arrow growing
S = Scene(Style())
ar1 = S.arrow(above="[Cu]"); S.branch(ar1, "H2O", kind="out"); S.branch(ar1, "CO2", kind="out")
ar2 = S.arrow(); S.branch(ar2, "O2", kind="in"); S.branch(ar2, "H2", kind="in")
ar3 = S.arrow(above="[O]"); [S.branch(ar3, t, kind="out") for t in ("H2O", "CO2", "N2")]
S.row([from_smiles("CCO"), ar1, from_smiles("CC=O"), ar2, from_smiles("CC(=O)O"), ar3, from_smiles("CCC(=O)O")])
print(S.save("branch_same_kind.png", dpi=200)); S.check()
gaps = [round(min(box_gap(a["box"], b["box"]) for a, b in zip(g["texts"][-n:], g["texts"][-n + 1:])), 1)
        for g, n in ((S._item_geo(ar1), 2), (S._item_geo(ar2), 2), (S._item_geo(ar3), 3))]
print("scene-build-9: white (pt) between neighbouring labels of one kind: two out", gaps[0], "| two in", gaps[1], "| three out", gaps[2])

# scene-build-15: on an equilibrium arrow a branch joins the half on its side (not the white between the halves), a
# reagent coming in clear of the reverse half's barb
def outline_gap(P, H):                                     # least distance (pt) from points P to polygon H (0 inside)
    E = np.vstack([H, H[:1]]); d = []
    for q in P:
        if MPath(H).contains_point(q): return 0.0
        t = np.clip(((q - E[:-1]) * (E[1:] - E[:-1])).sum(1) / np.maximum(((E[1:] - E[:-1]) ** 2).sum(1), 1e-12), 0, 1)
        d.append(np.hypot(*(E[:-1] + t[:, None] * (E[1:] - E[:-1]) - q).T).min())
    return round(float(min(d)), 1)
S = Scene(Style())
ar = S.arrow(kind="<=>", above="H+"); S.branch(ar, "MeOH", kind="in", side="below"); S.branch(ar, "H2O", kind="out", side="below")
S.branch(ar, "HCl", kind="out", side="above")
S.row([from_smiles("CC=O"), ar, from_smiles("CC(=O)O")]); print(S.save("branch_equilibrium.png", dpi=200)); S.check()
g = S._item_geo(ar); cs_ = curves(g); rev = np.asarray(g["prims"][1][1], float)   # (the reverse half, below)
ends = [min((c[0], c[-1]), key=lambda q: abs(q[1] - ar.y)) for c in cs_]   # (the end at the arrow)
mi = next(c for c in cs_ if c[0][1] < ar.y - 5)                  # the reagent below: from its label up to the arrow
far = [q for q in mi if np.hypot(*(q - mi[-1])) > 0.6 * S.st.bond]
print("scene-build-15: junctions' offsets from the centre line (pt):", sorted(round(float(e[1] - ar.y), 1) for e in ends),
      "| the reagent below clear (pt) of the reverse half:", outline_gap(far, rev))

# scene-build-10: a step name goes where no line runs through it: crowded beside a station rather than crossed by a
# branch, and farther from its arc only where every place beside it is crossed
def text_box(S, s):                                        # the box of the drawn text s
    return next(t["box"] for t in S._build()[1] if "".join(r[0] for r in t["runs"]) == s)
def through(S, s):                                         # lines and heads that enter the text s
    b = text_box(S, s); P = [np.asarray(p[1], float).reshape(-1, 2) for p in S._build()[0] if p[0] in ("line", "poly")]
    P = [q for q in P if (q.min(0) <= b[2:]).all() and (q.max(0) >= b[:2]).all()]          # (those near it)
    return sum(1 for q in P if min(seg_box_gap(q[k], q[k + 1], b) for k in range(len(q) - 1)) == 0)
def pd(s):
    m = Mol(); m.atom(s, (0, 0)); return m
S = Scene(Style())
cy = S.cycle([(pd("L_{n}Pd^{0}"), 90), (from_smiles("Br[Pd](P)(P)c1ccccc1"), -30), (from_smiles("C[Pd](P)(P)c1ccccc1"), 210)], radius=4)
S.branch(cy, 1, from_smiles("CB(O)O"), kind="in"); S.branch(cy, 1, "BrB(OH)2", kind="out")
S.branch(cy, 1, "<i>transmetalation</i>", kind="step"); print(S.save("cycle_step_name.png", dpi=200)); S.check()
n1 = through(S, "transmetalation")
S = Scene(Style())
cy = S.cycle([("L_{n}Pd^{0}", 90), ("L_{n}Pd^{II}(Ar)X", -30), ("L_{n}Pd^{II}(Ar)R", 210)], radius=3)
S.branch(cy, 0, "ArX", kind="in"); S.branch(cy, 1, "R–M", kind="in"); S.branch(cy, 1, "MX", kind="out"); S.branch(cy, 2, "Ar–R", kind="out")
for k, t in enumerate(("oxidative addition", "transmetalation", "reductive elimination")): S.branch(cy, k, t, kind="step")
print(S.save("cycle_step_names.png", dpi=200)); S.check()
print("scene-build-10: lines through the step name: beside a crowded arc", n1, "| every place beside its arc crossed",
      through(S, "transmetalation"))

# scene-build-14: a feed's note finds a clear side, the feed (left at its default length) growing until it does
S = Scene(Style())
cy = S.cycle([("L_{n}Pd^{0}", 90), ("L_{n}Pd^{II}(Ar)X", -30), ("L_{n}Pd^{II}(Ar)R", 210)], radius=3)
S.branch(cy, 0, "ArX", kind="in"); S.branch(cy, 1, "R–M", kind="in"); S.branch(cy, 1, "MX", kind="out")
S.branch(cy, 1, "Pd(OAc)2 + 2 PPh3", kind="feed", note="in situ reduction"); S.branch(cy, 2, "Ar–R", kind="out")
print(S.save("cycle_feed_note.png", dpi=200)); S.check()
g1 = round(box_gap(text_box(S, "in situ reduction"), S._ibox(cy["its"][1][0])), 1)   # (the station's label)
S = Scene(Style())
cy = S.cycle([("[Rh]", 90), ("[Rh]–H", 0), ("[Rh](H)(alkene)", 270), ("[Rh]–alkyl", 180)], radius=3)
S.branch(cy, 0, "H2", kind="in"); S.branch(cy, 2, "alkane", kind="out")
S.branch(cy, 1, "[Rh(cod)Cl]2", kind="feed", note="reduction with H2 in methanol")
print(S.save("cycle_feed_long_note.png", dpi=200)); S.check()
nb = text_box(S, "reduction with H2 in methanol")
print("scene-build-14: white (pt) between a feed's note and the station label:", g1, "| a long note over a level feed and the",
      "labels at its ends:", round(box_gap(nb, S._ibox(cy["its"][1][0])), 1), round(box_gap(nb, text_box(S, "[Rh(cod)Cl]2")), 1))

# scene-build-13: step= on a vertical arrow draws its circled number beside the shaft, the text beyond it;
# scene-build-16: the circle is as wide as its number needs ("10", "2a"), one digit keeping the usual size
def step_ring(g):                                          # (circle centre, radius, box of the number in it)
    c = next(p for p in g["prims"] if p[0] == "circle")
    t = min(g["texts"], key=lambda t: np.hypot((t["box"][0] + t["box"][2]) / 2 - c[1][0], (t["box"][1] + t["box"][3]) / 2 - c[1][1]))
    return c[1], c[2], t["box"]
S = Scene(Style())
r1 = S.row([from_smiles("CCO"), S.arrow(above="PCC", step=1), from_smiles("CC=O")])
v = S.arrow(vertical=True, above="KMnO4", step=2); S.row([from_smiles("CC(=O)O")], under=r1, via=v)
print(S.save("step_vertical.png", dpi=200)); S.check()
g = S._item_geo(v); n = sum(1 for p in g["prims"] if p[0] == "circle")
c, r, tb = step_ring(g) if n else ((v.x, v.y), 0.0, None); kb = next(t["box"] for t in g["texts"] if t["box"] is not tb)
print("scene-build-13: circles on the vertical arrow:", n, "| the ring clear (pt) of the",
      "shaft", round(c[0] - r - v.x, 1), "and of 'KMnO4'", round(kb[0] - c[0] - r, 1))
S = Scene(Style()); ars = [S.arrow(step=s) for s in (1, 10, "2a")]
S.row([from_smiles("CCO"), ars[0], from_smiles("CC=O"), ars[1], from_smiles("CC(=O)O"), ars[2], from_smiles("CC(=O)OC")])
print(S.save("step_numbers.png", dpi=200)); S.check()
room = [(lambda c, r, b: round(r - (b[2] - b[0]) / 2, 1))(*step_ring(S._item_geo(a))) for a in ars]
S = Scene(Style()); ar = S.arrow(step="10", length=1); S.row([from_smiles("CCO"), ar, from_smiles("CC=O")]); S.save("step_short.png", dpi=200)
c, r, _ = step_ring(S._item_geo(ar)); X = np.vstack([p[1] for p in S._item_geo(ar)["prims"] if p[0] == "line"])
print("scene-build-16: room (pt) across between the number and its ring: '1'", room[0], "| '10'", room[1], "| '2a'", room[2],
      "| a short arrow's shaft longer than its ring by", round(float(X[:, 0].max() - X[:, 0].min() - 2 * r), 1))

# scene-build-17: dashed=True dashes the shafts of every kind of arrow, horizontal and vertical
S = Scene(Style()); arrs = []
for k, kd in enumerate(RArrow.KINDS):
    arrs.append(S.arrow(kind=kd, dashed=True)); S.place(arrs[-1], (0, -1.0 * k))
    arrs.append(S.arrow(kind=kd, dashed=True, vertical=True)); S.place(arrs[-1], (4 + 1.2 * k, 0))
print(S.save("dashed_kinds.png", dpi=200)); S.check()
dsh = lambda a: any(p[0] == "line" and p[4] for p in S._item_geo(a)["prims"])
print("scene-build-17: kinds with dashed shafts, horizontal:", sum(dsh(a) for a in arrs[0::2]), "of", len(RArrow.KINDS),
      "| vertical:", sum(dsh(a) for a in arrs[1::2]), "of", len(RArrow.KINDS))

# scene-build-19: via= without under= is an error at the call (the vertical arrow was left at the origin)
def err(f):                                                # the error f() raises, as "Type: message"
    try: f(); return "no error"
    except Exception as e: return f"{type(e).__name__}: {e}"
S = Scene(Style()); v = S.arrow(vertical=True, above="PCC")
print("scene-build-19: row(via=) without under= ->", err(lambda: S.row([from_smiles("CCO"), S.arrow(), from_smiles("CC=O")], via=v)))
r1 = S.row([from_smiles("CCO"), S.arrow(), from_smiles("CC=O")])
print("scene-build-19: row(via='KMnO4') ->", err(lambda: S.row([from_smiles("CCN")], under=r1, via="KMnO4")),
      "| via= a horizontal arrow ->", err(lambda: S.row([from_smiles("CCN")], under=r1, via=S.arrow(above="KMnO4"))))

# scene-build-20: plausible misuse fails at the call with a clear message (or just works: a row item given to
# caption() or brackets(), flow([])), not with an internal error at save
S = Scene(Style()); r1 = S.row([from_smiles("CCO")])
print("scene-build-20: row(align='centre') ->", err(lambda: S.row([from_smiles("CCN")], under=r1, align="centre")))
print("scene-build-20: row(under=[]) ->", err(lambda: S.row([from_smiles("CCN")], under=[])))
print("scene-build-20: flow([]) ->", err(lambda: S.flow([])))
print("scene-build-20: frame(['text']) ->", err(lambda: S.frame(["text only"])))
cy = S.cycle([("A", 90), ("B", 270)], center=(0, -6), radius=2)
print("scene-build-20: branch(cycle, 5) ->", err(lambda: S.branch(cy, 5, "X", kind="in")))
print("scene-build-20: save() of an empty scene ->", err(lambda: Scene(Style()).save("empty.png")))
S = Scene(Style()); r = S.row([from_smiles("CCO"), S.arrow(), from_smiles("CC=O")])
S.caption(r[0], "<b>1</b>"); S.brackets(r[2], charge="‡")
e = err(lambda: S.save("row_items_marked.png", dpi=200))
ok = e == "no error" and any("".join(x[0] for x in u["runs"]) == "1" for u in S._build()[1]) and \
    (lambda bx, mb: bx[0] < mb[0] and mb[2] < bx[2])(S._bracket_geo(S.extras[-1])["box"], S._mol_box(r[2].mols[0], curlies=False))
print("scene-build-20: caption() and brackets() given row items ->", e, "| the caption and the brackets drawn:", ok)
S = Scene(Style()); r = S.row([from_smiles("CCO"), S.arrow(), from_smiles("CC=O")])
print("scene-build-20: caption(<the whole row>) ->", err(lambda: S.caption(r, "x")), "| brackets([]) ->", err(lambda: S.brackets([])))
print("scene-build-20: caption([]) ->", err(lambda: S.caption([], "x")), "| brackets(<the whole row>) ->", err(lambda: S.brackets(r)))
