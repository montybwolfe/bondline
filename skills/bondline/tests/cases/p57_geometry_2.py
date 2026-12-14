# Mol geometry and editing, second pass (the 1.1.x audit's geometry-2 group): ring(..., kekule=True) keeps a 6-ring's
# benzenoid pattern (pyridinium, pyrylium); atom(), attach() and a bond() restyle refuse a misspelt keyword (a refused
# attach() changes nothing); bond(a, b, side=) is of a->b on a bond stored b->a; rotate() and flip() turn the
# directions protonate()/deprotonate()/attack() remember; an exactly eclipsed Newman projection keeps the staggered
# size (a near-eclipsed one, 15-20 deg off, takes the same path but cannot widen the caller's turn, so its front bonds
# lengthen until the labels clear); check() reports a substituent inside its own ring, two double bonds at one atom of a
# small ring and a bond an s orbital covers (signed length, bare ends too), and takes 9- to 12-ring corners as ring
# atoms. One line per fix, which changes if the fix is undone.
from bondline import *

print("== ring(kekule=True): a 6-ring keeps the benzenoid pattern whatever its labels (NMe+ pyridinium, O+ pyrylium)")
for lab in ({0: "NMe"}, {0: "O"}):
    m = Mol(); at = m.ring(6, labels=lab, kekule=True)
    print(f"6-ring {lab}: double bonds at the heteroatom: {sum(b.order == 2 for b in m.bonds if at[0] in (b.a, b.b))}")

print("== atom(), attach() and a bond() restyle refuse a misspelt keyword, and a refused attach() changes nothing")
m = Mol(); c = m.atom("C"); k = Mol(); x = k.atom("C"); [k.attach(x, t) for t in (210, 330, 90)]
xy0 = [tuple(a.xy.round(3)) for a in k.atoms]
for call in (lambda: m.atom("O", (0, 0), chrage=-1), lambda: m.attach(c, None, "O", chrage=-1),
             lambda: k.attach(x, None, "H", lable="D"), lambda: m.bond(c, m.attach(c, 0, "O"), 2, sdie="left")):
    n0 = len(m.atoms) + len(k.atoms)
    try: call(); print("accepted")
    except TypeError as e: print(f"{e} (atoms added: {len(m.atoms) + len(k.atoms) - n0 - (1 if 'sdie' in str(e) else 0)})")
print("the chain vertex kept its three bonds where they were:", xy0 == [tuple(a.xy.round(3)) for a in k.atoms])
o = m.attach(c, None, "H", deliberate=True, charge=0, show=True, side="left"); print("documented keywords pass:", o.deliberate, o.show)

print("== bond(a, b, side=) on a bond stored b->a puts the second line on a->b's side")
sides = []
for rev in (False, True):
    m = Mol(); a = m.atom("C", (0, 0)); b = m.atom("C", (1, 0)); m.bond(*((b, a) if rev else (a, b)))
    bd = m.bond(a, b, 2, side="right"); sg = {"left": 1, "right": -1}[bd.side]; sides.append(sg if bd.a is a else -sg)
print("side='right' seen along a->b, stored a->b and b->a:", sides)
m = Mol(); a = m.atom("C", (0, 0)); b = m.atom("C", (1, 0)); bd = m.bond(a, b)
try: m.bond(b, a, style="wedge", sdie=1)
except TypeError: print("a refused wedge restyle leaves the bond as it was:", bd.a is a, bd.style)

print("== rotate() and flip() turn where protonate() last put its acid (the tie-break for the next step)")
out = []
for op in (lambda k: k.rotate(90), lambda k: k.flip(), lambda k: k.flip(True)):
    m = from_smiles("CC(C)=O", align=(1, 3, 90)); m.protonate(hydronium(), m.atoms[3]); t0 = m.atoms[3]._prot_t
    k = from_smiles("CC(C)=O", align=(1, 3, 90)); k.atoms[3]._prot_t = t0; op(k); k.protonate(hydronium(), k.atoms[3])
    out.append(round(k.atoms[3]._prot_t) % 360)
print(f"acid first at {round(t0)} deg; again after rotate(90), flip(), flip(vertical=True):", out)

print("== an exactly eclipsed Newman projection is drawn at the staggered size: only back bonds lengthen, as far as labels"
      " need; a near-eclipsed one (the caller's turn kept) lengthens its front bonds where that turn leaves labels crowded")
S = Scene(Style()); ms = []
for fl, bl in ((["Me", "H", "H"],) * 2, (["Br", "Me", "H"],) * 2, ([None] * 3,) * 2):
    m = Mol(); f, bk, fs, bs = m.newman(fl, bl, back_rot=90); ms.append(m)
    print(f"{fl}: front {[round(norm(a.xy - f.xy), 2) for a in fs]}, back {[round(norm(b.xy - bk.xy), 2) for b in bs]}")
# (a bare back bond is kept clear of the front labels along its whole length: trimmed as a labelled one is, it turned 30)
m = Mol(); f, bk, fs, bs = m.newman(["Br", "Me", "H"], [None] * 3, back_rot=90)
print("Br/Me/H by bare back bonds: turned", [round(abs(adiff(ang(b.xy - bk.xy), ang(a.xy - f.xy)))) for a, b in zip(fs, bs)],
      "deg, back", [round(norm(b.xy - bk.xy), 2) for b in bs])
m = Mol(); f, bk, fs, bs = m.newman(["Me", "H", "H"], ["Me", "H", "H"], front_rot=90, back_rot=30); ms.insert(1, m)
print("staggered partner: front", [round(norm(a.xy - f.xy), 2) for a in fs], "back", [round(norm(b.xy - bk.xy), 2) for b in bs])
m = Mol(); f, bk, fs, bs = m.newman(["Me", "H", "H"], ["Me", "H", "H"], front_rot=90, back_rot=105)
print("15 deg off eclipsed takes the eclipsed path (back labels clear): front", round(norm(fs[0].xy - f.xy), 2), "back",
      [round(norm(b.xy - bk.xy), 2) for b in bs])
for br in (110, 70):                                          # (a turn the caller gives cannot widen: the front bonds
    m = Mol(); f, bk, fs, bs = m.newman(["Br", "Me", "H"], ["Me", "H", "H"], front_rot=90, back_rot=br)   # lengthen)
    T = Scene(Style()); T.row([m]); print(f"Br/Me/H {br - 90:+d} deg off eclipsed: front", round(norm(fs[0].xy - f.xy), 2),
                                          "back", [round(norm(b.xy - bk.xy), 2) for b in bs], "check()", T.check(quiet=True))
S.row(ms, gap=1.5); S.save("newman_eclipsed_size.png", dpi=300); print(S.check(quiet=True))
S = Scene(Style()); ms = []                                   # (the turn widens from 25 deg only where a back bond
for fl, bl in ((["Br", "Me", "H"],) * 2, (["CO2Me", "Me", "H"], ["Me", "H", "OH"])):   # would pass a front label)
    m = Mol(); f, bk, fs, bs = m.newman(fl, bl, back_rot=90); ms.append(m)
    print(f"{fl} by {bl}: back bonds turned {[round(abs(adiff(ang(b.xy - bk.xy), ang(a.xy - f.xy)))) for a, b in zip(fs, bs)]} deg")
S.row(ms, gap=1.5); print("labelled eclipsed projections, check():", S.check(quiet=True))

print("== check(): a substituent inside its own ring, two double bonds at one ring atom, medium-ring corners")
def says(m, *keys):                              # the check() lines that hold one of keys
    S = Scene(Style()); S.row([m]); return [x for x in S.check(quiet=True) if any(k in x for k in keys)]
centre = lambda r: np.mean([x.xy for x in r], axis=0)
m = Mol(); r = m.ring(6); m.ring_fuse(r[0], r[1], 6); h = m.atom("H", tuple(r[0].xy + unit(centre(r) - r[0].xy) * 0.9))
m.bond(r[0], h, free=True); print("fusion H drawn into its ring:", says(m, "inside its own"))
m.stereo(r[0], h, "hash"); print("the same H on a hash (the steroid convention):", says(m, "inside its own"))
m = Mol(); r = m.ring(6, kekule=True); m.bond(r[1], r[2], 2); print("benzene with a slipped double bond:", says(m, "two double bonds"))
m = Mol(); r = m.ring(8); m.bond(r[0], r[1], 2); m.bond(r[1], r[2], 2); r[1].deliberate = True
print("cyclic allene marked deliberate:", says(m, "two double bonds"))
print("9- to 14- and 18-membered rings, no 'use 120 or 180':", [says(Mol().ring(n)[0].mol, "use 120") for n in (9, 10, 11, 12, 13, 14, 18)])

print("== the stub check: a bond an s orbital covers, labelled end or not")
for lab, size in (("OH", 2.6), ("C", 3.0), ("C", 1.0)):
    m = Mol(); c = m.atom("C"); x = m.attach(c, 0, lab); m.attach(c, 120); m.attach(c, 240)
    S = Scene(Style()); S.orbital(c, "s", angle=90, electrons=2, size=size); S.row([m])
    print(f"s orbital size {size} on C-{lab}:", [x for x in S.check(quiet=True) if "shows only" in x])
