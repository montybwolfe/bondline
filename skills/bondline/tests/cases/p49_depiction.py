# Depiction from SMILES (the depiction group's fixes): what from_smiles draws for a molecule by default.
# 1. an E double bond in a medium ring is drawn E: CoordGen drew trans-cyclooctene and one of humulene's three E bonds
#    Z, and check() said OK; the second opinion (RDKit's own layout) is taken when it keeps every E/Z of the SMILES,
#    check() names a drawn E/Z the SMILES contradicts, and a crowded label is not mirrored across a stereo double bond
#    (known limit: humulene's C0 and C11 methyls still stand inside the ring, 0.50 BU apart, with three 147 deg angles;
#    no RDKit layout tried does better, and check() names the angles and the contact)
from bondline import *
ez = {"trans-cyclooctene": "C1CC/C=C/CCC1", "TCO-OH": "O[C@@H]1CC/C=C/CCC1", "humulene": "C/C/1=C\\CC(C)(C)/C=C/C/C(C)=C/CC1"}
ms = [from_smiles(s) for s in ez.values()]
print("E/Z drawn:", {k: "".join(sorted(stereo_report(m, quiet=True)["bonds"].values())) for k, m in zip(ez, ms)})
S = Scene(Style())
for m, k in zip(ms, ez): S.caption(m, k)
S.row(ms, gap=1.5); S.save("ring_ez.png", dpi=200); S.check()
e, z = from_smiles(ez["trans-cyclooctene"]), from_smiles("C1CC/C=C\\CCC1")
for a in e.atoms: a.xy = z[a.name].xy.copy()                # the E isomer drawn on the Z isomer's coordinates
S = Scene(Style()); S.row([e]); S.check()
from bondline import _relieve_labels
m = from_smiles("CC/C=C/O"); oh = m[4]; cl = m.atom("Cl", oh.xy + np.array([0.9, 0.0]))   # a label beside an enol's OH:
_relieve_labels(m); m.remove(cl)                            # it is not mirrored across the C=C (that turned E to Z)
print("enol OH relieved beside a label:", "".join(stereo_report(m, quiet=True)["bonds"].values()))
# 2. camphor, borneol and the other 1,7,7-trimethylnorbornanes are drawn on a curated bornane template (C7 and its
#    gem-dimethyl on top, C1's methyl out to the left, C2-C3 in front): RDKit's template crushed them (0.54 BU bonds,
#    C1's methyl wedged inside the cage); C=O and OH land on the front bridge however the SMILES is written
bn = {"camphor": "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2", "camphor'": "C[C@@]12CC[C@@H](C1(C)C)CC2=O",
      "camphor''": "C1([C@H]2CC(=O)[C@@]1(CC2)C)(C)C",
      "borneol": "C[C@@]12CC[C@@H](C1(C)C)C[C@@H]2O", "isoborneol": "C[C@@]12CC[C@@H](C1(C)C)C[C@H]2O",
      "CSA": "OS(=O)(=O)C[C@@]12CC[C@@H](C1(C)C)CC2=O"}
ms = [from_smiles(s) for s in bn.values()]
cg = lambda m: [a for a in m.atoms if getattr(a, "_tmpl", None) == "cage"]
front = lambda m: all(o.xy[1] < min((a.xy[1] for a in cg(m)), default=-99) and not any(n in cg(m) for n in m.nbrs(o))
                      for o in m.atoms if o.label in ("O", "OH") and any(n.label == "C" for n in m.nbrs(o)))   # O on C2 or C3, below the cage
print("bornanes:", {k: (len(cg(m)), "".join(stereo_report(m, quiet=True)["atoms"].values()),
                        "front" if front(m) else "BACK") for k, m in zip(bn, ms)})
S = Scene(Style())
for m, k in zip(ms, bn): S.caption(m, k)
S.row(ms, gap=1.2); S.save("bornanes.png", dpi=200); S.check()
#    and so is a bornane with a ring through its C10 methyl (Davis' oxaziridine, the ring closed on a regular arc), but
#    not one with a group on the back bridge (5-exo-hydroxycamphor): the template has no room for its OH on C6; RDKit's
#    own layout does
bx = {"Davis oxaziridine": "CC1(C)[C@@H]2CC[C@]13CS(=O)(=O)N4O[C@@]34C2",
      "5-exo-hydroxycamphor": "C[C@@]12C[C@@H](O)[C@@H](C1(C)C)CC2=O"}
ms = [from_smiles(s) for s in bx.values()]
print("bornanes with a ring through C10 / a group on C6, longest bond:", {k: round(max(float(norm(b.a.xy - b.b.xy)) for b in m.bonds), 2)
                                                                   for k, m in zip(bx, ms)})
S = Scene(Style())
for m, k in zip(ms, bx): S.caption(m, k)
S.row(ms, gap=1.2); S.save("bornanes_off.png", dpi=200); S.check()
# 3. two ring-fusion H's that would point into the same ring are not stacked: yohimbine's H's on C3 and C15 (atoms 23
#    and 25) both pointed into ring D, 0.2 BU apart; the first taken keeps its H, the other its wedge on a ring bond
import itertools
y = from_smiles("COC(=O)[C@H]1[C@@H](O)CC[C@H]2CN3CCc4c([nH]c5ccccc45)[C@@H]3C[C@@H]12")
hs = [a for a in y.atoms if a.label == "H"]
print("yohimbine fusion H's on", sorted(y.nbrs(h)[0].name for h in hs), "closest",
      round(min(float(norm(a.xy - b.xy)) for a, b in itertools.combinations(hs, 2)), 2), "BU apart; stereo",
      "".join(stereo_report(y, quiet=True)["atoms"].values()))
S = Scene(Style()); S.row([y]); S.save("yohimbine.png", dpi=200); S.check()
# 4. the layout's second opinion sees a label's stacked H, and runs for every molecule: aspartame's amide NH (its H
#    stacked below it, between its two bonds) sat on the side-chain acid's C=O oxygen one bond below
asp = from_smiles("COC(=O)[C@H](Cc1ccccc1)NC(=O)[C@@H](N)CC(=O)O")
print("aspartame NH(12) to O(19):", round(float(norm(asp[12].xy - asp[19].xy)), 2), "BU")
S = Scene(Style()); S.row([asp]); S.save("aspartame.png", dpi=200); S.check()
#    but not for a label hit alone at the price of uneven bonds (this Heck substrate's CO2Et "on" its alkyne traded
#    CoordGen's even layout for RDKit's, with a 0.81 BU bond; the line below changes only if both this evenness guard
#    and the one-ring gate that follows are reverted; its benzyl analogue has two rings, so only the guard keeps its
#    bonds even: without it RDKit's layout, with a 0.59 BU bond, is taken)
hk = from_smiles("C=CC[C@H]1CCCC[C@]1(O)C#CCC(CC(=C)Br)(C(=O)OCC)C(=O)OCC", abbrev=True)
print("Heck substrate bonds:", round(min(float(norm(b.a.xy - b.b.xy)) for b in hk.bonds), 2), "BU shortest")
hb = from_smiles("C=CC[C@H]1CCCC[C@]1(O)C#CCC(Cc2ccccc2)(C(=O)OCC)C(=O)OCC", abbrev=True)
print("its benzyl analogue's bonds:", round(min(float(norm(b.a.xy - b.b.xy)) for b in hb.bonds), 2), "BU shortest")
#    (that is the guard on RDKit's sampled layouts; the one on its first layout alone keeps the Heck substrate's
#    dibenzyl ester even: without it that layout, with a 0.81 BU bond, is taken)
hd = from_smiles("C=CCC1CCCCC1(O)C#CCC(CC(=C)Br)(C(=O)OCc2ccccc2)C(=O)OCc2ccccc2", abbrev=True)
print("its dibenzyl ester's bonds:", round(min(float(norm(b.a.xy - b.b.xy)) for b in hd.bonds), 2), "BU shortest")
#    and in a molecule with one ring or none only a stacked H's hit calls for it, so a reactant whose only hit is a
#    label on a label keeps CoordGen's way round (glutathione came out C to N)
gsh = from_smiles("N[C@@H](CCC(=O)N[C@@H](CS)C(=O)NCC(=O)O)C(=O)O")
print("glutathione's Glu end left of its Gly end:", bool(gsh[1].xy[0] < gsh[16].xy[0]))
# 5. a like= product keeps its reference's cage: codeine like= morphine draws the morphinan's perspective bonds free
#    (check() called them 1.08-1.36 BU), and a group RDKit lays into a cage is turned out of it (adamantanol's OH stood
#    0.53 BU from its carbon inside the cage, the cubane acid's CO2H ran into a cube shrunk to 0.64 BU bonds); of the
#    ways a symmetric cage maps onto its drawing, a corner that gains a group is an outer one (the cubane acid's CO2H
#    and methylcubane's Me hung from the hidden corner in the middle of the cube, every bond round it under 180 deg)
pairs = {"codeine": ("CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O", "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)OC)O[C@H]3[C@H](C=C4)O"),
         "adamantanol": ("C1C2CC3CC1CC(C2)C3", "OC12CC3CC(CC(C3)C1)C2"),
         "cubane acid": ("C12C3C4C1C5C2C3C45", "OC(=O)C12C3C4C1C5C2C3C45"),
         "methylcubane": ("C12C3C4C1C5C2C3C45", "CC12C3C4C1C5C2C3C45"),
         "borneol": ("C[C@@]12CC[C@@H](C1(C)C)CC2=O", "C[C@@]12CC[C@@H](C1(C)C)C[C@@H]2O")}
ms = {k: from_smiles(s1, like=from_smiles(s0)) for k, (s0, s1) in pairs.items()}
def gap(m):                                                 # at the cage atoms that carry a group, the narrowest of the
    out = []                                                # widest gaps between their cage bonds
    for c in cg(m):
        t = sorted(ang(n.xy - c.xy) % 360 for n in m.nbrs(c) if n in cg(m))
        if len(t) < len(m.nbrs(c)): out.append(max((t[(i + 1) % len(t)] - t[i]) % 360 or 360 for i in range(len(t))))
    return round(min(out)) if out else None
print("like= cages (cage atoms, shortest bond off the cage, room at a cage atom with a group in deg):",
      {k: (len(cg(m)), round(min(float(norm(b.a.xy - b.b.xy)) for b in m.bonds if not (b.a in cg(m) and b.b in cg(m))), 2),
           gap(m)) for k, m in ms.items()})
S = Scene(Style())
for k, m in ms.items(): S.caption(m, k)
S.row(list(ms.values()), gap=1.2); S.save("like_cages.png", dpi=200); S.check()
#    where the product's own layout replaces the fitted one (a bicyclo[3.1.1]heptane acid like= adamantane), no atom
#    keeps the cage's free bonds (8 did, which hid its 1.12 BU bonds and 51 deg angles from check())
bh = from_smiles("OC(=O)C1CC2CC(C1)C2", like=from_smiles(pairs["adamantanol"][0]))
print("like= fallback, cage atoms:", len(cg(bh)), "free bonds:", sum(b.free for b in bh.bonds))
#    (only a corner that gains bonds counts: a group swapped for another, PhBr to PhB(OH)2, cyclohexanol to the amine,
#    camphor to its oxime, stays on the reference's atom; the tie-break moved them to another ring atom)
sw = {"PhB(OH)2": ("Brc1ccccc1", "OB(O)c1ccccc1", 1, 3), "2-aminopyridine": ("Clc1ccccn1", "Nc1ccccn1", 1, 1),
      "cyclohexylamine": ("OC1CCCCC1", "NC1CCCCC1", 1, 1),
      "camphor oxime": (bn["camphor'"], "C[C@@]12CC[C@@H](C1(C)C)C/C2=N\\O", 9, 9)}   # (the carbons that carry the swap)
ms = {}
for k, (s0, s1, i, j) in sw.items():
    r = from_smiles(s0); ms[k] = from_smiles(s1, like=r); ms[k]._moved = round(float(norm(r[i].xy - ms[k][j].xy)), 2)
print("like= swaps, the swapped group's carbon moved by (BU):", {k: m._moved for k, m in ms.items()})
S = Scene(Style())
for k, m in ms.items(): S.caption(m, k)
S.row(list(ms.values()), gap=1.2); S.save("like_swaps.png", dpi=200); S.check()
# 6. steroids are laid out on a curated gonane template, the textbook way round (ring A lower left, C5-C10 and C13-C14
#    upright), and a lone group on a ring-fusion carbon stands opposite its upright bond: PubChem's cholesterol came out
#    tilted and seen from the alpha face (C18/C19 hashed, no fusion H's), dexamethasone mirrored with its 9a-F and
#    10b-methyl crushed together (0.59 BU), finasteride (a 4-azasteroid) seen from the alpha face; the angular groups
#    print as (direction, style)
ster = {"cholesterol": "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
        "dexamethasone": "C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@@]4([C@]3([C@H](C[C@@]2([C@]1(C(=O)CO)O)C)O)F)C",
        "ethinylestradiol": "C#C[C@]1(O)CC[C@H]2[C@@H]3CCc4cc(O)ccc4[C@H]3CC[C@@]21C",
        "finasteride": "CC(C)(C)NC(=O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC[C@@H]4[C@@]3(C=CC(=O)N4)C)C"}
ms = {k: from_smiles(s) for k, s in ster.items()}
angular = lambda m: sorted((round(ang(x.xy - c.xy)) % 360, m.find(c, x).style) for c in m.atoms for x in m.nbrs(c)
                           if x.label in ("C", "F") and len(m.nbrs(x)) == 1 and sum(bool(m.ring_of(m.find(c, n))) for n in m.nbrs(c)) == 3)
print("steroids (fusion H's, angular groups):", {k: (sum(a.label == "H" for a in m.atoms), angular(m)) for k, m in ms.items()})
S = Scene(Style())
for k, m in ms.items(): S.caption(m, k)
S.row(list(ms.values()), gap=1.2); S.save("steroids.png", dpi=200); S.check()
#    a 13-ethyl's CH3 bends over C12, not onto C17's ethynyl (levonorgestrel: CH3 on the ethynyl, 0.00 BU), and a C17
#    side chain RDKit lays onto the C18 methyl is flipped over its C17-C20 bond or turned off it (budesonide: C18 on the
#    C20=O bond, 0.03 BU; triamcinolone acetonide written from C1: C18 0.24 BU from the C20=O centre line, which
#    check() measures from its second line, 0.05 BU), but a spiro ring is not flipped (spironolactone's lactone, which
#    an unchecked turn left on ring D); the turn aims for check()'s own TOUCH (0.55 BU), not half a bond (which left
#    budesonide's C18 0.54 BU from C21 and spironolactone's 0.51 from the lactone's CH2, both named by check(); now
#    every one is at least 0.55 and check() is OK); printed: the closest non-bonded atoms, and the closest atom to a
#    double bond, in BU
st2 = {"levonorgestrel": "CC[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@]2(C#C)O)CCC4=CC(=O)CC[C@H]34",
       "budesonide": "CCC[C@@H]1O[C@@H]2C[C@H]3[C@@H]4CCC5=CC(=O)C=C[C@@]5([C@H]4[C@H](C[C@@]3([C@@]2(O1)C(=O)CO)C)O)C",
       "TA": "C1=C2CC[C@H]3[C@@H]4C[C@H]5OC(C)(C)O[C@@]5(C(=O)CO)[C@@]4(C)C[C@H](O)[C@]3(F)[C@@]2(C)C=CC1=O",
       "spironolactone": "CC(=O)S[C@@H]1CC2=CC(=O)CC[C@@]2([C@@H]3[C@@H]1[C@@H]4CC[C@]5([C@]4(CC3)C)CCC(=O)O5)C"}
ms = {k: from_smiles(s) for k, s in st2.items()}
print("steroid groups clear:", {k: round(min(float(norm(a.xy - b.xy)) for a, b in itertools.combinations(m.atoms, 2)
                                             if b not in m.nbrs(a) and "H" not in (a.label, b.label)), 2) for k, m in ms.items()})
def onb(a, b):                                             # distance from atom a to bond b's segment
    d = b.b.xy - b.a.xy
    return float(norm(a.xy - b.a.xy - np.clip((a.xy - b.a.xy) @ d / (d @ d), 0, 1) * d))
print("steroid atoms off double bonds:", {k: round(min(onb(a, b) for a in m.atoms for b in m.bonds if b.order == 2 and a not in (b.a, b.b)), 2)
                                   for k, m in ms.items()})
S = Scene(Style())
for k, m in ms.items(): S.caption(m, k)
S.row(list(ms.values()), gap=1.2); S.save("steroids_crowded.png", dpi=200); S.check()
#    a 13-ethyl steroid drawn like= testosterone (its shared atoms pinned, no template): RDKit laid the 13-ethyl's CH3
#    onto the 17-ethyl's CH2-CH3 bond (tetrahydrogestrinone, 0.14 BU, 134 deg at the CH2); a crowded group off a like=
#    drawing is now turned clear as one off pins is, a chain's next atom zigzagging on (over C12, as the template sets it)
testo = from_smiles("C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@]34C)[C@@H]1CC[C@@H]2O", labels={0: "Me", 15: "Me"})
thg = from_smiles("CC[C@]12C=CC3=C4CCC(=O)C=C4CC[C@H]3[C@@H]1CC[C@]2(O)CC", like=testo)
print("THG like= testosterone: closest non-bonded atoms", round(min(float(norm(a.xy - b.xy)) for a, b in itertools.combinations(thg.atoms, 2)
      if b not in thg.nbrs(a) and "H" not in (a.label, b.label)), 2), "BU; 13-ethyl CH3 over C12:",
      bool(norm(thg[0].xy - thg[3].xy) < norm(thg[0].xy - thg[19].xy))); stereo_report(thg)
S = Scene(Style()); S.row([testo, S.arrow(), thg]); S.save("thg_like.png", dpi=200); S.check()
