# Crowding that from_smiles' quality() and check() should see (the 1.1.x audit's crowding-2 group): an NH or OH label
# on another label calls for the layout's second opinion in a chain or one-ring molecule too, a label slid out along a
# bond between two labels keeps clear of other labels, atoms that nearly touch are counted by quality() and named by
# check(), and check() measures a text running into a bond by its ink. One line per fix, which changes if the fix is
# undone, and a small PNG where the fix is visual.
from bondline import *
import io, contextlib
def ck(S):
    f = io.StringIO()
    with contextlib.redirect_stdout(f): S.check()
    return " | ".join(x.strip() for x in f.getvalue().strip().split("\n"))

print("== an NH label on a C=O's O calls for the second opinion in a one-ring molecule (Ac-Phe-NHMe's HN wrote over")
print("   its acetyl O in CoordGen's layout; an NH2's box is as wide as NH2 is drawn, so M4's chloronicotinate keeps")
print("   CoordGen's way round, and a terminal NH2 or OH is left to _relieve_labels, so oseltamivir keeps it too)")
ap = from_smiles("CC(=O)N[C@@H](Cc1ccccc1)C(=O)NC")
S = Scene(Style()); S.row([ap]); S.save("ac_phe_nhme.png", dpi=150)
print("Ac-Phe-NHMe O(2) to N(14):", round(float(norm(ap[2].xy - ap[14].xy)), 2), "BU;", ck(S))
ose = from_smiles("CCOC(=O)C1=C[C@@H](OC(CC)CC)[C@H](NC(C)=O)[C@@H](N)C1")   # a terminal NH2 by a C=O: the relief turns
print("oseltamivir's acetamide C=O above its ring:", bool(ose[18].xy[1] > max(ose[k].xy[1] for k in (5, 6, 7, 14, 19, 21))))   # it
i1 = from_smiles("CC(C)(C)OC(=O)C1=CC=C[N-]C1(Cl)[NH2+]C")
print("chloronicotinate adduct C=O O(6) to NH2(14):", round(float(norm(i1[6].xy - i1[14].xy)), 2), "BU")

print("== a label slid out along a bond between two labels keeps its distance from other labels (ATP's P=O O slid")
print("   onto the next P's OH, and that OH towards it: the labels overlapped and the P=O bond ran into the OH)")
atp = from_smiles("C1=NC(=C2C(=N1)N(C=N2)[C@H]3[C@@H]([C@@H]([C@H](O3)COP(=O)(O)OP(=O)(O)OP(=O)(O)O)O)O)N")
S = Scene(Style()); S.row([atp]); S.save("atp.png", dpi=100)
print("ATP O(17) to OH(22):", round(float(norm(atp[17].xy - atp[22].xy)), 2), "BU;", ck(S))

print("== a bond's bare end closer than 0.55 BU to an atom neither bonded to it nor to its neighbour: quality() counts")
print("   it, so another layout is tried and taken when it is as even (a propyl silicate's methyl lay 0.12 BU from a")
print("   catechol ring atom), and check() names it (humulene's methyls stand 0.50 BU apart inside its ring in every")
print("   layout RDKit gives); di-tert-butyl ketone's methyls, 0.73 BU apart, and two ring corners are left alone")
import itertools
def closest(m):
    return round(min(float(norm(a.xy - b.xy)) for a, b in itertools.combinations(m.atoms, 2)
                     if (len(m.nbrs(a)) == 1 or len(m.nbrs(b)) == 1) and b not in m.nbrs(a)
                     and not set(map(id, m.nbrs(a))) & set(map(id, m.nbrs(b)))), 2)
si = from_smiles("CCC[Si-]12(Oc3ccccc3O1)Oc1ccccc1O2")
print("silicate: closest bare end to another atom", closest(si), "BU")
for nm, s in (("humulene", "C/C/1=C\\CC(C)(C)/C=C/C/C(C)=C/CC1"), ("di-tert-butyl ketone", "CC(C)(C)C(=O)C(C)(C)C")):
    m = from_smiles(s); S = Scene(Style()); S.row([m])
    print(nm + ":", closest(m), "BU;", " | ".join(x for x in ck(S).split(" | ") if "not bonded" in x) or "no contact named")

print("== check() measures a text running into a bond by its ink, 0.6 pt clear of the line, as texts overlapping are")
print("   (the padded line box called caps 2.4 pt above a bond touching it)")
for dy in (0.3, 0.45):
    S = Scene(Style()); m = Mol(); a = m.atom("C", (0, 0)); b = m.atom("C", (1, 0)); m.bond(a, b)
    S.row([m]); S.text("ACE", at=(0.5, dy))
    print(f"caps {dy} BU over a bond:", "runs into bond" if "runs into bond" in ck(S) else "clear")
print("== ... and by its glyphs, not their box: Ar^1 in a benzene ring left 4.7 pt from the ring's bond, but its box's")
print("   empty corner over the A came within 0.8 pt of it")
S = Scene(Style()); ar = from_smiles("[H]c1ccccc1", explicit_h=True, align=(1, 0, 30))
S.ring_text([ar[i] for i in range(1, 7)], "Ar^1"); S.row([ar])
print("Ar^1 in a ring:", "runs into bond" if "runs into bond" in ck(S) else "clear")
print("== ... a bond through a word gap runs into the text, though no glyph's ink comes near it, and an atom named")
print("   lying on a bond is not named again as touching that bond's ends")
S = Scene(Style()); m = Mol(); a = m.atom("C", (0, 0)); b = m.atom("C", (0, 1.4)); m.bond(a, b)
S.row([m]); S.text("A    B", at=tuple((a.xy + b.xy) / 2))
print("'A    B' across a bond:", "runs into bond" if "runs into bond" in ck(S) else "clear")
vb = from_smiles("CC1CCCCC1"); vb[0].xy = (vb[3].xy + vb[4].xy) / 2; vb.find(vb[0], vb[1]).free = True
S = Scene(Style()); S.row([vb]); r = ck(S).split(" | ")
print("methyl on a ring bond:", sum("lies on bond" in x for x in r), "on-bond,", sum("not bonded" in x for x in r), "contact")
print("== ... the word gaps are taken line by line: a bond end in the blank corner of a two-line text, beside its short")
print("   first line, is clear (the 5 pt rule still speaks when it comes that close); a bond through a gap on line 2 is not")
S = Scene(Style()); m = Mol(); a = m.atom("C", (0, 0)); b = m.attach(a, 0, "C"); c = m.attach(b, 300, "C"); S.row([m])
S.text("ab\nlonger line of text", at=(c.xy[0] + 1.6, c.xy[1] - 0.15))
print("bond end beside 'ab' over 'longer line':", "runs into bond" if "runs into bond" in ck(S) else "clear")
S = Scene(Style()); m = Mol(); a = m.atom("C", (0, 0)); b = m.atom("C", (0, 1.4)); m.bond(a, b)
S.row([m]); S.text("ab\nA    B", at=(a.xy[0], 1.1))
print("'A    B' on line 2 across a bond:", "runs into bond" if "runs into bond" in ck(S) else "clear")
