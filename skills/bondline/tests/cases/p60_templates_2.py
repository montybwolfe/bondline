# from_smiles with templates and like= (the templates-2 group's fixes).
# 1. like= on a Robinson annulation: the Wieland-Miescher ketone drawn like its Michael adduct keeps the adduct's ring
#    where it was and lays the angular methyl out round the new ring (_like_map frees the pinned branches of an atom
#    whose chain became a ring, not only of one that gained bonds); it stood inside ring A, 40 deg from a ring bond,
#    and the like= safety net (_layout_bad) let anything over 40 deg through where check() asks for 55
from bondline import *
from bondline import _layout_bad
from rdkit import Chem
def gaps(m, k):
    a = m[k]; t = sorted(ang(n.xy - a.xy) % 360 for n in m.nbrs(a))
    return round(min((t[(i + 1) % len(t)] - t[i]) % 360 for i in range(len(t))))
mich = from_smiles("CC(=O)CCC1(C)C(=O)CCCC1=O")
wmk = from_smiles("C[C@]12CCC(=O)C=C1CCCC2=O", like=mich)
print("Wieland-Miescher ketone like= its Michael adduct: tightest angle at C1", gaps(wmk, 1), "deg; ring kept in place:",
      all(min(norm(wmk[k].xy - wmk[1].xy - a.xy + mich[5].xy) for a in mich.atoms) < 1e-6 for k in (7, 8, 9, 10, 11, 12)))
S = Scene(Style()); S.row([mich, S.arrow(), wmk]); S.save("robinson_like.png", dpi=150); S.check()
rm = Chem.MolFromMolBlock("\n  x\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n"
                          "    1.5000    0.0000    0.0000 C   0  0\n    1.0607    1.0607    0.0000 C   0  0\n"
                          "  1  2  1  0\n  1  3  1  0\nM  END\n")
print("_layout_bad on bonds 45 deg apart:", _layout_bad(rm), "(at the old 40 deg limit:", _layout_bad(rm, lim=40), ")")
# 2. eplerenone's 9a,11a-epoxide: its O is drawn inside ring C (it stood on the C19 methyl, outside the ring)
ep = from_smiles("C[C@]12CCC(=O)C=C1C[C@H]([C@@H]3[C@]24[C@@H](O4)C[C@]5([C@H]3CC[C@]56CCC(=O)O6)C)C(=O)OC")
ringc = [ep[k].xy for k in (10, 11, 12, 14, 15, 16)]        # C8 C9 C11 C12 C13 C14
print("eplerenone: epoxide O to ring C's centre", round(float(norm(ep[13].xy - np.mean(ringc, 0))), 2), "BU, to C19",
      round(float(norm(ep[13].xy - ep[0].xy)), 2), "BU")
S = Scene(Style()); S.row([ep]); S.save("eplerenone.png", dpi=150); S.check()
# 3. budesonide's C17 side chain: in 6 of its 31 rooted writings (PubChem's among them) it was turned into the middle
#    of its gap, 45 deg from the dioxolane O; it now goes to the clear place farthest from C17's other bonds, either
#    way round, as RDKit lays it in the other 25 (C20 near 116 deg, check() OK)
bud = Chem.MolFromSmiles("CCC[C@@H]1O[C@@H]2C[C@H]3[C@@H]4CCC5=CC(=O)C=C[C@@]5([C@H]4[C@H](C[C@@]3([C@@]2(O1)C(=O)CO)C)O)C")
c17 = Chem.MolFromSmarts("[CX4;R2](C(=O)CO)O")
out = []
for k in (0, 1, 2, 3, 5, 23):
    w = Chem.MolToSmiles(bud, rootedAtAtom=k); m = from_smiles(w); i = Chem.MolFromSmiles(w).GetSubstructMatch(c17)[0]
    t = sorted(ang(n.xy - m[i].xy) % 360 for n in m.nbrs(m[i]))
    out.append(round(min((t[(j + 1) % 4] - t[j]) % 360 for j in range(4))))
print("budesonide, six writings: tightest angle at C17", out)
S = Scene(Style()); S.row([m]); S.save("budesonide.png", dpi=150); S.check()
# 4. a bornane on its template draws C2-C3 in front and C5-C6 behind: the marks on C1-C6 and C4-C5 are hashes for
#    either enantiomer, (-)-camphor and (-)-borneol drawn as the mirror image (C1 on the right) where they wedged the
#    back bridge forward and contradicted the perspective
bn = {"(+)-camphor": "C[C@@]12CC[C@@H](C1(C)C)CC2=O", "(-)-camphor": "C[C@]12CC[C@H](C1(C)C)CC2=O",
      "(-)-borneol": "C[C@]12CC[C@H](C1(C)C)C[C@H]2O"}
ms = [from_smiles(s) for s in bn.values()]
print("bornanes, C1 side and back-bridge marks:", {k: ("left" if m[1].xy[0] < m[4].xy[0] else "right",
      m.find(m[1], m[2]).style, m.find(m[4], m[3]).style, "".join(stereo_report(m, quiet=True)["atoms"].values()))
      for k, m in zip(bn, ms)})
S = Scene(Style())
for m, k in zip(ms, bn): S.caption(m, k)
S.row(ms, gap=1.2); S.save("bornanes.png", dpi=150); S.check()
# 5. like= a pinned cage: borneol drawn like a camphor pinned with xy= draws its carried-over cage bonds plain, as its
#    reference does (it kept RDKit's hashes on C1-C6 and C4-C5); the C2-OH keeps its mark
cam = "C[C@@]12CC[C@@H](C1(C)C)CC2=O"
ref = from_smiles(cam, xy={a.name: tuple(a.xy) for a in from_smiles(cam).atoms if a.name != 10})
brn = from_smiles("C[C@@]12CC[C@@H](C1(C)C)C[C@@H]2O", like=ref)
print("borneol like= pinned camphor, marks:", [(b.a.name, b.b.name, b.style) for b in brn.bonds if b.style != "plain"],
      "reference's:", [b.style for b in ref.bonds if b.style != "plain"])
S = Scene(Style()); S.row([ref, S.arrow(), brn]); S.save("like_pinned_cage.png", dpi=150); S.check()
# 6. cholesterol's C17 wedges its side chain (17-beta), the usual steroid drawing, not ring bond C16-C17 (a template
#    atom's mark leaves a ring bond for its one bond out of the ring, even to a stereocentre such as C20; check() does
#    not note that one as joining two stereocentres)
ch = from_smiles("C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C", align=(19, 20, 90, 24))
print("cholesterol C17 marks:", [(b.a.name, b.b.name, b.style) for b in ch.bonds if 8 in (b.a.name, b.b.name) and b.style != "plain"],
      "stereo", "".join(stereo_report(ch, quiet=True)["atoms"].values()))
S = Scene(Style()); S.row([ch]); S.save("cholesterol.png", dpi=150); S.check()
# 7. oleanolic acid (6-6-6-6-6, oleanane) is laid on a template, the gonane's rings A-C and two more six-rings as a
#    staircase; RDKit's own layout had a 0.70 BU bond and 42 deg angles at C9. Its C17 CO2H stands outside ring E,
#    not in its middle (where a lone methyl or F still stands, as a fusion H would)
ol = from_smiles("C[C@]12CC[C@@H](C([C@@H]1CC[C@@]3([C@@H]2CC=C4[C@]3(CC[C@@]5([C@H]4CC(CC5)(C)C)C(=O)O)C)C)(C)C)O")
print("oleanolic acid: shortest bond", round(min(float(norm(b.a.xy - b.b.xy)) for b in ol.bonds if not b.free), 2),
      "stereo", "".join(stereo_report(ol, quiet=True)["atoms"].values()))
S = Scene(Style()); S.row([ol]); S.save("oleanolic.png", dpi=150); S.check()
#    The skeleton matches either end first (rings A-C and C-E look alike): ring A is the end with the angular methyls
#    (C4, C8, C10), so PubChem's glycyrrhetinic acid, written from ring E, is not drawn turned 180 deg (C3 upper right)
gs = "C[C@]12CC[C@](C[C@H]1C3=CC(=O)[C@@H]4[C@]5(CC[C@@H](C([C@@H]5CC[C@]4([C@@]3(CC2)C)C)(C)C)O)C)(C)C(=O)O"
gl = from_smiles(gs); c3 = gl[Chem.MolFromSmiles(gs).GetSubstructMatch(Chem.MolFromSmarts("[OX2H][CH1;R]C(C)C"))[1]].xy
c3 = c3 - np.mean([a.xy for a in gl.atoms], 0)
print("glycyrrhetinic acid (PubChem): C3", "lower left" if c3[0] < 0 and c3[1] < 0 else "elsewhere", np.round(c3, 1))
S = Scene(Style()); S.row([gl]); S.save("glycyrrhetinic.png", dpi=150); S.check()
# 8. camphorsultam (C10 in the sultam ring) is drawn on the bornane template, its ring closed on a regular arc
#    (RDKit's layout put C0 and C2 0.13 BU from a bond; on the template RDKit stretched the ring to 3.25 BU)
cs = from_smiles("O=S1(=O)C[C@@]23CC[C@@H](C[C@@H]2N1)C3(C)C")
print("camphorsultam: cage atoms", sum(getattr(a, "_tmpl", None) == "cage" for a in cs.atoms), "longest bond off the cage",
      round(max(float(norm(b.a.xy - b.b.xy)) for b in cs.bonds if not b.free), 2),
      "stereo", "".join(stereo_report(cs, quiet=True)["atoms"].values()))
S = Scene(Style()); S.row([cs]); S.save("camphorsultam.png", dpi=150); S.check()
# 9. ouabain's C19 hydroxymethyl: its O bends over C1, never onto a template atom (some writings put it on C11), and
#    C1's own 1b-OH then takes the side away from it at a full bond (RDKit squeezed it to 0.53 BU beside the 19-OH);
#    known limit, left to the crowding group: check() still notes the 1b-OH 60 deg off C1's exterior bisector, where
#    the 19-OH stands (the usual textbook drawing; two groups share C1's and C10's crowded corner)
ou = Chem.MolFromSmiles("C[C@@H]1[C@H]([C@H]([C@@H]([C@@H](O1)O[C@H]2C[C@H]([C@@]3([C@@H](C2)CC[C@@H]4[C@@H]3[C@@H](C[C@]5([C@@]4(CC[C@@H]5C6=CC(=O)OC6)O)C)O)CO)O)O)O)O")
for k in ("PubChem", 3):
    m = from_smiles(Chem.MolToSmiles(ou, rootedAtAtom=k) if k == 3 else Chem.MolToSmiles(ou, canonical=False))
    print(f"ouabain (writing {k}): shortest bond", round(min(float(norm(b.a.xy - b.b.xy)) for b in m.bonds if not b.free), 2),
          "closest O-O", round(min(float(norm(a.xy - b.xy)) for a in m.atoms for b in m.atoms if a is not b and "O" in a.label and "O" in b.label), 2))
S = Scene(Style()); S.row([m]); S.save("ouabain.png", dpi=150); S.check()
# 10. a 3D or 0D molfile, laid out afresh, keeps its atom aliases and contracts its SUP groups as a 2D one does (they
#     came out as R and as the groups' atoms drawn out)
import re
q = from_smiles("COC(=O)c1ccc(O[Si](C)(C)C(C)(C)C)cc1", abbrev=True)
def flat(t, mode):                                          # the file's coordinates made 3D (one z) or 0D (all zero)
    out, first = [], True
    for ln in t.splitlines():
        mm = re.match(r"^(\s*-?\d+\.\d+)(\s*-?\d+\.\d+)(\s*-?\d+\.\d+)(\s+\S.*)$", ln)
        if mm:
            x, y, z = (float(mm.group(k)) for k in (1, 2, 3))
            if mode == "3D": z, first = (0.7 if first else z), False
            else: x = y = z = 0.0
            ln = f"{x:10.4f}{y:10.4f}{z:10.4f}{mm.group(4)}"
        out.append(ln)
    return "\n".join(out)
from rdkit import rdBase
with rdBase.BlockLogs():
    got = {(k, d): sorted(a.label for a in from_molfile(flat(to_molfile(q, expand=e), d)).atoms if a.label != "C")
           for k, e in (("SUP", True), ("alias", False)) for d in ("3D", "0D")}
print("3D/0D molfiles, labels:", got)
#     A SUP group bonded to nothing (TfOH beside benzene) is set where its atoms' centre is, not on its one kept atom
from rdkit.Chem import AllChem
with rdBase.BlockLogs():
    rm = Chem.MolFromSmiles("c1ccccc1.OS(=O)(=O)C(F)(F)F"); AllChem.Compute2DCoords(rm)
    sg = Chem.CreateMolSubstanceGroup(rm, "SUP"); sg.SetProp("LABEL", "TfOH")
    for k in range(6, rm.GetNumAtoms()): sg.AddAtomWithIdx(k)
    cf = rm.GetConformer()
    for k in range(rm.GetNumAtoms()): p = cf.GetAtomPosition(k); cf.SetAtomPosition(k, (p.x, p.y, 0.3 * (k % 3)))
    tf = from_molfile(Chem.MolToMolBlock(rm))
print("3D molfile, TfOH label from the benzene centre:",
      round(float(norm(tf[6].xy - np.mean([a.xy for a in tf.atoms if a.name < 6], 0))), 2), "BU")
# 11. cyclopentadiene's Diels-Alder adducts with a ring fused at C5-C6 (maleic anhydride, N-phenylmaleimide,
#     benzoquinone; endo and exo) are drawn on the bornane's perspective, the C=C in the hashed back bridge and the fused
#     ring below, hashed when endo and wedged when exo; they were drawn flat with a hashed bridge, 36 deg at the
#     bridgeheads, and check() refused them. A plain endo ester (no fused ring) keeps RDKit's norbornane.
da = {"endo-MA": "O=C1OC(=O)[C@H]2[C@@H]1[C@H]1C=C[C@@H]2C1", "exo-MA": "O=C1OC(=O)[C@H]2[C@@H]1[C@@H]1C=C[C@H]2C1",
      "endo-NPM": "O=C1N(c2ccccc2)C(=O)[C@H]2[C@@H]1[C@H]1C=C[C@@H]2C1", "endo-BQ": "O=C1C=CC(=O)[C@H]2[C@@H]1[C@H]1C=C[C@@H]2C1",
      "endo-ester": "COC(=O)[C@@H]1C[C@H]2C=C[C@@H]1C2"}
def da_line(k, s):
    m = from_smiles(s); S = Scene(Style()); S.row([m]); ck = S.check(quiet=True)
    r = to_rdkit(m)[0]; Chem.AssignChiralTypesFromBondDirs(r); Chem.AssignStereochemistry(r, cleanIt=True, force=True)
    return (f"{k}: {''.join(stereo_report(m, quiet=True)['atoms'].values())}, wedges as the SMILES "
            f"{Chem.MolToSmiles(Chem.RemoveHs(r)) == Chem.CanonSmiles(s)}, marks {sorted(b.style for b in m.bonds if b.style in ('wedge', 'hash'))}, "
            f"check {'OK' if not ck else ck}")
for k, s in da.items(): print(da_line(k, s))
S = Scene(Style()); ms = [from_smiles(s) for s in list(da.values())[:4]]
for m, k in zip(ms, da): S.caption(m, k)
S.row(ms, gap=1.2); S.save("diels_alder.png", dpi=150); S.check()
# 12. like= a reference whose chain ends in a label (an aldehyde drawn CHO): the alcohol's O, with nothing to copy, was
#     left where RDKit folded it, back beside the chain under the phenyl; a pinned chain's end now zigzags on, parallel
#     to the bond before it (the 1.1.0 drawing, when the aldehyde was drawn C=O)
ald = from_smiles("CC(C)(C)OC(=O)N[C@@H](CC=O)c1ccccc1", abbrev=["Boc", "CHO"], align=(8, 7, 90))
alc = from_smiles("CC(C)(C)OC(=O)N[C@@H](CCO)c1ccccc1", abbrev=["Boc"], like=ald)
print("amino alcohol like= its CHO aldehyde: C-C-C-O zigzag (anti):",
      bool(np.dot(alc[11].xy - alc[10].xy, alc[9].xy - alc[8].xy) > 0.9), "; O to the phenyl's nearest atom",
      round(min(float(norm(alc[11].xy - alc[k].xy)) for k in range(12, 18)), 2), "BU")
S = Scene(Style()); S.row([ald, S.arrow(), alc]); S.save("amino_alcohol_like.png", dpi=150); S.check()
