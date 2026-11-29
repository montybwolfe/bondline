# Text and labels, second round: a formula holding a ligand name the text units do not know ([RuCl2(p-cymene)]2,
# Rh2(esp)2, Pd(TFA)2) is typeset round it, the name kept as typed (an o-, m-, p- italic); a colon after a solvent or
# reagent abbreviation (THF:, DMF:, MeOH:, DBU:) stays a colon, not a lone pair (NHC:, Et3N: keep their dots);
# stereodescriptors (RS)-, (2RS,3SR)-, (E/Z)-, (aR)-, (Ra,S)-, (Rp)-, (P)-, (M)- are italic and keep their hyphen (never
# a charge), bare E-, Z-, R-, E/Z- before a stereo word (E-alkene, E/Z-isomers) are italic as S- already was; suspended
# hyphens before a separate noun (C- vs O- attack, cis- or trans- isomer) are prefixes, while F- or Cl- ions keep their
# charges. Labels: S and P oxo groups typed leftwards (PhSO2CH2, (EtO)2PO, (EtO)2P(O)CH2, (EtO)2P(O)) and NCCH2 export
# as their atoms (Me2SO, with no valence left for its bond, is not re-anchored); Unicode alkyl prefixes (ᵗBu, ⁱPr) are
# tBu, iPr, and label_units()/label_mol() read Unicode as Atom.label does; an isotope label hit by its bond from the
# superscript's side gets check() advice that fits it; a sideways NH label's charge stays out of the notch behind it
# (and a label with bonds on one side only, CC[NH3+], keeps its usual place); an S, P or Se oxo typed leftwards (Ph2PO,
# PhSO, MeSeO, (CF3CH2O)2P(O)) draws as an oxo on either side of its bond (P(O)Ph2, Ph2(O)P), never as an ester.
from bondline import *
from bondline import _typo, LPCH

t = lambda *ss: " | ".join(_typo(x, chem=True).replace(LPCH, "[lp]") for x in ss)

print("== text: formulas round an unknown ligand name, lone-pair colons, stereodescriptors, suspended hyphens")
print("ligands:", t("[RuCl2(p-cymene)]2", "Rh2(esp)2", "Pd(TFA)2", "Rh2(S-DOSP)4", "compound (IV)", "(TFA)"))
print("colons:", t("THF:", "then DMF:", "in MeOH:", "EtOAc:", "PhMe:", "CDCl3:", "DBU:", "Et3N:", ":NEt3", "B:", "Nu:−", "NHC:"))
print("descriptors:", t("(RS)-ibuprofen", "(RS)- and (SR)-", "(E/Z)-mixture", "(aR)-BINOL", "(Rp)-", "(P)-helicene", "(M)-",
                        "(4aR,8aS)-", "(R*,S*)-", "(2RS,3SR)-", "(Ra,S)-"))
print("bare prefixes:", t("E-alkene", "Z-enolate", "R-enantiomer", "R-group", "E- and Z-isomers", "R- and S-configured", "E/Z-isomers"))
print("suspended:", t("C- vs O- attack", "N-, O- and S- attack", "cis- or trans- isomer", "F- or Cl- ions", "EtO- vs t-BuO-"))
S = Scene(Style())
S.row([from_smiles("C=CC(=O)C"), S.arrow(above=["[RuCl2(p-cymene)]2, Rh2(esp)2", "Pd(TFA)2, THF:"],
                                         below=["(RS)-, (aR)-, (M)-; E-alkene", "C- vs O- attack"]),
       from_smiles("CCC(=O)C")])
print(S.save("text.png", dpi=300)); S.check()

print("== labels: S and P oxo groups and NC typed leftwards are read, stored anchor-first and exported as their atoms")
from bondline import _anchor, label_mol
from rdkit import Chem
def read(lab):
    st = _anchor(lab)[0]; r = label_mol(st, 1); return f"{lab} {st} {Chem.MolToSmiles(r) if r is not None else '*'}"
print(" | ".join(read(l) for l in ("PhSO2CH2", "(EtO)2PO", "(EtO)2P(O)CH2", "(EtO)2P(O)", "PhS(O)CH2", "Ph2PO", "NCCH2", "MeSO3", "Me2SO", "NCO")))

print("== labels: Unicode prefixes (ᵗBu, ⁱPr) are the alkyl prefixes; label_units() and label_mol() read Unicode as the label does")
def mol(lab):
    r = label_mol(lab); return Chem.MolToSmiles(r) if r is not None else "*"
m = Mol(); print("label:", " ".join(m.atom(l, (0, 0)).label for l in ("ᵗBu", "OᵗBu", "SiⁱPr3", "CO₂ⁿBu")),
                "| units:", label_units("CO₂Me"), label_units("ᵗBu"), "| mol:", mol("CO₂Me"), mol("OᵗBu"), mol("CH₂CH₃"), mol("ᵗBu"))

print("== labels: an isotope label bonded from its superscript's side: check() says to bring the bond in from the right or below")
S = Scene(Style()); ms = []
for lab, y in (("^{18}O", 0.5), ("^{18}O", -0.5)):          # (the bond from the upper left runs into the 18; from the lower left not)
    m = Mol(); a = m.atom("C", (0, 0)); b = m.atom("C", (0.866, y)); m.bond(a, b); m.bond(b, m.atom(lab, (1.732, 0))); ms.append(m)
S.row(ms, gap=1.2); print(S.save("isotope.png", dpi=300))
print("\n".join(i[:i.index("(stub)") + 6] + " | " + ("mass number" in i and "advice for isotopes" or "other advice")
                for i in S.check(quiet=True) if "stub" in i) or "no stub")

print("== charges: a sideways NH label's charge sits by its N, not in the notch between the bonds behind it")
S = Scene(Style())
imn = from_smiles("[H]/C(c1ccccc1)=[NH+]\\c1ccccc1", explicit_h=True, align=(1, 8, 60)); n = imn[8]
m = Mol(); r = m.ring(6, rot=0, labels={0: "NMe"}, kekule=True); r[0].charge = 1
h = Mol(); c = h.atom("C", (-0.866, -0.5)); n2 = h.atom("NH2", (0, 0)); h.bond(c, n2); h.bond(n2, h.atom("OH", (0, 1))); n2.charge = 1
e = from_smiles("CC[NH3+]"); n3 = next(a for a in e.atoms if a.charge)    # (bonds on one side only)
S.row([imn, m, h, e], gap=1.2); print(S.save("charges.png", dpi=300)); S.check()     # (NH2: bonds up and lower left, a wide notch)
print(f"iminium {n.label} reads {n._dir}: charge at {n._chg[2]} deg | ring NMe reads {r[0]._dir}: charge at {r[0]._chg[2]} deg"
      f" | NH2 reads {n2._dir}: charge at {n2._chg[2]} deg | NH3 reads {n3._dir}: charge at {n3._chg[2]} deg")

print("== labels: an S, P or Se oxo typed leftwards reads as an oxo both ways, never as an ester (Ph2PO: P(O)Ph2 / Ph2(O)P)")
def side(lab, ang):                     # the label as drawn on a bond from the left (ang 30) or from the right (210)
    m = Mol(); c = m.atom("C", (0, 0)); a = m.attach(c, ang, lab); S._prep_mol(m)
    return "".join(t for x, t in sorted((x, t) for g in a._g for t, x, y, sz, it, bd in g["runs"]))
S = Scene(Style())
print(" | ".join(f"{l} {side(l, 30)} {side(l, 210)}" for l in ("Me2PO", "Ph2PO", "(EtO)2PO", "(EtO)2P(O)", "PhSO", "MeSeO", "(CF3CH2O)2P(O)", "Ph2P(O)", "MeSO2", "PhS(O)2")))
