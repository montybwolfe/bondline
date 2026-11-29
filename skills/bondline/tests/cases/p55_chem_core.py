# Lone atoms and small species (the 1.1.x audit's chem-core group): a carbon with no bonds drawn as its formula
# (methane, the methyl cation, anion and radical from SMILES, a methyl that release() lets go), carbenes and
# nitrenes from SMILES with their pair of non-bonding electrons, tidy() on conjugate acids, stereo_report() on
# unassigned stereocentres, check()'s text-vs-bond rule for a plain charge, label elements, isotope H in formula(),
# from_smiles contractions and GROUPS. One line per fix, which changes if the fix is undone.
from bondline import *

print("== a carbon with no bonds is drawn as CH4, CH3 (charge, radical), CH2 (carbene)")
S = Scene(Style())
ms = [from_smiles(s) for s in ["C", "[CH3+]", "[CH3-]", "[CH3]", "[CH2]", "C.O"]]
m = from_smiles("CC(=O)OC"); n = m.copy(); me = n.release(n[4], n[3]); me[4].charge = 1; n[3].charge = -1
print("release() labels the methyl it lets go, before any drawing:", [a.label for a in me.atoms])
n2 = m.copy(); n2.unbond(n2[4], n2[3]); me2 = n2.split(n2[4]); me2[4].charge = 1; n2[3].charge = -1   # unbond + split
S.row(ms, y=0); S.row([n, "+", me, n2, "+", me2], y=-2.5); S.save("lone_carbon.png")
print("labels:", [[a.label for a in x.atoms] for x in ms + [me, me2]], "| drawn:", all(a.drawn for x in ms + [me, me2] for a in x.atoms))
S.check()
S = Scene(Style()); S.row([from_smiles("C")]); print("methane alone saves:", S.save("methane.png") is not None)

print("== carbenes and nitrenes from SMILES: a pair of dots, not a one-electron radical")
S = Scene(Style()); cb = [from_smiles(s) for s in ["C[C]C", "Cl[C]Cl", "c1ccccc1[N]", "C[CH2]", "[CH-]", "[C]"]]
S.row(cb); S.save("carbene_nitrene.png")
print([[(a.label, len(a.lps), a.radical, a.drawn) for a in x.atoms if a.lps or a.radical] for x in cb])   # ([CH-]: two pairs)
S.check()
from rdkit import Chem       # their electrons survive export (they were once filled with H: [CH2] read as methane, PhN as aniline)
print("to_rdkit():", [Chem.MolToSmiles(to_rdkit(from_smiles(s))[0]) for s in ("C[C]C", "[CH2]", "c1ccccc1[N]", "[CH-]", "ClC(Cl)=[C]")],
      "| a nitrenium N+ has one pair:", len(from_smiles("C[N+]C")[1].lps), Chem.MolToSmiles(to_rdkit(from_smiles("C[N+]C"))[0]))

print("== tidy() folds the H of a conjugate acid into its label (EtOH, Et3NH+), and never into a counted anchor (N3)")
out = []
for lab, q in [("EtO", 0), ("tBuO", 0), ("Et3N", 1), ("iPr2NEt", 1), ("N3", 0)]:
    m = Mol(); o = m.atom(lab, (0, 0)); m.attach(o, 0, "H"); o.charge = q; m.tidy(); out.append([a._typed for a in m.atoms])
print("tidy:", out)
m = Mol(); x = m.atom("N3H", (0, 0)); m.attach(x, 180, "C"); m.unfold(x); print("unfold N3H keeps the azide:", x.label)
m = Mol(); x = m.atom("N3", (0, 0)); m.attach(x, 0, "H"); c = m.attach(x, 180, "C"); d = m.attach(c, 120, "C")
S = Scene(Style()); S.curly((c, d), d); S.row([m]); S.save("n3h.png", dpi=100)
print("check() on an N3-H (no note asking to fold it):", end=" "); S.check()   # notes are printed, not returned

print("== stereo_report() lists a stereocentre drawn with no wedge as unspecified")
stereo_report(from_smiles("CC(Br)CC")); stereo_report(from_smiles("C[C@H](Br)C(O)C")); stereo_report(from_smiles("CC(C)Br"))
print("unspecified:", stereo_report(from_smiles("C[C@H](Br)C(O)C"), quiet=True)["unspecified"], "| a bridgehead N is not:", stereo_report(from_smiles("C1CN2CCC1CC2"), quiet=True).get("unspecified"))
print("an aziridine N is not, an R4N+ is:", [stereo_report(from_smiles(s), quiet=True).get("unspecified") for s in ("CN1CC1C", "C[N+](CC)(CCC)c1ccccc1", "C[NH+](CC)CCC")])

print("== check() judges a plain charge on a bare carbon by its ink, not its box")
for ch, at in ((1, None), (-1, None), (1, 90)):
    m = Mol(); c = m.atom("C", (0, 0)); m.attach(c, 90); m.attach(c, 210); m.attach(c, 330); c.charge = ch; c.charge_at = at
    if ch < 0: c.lp()
    S = Scene(Style(charge="plain")); S.row([m]); S.save(f"plain_charge_{ch}_{at}.png", dpi=100)
    print("charge", ch, "at", at, ":", [x for x in S.check(quiet=True) if "runs into bond" in x])

print("== isotope H written ^{2}H / ^{3}H counts as D / T in formula()")
print({lab: hill(label_formula(lab)) for lab in ["^{2}H", "^{3}H", "O^{2}H", "^{2}H2O", "CH2^{13}CH3"]})
iso = {}                     # a typed mass number exports as the isotope it draws (13CH3, 18OH, 15NH2), not as an unread label
for lab in ("13CH3", "18OH", "15NH2", "^{13}CH3"):
    m = Mol(); m.attach(m.atom("C", (0, 0)), 0, lab); iso[lab] = Chem.MolToSmiles(to_rdkit(m)[0])
print("to_rdkit():", iso)

print("== GROUPS: formula() counts the abbreviations labels draw (Cp*, NHCs, Ns, Nf, Phth, Dec, Mes ...)")
print({g: hill(label_formula(g)) for g in "Cp Cp* IMes SIMes IPr SIPr Ns Nf PhthN Dec Mes Tol Tr Ad Fmoc SEM".split()})
m = Mol(); p = m.atom("Phth", (0, 0)); m.attach(p, 0, "NH2"); m.attach(p, 180, "NH2")    # phthalamide: Phth takes two bonds
S = Scene(Style()); S.row([m]); S.save("phth_two_bonds.png", dpi=100); print("Phth(NH2)2:", [x for x in S.check(quiet=True) if "one-bond" in x])

print("== from_smiles abbrev=: CHO, COOH and a ring N-Boc (drawn leftwards as OHC, HOOC, BocN)")
S = Scene(Style())
ms = [from_smiles("O=CCc1ccccc1", abbrev=["CHO"]), from_smiles("CCC(=O)O", abbrev=["COOH"]),
      from_smiles("C1CCN(C(=O)OC(C)(C)C)CC1", abbrev=["NBoc", "Boc"], rotate=180)]
S.row(ms); S.save("abbrev_cho_cooh_nboc.png")
print([[a.label for a in m.atoms if a.drawn] for m in ms], [hill(formula(m)[0]) for m in ms]); S.check()
