# Audit of check()'s second set of chemistry rules and the open-a label fixes. False alarms on correct figures: a
# chlorination with NCS (and other acronyms that read as element strings: TBHP, CDI, CSI), cycle stations with aqua,
# ammine, thioether and ether donors (OH2 read as OH), a CO drawn as atoms (M-C≡O read as an X ligand), an alkene drawn
# with two lines to the metal and its C=C kept, a trans-diaxial E2 on a chair turned with rotate(). Misses still
# caught: the wrong halogen, Pd(II) with three X ligands, an equatorial leaving group on a turned chair. Labels: a
# chain label led by (CH2)_3 (subscript markup) is bonded at its first CH2, as (CH2)3OH is.
# S.override() takes a cycle or a profile.
from bondline import *
from bondline._chem import to_rdkit
from rdkit import Chem

def report(S, name):
    S.save("x.png"); S.check(quiet=True)
    print(f"== {name}: " + (", ".join(f"{f['severity']}" for f in S.findings) or "none"))
    for f in S.findings: print("  ", f["text"])

for smi0, rg, smi1 in (("COc1ccccc1", "NCS", "COc1ccc(Cl)cc1"), ("OC(=O)c1ccccc1", "CDI", "O=C(n1ccnc1)c1ccccc1"),
                       ("CCc1ccccc1", "TBHP, CuI", "CC(=O)c1ccccc1"), ("C=CC", "CSI", "O=C1NCC1C"),
                       ("c1ccccc1", "Cl_2, AlCl_3", "Brc1ccccc1"), ("c1ccccc1", "Cl_2", "Brc1ccc(C#N)cc1")):
    S = Scene(Style()); S.row([from_smiles(smi0), S.arrow(above=rg), from_smiles(smi1)]); report(S, f"scheme with {rg}")

def station(label, **kw):
    m = Mol(); p = m.atom(label, (0, 0)); m.ligate(p, "sqpl", **kw); return m
S0 = Scene(Style())                                # (station counts read directly: metal, electrons, ox state, written)
for lig in ("OH2", "NH3", "SMe2", "OEt2", "PPh3", "OMe", "Cl"):
    print(f"Pd(II) station, Ph, Br, PPh3 and {lig}: {S0._metal_count(station('Pd^{II}', N=lig, S='PPh3', W='Ph', E='Br'))}")
for o, el in ((3, "O"), (3, "N"), (3, "C")):       # M-C≡O (L) against M-C≡N (cyanide) and M-C≡C (alkynyl), both X
    m = Mol(); rh = m.atom("Pd^{II}", (0, 0)); m.ligate(rh, "sqpl", N="PPh3", S="Ph", W="Br"); c = m.attach(rh, 0, "C")
    m.find(c, m.attach(c, 0, el)).order = o; print(f"Pd(II) with M-C≡{el} drawn as atoms: {S0._metal_count(m)}")
m = Mol(); pd = m.atom("Pd^0", (0, 0)); m.ligate(pd, "sqpl", N="PPh3", S="PPh3")
a1 = m.atom("C", (1.2, 0.5)); a2 = m.atom("C", (1.2, -0.5)); m.bond(a1, a2, 2); m.bond(pd, a1); m.bond(pd, a2)
print(f"Pd(0) with an alkene drawn by two lines: {S0._metal_count(m)}")
S = Scene(Style()); S.cycle([(station("Pd^0", N="PPh3", S="PPh3"), 90), (station("Pd^{0}", N="OH2", S="Cl", W="Cl"), -30)])
report(S, "cycle: Pd(0) written, two Cl and OH2")

def ethoxide(m, h):
    e = Mol(); o = e.atom("O", (0, 0)); o.charge = -1; e.attach(o, 0, "Et"); m.merge(e)
    m.dock(o, h, ang(h.xy - m.nbrs(h)[0].xy), 2.0); return o
for rot, ax in ((0, True), (90, True), (30, True), (30, False)):   # (the E2 rule read directly: no layout needed)
    S = Scene(Style()); m = Mol(); at, axd, eqd = m.chair()
    h = m.attach(at[1], axd[1], "H"); br = m.attach(at[2], axd[2] if ax else eqd[2], "Br"); m.rotate(rot)
    o = ethoxide(m, h); S.curly(o.lp(), h); S.curly((at[1], h), (at[1], at[2])); S.curly((at[2], br), br)
    got = []; S._geometry(S.curlies, [], "chair", lambda sev, txt, *a: got.append(f"{sev}: {txt}"))
    print(f"E2 on a chair turned {rot} deg, Br {'axial' if ax else 'equatorial'}: {got or 'none'}")

for lab in ("(CH2)3OH", "(CH2)_3OH", "(CH_2)_{3}OH"):
    m = from_smiles("c1ccccc1"); m.attach(m.atoms[0], 180, lab); m.attach(m.atoms[3], 0, lab)
    print(f"{lab}: stored {[a.label for a in m.atoms if a.drawn]}, exports {Chem.MolToSmiles(to_rdkit(m)[0])}")
S = Scene(Style()); S.row([m]); S.save("chains.png", dpi=300)

# override(c) with what cycle() or profile() returned silences that cycle's or profile's findings (stations as text
# have no Mol to name); a scheme on the same figure is still checked
S = Scene(Style()); c = S.cycle([("L_{2}Pd^{0}", 90), ("L_{2}Pd^{II}(Ph)Br", -30)])
S.branch(c, 0, "PhBr", kind="in"); S.branch(c, 1, "PhCl", kind="out"); S.override(c)
S.row([from_smiles("c1ccccc1"), S.arrow(above="Cl_2, AlCl_3"), from_smiles("Brc1ccccc1")], y=-8)
report(S, "cycle overridden, scheme kept"); print("silenced:", S._silenced)
S = Scene(Style()); pf = S.profile([("A", 0), ("TS", -5, "ts"), ("B", -10)]); S.override(pf)
report(S, "profile with a submerged TS, overridden"); print("silenced:", S._silenced)

# a protonated amine before an anion is a cation too: the anion's minus is raised (Et3NH+ −OAc as Na+ −OEt); a loss stays
from bondline._text import _chemtext
for t in ("Et3NH+ −OAc", "NH4+ −OAc", "R3NH+ −O2CR", "Bu4N+ −F", "H3O+ −CO2", "Et3N, −HCl"):
    print(f"  {t!r} -> {_chemtext(t)}")
for t in ("SN2'", "(SN2')", "SN1' or SN2"):                # (a prime, as R′, not an apostrophe)
    print(f"  {t!r} -> {_chemtext(t)}")
