# Template library audit (1.2.0 clean-up): salts, bridged look-alikes, lupanes.
# 1. a 2:1 salt (morphine sulfate, CID 16051935; atropine sulfate, CID 60196398) took the template on its first copy
#    only: the second came out of RDKit's layout round fixed atoms with 0.5-1.9 BU bonds. Each fragment that holds the
#    skeleton now takes it, and a templated molecule's fragments are set side by side, 2 BU apart (codeine phosphate,
#    CID 5359227: the acid stood over C9 and took away its fusion H; cocaine hydrochloride, CID 656832: HCl 1.4 BU from
#    an O, a check() finding)
# 2. a template matched where another ring bridges three of its ring atoms through atoms of its own: aldrin (CID
#    12310947) on norbornane5, its second norbornane squashed, two stereocentres lost; ergosterol peroxide (CID 5351516)
#    on the gonane, its O-O over ring B. They now take RDKit's layout. A ring adding only a bond (tricyclene, CID 79035;
#    a 3,5-cyclosteroid, CID 102344) keeps the template
# 3. lupanes and hopanes (betulinic acid CID 64971, lupeol CID 259846, hopane CID 10115) matched the gonane on rings
#    B-E, ring A hanging off and the beta face drawn hashed; a "lupane" template (the oleanane's stair, ring E a
#    pentagon) now draws them as textbooks do, the 28-methyl out of the five-ring and hopane's 28-methyl in the middle
#    of its gap (it stood 48 deg from a ring bond)
# 4. larotaxel (CID 6918260: C19 closes a 7,8-cyclopropane) lost the baccatin template, as a template's methyl may not be
#    a ring atom, and came out of RDKit's layout upside down, HO on an O. An end atom in a three-ring is allowed, set at
#    the apex of a 1 BU triangle on its template bond
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
from bondline._smiles import _template_map
def cip(smi):
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
def got(m):
    return {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
def tpl(smi):
    t = _template_map(Chem.MolFromSmiles(smi)); return t and (t[2], len(t[3]))
def lengths(m):
    L = [norm(b.b.xy - b.a.xy) for b in m.bonds]; return f"{min(L):.2f}-{max(L):.2f} BU"

mor = "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O"
salts = {"morphine sulfate": f"{mor}.{mor}.OS(=O)(=O)O",
         "codeine phosphate": "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)OC)O[C@H]3[C@H](C=C4)O.OP(=O)(O)O",
         "cocaine hydrochloride": "CN1[C@H]2CC[C@@H]1[C@H]([C@H](C2)OC(=O)C3=CC=CC=C3)C(=O)OC.Cl"}
ms = []
for name, smi in salts.items():
    m = from_smiles(smi); ms.append(m)
    print(name, tpl(smi), "stereo = CIP:", got(m) == cip(smi), "|", lengths(m), "| fusion H:",
          sum(a.label == "H" for a in m.atoms), "| cage atoms:", sum(getattr(a, "_tmpl", None) == "cage" for a in m.atoms))
S = Scene(Style()); S.row(ms, gap=1.5); print(S.save("salts.png", dpi=300)); S.check()

br = {"aldrin": "C1[C@@H]2C=C[C@H]1[C@H]3[C@@H]2[C@]4(C(=C([C@@]3(C4(Cl)Cl)Cl)Cl)Cl)Cl",
      "ergosterol peroxide": "C[C@H](/C=C/[C@H](C)C(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@]24C=C[C@@]5([C@@]3(CC[C@@H](C5)O)C)OO4)C",
      "tricyclene": "CC1(C2CC3C1(C3C2)C)C",
      "i-cholesteryl methyl ether": "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2C[C@H]([C@@]45[C@@]3(CC[C@@H]4C5)C)OC)C"}
for name, smi in br.items():
    print(name, "template:", tpl(smi))
m = from_smiles(br["aldrin"]); print("aldrin stereo = CIP:", got(m) == cip(br["aldrin"]))

lup = {"betulinic acid": "CC(=C)[C@@H]1CC[C@]2([C@H]1[C@H]3CC[C@@H]4[C@]5(CC[C@@H](C([C@@H]5CC[C@]4([C@@]3(CC2)C)C)(C)C)O)C)C(=O)O",
       "lupeol": "CC(=C)[C@@H]1CC[C@]2([C@H]1[C@H]3CC[C@@H]4[C@]5(CC[C@@H](C([C@@H]5CC[C@]4([C@@]3(CC2)C)C)(C)C)O)C)C",
       "hopane": "CC(C)[C@H]1CC[C@]2([C@H]1CC[C@@]3([C@@H]2CC[C@H]4[C@]3(CC[C@@H]5[C@@]4(CCCC5(C)C)C)C)C)C"}
print("betulinic acid template:", tpl(lup.pop("betulinic acid")))
ms = []
for name, smi in lup.items():
    m = from_smiles(smi); ms.append(m); t = _template_map(Chem.MolFromSmiles(smi))
    sp = min(min(abs(adiff(ang(x.xy - c.xy), ang(y.xy - c.xy))) for x in m.nbrs(c) for y in m.nbrs(c) if x is not y)
             for c in (m[i] for i in t[0]) if len(m.nbrs(c)) == 4)
    print(name, tpl(smi), "stereo = CIP:", got(m) == cip(smi), "| narrowest angle at a template atom:", round(float(sp)))
lar = "CC1=C2[C@H](C(=O)[C@]34C[C@H]3C[C@@H]5[C@]([C@H]4[C@@H]([C@@](C2(C)C)(C[C@@H]1OC(=O)[C@@H]([C@H](C6=CC=CC=C6)NC(=O)OC(C)(C)C)O)O)OC(=O)C7=CC=CC=C7)(CO5)OC(=O)C)OC(=O)C"
m = from_smiles(lar); ms.append(m)
print("larotaxel", tpl(lar), "stereo = CIP:", got(m) == cip(lar), "| C19 bonds", sorted(round(float(norm(x.xy - m[7].xy)), 2) for x in m.nbrs(m[7])))
S = Scene(Style()); S.row(ms, gap=1.5); print(S.save("lupanes.png", dpi=300)); S.check()
