# A wedge or hash at a centre with four drawn bonds stands in an open sector, never within 15 deg of straight on from
# another bond there (IUPAC 2006 ST-1.1: the centre would read as a plus sign). RDKit spreads a ring atom's two
# exocyclic groups evenly, which leaves them 12 deg off a cyclopentane's ring bonds and on a cyclobutane's: the free
# branches are turned (as a whole, in their order) by the least that clears every mark, or the mark goes onto the
# branch that can turn. A fusion's mark (three ring bonds) stays straight out of the notch, the steroid convention.
# 1. ergotamine (PubChem CID 8223): the oxazolidinone's C2' Me (its NH leads to the templated ergoline, which stays);
#    cefoxitin (CID 441199): C7's NH and OMe on the beta-lactam, a plus before; hydrocortisone (CID 5754): C17's OH and
#    side chain. Each: stereo = CIP, the nearest any mark comes to
#    straight on (deg), check()
# 2. a cis-1,2-disubstituted cyclobutane with its H's written (each centre's H and chain a gem pair on the square ring,
#    both marked: a plus before) and isavuconazonium (CID 6918606): its tertiary OH, turned off a label, no longer
#    swung onto a line with the C-CH2 bond (_relieve_labels)
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
def parse(smi):                                             # as from_smiles(explicit_h=True) reads it: [H] kept
    ps = Chem.SmilesParserParams(); ps.removeHs = False; return Chem.MolFromSmiles(smi, ps)
def cip(smi):
    r = parse(smi); rdCIPLabeler.AssignCIPLabels(r)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
def nearest(m, smi):                                        # the least any mark is off straight on from another bond at
    r = parse(smi); best = 180.0                            # its centre (four drawn bonds; a fusion's
    for c in m.atoms:                                       # notch mark left out)
        bs = [b for b in m.bonds if c in (b.a, b.b)]
        if len(bs) != 4: continue
        for s in (b for b in bs if b.style in ("wedge", "hash") and b.a is c):
            if s.b.name >= r.GetNumAtoms() or sum(b.IsInRing() for b in r.GetAtomWithIdx(c.name).GetBonds()) == 3 \
                    and not r.GetBondBetweenAtoms(c.name, s.b.name).IsInRing(): continue
            for b in bs:
                if b is s: continue
                x = b.b if b.a is c else b.a; d = abs(adiff(ang(x.xy - c.xy), ang(s.b.xy - c.xy)))
                best = min(best, 180 - d, d)
    return round(best, 1)

D = (("ergotamine", "C[C@@]1(C(=O)N2[C@H](C(=O)N3CCC[C@H]3[C@@]2(O1)O)CC4=CC=CC=C4)NC(=O)[C@H]5CN([C@@H]6CC7=CNC8=CC=CC(=C78)"
                    "C6=C5)C"),
     ("cefoxitin", "CO[C@@]1([C@@H]2N(C1=O)C(=C(CS2)COC(=O)N)C(=O)O)NC(=O)CC3=CC=CS3"),
     ("hydrocortisone", "C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@H]2[C@H](C[C@]4([C@H]3CC[C@@]4(C(=O)CO)O)C)O"))
ms = []
for name, smi in D:
    m = from_smiles(smi); ms.append(m)
    ok = {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()} == cip(smi)
    assert ok and nearest(m, smi) > 15
    print(name, "stereo = CIP:", ok, "| nearest straight on:", nearest(m, smi))
S = Scene(Style()); S.row(ms, gap=1.2)
print(S.save("quaternary_wedge.png", dpi=300)); S.check()

ms = []
for name, smi in (("cyclobutane", "[H][C@@]1(CCC#N)CC[C@]1([H])CCC#N"),):
    m = from_smiles(smi, explicit_h=True); ms.append(m)
    ok = {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()} == cip(smi)
    assert ok and nearest(m, smi) > 15
    print(name, "stereo = CIP:", ok, "| nearest straight on:", nearest(m, smi))
isa = ("C[C@@H](C1=NC(=CS1)C2=CC=C(C=C2)C#N)[C@](CN3C=[N+](C=N3)C(C)OC(=O)N(C)C4=C(C=CC=N4)COC(=O)CNC)(C5=C(C=CC(=C5)F)F)"
       "O")
m = from_smiles(isa); ms.append(m)
ok = {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()} == cip(isa)
assert ok and nearest(m, isa) > 15
print("isavuconazonium stereo = CIP:", ok, "| nearest straight on:", nearest(m, isa))
S = Scene(Style()); S.row(ms, gap=1.5); print(S.save("quaternary_wedge_small.png", dpi=300)); S.check()
