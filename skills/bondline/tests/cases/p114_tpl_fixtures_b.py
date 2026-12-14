# Template fixtures, round b (1.2.0 clean-up): findings of the automated run over PubChem's members
# (bondline/tests/data/templates/<family>.tsv) on the strychnos, lupane, cephem, taxane and tropane templates.
# 1. a mark at a template stereocentre went onto a neighbour the SMILES leaves unassigned (PubChem's 2-substituted
#    strychnidinones, CID 167851; hopane-29-acetate's C22, CID 441680; OA 6129D's C8 side chain, CID 134990): it reads
#    as that centre's (geomcheck "ambiguous wedge"). On these templates an unassigned centre counts as a stereocentre,
#    so the mark goes to another bond
# 2. a lone group on a perspective template's atom with three template bonds came from RDKit's layout: calystegine
#    B2's 1-OH (CID 124434) 23 deg from a ring bond, its hash then ambiguous; a taxicin's 1-OH (CID 5315909) inside
#    ring A; baccatin I's spiro 4,20-epoxide (CID 197460) a 1.25/1.66 BU triangle. On the tropanes and the taxane it
#    now stands in the middle of the atom's widest gap (a spiro three-ring as a 1 BU triangle there)
# 3. a baccatin with no 1-O (1-dehydroxybaccatin VI, CID 3081235) fell to the bare taxane template, its 4-OAc laid
#    across the 2-OBz: a baccatin_1h template draws it as the baccatins
from bondline import *
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
import io, contextlib
from bondline._smiles import _template_map
def cip(smi):
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
def got(m):
    return {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
def onto_unassigned(m, smi):                              # marks whose far end is a centre the SMILES leaves unassigned
    r = Chem.MolFromSmiles(smi)
    unk = {k for k, c in Chem.FindMolChiralCenters(r, includeUnassigned=True, useLegacyImplementation=False) if c == "?"}
    return sum(b.style in ("wedge", "hash") and bool({b.a.name, b.b.name} & unk) for b in m.bonds)
def lengths(m):
    L = [norm(b.b.xy - b.a.xy) for b in m.bonds]; return f"{min(L):.2f}-{max(L):.2f} BU"
def issues(S):
    with contextlib.redirect_stdout(io.StringIO()): return len(S.check(quiet=True))

mk = {"2-hydroxystrychnidin-10-one": "C1CN2CC3=CCO[C@H]4CC(=O)N5[C@H]6[C@H]4[C@H]3C[C@H]2C61C7=C5C=CC(=C7)O",
      "hopane-29-acetate": "CC(COC(=O)C)[C@H]1CC[C@]2([C@H]1CC[C@@]3([C@@H]2CC[C@H]4[C@]3(CC[C@@H]5[C@@]4(CCCC5(C)C)C)C)C)C",
      "OA 6129D": "CC([C@@H]1[C@H]2C[C@@H]([C@@H](N2C1=O)C(=O)O)SCCNC(=O)CCNC(=O)[C@H](C(C)(C)CO)O)O"}
ms = []
for name, smi in mk.items():
    m = from_smiles(smi); ms.append(m); S = Scene(Style()); S.add(m)
    print(name, _template_map(Chem.MolFromSmiles(smi))[2], "stereo = CIP:", got(m) == cip(smi),
          "| marks onto an unassigned centre:", onto_unassigned(m, smi), "| check():", issues(S))
S = Scene(Style()); S.row(ms[:2], gap=1.5); print(S.save("unassigned.png", dpi=300)); S.check()

gp = {"calystegine B2": "C1C[C@]2([C@H]([C@@H]([C@H]([C@@H]1N2)O)O)O)O",
      "calystegine A3": "C1C[C@]2([C@H]([C@@H](C[C@@H]1N2)O)O)O",
      "taxicin triacetate": "CC1=C2[C@H]([C@@H]([C@@]3(CC[C@@H](C(=C)[C@H]3[C@@H]([C@@](C2(C)C)(CC1=O)O)OC(=O)C)OC(=O)/C=C/C4=CC=CC=C4)C)OC(=O)C)OC(=O)C",
      "1-hydroxy-7,9-dideacetylbaccatin I": "CC1=C2[C@H]([C@@H]([C@@]3([C@H](C[C@@H](C4([C@H]3[C@@H]([C@@](C2(C)C)(C[C@@H]1OC(=O)C)O)OC(=O)C)CO4)OC(=O)C)O)C)O)OC(=O)C",
      "1-dehydroxybaccatin VI": "CC1=C2[C@H]([C@@H]([C@@]3([C@H](C[C@@H]4[C@]([C@H]3[C@@H]([C@@H](C2(C)C)C[C@@H]1OC(=O)C)OC(=O)C5=CC=CC=C5)(CO4)OC(=O)C)OC(=O)C)C)OC(=O)C)OC(=O)C"}
ms = []
for name, smi in gp.items():
    m = from_smiles(smi); ms.append(m); S = Scene(Style()); S.add(m)
    print(name, _template_map(Chem.MolFromSmiles(smi))[2], "stereo = CIP:", got(m) == cip(smi), "|", lengths(m),
          "| check():", issues(S))
S = Scene(Style()); S.row(ms[:2], gap=1.5); print(S.save("calystegines.png", dpi=300)); S.check()
S = Scene(Style()); S.add(ms[3]); print(S.save("baccatin_epoxide.png", dpi=300)); S.check()
