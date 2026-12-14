# Sweep 2 layout (1.2.0, s2-layout: bondline/tests/data/named/drugs.tsv, tools/geomcheck_templates.py --set named).
# 1. uneven bonds in a one-ring or acyclic molecule now ask RDKit's own layout (and its seeded samples) for a second
#    opinion, as a ring system's did: methyl 1-methyl-2-oxocyclohexanecarboxylate's C=O (0.79 BU), methadone (0.81)
# 2. where the whole molecule lays out uneven, a contracted group is laid out as its label (its first shell standing for
#    the label's room), not with its own undrawn atoms: a benzyl TIPS ether's O-CH2 (1.05 BU), nifedipine's ester C=O
#    (0.53 BU); and "auto" then writes a phosphine's PPh2, PCy2, PtBu2 as a label (BINAP, XPhos, Xantphos), never two
#    of PPh3's three; abbrev=["PPh2"] asks for it
# 3. a bond in no ring that the layout left stretched or squashed is set back to 1 BU, its smaller side moved along it,
#    where that crowds nothing (BINAP's 1,1'-bond 1.49 BU with PPh2 labels)
# 4. a 7-azanorbornane (epibatidine) takes the bornane's perspective, its NH on top, not inside the hexagon on two bonds
# 5. a sampled layout taken for uneven bonds alone must be even: cannabidiol keeps CoordGen's (a less uneven sample put
#    its HO against the isopropenyl's =CH2)
# 6. a terminal label still on a bond's white: that bond's branch mirrored at an open-chain centre (pregabalin's
#    isobutyl methyl under its H2N), the stereo kept
# 7. four six-rings in a row (tetracyclines, anthracyclines) take a straight naphthacene template (doxycycline's rings
#    were bent; its 12-OH and 12a-OH labels still meet: OPEN)
from bondline import *
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

def span(m):
    L = [float(np.hypot(*(b.a.xy - b.b.xy))) for b in m.bonds]
    return f"{min(L):.2f}-{max(L):.2f}"
def labs(m): return sorted(a.label for a in m.atoms if a.label not in ("C", "O", "N"))
def cip(m, smi):
    r = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(r)
    want = {a.GetIdx(): a.GetProp("_CIPCode") for a in r.GetAtoms() if a.HasProp("_CIPCode")}
    got = {a.name: v for a, v in stereo_report(m, quiet=True)["atoms"].items()}
    return want == {k: got.get(k) for k in want}

mols = {}; dict_smi = {}
for name, smi in [("oxo ester", "COC(=O)C1(C)CCCCC1=O"), ("hydroxy ester", "COC(=O)C1(C)CCCCC1O"),
                  ("BnOTIPS", "CC(C)[Si](C(C)C)(C(C)C)OCc1ccccc1"),
                  ("nifedipine", "CC1=C(C(C(=C(N1)C)C(=O)OC)C2=CC=CC=C2[N+](=O)[O-])C(=O)OC"),
                  ("BINAP", "C1=CC=C(C=C1)P(C2=CC=CC=C2)C3=C(C4=CC=CC=C4C=C3)C5=C(C=CC6=CC=CC=C65)P(C7=CC=CC=C7)C8=CC=CC=C8"),
                  ("XPhos", "CC(C)C1=CC(=C(C(=C1)C(C)C)C2=CC=CC=C2P(C3CCCCC3)C4CCCCC4)C(C)C"),
                  ("PPh3", "c1ccc(cc1)P(c1ccccc1)c1ccccc1"), ("dppe", "C(CP(c1ccccc1)c1ccccc1)P(c1ccccc1)c1ccccc1"),
                  ("epibatidine", "C1C[C@H]2[C@@H](C[C@@H]1N2)C3=CN=C(C=C3)Cl"),
                  ("cannabidiol", "CCCCCC1=CC(=C(C(=C1)O)[C@@H]2C=C(CC[C@H]2C(=C)C)C)O"),
                  ("pregabalin", "CC(C)C[C@@H](CC(=O)O)CN"),
                  ("doxycycline", "C[C@@H]1[C@H]2[C@@H]([C@H]3[C@@H](C(=O)C(=C([C@]3(C(=O)C2=C(C4=C1C=CC=C4O)O)O)O)C(=O)N)N(C)C)O")]:
    S = Scene(); m = from_smiles(smi); S.add(m); mols[name] = m; dict_smi[name] = smi
    iss = S.check(quiet=True)
    print(f"{name}: bonds {span(m)}, labels {labs(m)}, check() issues {len(iss)}" + (f", stereo = CIP: {cip(m, smi)}" if "@" in smi else ""))
    for i in iss: print("   ", str(i)[:110])
m = from_smiles("c1ccc(cc1)P(c1ccccc1)c1ccccc1", abbrev=["PPh2"]); print("PPh3 abbrev=['PPh2']:", labs(m))
m = from_smiles("Cc1ccccc1P(c1ccccc1)c1ccccc1", abbrev=["PPh2"]); print("tolyl-PPh2 abbrev=['PPh2']:", labs(m))
from bondline._smiles import _template_map
print("templates:", [(_template_map(Chem.MolFromSmiles(x)) or [0, 0, None])[2] for x in (dict_smi["doxycycline"], dict_smi["epibatidine"])])
S = Scene(); S.row([mols["BINAP"], mols["nifedipine"], mols["epibatidine"], mols["pregabalin"]], gap=1.5); S.save("layout.png", dpi=300)
print("row: check() issues", len(S.check(quiet=True)), "(nifedipine's)")
