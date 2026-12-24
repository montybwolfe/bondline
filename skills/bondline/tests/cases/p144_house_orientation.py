# One molecule, one drawing: from_smiles() stands a structure the same way whatever order its SMILES lists the atoms in
# (24 Dec 2026: carbon dioxide drawn upright in one chat and level in the next, a ketone's C=O left, right and down).
import random
from bondline import *
from rdkit import Chem

def spellings(smi, n=4):
    m = Chem.MolFromSmiles(smi); out = [smi]
    for k in range(n):
        o = list(range(m.GetNumAtoms())); random.Random(k + 1).shuffle(o); out.append(Chem.MolToSmiles(Chem.RenumberAtoms(m, o), canonical=False))
    return out
def drawn(m):
    return sorted((a.label, round(float(a.xy[0]), 1) + 0.0, round(float(a.xy[1]), 1) + 0.0) for a in m.atoms), \
        sorted((b.order, b.style, *(np.round((b.a.xy + b.b.xy) / 2, 1) + 0.0).tolist()) for b in m.bonds)
T = {"carbon dioxide": "O=C=O", "acetone": "CC(C)=O", "ethyl acetate": "CCOC(C)=O", "acetic acid": "CC(=O)O", "carbonic acid": "OC(=O)O",
     "benzaldehyde": "O=Cc1ccccc1", "aspirin": "CC(=O)Oc1ccccc1C(=O)O", "paracetamol": "CC(=O)Nc1ccc(O)cc1", "cyclohexanone": "O=C1CCCCC1",
     "phenol": "Oc1ccccc1", "indole": "c1ccc2[nH]ccc2c1", "caffeine": "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "L-alanine": "C[C@H](N)C(=O)O",
     "menthol": "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O", "ibuprofen": "CC(C)Cc1ccc(cc1)C(C)C(=O)O", "methanol": "CO", "bromomethane": "CBr"}
print("== each written five ways")
ms = []
for nm, smi in T.items():
    vs = [from_smiles(s) for s in spellings(smi)]; print(f"{nm}: {len({str(drawn(m)) for m in vs})} drawing"); ms.append(vs[-1])
S = Scene(Style())
for m, nm in zip(ms, T): S.caption(m, nm)
S.flow(ms, width_cm=17); print(S.save("house.png", dpi=200)); S.check()

print("== where things point (deg)")
d = lambda m, x, y: round(ang(m[y].xy - m[x].xy)) % 360
print("O=C=O", d(from_smiles("O=C=O"), 0, 2) % 180, "| acetone C=O", d(from_smiles("CC(=O)C"), 1, 2), "| acetophenone C=O", d(from_smiles("CC(=O)c1ccccc1"), 1, 2))
print("a lone carbon beside one heteroatom is written out:", *(from_smiles(s).atoms[0].label for s in ("CO", "CBr", "C=O", "C#N")))

print("== the pose gives way to what is asked for")
print("align:", d(from_smiles("CC(=O)C", align=(1, 2, 0)), 1, 2), "| rotate=90:", d(from_smiles("CC(=O)C", rotate=90), 1, 2),
      "| flip mirrors:", drawn(from_smiles("CC(=O)O"))[0] != drawn(from_smiles("CC(=O)O", flip=True))[0])

print("== sugars, nucleotides, dihydropyridines, square metals as textbooks stand them")
R = {"ATP": "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O", "glucose": "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
     "sucrose": "OC[C@H]1O[C@H](O[C@]2(CO)O[C@H](CO)[C@@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@@H]1O", "thymidine": "Cc1cn([C@H]2C[C@H](O)[C@@H](CO)O2)c(=O)[nH]c1=O",
     "nifedipine": "COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1[N+](=O)[O-]", "Me-Pd(PH2)2-Ph": "C[Pd](P)(P)c1ccccc1"}
ms = [from_smiles(s) for s in R.values()]; S = Scene(Style())
for m, (nm, smi) in zip(ms, R.items()):
    S.caption(m, nm); print(f"{nm}: {len({str(drawn(from_smiles(s))) for s in spellings(smi, 2)})} drawing")
def tops(m, el):                                           # where the ring's own el stands, from the ring's middle
    out = []; rm = Chem.MolFromSmiles(m); d = from_smiles(m)
    for r in rm.GetRingInfo().AtomRings():
        k = [i for i in r if rm.GetAtomWithIdx(i).GetSymbol() == el]
        if len(k) == 1: out.append("up" if d[k[0]].xy[1] > np.mean([d[i].xy[1] for i in r]) else "down")
    return out
print("ring O:", *(tops(R[k], "O") for k in ("ATP", "glucose", "sucrose", "thymidine")), "| dihydropyridine N:", tops(R["nifedipine"], "N"))
print("bonds at Pd:", sorted(round(ang(n.xy - ms[-1][1].xy)) % 360 for n in ms[-1].nbrs(ms[-1][1])))
S.flow(ms, width_cm=17); print(S.save("sugars.png", dpi=200)); S.check()
