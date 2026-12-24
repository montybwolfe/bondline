# How molecules stand, audited over some 200 drugs, natural products, amino acids, nucleotides and reagents (24 Dec 2026):
# a peptide's backbone level from N to C, a triphosphate's chain level out from the sugar, a sugar's ring O at the top (on a
# steroid template too), a pyrimidine's free NH below, alpha C=O of an amino acid up. The same from any spelling.
import random
from bondline import *
from rdkit import Chem
T = {"ATP": "Nc1ncnc2n(cnc12)[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O",
     "ADP": "Nc1ncnc2n(cnc12)[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O",
     "IPP": "CC(=C)CCOP(=O)([O-])OP(=O)([O-])[O-]",
     "cAMP": "Nc1ncnc2n(cnc12)[C@@H]1O[C@@H]2COP(=O)(O)O[C@H]2[C@H]1O",
     "GSH": "N[C@@H](CCC(=O)N[C@@H](CS)C(=O)NCC(=O)O)C(=O)O",
     "AlaPhe": "C[C@H](N)C(=O)N[C@@H](Cc1ccccc1)C(=O)O",
     "aspartame": "COC(=O)[C@H](Cc1ccccc1)NC(=O)[C@@H](N)CC(=O)O",
     "LeuEnk": "CC(C)C[C@@H](NC(=O)[C@H](Cc1ccccc1)NC(=O)CNC(=O)CNC(=O)[C@@H](N)Cc1ccc(O)cc1)C(=O)O",
     "KWK": "NCCCC[C@H](N)C(=O)N[C@@H](Cc1c[nH]c2ccccc12)C(=O)N[C@@H](CCCCN)C(=O)O",
     "BocAlaOMe": "COC(=O)[C@H](C)NC(=O)OC(C)(C)C",
     "Asp": "N[C@@H](CC(=O)O)C(=O)O",
     "Asn": "N[C@@H](CC(N)=O)C(=O)O",
     "theobromine": "Cn1cnc2c1c(=O)[nH]c(=O)n2C",
     "thymine": "Cc1c[nH]c(=O)[nH]c1=O",
     "digitoxigenin glycoside": "C[C@H]1O[C@@H](O[C@H]2CC[C@@]3(C)[C@H](CC[C@@H]4[C@@H]3CC[C@]3(C)[C@@H](C5=CC(=O)OC5)CC[C@]43O)C2)C[C@H](O)[C@@H]1O",
     "ouabain": "C[C@@H]1[C@H]([C@H]([C@@H]([C@@H](O1)O[C@H]2C[C@H]([C@@]3([C@@H](C2)CC[C@@H]4[C@@H]3[C@@H](C[C@]5([C@@]4(CC[C@@H]5C6=CC(=O)OC6)O)C)O)CO)O)O)O)O"}
def spell(smi, k):
    m = Chem.MolFromSmiles(smi); o = list(range(m.GetNumAtoms())); random.Random(k).shuffle(o); return Chem.MolToSmiles(Chem.RenumberAtoms(m, o), canonical=False)
def places(m):
    P = np.array([a.xy for a in m.atoms]); P = P - P.min(0); return sorted((round(float(x), 6) + 0.0, round(float(y), 6) + 0.0, a.label) for (x, y), a in zip(P, m.atoms))
S = Scene(Style()); items = []
for nm, s in T.items():
    m = from_smiles(s); P = np.array([a.xy for a in m.atoms]); w, h = np.ptp(P, axis=0); items.append(m)
    want = sorted(c for _, c in Chem.FindMolChiralCenters(Chem.MolFromSmiles(s), useLegacyImplementation=False))
    print(f"{nm:24s} {w:5.1f} x {h:4.1f} BU; stereo kept:", sorted(stereo_report(m, quiet=True)["atoms"].values()) == want,
          "; other spellings the same:", all(places(from_smiles(spell(s, k))) == places(m) for k in range(2)))
S.flow(items, width_cm=26); print(S.save("poses.png", dpi=170)); S.check()
print([[a.label for a in from_smiles(s).atoms] for s in ("C[Li]", "C[Mg]Br", "C[Si](C)(C)C")])
m = from_smiles("O=C(N[C@@H](COC(C)(C)C)C(=O)OC(C)(C)C)c1cccnc1", abbrev=["OtBu"]); S = Scene(Style())   # level with its esters contracted too
S.row([m]); print(S.save("contracted.png", dpi=170)); S.check()
