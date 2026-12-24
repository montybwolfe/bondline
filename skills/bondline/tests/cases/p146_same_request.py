# Defaults that leave less to choose (24 Dec 2026): schemes from species and conditions, an energy profile with no
# energies given, a cycle with no angles, a Newman projection by its dihedral, a 3D model the same from any SMILES.
import contextlib, io, random
from bondline import *
from rdkit import Chem

def spell(smi, k):
    m = Chem.MolFromSmiles(smi); o = list(range(m.GetNumAtoms())); random.Random(k).shuffle(o); return Chem.MolToSmiles(Chem.RenumberAtoms(m, o), canonical=False)
T = {"ibuprofen": ["CC(C)Cc1ccc(cc1)C(C)=O", "NaBH_4", "CC(C)Cc1ccc(cc1)C(C)O", "PBr_3", "CC(C)Cc1ccc(cc1)C(C)Br", ["1. Mg, THF", "2. CO_2", "3. H_3O^+"],
                   ("CC(C)Cc1ccc(cc1)C(C)C(=O)O", "ibuprofen")],
     "suzuki": ["COc1ccc(Br)cc1", ("PhB(OH)_2, Pd(PPh_3)_4 (cat.)", "K_2CO_3, PhMe, Δ"), "COc1ccc(cc1)-c1ccccc1"],
     "hydrolysis": [["CC(=O)Oc1ccccc1C(=O)O", "O"], dict(above="H^+", kind="<=>"), ["OC(=O)c1ccccc1O", "CC(=O)O"]]}
rw = lambda e, k: [rw(x, k) for x in e] if isinstance(e, list) else (spell(e[0], k), e[1]) if isinstance(e, tuple) else spell(e, k)
for nm, t in T.items():
    print("== scheme:", nm); S = Scene(Style()); S.scheme(*t); print(S.save(nm + ".png", dpi=200)); S.check(); a = open(nm + ".png", "rb").read()
    S = Scene(Style()); S.scheme(*[e if i % 2 else rw(e, 3) for i, e in enumerate(t)]); S.save("_again.png", dpi=200)
    print("other SMILES, the same picture:", open("_again.png", "rb").read() == a)
S = Scene(Style()); m = from_smiles("O=C1CCCCC1", align=(1, 0, 0)); it = S.scheme(m, "NaBH_4", "OC1CCCCC1")
print("a Mol given leads: C-O at", round(ang(it[2].atoms[[a.label for a in it[2].atoms].index("OH")].xy - it[2].nbrs(it[2].atoms[[a.label for a in it[2].atoms].index("OH")])[0].xy)))
for bad in (("CC=O", "NaBH4"), ("CC=O", "NaBH4", "ethanol"), ("CC=O", "NaBH4", 3)):
    try: Scene(Style()).scheme(*bad)
    except ValueError as e: print("  ValueError:", str(e)[:120])

print("== profile with no energies")
P = {"one_step": (["reactants", "TS", "products"], {}), "sn1": ([from_smiles("CC(C)(C)Br"), "TS1", from_smiles("C[C+](C)C"), "TS2", from_smiles("CC(C)(C)O")], {}),
     "catalysed": (["reactants", "TS_{uncat}", "products"], dict(path2=[None, "TS_{cat}", None])),
     "kinetic": (["SM", "TS1", "kinetic\nproduct"], dict(path2=[None, "TS2", "thermodynamic\nproduct"])),
     "uphill": ([("A", 0), ("TS", 60), ("B", 20)], dict(numbers=False)), "levels": (["A", "TS1", "B", "TS2", "C"], dict(style="levels"))}
for nm, (pts, kw) in P.items():
    S = Scene(Style()); pf = S.profile(pts, **kw); print(nm, S.save(f"profile_{nm}.png", dpi=150), [d["text"].s for d in pf["deltas"]], [p[1] for p in pf["pts"]]); S.check()
for pts, kw in ((["A", "TS", "B", "C"], {}), (["A", ("TS", 5), "B"], {}), (["A", "TS", "B"], dict(scale=True))):
    try: Scene(Style()).profile(pts, **kw)
    except ValueError as e: print("  ValueError:", str(e)[:140])

print("== cycle with no angles")
for n in (3, 4): S = Scene(Style()); c = S.cycle(list("ABCD")[:n], radius=2.5); print([a for _, a in c["stations"]])
S.save("cycle.png", dpi=150); S.check()

print("== Newman by dihedral"); out = []; S = Scene(Style())
for d in ("anti", "gauche", "eclipsed", "fully eclipsed", -60):
    m = Mol(); m.newman(["Me", "H", "H"], ["Me", "H", "H"], dihedral=d); S.caption(m, str(d)); out.append(m)
S.row(out); print(S.save("newman.png", dpi=200)); S.check()
try: Mol().newman(["H"] * 3, ["H"] * 3, dihedral="skew")
except ValueError as e: print("  ValueError:", str(e)[:60])

print("== one 3D model")
for smi in ("CC(=O)Oc1ccccc1C(=O)O", "C[C@H](N)C(=O)O"):
    r = set()
    for k in range(3):
        from_smiles(spell(smi, k)).sdf("m.sdf"); m = next(iter(Chem.SDMolSupplier("m.sdf", removeHs=False)))
        r.add(str(sorted((a.GetSymbol(), *(np.round(m.GetConformer().GetAtomPosition(a.GetIdx()), 2) + 0.0).tolist()) for a in m.GetAtoms())))
    print(smi, "from three spellings:", len(r), "model")
