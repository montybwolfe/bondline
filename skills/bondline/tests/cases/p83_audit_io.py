# Audit of chemistry in and out and of the checks (1.2.0): Mol.sdf() keeps each double bond's E/Z as drawn (the 3D model
# of cis-2-butene was trans, maleic acid fumaric: only wedges were read); save_cdxml() writes Ar, Pr and Y as the groups
# they stand for (they were the elements argon, praseodymium and yttrium, which RDKit's reader rejects) and to_rdkit()
# reads a lone Y as generic, as formula() does; a V3000 molfile (written when there is a dative bond) keeps an unread
# label's text as a one-atom SUP group (it came back as R); check() no longer tells a molfile's own uneven bond to use
# join() (a hand-made bond and two fragments keep that hint); orbital() refuses an electron count other than 0, 1 or 2
# and an unknown kind or shade (electrons=3 drew a third dot outside the lobe; kind='d' drew a lobe).
import io, contextlib
from bondline import *
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolTransforms
RDLogger.DisableLog("rdApp.*")

print("== sdf(): E/Z kept (dihedral of the double bond's carbon substituents, read-back SMILES)")
for smi in ("C/C=C\\C", "C/C=C/C", "OC(=O)/C=C\\C(=O)O", "OC(=O)/C=C/C(=O)O", "C/C=N/O", "C1=C\\CCCCCC/1"):
    p = from_smiles(smi).sdf("model.sdf")
    rm = Chem.MolFromMolFile(p, removeHs=False)
    db = next(b for b in rm.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE and "O" not in (b.GetBeginAtom().GetSymbol(),
                                                                                             b.GetEndAtom().GetSymbol()))
    i, j = db.GetBeginAtomIdx(), db.GetEndAtomIdx()
    a = next(n.GetIdx() for n in db.GetBeginAtom().GetNeighbors() if n.GetIdx() != j and n.GetSymbol() != "H")
    b = next(n.GetIdx() for n in db.GetEndAtom().GetNeighbors() if n.GetIdx() != i and n.GetSymbol() != "H")
    d = abs(rdMolTransforms.GetDihedralDeg(rm.GetConformer(), a, i, j, b))
    back = Chem.MolToSmiles(Chem.RemoveHs(rm)); want = Chem.MolToSmiles(Chem.MolFromSmiles(smi))
    print(f"  {smi:22} {'cis' if d < 90 else 'trans'} ({d:.0f} deg), read back {'as drawn' if back == want else back}")

print("== save_cdxml(): Ar, Pr, Y; to_rdkit() of a lone Y")
for lab in ("Ar", "Pr", "Y", "R"):
    m = Mol(); c = m.atom("C", (0, 0)); m.attach(c, 90, "O", 2); m.attach(c, 210); m.attach(c, 330, lab)
    S = Scene(); S.row([m]); x = S.save_cdxml()
    node = next(l for l in x.splitlines() if "<n " in l and ('Z="4"' in l))
    kind = "Element=" + node.split('Element="')[1].split('"')[0] if "Element=" in node else node.split('NodeType="')[1].split('"')[0]
    print(f"  {lab}: {kind}, to_molfile {Chem.MolToSmiles(Chem.MolFromMolBlock(to_molfile(m)))}")
m = Mol(); m.atom("Y", (0, 0)); print("  lone Y to_rdkit:", Chem.MolToSmiles(to_rdkit(m)[0]), "formula:", hill(formula(m)[0]))

print("== V3000 (a dative bond): an unread label keeps its text")
m = from_smiles("C[C@H](N)C(=O)OC"); n = next(a for a in m.atoms if a.label == "NH2")
m.bond(n, m.atom("PdCl2", n.xy + (0, 1.0)), 1, "dative")
t = to_molfile(m); back = from_molfile(t)
print("  V3000:", "V3000" in t, [l for l in t.splitlines() if "SUP" in l], [a.label for a in back.atoms if a.drawn],
      [b.style for b in back.bonds if b.style != "plain"])

print("== check(): the hint on a bond of the wrong length")
def chk(m):
    S = Scene(); S.row([m])
    with contextlib.redirect_stdout(io.StringIO()): r = S.check()
    return [x.split("BU", 1)[1] for x in r if "length" in x]
m = Mol(); a = m.atom("C", (0, 0)); b = m.atom("C", (0.87, 0.5)); m.bond(a, b); m.bond(b, m.atom("OH", (2.0, -0.2)))
print("  hand-placed OH:", chk(m))
m = from_smiles("CC"); n = from_smiles("CC", at=(3, 0)); m.merge(n); m.bond(m.atoms[1], m.atoms[2])
print("  two fragments:", chk(m))
mf = to_molfile(from_smiles("CC(=O)OC")).splitlines()
mf[8] = f"{float(mf[8][:10]) + 0.6:10.4f}" + mf[8][10:]                  # the methoxy C drawn further out in the file
print("  molfile:", chk(from_molfile("\n".join(mf))))

print("== orbital(): refused arguments")
for kw in (dict(electrons=3), dict(electrons=-1), dict(kind="d"), dict(shade="yes")):
    S = Scene(); m = from_smiles("C=C"); S.row([m])
    try: S.orbital(m.atoms[0], kw.pop("kind", "p"), 90, **kw); print("  accepted", kw)
    except ValueError as e: print("  ", e)
S = Scene(); m = from_smiles("C=C"); S.row([m]); S.orbital(m.atoms[0], "p", 90, electrons=1); S.orbital(m.atoms[1], "p", 90, electrons=1)
print(S.save("orbitals.png", dpi=300)); S.check()
