# The 1.2.0 final whole-diff check (14 Dec 2026): six small faults, each with its fix.
# 1. from_smiles(explicit_h=1) passed the check (1 == True) but dropped the [H] atoms as if False; 1 now raises, as
#    CHANGES says, and numpy bools work as bools
# 2. a lone silyl or germyl radical label (Et3Si•, (Me3Si)3Si•, Ph3Si•, Bu3Ge•) exported as an unread * (1.1.1 read it):
#    a lone label with a radical is read with the radical's open valence
# 3. check(): an arrow into CH3Br, CH3I, CH2Cl2 written as one label was "a full octet with no leaving group"; the
#    leaving group is in the label, with no arrow of its own, so the atom isn't counted
# 4. check(): an NHC drawn with a plain bond to the metal (IPr-CuCl) counted as an X ligand (Cu^I "makes it Cu(II)")
# 5. S.partial(): a marked step skips its comparisons on both sides (p94 marks a product with a by-product left out);
#    the docstring and REFERENCE now say so, and that the octet count at its arrows' ends is skipped too
# 6. S.override(next step) left the source findings of the step before it reported; the docstring says either works
# 7. check(): "gains a proton that no reaction arrow names" with HCN, HCl, aq. HCl or H2O written on the arrow
import io, contextlib
import numpy as np
from bondline import *
from bondline._chem import to_rdkit
from rdkit import Chem

def quiet(S):
    with contextlib.redirect_stdout(io.StringIO()): S.check()
    return [f["severity"] + ": " + f["text"] for f in S.findings], S._silenced

print("1.", [a.label for a in from_smiles("[H]C(C)=O", explicit_h=True).atoms],
      [a.label for a in from_smiles("[H]C(C)=O", explicit_h=np.True_).atoms])
for v in (1, "H"):
    try: from_smiles("C", explicit_h=v); print("   no error for", repr(v))
    except ValueError as e: print("   ", repr(v), "->", e)
for lab in ("Et3Si", "(Me3Si)3Si", "Ph3Si", "Bu3Ge", "Me3Si"):
    M = Mol(); a = M.atom(lab, (0, 0)); a.radical = True
    r = to_rdkit(M)[0]
    print("2.", lab, Chem.MolToSmiles(r), sum(x.GetNumRadicalElectrons() for x in r.GetAtoms()))
for lab in ("CH3Br", "CH3I", "CH2Cl2", "MeI"):
    S = Scene(Style()); m = from_smiles("[OH-:1]")
    x = m.atom(lab, (m.map(1).xy[0] + 2.0, m.map(1).xy[1])); S.add(m); S.curly(m.map(1).lp(), x)
    print("3.", lab, quiet(S)[0])
for smi, lab in (("CN1C=CN(C)C1[Cu]Cl", "Cu^I"), ("CN1C=CN(C)C1[Pd]", "Pd^0")):
    m = from_smiles(smi); next(a for a in m.atoms if a.label in ("Cu", "Pd")).label = lab
    S = Scene(Style()); c = S.cycle([(m, 90), ("intermediate", -30), ("other", 210)]); S.branch(c, 0, "step one", kind="step")
    print("4.", lab, Scene(Style())._metal_count(m), quiet(S)[0])
for mode in ("none", "step1", "step2"):
    S = Scene(Style()); m = from_smiles("C[C:2](C)=[O:3].[H:4][Cl:5]")
    S.curly(m.map(3).lp(), m.map(4)); S.curly((m.map(4), m.map(5)), m.map(5))
    p = m.copy(); p.unbond(p.map(4), p.map(5)); p.join(p.map(3), p.map(4)); p.map(5).charge = -1   # O+ left out
    q = p.copy(); q.find(q.map(2), q.map(3)).order = 1; q.map(2).charge = 1
    S.curly((p.map(2), p.map(3)), p.map(3)); S.row([m, S.arrow(), p, S.arrow(), q])
    if mode == "step1": S.partial(m)
    if mode == "step2": S.partial(p)
    print("5.", mode, quiet(S)[0])
for mode in ("none", "step", "next"):
    S = Scene(Style()); m = from_smiles("C[C+:1](C)[C:2]([H:3])(C)C")
    S.curly(m.map(1), (m.map(2), m.map(3)))                                                       # from the cation
    p = m.copy(); p.unbond(p.map(2), p.map(3)); p.join(p.map(1), p.map(3)); p.map(1).charge = 0; p.map(2).charge = 1
    S.row([m, S.arrow(), p])
    if mode == "step": S.override(m)
    if mode == "next": S.override(p)
    print("6.", mode, quiet(S))
for txt in ("H3O+", "HCN", "aq. HCl", "H2O", None):
    S = Scene(Style()); m = from_smiles("N#[C-:1].C[C:2](C)=[O:3]")
    S.curly(m.map(1).lp(), m.map(2)); S.curly((m.map(2), m.map(3)), m.map(3))
    p = m.copy(); p.join(p.map(1), p.map(2)); p.find(p.map(2), p.map(3)).order = 1; p.map(1).charge = 0
    p.map(3).label = "OH"; p.map(3).charge = 0
    S.row([m, S.arrow(above=txt), p])
    print("7.", repr(txt), quiet(S)[0])
