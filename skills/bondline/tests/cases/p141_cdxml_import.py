# 1.2.1: from_cdxml() reads the structures in a ChemDraw document, each as a Mol with the drawing's layout kept (through
# from_molfile). A ChemDraw abbreviation (a Fragment node: CO2Me, NHAc) stays one label without radicals, instead of
# RDKit's expansion with its atoms piled on the others. Molecules only: arrows and text are not read. The documents here
# are bondline's own CDXML export, which writes labels the way ChemDraw does.
from bondline import *
from rdkit import Chem

def run(name, f):
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, e)

def smi(m):
    rm, _ = to_rdkit(m); return Chem.MolToSmiles(rm)

a = from_smiles("C[C@H](N)C(=O)OC", abbrev=True); b = from_smiles("CC(=O)N[C@@H](C)C(=O)OC", abbrev=True)
S = Scene(Style()); S.row([a, S.arrow(above="Ac2O"), b]); S.check()
doc = S.save_cdxml()
ms = from_cdxml(doc)
run("structures read", lambda: len(ms))
run("same compounds", lambda: [smi(m) == smi(x) for m, x in zip(ms, (a, b))])
run("labels kept", lambda: [sorted(x.label for x in m.atoms if x.drawn and len(x.label) > 1) for m in ms])
run("no radicals", lambda: [x.label for m in ms for x in m.atoms if x.radical])
run("stereo kept", lambda: [sorted(v for v in stereo_report(m, quiet=True)["atoms"].values()) for m in ms])
def spread():
    return [round(min(norm(p.xy - q.xy) for i, p in enumerate(m.atoms) for q in m.atoms[i + 1:]), 2) for m in ms]
run("closest atoms (BU)", spread)

S2 = Scene(Style()); S2.row(ms); S2.check(); print(S2.save("imported.png"))
run("a path works too", lambda: (open("fig.cdxml", "w").write(doc), len(from_cdxml("fig.cdxml")))[1])
run("not a document", lambda: from_cdxml("<CDXML><page/></CDXML>"))
run("garbage", lambda: from_cdxml("<<<"))
