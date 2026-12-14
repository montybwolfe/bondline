# "Draw the four stereoisomers of threonine, with each one's configuration under it."
# The captions come from stereo_report(), which reads R/S back from the drawn wedges and hashes.
from bondline import *
S = Scene(Style())
names = {"C[C@@H](O)[C@H](N)C(=O)O": "L-threonine", "C[C@H](O)[C@@H](N)C(=O)O": "D-threonine",
         "C[C@H](O)[C@H](N)C(=O)O": "L-<i>allo</i>-threonine", "C[C@@H](O)[C@@H](N)C(=O)O": "D-<i>allo</i>-threonine"}
ms = []
for smi, name in names.items():
    m = from_smiles(smi, align=(0, 5, 0)); rep = stereo_report(m, quiet=True)["atoms"]
    S.caption(m, "(" + ",".join(f"{2 if a.name == 3 else 3}<i>{d}</i>" for a, d in sorted(rep.items(), key=lambda x: -x[0].name)) + ")")
    S.caption(m, name); ms.append(m)
S.row(ms, gap=1.5)
print(S.save("stereo.png", dpi=260)); S.check()
