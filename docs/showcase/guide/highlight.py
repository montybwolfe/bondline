# "Draw aspirin, benzocaine and coumarin with every ester picked out in red, lactones included."
# highlight() takes a SMARTS pattern and colours whatever it matches: here C(=O)O with the O bonded to two heavy
# atoms (D2), so aspirin's acid stays black, and ~ (any bond) so coumarin's aromatic ring bond counts too.
from bondline import *
S = Scene(Style())
ms = {"aspirin": "CC(=O)Oc1ccccc1C(=O)O", "benzocaine": "CCOC(=O)c1ccc(N)cc1", "coumarin": "O=c1ccc2ccccc2o1"}
row = []
for name, smi in ms.items():
    m = from_smiles(smi, abbrev=False); m.highlight("[#6](=O)~[#8;D2]", c="#E8261A"); S.caption(m, name); row.append(m)
S.row(row, gap=1.5)
print(S.save("highlight.png", dpi=260)); S.check()
