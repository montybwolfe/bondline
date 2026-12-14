# "Mark the nucleophilic carbon of cyclohexanone's enolate and the electrophilic sites of methyl vinyl ketone,
#  and point out where the enolate adds in a Michael addition."
from bondline import *
S = Scene(Style())
en = from_smiles("[O-]C1=CCCCC1", align=(1, 0, 90))
mvk = from_smiles("C=CC(C)=O", align=(2, 4, 90))
S.dot(en[2], label="Nu")
S.dot(mvk[0], color="#1F4FD1", label="E"); S.dot(mvk[2], color="#1F4FD1", label="E")
S.pointer([mvk[0]], "the enolate adds here\n(1,4-addition)", side="below")
S.caption(en, "cyclohexanone enolate"); S.caption(mvk, "methyl vinyl ketone")
S.row([en, "+", mvk], gap=2)
print(S.save("teaching.png", dpi=260)); S.check()
