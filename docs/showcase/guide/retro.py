# "Draw a retrosynthesis of 1-phenylpentan-1-ol: disconnect next to the alcohol, show the synthons and what
#  you'd actually use for each."
from bondline import *
S = Scene(Style())
t = from_smiles("CCCCC(O)c1ccccc1", align=(4, 6, 0)); S.wiggle((t[3], t[4]))
s1 = from_smiles("[CH+](O)c1ccccc1", like=t); s2 = from_smiles("CCC[CH2-]", like=t)
S.caption(s1, "≡ PhCHO"); S.caption(s2, "≡ <i>n</i>-BuMgBr")
S.row([t, S.arrow(kind="=>", above="C–C"), s1, "+", s2])
print(S.save("retro.png", dpi=260)); S.check()
