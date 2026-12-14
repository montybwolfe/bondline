# A catalysed pathway on the same axes as the uncatalysed one: the Claisen rearrangement of allyl vinyl ether to
# pent-4-enal, without and with a Lewis acid. path2 (grey) runs through the main path's start and end (None) and has its
# own, lower transition state; deltas2 gives its barrier. The energies are illustrative.
from bondline import *
S = Scene(Style())
S.profile([(from_smiles("C=CCOC=C"), 0), ("TS", 125), (from_smiles("O=CCCC=C"), -75)],
          path2=[None, ("TS_{cat}", 75), None], deltas=[(0, 1)], deltas2=[(0, 1)], height=7)
print(S.save("pathways.png", dpi=260)); S.check()
