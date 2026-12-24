# Polar mechanism from its curly arrows: ester hydrolysis by hydroxide (saponification). Number the atoms the arrows use in
# the SMILES, the substrate first, and write each step's arrows as tail>head; mechanism() works out every intermediate,
# charge, lone pair and by-product, puts the reagents where their arrows need them, and lays the steps out.
from bondline import *
S = Scene(Style())
S.mechanism("C[C:1](=[O:2])[O:3]C.[OH-:4]",
            "4>1; 1=2>2",                       # hydroxide's lone pair onto C1; the C=O bond's pair onto O2
            "2>2-1; 1-3>3",                     # O2's lone pair makes the C=O again; the C1-O3 bond leaves with O3
            "3>H4; H4-4>4")                     # methoxide takes the H on O4; that bond's pair stays on O4
print(S.save("saponification.png")); S.check()
