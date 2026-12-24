# Reaction scheme: species and conditions in turn, conditions above and below the arrow (numbered lines, symbols rather
# than words), compound names as captions. scheme() turns every structure alike (what doesn't react doesn't move) and
# wraps at a reaction arrow when the row gets too wide.
from bondline import *
S = Scene(Style())
S.scheme(("O=Cc1ccccc1", "benzaldehyde"), ["1. MeMgBr, Et_2O, 0 °C", "2. H_3O^+"],
         ("CC(O)c1ccccc1", "1-phenylethanol"), ("PCC", "CH_2Cl_2, rt"),
         ("CC(=O)c1ccccc1", "acetophenone"))
print(S.save("scheme.png")); S.check()
