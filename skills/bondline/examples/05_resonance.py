# Resonance: S.mechanism() with kind="<->" steps gives each contributor from the last by its curly arrows, in one pair of
# brackets. Enolate of acetone.
from bondline import *
S = Scene(Style())
S.mechanism("[CH2-:1][C:2](=[O:3])C", ("1>2; 2=3>3", dict(kind="<->")))
print(S.save("enolate_resonance.png")); S.check()
