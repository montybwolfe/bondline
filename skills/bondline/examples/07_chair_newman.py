# Conformations: chair_flip() and chair() are a cyclohexane's two chairs (the same atom numbers; C1 at at[3], the right
# end): each returns the ring atoms with their axial and equatorial directions, so substituents go on the right bonds, and
# one equatorial in the first is axial in the second. newman() takes the three front and three back substituents, the
# largest first, and the dihedral angle between those two.
from bondline import *
S = Scene(Style())
eq = Mol(); at, ax, eqd = eq.chair_flip(); eq.attach(at[3], eqd[3], "Me"); eq.attach(at[3], ax[3], "H")
axm = Mol(); at2, ax2, eq2 = axm.chair(); axm.attach(at2[3], ax2[3], "Me"); axm.attach(at2[3], eq2[3], "H")
S.caption(eq, "equatorial Me"); S.caption(axm, "axial Me")
S.row([eq, S.arrow(kind="<=>"), axm], y=0)
anti = Mol(); anti.newman(["Me", "H", "H"], ["Me", "H", "H"], dihedral="anti")     # butane
gau = Mol(); gau.newman(["Me", "H", "H"], ["Me", "H", "H"], dihedral="gauche")
S.caption(anti, "anti"); S.caption(gau, "gauche")
S.row([anti, S.arrow(kind="<=>"), gau], y=-5)
print(S.save("conformations.png")); S.check()
