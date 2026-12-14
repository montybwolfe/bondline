# Two requests in a row:
# 1. "Number the atoms of ethyl propanoate and a generic base, so I can give you my own mechanism."
# 2. "lp on 7 -> H6; C1-H6 bond -> C1-C2; C2=O3 -> O3."
# numbered() draws the reference; num(k) finds atom k in every later step copied from it.
from bondline import *
k = Mol(); ca = k.atom("C", (0, 0)); cc = k.attach(ca, 30); k.attach(cc, 90, "O", 2); k.attach(cc, -30, "OEt")
k.attach(ca, 150); k.attach(ca, None, "H")
b = base()
S = Scene(Style()); S.row([k.numbered(), b.numbered(7)], gap=1.5)
print(S.save("numbered.png", dpi=260)); S.check()

S = Scene(Style())
m = k.copy(); m.merge(b); m.deprotonate(b.key, m.num(6))
S.curly(m.num(7).lps[0], m.num(6)); S.curly((m.num(1), m.num(6)), (m.num(1), m.num(2))); S.curly((m.num(2), m.num(3)), m.num(3))
e = m.copy(); e.unbond(e.num(1), e.num(6)); e.join(e.num(7), e.num(6)); e.num(7).charge = 0
e.find(e.num(1), e.num(2)).order = 2; e.find(e.num(2), e.num(3)).order = 1; e.num(3).charge = -1
bh = e.split(e.num(7))
for a in m.atoms + e.atoms + bh.atoms: a.number = None          # the numbers were for talking; the figure goes without
S.validate(m, [e, bh]); S.row([m, S.arrow(kind="<=>"), e, "+", bh])
print(S.save("numbered-steps.png", dpi=260)); S.check()
