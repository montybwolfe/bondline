# "Show the SN2 reaction of hydroxide with (R)-2-bromobutane, with the inversion."
# Map numbers in the SMILES name the atoms the arrows use; release() then join() draws the product inverted.
from bondline import *
S = Scene(Style())
st = from_smiles("C[C@@H:2]([Br:3])CC"); st.attack(from_smiles("[OH-:1]").map(1), st.map(2))
S.curly(st.map(1).lp(), st.map(2)); S.curly((st.map(2), st.map(3)), st.map(3))
p = st.copy(); br = p.release(p.map(3), p.map(2)); br.map(3).charge = -1
p.join(p.map(1), p.map(2)); p.map(1).charge = 0; p.tidy()
S.caption(st, "(<i>R</i>)-2-bromobutane"); S.caption(p, "(<i>S</i>)-butan-2-ol")
S.row([st, S.arrow(), p, "+", br])
S.validate(st, [p, br]); print(stereo_report(p, quiet=True)["atoms"])
print(S.save("sn2.png", dpi=260)); S.check()
